"""吸音楔の垂直入射反射係数。佐藤・藤森・三浦（1979）、時間因子 exp(jωt)。"""

import argparse
from dataclasses import dataclass

import numpy as np
from numpy.polynomial.legendre import leggauss

from atmosphere import density, sound_velocity
from table import write_frequency_table


def _branch(square):
    root = np.sqrt(square + 0j)
    return np.where((root.real < 0) | ((root.real == 0) & (root.imag < 0)), -root, root)


def _fem_seeds(t, count, k, rx, ry):
    """幅を半幅で無次元化。界面に節点を置いた線形要素で固有値の初期値を作る。"""
    cells = max(8, 2 * count)
    nodes = np.r_[np.linspace(0, t, cells + 1), np.linspace(t, 1, cells + 1)[1:]]
    shape = (len(k), len(nodes), len(nodes))
    lhs = np.zeros(shape, complex)
    mass = np.zeros_like(lhs)
    for i, h in enumerate(np.diff(nodes)):
        local = np.s_[:, i:i+2, i:i+2]
        weights = h * np.array([[2, 1], [1, 2]]) / 6
        material = i < cells
        inverse_y = 1 / ry if material else np.ones_like(k)
        inverse_x = 1 / rx if material else np.ones_like(k)
        lhs[local] += inverse_y[:, None, None] * np.array([[1, -1], [-1, 1]]) / h
        lhs[local] -= ((1.4 if material else 1) * k**2)[:, None, None] * weights
        mass[local] += inverse_x[:, None, None] * weights
    roots = np.linalg.eigvals(np.linalg.solve(mass, lhs))
    order = np.argsort(roots.real, axis=1)
    return np.take_along_axis(roots, order[:, :count], axis=1)


def _transverse(square, k, rx, ry):
    return np.sqrt(-square - k**2 + 0j), np.sqrt(-square * ry/rx - 1.4*k**2*ry)


def _refine(t, seeds, k, rx, ry):
    """式(9)に両側の cosh を掛け、tanh の極を避けて解く。"""
    def determinant(square):
        u, v = _transverse(square, k, rx, ry)
        left = u*np.sinh(u*(1-t))*np.cosh(v*t)
        right = v/ry*np.sinh(v*t)*np.cosh(u*(1-t))
        return left + right, 1 + abs(left) + abs(right)

    square = seeds.copy()
    for _ in range(18):
        residual, scale = determinant(square)
        done = abs(residual) < 2e-12 * scale
        if done.all():
            if square.shape[1] > 1:
                gaps = abs(square[:, :, None] - square[:, None, :])
                if np.any((gaps < 1e-7) & ~np.eye(square.shape[1], dtype=bool)):
                    raise ArithmeticError("異なる横モードが同じ固有値に収束しました")
            return square
        step = 1e-5 * (1 + abs(square))
        derivative = (determinant(square+step)[0] - determinant(square-step)[0])/(2*step)
        square -= np.where(done, 0, residual/derivative)
    raise ArithmeticError(f"断面の固有値が収束しません（材料幅比 {t:g}）")


@dataclass
class _Section:
    fraction: float
    gamma: np.ndarray
    u: np.ndarray
    v: np.ndarray
    rx: np.ndarray
    uniform: bool

    def fields(self, y):
        """横分布と相対密度の逆数。配列の順は周波数・モード・積分点。"""
        if self.uniform:
            pressure = np.cos(np.arange(self.gamma.shape[1])[:, None] * np.pi * y)
            return pressure[None], np.where(y < self.fraction, 1/self.rx, 1)[:, None]
        material = y < self.fraction
        # 境界で圧力を一致させる。分母が小さいモードでも割り算を要しない。
        pressure = np.where(material,
            np.cosh(self.v[..., None]*y)*np.cosh(self.u*(1-self.fraction))[..., None],
            np.cosh(self.u[..., None]*(1-y))*np.cosh(self.v*self.fraction)[..., None])
        return pressure, np.where(material, 1/self.rx, 1)[:, None]


def _section(t, modes, k, rx, ry, half_width, averaged):
    transverse = np.arange(modes)*np.pi
    if averaged:
        # 式(12)。軸方向密度は調和平均、圧縮率は面積平均。
        effective = 1/(1-t+t/rx)
        gamma = _branch(-k**2*(1+.4*t)*effective)/half_width
        return _Section(1, gamma, None, None, effective, True)
    if t in (0, 1):
        square = transverse**2 - k**2 if t == 0 else rx/ry*transverse**2 - 1.4*rx*k**2
        return _Section(t, _branch(square)/half_width, None, None, rx, True)
    seeds = _fem_seeds(t, modes, k[:, 0], rx[:, 0], ry[:, 0])
    square = _refine(t, seeds, k, rx, ry)
    u, v = _transverse(square, k, rx, ry)
    return _Section(t, _branch(square)/half_width, u, v, rx, False)


def _junction(left, right, nodes, weights):
    """圧力を左の速度モード、速度を右の圧力モードに射影する（非共役）。"""
    cuts = np.unique([0, left.fraction, right.fraction, 1])
    dy = np.diff(cuts)[:, None]/2
    y = (cuts[:-1, None] + dy*(nodes+1)).ravel()
    w = (dy*weights).ravel()
    p, ix = left.fields(y)
    q, jx = right.fields(y)
    cross = (p*ix*w) @ q.swapaxes(-1, -2)
    pressure = cross / np.sum(p*p*ix*w, axis=-1)[..., None]
    velocity = cross.swapaxes(-1, -2)*left.gamma[:, None, :]
    velocity /= (right.gamma*np.sum(q*q*jx*w, axis=-1))[..., None]
    # a+b=C(c+d), c-d=D(a-b)。解は [b,c] = S [a,d]。
    identity = np.broadcast_to(np.eye(cross.shape[-1]), cross.shape)
    product = pressure @ velocity
    blocks = np.linalg.solve(identity + product,
                             np.concatenate([product-identity, 2*pressure], axis=-1))
    s11, s12 = np.split(blocks, 2, axis=-1)
    return s11, s12, velocity @ (identity-s11), identity-velocity @ s12


def wedge_reflection(frequencies, flow_resistance, taper_length, base_length, air_length,
                     width, cut_length=0, *, modes=2, segments=20, ry_ratio=1.,
                     temperature=20., reference_plane=0., method="modal"):
    """複素音圧反射係数。長さは m、流れ抵抗は Pa·s/m²、周波数は Hz。

    taper_length は残存テーパ長、cut_length は仮想先端から切った軸方向長。
    reference_plane は実前面から入射側への距離 [m]。method='average' は式(12)。
    """
    f = np.atleast_1d(np.asarray(frequencies, float))
    lengths = np.array([taper_length, base_length, air_length, cut_length])
    if (f.ndim != 1 or not f.size or np.any(f <= 0) or np.any(lengths < 0)
            or not np.all(np.isfinite(np.r_[f, lengths, width, flow_resistance,
                                            ry_ratio, temperature, reference_plane]))
            or min(width, ry_ratio) <= 0 or flow_resistance < 0 or temperature <= -273.15):
        raise ValueError("周波数・寸法・流れ抵抗・温度・基準面の指定を確認してください")
    if any(not isinstance(n, (int, np.integer)) or n < 1 for n in (segments, modes)):
        raise ValueError("段数とモード数には正の整数を指定してください")
    if method not in ("average", "modal"):
        raise ValueError("計算法は modal または average です")
    averaged = method == "average"
    if averaged:
        modes = 1
    omega = 2*np.pi*f[:, None]
    half = width/2
    k = omega/sound_velocity(temperature)
    loss = flow_resistance/(omega*density(temperature))
    rx, ry = 1.5-1j*loss, 1.5-1j*loss*ry_ratio
    layers = []
    if taper_length:
        for midpoint in (np.arange(segments)+.5)/segments:
            fraction = (cut_length+taper_length*midpoint)/(cut_length+taper_length)
            layers.append((fraction, taper_length/segments))
    if base_length:
        layers.append((1, base_length))
    if air_length:
        layers.append((0, air_length))
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        sections = [_section(t, modes, k*half, rx, ry, half, averaged)
                    for t in [0]+[t for t, _ in layers]]
        load = np.broadcast_to(np.eye(modes), (len(f), modes, modes))
        nodes, weights = leggauss(max(16, 2*modes+4))
        for i in reversed(range(len(layers))):
            right = sections[i+1]
            decay = np.exp(-right.gamma*layers[i][1])
            load = decay[..., None]*load*decay[:, None, :]
            s11, s12, s21, s22 = _junction(sections[i], right, nodes, weights)
            # Redheffer 星積の終端反射ブロック。剛壁から手前へ縦続。
            load = s11 + s12 @ load @ np.linalg.solve(np.eye(modes)-s22 @ load, s21)
        result = load[:, 0, 0]*np.exp(-2j*k[:, 0]*reference_plane)
    if not np.isfinite(result).all():
        raise ArithmeticError("吸音楔の反射係数に非有限値があります")
    return result


def absorption_coefficient(reflection):
    """垂直入射吸音率。"""
    return 1 - np.abs(reflection)**2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("flow_resistance", "taper_length", "base_length", "air_length", "width"):
        parser.add_argument(name, type=float)
    parser.add_argument("frequencies", type=float, nargs="+")
    parser.add_argument("--cut-length", type=float, default=0.)
    parser.add_argument("--reference-plane", type=float, default=0.)
    parser.add_argument("--output", default="吸音楔.csv")
    args = vars(parser.parse_args())
    output = args.pop("output")
    reflection = wedge_reflection(**args)
    write_frequency_table(output, args["frequencies"], {
        "|R|": abs(reflection), "位相_rad": np.angle(reflection),
        "吸音率": absorption_coefficient(reflection)}, frequency_fmt=".15g")
