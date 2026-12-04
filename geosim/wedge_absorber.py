"""吸音楔の垂直入射反射係数。佐藤・藤森・三浦（1979）、時間因子 exp(jωt)。"""

import argparse
from dataclasses import dataclass

import numpy as np
from numpy.polynomial.legendre import leggauss

from absorption import OCTAVE_RATIO, band_edges
from atmosphere import density, sound_velocity
from table import write_frequency_table


def _branch(square):
    root = np.sqrt(square + 0j)
    return np.where((root.real < 0) | ((root.real == 0) & (root.imag < 0)), -root, root)


PRANDTL = .71   # 空気のプラントル数（熱緩和の周波数の見積りに使う）


def relaxation_frequency_from_flow(flow_resistance, temperature=20.):
    """流れ抵抗から熱緩和の周波数 f_T [Hz] を見積もる。

    円管の細孔・空隙率 1 で熱的な透過率を粘性の透過率 η/σ と同じとみなした値
    f_T = σ/(2π ρ0 Pr)（Lafarge ら JASA 102(4), 1997 の式(30) で形状係数 M′→0）。
    σ=5300 で約 1 kHz（旧 EXE の固定値）。実際のグラスウールではこの半分程度の報告もある。
    """
    if flow_resistance <= 0:
        raise ValueError("流れ抵抗が 0 では熱緩和の周波数を見積もれません。"
                         "relaxation_frequency を数値で指定してください")
    return flow_resistance/(2*np.pi*density(temperature)*PRANDTL)


def _compressibility_ratio(f, thermal, relaxation_frequency, flow_resistance, temperature):
    """吸音材中の κ0/κ*（等温なら γ=1.4、断熱なら 1）。論文の式(2)。戻り値は (比, 使った f_T)。"""
    if thermal == "isothermal":
        if relaxation_frequency is not None:
            raise ValueError("relaxation_frequency は thermal='relaxation' のときだけ使います")
        return np.full(f.shape, 1.4+0j), None
    if thermal != "relaxation":
        raise ValueError("thermal は 'isothermal'（等温）か 'relaxation'（熱緩和）です")
    ft = (relaxation_frequency_from_flow(flow_resistance, temperature)
          if relaxation_frequency is None else float(relaxation_frequency))
    if not np.isfinite(ft) or ft <= 0:
        raise ValueError("熱緩和の周波数は正の数にしてください")
    x = 1j*f/ft
    # κ* = κ0 (1+jω/ωt)/(γ+jω/ωt) なので κ0/κ* = (γ+jω/ωt)/(1+jω/ωt)
    return (1.4 + x)/(1 + x), ft


def _fem_seeds(t, count, k, rx, ry, kr, refinement=4):
    """幅を半幅で無次元化。界面に節点を置いた線形要素で固有値の初期値を作る。

    要素数は片側 max(8, refinement×モード数)。粗いと高次モードの初期値がずれ、
    Newton 法が隣の根に落ちる（_section が細かくしてやり直す）。
    """
    cells = max(8, refinement * count)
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
        lhs[local] -= ((kr if material else 1) * k**2)[:, None, None] * weights
        mass[local] += inverse_x[:, None, None] * weights
    roots = np.linalg.eigvals(np.linalg.solve(mass, lhs))
    order = np.argsort(roots.real, axis=1)
    return np.take_along_axis(roots, order[:, :count], axis=1)


def _transverse(square, k, rx, ry, kr):
    """kr は吸音材中の κ0/κ*（等温なら 1.4）。"""
    return np.sqrt(-square - k**2 + 0j), np.sqrt(-square * ry/rx - kr*k**2*ry)


def _refine(t, seeds, k, rx, ry, kr):
    """式(9)に両側の cosh を掛け、tanh の極を避けて解く。"""
    def determinant(square):
        u, v = _transverse(square, k, rx, ry, kr)
        left = u*np.sinh(u*(1-t))*np.cosh(v*t)
        right = v/ry*np.sinh(v*t)*np.cosh(u*(1-t))
        return left + right, 1 + abs(left) + abs(right)

    square = seeds.copy()
    for _ in range(18):
        residual, scale = determinant(square)
        done = abs(residual) < 2e-12 * scale
        if done.all():
            if square.shape[1] > 1:
                others = ~np.eye(square.shape[1], dtype=bool)
                gaps = abs(square[:, :, None] - square[:, None, :])
                if np.any((gaps < 1e-7) & others):
                    raise ArithmeticError("異なる横モードが同じ固有値に収束しました")
                # 自分の初期値より他のモードの初期値に近い根は、隣の根へ飛んだもの（12-04。
                # 重ならずに黙って別の根に落ちる例があった）
                drift = abs(square[:, :, None] - seeds[:, None, :])
                own = np.diagonal(drift, axis1=1, axis2=2)
                if np.any(own[:, :, None] > np.where(others, drift, np.inf)):
                    raise ArithmeticError("横モードの固有値が隣のモードの根に移りました")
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


SEED_REFINEMENTS = (4, 8, 16)  # 固有値の初期値を作る要素数（モード数に掛ける倍率）。順に試す


def _section(t, modes, k, rx, ry, kr, half_width, averaged):
    transverse = np.arange(modes)*np.pi
    if averaged:
        # 式(12)。軸方向密度は調和平均、圧縮率は面積平均。
        effective = 1/(1-t+t/rx)
        gamma = _branch(-k**2*(1+(kr-1)*t)*effective)/half_width
        return _Section(1, gamma, None, None, effective, True)
    if t in (0, 1):
        square = transverse**2 - k**2 if t == 0 else rx/ry*transverse**2 - kr*rx*k**2
        return _Section(t, _branch(square)/half_width, None, None, rx, True)
    # 初期値の要素が粗いと、高次モードが隣のモードの根に収束する（止まる例と黙って別の根に
    # 落ちる例。6 モード以上・材料幅比 0.9 前後。12-04 トヨタ九州の 8k/10kHz、8 モード）。
    # 倍率 4 から始め（2 モードは要素 8 のままで従来と同じ）、根が飛んだら細かくしてやり直す。
    for refinement in SEED_REFINEMENTS:
        seeds = _fem_seeds(t, modes, k[:, 0], rx[:, 0], ry[:, 0], kr[:, 0], refinement)
        try:
            square = _refine(t, seeds, k, rx, ry, kr)
            break
        except ArithmeticError as error:
            failure = error
    else:
        raise failure
    u, v = _transverse(square, k, rx, ry, kr)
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


def _check_inputs(taper_length, base_length, air_length, width, cut_length=0.,
                  flow_resistance=0., ry_ratio=1., temperature=20., reference_plane=0.,
                  segments=20, modes=2):
    """計算と形状図で共通の入力検査。おかしな値は理由を告げて止める。"""
    lengths = np.array([taper_length, base_length, air_length, cut_length], float)
    others = np.array([width, flow_resistance, ry_ratio, temperature, reference_plane], float)
    if not np.all(np.isfinite(np.r_[lengths, others])):
        raise ValueError("寸法・流れ抵抗・温度・基準面に数でない値があります")
    if np.any(lengths < 0):
        raise ValueError("テーパ長・ベース長・空気層・切り落とし長は 0 以上にしてください")
    if width <= 0 or ry_ratio <= 0 or flow_resistance < 0 or temperature <= -273.15:
        raise ValueError("ベース幅・流れ抵抗比は正、流れ抵抗は 0 以上、"
                         "温度は絶対零度より上にしてください")
    if cut_length > 0 and taper_length == 0:
        raise ValueError("テーパ長が 0 なのに切り落とし長が指定されています")
    if taper_length + base_length + air_length <= 0:
        raise ValueError("楔の奥行きが 0 です")
    if any(not isinstance(n, (int, np.integer)) or n < 1 for n in (segments, modes)):
        raise ValueError("段数とモード数には正の整数を指定してください")


JAPANESE_FONTS = ("BIZ UDGothic", "BIZ UDPGothic", "Meiryo", "Yu Gothic", "MS Gothic",
                  "IPAGothic", "Noto Sans CJK JP", "Noto Sans JP")


def use_japanese_font():
    """図に日本語の書体を使う。すでに日本語の書体が指定されていれば触らない（帳票の rc_context など）。

    plots.use_japanese_font() は view_model_gui（PyVista）を読むので、吸音楔の画面と EXE では使わない
    （2026-12-03。EXE に VTK が入って大きくなるため）。
    """
    from matplotlib import font_manager, rcParams
    family = rcParams["font.family"]
    if any(name in JAPANESE_FONTS for name in ([family] if isinstance(family, str) else family)):
        return
    available = {f.name for f in font_manager.fontManager.ttflist}
    name = next((name for name in JAPANESE_FONTS if name in available), None)
    if name is not None:
        rcParams["font.family"] = [name]
        rcParams["axes.unicode_minus"] = False


def from_legacy_dimensions(TL, BL, AL, CL, W):
    """旧 EXE の寸法（TL＝切断前のテーパ長、CL＝先端の切り落とし長）を本モジュールの引数に直す。

    旧出力 11 件との照合で最も合った読み方（設計メモ「吸音楔の寸法と位相」）。
    旧表の FL は資料によって各寸法の和と合わないので使わない。
    """
    if CL > TL:
        raise ValueError(f"切り落とし長 CL={CL} が切断前のテーパ長 TL={TL} より長いです")
    return dict(taper_length=TL - CL, base_length=BL, air_length=AL,
                width=W, cut_length=CL)


def cut_length_from_width(taper_length, width, cut_width, *, legacy=False):
    """カット面の全幅から軸方向の切り落とし長を求める。旧 EXE 方式の長さは切断前。"""
    if not np.isfinite([width, cut_width]).all() or not 0 <= cut_width < width:
        raise ValueError("カット面の幅は 0 以上、ベース幅 W 未満にしてください")
    if cut_width > 0 and taper_length == 0:
        raise ValueError("テーパ長が 0 なのにカット面の幅が指定されています")
    return taper_length * (cut_width / (width if legacy else width - cut_width))


def _taper_fraction(taper_length, cut_length, position):
    """実前面から奥へ position [m] での材料半幅の比 t/a（計算と形状図で共通）。"""
    return (cut_length + position) / (cut_length + taper_length)


def wedge_reflection(frequencies, flow_resistance, taper_length, base_length, air_length,
                     width, cut_length=0, *, modes=2, segments=20, ry_ratio=1.,
                     temperature=20., reference_plane=0., method="modal",
                     thermal="isothermal", relaxation_frequency=None, with_absorption=False):
    """複素音圧反射係数（平面波＝鏡面方向の成分 R00）。長さは m、流れ抵抗は Pa·s/m²、周波数は Hz。

    with_absorption=True なら (R00, 吸音率) を返す。吸音率は入射側の空気中を伝わる
    すべての反射モードのパワーを引いた値。f ≥ c/W では楔の並びで斜めの反射波（回折）が
    生じ、1−|R00|² はその分まで吸音と数えてしまうため（2026-12-03 Astra の指摘）。
    伝わる反射モードがモード数の外に出る周波数（f ≥ modes·c/W）は理由を告げて止める。

    taper_length は残存テーパ長、cut_length は仮想先端から切った軸方向長。
    reference_plane は実前面から入射側への距離 [m]。method='average' は式(12)。
    thermal は吸音材の体積弾性率：'isothermal'（論文 3.3 節の等温・既定）か
    'relaxation'（論文の式(2) の熱緩和）。relaxation_frequency [Hz] を省くと流れ抵抗から
    見積もる（`relaxation_frequency_from_flow`）。旧 EXE に合わせるなら 1000・ry_ratio=1.2。
    """
    f = _check_frequencies(frequencies)
    _check_inputs(taper_length, base_length, air_length, width, cut_length,
                  flow_resistance, ry_ratio, temperature, reference_plane, segments, modes)
    if method not in ("average", "modal"):
        raise ValueError("計算法は modal または average です")
    averaged = method == "average"
    if averaged:
        modes = 1
    omega = 2*np.pi*f[:, None]
    half = width/2
    c = sound_velocity(temperature)
    k = omega/c
    limit = modes*c/width
    if np.any(f >= limit):
        raise ValueError(
            f"ベース幅 W={width*1000:g} mm では {limit:.0f} Hz 以上で、計算に入れていない斜めの"
            f"反射波（{modes} 次以上の回折モード）が伝わります。周波数の上限を {limit:.0f} Hz 未満にするか、"
            "モード数を増やしてください")
    loss = flow_resistance/(omega*density(temperature))
    rx, ry = 1.5-1j*loss, 1.5-1j*loss*ry_ratio
    kr = _compressibility_ratio(f, thermal, relaxation_frequency, flow_resistance,
                                temperature)[0][:, None]
    layers = []
    if taper_length:
        for midpoint in (np.arange(segments)+.5)/segments:
            fraction = _taper_fraction(taper_length, cut_length, taper_length*midpoint)
            layers.append((fraction, taper_length/segments))
    if base_length:
        layers.append((1, base_length))
    if air_length:
        layers.append((0, air_length))
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        sections = [_section(t, modes, k*half, rx, ry, kr, half, averaged)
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
        reflected = _reflected_power(load[:, :, 0], sections[0].gamma, k[:, 0])
    if not np.isfinite(result).all():
        raise ArithmeticError("吸音楔の反射係数に非有限値があります")
    if with_absorption:
        return result, 1 - reflected
    return result


def _reflected_power(amplitudes, gamma, k):
    """平面波の入射パワーで割った、入射側の空気中を伝わる反射モードのパワーの和。

    空気側のモード分布は cos(mπy/a)（a＝半幅）で、幅方向の 2 乗平均は m=0 で 1、m≥1 で 1/2。
    伝わるモード（γ が純虚数 jβ）のパワーは |b_m|² (β_m/k) × その平均。減衰するモードは運ばない。
    """
    beta = np.where(abs(gamma.real) <= 1e-9*abs(gamma), gamma.imag, 0.)
    weight = np.where(np.arange(gamma.shape[1]) == 0, 1., .5)
    return np.sum(abs(amplitudes)**2 * beta/k[:, None] * weight, axis=1)


def _check_frequencies(frequencies):
    f = np.atleast_1d(np.asarray(frequencies, float))
    if f.ndim != 1 or not f.size or np.any(f <= 0) or not np.all(np.isfinite(f)):
        raise ValueError("周波数の指定を確認してください")
    return f


BAND_SAMPLE_COUNT = 21


def band_reflection(centres, flow_resistance, taper_length, base_length, air_length,
                    width, cut_length=0., *, band_width="1/3", points=BAND_SAMPLE_COUNT, **options):
    """呼び中心周波数ごとに（帯域反射振幅、帯域吸音率）を返す。

    IEC 61260-1 の帯域端を含め、対数等間隔の点で |R|² を平均する（帯域反射振幅＝√平均）。
    帯域吸音率は各点の吸音率（全反射モードのパワーから求めたもの）の平均。
    """
    centres = _check_frequencies(centres)
    if not isinstance(points, (int, np.integer)) or points < 2:
        raise ValueError("帯域平均の点数は 2 以上の整数にしてください")
    lower, upper = band_edges(centres, band_width)
    energy, absorbed = [], []
    batch_size = max(1, 128 // points)
    for start in range(0, len(centres), batch_size):
        end = start + batch_size
        frequencies = np.geomspace(lower[start:end], upper[start:end], points, axis=1)
        reflection, alpha = wedge_reflection(
            frequencies.ravel(), flow_resistance, taper_length, base_length, air_length, width,
            cut_length, with_absorption=True, **options)
        energy.extend(np.mean(abs(reflection.reshape(frequencies.shape))**2, axis=1))
        absorbed.extend(np.mean(alpha.reshape(frequencies.shape), axis=1))
    return np.sqrt(np.asarray(energy)), np.asarray(absorbed)


def frequency_grid(f_min, f_max, divisions=24):
    """両端を含む対数周波数列。刻みは 1/divisions オクターブ（IEC の周波数比）。"""
    f_min, f_max = _check_frequencies([f_min, f_max])
    if f_max < f_min:
        raise ValueError("周波数の上限は下限以上にしてください")
    if f_min == f_max:
        return np.array([f_min])
    if not isinstance(divisions, (int, np.integer)) or divisions < 1:
        raise ValueError("オクターブの分割数は正の整数にしてください")
    steps = int(np.ceil(divisions * (np.log(f_max) - np.log(f_min)) / np.log(OCTAVE_RATIO)))
    grid = f_min * OCTAVE_RATIO ** (np.arange(steps) / divisions)
    return np.r_[grid[grid < f_max], f_max]


def cutoff_frequency(flow_resistance, taper_length, base_length, air_length, width,
                     cut_length=0., *, f_min=10., f_max=1000., **options):
    """1/96 オクターブ刻みで最初に |R| < 0.1 となる周波数 [Hz]。未到達なら None。

    探索の下限ですでに 0.1 を下回るときは、下限を 1/10 ずつ下げて横切る点を探す
    （下限をそのまま fc と言わない。2026-12-03 Astra の指摘）。1 Hz でも下回るなら 1.0 を返す。
    """
    if f_min > 1:
        first = wedge_reflection([f_min], flow_resistance, taper_length, base_length,
                                 air_length, width, cut_length, **options)
        if abs(first[0]) < .1:
            return cutoff_frequency(flow_resistance, taper_length, base_length, air_length,
                                    width, cut_length, f_min=max(1., f_min/10), f_max=f_min,
                                    **options)
    frequencies = frequency_grid(f_min, f_max, divisions=96)
    for start in range(0, len(frequencies), 128):
        chunk = frequencies[start:start+128]
        reflection = wedge_reflection(chunk, flow_resistance, taper_length,
                                      base_length, air_length, width, cut_length, **options)
        below = np.flatnonzero(abs(reflection) < .1)
        if below.size:
            return float(chunk[below[0]])
    return None


def plot_wedge_shape(filename, taper_length, base_length, air_length, width, cut_length=0.,
                     *, flow_resistance=None, ry_ratio=1., modes=2, segments=20,
                     reference_plane=0., show_segments=True, title=None,
                     thermal="isothermal", relaxation_frequency=None, temperature=20.):
    """入力した楔の側面図を寸法入りで PNG に描く。"""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    fig = Figure(figsize=(12, 6.5), facecolor="white")
    FigureCanvasAgg(fig)
    draw_wedge_shape(fig.add_axes((.03, .04, .94, .89)), taper_length, base_length, air_length, width, cut_length,
                     flow_resistance=flow_resistance, ry_ratio=ry_ratio, modes=modes,
                     segments=segments, reference_plane=reference_plane, show_segments=show_segments,
                     title=title, thermal=thermal, relaxation_frequency=relaxation_frequency,
                     temperature=temperature)
    fig.savefig(filename, dpi=150)
    return filename


def shape_notes(taper_length, *, flow_resistance=None, ry_ratio=1., modes=2, segments=20,
                thermal="isothermal", relaxation_frequency=None, temperature=20., **_):
    """形状図に添える計算条件の注記（行のリスト）。PNG と GUI で同じ文面を使う。"""
    ft = _compressibility_ratio(np.ones(1), thermal, relaxation_frequency,
                                flow_resistance or 0., temperature)[1]
    notes = [f"流れ抵抗 {flow_resistance:g} Pa·s/m²" if flow_resistance is not None else None,
             f"r_y/r_x = {ry_ratio:.3g}" if ry_ratio != 1 else "等方（r_y = r_x）",
             ("体積弾性率：等温" if ft is None else
              f"体積弾性率：熱緩和 f_T = {ft:.0f} Hz"
              + ("（流れ抵抗から）" if relaxation_frequency is None else "")),
             (f"テーパ {segments} 段の階段近似（青線）・{modes} モード" if taper_length
              else f"{modes} モード")]
    return [n for n in notes if n]


def draw_wedge_shape(ax, taper_length, base_length, air_length, width, cut_length=0.,
                     *, flow_resistance=None, ry_ratio=1., modes=2, segments=20,
                     reference_plane=0., show_segments=True, title=None,
                     thermal="isothermal", relaxation_frequency=None, temperature=20.,
                     show_notes=True, ridges=1, fontsize=8):
    """入射を上にした等倍断面に、幅と奥行きの寸法を添える。"""
    _check_inputs(taper_length, base_length, air_length, width, cut_length,
                  flow_resistance or 0., ry_ratio, temperature, reference_plane, segments, modes)
    from matplotlib.font_manager import FontProperties
    from matplotlib.backends.backend_agg import RendererAgg
    from matplotlib.patches import Polygon, Rectangle

    use_japanese_font()
    T, B, A, C, W = (1000*v for v in (taper_length, base_length, air_length, cut_length, width))
    R = 1000*reference_plane
    depth, pitch = T + B + A, W * ridges
    half = W/2
    tip = half*_taper_fraction(taper_length, cut_length, 0.) if T else half
    centres = (np.arange(ridges) + .5) * W
    centre = centres[ridges // 2]

    # 図面上の間隔は pt で確保し、実寸 mm の断面だけを等倍で拡縮する。
    pixels_to_points = 72 / ax.figure.dpi
    page_w, page_h = ax.bbox.width * pixels_to_points, ax.bbox.height * pixels_to_points
    renderer = RendererAgg(1, 1, 72)
    font = FontProperties(size=fontsize)

    def text_width(value):
        return renderer.get_text_width_height_descent(value, font, ismath=False)[0]

    row = fontsize + 8
    unit, phase = "（単位：mm）", "位相の基準面"
    phase_vertical = page_w < 245 and depth/pitch > .65 and R >= 0
    right_margin = 3*fontsize if phase_vertical else max(text_width(unit), text_width(phase)) + 11
    left_margin = 5*fontsize + 6
    bottom_margin = fontsize * (4 if show_notes else 2) + 5
    # 外にある位相面・仮想先端も描画に含める。
    high, low = max(C, R), min(-depth, R)
    top_margin = (2 + bool(C) + (ridges > 1))*row + 5
    scale = min(max(1, page_w - left_margin - right_margin)/pitch,
                max(1, page_h - top_margin - bottom_margin)/(high - low))
    origin_x = (page_w - (pitch*scale + left_margin + right_margin))/2 + left_margin
    origin_y = (page_h - ((high-low)*scale + top_margin + bottom_margin))/2 + bottom_margin - low*scale

    def x_at(value):
        return origin_x + value*scale

    def y_at(value):
        return origin_y + value*scale

    def stroke(xs, ys, **style):
        return ax.plot(xs, ys, **style)[0]

    def profile(xs, ys, **style):
        return stroke([x_at(x) for x in xs], [y_at(y) for y in ys], **style)

    def label(x, y, value, **style):
        ax.text(x, y, value, fontsize=fontsize, **style)

    def dimension(xs, ys, extension=False):
        stroke(xs, ys, color="#909599" if extension else "#484e53",
               lw=.45 if extension else .65, gid="wedge_dimension")

    def tick(x, y):
        dimension([x-1.7, x+1.7], [y-1.7, y+1.7])

    ink, red = "#594521", "#913f39"
    left, right = x_at(0), x_at(pitch)
    wall_y = y_at(-depth)
    width_extensions, width_labels = [], []
    outline = [(0, -T-B), (0, -T)]
    for ridge in centres:
        outline.extend(((ridge-tip, 0), (ridge+tip, 0), (ridge+half, -T)))
    outline.append((pitch, -T-B))
    if ridges > 1:
        ax.add_patch(Rectangle((x_at(centre-half), wall_y), W*scale, y_at(high)-wall_y,
                               fc="#edf3f7", ec="none", zorder=0))
    if T or B:
        ax.add_patch(Polygon([(x_at(x), y_at(y)) for x, y in outline], closed=True,
                             facecolor="#e5cca1", edgecolor=ink, linewidth=.9,
                             gid="wedge_outline", zorder=2))
    if C:
        profile([centre-tip, centre, centre+tip], [0, C, 0], ls="--",
                color="#a7977d", lw=.55)
    if show_segments and T:
        edges = np.linspace(0, T, segments + 1)
        for x0, x1 in zip(edges[:-1], edges[1:]):
            h = half*_taper_fraction(taper_length, cut_length, (x0 + x1)/2000)
            for side in (centre-h, centre+h):
                profile([side, side], [-x0, -x1], color="#7095b4", lw=.5, alpha=.65, zorder=3)
            profile([centre-half, centre+half], [-x1, -x1],
                    color="#7095b4", lw=.3, alpha=.25, zorder=3)
    if A:
        ax.add_patch(Rectangle((left, wall_y), pitch*scale, A*scale, fc="white",
                               ec="#888", lw=.65, ls=":", gid="wedge_outline"))
    ax.add_patch(Rectangle((left, wall_y-5), pitch*scale, 5, fc="white", ec="#333",
                           hatch="////", lw=.65, gid="wedge_outline", zorder=2))
    if T or B:
        material_y = -T-B/2 if B*scale >= fontsize+2 else -.76*T
        label(x_at(centre), y_at(material_y), "吸音材", color=ink, ha="center", va="center",
              bbox=dict(fc="#e5cca1", ec="none", pad=.6), zorder=5)
        width_labels.append((x_at(centre)-1.6*fontsize, x_at(centre)+1.6*fontsize,
                             y_at(material_y)-.6*fontsize, y_at(material_y)+.6*fontsize))
    label(right+5, wall_y-2.5, "剛壁", va="center")
    phase_y = y_at(R)
    stroke([left, right+6], [phase_y]*2, color=red, lw=.65, ls="-.", zorder=4)
    if phase_vertical:
        label(right+8, phase_y-2, phase, color=red, rotation=-90, rotation_mode="anchor",
              ha="left", va="bottom")
    else:
        label(right+8, phase_y-2, phase, color=red, va="top")
    label(right+right_margin-3, y_at(low)-10, unit, ha="right", va="top")

    def width_dimension(start, end, y, source_y, value):
        x0, x1 = x_at(start), x_at(end)
        dimension([x0, x1], [y, y])
        for x in (x0, x1):
            width_extensions.append((x, source_y+2, y+2))
            tick(x, y)
        half_text = text_width(value)/2
        centre_x = np.clip((x0+x1)/2, half_text+2, page_w-half_text-2)
        label(centre_x, y+4, value, ha="center", va="bottom")
        width_labels.append((centre_x-half_text-2, centre_x+half_text+2, y+3, y+7+fontsize))

    level = y_at(high) + 8
    if C:
        width_dimension(centre-tip, centre+tip, y_at(0)+5, y_at(0),
                        f"カット面の幅 {2*tip:.4g}")
        level = max(level, y_at(0)+5+row)
    if ridges == 1:
        width_dimension(0, W, level, y_at(-T), f"ブロック幅 W {W:.6g}")
    else:
        width_dimension(0, W, level, y_at(-T), f"W {W:.6g}")
        width_dimension(0, pitch, level+row, y_at(-T), f"ブロック幅 {pitch:.6g}")
        level += row
    # 下段の寸法値をまたぐ補助線は、文字の箇所だけ切る。
    for x, start, end in width_extensions:
        for left_text, right_text, lo, hi in sorted(width_labels, key=lambda bounds: bounds[2]):
            if left_text <= x <= right_text and start < hi and lo < end:
                if start < lo:
                    dimension([x, x], [start, lo], extension=True)
                start = hi
        if start < end:
            dimension([x, x], [start, end], extension=True)
    # 矢印と注記は幅寸法の上に置く。
    incident_x = x_at(centre)
    ax.annotate("", (incident_x, level+row-2), (incident_x, level+row+12),
                arrowprops=dict(arrowstyle="-|>", color=red, lw=.95, shrinkA=0, shrinkB=0))
    label(incident_x+5, level+row+6, "入射", color=red, va="center")

    # 左の寸法線を直列につなぐ。短い区間だけ隣の列へ短く引き出す。
    chain_x, total_x = left-9, left-4*fontsize
    intervals = [(T+B, depth, "空気層", A), (T, T+B, "ベース", B), (0, T, "テーパ", T),
                 (-C, 0, "切り落とし", C)]
    short_top = 0
    for start, end, name, value in intervals:
        if not value:
            continue
        lo, hi = y_at(-end), y_at(-start)
        mid = (lo+hi)/2
        dimension([chain_x]*2, [lo, hi])
        for y in (lo, hi):
            dimension([chain_x-2, left-2], [y]*2, extension=True)
            tick(chain_x, y)
        number = f"{value:.6g}"
        caption = f"{name} {number}"
        if hi-lo >= text_width(caption)+4:
            label(chain_x-5, mid, caption, rotation=90, rotation_mode="anchor", ha="center", va="bottom")
        elif hi-lo >= text_width(number)+4:
            label(chain_x-5, mid, number, rotation=90, rotation_mode="anchor", ha="center", va="bottom")
        else:
            # 短い区間は数値を横書きにし、隣接するときだけ引き出しを傾ける。
            position = max(mid, short_top+fontsize+2)
            dimension([chain_x-2, chain_x-5], [mid, position])
            label(chain_x-7, position, number, ha="right", va="center")
            short_top = position
    dimension([total_x]*2, [wall_y, y_at(0)])
    for y in (wall_y, y_at(0)):
        dimension([total_x-2, total_x+1], [y]*2, extension=True)
        tick(total_x, y)
    label(total_x-3, (wall_y+y_at(0))/2, f"全奥行き {depth:.6g}", rotation=90, rotation_mode="anchor",
          ha="center", va="bottom")

    if show_notes:
        notes = shape_notes(taper_length, flow_resistance=flow_resistance, ry_ratio=ry_ratio,
                            modes=modes, segments=segments, thermal=thermal,
                            relaxation_frequency=relaxation_frequency, temperature=temperature)
        label(page_w/2, 2, "　／　".join(notes), ha="center", va="bottom", wrap=True)
    ax.set_title(title or "吸音楔の形状（断面図）", fontsize=10)
    ax.set(xlim=(0, page_w), ylim=(0, page_h))
    ax.axis("off")
    return ax


def absorption_coefficient(reflection):
    """平面波成分だけから見た垂直入射吸音率 1−|R00|²。

    f < c/W（斜めの反射波が無い範囲）でだけ正しい。それより上は
    `wedge_reflection(..., with_absorption=True)` の吸音率を使う。
    """
    return 1 - np.abs(reflection)**2


if __name__ == "__main__":
    import os
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("flow_resistance", "taper_length", "base_length", "air_length", "width"):
        parser.add_argument(name, type=float)
    parser.add_argument("frequencies", type=float, nargs="+")
    parser.add_argument("--cut-length", type=float, default=0.)
    parser.add_argument("--reference-plane", type=float, default=0.)
    parser.add_argument("--ry-ratio", type=float, default=1.)
    parser.add_argument("--thermal", choices=("isothermal", "relaxation"), default="isothermal",
                        help="体積弾性率：isothermal＝等温（既定）、relaxation＝熱緩和")
    parser.add_argument("--relaxation-frequency", type=float, default=None,
                        help="熱緩和の周波数 f_T [Hz]（省略時は流れ抵抗から。旧 EXE は 1000）")
    parser.add_argument("--legacy", action="store_true",
                        help="テーパ長を旧 EXE の TL（切断前）として読む（残存＝TL−CL）")
    parser.add_argument("--no-figure", action="store_true", help="形状図を書かない")
    parser.add_argument("--output", default="吸音楔.csv")
    args = vars(parser.parse_args())
    output = args.pop("output")
    figure = not args.pop("no_figure")
    if args.pop("legacy"):
        args.update(from_legacy_dimensions(args["taper_length"], args["base_length"],
                                           args["air_length"], args["cut_length"],
                                           args["width"]))
    reflection, absorption = wedge_reflection(**args, with_absorption=True)
    write_frequency_table(output, args["frequencies"], {
        "|R|": abs(reflection), "位相_rad": np.angle(reflection),
        "吸音率": absorption}, frequency_fmt=".15g")
    if figure:
        shape = os.path.splitext(output)[0] + "_形状.png"
        plot_wedge_shape(shape, args["taper_length"], args["base_length"], args["air_length"],
                         args["width"], args["cut_length"],
                         flow_resistance=args["flow_resistance"], ry_ratio=args["ry_ratio"],
                         reference_plane=args["reference_plane"], thermal=args["thermal"],
                         relaxation_frequency=args["relaxation_frequency"])
        print(f"[楔] 形状図 → {shape}")
