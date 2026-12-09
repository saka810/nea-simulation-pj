"""水平・垂直の相対レベル表を、音源.xlsx が参照する完全角度格子へ変換する。"""
import argparse
import csv

import numpy as np


def read_cut(path, horizontal):
    with open(path, encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream)
        header = next(reader, [])
        if len(header) < 2 or header[0] != "angle_deg":
            raise ValueError(f"{path}: angle_deg, 帯域… の見出しが必要です")
        bands = list(map(float, header[1:]))
        rows = np.asarray([list(map(float, row)) for row in reader if row])
    if (rows.ndim != 2 or rows.shape[1] != len(header) or not np.isfinite(rows).all()
            or not np.isfinite(bands).all() or min(bands) <= 0 or len(set(bands)) != len(bands)):
        raise ValueError(f"{path}: 角度・帯域・レベルの数値を確認してください")
    angles, levels = rows[:, 0], rows[:, 1:]
    unsigned_circle = angles.min() >= 0 and angles.max() > 180
    if unsigned_circle:
        if angles.max() > 360:
            raise ValueError(f"{path}: 全周表の角度は 360 度までです")
        angles = np.where(angles > 180, angles - 360, angles)
    limit = 180 if horizontal or max(abs(angles)) > 90 else 90
    if max(abs(angles)) > 180:
        raise ValueError(f"{path}: 角度が範囲外です")
    if not np.any(angles == 0) or not np.allclose(levels[angles == 0], 0, atol=1e-6):
        raise ValueError(f"{path}: 軸上 0 度を全帯域 0 dB にしてください")
    if (angles >= 0).all() or (angles <= 0).all():
        if not horizontal and limit == 180 and max(abs(angles)) < 180:
            raise ValueError(f"{path}: 90 度を超える片側の垂直表には真後ろの 180 度が必要です")
        print(f"{path}: 片側の測定値を 0 度軸について対称と仮定します")
        mask = angles != 0
        angles, levels = np.r_[angles, -angles[mask]], np.vstack((levels, levels[mask]))
    if limit == 180:
        if not horizontal:
            circle = np.unique(angles % 360)
            gaps = np.diff(np.r_[circle, circle[0] + 360])
            if max(gaps) > 90 + 1e-8:
                raise ValueError(f"{path}: 垂直表に 90 度を超える未測定区間があり、全周を補間できません")
            if not np.allclose(gaps, gaps[0]):
                print(f"{path}: 全周の垂直表を不等間隔として補間します（最大間隔 {max(gaps):g} 度）")
        back = abs(angles) == 180
        if np.any(back):
            if not np.allclose(levels[back], levels[back][0]):
                raise ValueError(f"{path}: −180 度と 180 度の値が一致しません")
            angles, levels = np.r_[angles, -180, 180], np.vstack((levels, levels[back][:1], levels[back][:1]))
        elif angles.min() < 0 < angles.max():
            gaps = np.diff(np.unique(angles))
            if 360 - np.ptp(angles) > max(gaps) + 1e-8:
                raise ValueError(f"{path}: 背面の角度範囲が不足しています")
            # 周期表では最後と最初の測定角をまたいで補間する。
            hi, lo = angles.argmax(), angles.argmin()
            angles, levels = np.r_[angles, angles[hi]-360, angles[lo]+360], np.vstack(
                (levels, levels[hi], levels[lo]))
    if angles.min() > -limit or angles.max() < limit:
        raise ValueError(f"{path}: ±{limit} 度までのデータが必要です")
    unique, first = np.unique(angles, return_index=True)
    if not all(np.allclose(levels[angles == a], levels[i]) for a, i in zip(unique, first)):
        raise ValueError(f"{path}: 同じ角度に異なるレベルがあります")
    return unique, levels[first], bands


def convert(horizontal, vertical, output, step=5, method="orthogonal"):
    if method != "orthogonal" or not np.isfinite(step) or step <= 0 or not np.isclose(
            90 / step, round(90 / step)) or round(90 / step) < 1:
        raise ValueError("方式は orthogonal、刻みは 90 度を等分する正の値です")
    h, hl, bands = read_cut(horizontal, True)
    v, vl, vb = read_cut(vertical, False)
    if set(bands) != set(vb):
        raise ValueError("水平・垂直の帯域が一致しません")
    az, el = np.meshgrid(np.arange(4*round(90/step))*step,
                         np.linspace(-90, 90, 2*round(90/step)+1), indexing="ij")
    a, e = np.radians(az.ravel()), np.radians(el.ravel())
    x, y, z = np.cos(a)*np.cos(e), np.sin(a)*np.cos(e), np.sin(e)
    theta = np.degrees(np.arccos(np.clip(x, -1, 1)))
    weight = np.divide(z*z, y*y + z*z, out=np.zeros_like(z), where=y*y + z*z > 1e-20)
    out = [az.ravel(), el.ravel()]
    full_vertical = v[-1] > 90
    for i, f in enumerate(bands):
        rear = np.interp(180, h, hl[:, i])
        lateral = np.interp(np.copysign(theta, y), h, hl[:, i])
        angles, levels = v, vl[:, vb.index(f)]
        if full_vertical:
            difference = abs(np.interp(180, angles, levels) - rear)
            if difference > 1:
                print(f"真後ろの水平・垂直の差は {f:g} Hz で {difference:g} dB です。軸上は水平値を使います")
        else:
            angles, levels = np.r_[-180, v, 180], np.r_[rear, levels, rear]
        vertical_level = np.interp(np.copysign(theta, z), angles, levels)
        out.append((1-weight)*lateral + weight*vertical_level)
    with open(output, "w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["azimuth_deg", "elevation_deg", *bands])
        writer.writerows(np.column_stack(out))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("horizontal", "vertical", "output"):
        parser.add_argument(key)
    parser.add_argument("--step", type=float, default=5)
    parser.add_argument("--method", choices=["orthogonal"], default="orthogonal")
    convert(**vars(parser.parse_args()))

