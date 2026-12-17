"""下絵（受領した元の 3D データ）を、**室内から見える面だけ**に絞る（2026-12-17）。

利用者の要望「参照する 3D モデルの方を、空間内部に近いラインのみを表示する、みたいなこと
できますか。解析用モデルを考えると、部屋内ラインを検討するのが一番。そこの情報だけほしい」から。

受領データは壁の裏・躯体・壁の中の下地まで入っている。解析用モデルに要るのは
**室内側の仕上げの面**だけなので、「室内に立って見える面」だけを残す。

## 決め方

1. **視点**：解析用モデル（閉じた面の集まり）の**内側**に、`spacing` [m] の格子で点を置く。
   モデルの面から `clearance` [m] より近い点は使わない（解析用モデルは簡略化してあるので、
   面のすぐそばは本物の壁の裏側かもしれない）。
2. **見えるか**：下絵の三角形ごとに、重心と「重心と各頂点の中ほど」の 4 点を調べる。
   その点から近い順に `neighbours` 個の視点へ線を引き、**ほかの下絵にさえぎられない線が
   1 本でもあれば「見える」**。大きな面は一部だけ見えていても残る。

★両面（表と裏）のデータは、室内側の面だけが残る。★下絵に隙間があると、その奥の面も
「見える」に入る（漏れる側に倒してある。足りないより多い方が、形を検討するには安全）。

## 使い方（`geosim/` を cwd に）

    python underlay_filter.py 下絵.npz モデル.dxf --unit mm -o 下絵_室内側.npz

下絵は `.npz`（`triangles` (N,3,3) [m]）。出力も同じ形で、`face_builder.py --underlay` に渡せる。
"""

import os

import numpy as np

DEFAULT_SPACING = 3.0           # 視点の格子の間隔 [m]
DEFAULT_CLEARANCE = 1.0         # 視点をモデルの面から離す距離 [m]
DEFAULT_NEIGHBOURS = 12         # 三角形 1 枚につき試す視点の数（近い順）
START_OFFSET = 0.002            # 線の出発点を面から浮かす距離 [m]（自分自身に当てない）


def _poly(triangles):
    import pyvista as pv

    triangles = np.asarray(triangles, dtype=float).reshape(-1, 3, 3)
    count = len(triangles)
    cells = np.c_[np.full(count, 3), np.arange(3 * count).reshape(count, 3)]
    return pv.PolyData(triangles.reshape(-1, 3), faces=cells.ravel().astype(np.int64))


def inside_mask(triangles, points, chunk=2000):
    """`points` (K,3) が閉じた面 `triangles` (M,3,3) の内側か (K,)。

    真上へ線を伸ばして、面を奇数回くぐれば内側。★面が閉じていなければ当てにならない
    （呼ぶ側で確かめる）。
    """
    t = np.asarray(triangles, dtype=float).reshape(-1, 3, 3)
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    # ★点をごくわずか（0.6 µm ほど）横へずらして数える。点が面の辺や対角線のちょうど真下に
    #   あると、両側の三角形を 2 回くぐったことになって内外が逆になる
    points = points + np.array([6.180339887e-7, 4.142135624e-7, 0.0])
    a, b, c = t[:, 0], t[:, 1], t[:, 2]
    det = (b[:, 1] - c[:, 1]) * (a[:, 0] - c[:, 0]) + (c[:, 0] - b[:, 0]) * (a[:, 1] - c[:, 1])
    ok = np.abs(det) > 1.0e-12                  # 鉛直の面は真上への線と交わらない
    safe = np.where(ok, det, 1.0)
    inside = np.zeros(len(points), dtype=bool)
    for start in range(0, len(points), chunk):
        p = points[start:start + chunk]
        dx = p[:, None, 0] - c[None, :, 0]
        dy = p[:, None, 1] - c[None, :, 1]
        u = ((b[:, 1] - c[:, 1]) * dx + (c[:, 0] - b[:, 0]) * dy) / safe
        v = ((c[:, 1] - a[:, 1]) * dx + (a[:, 0] - c[:, 0]) * dy) / safe
        w = 1.0 - u - v
        z = u * a[:, 2] + v * b[:, 2] + w * c[:, 2]
        hit = ok & (u >= 0.0) & (v >= 0.0) & (w >= 0.0) & (z > p[:, None, 2])
        inside[start:start + chunk] = hit.sum(axis=1) % 2 == 1
    return inside


def interior_viewpoints(model_triangles, spacing=DEFAULT_SPACING,
                        clearance=DEFAULT_CLEARANCE):
    """解析用モデルの内側に置く視点 (K,3)。面から `clearance` より近い点は外す。"""
    import pyvista as pv

    t = np.asarray(model_triangles, dtype=float).reshape(-1, 3, 3)
    if not len(t):
        raise ValueError("解析用モデルに面がありません。視点を置けません")
    spacing = float(spacing)
    if spacing <= 0.0:
        raise ValueError(f"視点の間隔は正の数にしてください: {spacing}")
    lo, hi = t.reshape(-1, 3).min(axis=0), t.reshape(-1, 3).max(axis=0)
    # 格子は半端な位置から始める（面の辺・頂点の真下に点が乗ると、内外の判定が割れる）
    axes = [np.arange(lo[k] + spacing * 0.3713, hi[k], spacing) for k in range(3)]
    grid = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3)
    grid = grid[inside_mask(t, grid)]
    if len(grid) and clearance > 0.0:
        cloud = pv.PolyData(grid).compute_implicit_distance(_poly(t))
        grid = grid[np.abs(np.asarray(cloud["implicit_distance"])) >= float(clearance)]
    if not len(grid):
        raise ValueError(
            "解析用モデルの内側に視点を置けませんでした（モデルが閉じていないか、"
            f"間隔 {spacing} m・面からの距離 {clearance} m が室に対して大きすぎます）")
    return grid


def visible_mask(triangles, viewpoints, neighbours=DEFAULT_NEIGHBOURS, progress=None):
    """下絵の三角形 (N,3,3) のうち、視点のどれかから見えるもの (N,) の真偽。"""
    from scipy.spatial import cKDTree
    from vtkmodules.vtkCommonCore import reference
    from vtkmodules.vtkCommonDataModel import vtkStaticCellLocator

    triangles = np.asarray(triangles, dtype=float).reshape(-1, 3, 3)
    viewpoints = np.asarray(viewpoints, dtype=float).reshape(-1, 3)
    if not len(viewpoints):
        raise ValueError("視点がありません")
    if not len(triangles):
        return np.zeros(0, dtype=bool)
    surface = _poly(triangles)
    locator = vtkStaticCellLocator()
    locator.SetDataSet(surface)
    locator.BuildLocator()
    tree = cKDTree(viewpoints)
    k = int(min(max(1, neighbours), len(viewpoints)))
    centre = triangles.mean(axis=1)
    # 調べる点：重心と、重心と各頂点の中ほど（大きな面の一部だけ見えるときのため）
    samples = np.concatenate([centre[:, None, :],
                              (centre[:, None, :] + triangles) / 2.0], axis=1)   # (N,4,3)
    _, nearest = tree.query(centre, k=k)
    nearest = np.asarray(nearest).reshape(len(triangles), k)
    t, sub = reference(0.0), reference(0)
    x, pcoords = [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]
    visible = np.zeros(len(triangles), dtype=bool)
    for i in range(len(triangles)):
        if progress is not None and i % 20000 == 0:
            progress(i, len(triangles))
        targets = viewpoints[nearest[i]]
        for sample in samples[i]:
            for target in targets:
                way = target - sample
                length = float(np.linalg.norm(way))
                if length <= START_OFFSET:
                    visible[i] = True
                    break
                start = sample + way * (START_OFFSET / length)
                if not locator.IntersectWithLine(start, target, 1.0e-9, t, x, pcoords, sub):
                    visible[i] = True
                    break
            if visible[i]:
                break
    return visible


def interior_only(underlay_triangles, model_triangles, spacing=DEFAULT_SPACING,
                  clearance=DEFAULT_CLEARANCE, neighbours=DEFAULT_NEIGHBOURS,
                  progress=None):
    """下絵を室内から見える面だけに絞る。→ (残す三角形の真偽 (N,), 視点 (K,3))"""
    viewpoints = interior_viewpoints(model_triangles, spacing, clearance)
    return visible_mask(underlay_triangles, viewpoints, neighbours, progress), viewpoints


def main():
    import argparse

    import read_dxffile as rd

    p = argparse.ArgumentParser(
        description="下絵（受領した元の 3D データ）を、室内から見える面だけに絞る")
    p.add_argument("underlay", help="下絵（.npz。triangles (N,3,3) [m]）")
    p.add_argument("model", help="解析用モデルの DXF（閉じていること。視点を内側に置く）")
    p.add_argument("--unit", help="モデルの単位（mm / m など。省略すると図面から判定）")
    p.add_argument("-o", "--output", required=True, help="書き出す .npz（すでにあれば書かない）")
    p.add_argument("--spacing", type=float, default=DEFAULT_SPACING,
                   help=f"視点の間隔 [m]（既定 {DEFAULT_SPACING}）")
    p.add_argument("--clearance", type=float, default=DEFAULT_CLEARANCE,
                   help=f"視点をモデルの面から離す距離 [m]（既定 {DEFAULT_CLEARANCE}）")
    p.add_argument("--neighbours", type=int, default=DEFAULT_NEIGHBOURS,
                   help=f"三角形 1 枚につき試す視点の数（既定 {DEFAULT_NEIGHBOURS}）")
    a = p.parse_args()

    if os.path.exists(a.output):
        raise SystemExit(f"[underlay_filter] すでにあるので書きません: {a.output}")
    import face_builder as fb

    underlay = fb.load_underlay(a.underlay)
    model = rd.read_model(a.model, unit=a.unit, orient_normals="auto", verbose=False)
    triangles = np.array([face.vertexes for face in model.mesh], dtype=float)
    if not model.is_closed:
        print("[underlay_filter] ★注意: 解析用モデルが閉じていません。"
              "内側・外側の判定が当てにならず、視点が室の外に出ることがあります")
    try:
        keep, viewpoints = interior_only(
            underlay, triangles, a.spacing, a.clearance, a.neighbours,
            progress=lambda i, n: print(f"[underlay_filter]   {i:,} / {n:,} 枚"))
    except ValueError as error:
        raise SystemExit(f"[underlay_filter] {error}")
    np.savez_compressed(a.output, triangles=underlay[keep].astype(np.float32))
    print(f"[underlay_filter] 視点 {len(viewpoints):,} 個、下絵 {len(underlay):,} 枚 → "
          f"室内から見える {int(keep.sum()):,} 枚（{keep.mean() * 100:.0f}%）")
    print(f"[underlay_filter] 書き出し: {a.output}")


if __name__ == "__main__":
    main()
