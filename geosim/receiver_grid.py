"""面内座標で受音点を生成する。入力ファイルは水平断面を指定する。"""
import csv
import json
from pathlib import Path

import numpy as np

from mode_shape import section_segments
from read_dxffile import _count_crossings, ENCLOSURE_THRESHOLD
from section import axis_section
from table import band_column

FILENAME = "受音点格子.json"
SPACING = 1.0
HEIGHT = 1.2
MARGIN = 0.5


def plane_points(model, section, u_range, v_range, spacing=SPACING, margin=MARGIN):
    """矩形の下端＋余白を格子原点とし、断面上の壁際と閉じた形状の外を除く。"""
    bounds = np.asarray([u_range, v_range], dtype=float)
    if (bounds.shape != (2, 2) or not np.isfinite(bounds).all()
            or np.any(bounds[:, 1] <= bounds[:, 0])):
        raise ValueError("格子の範囲には [最小, 最大] を指定してください")
    if not np.isfinite(spacing) or spacing <= 0 or not np.isfinite(margin) or margin < 0:
        raise ValueError("格子間隔は正、壁からの距離は 0 以上の有限値にしてください")
    axes = [lo + margin + spacing * np.arange(max(0, int(np.floor(
        (hi - lo - 2 * margin) / spacing + 1e-10)) + 1)) for lo, hi in bounds]
    a, b = np.meshgrid(*axes)
    uv = np.column_stack((a.ravel(), b.ravel()))
    keep = np.ones(len(uv), dtype=bool)
    for start, end in section_segments(model.mesh, section=section):
        delta = end - start
        t = np.clip(((uv - start) @ delta) / (delta @ delta), 0, 1)
        distance = np.linalg.norm(uv - start - t[:, None] * delta, axis=1)
        keep &= (distance >= margin - 1e-9) & (distance > 1e-9)
    points = section.place(*uv[keep].T)
    closed_faces = [i for shell in model.shells if shell["closed"] for i in shell["faces"]]
    closed_outer = any(shell["closed"] and shell["is_outer"] for shell in model.shells)
    joined = not model.free_edges and (model.enclosure or 0) >= ENCLOSURE_THRESHOLD
    if model.is_closed or closed_outer or joined:
        triangles = [model.mesh[i].vertexes for i in closed_faces] if closed_outer else [
            face.vertexes for face in model.mesh]
        inside = np.zeros(len(points), dtype=bool)
        # 辺・頂点をちょうど横切る場合に備えて、異なる向きで偶奇の多数決を取る。
        chunk = max(1, min(256, 60000 // len(triangles)))
        for first in range(0, len(points), chunk):
            part = points[first:first + chunk]
            votes = np.zeros(len(part), dtype=int)
            for direction in ((1, .321, .527), (.483, 1, .219), (.193, .731, 1)):
                votes += _count_crossings(part, np.broadcast_to(direction, part.shape), triangles) % 2
            inside[first:first + chunk] = votes >= 2
        points = points[inside]
    return points


def enabled(project):
    """格子で計算するか。ファイルがあり、`"enabled": false` でなければ使う。

    ★ファイルがあるだけで通常の受音点が計算されなくなるので、
    消さずに一時的に止められるよう `enabled` を見る（2026-12-02 Claude レビュー）。
    """
    path = project.path(FILENAME)
    if not Path(path).is_file():
        return False
    with open(path, encoding="utf-8-sig") as stream:
        spec = json.load(stream)
    flag = spec.get("enabled", True)
    if not isinstance(flag, bool):
        raise ValueError(f"{FILENAME} の enabled は true / false で指定してください（{flag!r}）")
    return flag


def load(project, model, sources):
    with open(project.path(FILENAME), encoding="utf-8-sig") as stream:
        spec = json.load(stream)
    height = float(spec.get("height", HEIGHT))
    if not np.isfinite(height):
        raise ValueError("格子の高さには有限値を指定してください")
    points = plane_points(model, axis_section("z", height), spec["x"], spec["y"],
                          float(spec.get("spacing", SPACING)), float(spec.get("margin", MARGIN)))
    for source in sources:
        points = points[np.linalg.norm(points - source, axis=1) > 1e-6]
    if not len(points):
        raise ValueError("有効な格子点がありません。範囲・高さ・余白・音源位置を確認してください")
    return points


def write_results(project, result, make_figures):
    results = result.get("results", [result])
    frequencies = result["frequencies"]
    with open(project.result_path("grid_levels"), "w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow(["受音点", "x_m", "y_m", "z_m", "受音状態"] +
                        [band_column("Lp", f, "dB") for f in frequencies])
        for index, item in enumerate(results, 1):
            level = item["level"]
            writer.writerow([index, *item["receiver_point"], "受音" if level else "到達経路なし"] +
                            (list(level["levels"]) if level else [""] * len(frequencies)))
    if make_figures:
        import matplotlib.pyplot as plt
        band = int(np.argmin(abs(frequencies - 1000)))
        fig, ax = plt.subplots()
        for_plot = [r for r in results if r["level"] is not None]
        if for_plot:
            x, y, _ = np.array([r["receiver_point"] for r in for_plot]).T
            values = [r["level"]["levels"][band] for r in for_plot]
            dots = ax.scatter(x, y, c=values, marker="s")
            fig.colorbar(dots, ax=ax, label=("Relative Lp [dB]" if project.source_power_db is None
                                             else "Lp [dB]"))
        missed = [r["receiver_point"] for r in results if r["level"] is None]
        if missed:
            ax.scatter(*np.array(missed).T[:2], c="grey", marker="x", label="No arrival")
            ax.legend()
        ax.set(xlabel="x [m]", ylabel="y [m]", aspect="equal", title=f"{frequencies[band]:g} Hz")
        folder = Path(project.figure_dir(shared=True, source_shared=False))
        folder.mkdir(parents=True, exist_ok=True)
        fig.savefig(folder / project.prefixed("格子音圧分布.png"))
        plt.close(fig)
