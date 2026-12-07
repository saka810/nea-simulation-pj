"""水平断面と多角形の客席面に受音点を生成する。"""
import json
from copy import copy
from dataclasses import dataclass
from pathlib import Path

import numpy as np

import mesh_method as mm
import read_dxffile as rd
from mode_shape import section_segments
from read_dxffile import _count_crossings, ENCLOSURE_THRESHOLD
from section import Section, axis_section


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
    if not isinstance(spec, dict):
        raise ValueError(f"{FILENAME} は設定項目のオブジェクトで指定してください")
    flag = spec.get("enabled", True)
    if not isinstance(flag, bool):
        raise ValueError(f"{FILENAME} の enabled は true / false で指定してください（{flag!r}）")
    return flag


@dataclass
class GridPlane:
    name: str
    points: np.ndarray
    uv: np.ndarray
    basis: np.ndarray
    spacing: float


def _polygon_plane(model, name, edges, settings, sources):
    vertices = edges.reshape(-1, 3)
    origin = vertices[0]
    relative = vertices - origin
    _, singular, axes = np.linalg.svd(relative, full_matrices=False)
    tolerance = max(1e-8, singular[0] * 1e-9)
    if singular[1] <= tolerance or np.max(abs(relative @ axes[-1])) > tolerance:
        raise ValueError(f"{name}: 頂点は一直線上を避け、同一平面に置いてください")
    normal = axes[-1]
    if normal[np.argmax(abs(normal))] < 0:
        normal = -normal
    u = np.cross([0, 0, 1], normal)
    if np.linalg.norm(u) < 1e-10:
        u = np.array([1., 0., 0.])
    u /= np.linalg.norm(u)
    if u[np.argmax(abs(u))] < 0:
        u = -u
    v = np.cross(normal, u)
    if v[2] < -1e-10:
        v = -v
    basis = np.array([u, v])
    height = float(settings.get("ear_height", HEIGHT))
    if not np.isfinite(height) or height < 0:
        raise ValueError(f"{name}: ear_height は 0 以上の有限値です")
    section = Section(origin + [0, 0, height], u, v, name=name)
    outline = (edges - origin) @ basis.T
    bounds = outline.reshape(-1, 2)
    spacing = float(settings.get("spacing", SPACING))
    margin = float(settings.get("margin", MARGIN))
    points = plane_points(model, section, *zip(bounds.min(axis=0), bounds.max(axis=0)),
                          spacing, margin)
    uv = np.column_stack(section.coordinates(points))
    inside = np.zeros(len(points), bool)
    nearest = np.full(len(points), np.inf)
    for a, b in outline:
        delta = b - a
        if delta @ delta < 1e-20:
            raise ValueError(f"{name}: 同じ位置の頂点が続いています")
        t = np.clip((uv - a) @ delta / (delta @ delta), 0, 1)
        nearest = np.minimum(nearest, np.linalg.norm(uv - a - t[:, None] * delta, axis=1))
        if delta[1]:
            inside ^= ((a[1] > uv[:, 1]) != (b[1] > uv[:, 1])) & (
                uv[:, 0] < a[0] + (uv[:, 1] - a[1]) * delta[0] / delta[1])
    keep = (inside | (nearest < 1e-9)) & (nearest >= margin - 1e-9)
    for source in sources:
        keep &= np.linalg.norm(points - source, axis=1) > 1e-6
    if not np.any(keep):
        raise ValueError(f"{name}: 範囲・余白・耳高さ・音源位置を適用すると格子点が 0 個です")
    return GridPlane(name, points[keep], uv[keep], basis, spacing)


def prepare(project, model, sources, spec):
    """格子の順と向きを保存し、音源間で同じ受音点番号を使う。"""
    layer = spec.get("layer")
    polygons = []
    entries = spec.get("planes", [])
    if not isinstance(entries, list):
        raise ValueError("planes は客席面の配列です")
    for plane in entries:
        if not isinstance(plane, dict) or "name" not in plane or "vertices" not in plane:
            raise ValueError("客席面には name と vertices が必要です")
        vertices = np.asarray(plane["vertices"], dtype=float)
        if (vertices.ndim != 2 or vertices.shape[1] != 3 or len(vertices) < 3
                or not np.isfinite(vertices).all()):
            raise ValueError("客席面には有限の xyz 頂点を 3 点以上指定してください")
        polygons.append((plane["name"], np.stack([vertices, np.roll(vertices, -1, axis=0)], axis=1),
                         {**spec, **plane}))
    if layer is not None:
        faces = [f for f, label in zip(model.mesh, model.face_layers) if label == layer]
        if not faces:
            raise ValueError(f"客席面レイヤ {layer!r} が DXF にありません")
        patches = mm.PatchArrays(faces)
        triangles = np.asarray([f.vertexes for f in faces])
        for i in range(patches.count):
            edges = rd.open_edge_segments(triangles[patches.patch_of_face == i], tol=1e-9)
            polygons.append((f"{layer}_{i + 1}", np.asarray(edges), spec))
        # 壁際・室内判定からも客席面を除く。共有モデルはそのまま保持する。
        model = copy(model)
        model.mesh = [f for f, label in zip(model.mesh, model.face_layers) if label != layer]
        triangles = [f.vertexes for f in model.mesh]
        model.shells = rd.analyse_shells(triangles) if triangles else []
        model.is_closed = bool(triangles) and rd.open_edge_count(triangles) == 0
        model.free_edges = rd.uncovered_open_edges(triangles) if triangles else []
        model.enclosure = 0
        if triangles and not model.is_closed and not model.free_edges:
            model.enclosure = rd.encloses_point(triangles, sources[0])
    planes = []
    if "x" in spec or "y" in spec or not polygons:
        if "x" not in spec or "y" not in spec:
            raise ValueError("水平格子の x・y 範囲、または客席面を指定してください")
        height = float(spec.get("height", HEIGHT))
        if not np.isfinite(height):
            raise ValueError("格子の高さには有限値を指定してください")
        spacing = float(spec.get("spacing", SPACING))
        points = plane_points(model, axis_section("z", height), spec["x"], spec["y"],
                              spacing, float(spec.get("margin", MARGIN)))
        for source in sources:
            points = points[np.linalg.norm(points - source, axis=1) > 1e-6]
        if not len(points):
            raise ValueError("有効な水平格子点がありません。範囲・高さ・余白・音源位置を確認してください")
        planes.append(GridPlane("水平格子", points, points[:, :2], np.eye(3)[:2], spacing))
    for name, edges, settings in polygons:
        if not isinstance(name, str) or not name.strip() or name in [p.name for p in planes]:
            raise ValueError(f"客席面名は空欄や重複を避けてください（{name!r}）")
        planes.append(_polygon_plane(model, name, edges, settings, sources))
    return planes


def load(project, model, sources):
    spec = json.loads(Path(project.path(FILENAME)).read_text(encoding="utf-8-sig"))
    return np.concatenate([p.points for p in prepare(project, model, sources, spec)])


def write_results(project, result, make_figures):
    from grid_distribution import write
    spec = json.loads(Path(project.path(FILENAME)).read_text(encoding="utf-8-sig"))
    sources = result.get("sources", [project.source] if project.source is not None
                         else result["model"].source_points)
    planes = getattr(project, "_grid_planes", None) or prepare(project, result["model"], sources, spec)
    write(project, result, planes, spec, make_figures)
