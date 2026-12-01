"""透明な開口の面積格子と、到来方向別のエネルギー収支。"""
import csv
import json
from dataclasses import dataclass
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from openpyxl import Workbook
from openpyxl.utils import get_column_letter

import mesh_method as mm
from sound_level import received_energy
from table import band_column

FILENAME = "開口.json"
DEFAULT_WINDOWS = [[0, 50], [50, 80], [80, None], [0, None]]


def read(project):
    path = Path(project.path(FILENAME))
    if not path.is_file():
        return None
    spec = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(spec, dict) or not isinstance(spec.get("enabled", True), bool):
        raise ValueError("開口.json の enabled は true / false で指定してください")
    if not spec.get("enabled", True):
        return None
    layers = spec.get("layers")
    if not isinstance(layers, list) or not layers or not all(
            isinstance(x, str) and x.strip() for x in layers) or len(set(layers)) != len(layers):
        raise ValueError("開口.json の layers には重複のない面レイヤ名の配列を指定してください")
    spacing = spec.get("spacing", 0.5)
    if not _number(spacing) or spacing <= 0:
        raise ValueError("開口.json の spacing は正の有限値 [m] にしてください")
    windows = spec.get("windows_ms", DEFAULT_WINDOWS)
    if not isinstance(windows, list) or not windows:
        raise ValueError("開口.json の windows_ms に時間窓を指定してください")
    for window in windows:
        if not isinstance(window, list) or len(window) != 2:
            raise ValueError("開口.json の時間窓は [開始ms, 終了ms または null] です")
        low, high = window
        if not _number(low) or low < 0 or high is not None and (not _number(high) or high <= low):
            raise ValueError(f"開口.json の時間窓が不正です: {window}")
    return layers, spacing, windows


def _number(value):
    return type(value) in (int, float) and np.isfinite(value)


@dataclass
class OpeningPatch:
    layer: str
    points: np.ndarray
    normal: np.ndarray
    point_area: float

    def outward(self, source):
        side = (source - self.points[0]) @ self.normal
        if abs(side) <= mm.PATCH_DISTANCE:
            raise ValueError(f"音源が開口レイヤ {self.layer} の平面上にあり、流出方向を決められません")
        return -np.sign(side) * self.normal


@dataclass
class Openings:
    patches: list
    windows: list
    retained: list

    def mesh(self, model):
        return [model.mesh[i] for i in self.retained]


def prepare(model, spec, assignments):
    layers, spacing, windows = spec
    missing = set(layers) - set(model.face_layers)
    if missing:
        raise ValueError("DXF に開口の面レイヤがありません: " + "、".join(sorted(missing)))
    patches = []
    for layer in layers:
        if layer in (assignments or {}):
            print(f"[開口] 警告: 開口.json で透明にしたレイヤ {layer} の材料は使いません")
        faces = [face for face, name in zip(model.mesh, model.face_layers) if name == layer]
        arrays = mm.PatchArrays(faces)
        triangles = np.array([face.vertexes for face in faces])
        for index in range(arrays.count):
            tri = triangles[arrays.patch_of_face == index]
            origin = arrays.origin[index]
            basis = np.array([arrays.u[index], arrays.v[index]])
            uv = (tri.reshape(-1, 3) - origin) @ basis.T
            axes = [np.arange(lo + spacing / 2, hi, spacing)
                    for lo, hi in zip(uv.min(axis=0), uv.max(axis=0))]
            u, v = np.meshgrid(*axes)
            points = origin + np.column_stack((u.ravel(), v.ravel())) @ basis
            points = points[arrays.inside(points, np.full(len(points), index), strict=True)]
            areas = np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1) / 2
            if not len(points):
                center = np.average(tri.mean(axis=1), weights=areas, axis=0)
                if not arrays.inside([center], [index], strict=True)[0]:
                    center = tri[areas.argmax()].mean(axis=0)  # 凹形状・穴でも面内に置く
                points = center[None, :]
            patches.append(OpeningPatch(layer, points, arrays.patch_normal[index], areas.sum() / len(points)))
    retained = [i for i, name in enumerate(model.face_layers) if name not in layers]
    return Openings(patches, windows, retained)


def flux(pulses, outward, area, windows, frequencies, air):
    values = np.zeros((len(windows), 2, len(frequencies)))
    if len(pulses):
        cosine = -pulses.direction @ outward
        energy = received_energy(pulses.time, pulses.energy, pulses.distance, air, frequencies)
        weighted = energy * (area * abs(cosine))[:, None]
        time_ms = pulses.distance * (1000 / air.sound_velocity)
        for i, (low, high) in enumerate(windows):
            mask = time_ms >= low
            if high is not None:
                mask &= time_ms < high
            values[i, 0] = weighted[mask & (cosine > 0)].sum(axis=0)
            values[i, 1] = weighted[mask & (cosine < 0)].sum(axis=0)
    return values


def summary_rows(totals, windows):
    for layer, values in totals.items():
        for (low, high), (out, back) in zip(windows, values):
            alpha = 1 - np.divide(back, out, where=out > 0, out=np.full_like(out, np.nan))
            for kind, bands in zip(("流出", "戻り", "α_eff"), (out, back, alpha)):
                note = "流出なし" if np.isnan(bands).any() else ""
                yield [layer, low, high, kind, note, *(None if np.isnan(x) else float(x) for x in bands)]


def write(project, openings, source, calculate, frequencies, air):
    """各点のパルスと波形は計算直後に解放し、細目は順番に書く。"""
    paths = [Path(project.result_path(key)) for key in ("opening_points", "opening_flux", "opening_book")]
    with TemporaryDirectory(dir=paths[0].parent) as folder:
        staged = [Path(folder) / path.name for path in paths]
        _write_tables(openings, source, calculate, frequencies, air, *staged)
        for completed, path in zip(staged, paths):
            completed.replace(path)


def _write_tables(openings, source, calculate, frequencies, air, details, summary, workbook):
    totals = {}
    columns = [band_column("band", f) for f in frequencies]
    header = ["開口レイヤ", "開始_ms", "終了_ms", "区分"]
    with details.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        writer.writerow(["点", "x_m", "y_m", "z_m", "受け持ち面積_m2", *header, *columns])
        index = 0
        for patch in openings.patches:
            outward = patch.outward(source)
            for point in patch.points:
                pulses = calculate(index, point)
                values = flux(pulses, outward, patch.point_area, openings.windows, frequencies, air)
                if patch.layer not in totals:
                    totals[patch.layer] = np.zeros_like(values)
                totals[patch.layer] += values
                index += 1
                for window, bands in zip(openings.windows, values):
                    for kind, row in zip(("流出", "戻り"), bands):
                        writer.writerow([index, *point, patch.point_area, patch.layer, *window, kind, *row])
    book = Workbook()
    sheet = book.active
    sheet.title = "開口収支"
    with summary.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.writer(stream)
        for row in [[*header, "備考", *columns], *summary_rows(totals, openings.windows)]:
            writer.writerow(row)
            sheet.append(row)
    sheet.freeze_panes = "F2"
    sheet.auto_filter.ref = sheet.dimensions
    for i in range(1, sheet.max_column + 1):
        sheet.column_dimensions[get_column_letter(i)].width = 26 if i == 1 else 16
    book.save(workbook)
