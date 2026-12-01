"""音源.xlsx の名前照合と放射エネルギー。向きは +X 正面、+Z 上。"""
import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from openpyxl import Workbook, load_workbook
from scipy.interpolate import RegularGridInterpolator


HEADERS = ("名前", "利得 [dB]", "遅延 [ms]", "方位角 [度]", "仰角 [度]", "指向性ファイル")


class Directivity:
    """角度格子上の相対レベルを dB で双線形補間する。"""

    def __init__(self, filename):
        with open(filename, encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream)
            header = next(reader, [])
            if header[:2] != ["azimuth_deg", "elevation_deg"] or len(header) < 3:
                raise ValueError(f"{filename}: 指向性 CSV の見出しが違います")
            self.bands = list(map(float, header[2:]))
            rows = np.asarray([list(map(float, row)) for row in reader if row])
        if (rows.ndim != 2 or rows.shape[1] != len(header) or not np.isfinite(rows).all()
                or not np.isfinite(self.bands).all() or len(set(self.bands)) != len(self.bands)):
            raise ValueError(f"{filename}: 帯域の重複・空欄・数値を確認してください")
        az, el = np.unique(rows[:, 0]), np.unique(rows[:, 1])
        if (az[0] < 0 or az[-1] >= 360 or el[0] != -90 or el[-1] != 90
                or len(np.unique(rows[:, :2], axis=0)) != len(rows)
                or len(rows) != len(az) * len(el)):
            raise ValueError(f"{filename}: 方位角 [0,360) と仰角 −90〜90 の完全な格子が必要です")
        grid = rows[np.lexsort((rows[:, 1], rows[:, 0])), 2:].reshape(len(az), len(el), -1)
        self.start = az[0]
        self.interpolate = RegularGridInterpolator(
            (np.r_[az, az[0] + 360], el), np.concatenate((grid, grid[:1])))

    def levels(self, directions, frequencies, azimuth, elevation):
        a, e = np.radians([azimuth, elevation])
        ca, sa, ce, se = np.cos(a), np.sin(a), np.cos(e), np.sin(e)
        axes = np.array([[ca*ce, sa*ce, se], [-sa, ca, 0], [-ca*se, -sa*se, ce]])
        x, y, z = (np.asarray(directions) @ axes.T).T
        az = (np.degrees(np.arctan2(y, x)) - self.start) % 360 + self.start
        el = np.degrees(np.arctan2(z, np.hypot(x, y)))
        if not set(frequencies).issubset(self.bands):
            raise ValueError(f"指向性 CSV に計算帯域がありません: {sorted(set(frequencies)-set(self.bands))} Hz")
        return self.interpolate(np.column_stack((az, el)))[:, [self.bands.index(f) for f in frequencies]]


@dataclass
class SourceAttributes:
    name: str
    gain_db: float = 0
    delay_ms: float = 0
    azimuth: float = 0
    elevation: float = 0
    filename: str = ""
    pattern: Directivity = None

    def ray_weight(self, frequencies):
        """追跡・軌跡再計算に渡す放射重み。半球への折り返しは追跡側で済んでいる。"""
        if self.pattern is None and self.gain_db == 0:
            return None
        return lambda directions: self.energy_weight(directions, frequencies)

    def energy_weight(self, directions, frequencies, surface_q=1.0):
        """パルス・音線共通。面上の無指向音源だけ Q を含める。"""
        if self.pattern is None:
            return surface_q * 10 ** (self.gain_db / 10)
        levels = self.pattern.levels(directions, frequencies, self.azimuth, self.elevation)
        return 10 ** ((self.gain_db + levels) / 10)


def create_template(folder, names):
    path = Path(folder) / "音源.xlsx"
    book = Workbook()
    sheet = book.active
    sheet.title = "音源"
    sheet.append(HEADERS)
    for name in names:
        sheet.append((name, 0, 0, 0, 0, None))
    sheet.freeze_panes = "B2"
    for col in "ABCDEF":
        sheet.column_dimensions[col].width = 24 if col == "F" else 16
    with path.open("xb") as stream:
        book.save(stream)
    book.close()
    return path


def read_attributes(folder, names):
    path = Path(folder) / "音源.xlsx"
    result = {name: SourceAttributes(name) for name in names}
    if not path.exists():
        return result
    book = load_workbook(path, read_only=True)
    try:
        rows = book.active.values
        header = next(rows, ())
        if any(header.count(key) != 1 for key in HEADERS):
            raise ValueError(f"{path}: 必要な列は {', '.join(HEADERS)} です")
        seen, patterns = set(), {}
        for number, row in enumerate(rows, 2):
            if all(value is None for value in row):
                continue
            name, *values, filename = [row[header.index(key)] for key in HEADERS]
            name = str(name or "").strip()
            if name not in result:
                print(f"[音源] 警告: {number} 行目「{name}」に対応する音源がありません")
                continue
            if name in seen:
                raise ValueError(f"{path}: 名前「{name}」が重複しています")
            seen.add(name)
            try:
                gain, delay, az, el = [float(0 if v is None else v) for v in values]
            except (ValueError, TypeError) as error:
                raise ValueError(f"{path}: {number} 行目の利得・遅延・角度には数値が必要です") from error
            if not np.isfinite([gain, delay, az, el]).all() or delay < 0 or abs(el) > 90:
                raise ValueError(f"{path}: {number} 行目の利得・遅延・角度が範囲外です")
            filename = str(filename or "").strip()
            if filename and filename not in patterns:
                patterns[filename] = Directivity(path.parent / filename)
            result[name] = SourceAttributes(name, gain, delay, az, el, filename, patterns.get(filename))
        for name in result.keys() - seen:
            print(f"[音源] 警告: {name} の属性行がないため 0 dB・0 ms・無指向を使います")
    finally:
        book.close()
    return result


def write_snapshot(path, attributes):
    with open(path, "w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(HEADERS)
        for a in attributes.values():
            writer.writerow((a.name, a.gain_db, a.delay_ms, a.azimuth, a.elevation, a.filename))


def saved_delays(project):
    path = Path(project.existing_result_path("source_attributes"))
    if not path.exists():  # 属性表導入前の結果
        return None
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return {row[HEADERS[0]]: float(row[HEADERS[2]]) / 1000 for row in csv.DictReader(stream)}


if __name__ == "__main__":
    import argparse
    from project import Project
    from run_project import _sources

    parser = argparse.ArgumentParser(description="プロジェクト直下に音源.xlsxを作成します")
    parser.add_argument("folder", help="プロジェクトフォルダ")
    folder = parser.parse_args().folder
    count = len(_sources(Project.load(folder)))
    print(create_template(folder, [f"src{i+1}" for i in range(count)]))
