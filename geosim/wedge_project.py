"""吸音楔のプロジェクトと複数条件の計算。画面には依存しない。"""

import json
from dataclasses import asdict, dataclass, field, fields
from pathlib import Path
from tempfile import NamedTemporaryFile
from uuid import uuid4

import numpy as np

import absorption as ab
import wedge_absorber as wa


REMAINING = "残存テーパ＋切り落とし"
LEGACY = "旧 EXE（TL＝切断前、CL）"
CUT_LENGTH = "切り落とし長"
CUT_WIDTH = "カット面の幅"
ISOTHERMAL = "等温"
RELAXATION = "熱緩和"
THIRD = "1/3 オクターブ中心"
BAND = "1/3 オクターブ帯域平均"
OCTAVE = "1/1 オクターブ中心"
SINGLE = "単一周波数"
CONTINUOUS = "連続（1/24 oct）"
FREQUENCY_MODES = (THIRD, BAND, OCTAVE, SINGLE, CONTINUOUS)
METRICS = {"|R|": "音圧反射率 |R|", "吸音率": "吸音率 α", "位相_rad": "位相 [rad]"}
# TubeAnalyzer report.py の系列順（2026-12-03）。
SERIES_COLORS = ("#E0201B", "#1F4FD8", "#119A4B", "#7A3FB8", "#EF8A00",
                 "#009CB0", "#A0561A", "#E0559A", "#6E8A00", "#4F4FA8")
SERIES_MARKERS = ("o", "^", "s", "D", "v", "p", "h", "X", "*", "<")
VERSION = 2
HEMI, ANECHOIC = "半無響室", "無響室"
ROOM_CENTER, FLOOR_CENTER, CUSTOM_SOURCE = "室の中心", "床の中心", "任意"
COMPLEX_SUM, ENERGY_SUM = "複素和", "エネルギー和"
ROOM_SINGLE = "単一周波数（1/3 中心）"
LEAST_SQUARES, DIRECT = "最小二乗", "直接音"
REFLECTION_PLANES = TIP_PLANE, MID_PLANE, SHELL_PLANE, CUSTOM_PLANE = ("楔先端", "楔中央", "躯体面", "任意")
FACE_NAMES = ("X の低い壁", "X の高い壁", "Y の低い壁", "Y の高い壁", "床", "天井")


def new_id():
    return uuid4().hex


@dataclass
class Condition:
    # 入力途中の文字列も保存し、計算時に同じ変換と検査を通す。
    name: str = "条件 1"
    key: str = field(default_factory=new_id)
    series: int = 0
    compare: bool = True
    flow_resistance: str = "4000"
    ry_ratio: str = "1.0"
    thermal: str = ISOTHERMAL
    auto_thermal: bool = True
    relaxation_frequency: str = "1000"
    temperature: str = "20"
    dimensions: str = REMAINING
    taper_length: str = "200"
    tip_mode: str = CUT_LENGTH
    cut_length: str = "0"
    cut_width: str = "0"
    base_length: str = "100"
    air_length: str = "0"
    width: str = "200"
    ridges: str = "1"
    reference_plane: str = "0"
    segments: str = "20"
    modes: str = "2"

    @property
    def color(self):
        return SERIES_COLORS[self.series % len(SERIES_COLORS)]

    @property
    def marker(self):
        return SERIES_MARKERS[self.series % len(SERIES_MARKERS)]


@dataclass
class FrequencySettings:
    frequency_mode: str = THIRD
    f_min: str = "50"
    f_max: str = "1000"
    frequencies: str = "125"


@dataclass
class RoomSettings:
    room_kind: str = HEMI
    room_x: str = "6000"
    room_y: str = "4800"
    room_z: str = "4000"
    face_keys: dict[str, str] = field(default_factory=dict)
    source_mode: str | None = None
    source_x: str = "3000"
    source_y: str = "2400"
    source_z: str = "0"
    reflection_order: str = "5"
    summation: str = COMPLEX_SUM
    room_frequency: str = BAND
    room_f_min: str = "63"
    room_f_max: str = "2500"
    air_absorption: bool = True
    room_temperature: str = "20"
    humidity: str = "50"
    traces: list[int] | None = None
    measurement_range: str = "3.0"
    evaluation_range: str = "2.0"
    reference: str = LEAST_SQUARES
    reflection_plane: str = TIP_PLANE
    reflection_offset_mm: str = "0"

    def __post_init__(self):
        hemi = self.room_kind == HEMI
        if self.source_mode is None:
            self.source_mode = FLOOR_CENTER if hemi else ROOM_CENTER
        if self.traces is None:
            self.traces = [2, 3, 4, 5] if hemi else list(range(7))


@dataclass
class DocSettings:
    header_left: str = ""
    header_center: str = ""
    header_right: str = "{日付}"
    footer_left: str = "日本環境アメニティ株式会社"
    footer_center: str = "{ページ名}"
    footer_right: str = "A-{ページ}"
    recipient: str = ""
    project_name: str = ""
    title: str = "吸音楔 音圧反射率 計算結果"
    date: str = ""
    title_font: float = 12.
    header_font: float = 9.
    footer_font: float = 9.
    font_size: float = 9.
    line_width: float = 1.
    marker_size: float = 5.
    decimals: int = 3
    detail: bool = True
    comparison: bool = True
    inverse_square: bool = True
    comparison_metric: str = "|R|"
    # 空なら比較チェックの順に自動分割。編集中も条件名変更に追従する。
    comparison_groups: list[list[str]] = field(default_factory=list)
    output_dir: str = ""
    basename: str = "吸音楔_計算結果"
    pdf: bool = True
    png: bool = False
    excel: bool = False
    csv: bool = False


@dataclass
class Project:
    conditions: list[Condition] = field(default_factory=lambda: [Condition()])
    frequency: FrequencySettings = field(default_factory=FrequencySettings)
    doc: DocSettings = field(default_factory=DocSettings)
    metric: str = "|R|"
    room: RoomSettings = field(default_factory=RoomSettings)

    def calculation_key(self):
        return (asdict(self.frequency), [
            {k: v for k, v in vars(c).items() if k not in ("name", "series", "compare")}
            for c in sorted(self.conditions, key=lambda c: c.key)
        ])


def _read_fields(cls, data):
    if not isinstance(data, dict):
        raise ValueError("プロジェクト JSON の項目の形式を確認してください")
    defaults = cls()
    values = {}
    for item in fields(cls):
        if item.name not in data:
            continue
        value = data[item.name]
        default = getattr(defaults, item.name)
        if type(default) is float and type(value) in (int, float) and np.isfinite(value):
            value = float(value)
        if type(value) is not type(default) or isinstance(value, float) and not np.isfinite(value):
            raise ValueError(f"プロジェクト JSON の {item.name} の形式を確認してください")
        values[item.name] = value
    return cls(**values)


def load_project(path):
    data = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if not isinstance(data, dict):
        raise ValueError("吸音楔のプロジェクト JSON を選んでください")
    if "version" not in data and isinstance(data.get("inputs"), dict):
        # 旧 tkinter 版が保存した単一条件も読み込む。
        values = data["inputs"]
        condition = _read_fields(Condition, values)
        condition.name = data.get("comparison_label") or condition.name
        project = Project([condition], _read_fields(FrequencySettings, values),
                          metric=data.get("metric", "|R|"))
    elif type(data.get("version")) is int and data["version"] in (1, VERSION):
        entries = data.get("conditions")
        if not isinstance(entries, list) or not entries:
            raise ValueError("プロジェクトに条件がありません")
        project = Project([_read_fields(Condition, entry) for entry in entries],
                          _read_fields(FrequencySettings, data.get("frequency", {})),
                          _read_fields(DocSettings, data.get("doc", {})),
                          data.get("metric", "|R|"),
                          _read_fields(RoomSettings, data.get("room", {})))
    else:
        raise ValueError("吸音楔のプロジェクト JSON の版番号を確認してください")
    keys = {c.key for c in project.conditions}
    doc = project.doc
    if len(keys) != len(project.conditions) or "" in keys:
        raise ValueError("プロジェクトの条件識別子が重複または空欄です")
    if (project.frequency.frequency_mode not in FREQUENCY_MODES
            or project.metric not in tuple(METRICS)
            or doc.comparison_metric not in ("|R|", "吸音率")
            or any(c.dimensions not in (REMAINING, LEGACY) or c.tip_mode not in (CUT_LENGTH, CUT_WIDTH)
                   or c.thermal not in (ISOTHERMAL, RELAXATION) or not isinstance(c.name, str)
                   or not c.name.strip() or c.series < 0 for c in project.conditions)):
        raise ValueError("プロジェクト JSON の選択項目を確認してください")
    if any(not isinstance(g, list) or len(g) > 10
           or any(not isinstance(k, str) or k not in keys for k in g)
           or len(set(g)) != len(g) for g in doc.comparison_groups):
        raise ValueError("比較ページの条件を確認してください（1 ページ最大 10 条件）")
    for key, (low, high, _) in DOC_SIZES.items():
        if not low <= getattr(doc, key) <= high:
            raise ValueError(f"帳票の {key} は {low:g}〜{high:g} にしてください")
    room = project.room
    if (room.room_kind not in (HEMI, ANECHOIC)
            or room.source_mode not in (ROOM_CENTER, FLOOR_CENTER, CUSTOM_SOURCE)
            or room.reflection_plane not in REFLECTION_PLANES
            or room.summation not in (COMPLEX_SUM, ENERGY_SUM)
            or room.room_frequency not in (BAND, ROOM_SINGLE)
            or room.reference not in (LEAST_SQUARES, DIRECT)
            or any(face not in FACE_NAMES or not isinstance(key, str) or key not in keys
                   for face, key in room.face_keys.items())
            or any(type(i) is not int or i not in range(7) for i in room.traces)
            or len(set(room.traces)) != len(room.traces)):
        raise ValueError("逆二乗の設定（室、音源、面の割り当て、測線、計算方式）を確認してください")
    return project


# 帳票と画面で共通の設定範囲。
DOC_SIZES = {
    "title_font": (6, 24, "表題"), "header_font": (5, 18, "ヘッダー"),
    "footer_font": (5, 18, "フッター"), "font_size": (5, 14, "表・軸"),
    "line_width": (.3, 4, "線の太さ"), "marker_size": (2, 14, "印の大きさ"),
    "decimals": (0, 6, "表の小数桁"),
}


def save_project(path, project):
    path = Path(path)
    payload = json.dumps({"version": VERSION, **asdict(project)}, ensure_ascii=False, indent=2)
    with NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent, delete=False) as tmp:
        temporary = Path(tmp.name)
        try:
            tmp.write(payload + "\n")
            tmp.close()
            temporary.replace(path)
        finally:
            tmp.close()
            temporary.unlink(missing_ok=True)


def _number(value, label, convert=float):
    try:
        return convert(value)
    except (TypeError, ValueError):
        kind = "整数" if convert is int else "数値"
        raise ValueError(f"{label}には{kind}を入力してください") from None


def ridge_count(condition):
    count = _number(condition.ridges, "山数", int)
    if count < 1:
        raise ValueError("山数には 1 以上の整数を入力してください")
    return count


def reflection_arguments(condition):
    """入力した mm 寸法を、計算と形状図が共用する m 単位の引数に直す。"""
    def metres(key, label):
        return _number(getattr(condition, key), label) / 1000

    taper = metres("taper_length", "テーパ長")
    base = metres("base_length", "ベース長")
    air = metres("air_length", "空気層")
    width = (_number(condition.width, "ブロック幅") / ridge_count(condition)) / 1000
    legacy = condition.dimensions == LEGACY
    if condition.tip_mode == CUT_WIDTH:
        cut = wa.cut_length_from_width(taper, width, metres("cut_width", CUT_WIDTH), legacy=legacy)
    else:
        cut = metres("cut_length", CUT_LENGTH)
    geometry = (wa.from_legacy_dimensions(taper, base, air, cut, width) if legacy else
                dict(taper_length=taper, base_length=base, air_length=air, width=width, cut_length=cut))
    args = dict(
        **geometry, flow_resistance=_number(condition.flow_resistance, "流れ抵抗"),
        ry_ratio=_number(condition.ry_ratio, "流れ抵抗比"),
        temperature=_number(condition.temperature, "温度"),
        reference_plane=metres("reference_plane", "位相の基準面"),
        segments=_number(condition.segments, "段数", int),
        modes=_number(condition.modes, "モード数", int),
    )
    wa._check_inputs(**args)
    thermal = "relaxation" if condition.thermal == RELAXATION else "isothermal"
    manual = thermal == "relaxation" and not condition.auto_thermal
    args.update(thermal=thermal, relaxation_frequency=(
        _number(condition.relaxation_frequency, "熱緩和の周波数") if manual else None))
    return args


@dataclass
class ReflectionResult:
    frequencies: np.ndarray
    rows: dict[str, np.ndarray]
    curve_frequencies: np.ndarray
    curve_rows: dict[str, np.ndarray]
    cutoff: float | None
    args: dict


def _reflection_rows(response):
    # 吸音率は全反射モードのパワーから（f ≥ c/W の回折を吸音と数えない）。
    reflection, absorption = response
    return {"|R|": abs(reflection), "位相_rad": np.angle(reflection), "吸音率": absorption}


def _frequency_points(settings):
    mode = settings.frequency_mode
    if mode == SINGLE:
        try:
            frequencies = np.unique(wa._check_frequencies(
                [float(part) for part in settings.frequencies.replace("，", ",").split(",")]))
        except ValueError:
            raise ValueError("周波数は正の数をカンマで区切って入力してください") from None
        low, high = frequencies[0], frequencies[-1]
    else:
        low = _number(settings.f_min, "周波数の下限")
        high = _number(settings.f_max, "周波数の上限")
    curve = wa.frequency_grid(low, high)
    if mode in (THIRD, BAND, OCTAVE):
        nominal = ab.THIRD_OCTAVE_NOMINAL if mode != OCTAVE else ab.THIRD_OCTAVE_NOMINAL[1::3]
        frequencies = np.array([f for f in nominal if low <= f <= high])
        if not frequencies.size:
            raise ValueError("指定範囲に中心周波数の呼び値がありません")
    elif mode == CONTINUOUS:
        frequencies = curve
    return frequencies, curve, low, high


def calculate_project(project):
    """全条件を同じ周波数設定で計算し、条件識別子ごとに結果を返す。"""
    mode = project.frequency.frequency_mode
    frequencies, curve, low, high = _frequency_points(project.frequency)
    args_by_key = {}
    # 重い計算を始める前に全条件を検査する。
    for condition in project.conditions:
        try:
            args = reflection_arguments(condition)
            wa.shape_notes(**args)
        except ValueError as error:
            error.condition_name = condition.name
            raise
        args_by_key[condition.key] = args
    results = {}
    for key, args in args_by_key.items():
        curve_rows = _reflection_rows(wa.wedge_reflection(curve, **args, with_absorption=True))
        if mode == CONTINUOUS:
            rows = curve_rows
        elif mode == BAND:
            magnitude, absorption = wa.band_reflection(frequencies, **args)
            rows = {"|R|": magnitude, "吸音率": absorption}
            curve_rows.pop("位相_rad")
        else:
            points = ab.exact_midband(frequencies) if mode in (THIRD, OCTAVE) else frequencies
            rows = _reflection_rows(wa.wedge_reflection(points, **args, with_absorption=True))
        cutoff = wa.cutoff_frequency(**args, f_min=min(10., low), f_max=high)
        results[key] = ReflectionResult(frequencies, rows, curve, curve_rows, cutoff, args)
    return results

