"""直方体の反射面を選べる逆二乗計算。座標と距離の内部単位は m。"""

from dataclasses import asdict, dataclass, replace
from itertools import product

import numpy as np

import absorption as ab
from atmosphere import Atmosphere, sound_velocity
from inverse_square import fit_reference, tolerance_of
import wedge_absorber as wa
import wedge_project as model


TRACE_NAMES = ("短辺水平方向", "長辺水平方向", "短辺稜角方向", "長辺稜角方向",
               "対角方向", "垂直（真上）方向", "対角水平方向")
TARGETS = np.array(((.5, 1, .5), (1, .5, .5), (.5, 1, 1), (1, .5, 1),
                    (1, 1, 1), (.5, .5, 1), (1, 1, .5)))
CLEARANCE = STEP = .1
MAX_ORDER = 10
NOTES = ("斜め入射にも垂直入射の複素反射率を使用します（寺尾ら 2002 では 30° 以下で大差なし）。",
         "位相の基準面は{plane}です。各条件の「位相の基準面」は使いません。",
         "半無響室の床上音源は、重なる像の対を低い方の反射次数で判定し、両方を採用します。",
         "許容偏差は JIS Z 8732 の値を使った参考評価です。",
         "社内 Excel は反射 3 次（直接音込み 63 像）・楔先端間の直接入力・全面同じ材料の旧 EXE の反射率と位相を使用。",
         "旧 EXE の位相は ±π/2 に折り返されます。本計算は楔先端での複素反射率を面ごとに求めます。",
         "社内 Excel は音速 340 m/s・空気吸収なし・直接音基準で、半無響の床の像を省きます。")


def notes(room):
    plane = room.reflection_plane
    if plane == model.CUSTOM_PLANE:
        plane = f"任意（楔先端から躯体側へ {room.reflection_offset_mm} mm）"
    return tuple(note.format(plane=plane) for note in NOTES)


@dataclass
class Face:
    condition: model.Condition
    args: dict

    @property
    def depth(self):
        return sum(self.args[name] for name in ("taper_length", "base_length", "air_length"))

    @property
    def block(self):
        return float(self.condition.width) / 1000

    @property
    def ridges(self):
        return model.ridge_count(self.condition)


@dataclass
class Trace:
    index: int
    distances: np.ndarray
    points: np.ndarray
    evaluate: np.ndarray
    warning: str = ""

    @property
    def name(self):
        return f"{self.index + 1}  {TRACE_NAMES[self.index]}"

    def evaluation_summary(self, requested):
        distances = self.distances[self.evaluate]
        extent = f"{distances[0]:g}〜{distances[-1]:g}"
        status = "指定範囲に未到達" if distances[-1] < float(requested) - 1e-10 else ""
        return extent, len(distances), status


@dataclass
class Geometry:
    shell: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    source: np.ndarray
    faces: tuple
    traces: list[Trace]
    reflection_plane: str
    offsets: np.ndarray  # FACE_NAMES 順。先端から躯体側へ正 [m]

    @property
    def reflection_lower(self):
        return self.lower - self.offsets[::2]

    @property
    def reflection_upper(self):
        return self.upper + self.offsets[1::2]

    @property
    def size(self):
        return self.upper - self.lower


@dataclass
class Result:
    geometry: Geometry
    settings: model.RoomSettings
    frequencies: np.ndarray
    tolerance: np.ndarray
    deviations: list[np.ndarray]
    maximum: np.ndarray
    sound_speed: float


def number(value, label):
    result = model._number(value, label)
    if not np.isfinite(result):
        raise ValueError(f"{label}には有限の数値を入力してください")
    return result


def assigned_conditions(project):
    by_key = {condition.key: condition for condition in project.conditions}
    for index, name in enumerate(model.FACE_NAMES):
        key = project.room.face_keys.get(name)
        yield (None if index == 4 and project.room.room_kind == model.HEMI
               else by_key[key] if key is not None else project.conditions[0])


def calculation_key(project):
    """割り当てた楔と室の設定を比較する。図表に使う条件名も含める。"""
    return asdict(project.room), [
        {key: value for key, value in vars(replace(c, reference_plane="0")).items()
         if key not in ("series", "compare")}
        if c is not None else None for c in assigned_conditions(project)]


def reflection_offsets(room, faces):
    plane = room.reflection_plane
    if plane not in model.REFLECTION_PLANES:
        raise ValueError(f"反射面の指定が不明です（{plane}）")
    offsets = np.zeros(len(faces))
    if plane == model.CUSTOM_PLANE:
        d = number(room.reflection_offset_mm, "反射面の距離 [mm]") / 1000
        if d < 0:
            raise ValueError("反射面の距離は 0 mm 以上にしてください")
    for i, face in enumerate(faces):
        if face is None:
            continue
        if plane == model.MID_PLANE:
            offsets[i] = face.args["taper_length"] / 2
        elif plane == model.SHELL_PLANE:
            offsets[i] = face.depth
        elif plane == model.CUSTOM_PLANE:
            if d > face.depth + 1e-12:
                raise ValueError(f"{model.FACE_NAMES[i]}の奥行きは {face.depth*1000:g} mm です。"
                                 f"反射面の距離 {d*1000:g} mm が超えています")
            offsets[i] = min(d, face.depth)
    return offsets


def geometry_for(project):
    room = project.room
    shell = np.array([number(getattr(room, f"room_{axis}"), f"躯体内寸 {axis.upper()}")
                      for axis in "xyz"]) / 1000
    if np.any(shell <= 0) or shell[0] < shell[1]:
        raise ValueError("躯体内寸は正の値とし、長辺 X を短辺 Y 以上にしてください")
    faces = []
    for name, condition in zip(model.FACE_NAMES, assigned_conditions(project)):
        if condition is None:
            faces.append(None)
            continue
        try:
            args = model.reflection_arguments(replace(condition, reference_plane="0"))
        except ValueError as error:
            raise ValueError(f"{name}（{condition.name}）の{error}") from error
        faces.append(Face(condition, args))
    depths = np.array([face.depth if face else 0. for face in faces])
    lower, upper = depths[::2], shell - depths[1::2]
    if np.any(upper <= lower):
        raise ValueError("楔の奥行きを引くと楔先端間の寸法が 0 以下になります")
    source = (lower + upper) / 2
    hemi = room.room_kind == model.HEMI
    if room.source_mode == model.CUSTOM_SOURCE:
        source = np.array([number(getattr(room, f"source_{axis}"), f"音源 {axis.upper()}")
                           for axis in "xyz"]) / 1000
    elif room.source_mode == model.FLOOR_CENTER:
        if not hemi:
            raise ValueError("無響室の音源は室の中心または任意位置を選んでください")
        source[2] = 0.
    if np.any(source > upper) or np.any(source < lower) or (hemi and source[2] < 0):
        raise ValueError("音源が楔先端間の外にあります。躯体の隅からの座標を確認してください")
    traces = make_traces(room, lower, upper, source)
    if np.any(source >= upper) or np.any(source[:2] <= lower[:2]) or (not hemi and source[2] <= lower[2]):
        raise ValueError("音源を楔先端の面より室内側に置いてください")
    return Geometry(shell, lower, upper, source, tuple(faces), traces, room.reflection_plane,
                    reflection_offsets(room, faces))


def make_traces(room, lower, upper, source):
    measured = number(room.measurement_range, "測定範囲")
    evaluated = number(room.evaluation_range, "成立範囲")
    if not STEP <= evaluated <= measured:
        raise ValueError("成立範囲は 0.1 m 以上、測定範囲以下にしてください")
    if not room.traces:
        raise ValueError("測線を 1 本以上選んでください")
    hemi = room.room_kind == model.HEMI
    clear_lo = lower + CLEARANCE
    if hemi:
        clear_lo[2] = 0.
    clear_hi = upper - CLEARANCE
    traces = []
    for index in sorted(room.traces):
        delta = lower + TARGETS[index] * (upper - lower) - source
        length = np.linalg.norm(delta)
        if length <= 1e-12:
            raise ValueError(f"{TRACE_NAMES[index]}の終点が音源と同じ位置です")
        unit = delta / length
        with np.errstate(divide="ignore", invalid="ignore"):
            limits = np.where(unit > 0, (clear_hi - source) / unit,
                              np.where(unit < 0, (clear_lo - source) / unit, np.inf))
        end = min(measured, length, float(limits.min()))
        count = int(np.floor((end + 1e-10) / STEP))
        if count > 2000:
            raise ValueError("測線は 1 本につき 2000 点までです。測定範囲を短くしてください")
        distances = STEP * np.arange(1, count + 1)
        points = source + distances[:, None] * unit
        keep = ((points >= clear_lo - 1e-10) & (points <= clear_hi + 1e-10)).all(axis=1)
        evaluate = distances[keep] <= evaluated + 1e-10
        if not evaluate.any():
            raise ValueError(f"{TRACE_NAMES[index]}の成立範囲に測定点がありません。"
                             "楔先端から 0.1 m 離れるよう音源位置と範囲を確認してください")
        warning = ""
        if end < measured - 1e-10 or not keep.all():
            kept = distances[keep]
            warning = f"{TRACE_NAMES[index]}は楔先端から 0.1 m 離し、{kept[0]:g}〜{kept[-1]:g} m を計算"
        traces.append(Trace(index, distances[keep], points[keep], evaluate, warning))
    return traces


def images(source, size, order, *, floor_source=False):
    """反射面の箱の低い角を原点に、像の座標と各面の反射回数を返す。直接音が先頭。"""
    cells = [(0, 0, 0)]
    axis = range(-order, order + 1)
    # z＝0 の音源では鉛直添字 2m−1 と 2m（高さ +2mL）、−2m と −2m−1（高さ −2mL）、0 と −1 が重なり、
    # 後者は前者より床反射が 1 回多い。代表（正の奇数・0 以下の偶数）だけ数えて次数上限を当て、相手を加える。
    vertical = [z for z in axis if (z % 2 == 1) == (z > 0)] if floor_source else axis
    cells.extend(cell for cell in product(axis, axis, vertical)
                 if 0 < sum(map(abs, cell)) <= order)
    if floor_source:
        cells += [(x, y, z + 1 if z > 0 else z - 1) for x, y, z in cells]
    cells = np.array(cells, dtype=int)
    steps = abs(cells)
    near, far = (steps + 1) // 2, steps // 2
    counts = np.empty((len(cells), 6), dtype=int)
    counts[:, ::2] = np.where(cells < 0, near, far)
    counts[:, 1::2] = np.where(cells > 0, near, far)
    positions = (cells + cells % 2) * size + (-1.) ** cells * source
    return positions, counts


def path_spectra(frequencies, coefficients, counts, air, *, coherent, absorb):
    """各周波数・各経路の反射係数と、共通の距離減衰の指数を求める。"""
    strength = np.empty((len(frequencies), len(counts)), dtype=complex)
    for start in range(0, len(frequencies), 8):
        stop = start + 8
        strength[start:stop] = np.prod(coefficients[start:stop, None, :] ** counts[None, :, :], axis=2)
    decay = air.absorption_coefficient(frequencies) / 2 if absorb else np.zeros_like(frequencies)
    exponent = decay + (2j * np.pi * frequencies / air.sound_velocity if coherent else 0.)
    return strength, exponent


def pressure_energy(ranges, strength, exponent, *, coherent):
    """受音点×経路の距離から全経路・直接経路のパワーを周波数ごとに返す。"""
    power = np.empty((len(ranges), len(exponent)))
    direct = np.empty_like(power)
    # 帯域をまたぐ大きな三次元配列を作らない。
    for start in range(0, len(exponent), 8):
        stop = start + 8
        for first in range(0, len(ranges), 128):
            last = first + 128
            distance = ranges[first:last]
            amplitudes = (strength[start:stop, None, :]
                          * np.exp(-exponent[start:stop, None, None] * distance) / distance)
            total = abs(amplitudes.sum(axis=2)) ** 2 if coherent else (abs(amplitudes) ** 2).sum(axis=2)
            power[first:last, start:stop] = total.T
            direct[first:last, start:stop] = abs(amplitudes[:, :, 0].T) ** 2
    return power, direct


def evaluate_deviation(trace, power, direct, reference):
    if not np.isfinite(power).all() or np.any(power <= 0) or np.any(direct <= 0):
        raise ValueError(f"{trace.name}で音圧が 0 または非有限となり、偏差を求められません")
    if reference == model.DIRECT:
        return 10 * np.log10(power / direct)
    level = 10 * np.log10(power)
    mask = trace.evaluate
    heights = [fit_reference(trace.distances[mask], row[mask]) for row in level.T]
    return level - heights + 20 * np.log10(trace.distances[:, None])


def calculate(project):
    room = project.room
    geometry = geometry_for(project)
    order = model._number(room.reflection_order, "反射次数", int)
    if not 1 <= order <= MAX_ORDER:
        raise ValueError(f"反射次数は 1〜{MAX_ORDER} にしてください")
    low = number(room.room_f_min, "周波数の下限")
    high = number(room.room_f_max, "周波数の上限")
    if not 0 < low <= high:
        raise ValueError("周波数は 0 Hz より大きくし、下限を上限以下にしてください")
    bands = np.array([f for f in ab.THIRD_OCTAVE_NOMINAL if low <= f <= high])
    if not bands.size:
        raise ValueError("指定範囲に 1/3 オクターブ中心周波数の呼び値がありません")
    if room.room_frequency == model.BAND:
        lo, hi = ab.band_edges(bands, ab.BAND_WIDTH_THIRD)
        samples = np.geomspace(lo, hi, wa.BAND_SAMPLE_COUNT, axis=1)
    else:
        samples = ab.exact_midband(bands)[:, None]
    frequencies = samples.ravel()
    air = Atmosphere(number(room.room_temperature, "室温"), number(room.humidity, "相対湿度"))
    hemi = room.room_kind == model.HEMI
    cache = {}
    coefficients = np.ones((len(frequencies), 6), dtype=complex)
    for index, face in enumerate(geometry.faces):
        if face is None:
            continue
        args = face.args
        key = face.condition.key
        limit = args["modes"] * sound_velocity(args["temperature"]) / args["width"]
        invalid = np.argwhere(samples >= limit)
        if invalid.size:
            i, j = invalid[0]
            raise ValueError(f"{face.condition.name}（{model.FACE_NAMES[index]}）の {bands[i]:g} Hz 帯域で"
                             f"計算点 {samples[i, j]:.6g} Hz が上限 {limit:.6g} Hz 以上です")
        if key not in cache:
            try:
                cache[key] = wa.wedge_reflection(frequencies, **args)
            except (ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
                raise ValueError(f"{face.condition.name}（{model.FACE_NAMES[index]}）の反射率計算で停止しました。{error}") from error
        coefficients[:, index] = cache[key]
        # 室内伝搬と同じ波数で、垂直入射時の往復経路増分 2d の位相遅れを相殺する。
        d = geometry.offsets[index]
        if d:
            coefficients[:, index] *= np.exp(4j * np.pi * frequencies * d / air.sound_velocity)
    origin = geometry.reflection_lower
    source = geometry.source - origin
    floor_source = hemi and source[2] == 0.
    positions, counts = images(source, geometry.reflection_upper - origin, order,
                               floor_source=floor_source)
    coherent = room.summation == model.COMPLEX_SUM
    spectra = path_spectra(frequencies, coefficients, counts, air,
                           coherent=coherent, absorb=room.air_absorption)
    deviations, maximum = [], []
    for trace in geometry.traces:
        points = trace.points - origin
        ranges = np.linalg.norm(points[:, None, :] - positions, axis=2)
        power, direct = pressure_energy(ranges, *spectra, coherent=coherent)
        # 床上の音源では直接像と 1 次床像が同じ位置。半自由音場の基準にも両方を含める。
        if floor_source:
            direct *= 4 if coherent else 2
        power = power.reshape((len(points), *samples.shape)).mean(axis=2)
        direct = direct.reshape((len(points), *samples.shape)).mean(axis=2)
        delta = evaluate_deviation(trace, power, direct, room.reference)
        deviations.append(delta)
        maximum.append(abs(delta[trace.evaluate]).max(axis=0))
    tolerance = np.array([tolerance_of(f, hemi=hemi) for f in bands])
    return Result(geometry, room, bands, tolerance, deviations, np.array(maximum), air.sound_velocity)
