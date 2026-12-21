"""条件ごとの経過時間。共有した工程は実際に呼ばれた回数だけ積算する。"""
import csv
from dataclasses import dataclass
import math
import os
import platform
from time import perf_counter

from project import MIX_PREFIX, RESULT_DIR

STAGES = ("DXF読込", "音線生成", "追跡", "重複削除", "バックトレース", "インパルス応答", "指標",
          "音線法後段", "音線法出力")


class StageTimes:
    def __init__(self):
        self.seconds = dict.fromkeys(STAGES, 0.0)
        self.calls = dict.fromkeys(STAGES, 0)
        self.cache_hits = 0
        self.image_cache_hits = 0
        self.trace_backend = "Python"
        self.trace_threads = 0
        self.echogram_seconds = 0.0
        self.echogram_rays = 0
        self.opening_seconds = 0.0
        self.ray_mix = None
        self.pairs = 0
        self.start = perf_counter()
        self.pool = None
        self.workers = 1
        self.cpu_label = ""
        self.estimate = None
        self.preparation = 0.0

    def call(self, stage, func, *args, **kwargs):
        start = perf_counter()
        result = func(*args, **kwargs)
        self.record(stage, start)
        return result

    def record(self, stage, start):
        self.seconds[stage] += perf_counter() - start
        self.calls[stage] += 1

    def rows(self, project, sources, elapsed):
        used = max(1, self.trace_threads, self.pool.used_workers if self.pool is not None else 0)
        rows = [("計算モード", "直接音のみ" if project.direct_only else "反射あり"),
                ("使ったコア数", used),
                ("実行時に選んだコア数", self.workers),
                ("コア数の指定の仕方", self.cpu_label),
                ("音源数", sources), ("音源×受音点の組数", self.pairs),
                ("経路再利用の組数", self.cache_hits),
                ("虚像経路再利用の組数", self.image_cache_hits),
                ("バックトレースの実行回数", self.calls["バックトレース"]),
                ("追跡の実行回数", self.calls["追跡"]),
                ("本追跡の実装", self.trace_backend if self.calls["追跡"] else "未実行"),
                ("本計算前の準備 [s]", self.preparation)]
        if self.estimate is not None:
            rows.extend(self.estimate.rows())
        if project.ray_echogram:
            rows.extend([("音線エコーグラム [s]", self.echogram_seconds),
                         ("音線エコーグラムの本数（全音源計）", self.echogram_rays)])
        if self.ray_mix is not None:
            sources_used, written, seconds = self.ray_mix
            rows.extend([("音線法の合成 音源数", sources_used),
                         ("音線法の合成 出力件数", written),
                         ("音線法の合成 [s]", seconds)])
        for stage in STAGES:
            state = "実測" if self.calls[stage] else "未実行"
            if stage == "DXF読込" and not self.calls[stage]:
                state = "モデル再利用"
            if ((stage in STAGES[1:3] and self.cache_hits) or
                    (stage in STAGES[3:5] and self.image_cache_hits)):
                state = "一部再利用" if self.calls[stage] else "再利用"
            rows.extend([(stage + " [s]", self.seconds[stage]),
                         (stage + " の状態", state),
                         (stage + " 1音源×1受音点 [s]", self.seconds[stage] / self.pairs)])
        rows.append(("1音源×1受音点 [s]", elapsed / self.pairs))
        if self.calls["追跡"] and project.rays * project.nref > 0:
            per_source = self.seconds["追跡"] / self.calls["追跡"]
            rows.extend([("追跡1音線 [s]", per_source / project.rays),
                         ("追跡1反射 [s]", per_source / project.nref),
                         ("追跡1音線×1反射 [s]", per_source / (project.rays * project.nref))])
        if project.direct_only:
            rows.append(("残響時間・明瞭度", "直接音のみのため出さない"))
        return rows


def saved_info(project):
    """結果を再集計するときに、実際に使った条件と受音点数を取得する。"""
    for name in project.name_candidates("計算情報.csv"):
        path = os.path.join(project.path(RESULT_DIR), name)
        if os.path.isfile(path):
            with open(path, encoding="utf-8-sig", newline="") as stream:
                return dict(csv.reader(stream))
    return {}


def receiver_count(project, tag):
    key = tag or "src1"
    if key.startswith(MIX_PREFIX):
        key = "src1"
    counts = getattr(project, "_receiver_counts", None)
    if counts is not None:
        return counts.get(key)
    value = saved_info(project).get(key + " 受音点数")
    return int(value) if value is not None else None


def _previous(project, info_file):
    mode = "直接音のみ" if project.direct_only else "反射あり"
    for name in project.name_candidates(info_file):
        path = os.path.join(project.result_dir(), name)
        if not os.path.isfile(path):
            continue
        try:
            with open(path, encoding="utf-8-sig", newline="") as stream:
                rows = dict(csv.reader(stream))
            if rows.get("計算モード") == mode and rows.get("本追跡の実装") != "C++":
                return rows
        except (ValueError, OSError, csv.Error) as error:
            print(f"[見積もり] 前回の計算情報を使用できません: {error}")
    return {}


def _duration(seconds):
    if seconds < 60:
        return f"{seconds:.1f} 秒"
    hours, minutes = divmod(round(seconds / 60), 60)
    return f"{hours} 時間 {minutes} 分" if hours else f"{minutes} 分"


@dataclass
class Estimate:
    seconds: float
    detail: str
    trace: float | None = None
    serial_trace: float | None = None
    segments: float | None = None
    efficiency: float | None = None
    receivers: int = 0

    @property
    def message(self):
        return f"[見積もり] 約 {_duration(self.seconds)}（{self.detail}）"

    def rows(self):
        rows = [("概算 [s]", self.seconds), ("概算の対象と根拠", self.detail)]
        if self.trace is not None:
            rows.extend([("追跡の概算 [s]", self.trace),
                         ("追跡の直列換算 [s]", self.serial_trace),
                         ("試し追跡から推定した1音線あたりの区間数", self.segments),
                         ("概算で用いた並列効率", self.efficiency),
                         ("概算の受音判定点数（音源あたり）", self.receivers)])
        return rows


def _efficiency(previous, workers, receivers, backend="Python"):
    if workers == 1:
        return 1.0, ""
    try:
        # ★前回と追跡の実装が違えば並列の伸びも違うので使わない（「本追跡の実装」の行が無い
        #   昔の計算情報は従来の追跡）
        if (previous.get("本追跡の実装", "Python") == backend
                and previous.get("PC 名") == platform.node()
                and int(previous["使ったコア数"]) == workers
                and int(previous["概算の受音判定点数（音源あたり）"]) == receivers
                and int(previous["追跡の実行回数"]) == int(previous["音源数"])):
            efficiency = (float(previous["追跡の直列換算 [s]"])
                          / float(previous["追跡 [s]"]) / workers)
            if math.isfinite(efficiency) and efficiency > 0:
                return efficiency, "、並列効率は同じ PC・コア数の前回実測"
    except (KeyError, ValueError, ZeroDivisionError):
        pass
    # docs/高速化の説明.md §9、2026-12-11、HBN240018（論理 24 コア）の実測。
    # 箱モデルの追跡の並列効率は、受音経路が少ない条件で 6 コア 90%・12 コア 42%、
    # 数百万本の条件で 6 コア 33%・12 コア 13%（親プロセスの 1 コア処理が残るため）。
    # ★条件で大きく変わるので暫定の中間値。同じ PC・コア数の前回実測があれば
    #   そちらを使う（上の分岐）。
    # ★2026-12-11 追記：大規模アリーナのモデル（849 パッチ）の追跡は 6 コア 5.5 倍・
    #   12 コア 5.8 倍・24 コア 4.4 倍。ネアシムと無関係な単純計算でもこの PC は
    #   12 個同時で 6〜7.5 倍までしか伸びない（性能コア 8 ＋効率コア 8）。
    #   そこで「コア数 × 0.9、ただし 5.5 倍まで」とする。PC が違えば上限も違うので暫定
    if backend == "Numba":
        # 2026-12-21、HBN230137（Core i7-12700・物理 12 コア・論理 20）、川崎アリーナ 431 パッチ・
        # 40 万本の実測。スレッドで回すので親プロセスの 1 コア処理が残りにくい：
        # 2 スレッド 1.97 倍・5 で 4.64 倍・10 で 8.17 倍・14 で 9.18 倍・20 で 11.0 倍。
        # 追跡のあと Python のリストへ直す部分は 1 スレッドなので控えめに「× 0.8、8 倍まで」。暫定
        speedup = min(0.8 * workers, 8.0)
        return speedup / workers, f"、並列の伸びは暫定 {speedup:.1f} 倍"
    speedup = min(0.9 * workers, 5.5)
    return speedup / workers, f"、並列の伸びは暫定 {speedup:.1f} 倍"


def estimate(project, sources, pairs, info_file, *, sample=None, workers=1, receivers=0,
             backend="Python"):
    """対象モデルの試し追跡と、利用できる前回の計算情報から秒数を見積もる。

    `backend` は本追跡に使う実装（"Python"／"Numba"）。試し追跡も同じ実装で測ったものを渡す。
    """
    previous = _previous(project, info_file)
    if project.direct_only:
        try:
            dx = float(previous["DXF読込 [s]"])
            generation = float(previous["音線生成 [s]"])
            trace = float(previous["追跡 [s]"])
            rest = float(previous["実測合計 [s]"]) - dx - generation - trace
            seconds = (dx + (generation + trace) * sources / int(previous["音源数"])
                       + max(0, rest) * pairs / int(previous["音源×受音点の組数"]))
            if math.isfinite(seconds) and seconds >= 0:
                return Estimate(seconds, "前回の実測から換算、直接音のみ")
        except (KeyError, ValueError, ZeroDivisionError):
            pass
        # HBN240018、test.dxf、8 帯域・0.25 秒、6 受音点・図なしの初回実測。
        return Estimate(0.0054 + pairs * 1.36 / 6, "直接音のみ、箱モデル・図なしの参考実測")

    seconds_per_ray, segments = sample
    serial = seconds_per_ray * project.rays * sources
    efficiency, basis = _efficiency(previous, workers, receivers, backend)
    trace = serial / (workers * efficiency)
    rest = None
    try:
        from project import CALC_METHODS
        method = getattr(project, "calc_method", "image")
        if (previous.get("計算方法", CALC_METHODS["image"]) == CALC_METHODS[method]
                and not int(previous["経路再利用の組数"])):
            elapsed = float(previous["実測合計 [s]"])
            if "本計算前の準備 [s]" in previous:
                after_trace = elapsed - float(previous["本計算前の準備 [s]"]) - float(previous["追跡 [s]"])
            else:
                after_trace = elapsed - sum(float(previous[stage + " [s]"]) for stage in STAGES[:3])
            if math.isfinite(after_trace) and after_trace >= 0:
                rest = after_trace * pairs / int(previous["音源×受音点の組数"])
    except (KeyError, ValueError, ZeroDivisionError):
        pass
    detail = f"追跡 {_duration(trace)}、{workers} コア{basis}。"
    if rest is None:
        detail += "追跡のみの概算"
    else:
        detail += f"追跡以外 {_duration(rest)} は前回実測から換算"
    if project.nref_mode == "auto":
        detail += "。反射上限を決める試し追跡は別途"
    return Estimate(trace + (rest or 0.0), detail, trace, serial, segments, efficiency, receivers)
