"""条件ごとの経過時間。共有した工程は実際に呼ばれた回数だけ積算する。"""
import csv
import os
from time import perf_counter

from project import MIX_PREFIX, RESULT_DIR

STAGES = ("DXF読込", "音線生成", "追跡", "重複削除", "バックトレース", "インパルス応答", "指標")


class StageTimes:
    def __init__(self):
        self.seconds = dict.fromkeys(STAGES, 0.0)
        self.calls = dict.fromkeys(STAGES, 0)
        self.cache_hits = 0
        self.echogram_seconds = 0.0
        self.echogram_rays = 0
        self.opening_seconds = 0.0
        self.pairs = 0
        self.start = perf_counter()

    def call(self, stage, func, *args, **kwargs):
        start = perf_counter()
        result = func(*args, **kwargs)
        self.record(stage, start)
        return result

    def record(self, stage, start):
        self.seconds[stage] += perf_counter() - start
        self.calls[stage] += 1

    def rows(self, project, sources, elapsed):
        rows = [("計算モード", "直接音のみ" if project.direct_only else "反射あり"),
                ("音源数", sources), ("音源×受音点の組数", self.pairs),
                ("経路再利用の組数", self.cache_hits)]
        if project.ray_echogram:
            rows.extend([("音線エコーグラム [s]", self.echogram_seconds),
                         ("音線エコーグラムの本数（全音源計）", self.echogram_rays)])
        for stage in STAGES:
            state = "実測" if self.calls[stage] else "未実行"
            if stage == "DXF読込" and not self.calls[stage]:
                state = "モデル再利用"
            if stage in STAGES[1:5] and self.cache_hits:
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


def estimate(project, sources, pairs, info_file):
    """同じ計算モードの前回の実測から、共有工程と点ごとの工程を別々に換算する。"""
    mode = "直接音のみ" if project.direct_only else "反射あり"
    for name in project.name_candidates(info_file):
        path = os.path.join(project.result_dir(), name)
        if not os.path.isfile(path):
            continue
        try:
            with open(path, encoding="utf-8-sig", newline="") as stream:
                rows = dict(csv.reader(stream))
            if rows.get("計算モード") != mode:
                continue
            dx = float(rows["DXF読込 [s]"])
            generation = float(rows["音線生成 [s]"])
            trace = float(rows["追跡 [s]"])
            remainder = float(rows["実測合計 [s]"]) - dx - generation - trace
            if not project.direct_only and not int(rows["経路再利用の組数"]):
                generation *= project.rays / int(rows["本計算の音線数"])
                trace *= (project.rays * project.nref /
                          (int(rows["本計算の音線数"]) * int(rows["最大反射回数"])))
            seconds = (dx + (generation + trace) * sources / int(rows["音源数"])
                       + max(0, remainder) * pairs / int(rows["音源×受音点の組数"]))
            return f"約 {seconds:.1f} 秒（前回と同程度の経路再利用を仮定）"
        except (ValueError, KeyError, ZeroDivisionError, OSError) as error:
            print(f"[見積もり] 前回の計算情報を使用できません: {error}")
    # HBN240018、test.dxf、8帯域・0.25秒、6受音点・図なしの初回実測。
    if project.direct_only:
        seconds = 0.0054 + pairs * 1.36 / 6
    else:
        generation = 0.000132 * project.rays / 8000
        trace = 0.442 * project.rays * project.nref / (8000 * 12)
        seconds = 0.005 + sources * (generation + trace) + pairs * 2.49 / 6
    return f"約 {seconds:.1f} 秒（箱モデル・図なしの参考実測。対象室の実測なし）"
