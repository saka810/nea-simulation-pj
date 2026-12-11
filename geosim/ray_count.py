"""計算方法と虚像法の品質基準から推奨音線数を決める。

豊田氏の修正版 backtrace_rev.f90（2026-10-19）の改善 3 に合わせたもの。

距離 c·t の虚音源から、半径 r の受音球に届く音線の本数の期待値は
（Vorländer 1989 の式(8)）

    k(t) = N r² / (4 (c t)²)

1 本も届かなければその虚音源は見つからない。その確率は e^{-k}。
そこで基準時刻 t に期待する命中数 k から本数を決める（同 式(9)）：

    N = 4 k (c t)² / r²

修正版の既定は t = 3 s・k = 3（見落とす確率 e^{-3} ≈ 5%）で約 1,250 万本。

★**計算時間を優先して本数を指定することもできる**（2026-10-21 ユーザー指示
「計算時間優先で、任意で本数を決めたい場合もあります。その場合、足りない時は、
精度怪しい、という表示を出すようにしてください」）。そのときは
応答の長さの時刻で期待値が 1 本を切ったら**精度が怪しい**と知らせ、
期待値が 1 本になる時刻（それより後は見落としが多い）を必ず添える。
"""
from dataclasses import dataclass
import math

AUTO = "auto"           # 計算方法ごとの推奨本数を使う
MANUAL = "manual"       # 本数を指定する
MODES = (AUTO, MANUAL)

T30_END_DECAY_DB = 35.0  # T30 の回帰区間の下端（−35 dB）
DEFAULT_HITS = 3.0      # 標準・厳密の期待値。1 − e^−3 ≈ 95% の経路を拾う
FAST_HITS = 1.5         # 速い設定の期待値。1 − e^−1.5 ≈ 78% の経路を拾う
# ★これを切ったら「精度が怪しい」。期待値 1 本＝見落とす確率 e^{-1} ≈ 37%
DOUBTFUL_HITS = 1.0

# 拡散音場での命中数の相対変動 1/√K を dB に換算すると約 4.34/√K。
# 指標用は 10 ms で 30 本（約 0.8 dB）、可聴化用は 1 ms で 10 本を確保する。
METRIC_BIN_SECONDS, METRIC_HITS = 0.010, 30
AURALIZATION_BIN_SECONDS, AURALIZATION_HITS = 0.001, 10

# ★★**反射回数の上限も応答の長さから決める**（2026-10-30。豊田氏の修正版 10-23 版の改善 7）。
#   それまでは `nref` を定数（既定 120）で与えていたので、**小さい室では応答の長さまで
#   届かなかった**（JR 研修室：平均自由行程 3.8 m × 120 回 ≒ 460 m ＝ 1.5 s で 500 万本の
#   ほぼ全部が上限で止まり、T20 が 3〜4 s の条件は後半が欠けていた）。
#   方向を均等に散らした `NREF_SAMPLE` 本を、伝搬距離が「音速 × 応答の長さ」に
#   達するまで反射回数の制限なしで追い（`loop_reflectionmesh.sample_reflections`）、
#   その最大反射回数に `nref_margin` を掛けた値を上限にする
#   - 余裕の既定は 1.25（豊田氏のメールの「AI の推奨値」。豊田氏自身は正確さ重視で 10）
#   - ★昔の project.json（`nref_mode` が無い）と反射回数を渡したプロジェクトは `manual`
#     （`rays_mode` と同じ約束。結果が黙って変わらないように）
NREF_AUTO = "auto"
NREF_MANUAL = "manual"
NREF_MODES = (NREF_AUTO, NREF_MANUAL)
DEFAULT_NREF_MARGIN = 1.25
NREF_SAMPLE = 100_000       # 試し追跡の本数（修正版の nsample）
NREF_CAP = 1_000_000        # 試し追跡で 1 本を追う反射回数の打ち切り（修正版の nrefcap）


def reflection_limit(max_reflections, margin=DEFAULT_NREF_MARGIN):
    """試し追跡の最大反射回数から上限を決める（修正版の `nref = ceiling(nrefmrg * kmax)`）。"""
    return max(1, int(math.ceil(float(margin) * int(max_reflections))))


def rays_for(time, radius, hits=DEFAULT_HITS, sound_velocity=343.0):
    """時刻 `time` [s] で受音球に `hits` 本届く音線の本数。"""
    if time <= 0 or radius <= 0 or hits <= 0:
        raise ValueError("応答の長さ・受音球の半径・届いてほしい本数は正の値にしてください")
    return int(math.ceil(4.0 * hits * (sound_velocity * time) ** 2 / radius ** 2))


def expected_hits(rays, time, radius, sound_velocity=343.0):
    """音線 `rays` 本のとき、時刻 `time` [s] で受音球に届く本数の期待値。"""
    return rays * radius ** 2 / (4.0 * (sound_velocity * time) ** 2)


def time_for_hits(rays, radius, hits=1.0, sound_velocity=343.0):
    """届く本数の期待値が `hits` 本になる時刻 [s]。それより後は見落としが増える。"""
    return math.sqrt(rays * radius ** 2 / (4.0 * hits)) / sound_velocity


def miss_probability(hits):
    """期待値 `hits` 本のとき、その虚音源を見落とす確率 e^{-k}。"""
    return math.exp(-hits)


@dataclass(frozen=True)
class ImageBasis:
    """虚像法の自動音線数に使う時刻と命中数。"""

    quality: str
    time: float
    hits: float = DEFAULT_HITS
    fallback_reason: str = ""


def image_basis(quality, max_time, statistical=None, unavailable_reason=""):
    """最長帯域の統計残響時間から、虚像法の基準を選ぶ。"""
    if quality == "strict":
        return ImageBasis("strict", max_time)
    times = () if statistical is None else statistical["eyring_knudsen"]
    if unavailable_reason or not len(times) or not all(math.isfinite(t) and t > 0 for t in times):
        reason = unavailable_reason or ("統計残響時間がありません" if statistical is None else
                                        "有限で正の統計残響時間が出ない帯域があります")
        return ImageBasis("strict", max_time, fallback_reason=reason)
    time = (T30_END_DECAY_DB / 60.0) * max(times)
    if time > max_time:
        return ImageBasis("strict", max_time, fallback_reason="−35 dB の時刻が応答の長さを超えます")
    return ImageBasis(quality, time, FAST_HITS if quality == "fast" else DEFAULT_HITS)


def recommended_rays(method, volume, radius, max_time, hits=DEFAULT_HITS, sound_velocity=343.0,
                     *, basis=None):
    """選択した方式の推奨本数と自動設定値を返す。"""
    from project import validate_calc_method

    validate_calc_method(method)
    if not all(math.isfinite(value) and value > 0 for value in (radius, max_time, sound_velocity)):
        raise ValueError("受音球の半径・応答の長さ・音速は正の値にしてください")
    result = {}
    if method != "ray":
        time, target = (basis.time, basis.hits) if basis is not None else (max_time, hits)
        result["虚像法"] = rays_for(time, radius, target, sound_velocity)
    if method != "image":
        if volume is None or not math.isfinite(volume) or volume <= 0:
            raise ValueError("音線法の推奨本数には正の室容積が必要です。モデルを読むか室容積を指定してください")
        rate = math.pi * radius ** 2 * sound_velocity / volume
        result["音線法 指標用"] = math.ceil(METRIC_HITS / (rate * METRIC_BIN_SECONDS))
        result["音線法 可聴化用"] = math.ceil(AURALIZATION_HITS / (rate * AURALIZATION_BIN_SECONDS))
    automatic = max(value for label, value in result.items() if label != "音線法 可聴化用")
    return result, automatic


class Plan:
    """使う音線の本数と、その見込み（期待値・見落とし・注意）。"""

    def __init__(self, mode, rays, time, radius, sound_velocity,
                 method="image", recommendations=None, automatic=None, volume_missing=False,
                 quality="standard", basis=None):
        self.mode = mode
        self.rays = int(rays)
        self.time = float(time)
        self.radius = float(radius)
        self.sound_velocity = float(sound_velocity)
        self.hits = expected_hits(self.rays, self.time, self.radius, self.sound_velocity)
        self.one_hit_time = time_for_hits(self.rays, self.radius, 1.0, self.sound_velocity)
        self.miss = miss_probability(self.hits)
        self.method = method
        self.recommendations = recommendations or {}
        self.automatic = automatic
        self.volume_missing = volume_missing
        self.quality = quality
        self.basis = basis

    @property
    def doubtful(self):
        """手動指定では応答の末尾で期待値が 1 本を切ったら注意する。"""
        return self.mode == MANUAL and self.method != "ray" and self.hits < DOUBTFUL_HITS

    @property
    def mode_label(self):
        if self.mode != AUTO:
            return "指定"
        return "自動（方式別の推奨）"

    @property
    def strict_rays(self):
        return rays_for(self.time, self.radius, DEFAULT_HITS, self.sound_velocity)

    def basis_summary(self):
        """虚像法の基準と、厳密を選んだ場合の虚像法の本数を示す。"""
        if self.basis is None:
            return None
        from project import RAYS_QUALITIES

        basis = self.basis
        point = "応答の末尾" if basis.quality == "strict" else "−35 dB の時刻"
        percent = (1.0 - miss_probability(basis.hits)) * 100
        text = (f"音線数の基準：{RAYS_QUALITIES[basis.quality]}（{point} "
                f"{basis.time:.4g} 秒で {percent:.0f}%）→ {self.recommendations['虚像法']:,} 本。"
                f"厳密なら {self.strict_rays:,} 本")
        if basis.fallback_reason:
            text += f"（{RAYS_QUALITIES[self.quality]}から厳密に切替。{basis.fallback_reason}）"
        return text

    def summary(self):
        """1 行で：本数・期待値・見落とし。"""
        text = f"音線 {self.rays:,} 本（{self.mode_label}）"
        if self.recommendations:
            text += "／推奨 " + "・".join(f"{label} {count:,} 本"
                                            for label, count in self.recommendations.items())
        if self.volume_missing:
            text += "／室容積が不明のため音線法の推奨本数は算出できません"
        if self.method == "ray":
            return text
        return (f"{text}／応答の長さ {self.time:g} s の時刻で"
                f"届く本数の期待値 {self.hits:.2f} 本（見落とす確率 {self.miss * 100:.0f}%）／"
                f"期待値が 1 本になる時刻 {self.one_hit_time:.2f} s")

    def warning(self):
        """精度が怪しいときの知らせ。怪しくなければ None。"""
        if not self.doubtful:
            if self.mode == MANUAL and self.automatic is not None and self.rays < self.automatic:
                return f"★指定した音線 {self.rays:,} 本は推奨 {self.automatic:,} 本を下回ります"
            listen = self.recommendations.get("音線法 可聴化用")
            if self.mode == MANUAL and listen is not None and self.rays < listen:
                return f"★指定した音線 {self.rays:,} 本は可聴化用の推奨 {listen:,} 本を下回ります"
            return None
        need = rays_for(self.time, self.radius, DOUBTFUL_HITS, self.sound_velocity)
        return (f"★精度が怪しい：音線 {self.rays:,} 本では、{self.one_hit_time:.2f} s より後の"
                f"反射音の多くを見落とします（応答の長さ {self.time:g} s の時刻で期待値 "
                f"{self.hits:.2f} 本・見落とす確率 {self.miss * 100:.0f}%）。"
                f"後半の残響（T20 / T30）は当てにしないでください。"
                f"期待値 1 本なら {need:,} 本、{DEFAULT_HITS:g} 本なら "
                f"{rays_for(self.time, self.radius, DEFAULT_HITS, self.sound_velocity):,} 本です")

    def rows(self):
        """計算情報の表に並べる行（項目, 値）。"""
        rows = [("音線数の決め方", self.mode_label),
                ("音線数", self.rays),
                ("応答の長さの時刻で届く本数の期待値", round(self.hits, 3)),
                ("その時刻で見落とす確率 [%]", round(self.miss * 100, 1)),
                ("届く本数の期待値が 1 本になる時刻 [s]", round(self.one_hit_time, 3))]
        if self.method == "ray":
            rows = rows[:2]
        if self.basis is not None:
            from project import RAYS_QUALITIES

            rows.extend([("音線数の設定基準（虚像法）", RAYS_QUALITIES[self.quality]),
                         ("音線数の基準（虚像法）", RAYS_QUALITIES[self.basis.quality]),
                         ("音線数の基準時刻 [s]", self.basis.time),
                         ("基準時刻で届いてほしい本数", self.basis.hits),
                         ("厳密の推奨音線数（虚像法）", self.strict_rays)])
            if self.basis.fallback_reason:
                rows.append(("厳密に切り替えた理由", self.basis.fallback_reason))
        rows.extend((f"推奨音線数（{label}）", count) for label, count in self.recommendations.items())
        if self.volume_missing:
            rows.append(("音線法の推奨音線数", "室容積が不明のため算出不可"))
        if (warning := self.warning()):
            rows.append(("精度の注意", warning))
        return rows


def plan(project, sound_velocity=None, volume=None, *, statistical=None, unavailable_reason=""):
    """プロジェクトの設定から使う本数を決める。→ `Plan`"""
    if sound_velocity is None:
        from atmosphere import Atmosphere
        sound_velocity = Atmosphere(temperature=project.temperature,
                                    humidity=project.humidity,
                                    pressure=project.pressure).sound_velocity
    mode = getattr(project, "rays_mode", MANUAL) or MANUAL
    if mode not in MODES:
        raise ValueError(f"音線数の決め方が分かりません: {mode!r}（{' / '.join(MODES)}）")
    from project import validate_rays_quality

    quality = validate_rays_quality(getattr(project, "rays_quality", "standard"))
    time, radius = float(project.max_time), float(project.radius)
    method = getattr(project, "calc_method", "image")
    basis = (image_basis(quality, time, statistical, unavailable_reason)
             if mode == AUTO and method != "ray" else None)
    hits_wanted = (float(getattr(project, "rays_hits", None) or DEFAULT_HITS)
                   if mode == MANUAL and method != "ray" else DEFAULT_HITS)
    volume_missing = (mode == MANUAL and method != "image" and
                      (volume is None or not math.isfinite(volume) or volume <= 0))
    if volume_missing and method == "ray":
        recommendations, automatic = {}, None
    else:
        recommendations, automatic = recommended_rays(
            "image" if volume_missing else method, volume, radius, time, hits_wanted, sound_velocity,
            basis=basis)
    rays = automatic if mode == AUTO else int(project.rays)
    return Plan(mode, rays, time, radius, sound_velocity,
                method, recommendations, automatic, volume_missing, quality, basis)
