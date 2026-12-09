"""吸音材のデータと、吸音率の種類の変換。

## 何を解決するモジュールか

1. **吸音率の「種類」を取り違えない**
   カタログに載っている吸音率には少なくとも 2 種類ある。

   | 種類 | 測り方 | 特徴 |
   |---|---|---|
   | **垂直入射吸音率** α_n | 音響管（インピーダンス管） | 正面から当てた場合だけ。1 を超えない |
   | **残響室法吸音率** α_s | 残響室でランダム入射 | **1 を超えることがある**（試料端部の回折等） |

   本 PJ の反射計算（`sound_ray.energy_decay`、書籍 式2.64）が要求するのは
   **垂直入射吸音率**。残響室法の値をそのまま入れると `sqrt(1 - α)` が NaN になる。
   そこで Paris の式を逆に解いて変換する（`random_to_normal`）。

2. **材料を CAD から切り離す**
   CAD のレイヤ名で材料を判別するが、条件を変えるたびに CAD を編集するのは大変。
   そこで「レイヤ → 材料名」の対応を **`LayerAssignment` として外に持つ**。
   GUI からはこの対応表と `MaterialLibrary` を編集すればよく、DXF は触らない。

3. **Excel に無い材料を後から足せる**
   `MaterialLibrary.add()` で追加、`to_csv()` で書き戻せる。

## 使い方

    library = MaterialLibrary.from_csv("absorption.csv", kind="random")
    library.add("自作グラスウール", [0.2, 0.4, 0.7, 0.9, 0.9, 0.85, 0.8, 0.75])
    assignment = LayerAssignment({"1": "コンクリート", "2": "石膏ボード"})
    table = library.absorption_table(assignment, bands)    # → read_dxffile に渡す
"""

import csv
import json
import os
import re

import numpy as np

# 吸音率としてありえない大きさ。これを超える行はヘッダ（列名に中心周波数を書いたもの）
# とみなして読み飛ばす。残響室法でも 1.3 程度までなので 2 で十分区別できる
MAX_PLAUSIBLE_ABSORPTION = 2.0

# オクターブバンドの中心周波数 [Hz]。
# **既定は 8 バンド（63〜8k Hz）**。63 と 8k を対象外にする運用もあるので
# 6 バンド（125〜4k）も使える。バンド数は CSV の列数から自動判別する。
OCTAVE_BAND_FREQUENCIES_8 = np.array([63.0, 125.0, 250.0, 500.0,
                                      1000.0, 2000.0, 4000.0, 8000.0])
OCTAVE_BAND_FREQUENCIES_6 = np.array([125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0])
DEFAULT_OCTAVE_BANDS = OCTAVE_BAND_FREQUENCIES_8

# 吸音率の種類
KIND_NORMAL = "normal"      # 垂直入射吸音率（音響管）
KIND_RANDOM = "random"      # 残響室法吸音率（乱入射）
KINDS = (KIND_NORMAL, KIND_RANDOM)


# 帯域の幅。`1/1` = オクターブ、`1/3` = 1/3 オクターブ（2026-08-26）
BAND_WIDTH_OCTAVE = "1/1"
BAND_WIDTH_THIRD = "1/3"
BAND_WIDTHS = (BAND_WIDTH_OCTAVE, BAND_WIDTH_THIRD)

# ★★**呼び値と厳密中心周波数は別物**（IEC 61260-1:2014 / JIS C 1513-1:2020）。
#
#   呼び中心周波数   … 63 / 125 / …／160 / 315 / 630（3.6。**バンドを識別する名前**）
#   厳密中心周波数   … f_m = f_r · G^(x/b)（5.4.1 式(2)。**計算に使う周波数**）
#                      f_r = 1000 Hz ちょうど（5.3）、G = 10^(3/10)（5.2.1 式(1)）
#
# ★**表・ファイル名・列見出しは呼び値**のまま（報告書や吸音率表と数字がそろう）。
# ★**計算は厳密値**で行う（`exact_midband()`）。2026-09-16 にユーザー指示で
#   ベース 2（2^(n/3)）からベース 10 へ揃えた。ISO 9613-1 の表 1 も注5 のとおり
#   厳密中心周波数で計算されているので、空気吸収がその表と一致するようになる。
REFERENCE_FREQUENCY = 1000.0            # 基準周波数 f_r（JIS C 1513-1 5.3）
OCTAVE_RATIO = 10.0 ** (3.0 / 10.0)     # オクターブ周波数比 G = 1.995 26（5.2.1）

# 1/3 オクターブの呼び中心周波数（IEC 61260 / JIS C 1513 附属書 E）
THIRD_OCTAVE_NOMINAL = (
    12.5, 16.0, 20.0, 25.0, 31.5, 40.0, 50.0, 63.0, 80.0, 100.0, 125.0,
    160.0, 200.0, 250.0, 315.0, 400.0, 500.0, 630.0, 800.0, 1000.0,
    1250.0, 1600.0, 2000.0, 2500.0, 3150.0, 4000.0, 5000.0, 6300.0,
    8000.0, 10000.0, 12500.0, 16000.0, 20000.0)


# 基準の 1000 Hz から 3 格子おきが 1/1 の呼び値。
OCTAVE_NOMINAL = frozenset(THIRD_OCTAVE_NOMINAL[THIRD_OCTAVE_NOMINAL.index(1000) % 3::3])
_OCTAVE_NOMINAL_ASCENDING = tuple(sorted(OCTAVE_NOMINAL))
THIRD_ONLY_NOMINAL = frozenset(THIRD_OCTAVE_NOMINAL) - OCTAVE_NOMINAL


def band_ratio(band_width=BAND_WIDTH_OCTAVE):
    """帯域幅をオクターブ数で返す（`1/1` → 1.0、`1/3` → 1/3）。"""
    text = str(band_width or BAND_WIDTH_OCTAVE).strip()
    if text in ("1/3", "1/3oct", "1/3 oct", "third", "3"):
        return 1.0 / 3.0
    return 1.0


def is_third_octave(band_width):
    return abs(band_ratio(band_width) - 1.0 / 3.0) < 1.0e-9


def exact_midband(nominal):
    """**呼び中心周波数 → 厳密中心周波数**（JIS C 1513-1 5.4.1 式(2)）。

        f_m = f_r · G^(x/b)    f_r = 1000 Hz、G = 10^(3/10)

    1/3 オクターブの格子（b = 3）で最も近い x を選ぶ。オクターブの中心周波数は
    その格子の 3 つおきに乗るので、どちらの幅でも同じ 1 本の式で足りる。

    | 呼び値 | 厳密値 |
    |---|---|
    | 63 | 63.096 |
    | 125 | 125.89 |
    | 1000 | 1000.00 |
    | 4000 | 3981.1 |
    | 8000 | **7943.3** |
    | 160 / 315 / 630 | 158.49 / 316.23 / 630.96 |

    ★**すでに厳密値を渡しても値は変わらない**（いちばん近い格子点に丸めるだけ）。
    ★表示・ファイル名には使わない（そちらは呼び値のまま）。
    """
    nominal = np.asarray(nominal, dtype=float)
    index = np.round(10.0 * np.log10(nominal / REFERENCE_FREQUENCY))
    result = REFERENCE_FREQUENCY * 10.0 ** (index / 10.0)
    return result if np.ndim(nominal) else float(result)


def band_edges(centres, band_width=BAND_WIDTH_OCTAVE, exact=True):
    """各バンドの下端・上端 [Hz]。フィルタの遮断周波数に使う。

    **JIS C 1513-1 5.6.1 式(4)(5)**（IEC 61260-1）:

        f1 = f_m · G^(-1/(2b))      f2 = f_m · G^(+1/(2b))      G = 10^(3/10)

    オクターブ（b=1）なら f_m·G^∓0.5 ＝ ÷1.412 54 / ×1.412 54、
    1/3（b=3）なら f_m·G^∓(1/6) ＝ ×0.891 25 / ×1.122 02
    （規格 表 F.1 の不連続点と一致する）。

    ★★**√2 や 2^(1/6) ではない**（それはベース 2 フィルタ。規格 5.2.2 注記2 で
    「適合する確率は中心周波数が基準から離れるほど下がる」とされている側）。
    2026-09-16 にユーザー指示でベース 10 へ揃えた。差は 0.12%（オクターブ）と
    0.04%（1/3）で小さいが、規格に沿うほうが説明できる。

    `exact=False` にすると渡した中心周波数をそのまま使う（参照・検算用）。
    """
    centres = np.asarray(centres, dtype=float)
    centre = exact_midband(centres) if exact else centres
    half = band_ratio(band_width) / 2.0         # = 1/(2b)
    return centre * OCTAVE_RATIO ** (-half), centre * OCTAVE_RATIO ** half


def frequency_bands(band_number, band_width=BAND_WIDTH_OCTAVE, start=None):
    """帯域を識別する呼び中心周波数。

    引数:
        band_number  バンド数
        band_width   `1/1`（オクターブ。既定）か `1/3`
        start        いちばん低いバンドの中心周波数 [Hz]。
                     None ならオクターブは従来どおり（8→63、6→125）、
                     1/3 は 100 Hz から

    呼び値の表から連続して取る。1/1 の start は最寄りの呼び値から
    1/6 オクターブ未満の範囲で指定する。
    """
    band_number = int(band_number)
    if is_third_octave(band_width):
        table = np.asarray(THIRD_OCTAVE_NOMINAL)
        first = 100.0 if start is None else float(start)
        index = int(np.argmin(np.abs(np.log2(table / first))))
        bands_per_octave = 3
    else:
        if start is None:
            return octave_bands(band_number)
        table = np.asarray(_OCTAVE_NOMINAL_ASCENDING)
        first = float(start)
        if not np.isfinite(first) or first <= 0:
            raise ValueError(f"1/1 オクターブの band_start は正の有限値 [Hz] で指定してください: {start}")
        index = int(np.argmin(np.abs(np.log2(table) - np.log2(first))))
        nearest = table[index]
        limit = 2.0 ** (1.0 / 6.0)
        if first <= nearest / limit or first >= nearest * limit:
            raise ValueError(f"1/1 オクターブの band_start={first:g} Hz は、"
                             f"最寄りの呼び値 {nearest:g} Hz から 1/6 オクターブ以上離れています")
        band_number = max(0, band_number)
        bands_per_octave = 1

    chosen = table[index:index + band_number]
    if len(chosen) < band_number:
        # 表の上端を超える分は、最後の呼び値を起点に帯域幅の比で伸ばす。
        extra = chosen[-1] * 2.0 ** (np.arange(1, band_number - len(chosen) + 1)
                                     / bands_per_octave)
        chosen = np.concatenate([chosen, extra])
    return chosen


def octave_bands(band_number):
    """バンド数から中心周波数の並びを返す。

    8 → 63〜8k、6 → 125〜4k。それ以外は 1000 Hz を含む形で前後に伸ばす。
    """
    if band_number == 8:
        return OCTAVE_BAND_FREQUENCIES_8.copy()
    if band_number == 6:
        return OCTAVE_BAND_FREQUENCIES_6.copy()
    # 1000 Hz を基準に中央寄せし、表の外は両端の呼び値を起点に伸ばす。
    table = np.asarray(_OCTAVE_NOMINAL_ASCENDING)
    reference_index = _OCTAVE_NOMINAL_ASCENDING.index(REFERENCE_FREQUENCY)
    below = int((band_number - 1) // 2)
    indices = reference_index - below + np.arange(band_number, dtype=int)
    table_indices = np.clip(indices, 0, len(table) - 1)
    return table[table_indices] * 2.0 ** (indices - table_indices)


# ------------------------------------------------------------------------------
# 吸音率の種類の変換（Paris の式）
# ------------------------------------------------------------------------------

def reflection_coefficient(impedance, cos_theta):
    """局所反応性壁面の圧力反射率 R(θ)。

        R = (z cosθ - 1) / (z cosθ + 1)

    z は規格化音響インピーダンス（実数と仮定）。書籍 2.2 節と同じモデル。

    ★**完全に剛な面（z = ∞）は R = 1**（全反射）。素直に計算すると
    `inf/inf = nan` になるので、極限の値を入れる（2026-09-16。下記 ⚠ 参照）。
    """
    z = np.asarray(impedance, dtype=float)
    cos_theta = np.asarray(cos_theta, dtype=float)
    with np.errstate(invalid="ignore"):
        z_cos = z * cos_theta
        result = (z_cos - 1.0) / (z_cos + 1.0)
    # z → ∞（剛）は R → 1。ただし cosθ = 0（すれすれ入射）でも R → 1 なので
    # `inf * 0 = nan` になる組み合わせも同じ値でよい
    return np.where(np.isinf(z) | np.isnan(result), 1.0, result)


def normal_absorption(impedance):
    """垂直入射吸音率 α_n = 1 - |R(0)|^2 = 4z / (1+z)^2。

    ※ z と 1/z が同じ値を与える（z → 1/z について対称）。
      つまり α_n だけからは z が一意に決まらない。逆変換に注意が要る理由。

    ⚠★★**両端（z = 0 と z = ∞）は 0**。どちらも全反射で、吸音しない。
    素直に書くと `z = ∞` で `4·∞/∞² = nan` になり、**剛な面を指定しただけで
    結果が黙って全部 NaN になる**（2026-09-16 にユーザー指摘で修正）。
    """
    z = np.asarray(impedance, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        result = 4.0 * z / (1.0 + z) ** 2
    return np.where(np.isinf(z), 0.0, result)


def impedance_from_normal(alpha_normal):
    """垂直入射吸音率から規格化インピーダンス z を求める（z >= 1 の枝）。

        |R| = sqrt(1 - α_n),  z = (1 + |R|) / (1 - |R|)

    `sound_ray.energy_decay` が内部でやっているのと同じ計算。
    α_n = 1 のとき z = 1（完全吸音）。
    """
    alpha = np.asarray(alpha_normal, dtype=float)
    if np.any(alpha > 1.0) or np.any(alpha < 0.0):
        raise ValueError("垂直入射吸音率は 0〜1 の範囲でなければなりません")
    r = np.sqrt(1.0 - alpha)
    return (1.0 + r) / np.maximum(1.0 - r, 1e-15)


def statistical_absorption(impedance, method="closed", samples=20001):
    """Paris の式による乱入射（残響室法）吸音率 α_s。

        α_s = 2 ∫₀^{π/2} α(θ) sinθ cosθ dθ

    **意味**：あらゆる方向から等確率に音が来る（拡散音場）としたときの平均吸音率。
    重み `2 sinθ cosθ` は「立体角の重み sinθ」と「面に投影したときの割合 cosθ」の積で、
    ∫ の全体が 1 になるよう規格化されている。

    解析解もある。μ = cosθ と置くと 1 - R² = 4zμ/(zμ+1)² なので

        α_s = 8z ∫₀¹ μ²/(zμ+1)² dμ = (8/z²) [ (1+z) - 2 ln(1+z) - 1/(1+z) ]

    method='closed'（既定）はこの解析解、'numeric' は数値積分。
    最初は式の取り違えを避けるため数値積分だけで実装していたが、
    両者の一致を確認できた（tests/test_geosim.py）ので既定を解析解にした。
    逆解き（`impedance_from_statistical`）が二分法で何度も呼ぶため、
    数値積分のままだと重すぎる。
    """
    if method == "closed":
        return statistical_absorption_closed_form(impedance)
    if method != "numeric":
        raise ValueError(f"method は 'closed' か 'numeric' です: {method!r}")

    z = np.atleast_1d(np.asarray(impedance, dtype=float))
    theta = np.linspace(0.0, np.pi / 2, samples)
    cos_t = np.cos(theta)
    sin_t = np.sin(theta)
    weight = 2.0 * sin_t * cos_t

    alpha_theta = 1.0 - reflection_coefficient(z[:, None], cos_t[None, :]) ** 2
    result = np.trapezoid(alpha_theta * weight[None, :], theta, axis=1)
    return result if np.ndim(impedance) else float(result[0])


def statistical_absorption_closed_form(impedance):
    """Paris の式の解析解。`statistical_absorption` の検算用。

        α_s = (8/z²) [ (1+z) - 2 ln(1+z) - 1/(1+z) ]

    導出: μ = cosθ と置くと 1 - R² = 4zμ/(zμ+1)² なので
        α_s = 2∫₀¹ (1-R²) μ dμ = 8z ∫₀¹ μ²/(zμ+1)² dμ
    さらに u = zμ+1 と置換すると
        = (8/z²) [ u - 2 ln u - 1/u ]₁^{1+z}
    となり上式を得る。

    ⚠**両端（z = 0 と z = ∞）は 0**。式のままだと `0/0` と `∞·0` で
    NaN になるので、極限の値を入れる（2026-09-16）。
    """
    z = np.asarray(impedance, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        result = ((8.0 / z ** 2)
                  * ((1.0 + z) - 2.0 * np.log(1.0 + z) - 1.0 / (1.0 + z)))
    return np.where(np.isinf(z) | (z == 0.0), 0.0, result)


def _statistical_maximum(samples=200001):
    """α_s が取りうる最大値と、そのときの z を返す。

    α_s は z について単調ではなく、ある z で最大になってから両側で 0 に近づく。
    **この最大値を超える残響室法吸音率は、局所反応モデルでは表現できない。**
    """
    z_grid = np.geomspace(0.1, 10.0, samples)
    values = statistical_absorption(z_grid)
    index = int(np.argmax(values))
    return float(values[index]), float(z_grid[index])


STATISTICAL_MAX, STATISTICAL_MAX_IMPEDANCE = _statistical_maximum()


def impedance_from_statistical(alpha_random, branch="hard", tolerance=1e-12):
    """残響室法吸音率 α_s から規格化インピーダンス z を求める（Paris の式の逆解き）。

    **なぜ単純に解けないのか**：α_s は z について単調ではない。
    z → ∞（硬い壁）でも z → 0（完全に軟らかい壁）でも α_s → 0 になり、
    その間（z ≈ 1.567）で最大値 **0.951** を取る（局所反応・実数インピーダンスの古典的な結果）。
    したがって 1 つの α_s に対して z は 2 つある。

    - `branch='hard'`（既定）… z >= z_max の枝。建築材料はこちら
      （多孔質吸音材や剛壁は空気より音響インピーダンスが高い）
    - `branch='soft'` … z <= z_max の枝

    α_s が最大値を超えている場合（残響室法では 1 を超えることすらある）は、
    **最大値に丸めて警告を出す**。局所反応モデルで表せる限界だからである。
    """
    alpha = np.atleast_1d(np.asarray(alpha_random, dtype=float))
    if branch not in ("hard", "soft"):
        raise ValueError("branch は 'hard' か 'soft' を指定してください")

    clipped = np.minimum(alpha, STATISTICAL_MAX)
    result = np.empty_like(clipped)

    for i, target in enumerate(clipped):
        if target <= 0.0:
            result[i] = np.inf if branch == "hard" else 0.0
            continue
        # 単調な区間で二分法。hard 側は z が大きいほど α_s が小さい
        if branch == "hard":
            low, high = STATISTICAL_MAX_IMPEDANCE, 1e6
            decreasing = True
        else:
            low, high = 1e-6, STATISTICAL_MAX_IMPEDANCE
            decreasing = False
        for _ in range(200):
            mid = 0.5 * (low + high)
            value = statistical_absorption(mid)
            if (value > target) == decreasing:
                low = mid
            else:
                high = mid
            if high - low < tolerance * max(1.0, high):
                break
        result[i] = 0.5 * (low + high)

    return result if np.ndim(alpha_random) else float(result[0])


def random_to_normal(alpha_random, branch="hard", warn=True, label=""):
    """残響室法吸音率 → 垂直入射吸音率。

    Paris の式を逆に解いてインピーダンス z を求め、そこから垂直入射吸音率を出す。
    本 PJ の反射計算（書籍 式2.64）はこの値を要求する。

    残響室法吸音率が上限 0.951 を超える場合は丸めて警告する
    （測定値が 1 を超えるのは試料端部の回折などによるもので、
      局所反応モデルではそのまま扱えない）。

    変換の目安:

    | 残響室法 α_s | z | 垂直入射 α_n |
    |---|---|---|
    | 0.05 | 150.4 | 0.026 |
    | 0.20 | 32.6 | 0.116 |
    | 0.50 | 9.66 | 0.340 |
    | 0.80 | 3.88 | 0.652 |
    | 0.95 | 1.69 | 0.934 |

    **残響室法の値をそのまま垂直入射として使うと吸音を大幅に過大評価する**ことが分かる。
    """
    alpha = np.atleast_1d(np.asarray(alpha_random, dtype=float))
    over = alpha > STATISTICAL_MAX
    if warn and np.any(over):
        where = f"（{label}）" if label else ""
        print(f"[absorption] 警告{where}: 残響室法吸音率 "
              f"{np.array2string(alpha[over], precision=3)} が局所反応モデルの上限 "
              f"{STATISTICAL_MAX:.3f} を超えています。上限に丸めます。"
              f"（残響室法の値が 1 を超えるのは試料端部の回折などによるものです）")
    z = impedance_from_statistical(alpha, branch=branch)
    result = normal_absorption(z)

    # ★★**NaN を絶対に返さない**（2026-09-16 ユーザー指摘で追加）。
    #   以前は α_s = 0（剛な面）を渡すと z = ∞ → 4z/(1+z)² = NaN になり、
    #   **そのまま反射計算へ流れて結果が黙って全部 NaN になった**
    #   （警告も出ないので気づけない）。極限は入れたが、
    #   将来また同じことが起きたときに**黙って壊れない**よう見張りを置く。
    bad = ~np.isfinite(result)
    if np.any(bad):
        where = f"（{label}）" if label else ""
        raise ValueError(
            f"残響室法吸音率{where} {np.array2string(alpha[bad], precision=3)} を "
            f"垂直入射に変換できませんでした（結果が数値になりません）。"
            f"これは実装の不具合です。値をそのまま計算に流すと結果が"
            f"すべて NaN になるため、ここで止めます。")
    return result if np.ndim(alpha_random) else float(result[0])


def normal_to_random(alpha_normal):
    """垂直入射吸音率 → 残響室法吸音率（Paris の式の順方向）。

    変換が往復で戻ることの確認や、カタログ値との突き合わせに使う。
    """
    return statistical_absorption(impedance_from_normal(alpha_normal))


# ------------------------------------------------------------------------------
# 材料
# ------------------------------------------------------------------------------

# Eyring の log(1-平均吸音率) が有限になり、面積加重の丸め誤差でも 1 に戻らない上限。
RANDOM_LIMIT = 0.999999


def limit_random(values, material, frequencies, warn=True):
    values = np.asarray(values, dtype=float)
    if not np.all(np.isfinite(values) & (values >= 0)):
        raise ValueError(f"材料 {material!r} の吸音率に負または有限でない値があります")
    mask = values >= 1
    if np.any(mask):
        if warn:
            bands = "、".join(f"{f:g} Hz ({a:g})" for f, a in zip(frequencies[mask], values[mask]))
            print(f"[吸音率] 警告: 材料 {material!r} の {bands} を {RANDOM_LIMIT} に丸めます")
        return np.where(mask, RANDOM_LIMIT, values)
    return values


def _header_hz(cell):
    """表の呼び値（125、125Hz、1k、1.25 kHz など）を Hz に直す。"""
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*(k?)\s*(?:hz)?", str(cell).strip(), re.I)
    if match:
        return float(match[1]) * (1000 if match[2] else 1)
    return None


def header_frequencies(cells):
    values = tuple(_header_hz(cell) for cell in cells)
    return values if values and None not in values else None


def _hz_list(values):
    return ", ".join(f"{v:g}" for v in values) + " Hz"


class Material:
    """吸音材 1 種類ぶんのデータ。

    属性:
        name         材料名
        coefficients (nband,) 吸音率。**kind が示す種類のままの生値**
        kind         'normal'（垂直入射）または 'random'（残響室法）
        note         出典や備考（GUI で表示する想定）
        frequencies  表の列順の呼び中心周波数 [Hz]。見出しのない旧表は None
    """

    def __init__(self, name, coefficients, kind=KIND_NORMAL, note="", frequencies=None):
        if kind not in KINDS:
            raise ValueError(f"kind は {KINDS} のいずれかです: {kind!r}")
        self.name = str(name)
        self.coefficients = np.asarray(coefficients, dtype=float).ravel()
        if self.coefficients.size == 0:
            raise ValueError(f"材料 {name!r} の吸音率が空です")
        invalid = np.flatnonzero(~np.isfinite(self.coefficients))
        if invalid.size:
            raise ValueError(f"材料 {name!r} の第{invalid[0] + 1}帯域の吸音率は有限値が必要です")
        if np.any(self.coefficients < 0.0):
            raise ValueError(f"材料 {name!r} に負の吸音率があります")
        self.frequencies = None if frequencies is None else tuple(map(float, frequencies))
        if self.frequencies is not None:
            if (len(self.frequencies) != self.band_number
                    or len(set(self.frequencies)) != self.band_number
                    or not all(np.isfinite(v) and v > 0 for v in self.frequencies)):
                raise ValueError(f"材料 {name!r} の周波数見出しと値の数、重複、正の有限値を確認してください")
        self.kind = kind
        self.note = str(note)

    @property
    def band_number(self):
        return int(self.coefficients.size)

    def normal_incidence(self, warn=True):
        """垂直入射吸音率にそろえて返す。反射計算に渡すのはこちら。"""
        if self.kind == KIND_NORMAL:
            if np.any(self.coefficients > 1.0):
                raise ValueError(
                    f"材料 {self.name!r} は垂直入射吸音率として登録されていますが "
                    f"1 を超える値があります。残響室法（kind='random'）ではありませんか？")
            return self.coefficients.copy()
        return random_to_normal(self.coefficients, warn=warn, label=self.name)

    def random_incidence(self):
        """乱入射にそろえた上限処理前の値。剛面は Paris の極限値 0 を使う。"""
        if self.kind == KIND_RANDOM:
            return self.coefficients
        normal = self.normal_incidence()
        return np.where(normal == 0, 0.0, normal_to_random(normal))

    def resample(self, band_number, band_width="1/1", frequencies=None, warn=False):
        """バンド数を合わせる（TODO E-14。2026-08-15 に対数軸の補間へ変更）。

        8 バンド（63〜8k Hz）と 6 バンド（125〜4k Hz）を混ぜて使えるようにするためのもの。

        **周波数軸（log₂ f）の上で線形補間する。** オクターブバンドは中心周波数が
        2 倍ずつ並ぶので、対数を取ると等間隔になり、素直に内挿できる。

        以前は「端の値を複製／切り詰める」だけだった。中心周波数が一致する場合
        （6↔8 バンドはまさにこれ）は結果が同じだが、素性の違う表
        （1/3 オクターブ表など）を混ぜると値がずれる。

        ⚠ **範囲の外は外挿せず、端の値をそのまま使う**（一定外挿）。
        吸音率は物理的に 0〜1 に収まるので、傾きを延長すると簡単に範囲外へ出てしまう。
        6 バンド表を 8 バンドで使えば、**63 Hz は 125 Hz のコピー、
        8 kHz は 4 kHz のコピー**になる。これは補間ではなく「その帯域のデータが無い」
        という事実の表れなので、値を鵜呑みにしないこと。
        """
        if self.frequencies is not None:
            target = (frequency_bands(band_number, band_width) if frequencies is None
                      else tuple(frequencies))
            if len(target) != band_number:
                raise ValueError("計算の帯域数と周波数の数が一致しません")
            positions = {hz: i for i, hz in enumerate(self.frequencies)}
            missing = [hz for hz in target if hz not in positions]
            if not missing:
                if warn and tuple(target) != self.frequencies:
                    print(f"[吸音率] 材料 {self.name} は見出しから {_hz_list(target)} を取り出します")
                return self.coefficients[[positions[hz] for hz in target]]
            # 1/3 の呼び値のうち、通常のオクターブ列に属さない帯域を含む表。
            if is_third_octave(band_width) or THIRD_ONLY_NOMINAL.intersection(positions):
                source_width = "（1/1 オクターブの呼び値）" if positions.keys() <= OCTAVE_NOMINAL else ""
                raise ValueError(f"材料 {self.name} の吸音率は {_hz_list(self.frequencies)}{source_width}です。"
                                 f"{band_width} オクターブ計算（{_hz_list(target)}）には "
                                 f"{_hz_list(missing)} が不足しています。"
                                 f"{band_width} オクターブの吸音率を用意してください")
            if warn:
                print(f"[吸音率] 材料 {self.name} の {_hz_list(missing)} は対数補間し、"
                      "表の範囲外には端の値を使います")
            order = np.argsort(self.frequencies)
            return np.interp(np.log2(target), np.log2(np.asarray(self.frequencies)[order]),
                             self.coefficients[order])
        if self.band_number == band_number:
            return self.coefficients.copy()
        if is_third_octave(band_width):
            raise ValueError(f"材料 {self.name!r} は {self.band_number} 帯域、"
                             f"1/3 オクターブ計算は {band_number} 帯域です。"
                             "材料の中心周波数が不明なため補間できません")
        source = np.asarray(octave_bands(self.band_number), dtype=float)
        target = np.asarray(octave_bands(band_number), dtype=float)
        return np.interp(np.log2(target), np.log2(source), self.coefficients)

    def to_dict(self):
        return {"name": self.name, "coefficients": self.coefficients.tolist(),
                "kind": self.kind, "note": self.note, "frequencies": self.frequencies}

    def __repr__(self):
        return (f"Material({self.name!r}, {np.array2string(self.coefficients, precision=3)}, "
                f"kind={self.kind!r})")


class MaterialLibrary:
    """材料の一覧。GUI から追加・変更・削除できるようにするための入れ物。

    キーは材料名。同じ材料に複数の別名（元コードの ID など）を付けられる。
    """

    def __init__(self, materials=None, aliases=None):
        self.materials = dict(materials or {})
        self.aliases = dict(aliases or {})    # 別名 -> 材料名

    # ---- 参照 ----
    def __contains__(self, key):
        return key in self.materials or key in self.aliases

    def __len__(self):
        return len(self.materials)

    def get(self, key, default=None):
        if key in self.materials:
            return self.materials[key]
        if key in self.aliases:
            return self.materials.get(self.aliases[key], default)
        return default

    def names(self):
        return sorted(self.materials)

    # ---- 編集（GUI 用） ----
    def add(self, name, coefficients, kind=KIND_NORMAL, note="", overwrite=False, frequencies=None):
        """材料を追加する。Excel に無い材料を GUI から足すための入口。"""
        if name in self.materials and not overwrite:
            raise KeyError(f"材料 {name!r} は既にあります（overwrite=True で上書き）")
        self.materials[name] = Material(name, coefficients, kind, note, frequencies)
        return self.materials[name]

    def update(self, name, coefficients=None, kind=None, note=None):
        """既存の材料を書き換える。"""
        if name not in self.materials:
            raise KeyError(f"材料 {name!r} がありません")
        current = self.materials[name]
        self.materials[name] = Material(
            name,
            current.coefficients if coefficients is None else coefficients,
            current.kind if kind is None else kind,
            current.note if note is None else note, current.frequencies)
        return self.materials[name]

    def remove(self, name):
        self.materials.pop(name, None)
        for alias, target in list(self.aliases.items()):
            if target == name:
                self.aliases.pop(alias)

    def add_alias(self, alias, name):
        if name not in self.materials:
            raise KeyError(f"材料 {name!r} がありません")
        self.aliases[alias] = name

    # ---- 入出力 ----
    @classmethod
    def from_file(cls, file_name, kind=None, band_number=None, verbose=True):
        """**拡張子で読み方を選ぶ**（2026-08-21 ユーザー要望）。

        - `.xlsx` / `.xlsm` … 「吸音率」シートを読む（`condition_table` の形）。
          用意した吸音率表を設定画面で選べるようにするため
        - それ以外 … CSV として読む（`from_csv`）

        xlsx に「吸音率」シートが無ければ `ValueError`。
        """
        if str(file_name or "").lower().endswith((".xlsx", ".xlsm")):
            import condition_table as ct
            library = ct.library_from_book(file_name, kind=kind, verbose=verbose)
            if library is None:
                raise ValueError(
                    f"{os.path.basename(file_name)} に「{ct.ABSORPTION_SHEET}」"
                    f"シートが見つかりません（番号・材料名・吸音率の並びが要ります）")
            return library
        return cls.from_csv(file_name, kind=kind, band_number=band_number)

    @classmethod
    def from_csv(cls, file_name, kind=None, band_number=None):
        """吸音率 CSV を読み込む。

        対応する形式:

          (A) 元コードの absorption.csv 形式（ID + 材料名 + 吸音率）
                1,Concrete wall,0.01,0.02,...
              → ID も別名として登録するので、DXF のレイヤ名がどちらでも引ける
          (B) 材料名 + 吸音率
                コンクリート,0.02,0.02,...
          (C) 上記の後ろに種類や備考の列が付いたもの（`to_csv()` が書く形）
                コンクリート,0.02,0.02,...,normal,備考
              → **数値でないセルが出たらそこまでを吸音率として読む**

        **吸音率の種類**は次の順で決まる。

          1. 引数 `kind`
          2. ファイル内の宣言行 `# kind: random`
          3. 既定 'normal'（垂直入射）＋警告

        ★★ 種類が分からない表をそのまま使うのは危険です。★★
        残響室法の値を垂直入射として扱うと吸音を過大評価します（1 を超えると計算が壊れます）。
        カタログの出典を確認して `kind` を明示してください。
        """
        text = _read_text(file_name)

        # `# kind: random` のような宣言行を探す。
        # 説明文の中に kind という語があっても拾わないよう、書式を厳しく見る
        declared_kind = None
        for line in text.splitlines():
            match = re.match(r"^\s*#\s*kind\s*[:：]\s*(\w+)\s*$", line)
            if match and match.group(1).lower() in KINDS:
                declared_kind = match.group(1).lower()
                break

        resolved = kind or declared_kind
        if resolved is None:
            resolved = KIND_NORMAL
            print(f"[absorption] 警告: {os.path.basename(file_name)} の吸音率が "
                  f"垂直入射か残響室法か分かりません。垂直入射として扱います。"
                  f"（ファイル冒頭に `# kind: random` と書くか、kind= を指定してください）")

        library = cls()
        header = None
        for row in csv.reader(text.splitlines()):
            if not row or row[0].lstrip().startswith("#"):
                continue
            cells = [c.strip() for c in row]
            if len(cells) < 2:
                continue

            # 「材料名,周波数…」と「番号,材料名,周波数…」の元の列位置を保つ。
            if header is None and not library.materials:
                labels = {"material", "name", "材料名"}
                has_id = cells[1].lower() in labels
                first_column = 2 if has_id else 1
                candidates = cells[first_column:]
                numeric_labels = [_header_hz(cell) for cell in candidates]
                numbers = [value for value in numeric_labels if value is not None]
                heading = cells[0].lower() in labels | {"id", "番号", "材料番号", ""}
                if ((numbers and min(numbers) > MAX_PLAUSIBLE_ABSORPTION)
                        or (heading and not numbers)):
                    header = cells
                    continue
            if not cells[0]:
                continue

            if header and header[1].lower() in ("material", "name", "材料名"):
                start = 2
            elif header and _header_hz(header[1]) is not None:
                start = 1
            else:
                try:
                    float(cells[1])
                    start = 1
                except ValueError:
                    start = 2
            keys, raw = cells[:start], cells[start:]

            # ★数値でないセルが出たら**そこで打ち切る**（行は捨てない）。
            #   `to_csv()` は吸音率のあとに `kind` と `note` の列を書くので、
            #   捨てる作りだと**自分が書いた CSV を読み戻せなかった**
            #   （GUI で材料を足して保存 → 読み直しで消える。2026-08-21 に発見）
            values = []
            for cell in raw:
                if cell == "":
                    break
                try:
                    values.append(float(cell))
                except ValueError:
                    break
            next_column = len(keys) + len(values)
            if (header and len(values) < len(raw) and next_column < len(header)
                    and _header_hz(header[next_column]) is not None):
                raise ValueError(f"材料 {keys[-1]} の {header[next_column]} の吸音率を数値で入力してください")
            if not values:
                continue
            frequencies = (header_frequencies(header[len(keys):len(keys) + len(values)])
                           if header else None)
            name = keys[-1]
            if band_number is not None and frequencies is None:
                values = (values + [values[-1]] * band_number)[:band_number]
            material = library.add(name, values, kind=resolved, overwrite=True,
                                   frequencies=frequencies)
            if frequencies is not None and band_number not in (None, material.band_number):
                selected = material.resample(band_number)
                library.add(name, selected, kind=resolved, overwrite=True,
                            frequencies=octave_bands(band_number))
            for alias in keys[:-1]:
                if alias:
                    library.aliases[alias] = name

        return library

    def to_csv(self, file_name, frequencies=None):
        """材料一覧を CSV に書き出す（GUI で追加したものを保存する用）。"""
        names = self.names()
        if not names:
            raise ValueError("材料が 1 つもありません")
        band_number = self.materials[names[0]].band_number
        use_material_headers = frequencies is None
        if use_material_headers:
            frequencies = self.materials[names[0]].frequencies
        for material in self.materials.values():
            if (material.band_number != band_number
                    or (use_material_headers and material.frequencies is None and frequencies is not None)
                    or (frequencies is not None and len(frequencies) != band_number)
                    or (material.frequencies is not None and
                        (frequencies is None or set(material.frequencies) != set(frequencies)))):
                raise ValueError(f"材料 {material.name} の周波数が CSV の共通見出しと一致しません")

        kinds = {self.materials[n].kind for n in names}
        with open(file_name, "w", encoding="utf-8-sig", newline="") as f:
            writer = csv.writer(f)
            if len(kinds) == 1:
                f.write(f"# kind: {kinds.pop()}\n")
            labels = ([f"{v:g}" for v in frequencies] if frequencies is not None
                      else [f"帯域{i + 1}" for i in range(band_number)])
            writer.writerow(["material"] + labels + ["kind", "note"])
            for name in names:
                m = self.materials[name]
                values = m.resample(band_number, frequencies=frequencies)
                writer.writerow([name] + [f"{c:g}" for c in values]
                                + [m.kind, m.note])
        return file_name

    def to_json(self, file_name):
        payload = {"materials": [m.to_dict() for m in self.materials.values()],
                   "aliases": self.aliases}
        with open(file_name, "w", encoding="utf-8") as f:
            json.dump(payload, f, ensure_ascii=False, indent=2)
        return file_name

    @classmethod
    def from_json(cls, file_name):
        with open(file_name, encoding="utf-8") as f:
            payload = json.load(f)
        library = cls(aliases=payload.get("aliases", {}))
        for item in payload.get("materials", []):
            library.add(item["name"], item["coefficients"],
                        item.get("kind", KIND_NORMAL), item.get("note", ""),
                        overwrite=True, frequencies=item.get("frequencies"))
        return library

    # ---- 計算側へ渡す ----
    def absorption_table(self, assignment=None, band_number=None, warn=True,
                         model="impedance", frequencies=None, band_width="1/1",
                         warn_unknown=True):
        """`read_dxffile.read_model(absorption_table=...)` に渡す辞書を作る。

        戻り値は {レイヤ名またはキー: ndarray(band_number,)}。
        値は方式に合わせて impedance は垂直入射、random は乱入射にそろえる。

        assignment : LayerAssignment | dict | None
            レイヤ名 → 材料名の対応。None なら「レイヤ名 = 材料名」とみなす
            （＝これまでの挙動）。
        """
        if band_number is None:
            band_number = max((m.band_number for m in self.materials.values()),
                              default=len(DEFAULT_OCTAVE_BANDS))

        resampled = {m.band_number for m in self.materials.values() if m.frequencies is None} - {band_number}
        if resampled and warn and not is_third_octave(band_width):
            print(f"[absorption] 注意: 材料表は {sorted(resampled)} バンドですが "
                  f"{band_number} バンドで計算します。"
                  f"{'両端を複製して伸ばします' if min(resampled) < band_number else '端を切り詰めます'}"
                  f"（8 バンドなら 63 Hz と 8 kHz が端の値のコピーになります）")

        if model not in ("random", "impedance"):
            raise ValueError(f"未対応の反射方式 {model!r}")
        if frequencies is None:
            frequencies = frequency_bands(band_number, band_width)
        table = {}
        for name, material in self.materials.items():
            values = material.resample(band_number, band_width, frequencies, warn=warn)
            sampled = Material(name, values, material.kind, material.note)
            if model == "impedance":
                table[name] = sampled.normal_incidence(warn=warn)
            else:
                values = sampled.random_incidence()
                table[name] = limit_random(values, name, np.asarray(frequencies), warn)
        if warn and warn_unknown and is_third_octave(band_width) and any(
                m.frequencies is None for m in self.materials.values()):
            print("[吸音率] 注意: 周波数不明の材料は計算の帯域の順とみなします")
        for alias, target in self.aliases.items():
            if target in table:
                table[alias] = table[target]

        if assignment is not None:
            mapping = (assignment.mapping if isinstance(assignment, LayerAssignment)
                       else dict(assignment))
            for layer, material_name in mapping.items():
                if material_name in table:
                    table[layer] = table[material_name]
                elif warn:
                    print(f"[absorption] 警告: レイヤ {layer!r} に割り当てられた材料 "
                          f"{material_name!r} が材料一覧にありません")
        return table

    def summary(self):
        kinds = {}
        for m in self.materials.values():
            kinds[m.kind] = kinds.get(m.kind, 0) + 1
        detail = " / ".join(f"{k}: {v}種" for k, v in sorted(kinds.items()))
        return f"材料 {len(self.materials)} 種（別名 {len(self.aliases)} 個） {detail}"


class LayerAssignment:
    """CAD のレイヤ名 → 材料名の対応表。

    **CAD を編集せずに材料を差し替えるための仕組み。**
    条件を変えるたびに DXF を書き直すのは大変なので、対応表だけを外に持つ。
    GUI からはこのオブジェクトを編集して保存/読み込みする。

        assignment = LayerAssignment({"壁": "石膏ボード"})
        assignment.assign("床", "カーペット")
        assignment.save("条件A.json")
    """

    def __init__(self, mapping=None):
        self.mapping = dict(mapping or {})

    def assign(self, layer, material_name):
        self.mapping[layer] = material_name

    def unassign(self, layer):
        self.mapping.pop(layer, None)

    def get(self, layer, default=None):
        return self.mapping.get(layer, default)

    def missing(self, layers, library):
        """割り当てが無い、または材料一覧に無いレイヤを返す（GUI の警告用）。"""
        result = []
        for layer in layers:
            name = self.mapping.get(layer, layer)
            if name not in library:
                result.append(layer)
        return result

    def save(self, file_name):
        with open(file_name, "w", encoding="utf-8") as f:
            json.dump(self.mapping, f, ensure_ascii=False, indent=2)
        return file_name

    @classmethod
    def load(cls, file_name):
        with open(file_name, encoding="utf-8") as f:
            return cls(json.load(f))

    def __repr__(self):
        return f"LayerAssignment({self.mapping!r})"


def _read_text(file_name):
    """元コード付属の absorption.csv は CP932 なので、順に試してデコードする。"""
    last_error = None
    for encoding in ("utf-8-sig", "cp932", "latin-1"):
        try:
            with open(file_name, encoding=encoding, newline="") as f:
                return f.read()
        except UnicodeDecodeError as e:
            last_error = e
    raise last_error
