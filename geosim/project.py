"""プロジェクト（計算条件・法線の修正・計算結果）の保存と読み込み。

**ねらい**：一度作った条件と結果を、あとから開き直せるようにする。
条件を JSON、結果を CSV、図を PNG で**プロジェクトフォルダに全部置く**。
CSV にしてあるのは Excel でそのまま開けるようにするため。

    プロジェクトフォルダ/
      project.json          条件（DXF・吸音率・音線数・受音球・温度湿度…）
      normals.json          法線の反転指定（面ごと。face_editor.py が書く）
      materials.json        面ごとの吸音材の割り当て（同上。レイヤで分けられないモデル用）
      結果/
        研修室_条件A_まとめ_残響時間.csv    全受音点 ＋ 平均 ＋ 理論値（summary.py が書く）
        研修室_条件A_まとめ_明瞭度.csv      全受音点 ＋ 平均
        研修室_条件A_吸音率と理論値.csv     材料別の吸音率 → 平均吸音率 → 室の諸元 → 理論値
        研修室_条件A_raylog.npz             音線軌跡（可視化用。可変長なので npz）
        rec1/               ← **受音点ごと**
          研修室_条件A_pulses.csv   パルス列（反射回数・到来時刻・到来方向・エネルギー）
          研修室_条件A_ir.csv       インパルス応答
          研修室_条件A_rt.csv       残響指標 EDT / T20 / T30
          研修室_条件A_decay.csv    減衰曲線
          研修室_条件A_clarity.csv  明瞭度 C50 / C80 / D50 / Ts
        rec2/ …
      図/
        rec1/ 研修室_条件A_*.png   正規化したインパルス応答・減衰曲線・残響時間 ほか
        rec2/ …
        画面/               画面から手で撮った画像・動画

★**受音点ごとのものは `結果/recN/`、受音点に依らないものは `結果/` 直下**
（2026-08-21 にこの形へ。それまでは 1 点目だけ `結果/` 直下、2 点目以降が
`rec2/結果/` という不揃いな置き方で、ユーザー指摘で直した）。
統計残響式・材料別面積・音線軌跡は受音点に依らないので 1 つだけ持つ。

★**ファイル名の頭に「対象室＋条件名」を付ける**（2026-08-21 ユーザー要望）。
プロジェクト名（`name`。既定はフォルダ名）をそのまま頭に付ける。
結果ファイルは報告書やメールでフォルダの外へ出ることが多く、
`rt.csv` のままだとどの室・どの条件のものか分からなくなるため。
図（PNG）にも同じ頭を付ける（貼り付けたあとで見分けが付くように）。
**読むときは頭が付いていないファイルも探す**ので、
名前を変える前に計算したプロジェクトもそのまま開ける。

DXF や吸音率 CSV は**プロジェクトフォルダからの相対パスで持つ**（フォルダごと
別の端末へ移してもそのまま開ける）。フォルダの外にある場合は絶対パスのままにする。
"""

import json
import os
import re

import numpy as np

PROJECT_FILE = "project.json"
NORMALS_FILE = "normals.json"
MATERIALS_FILE = "materials.json"
RESULT_DIR = "結果"
FIGURE_DIR = "図"
# 受音点ごとのフォルダ名（`結果/rec1/` `図/rec1/`）
RECEIVER_DIR = "rec%d"
# ★**音源ごとのフォルダ名**（`結果/src1/rec1/`。2026-09-15。不具合報告 ⑨）。
#   音源が 1 点だけのときは**この段を作らない**（従来どおり `結果/rec1/`）。
#   点が 1 つしかないのにフォルダが深くなると、過去のプロジェクトと置き方が変わる
SOURCE_DIR = "src%d"
# 合成した結果を入れる棚の頭（`合成_平均` / `合成_重ね合わせ` …。`source_mix.py`）
MIX_PREFIX = "合成_"
# 画面から手で撮った画像・動画の置き場。**`図/` の直下ではなく子フォルダにする。**
# `clear_results()` が `図/` の PNG を消してしまうので、
# 同じ所に置くと計算し直すたびに撮った画像が巻き添えで消える
SCREENSHOT_DIR = os.path.join(FIGURE_DIR, "画面")

# 条件表の既定名（`condition_table` と合わせる）。**xlsx が本命**で、
# 昔の CSV（`材料条件表.csv`）も置いてあれば読む。
# この名前のときはファイル名を条件名にしない（条件はシート名で分けるため）
DEFAULT_CONDITION_FILE = "条件表.xlsx"
DEFAULT_CONDITION_STEMS = {"条件表", "材料条件表"}
LEGACY_CONDITION_FILE = "材料条件表.csv"

# 経路の幾何（吸音材を変えた再計算に使う）。**条件名は付けない**
PATHS_FILE = "経路.npz"

# 結果ファイルの名前。**キーはコード側の呼び名**で、値が実ファイル名。
# 実際のファイル名にはプロジェクト名（対象室＋条件名）が頭に付く（`Project.prefixed`）
RESULT_FILES = {
    "pulses": "pulses.csv",
    "ir": "ir.csv",
    "echogram": "音線エコーグラム.csv",
    "ray_comparison": "音線法と虚音源の比較.csv",
    "echogram_book": "音線エコーグラム.xlsx",
    "rt": "rt.csv",
    "decay": "decay.csv",
    "clarity": "clarity.csv",
    "spl": "spl.csv",
    "sti": "sti.csv",
    "room": "吸音率と理論値.csv",
    # 音源と受音点の位置・向きの一覧（2026-08-23 ユーザー要望。どれがどの点か分かるように）
    "points": "測定点.csv",
    "source_attributes": "音源属性.csv",
    "raylog": "raylog.npz",
    # 経路の幾何（反射面の並びと入射角）。**吸音材を変えた再計算に使う**（F-9）
    "paths": PATHS_FILE,
    "ray_paths": "音線法_経路.npz",
    "ray_method_echo": "音線法_エコーグラム.csv",
    "ray_method_pulses": "pulses_音線法.csv",
    "ray_method_ir": "ir_音線法.csv",
    "ray_method_wav": "ir_音線法.wav",
    "ray_method_rt": "rt_音線法.csv",
    "ray_method_decay": "decay_音線法.csv",
    "ray_method_clarity": "clarity_音線法.csv",
    "ray_method_spl": "spl_音線法.csv",
    "ray_method_sti": "sti_音線法.csv",
    "ray_method_book": "音線法_結果.xlsx",
    # 開いた辺（自由端 / T字接合）の一覧。★形だけで決まるので条件にも受音点にも依らない
    "grid_view": "客席音圧分布.json",
    "grid_levels": "受音点格子音圧.csv",
    "grid_view_ray": "客席音圧分布_音線法.json",
    "grid_levels_ray": "受音点格子音圧_音線法.csv",
    "opening_flux": "開口収支.csv",
    "opening_book": "開口収支.xlsx",
    "opening_points": "開口点別収支.csv",
    "open_edges": "開いた辺.csv",
}

# ★**閉じたモデルを想定するか**（2026-08-28 ユーザー要望）。
#   「そもそも閉じてる必要のないモデルもあるので、閉じたモデルを想定する場合に限る」。
#   自由端があること自体は**モデルの側では良し悪しが決まらない**ので、
#   利用者に言ってもらう。`自動` は「決めつけずに両方の可能性を伝える」
CLOSED_AUTO = "自動"
CLOSED_YES = "閉じている"
CLOSED_NO = "閉じていない"
CLOSED_CHOICES = (CLOSED_AUTO, CLOSED_YES, CLOSED_NO)

# **受音点に依らない**結果。受音点ごとのフォルダではなく `結果/` 直下に置く。
#   室の吸音と理論値 … 室形状と材料だけで決まる
#   音線軌跡         … 音源から出た音線の形。受音点をまたいで共有している（F-6）
SHARED_RESULTS = {"grid_view", "grid_levels", "grid_view_ray", "grid_levels_ray",
                  "source_attributes", "room", "raylog", "points", "open_edges",
                  "opening_flux", "opening_book", "opening_points"}

# **音源に依らない**結果。音源が複数あっても `結果/` 直下に置く（`結果/srcM/` に入れない）。
#   室の吸音と理論値 … 室形状と材料だけで決まる
#   測定点の一覧     … 配置だけ（音源も受音点も 1 枚の表に並べる）
#   開いた辺         … 形だけで決まる
# ★**音線軌跡（raylog）と経路（paths）は音源に依る**ので入れない。
#   軌跡は音源から出た音線そのもの、経路は音源→受音点の反射の並びである
SOURCE_SHARED_RESULTS = {"grid_view", "grid_view_ray", "source_attributes", "room", "points", "open_edges"}

# **条件（吸音材）に依らない**結果。ファイル名に条件名を付けず、対象室名だけにする。
#   経路の幾何 … 吸音に依らない（それを使い回すのがこの仕組みの目的）
#   音線軌跡は節点エネルギーを含むので条件別に保存する。
# 測定点の一覧は吸音材に依らない（配置だけ）ので条件名を付けない
ROOM_SCOPED_RESULTS = {"paths", "ray_paths", "points", "open_edges"}

# `clear_results()` で**消さない**結果。作り直すのが高くつき、
# かつ中身が古いかどうかを自分で判定できるもの（経路は指紋を突き合わせる）
KEEP_ON_CLEAR = {"paths", "ray_paths"}

CALC_METHODS = {"image": "虚像法（バックトレース）", "ray": "音線法", "both": "両方"}
RAYS_QUALITIES = {"standard": "標準", "fast": "速い", "strict": "厳密"}


def validate_calc_method(method):
    if method not in tuple(CALC_METHODS):
        raise ValueError(f"計算方法 calc_method={method!r} は使えません。image / ray / both を指定してください")


def validate_ray_ir_method(method):
    if method not in ("envelope", "comsol"):
        raise ValueError(f"音線法の波形再構築 ray_ir_method={method!r} は使えません。envelope / comsol を指定してください")
    return method


def validate_rays_quality(quality):
    if quality not in tuple(RAYS_QUALITIES):
        raise ValueError(f"音線数の基準 rays_quality={quality!r} は使えません。"
                         "standard / fast / strict を指定してください")
    return quality

# 昔の名前。**読むときだけ**探す（作り直す前のプロジェクトを開けるように）。
# `clear_results()` はこちらも消す（古い条件のファイルが残って混ざらないように）
LEGACY_RESULT_FILES = {
    "room": ["rt_statistical.csv", "surface.csv"],
}

# ファイル名に使えない文字（Windows）。対象室・条件名から作るので置き換える
UNSAFE_CHARACTERS = '\\/:*?"<>|'


def _stem(path_or_name):
    """パスから拡張子なしのファイル名を取り出す（空なら ""）。"""
    if not path_or_name:
        return ""
    name = str(path_or_name).replace(chr(92), "/")
    return os.path.splitext(os.path.basename(name))[0]


def safe_name(text):
    """ファイル名の一部に使える形に直す。使えない文字と空白は `_` にする。"""
    text = (text or "").strip()
    for character in UNSAFE_CHARACTERS:
        text = text.replace(character, "_")
    return "_".join(text.split())


# project.json に書き出す条件と既定値。
# ここに無いキーは保存されないので、**新しい計算条件を足したらここにも足すこと**
DEFAULTS = {
    "name": "",
    "dxf": "",
    "absorption_csv": "",
    "absorption_kind": None,       # 'normal' | 'random' | None（CSV の # kind: を見る）
    # 条件表（レイヤー名 → 材料番号）のファイル。**xlsx なら条件はシートで分ける**。
    # 空なら既定名 `条件表.xlsx`（無ければ昔の `材料条件表.csv`）を探す
    "condition_csv": "",
    # 使う条件シートの名前（xlsx のとき）。**この名前が条件名になり結果に付く**。
    # 空なら最初の条件シート（2026-08-21 ユーザー要望）
    "condition_sheet": "",
    "assignment": None,            # レイヤ → 材料の対応（辞書。条件表が優先）
    "band_number": 6,
    # ★**帯域の幅**（`1/1` = オクターブ／`1/3` = 1/3 オクターブ。2026-08-26 ユーザー要望
    #   「1/3 の検討も出来るようにしてもらえますか？」）。
    #   `band_start` はいちばん低いバンドの中心周波数 [Hz]（None なら既定：
    #   オクターブは 8→63 / 6→125、1/3 は 100 から）
    # ★音圧レベルの**足し方**（2026-08-26 ユーザー要望
    #   「エネルギー和とするか複素和とするかは、選択肢として用意しておく」）。
    #   `energy`（従来）/ `coherent`（位相を含む）/ `both`（両方）
    "level_method": "both",
    "band_width": "1/1",
    "band_start": None,
    "unit": None,                  # None なら DXF の $INSUNITS
    "orient_normals": "auto",
    # ★閉じたモデルを想定するか（`自動` / `閉じている` / `閉じていない`）。
    #   「閉じている」と言われたときだけ、自由端を**作図ミス**として扱う
    "closed_model": CLOSED_AUTO,
    "two_sided": False,
    "rays": 200000,
    # ★音線数の決め方（2026-10-21。豊田氏の修正版の改善 3。`ray_count.py`）。
    #   `auto` … 方式別の推奨本数。虚像法は `rays_quality` で基準を選ぶ
    #   `manual` … `rays` の本数で回す（計算時間優先）。足りなければ「精度が怪しい」と知らせる
    #   ★昔の project.json（この項目が無い）は `manual` として読む（本数を勝手に変えない）
    "rays_mode": "auto",
    "rays_quality": "standard",
    "calc_method": "image",
    "ray_ir_method": "envelope",
    "rays_hits": 3.0,              # 旧設定の読込みと手動指定時の従来の推奨表示用
    "nref": 120,
    "cpu_mode": "half",
    "cpu_count": 1,
    # ★反射回数の上限の決め方（2026-10-30。豊田氏の修正版 10-23 版の改善 7。`ray_count.py`）。
    #   `auto` … 試し追跡で応答の長さまでの最大反射回数を数え、`nref_margin` を掛ける
    #   `manual` … `nref` の回数で打ち切る
    #   ★昔の project.json（この項目が無い）は `manual` として読む（`rays_mode` と同じ約束）
    "direct_only": False,
    "ray_echogram": False,
    "ray_echogram_bin_ms": 5.0,
    "ray_echogram_rays": None,
    "ray_echogram_seed": 0,
    "nref_mode": "auto",
    "nref_margin": 1.25,
    "radius": 1.0,
    "max_time": 3.0,
    "temperature": 20.0,
    "humidity": 40.0,
    "pressure": 101.325,
    "volume": None,                # 統計残響式に使う容積。None なら閉形状から自動
    "source": None,                # None なら DXF の src レイヤ
    # ★**面の上に置いた音源**（半無響室の床置きなど。2026-08-24 ユーザー要望）。
    #   面に載っていると分かったら**半球に放射**し、その面の 1 次反射は起きない。
    #   詳しくは `source_placement.py`
    "source_on_surface": True,
    # 面の上とみなす距離 [m]。**0 なら「ぴったり載っているときだけ」**。
    # 実寸の音源の大きさを見込むときは 0.1 くらいまで使う想定（ユーザー要望）
    "source_surface_tolerance": 0.0,
    # 放射方向（`自動` / `+X` / `-X` / `+Y` / `-Y` / `+Z` / `-Z`）。
    # 辺や頂点に載っているとき、どの面に置いた音源かを決めるのに使う
    "source_direction": "自動",
    # ★**音源が複数あるときの結果の見方**（2026-09-15 ユーザー要望。不具合報告 ⑨
    #   「S1 の結果を見るのか、S2 を見るのか、平均を見るのか、インパルス応答を
    #   重ね合わせてそこから出すのか、重ね合わせる場合 時間遅れを考慮するのか。
    #   結果の見方は選択できるようにして欲しい」）。
    #   **音源ごとの計算（個別）は必ず行う**ので、ここで選ぶのは
    #   そのうえで作る「合成」をどれにするか。値は `source_mix.MIX_CHOICES`
    "source_combination": "すべて",
    "receiver": None,              # None なら DXF の rec レイヤ
    # 受音点に置く「人」の正面方向。真上から見た方位角 [度]。
    # **0° = +X 方向、反時計回り**（真上から見て）。
    # 伝搬方向の図（G-5）で「前・後ろ・左・右」を決めるのに使う。
    # 上下の向きは扱わない（実務では水平面で足りるため。ユーザー判断）
    #
    # ★**受音点ごとに持てる**（2026-08-20 ユーザー要望）。値は数値でもリストでもよい。
    #   数値なら全受音点に同じ向きを使う（従来の project.json をそのまま読める）。
    #   リストなら k 番目の受音点に k 番目の向きを使う。`head_azimuth_for()` を通すこと
    "head_azimuth": 0.0,
    # ★**RTany ― 減衰曲線をどこで読むか**（2026-09-15 ユーザー指示）。
    #   > 減衰曲線の読み方を任意に読めるようにしています。RTany がそれです。
    #   > …そのうえで、自動的な数値（RT20 や 30 など）は置いておいてください。
    #   減衰が二段階になる室では、どこを読むかは設計者が決めること。
    #   **EDT / T20 / T30 は今までどおり必ず出す**（RTany はそれに足す 1 本）。
    #   None なら RTany を出さない。既定は T30 と同じ区間（-5 → -35 dB）
    "rt_any_start_db": -5.0,
    "rt_any_end_db": -35.0,
    # 減衰曲線の読み方。`least_squares`（ISO 3382 の最小二乗回帰。既定）か
    # `crossing`（開始 dB と終了 dB を横切る 2 点の時刻差。元 Fortran と同じ）
    "decay_fit": "least_squares",
    "raylog_max_rays": 2000,
    "statistical": True,
    # インパルス応答の合成のやり方。`fast`（時間領域→FFT）か `exact`（式(2) そのまま）。
    # ★**波形や伝達関数そのものを FDTD などの波動解と突き合わせるときは `exact`**。
    #   室内音響指標（T30 / C50 / STI / 音圧レベル）を出すだけなら `fast` で足りる
    #   （2026-08-23 ユーザー指摘。査読論文 式(2) が厳密解の根拠）
    "impulse_method": "fast",
    # 点音源のパワーレベル PWL [dB]。数値なら全帯域同じ、リストなら帯域ごと。
    # **None なら相対値**（Lw = 0 dB として計算し、出力にそう書く）。
    # 絶対値の音圧レベルを出すのに要る（`sound_level.py`）
    "source_power_db": None,
    # 背景騒音の音圧レベル [dB]（帯域ごと。数値なら全帯域同じ）。
    # STI の SNR に使う。**PWL と両方そろっていないと使えない**（絶対値が要る）
    "noise_level_db": None,
}


_POINT_LABELS = {"source": ("音源", "src"), "receiver": ("受音点", "rec")}


def single_point(value, key):
    """`project.json` の `source`／`receiver` を **1 点 (3,)** として確かめて返す。

    ★ここに書けるのは 1 点だけ（複数の点は DXF の src／rec レイヤに置く約束）。
      2 点以上を書くと、保存のときに 6 個の数字へ黙って潰れ、計算の途中で
      配列の形が合わないエラーになっていた（2026-12-11。大規模アリーナの試算で発覚）。
      形が違えば**理由を告げて止める**。None はそのまま返す（DXF の点を使う）。
    """
    if value is None:
        return None
    label, layer = _POINT_LABELS[key]
    hint = (f"project.json の {key}（{label}）は 1 点 [x, y, z] で指定してください。"
            f"複数の{label}は DXF の {layer} レイヤに点を置きます")
    try:
        point = np.asarray(value, dtype=float)
    except (TypeError, ValueError):
        raise ValueError(f"{hint}（指定値 {value!r}）") from None
    if point.size != 3 or point.ndim > 2:
        raise ValueError(f"{hint}（数値が {point.size} 個あります。指定値 {value!r}）")
    point = point.reshape(3)
    if not np.all(np.isfinite(point)):
        raise ValueError(f"{hint}（数値でない値があります。指定値 {value!r}）")
    return point


# `_fallback_sheet` が「まだ調べていない」ことを表す印（None は「無い」の意味に使う）
_UNSET = object()


class Project:
    """計算条件の入れ物。`folder` に紐づく。

    属性は `DEFAULTS` のキーがそのまま生える（`project.rays` のように読める）。
    """

    def __init__(self, folder, **values):
        self.folder = os.path.abspath(folder)
        # ★本数を渡されて決め方が無いなら「指定した本数」（2026-10-21）。
        #   昔の project.json も、`Project(…, rays=2000)` と書いた呼び出し側も、
        #   既定の `auto` で読むと本数が黙って変わる（100 万本 → 数千万本）
        if "rays" in values and "rays_mode" not in values:
            values = dict(values, rays_mode="manual")
        # ★反射回数も同じ（2026-10-30）。昔の project.json を `auto` で読むと、
        #   120 回で回していた案件の上限が黙って変わり、結果も変わる
        if "nref" in values and "nref_mode" not in values:
            values = dict(values, nref_mode="manual")
        for key, default in DEFAULTS.items():
            setattr(self, key, values.get(key, default))
        validate_calc_method(self.calc_method)
        validate_ray_ir_method(self.ray_ir_method)
        validate_rays_quality(self.rays_quality)
        # ★`name` は**空のままにしておく**（既定はフォルダ名ではない）。
        #   空なら DXF のファイル名を対象室の名前として使う（2026-08-21 ユーザー要望。
        #   「DXF のファイル名は物件名や部屋名、条件表のファイル名は条件名にする」）
        # いま何番目の受音点を扱っているか（1 始まり）。**保存する条件ではない**ので
        # DEFAULTS には入れない。`結果/recN/` `図/recN/` の振り分けにだけ使う
        self.receiver_index = values.get("receiver_index")
        # ★いま何番目の**音源**を扱っているか（1 始まり）。音源が 1 点だけなら None。
        #   `source_tag` は合成の結果（`合成_平均` など）を入れる棚の名前で、
        #   立っていればそちらが優先される。どちらも**保存する条件ではない**
        self.source_index = values.get("source_index")
        self.source_tag = values.get("source_tag")
        # 条件シートの指定が無いときに使うシート名（`_fallback_sheet`）の控え。
        # **保存する条件ではない**ので DEFAULTS には入れない
        self._condition_fallback = _UNSET

    # ---- パス ---------------------------------------------------------

    def path(self, *parts):
        return os.path.join(self.folder, *parts)

    @property
    def source_folder(self):
        """音源ごとのフォルダ名（`src1` / `合成_平均` など）。1 音源なら空。

        ★**音源が 1 点だけのときは空**にして、従来どおり `結果/recN/` に置く
        （2026-09-15。不具合報告 ⑨）。点が 1 つしかないのに段を増やすと、
        それまでのプロジェクトと置き方が変わってしまう。
        """
        if self.source_tag:
            return str(self.source_tag)
        if self.source_index:
            return SOURCE_DIR % int(self.source_index)
        return ""

    def source_folders(self):
        """`結果/` の下にある**音源ごとの棚**を順に返す（`src1` `src2` `合成_平均`…）。

        音源が 1 点だけのプロジェクトは棚を作らないので**空**が返る
        （＝従来どおり `結果/recN/` を見ればよい、の意味）。
        並びは **src が番号順 → 合成**。まとめ表や Excel を棚ごとに作るのに使う。
        """
        root = self.path(RESULT_DIR)
        if not os.path.isdir(root):
            return []
        found = [name for name in os.listdir(root)
                 if os.path.isdir(os.path.join(root, name))]
        numbered, mixed = [], []
        for name in found:
            if re.fullmatch(SOURCE_DIR.replace("%d", r"\d+"), name):
                numbered.append(name)
            elif name.startswith(MIX_PREFIX):
                mixed.append(name)
        numbered.sort(key=lambda n: int(re.sub(r"\D", "", n)))
        return numbered + sorted(mixed)

    def result_dir(self, shared=False, source_shared=False):
        """結果の置き場。受音点が決まっていれば `結果/recN/`。

        `shared=True` は受音点に依らないもの（統計残響式など）で、
        受音点を扱っていても `結果/` 直下を返す。

        ★音源が複数あるときは間に `srcM`（または合成の名前）が入る
        （`結果/src2/rec1/`）。`source_shared=True` は**音源にも依らない**もの
        （室の吸音・測定点・開いた辺）で、その段を挟まない。
        """
        parts = [RESULT_DIR]
        tag = "" if source_shared else self.source_folder
        if tag:
            parts.append(tag)
        if not (shared or self.receiver_index is None):
            parts.append(RECEIVER_DIR % self.receiver_index)
        return self.path(*parts)

    # ---- ファイル名の頭（対象室＋条件名）------------------------------
    #
    # 結果は報告書やメールでフォルダの外へ出るので、ファイル名だけで
    # どの室・どの条件のものか分かるようにする（2026-08-21 ユーザー要望）

    @property
    def display_name(self):
        """画面やログに出す名前。`name` が空なら DXF 名、それも無ければフォルダ名。"""
        return (self.name or _stem(self.dxf) or os.path.basename(self.folder))

    @property
    def room_label(self):
        """**対象室の名前**。`name` の指定が最優先、無ければ DXF のファイル名。

        条件をまたいで共通なので、条件に依らない置き場（経路のキャッシュ）に使う。
        """
        return safe_name(self.name or _stem(self.dxf)
                         or os.path.basename(self.folder))

    def _fallback_sheet(self):
        """条件シートの指定が無いときに**実際に使われる**シート名。無ければ None。

        `condition_table.sheet_of()` は指定が無ければ**条件表の先頭シート**を使う。
        つまり「シートを選ばずに計算した」場合でも、材料はそのシートのものになる。

        ★**この Project の間は最初に決めた答えを使い回す**（凍結する）。
          計算の途中で条件表が作られる（`run_project._update_condition_table`）ので、
          毎回引き直すと**同じ 1 回の計算の中でファイル名が変わってしまう**。
          シートを明示したときは上の分岐で先に返るので、
          設定画面で選び直した結果がこの控えに邪魔されることはない。
        """
        if self._condition_fallback is _UNSET:
            import condition_table as ct
            path = self.condition_path
            # CSV は [None] を返す（シートの概念が無い）ので落とす
            found = (ct.sheets(path) if path and os.path.exists(path) else [])
            self._condition_fallback = next((n for n in found if n), None)
        return self._condition_fallback

    @property
    def condition_label(self):
        """**条件の名前**。

        ★シートの指定があれば**シート名**（条件表 xlsx は 1 シート 1 条件）。
        無ければファイル名（拡張子なし）。ただし既定名（`条件表` /
        `材料条件表`）は条件を分けていないということなので空にする。

        ★★**シート未指定でも、条件表があれば先頭シートの名前を使う**
        （2026-09-06 ユーザー判断。不具合報告 WIN240377 の ②）。
        シートを選ばずに計算しても**材料は先頭シートのものが使われている**ので、
        名前を空にすると「どの条件で計算したか」が結果に残らない。
        しかも `inverse_square` / `frequency_response` / `report_inverse_square` は
        シートを数え上げて条件名を立てるため、**1 つの `結果/` の中で
        `室_まとめ_….csv` と `室_現状_逆二乗.csv` が混在していた**。
        """
        if self.condition_sheet:
            return safe_name(self.condition_sheet)
        stem = _stem(self.condition_csv)
        if stem and stem not in DEFAULT_CONDITION_STEMS:
            # ★条件表そのものに名前が付いているならそれが条件名（従来どおり）。
            #   先頭シートより**利用者が付けたファイル名のほうが強い**
            return safe_name(stem)
        # 既定名の条件表（`条件表.xlsx`）＝ファイル名では条件を区別していない。
        # このとき実際に使われるのは**先頭シート**なので、その名前を条件名にする
        sheet = self._fallback_sheet()
        return safe_name(sheet) if sheet else ""

    @property
    def file_prefix(self):
        """結果ファイル名の頭 ＝ 対象室名 ＋ 条件名。

        ★**DXF のファイル名（物件名・部屋名）と条件表のファイル名（条件名）を
        そのまま使う**（2026-08-21 ユーザー要望）。同じフォルダに条件ごとの
        結果を並べても混ざらない。
        """
        room, condition = self.room_label, self.condition_label
        if room and condition:
            return f"{room}_{condition}"
        return room or condition

    def prefixed(self, filename):
        """`rt.csv` → `研修室_条件A_rt.csv`。名前が空なら元のまま。"""
        prefix = self.file_prefix
        return f"{prefix}_{filename}" if prefix else filename

    def result_path(self, key):
        """結果ファイルの**書き出し先**。`key` は RESULT_FILES のキー。

        受音点に依らないもの（`SHARED_RESULTS`）は `結果/` 直下、
        それ以外は `結果/recN/` に置く。名前には対象室＋条件名が頭に付く。
        """
        return os.path.join(self.result_dir(shared=key in SHARED_RESULTS,
                                            source_shared=key in SOURCE_SHARED_RESULTS),
                            self._named(key, RESULT_FILES[key]))

    def name_candidates(self, filename):
        """**読むとき**に探すファイル名を順に返す。

        ① 対象室名＋条件名（いまの名前）
        ② 対象室名だけ（**条件表を用意する前に計算した結果**。条件名が付いていない）
        ③ 頭なし（対象室＋条件名を付ける前に計算した結果）

        ★②があるのが大事。条件表を作った瞬間に条件名が付くので、
        それ以前の結果が読めなくなってしまう（`--redraw` が落ちる）。
        """
        names = [self.prefixed(filename)]
        room = self.room_label
        if room:
            names.append(f"{room}_{filename}")
        names.append(filename)
        seen, unique = set(), []
        for name in names:
            if name not in seen:
                seen.add(name)
                unique.append(name)
        return unique

    def drop_old_names(self, folder, filename, verbose=False):
        """**いま書く名前**以外の候補（＝昔の名前）を消す。→ 消した名前のリスト

        `clear_results()` と同じ考え。**昔の名前が残ると結果フォルダに並んでしまい、
        どちらが最新か分からなくなる**。まとめ表や Excel は `RESULT_FILES` に
        入っていないので `clear_results()` の対象にならず、書き手からこれを呼ぶ。

        ★条件名の付け方が変わったとき（2026-09-06 に、シート未指定でも
          先頭シート名を付けるようにした）に、前の名前が取り残されるのを防ぐ。
        ★**新しいファイルを書いたあとに呼ぶこと**（先に消すと、途中で落ちたときに
          前の結果まで失う）。
        """
        keep = self.prefixed(filename)
        removed = []
        for name in self.name_candidates(filename):
            if name == keep:
                continue
            path = os.path.join(folder, name)
            if not os.path.exists(path):
                continue
            try:
                os.remove(path)
                removed.append(name)
            except OSError as error:
                print(f"[project] 古い名前の結果を消せませんでした: {name}（{error}）")
        if removed and verbose:
            print(f"[project] 昔の名前の結果を消しました: {' / '.join(removed)}")
        return removed

    def result_candidates(self, key):
        """その結果として**読める名前**を、探す順に返す。

        ① 対象室名＋条件名の付いた今の名前
        ② 対象室名だけ（条件表を作る前に計算した結果）
        ③ 頭の付いていない名前（頭を付ける前に計算したプロジェクト）
        ④ さらに古い名前（`rt_statistical.csv` など。`LEGACY_RESULT_FILES`）
        """
        folder = self.result_dir(shared=key in SHARED_RESULTS,
                                 source_shared=key in SOURCE_SHARED_RESULTS)
        names = [RESULT_FILES[key]] + LEGACY_RESULT_FILES.get(key, [])
        paths = []
        for name in names:
            if key in ROOM_SCOPED_RESULTS:
                paths.append(os.path.join(folder, self._named(key, name)))
                paths.append(os.path.join(folder, name))
            else:
                paths.extend(os.path.join(folder, candidate)
                             for candidate in self.name_candidates(name))
        return paths

    def _named(self, key, filename):
        """結果ファイル名。**条件に依らないものは対象室名だけ**を頭に付ける。"""
        if key in ROOM_SCOPED_RESULTS:
            room = self.room_label
            return f"{room}_{filename}" if room else filename
        return self.prefixed(filename)

    def existing_result_path(self, key):
        """**読むため**のパス。無ければ昔の名前も探す。全部無ければ今の名前を返す。"""
        for path in self.result_candidates(key):
            if os.path.exists(path):
                return path
        return self.result_path(key)

    def clarity_path(self):
        """明瞭度の CSV（`結果/recN/…clarity.csv`）。"""
        return self.result_path("clarity")

    def figure_dir(self, shared=False, source_shared=None):
        """図の置き場。受音点が決まっていれば `図/recN/`。

        `shared=True` は**受音点に依らない図**（測定点の配置図など）で、
        `図/` 直下に置く（結果 CSV の `SHARED_RESULTS` と同じ考え方）。

        ★音源が複数あるときは間に `srcM` が入る（`図/src2/rec1/`）。
        `source_shared` を省くと `shared` と同じ扱いにする——いま `shared=True`
        なのは測定点の配置図だけで、これは音源にも依らない（全部の点を 1 枚に描く）。
        """
        if source_shared is None:
            source_shared = shared
        parts = [FIGURE_DIR]
        tag = "" if source_shared else self.source_folder
        if tag:
            parts.append(tag)
        if not (shared or self.receiver_index is None):
            parts.append(RECEIVER_DIR % self.receiver_index)
        return self.path(*parts)

    def owns_figure(self, name):
        """その PNG が**いまの条件の図か**（`clear_results` が消す相手か）。

        ★★**条件名の付いた図は、その条件のものだけを消す**
        （2026-09-18。不具合報告 ⑭）。それまでは図フォルダの PNG を
        名前も見ずに全部消していたので、**条件ごとの CSV は残るのに
        図だけ最後に回した条件のものしか残らなかった**
        （一括実行だと途中の条件の図が全滅する。実案件で 110 枚消えた）。

        ファイル名の頭を付けるようにした時点（2026-08-21）で
        「古い条件のファイルが混ざる」問題は**名前で解決している**ので、
        まとめて消す必要はもう無い。判定は結果 CSV 側（`name_candidates`）と
        同じ考え方で、**対象室名＋条件名**を手がかりにする。

            階段教室_条件1_decay.png   いまの条件      → 消す
            階段教室_条件0_decay.png   別の条件        → 残す
            階段教室_points.png        条件に依らない図 → 残す（毎回書き直される）
            decay.png                  頭を付ける前の図 → 消す
        """
        prefix = self.file_prefix
        if not prefix:
            return True                 # 頭を付けない使い方 → 従来どおり全部消す
        if name.startswith(f"{prefix}_"):
            return True                 # いまの条件の図
        room = self.room_label
        if room and name.startswith(f"{room}_"):
            return False                # 別の条件、または条件に依らない図
        return True                     # 頭の付いていない昔の図

    def figure_path(self, name, shared=False):
        """図のパス。**図にも対象室＋条件名を付ける**（貼ってから見分けが付くように）。

        ★ただし `shared=True` の図は**受音点にも条件にも依らない**ので、
        頭は**対象室名だけ**にする（2026-08-23。測定点の配置図で、
        表が `研修室_測定点.csv` なのに図が `研修室_現状_points.png` と
        食い違っていた）。結果 CSV 側の `ROOM_SCOPED_RESULTS` と同じ扱い。
        """
        if shared:
            room = self.room_label
            return os.path.join(self.figure_dir(shared=True),
                                f"{room}_{name}" if room else name)
        return os.path.join(self.figure_dir(shared=shared), self.prefixed(name))

    def screenshot_dir(self):
        """画面から手で撮った画像・動画の置き場（`図/画面/`）。"""
        folder = self.path(SCREENSHOT_DIR)
        os.makedirs(folder, exist_ok=True)
        return folder

    def resolve(self, value):
        """project.json に入っている相対パスを実際のパスに直す。"""
        if not value:
            return None
        return value if os.path.isabs(value) else self.path(value)

    def _relative(self, value):
        """フォルダの中にあるファイルは相対パスで持つ（持ち運べるように）。"""
        if not value:
            return ""
        value = os.path.abspath(value)
        try:
            rel = os.path.relpath(value, self.folder)
        except ValueError:      # ドライブが違うと相対化できない
            return value
        return value if rel.startswith("..") else rel.replace("\\", "/")

    @property
    def dxf_path(self):
        return self.resolve(self.dxf)

    @property
    def absorption_path(self):
        return self.resolve(self.absorption_csv)

    @property
    def condition_path(self):
        """条件表のパス。指定が無ければ既定名（`条件表.xlsx`）。

        既定名の xlsx が無くて昔の CSV（`材料条件表.csv`）があればそちらを返す
        （2026-08-21 の日中に作った条件表をそのまま使えるように）。
        """
        chosen = self.resolve(self.condition_csv)
        if chosen:
            return chosen
        book = self.path(DEFAULT_CONDITION_FILE)
        legacy = self.path(LEGACY_CONDITION_FILE)
        if not os.path.exists(book) and os.path.exists(legacy):
            return legacy
        return book

    def paths_cache(self):
        """経路の幾何（`path_cache`）の置き場（`結果/recN/<室>_経路.npz`）。

        ★**条件名を付けない。**条件（吸音材）が違っても経路は同じなので、
        条件をまたいで共有する（それがこの仕組みの目的）。
        """
        return self.result_path("paths")

    # ---- 保存・読み込み ------------------------------------------------

    def ensure_dirs(self):
        for folder in (self.folder, self.path(RESULT_DIR), self.path(FIGURE_DIR),
                       self.result_dir(), self.figure_dir()):
            os.makedirs(folder, exist_ok=True)
        return self

    def clear_results(self, verbose=True, keep=()):
        """前回の計算結果と図を消す。

        条件を変えて回し直したとき、**前回の条件で作ったファイルが残っていると
        新しい結果と混ざる**。たとえば容積を空にして統計残響式が飛ばされると、
        前回の `rt_statistical.csv` だけが古いまま残り、いまの条件の値だと
        思って読んでしまう（実際に起きた）。

        消すのは**このプログラムが作るファイルだけ**。フォルダごと消すと
        利用者が置いた資料まで巻き添えにするので、名前を決め打ちにしてある。

        ★**昔の名前のファイルも消す**（`result_candidates`）。名前を変える前の
        `rt.csv` や `rt_statistical.csv` が残っていると、今回の結果と並んでしまう。

        ★★**図は「いまの条件のもの」だけ消す**（`owns_figure`。2026-09-18。
        不具合報告 ⑭）。CSV は条件名で分かれているので残るのに、
        図だけ名前を見ずに全部消していた。

        ★**経路の幾何（`経路.npz`）は消さない**（`KEEP_ON_CLEAR`）。
        作り直すのに音線追跡が丸ごと要るうえ、古いかどうかは指紋で判定できるため。
        `keep` に鍵を足せば他のものも残せる（経路を使い回すときの音線軌跡など）。
        """
        removed = 0
        skip = set(KEEP_ON_CLEAR) | set(keep)
        # ★★**受音点に依らない結果は 1 点目のときだけ消す**（2026-08-23 に直した）。
        #   `_run_one` は受音点ごとに走り、その頭でここが呼ばれる。
        #   `結果/` 直下のものまで毎回消していたので、**2 点目の掃除で
        #   1 点目が書いた『吸音率と理論値.csv』が消えていた**
        #   （統計残響式は受音点に依らないので 2 点目以降は計算せず、
        #     書き直されないまま終わっていた。実際に研修室で消えていた）。
        #   受音点 N>1 を扱っている分身に、共有のものを消す筋合いはない
        shared_allowed = self.receiver_index in (None, 1)
        # ★★**音源にも依らないものは「1 番目の音源」のときだけ消す**
        #   （2026-09-15。不具合報告 ⑨ で音源ごとに回すようにしたときの落とし穴）。
        #   『吸音率と理論値.csv』『測定点.csv』『開いた辺.csv』は `結果/` 直下に
        #   1 つしかないので、2 番目の音源の掃除で**1 番目が書いたものが消える**。
        #   音源 M>1 を扱っている分身に、音源に依らないものを消す筋合いはない
        source_shared_allowed = (shared_allowed and not self.source_tag
                                 and self.source_index in (None, 1))
        # 受音点ごとのものと、受音点に依らないものの両方（result_path が振り分ける）
        for key in RESULT_FILES:
            if key in skip:
                continue
            if key in SOURCE_SHARED_RESULTS and not source_shared_allowed:
                continue
            if key in SHARED_RESULTS and not shared_allowed:
                continue
            for path in self.result_candidates(key):
                if os.path.exists(path):
                    os.remove(path)
                    removed += 1
        # ★図も**いまの条件のものだけ**消す（2026-09-18。不具合報告 ⑭）。
        #   名前も見ずに消していたので、条件を変えて回すと前の条件の図が全滅した
        figures = self.figure_dir()
        if os.path.isdir(figures):
            for name in os.listdir(figures):
                if name.lower().endswith(".png") and self.owns_figure(name):
                    os.remove(os.path.join(figures, name))
                    removed += 1
        if removed and verbose:
            print(f"[project] 前回の結果と図を {removed} 個消しました"
                  f"（古い条件のファイルが混ざらないように）")
        return removed

    def to_dict(self):
        data = {key: getattr(self, key) for key in DEFAULTS}
        data["dxf"] = self._relative(self.dxf_path)
        data["absorption_csv"] = self._relative(self.absorption_path)
        if self.condition_csv:
            data["condition_csv"] = self._relative(self.resolve(self.condition_csv))
        for key in ("source", "receiver"):
            point = single_point(data[key], key)
            if point is not None:
                data[key] = [float(v) for v in point]
        # 受音点ごとの向きはリストで持つ（1 点しかなければ数値のままでよい）
        if data["head_azimuth"] is not None and not np.isscalar(data["head_azimuth"]):
            data["head_azimuth"] = [float(v) for v in data["head_azimuth"]]
        return data

    def save(self):
        self.ensure_dirs()
        # ★**中身を作り終えてからファイルを開く**（2026-12-11）。先に開くとその時点で
        #   ファイルが空になり、`to_dict()` が形の不備で止まると project.json を失う
        text = json.dumps(self.to_dict(), ensure_ascii=False, indent=2)
        with open(self.path(PROJECT_FILE), "w", encoding="utf-8") as f:
            f.write(text)
        return self.path(PROJECT_FILE)

    @classmethod
    def load(cls, folder):
        """フォルダから読む。project.json が無ければ既定値の新規プロジェクト。"""
        folder = os.path.abspath(folder)
        path = os.path.join(folder, PROJECT_FILE)
        if not os.path.exists(path):
            return cls(folder)
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        unknown = sorted(set(data) - set(DEFAULTS) - {"folder"})
        if unknown:
            print(f"[project] 注意: 知らない項目があります（無視します）: {unknown}")
        # ★音線数の決め方が無い昔の設定は「指定した本数」のまま（`__init__` で決める）
        return cls(folder, **{k: v for k, v in data.items() if k in DEFAULTS})

    @classmethod
    def exists(cls, folder):
        return os.path.exists(os.path.join(os.path.abspath(folder), PROJECT_FILE))

    # ---- 法線の反転指定 ------------------------------------------------

    def load_flipped_faces(self):
        """`normals.json` から、反転する面のインデックス集合を読む。

        DXF が変わると面の番号がずれるので、**書いたときの DXF と面数を控えてある**。
        食い違ったら使わずに知らせる（黙って間違った面を反転させないため）。
        """
        path = self.path(NORMALS_FILE)
        if not os.path.exists(path):
            return set(), {}
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        return set(int(i) for i in data.get("flipped_faces", [])), data

    def save_flipped_faces(self, flipped, face_count, mode="auto"):
        self.ensure_dirs()
        data = {
            "dxf": self._relative(self.dxf_path),
            "face_count": int(face_count),
            "orient_normals": mode,
            "flipped_faces": sorted(int(i) for i in flipped),
        }
        with open(self.path(NORMALS_FILE), "w", encoding="utf-8") as f:
            json.dump(data, f, ensure_ascii=False, indent=2)
        return self.path(NORMALS_FILE)

    def flipped_faces_for(self, face_count):
        """面数が合っている場合だけ反転指定を返す。合わなければ空集合＋警告。"""
        flipped, data = self.load_flipped_faces()
        if not data:
            return set()
        saved = int(data.get("face_count", -1))
        if saved != face_count:
            print(f"[project] 警告: {NORMALS_FILE} は面 {saved} 枚のときの指定ですが、"
                  f"いま読んだ DXF は {face_count} 枚です。"
                  f"面の番号が対応しないので**使いません**。法線の確認をやり直してください")
            return set()
        return flipped

    # ---- 受音点ごとの顔の向き --------------------------------------------

    def head_azimuth_list(self, count):
        """受音点 `count` 個ぶんの正面方向 [度] のリストを返す。

        `head_azimuth` は数値でもリストでもよい。数値なら全点に同じ値を使う
        （従来の project.json との互換）。リストが短ければ足りない分は 0° で埋める。
        """
        value = self.head_azimuth
        if value is None:
            return [0.0] * count
        if np.isscalar(value):
            return [float(value)] * count
        values = [float(v) for v in value]
        return (values + [0.0] * count)[:count]

    def head_azimuth_for(self, index):
        """`index` 番目の受音点の正面方向 [度]。"""
        return self.head_azimuth_list(index + 1)[index]

    # ---- 帯域ごとの値（音源パワーレベル・背景騒音）--------------------

    def band_values(self, key, band_number=None):
        """`source_power_db` のような「数値でもリストでもよい」条件を配列で返す。

        数値なら全帯域に同じ値、リストなら帯域ごと（足りない分は最後の値で伸ばす）。
        未設定なら None。**None と 0 は意味が違う**（未入力か 0 dB か）ので、
        呼ぶ側は None を「未入力」として扱うこと。
        """
        value = getattr(self, key)
        if value is None:
            return None
        count = band_number or self.band_number
        if np.isscalar(value):
            return np.full(count, float(value))
        values = [float(v) for v in value]
        if not values:
            return None
        return np.array((values + [values[-1]] * count)[:count])

    # ---- 面ごとの吸音材（materials.json） --------------------------------
    #
    # レイヤで吸音材を分けられないモデル（1 つの 3DSOLID で出来ていて面ごとの
    # レイヤが無いなど）のための逃げ道。**normals.json と同じ作り**にしてある
    # ＝ 面の番号で持ち、DXF と面数を控えて食い違いを検出する。
    #
    # 中身は「材料名 → 面番号の配列」。逆向き（面番号 → 材料名）より圧倒的に短く、
    # 人が開いたときも「どの材料をどこに貼ったか」が読み取れる。

    def load_face_materials(self):
        """`materials.json` から {面インデックス: 材料名} を読む。"""
        path = self.path(MATERIALS_FILE)
        if not os.path.exists(path):
            return {}, {}
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        assignment = {}
        for name, faces in (data.get("materials") or {}).items():
            for index in faces:
                assignment[int(index)] = name
        return assignment, data

    def save_face_materials(self, face_materials, face_count):
        """{面インデックス: 材料名} を `materials.json` に保存する。"""
        self.ensure_dirs()
        grouped = {}
        for index, name in sorted(face_materials.items()):
            if name:
                grouped.setdefault(name, []).append(int(index))
        data = {
            "dxf": self._relative(self.dxf_path),
            "face_count": int(face_count),
            "absorption_csv": self._relative(self.absorption_path),
            "materials": grouped,
        }
        with open(self.path(MATERIALS_FILE), "w", encoding="utf-8") as f:
            json.dump(data, f, ensure_ascii=False, indent=2)
        return self.path(MATERIALS_FILE)

    def face_materials_for(self, face_count):
        """面数が合っている場合だけ割り当てを返す。合わなければ空＋警告。"""
        assignment, data = self.load_face_materials()
        if not data:
            return {}
        saved = int(data.get("face_count", -1))
        if saved != face_count:
            print(f"[project] 警告: {MATERIALS_FILE} は面 {saved} 枚のときの割り当てですが、"
                  f"いま読んだ DXF は {face_count} 枚です。"
                  f"面の番号が対応しないので**使いません**。吸音材の割り当てをやり直してください")
            return {}
        return assignment

    # ---- 表示 ----------------------------------------------------------

    def summary(self):
        # ★受音点の番号は `receiver_index` から出す。**`name` に足してはいけない**
        #   （`name` は結果ファイル名の頭に付くので、受音点ごとに変わると
        #     ファイル名が受音点ごとに違ってしまう）
        who = "" if self.receiver_index is None else f"（受音点 {self.receiver_index}）"
        # ★音源が複数あるときは何番目かも出す（不具合報告 ⑨。どの音源の結果か分かるように）
        if self.source_folder:
            who = f"（音源 {self.source_folder}" + (
                "" if self.receiver_index is None
                else f" / 受音点 {self.receiver_index}") + "）"
        condition = f" / 条件『{self.condition_label}』" if self.condition_label else ""
        return (f"プロジェクト『{self.display_name}』{condition}{who}\n"
                f"  フォルダ  {self.folder}\n"
                f"  モデル    {self.dxf}\n"
                f"  吸音率    {self.absorption_csv}"
                f"（{ {'normal': '垂直入射', 'random': '残響室法'}.get(self.absorption_kind, '未指定')}）\n"
                f"  音線 {self.rays} 本 / 最大反射 {self.nref} 回 / 受音球 {self.radius} m\n"
                f"  {self.temperature}℃ / 湿度 {self.humidity}% / {self.pressure} kPa"
                f" / {self.band_number} バンド")


# ------------------------------------------------------------------------------
# 結果の読み書き
# ------------------------------------------------------------------------------

# 「吸音率と理論値」の CSV の区分（この順に並べる。2026-08-21 ユーザー指定）
ROOM_SECTION_MATERIALS = "材料別の吸音率"
ROOM_SECTION_MEAN = "平均吸音率"
# ★**室の諸元**（2026-09-18 ユーザー要望「容積も行を足しておいて」）。
#   統計残響式は容積で決まる（`T = 0.161 V / A`）のに、それまで**容積が
#   結果のどこにも残っていなかった**ので、理論値を後から検算できなかった。
#   ᾱ → A → V → T と読めるように**理論値の直前**に置く
ROOM_SECTION_SPEC = "室の諸元"
ROOM_SECTION_STATISTICAL = "残響時間理論値"
# ★★**吸音率の各段**（2026-09-20。不具合報告 ㉑）。「材料別の吸音率」は
#   **統計式が使う乱入射の値**（上限処理・垂直入射換算・安全率適用後の値から算出）で、
#   カタログ値も**音線追跡が実際に使った垂直入射の値**もどこにも残っていなかった
ROOM_SECTION_CATALOG = "材料別の吸音率（カタログ値）"
ROOM_SECTION_FACTOR = "安全率"
ROOM_SECTION_NORMAL = "材料別の吸音率（垂直入射）"
ROOM_SECTION_RANDOM = "材料別の吸音率（乱入射・追跡用）"
ROOM_SECTION_MODEL = "計算条件"
ROOM_SECTION_CLIPPED = "上限に丸めた帯域"
ROOM_SECTIONS = (ROOM_SECTION_MATERIALS, ROOM_SECTION_CATALOG,
                 ROOM_SECTION_FACTOR, ROOM_SECTION_NORMAL, ROOM_SECTION_RANDOM, ROOM_SECTION_CLIPPED,
                 ROOM_SECTION_MODEL,
                 ROOM_SECTION_MEAN, ROOM_SECTION_SPEC, ROOM_SECTION_STATISTICAL)

# 「平均吸音率」の区分に入れる行。**平均吸音率だけでなく等価吸音面積も入れる**。
# 統計残響式は A = Sᾱ（Sabine）／-S ln(1-ᾱ)（Eyring）から T を出すので、
# ᾱ と A を並べておくと理論値がどこから来たのか表の中で追える
ROOM_MEAN_ROWS = (("平均吸音率", "mean_absorption"),
                  ("等価吸音面積_m2", "equivalent_area"),
                  ("空気吸収_4mV_m2", "air_absorption_area"))

# 「残響時間理論値」の区分に入れる行（`reverberation.STATISTICAL_LABELS` と同じ 3 式）
ROOM_STATISTICAL_ROWS = (("sabine_s", "sabine"),
                         ("eyring_s", "eyring"),
                         ("eyring_knudsen_s", "eyring_knudsen"))

# 「室の諸元」の区分に入れる行（周波数に依らない値なので 3 列目だけを埋める）。
# ★総表面積は「平均吸音率」の行の面積欄にも入っているが、そこは見落としやすいので
#   ここにも並べる。`statistical` が最初から持っている値で、計算は増えない
ROOM_SPEC_ROWS = (("容積_m3", "volume"),
                  ("総表面積_m2", "total_area"),
                  ("平均自由行程_4V/S_m", "mean_free_path"))


def write_room_csv(filename, statistical, frequencies=None, normal=None,
                   stages=None, model="impedance"):
    """室の吸音と残響時間理論値を**1 つの CSV**にする。

    元は `rt_statistical.csv`（統計残響式）と `surface.csv`（材料別の面積・吸音率）
    に分かれていたが、**どちらも受音点に依らない室の性質**で、見るときは
    「材料の吸音率 → 平均吸音率 → 理論値」と続けて追うので 1 枚にした
    （2026-08-21 ユーザー要望。並び順もユーザー指定）。

        区分,項目,面積_m2,63,125,…
        材料別の吸音率,コンクリート,120.5,0.02,…      ← 材料ごとの α（乱入射）
        材料別の吸音率,吸音板,45.0,0.15,…
        平均吸音率,平均吸音率,340.2,0.153,…          ← 面積で重み付けした ᾱ
        平均吸音率,等価吸音面積_m2,,52.1,…
        平均吸音率,空気吸収_4mV_m2,,0.0,…
        室の諸元,容積_m3,3490.4,                     ← ★周波数に依らない（3 列目だけ）
        室の諸元,総表面積_m2,3031.9,
        室の諸元,平均自由行程_4V/S_m,4.60,
        残響時間理論値,sabine_s,,1.91,…
        残響時間理論値,eyring_s,,…
        残響時間理論値,eyring_knudsen_s,,…

    **周波数は横**（`table.py` の共通ルール。「区分付きの表」の形）。

    ★★**吸音率の各段も並べる**（2026-09-20。不具合報告 ㉑）。
    「材料別の吸音率」は**統計式が使う乱入射の値**（impedance は最終垂直入射値を換算、random は最終値をそのまま使用）。
    そのすぐ下に、渡されたものだけ足す：

        材料別の吸音率（カタログ値）,壁B（残響室法）,,0.05,0.10,0.45,…  ← 吸音率シートの値
        安全率,壁B,0.8,                                              ← 掛けたレイヤだけ
        材料別の吸音率（垂直入射）,壁B,,0.026,0.051,0.24,…            ← ★音線追跡が使った値
        上限に丸めた帯域,天井_GW,,,,0.99,0.99,…                      ← 丸める前の値（丸めた帯域だけ）

    引数:
        statistical … `reverberation.statistical_reverberation()` の戻り値
                      （`['surface']` に材料別の面積・吸音率が入っている）
        normal      … {材料: (nb,)} **音線追跡が実際に使った垂直入射吸音率**
                      （`procedure` がモデルの面から取る＝計算そのものの値）
        stages      … `condition_table.absorption_stages()` の戻り値
                      （カタログ値・安全率・丸め。`run_project` が作る）
    """
    import table as tb

    if frequencies is None:
        frequencies = statistical["frequencies"]
    surface = statistical["surface"]

    rows = [(ROOM_SECTION_MATERIALS, name, area, alpha)
            for name, area, alpha in zip(surface["names"], surface["areas"],
                                         surface["absorption"])]
    # ★吸音率の各段（不具合報告 ㉑）。渡されたものだけ足す（無ければ従来どおり）
    stages = stages or {}
    names = list(surface["names"])
    for name in names:
        stage = stages.get(name)
        if stage is not None:
            kind = "残響室法" if stage["kind"] != "normal" else "垂直入射"
            rows.append((ROOM_SECTION_CATALOG, f"{name}（{kind}）", None,
                         stage["catalog"]))
    for name in names:
        stage = stages.get(name)
        if stage is not None and stage.get("factor"):
            rows.append((ROOM_SECTION_FACTOR, name, stage["factor"], None))
    if normal:
        for name in names:
            if name in normal:
                section = ROOM_SECTION_NORMAL if model == "impedance" else ROOM_SECTION_RANDOM
                rows.append((section, name, None,
                             np.asarray(normal[name], dtype=float)))
    for name in names:
        stage = stages.get(name)
        if stage is not None and np.any(stage["clipped"]):
            # ★丸める前の値を、丸めた帯域だけに書く（ほかは空欄）
            before = np.where(stage["clipped"], stage.get("before_clip", stage["catalog"]), np.nan)
            rows.append((ROOM_SECTION_CLIPPED, name, None, before))
    rows.append((ROOM_SECTION_MODEL, "吸音率の与え方", model, None))
    for label, key in ROOM_MEAN_ROWS:
        # 面積の欄は平均吸音率の行だけ埋める（総表面積）。他は帯域の値だけ
        area = surface["total_area"] if key == "mean_absorption" else None
        rows.append((ROOM_SECTION_MEAN, label, area, statistical[key]))
    # ★室の諸元（容積など）。**周波数に依らない**ので 3 列目だけを埋める
    for label, key in ROOM_SPEC_ROWS:
        value = statistical.get(key)
        if value is not None:
            rows.append((ROOM_SECTION_SPEC, label, value, None))
    for label, key in ROOM_STATISTICAL_ROWS:
        rows.append((ROOM_SECTION_STATISTICAL, label, None, statistical[key]))
    return tb.write_sectioned_table(filename, frequencies, rows,
                                    value_label="面積_m2")


def write_points_csv(filename, sources, receivers, azimuths=None,
                     source_names=None, receiver_names=None, groups=None):
    """音源と受音点の**位置と向きの一覧**を CSV にする（`結果/<室>_測定点.csv`）。

    ★**あとで結果を見たときに「どれがどの点か」が分からない**という
    ユーザー指摘（2026-08-23）で追加した。結果は `結果/recN/` に分かれるので、
    **名前は `recN` に合わせる**（フォルダ名・ファイル名とそのまま突き合わせられる）。

        区分,名前,X_m,Y_m,Z_m,正面方位_deg,src1からの距離_m
        音源,src1,1.000,0.500,0.500,,
        受音点,rec1,0.700,2.000,0.500,0,1.530

    ・**正面方位**は水平面の向き（0°=+X、真上から見て反時計回り）。音源には無い
    ・**音源からの距離**は音源ごとに列を作る（音圧レベルの逆二乗の確認に使う）
    ・`groups` を渡すと **レイヤ**の列が付く（受音点を方向別に分けたモデル用。
      `rec1` `rec2` `rec3` のような測線ごとの評価に使う。2026-08-24）
    ・図は `plots.measurement_points`（平面図＋立面 2 方向）。
      **平面だけでは点が重なる**というユーザー指摘があるので立面も出す
    """
    import csv

    sources = (np.atleast_2d(np.asarray(sources, dtype=float))
               if sources is not None and len(sources) else np.zeros((0, 3)))
    receivers = (np.atleast_2d(np.asarray(receivers, dtype=float))
                 if receivers is not None and len(receivers) else np.zeros((0, 3)))
    if source_names is None:
        source_names = [f"src{k + 1}" for k in range(len(sources))]
    if receiver_names is None:
        receiver_names = [f"rec{k + 1}" for k in range(len(receivers))]
    if azimuths is None:
        azimuths = np.zeros(len(receivers))
    azimuths = np.asarray(azimuths, dtype=float).ravel()

    header = ["区分", "名前", "X_m", "Y_m", "Z_m", "正面方位_deg"]
    header += [f"{name}からの距離_m" for name in source_names]
    groups = list(groups) if groups else []
    if groups:
        header += ["レイヤ"]

    rows = []
    for point, name in zip(sources, source_names):
        rows.append(["音源", name] + [f"{v:.3f}" for v in point] + [""]
                    + ["" for _ in source_names] + ([""] if groups else []))
    for k, (point, name) in enumerate(zip(receivers, receiver_names)):
        distances = [f"{float(np.linalg.norm(point - src)):.3f}" for src in sources]
        rows.append(["受音点", name] + [f"{v:.3f}" for v in point]
                    + [f"{azimuths[k]:.0f}" if k < len(azimuths) else ""]
                    + distances
                    + ([groups[k] if k < len(groups) else ""] if groups else []))

    os.makedirs(os.path.dirname(os.path.abspath(filename)) or ".", exist_ok=True)
    with open(filename, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)
    return filename


def read_room_csv(path):
    """`write_room_csv` が書いた CSV を読む。読めなければ None。

    戻り値: dict
        'frequencies' (nf,)
        'surface'  … `reverberation.surface_summary()` と同じ形
                     （'names' / 'areas' / 'absorption' / 'total_area'）
        'rows'     … 区分を除いた {項目: (nf,)}（`平均吸音率` / `sabine_s` …）
        'sections' … {区分: {項目: (nf,)}}
    """
    import table as tb

    table = tb.read_sectioned_table(path)
    if table is None or table["labels"][0] != "区分":
        return None

    names, areas, alphas = [], [], []
    for section, item in table["order"]:
        if section != ROOM_SECTION_MATERIALS:
            continue
        names.append(item)
        try:
            areas.append(float(table["section_values"][section][item]))
        except ValueError:
            areas.append(np.nan)
        alphas.append(table["sections"][section][item])

    surface = _surface_dict(names, areas, alphas, len(table["frequencies"]))
    return {"frequencies": table["frequencies"], "surface": surface,
            "rows": table["rows"], "sections": table["sections"]}


def _surface_dict(names, areas, alphas, band_number):
    """`reverberation.surface_summary()` と同じ形の dict を作る。"""
    return {"names": list(names), "areas": np.array(areas, dtype=float),
            "absorption": (np.array(alphas, dtype=float) if len(alphas)
                           else np.zeros((0, band_number))),
            "total_area": float(np.nansum(areas)) if len(areas) else 0.0,
            "materials": {n: {"area": a, "absorption": np.asarray(v)}
                          for n, a, v in zip(names, areas, alphas)}}


def _read_csv(path):
    if not os.path.exists(path):
        return None
    return np.genfromtxt(path, delimiter=",", names=True, encoding="utf-8-sig")


# 周波数を横に並べてある CSV（`table.write_frequency_table` が書いたもの）。
# 1 行が指標なので、普通の genfromtxt では読めない
FREQUENCY_TABLES = ("rt", "clarity")


def load_results(project):
    """プロジェクトフォルダの結果を読み戻す。

    戻り値の dict。**無いものは None**（途中まで計算した状態も開けるように）。

    `rt` / `clarity` は**周波数が横**に並んだ表なので、
    `{'frequencies': (nf,), 'rows': {行の名前: (nf,)}}` の形で返す
    （`table.read_frequency_table`。古い縦向きのファイルもそのまま読める）。
    `room` は `read_room_csv` の形。`statistical` / `surface` はその中身を
    昔と同じ形で取り出したもの（呼ぶ側を変えずに済むように）。
    それ以外は `np.genfromtxt` の構造化配列。
    """
    import table as tb

    result = {}
    for key in ("pulses", "ir", "decay"):
        result[key] = _read_csv(project.existing_result_path(key))
    for key in FREQUENCY_TABLES:
        frequencies, rows = tb.read_frequency_table(
            project.existing_result_path(key))
        result[key] = None if frequencies is None else {"frequencies": frequencies,
                                                        "rows": rows}

    # 室の吸音と理論値。**1 枚にまとめる前の 2 ファイルもそのまま読める**
    room = read_room_csv(project.existing_result_path("room"))
    if room is None:
        room = _load_legacy_room(project)
    result["room"] = room
    result["statistical"] = (None if room is None else
                             {"frequencies": room["frequencies"],
                              "rows": {**room["rows"],
                                       **room["sections"].get(ROOM_SECTION_MEAN, {}),
                                       **room["sections"].get(ROOM_SECTION_STATISTICAL, {})}})
    result["surface"] = None if room is None else room["surface"]

    raylog = project.existing_result_path("raylog")
    result["raylog"] = raylog if os.path.exists(raylog) else None
    return result


def _load_legacy_room(project):
    """`rt_statistical.csv` ＋ `surface.csv` に分かれていた頃の結果を読む。

    1 枚にまとめる前（2026-08-21 より前）に計算したプロジェクトを
    開き直したときのため。**見え方を今の形に揃えて返す**。
    """
    import csv as _csv
    import table as tb

    folder = project.result_dir(shared=True)
    frequencies, rows = tb.read_frequency_table(
        os.path.join(folder, "rt_statistical.csv"))
    surface_path = os.path.join(folder, "surface.csv")
    if frequencies is None and not os.path.exists(surface_path):
        return None

    names, areas, alphas = [], [], []
    if os.path.exists(surface_path):
        # ★`np.genfromtxt` では読めない（材料名の列が float 扱いで nan になる）
        with open(surface_path, encoding="utf-8-sig", newline="") as f:
            table = [row for row in _csv.reader(f) if row and row[0].strip()]
        header, body = table[0], table[1:]
        columns = [i for i, name in enumerate(header) if name.startswith("alpha_")]
        for row in body:
            names.append(row[0].strip())
            areas.append(float(row[1]))
            alphas.append([float(row[i]) for i in columns])
        if frequencies is None:
            frequencies = np.array([float(header[i].split("_")[1].rstrip("Hz"))
                                    for i in columns])
    surface = _surface_dict(names, areas, alphas, len(frequencies))
    return {"frequencies": frequencies, "surface": surface,
            "rows": rows, "sections": {}}


def has_results(project):
    """計算結果があるか（条件入力画面の「計算結果あり」表示に使う）。

    ★**受音点ごとのフォルダ（`結果/rec1/`）も見る。**
    置き場を `結果/recN/` に変えたとき、`結果/` 直下しか見ていなかったので
    結果があるのに「ありません」と言われていた。

    ★★**音源ごとの棚（`結果/src1/`）も見る**（2026-09-16。不具合報告 ⑪）。
    音源が 2 点以上あると結果は `結果/src1/recN/` に入る（⑨ の対応）ので、
    棚を見ないと**計算済みでも「結果がありません」**になり、
    条件入力の「前回の結果を見る」が開けなかった（実案件で踏んだ）。
    ★既に棚を指している `project` は**その棚だけ**を見る（指定を無視しない）。
    """
    saved_receiver, saved_tag = project.receiver_index, project.source_tag

    def found():
        for index in ((None, 1) if saved_receiver is None else (saved_receiver,)):
            project.receiver_index = index
            if any(os.path.exists(project.existing_result_path(key))
                   for key in ("rt", "pulses", "ray_method_rt")):
                return True
        return False

    try:
        if project.source_folder:
            return found()
        # 音源が 1 点なら `source_folders()` は空なので、従来どおり直下だけを見る
        for tag in [None] + project.source_folders():
            project.source_tag = tag
            if found():
                return True
    finally:
        project.receiver_index = saved_receiver
        project.source_tag = saved_tag
    return False
