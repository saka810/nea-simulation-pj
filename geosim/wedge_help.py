"""吸音楔の入力項目ごとの「気をつけること」と「標準設定」。

画面（wedge_gui.py の入力の手引き・ツールチップ）と取説（docs/吸音楔計算_取説.md の表）は
どちらもここを読む。説明を直すときはこのファイルだけを直す（画面と取説が食い違わないように）。

標準値そのものは書かない。wedge_project の既定値（Condition・FrequencySettings・DocSettings）から
standard_value() で取り出して表示する（既定を変えたのに説明だけ古い、を防ぐ）。
"""

from dataclasses import fields

import wedge_project as model


# key: (見出し, 標準値の補足, 気をつけること)
CONDITION_HELP = {
    "flow_resistance": (
        "流れ抵抗 [Pa·s/m²]",
        "九大の半無響室の楔と同じ値",
        "材料の「流れ抵抗率」（厚さ 1 m あたり。単位 Pa·s/m²）を入れる。"
        "厚さを掛けた「流れ抵抗」（単位 Pa·s/m）と取り違えない。\n"
        "結果への効きがいちばん大きい項目（±20% で |R| が 0.06〜0.07 変わる）。"
        "過去に 4000 と 7000 の取り違えがあったので、値は条件名にも入れておくとよい。"),
    "ry_ratio": (
        "流れ抵抗比 r_y/r_x",
        "等方：縦も横も同じ",
        "横方向と軸方向の流れ抵抗の比。繊維が軸に直角に並ぶ材料では 1 より大きい。\n"
        "旧ソフト（EXE）は 1.2 固定。旧ソフトの結果と比べるときだけ 1.2 にする。効きは小さい（1.2 で 0.007 程度）。"),
    "thermal": (
        "体積弾性率",
        "佐藤ら 1979 の 3.3 節と同じ",
        "等温は低い周波数で材料内の空気が等温で伸び縮みする扱い。熱緩和は周波数とともに断熱へ移る扱い。\n"
        "流れ抵抗が小さい材料・小さな楔（遮断周波数 200 Hz 以上）では熱緩和の差が出る（最大 0.05 程度、500 Hz 付近）。"
        "旧ソフトは熱緩和なので、旧ソフトの結果と比べるときは熱緩和にそろえる。"),
    "auto_thermal": (
        "熱緩和 f_T を流れ抵抗から見積もる",
        "f_T = 流れ抵抗 ÷ 5.4（流れ抵抗 5300 で約 1 kHz）",
        "体積弾性率が「熱緩和」のときだけ使う。見積もりは理論上の値で、実際の材料ではその半分程度になることもある。\n"
        "測定値や文献の値があるときは外して、f_T を直接入れる。"),
    "relaxation_frequency": (
        "熱緩和 f_T [Hz]",
        "旧ソフト（EXE）と同じ値",
        "等温から断熱へ移る周波数。旧ソフトは 1000 Hz 固定。\n"
        "測定値・文献値があるときだけ入れる。根拠がなければ「流れ抵抗から見積もる」を使う。"),
    "temperature": (
        "温度 [℃]",
        "常温",
        "空気の音速と密度に使う。室温が大きく違う（屋外・恒温室など）ときだけ変える。"),
    "dimensions": (
        "寸法の入れ方",
        "図面どおり、実際に残っている長さを入れる",
        "「残存テーパ＋切り落とし」：テーパは先端を切ったあとに残っている長さを入れる。\n"
        "「旧 EXE」：旧ソフトの入力表（TL＝切る前のテーパ長、CL＝切り落とし長）を写すとき専用。\n"
        "どちらで入れても、右の形状図の寸法が図面と合っているかを必ず確かめる。"),
    "taper_length": (
        "テーパ長",
        "",
        "楔のとがった部分の軸方向の長さ。「残存テーパ」ではカット面から根元まで（切り落とした分は含めない）、"
        "「旧 EXE」では切る前の長さ TL。\n"
        "長いほど低い周波数まで吸音する（遮断周波数を決める主な寸法）。"),
    "base_length": (
        "ベース長 B [mm]",
        "",
        "テーパの根元から後ろの、断面が一定の部分の長さ。"),
    "air_length": (
        "背後の空気層 [mm]",
        "隙間なし（剛壁に密着）",
        "楔の背面と剛壁のあいだの空気層。取付金具などで隙間があるときに入れる。"),
    "width": (
        "ベース全幅 W [mm]",
        "",
        "楔 1 本（山 1 つ）の全幅＝山が並ぶ間隔。2 山・3 山のブロックは、ブロックの幅 ÷ 山の数を入れる"
        "（例：幅 600 mm の 3 山なら 200）。ブロックの幅をそのまま入れない。\n"
        "計算できる上限の周波数も決める。"
        "c/W 以上（W=200 mm で約 1720 Hz）では斜めの反射波が出る。"
        "モード数 × c/W 以上は計算せずに止める（W=200 mm・モード 2 で約 3.4 kHz）。"),
    "tip_mode": (
        "先端の入れ方",
        "軸方向の切り落とし長で入れる",
        "図面にカット面の幅が書いてあるときは「カット面の幅」を選ぶ。"),
    "cut_length": (
        "切り落とし長 [mm]",
        "先端をとがらせたまま",
        "仮想のとがった先端からカット面までの軸方向の長さ。0 なら先端はとがったまま。"),
    "cut_width": (
        "カット面の幅 [mm]",
        "先端をとがらせたまま",
        "先端を切った面の全幅。0 以上、ベース全幅 W 未満にする。"),
    "segments": (
        "テーパの段数",
        "これで十分な精度（40 段にしても差は 0.004 以下）",
        "テーパを階段で近似するときの段数。増やすと計算時間が延びる。"),
    "modes": (
        "モード数",
        "論文・旧ソフトと同じ",
        "楔の幅方向の波の数。2 で |R| は 0.005 程度の幅でそろう。\n"
        "上限周波数を上げたいときは増やす（上限＝モード数 × c/W）。"
        "8 程度にすると細い段で計算が収束せず止まることがあるので、そのときは減らす。"),
    "reference_plane": (
        "位相の基準面 [mm]",
        "楔の前面（先端）",
        "位相を測る面を、前面から入射側へずらす距離。|R| と吸音率は変わらない。\n"
        "反射音の合成など、位相を別の計算に渡すときだけ気にする。"),
}

FREQUENCY_HELP = {
    "frequency_mode": (
        "周波数の方式",
        "検討書の表と同じ並び",
        "「帯域平均」は帯域内の細かい周波数で計算して平均する。「連続（1/24 oct）」はグラフを滑らかに見るとき用。\n"
        "全条件に共通の設定。"),
    "f_min": (
        "下限 [Hz]",
        "",
        "遮断周波数（|R| が 0.1 を切る周波数）が範囲に入るよう、低めにしておく。"),
    "f_max": (
        "上限 [Hz]",
        "",
        "モード数 × c/W（W=200 mm・モード 2 で約 3.4 kHz）以上にすると止まる。"
        "c/W 以上の |R| は鏡面方向の成分だけになる（吸音率は斜めの反射波も含めて正しく出す）。"),
    "frequencies": (
        "周波数 [Hz]",
        "",
        "「単一周波数」のときだけ使う。複数はカンマで区切る（例：125, 250, 500）。"),
}

DOC_HELP = {
    "recipient": ("宛先", "宛先を入れない", "縦の帳票の左上に出る。「御中」は自動で付く。"),
    "project_name": ("物件名", "", "縦の帳票の右上に出る。"),
    "title": ("表題", "", "帳票の中央上に出る。"),
    "date": ("日付", "{日付} は今日の日付になる", "ヘッダー・フッターの {日付} に入る。"),
}

ALL_HELP = {**CONDITION_HELP, **FREQUENCY_HELP, **DOC_HELP}
_DEFAULTS = {}
for _cls in (model.Condition, model.FrequencySettings, model.DocSettings):
    _instance = _cls()
    _DEFAULTS.update({f.name: getattr(_instance, f.name) for f in fields(_cls)})


def standard_value(key):
    """標準値（既定値）を画面に出す形の文字列で返す。"""
    value = _DEFAULTS[key]
    if isinstance(value, bool):
        return "オン" if value else "オフ"
    return str(value) if str(value) != "" else "（空欄）"


def standard_text(key):
    """「標準：4000（九大の…）」の形。"""
    note = ALL_HELP[key][1]
    value = standard_value(key)
    return f"標準：{value}" + (f"（{note}）" if note else "")


def tooltip(key):
    title, _, caution = ALL_HELP[key]
    return f"{title}\n{standard_text(key)}\n\n{caution}"


GROUPS = {
    "材料": ("flow_resistance", "ry_ratio", "thermal", "auto_thermal", "relaxation_frequency", "temperature"),
    "形状寸法": ("dimensions", "taper_length", "base_length", "air_length", "width",
             "tip_mode", "cut_length", "cut_width"),
    "計算": ("segments", "modes", "reference_plane"),
    "周波数": tuple(FREQUENCY_HELP),
    "宛先・表題": tuple(DOC_HELP),
}


def markdown_table(group):
    """取説の表（項目｜標準｜気をつけること）。tools/make_wedge_manual.py が取説に差し込む。"""
    rows = ["| 項目 | 標準 | 気をつけること |", "|---|---|---|"]
    for key in GROUPS[group]:
        title, note, caution = ALL_HELP[key]
        standard = standard_value(key) + (f"<br>（{note}）" if note else "")
        cells = (title, standard, caution.replace(chr(10), '<br>'))
        # 取説の表は「|」で列を切るので、|R| の縦棒は全角にする（docs/build_pdf.py の _table）
        rows.append("| " + " | ".join(c.replace('|', '｜') for c in cells) + " |")
    return "\n".join(rows)
