"""結果一式を 1 つの Excel ファイル（.xlsx）にまとめる（依頼 2026-08-21）。

> 結果ファイルもそうですが、CSV の方が、逐次読み込む際に都合が良いですか？
> .xlsx ファイルでまとめた方が、例えば、グラフを作ってもらうのもお願い、あるいは
> テンプレ準備しておいてそれにあてこむだけ、というのが出来るかなと思いました。
> 場合によっては、ソフトで読み込んだりする用のデータと、体裁を整えたりできる用の
> ファイル（結果一式まとまったファイル）を分けても良いかもしれません。

## 役割を分ける

**分けるのが正解**というのがこのモジュールの立場。

| | CSV（`結果/**.csv`） | Excel（`結果/<室>_結果一式.xlsx`） |
|---|---|---|
| 誰が読むか | プログラム（`--redraw`・まとめ表・他ソフト） | 人（報告書・打ち合わせ） |
| 良いところ | 1 行ずつ読める・差分が見える・文字コードだけで開ける | 1 枚で全部見える・**グラフが付く**・体裁を作れる |
| 都合が悪いところ | 枚数が多い・書式が持てない | 逐次読みに向かない・ライブラリが要る |

だから**CSV は今のまま残し、その上に Excel を 1 枚かぶせる**。
Excel 側は「CSV を読んで並べ直すだけ」なので、計算はやり直さない。

    python workbook.py <プロジェクト>                  … 結果一式.xlsx を作る
    python workbook.py <プロジェクト> --template 雛形.xlsx

## 中身

| シート | 内容 | グラフ |
|---|---|---|
| `概要` | 計算条件と主要な結果（代表値） | — |
| `残響時間` | 全受音点 ＋ 平均 ＋ ばらつき ＋ 理論値 | 折れ線 |
| `明瞭度` | C50 / C80 / D50 / Ts | 折れ線 |
| `音圧レベル` | 帯域別 Lp（合計・A 特性・直接音・反射音） | 折れ線 |
| `STI` | STI と帯域別 MTI | 棒 |
| `吸音率と理論値` | 材料別の吸音率 → 平均吸音率 → 残響時間理論値 | 折れ線 |
| `条件比較` | **条件（材料条件表）を横に並べた比較**（一括計算したとき） | 折れ線 |
| `材料条件表` | レイヤー名と吸音材の対応（入力の記録） | — |

## テンプレートに流し込む

`--template 雛形.xlsx` を渡すと、**その雛形を開いて同じ名前のシートに値だけ書く**。
雛形側で作ったグラフ・書式・ロゴはそのまま残るので、
体裁を毎回作り直さずに済む（雛形のセル参照が動かないよう、
**書き出す位置は必ず A1 から**にしてある）。

雛形に無いシート名は新しく作る。**雛形のシートを消すことはしない。**
"""

import os

import numpy as np

import project as pj
import summary as sm
import table as tb

WORKBOOK_FILE = "結果一式.xlsx"
TEMPLATE_FILE = "テンプレート.xlsx"

# シート名（テンプレート側と突き合わせるキーになるので**変えると雛形が外れる**）
SHEET_OVERVIEW = "概要"
SHEET_REVERBERATION = "残響時間"
SHEET_CLARITY = "明瞭度"
SHEET_LEVEL = "音圧レベル"
SHEET_STI = "STI"
SHEET_ROOM = "吸音率と理論値"
SHEET_CONDITION = "材料条件表"
# 音源と受音点の位置・向き（2026-08-23 ユーザー要望。どれがどの点か分かるように）
SHEET_POINTS = "測定点"
SHEET_COMPARISON = "条件比較"

HEADER_FILL = "FFEFF3F8"
TITLE_FONT_SIZE = 11


def path(project):
    """結果一式（xlsx）のパス。`結果/` 直下（受音点に依らないので）。

    ★**音源が複数あるときは棚ごと**（`結果/src1/` `結果/合成_平均/` …）。
    棚ごとにまとめ表が違うので、1 つに重ねると最後の棚で上書きされる
    （2026-09-15。不具合報告 ⑨ の対応で実際に踏んだ）。
    """
    return os.path.join(sm.results_root(project),
                        project.prefixed(WORKBOOK_FILE))


def template_path(project, template=None):
    """使う雛形のパス。指定が無ければプロジェクト直下の `テンプレート.xlsx`。"""
    if template:
        return template if os.path.exists(template) else None
    candidate = project.path(TEMPLATE_FILE)
    return candidate if os.path.exists(candidate) else None


# ------------------------------------------------------------------------------
# CSV を読んで「シート 1 枚ぶんの表」にする
# ------------------------------------------------------------------------------

def _read_rows(path_):
    """CSV をそのまま行の list で読む。無ければ None。"""
    import csv
    if not path_ or not os.path.exists(path_):
        return None
    with open(path_, encoding="utf-8-sig", newline="") as f:
        rows = [row for row in csv.reader(f)
                if row and any(c.strip() for c in row)]
    return rows or None


def _numeric(rows, text_columns):
    """文字列の表を、数値になるセルだけ数値に直す（Excel でグラフにできるように）。

    ★`text_columns` は**名前の列の数**（区分・項目・材料名など）。
    そこより右は数値に直す。**周波数に依らない列（面積・総合・音源距離）も
    数値に直すこと**（2026-08-21 ユーザー指摘。面積が文字列のままだった）。
    見出し行（1 行目）は周波数の並びなので文字のままにする
    （グラフの項目軸に使うため。数値にすると等間隔にならない）。
    """
    out = []
    for i, row in enumerate(rows):
        cells = []
        for j, value in enumerate(row):
            text = (value or "").strip()
            if i == 0 or j < text_columns or not text:
                cells.append(text)
                continue
            cells.append(_as_number(text))
        out.append(cells)
    return out


def _as_number(text):
    """数値になるなら数値、ならなければ文字のまま返す。

    `nan` や `inf` は Excel が扱えないので文字のままにする
    （`-inf` はレベルがゼロのときに出る）。
    """
    try:
        value = float(text)
    except ValueError:
        return text
    if not np.isfinite(value):
        return text
    return int(value) if value == int(value) and abs(value) < 1e15 else value


def _summary_table(project, filename, text_columns):
    """まとめ表の CSV を読む。**条件名の付く前の名前も探す**（`name_candidates`）。"""
    folder = sm.results_root(project)
    rows = None
    for name in project.name_candidates(filename):
        rows = _read_rows(os.path.join(folder, name))
        if rows is not None:
            break
    return None if rows is None else _numeric(rows, text_columns)


def _overview(project):
    """条件と主要な結果を「項目・値」の 2 列で並べる。"""
    import absorption as ab

    kind = {"normal": "垂直入射", "random": "残響室法"}.get(project.absorption_kind,
                                                            "未指定")
    rows = [["項目", "値"],
            ["対象室", project.room_label],
            ["条件", project.condition_label or "（条件表なし）"],
            ["モデル（DXF）", project.dxf],
            ["吸音率表", f"{project.absorption_csv}（{kind}）"],
            ["条件表", os.path.basename(project.condition_path)
             + (f" / シート「{project.condition_sheet}」"
                if project.condition_sheet else "")],
            ["周波数バンド", f"{project.band_number}（"
                             f"{ab.octave_bands(project.band_number)[0]:.0f}〜"
                             f"{ab.octave_bands(project.band_number)[-1]:.0f} Hz）"],
            ["音線の本数", project.rays],
            ["最大反射回数", project.nref],
            ["受音球の半径 [m]", project.radius],
            ["応答の長さ [s]", project.max_time],
            ["温度 [℃] / 湿度 [%] / 気圧 [kPa]",
             f"{project.temperature} / {project.humidity} / {project.pressure}"],
            ["音源パワーレベル PWL [dB]",
             "未入力（音圧レベルは相対値）" if project.source_power_db is None
             else str(project.source_power_db)],
            ["背景騒音 [dB]",
             "未入力（STI は騒音なしで計算）" if project.noise_level_db is None
             else str(project.noise_level_db)],
            [None, None]]

    room = pj.read_room_csv(project.existing_result_path("room"))
    if room is not None:
        total = room["surface"]["total_area"]
        rows += [["総表面積 [m2]", round(total, 3)]]
    if project.volume:
        rows += [["室容積 [m3]（指定値）", project.volume]]

    receivers = sm.receiver_folders(project)
    rows += [["受音点の数", len(receivers)]]

    # ★計算に使った PC と所要時間（2026-08-21 ユーザー要望）
    info = _run_info(project)
    if info:
        rows += [[None, None], ["計算した環境と時間", ""]] + info

    rows += [[None, None], ["主要な結果", ""]]

    # 代表値は「500 Hz に最も近いバンド」で拾う（中域の代表として実務で使う）
    def representative(filename, item, skip):
        rows_ = _summary_table(project, filename, skip)
        if rows_ is None:
            return None
        header = rows_[0]
        try:
            frequencies = np.array([float(v) for v in header[skip:]])
        except ValueError:
            return None
        column = skip + int(np.argmin(np.abs(frequencies - 500.0)))
        for row in rows_[1:]:
            if row[0] == "平均" and row[1] == item:
                return row[column], frequencies[column - skip]
        return None

    for filename, item, skip, label in (
            (sm.REVERBERATION_FILE, "T30_s", 2, "T30（平均）[s]"),
            (sm.REVERBERATION_FILE, "EDT_s", 2, "EDT（平均）[s]"),
            (sm.CLARITY_FILE, "C50_db", 2, "C50（平均）[dB]"),
            (sm.LEVEL_FILE, "Lp_dB", 3, "音圧レベル（平均）[dB]")):
        found = representative(filename, item, skip)
        if found is not None:
            rows.append([f"{label}（{found[1]:.0f} Hz）", found[0]])

    sti = _summary_table(project, sm.STI_FILE, 2)
    if sti is not None:
        for row in sti[1:]:
            if row[0] == "平均" and row[1] in ("STI", "評価"):
                rows.append(["STI（平均）" if row[1] == "STI" else "STI の評価",
                             row[2]])
    # ★値の列も数値にする（`_numeric` を通さないシートなので自分で直す。
    #   2026-08-21 ユーザー指摘「数値判定されていないのがある」）
    return [[cell[0], _as_number(cell[1]) if isinstance(cell[1], str) else cell[1]]
            for cell in rows]


# シートごとの決めごと。
#   text  … 名前の列の数（ここより右は数値に直す）
#   chart … グラフの種類
#   first … グラフの横軸（周波数）が始まる列。**text とは別**。
#           音圧レベルは 3 列目が音源距離なので、text=2 でも first=3 になる
SHEET_LAYOUT = {
    SHEET_OVERVIEW: {"text": 1, "chart": None, "first": 1},
    SHEET_REVERBERATION: {"text": 2, "chart": "line", "first": 2},
    SHEET_CLARITY: {"text": 2, "chart": "line", "first": 2},
    SHEET_LEVEL: {"text": 2, "chart": "line", "first": 3},
    SHEET_STI: {"text": 2, "chart": "bar", "first": 3},
    SHEET_COMPARISON: {"text": 2, "chart": "line", "first": 3},
    SHEET_ROOM: {"text": 2, "chart": "line", "first": 3},
    # 材料条件表は 区分／レイヤー名／材料番号／材料名 が名前の列（番号も識別子なので
    # 文字のまま）、安全率・面数・面積が数値
    SHEET_CONDITION: {"text": 4, "chart": None, "first": 6},
    # 測定点は 区分／名前 が文字、座標・正面方位・距離は数値
    SHEET_POINTS: {"text": 2, "chart": None, "first": 3},
}


def sheets(project, verbose=True):
    """書き出すシートを [(シート名, 行の list, グラフの種類, 横軸の開始列), …] で返す。"""
    import condition_table as ct

    def layout(name):
        return SHEET_LAYOUT[name]

    result = [(SHEET_OVERVIEW, _overview(project), None,
               layout(SHEET_OVERVIEW)["first"])]
    for name, filename in ((SHEET_REVERBERATION, sm.REVERBERATION_FILE),
                           (SHEET_CLARITY, sm.CLARITY_FILE),
                           (SHEET_LEVEL, sm.LEVEL_FILE),
                           (SHEET_STI, sm.STI_FILE),
                           (SHEET_ROOM, pj.RESULT_FILES["room"])):
        rows = _summary_table(project, filename, layout(name)["text"])
        if rows is not None:
            result.append((name, rows, layout(name)["chart"],
                           layout(name)["first"]))
        elif verbose:
            print(f"[Excel] {filename} が無いので『{name}』は飛ばします")

    # 条件を横に並べた比較（一括計算したときだけできる。条件名は頭に付かない）
    room = project.room_label
    comparison = _read_rows(os.path.join(
        sm.results_root(project),
        f"{room}_{sm.CONDITION_FILE}" if room else sm.CONDITION_FILE))
    if comparison is not None:
        name = SHEET_COMPARISON
        result.append((name, _numeric(comparison, layout(name)["text"]),
                       layout(name)["chart"], layout(name)["first"]))

    # 測定点の一覧（受音点に依らないので条件名は付かない）
    points = _read_rows(_shared_result(project, pj.RESULT_FILES["points"]))
    if points is not None:
        name = SHEET_POINTS
        result.append((name, _numeric(points, layout(name)["text"]), None,
                       layout(name)["first"]))
    elif verbose:
        print(f"[Excel] {pj.RESULT_FILES['points']} が無いので"
              f"『{SHEET_POINTS}』は飛ばします")

    condition = _condition_rows(project)
    if condition is not None:
        name = SHEET_CONDITION
        result.append((name, _numeric(condition, layout(name)["text"]), None,
                       layout(name)["first"]))
    return result


def _shared_result(project, filename):
    """`結果/` 直下にある**受音点に依らない**結果のパス（頭は対象室名だけ）。

    測定点の一覧は条件（吸音材）にも依らないので条件名が付かない
    （`pj.ROOM_SCOPED_RESULTS`）。頭なしの昔のファイルも探す。
    """
    folder = project.path(pj.RESULT_DIR)
    room = project.room_label
    names = ([f"{room}_{filename}"] if room else []) + [filename]
    for name in names:
        candidate = os.path.join(folder, name)
        if os.path.exists(candidate):
            return candidate
    return os.path.join(folder, names[0])


def _run_info(project):
    """`結果/<室>_計算情報.csv`（PC と所要時間）を読んで行のリストにする。"""
    import run_project

    for name in project.name_candidates(run_project.RUN_INFO_FILE):
        rows = _read_rows(os.path.join(project.path(pj.RESULT_DIR), name))
        if rows is None:
            continue
        return [[row[0], _as_number(row[1]) if len(row) > 1 else ""]
                for row in rows[1:]]
    return []


def _condition_rows(project):
    """使った条件（レイヤー名 → 材料番号）を**記録として**並べる。

    条件表そのものは xlsx（`条件表.xlsx`）だが、結果一式にも
    「どの条件で計算したか」を残しておく。番号だけでは読めないので、
    材料名は吸音率シート（または吸音率 CSV）から引いて**値として**入れる
    （式は入れない。結果ファイルは読むためのものなので）。
    """
    import condition_table as ct
    import run_project

    path_ = ct.path(project)
    if not os.path.exists(path_):
        return None
    sheet = project.condition_sheet or ct.sheet_of(project)
    assignment, records = ct.read(path_, sheet)
    if not records:
        return None
    try:
        library = run_project._library_for(project)
    except Exception:
        library = None
    rows = [["区分", "レイヤー名", "材料番号", "材料名", "安全率", "面数", "面積_m2"]]
    for section, layer, key, count, area, factor in records:
        rows.append([section, layer, key, ct.material_name(key, library),
                     factor, count, area])
    return rows


# ------------------------------------------------------------------------------
# 書き出す
# ------------------------------------------------------------------------------

def write(project, template=None, verbose=True):
    """結果一式の xlsx を書き出す。書いたパスを返す。

    `template` に雛形を渡すと**その体裁のまま**同じ名前のシートへ値を書く。
    """
    try:
        from openpyxl import Workbook, load_workbook
    except ImportError:
        raise ImportError("Excel 出力には openpyxl が要ります。"
                          "`pip install -r requirements.txt` を実行してください")

    blocks = sheets(project, verbose=verbose)
    source = template_path(project, template)
    if source:
        book = load_workbook(source)
        if verbose:
            print(f"[Excel] 雛形を使います: {source}")
    else:
        book = Workbook()
        book.remove(book.active)

    for name, rows, chart, skip in blocks:
        sheet = book[name] if name in book.sheetnames else book.create_sheet(name)
        _fill(sheet, rows)
        if source is None:
            _decorate(sheet, rows, skip)
            if chart and len(rows) > 1:
                _add_chart(sheet, name, rows, chart, skip)

    out = path(project)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    book.save(out)
    # 条件名の付け方が変わったときに昔の名前が並ばないようにする（2026-09-06）
    project.drop_old_names(os.path.dirname(out), WORKBOOK_FILE)
    if verbose:
        print(f"[Excel] 結果一式（{len(blocks)} シート）: {out}")
    return out


def write_ray_comparison(csv_path):
    """音線法の条件比較を数値セルとグラフ付きの Excel にする。"""
    from openpyxl import Workbook

    rows = _numeric(_read_rows(csv_path), 2)
    book = Workbook()
    sheet = book.active
    sheet.title = SHEET_COMPARISON
    _fill(sheet, rows)
    _decorate(sheet, rows, 3)
    _add_chart(sheet, sheet.title, rows, "line", 3)
    book.save(os.path.splitext(csv_path)[0] + ".xlsx")


def _fill(sheet, rows):
    """A1 から値を書く。**雛形のセル参照がずれないよう位置は固定。**"""
    for i, row in enumerate(rows, start=1):
        for j, value in enumerate(row, start=1):
            sheet.cell(row=i, column=j, value=value)


def _decorate(sheet, rows, skip):
    """見出しを太字にし、列幅とウィンドウ枠を整える（雛形が無いときだけ）。"""
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter

    fill = PatternFill("solid", fgColor=HEADER_FILL)
    for cell in sheet[1]:
        cell.font = Font(bold=True, size=TITLE_FONT_SIZE)
        cell.fill = fill
        cell.alignment = Alignment(horizontal="center")

    widths = {}
    for row in rows:
        for j, value in enumerate(row, start=1):
            text = "" if value is None else str(value)
            widths[j] = max(widths.get(j, 8), min(len(text) + 2, 42))
    for j, width in widths.items():
        sheet.column_dimensions[get_column_letter(j)].width = width
    # 見出しと左側の項目名を固定して、右へスクロールしても読めるようにする
    sheet.freeze_panes = sheet.cell(row=2, column=skip + 1)

    # 整数（面数など）に "0.000" を付けると読みにくいので分ける
    for row in sheet.iter_rows(min_row=2):
        for cell in row:
            if isinstance(cell.value, bool) or not isinstance(cell.value,
                                                              (int, float)):
                continue
            cell.number_format = "General" if float(cell.value).is_integer()                 else "0.000"


def _add_chart(sheet, name, rows, kind, skip):
    """行を系列、周波数を横軸にしたグラフを右側に置く。

    表と同じ向き（**周波数は横**）なので `from_rows=True` でそのまま系列になる。
    """
    from openpyxl.chart import BarChart, LineChart, Reference
    from openpyxl.utils import get_column_letter

    columns = len(rows[0])
    if columns <= skip + 1:
        return
    chart = LineChart() if kind == "line" else BarChart()
    chart.title = name
    chart.y_axis.title = name
    chart.x_axis.title = "周波数 [Hz]"
    chart.height, chart.width = 9.0, 20.0

    data = Reference(sheet, min_col=skip + 1, max_col=columns,
                     min_row=2, max_row=len(rows))
    categories = Reference(sheet, min_col=skip + 1, max_col=columns,
                           min_row=1, max_row=1)
    chart.add_data(data, from_rows=True, titles_from_data=False)
    chart.set_categories(categories)

    # ★**周波数の欄が空の行はグラフに載せない**（2026-09-20）。
    #   `室の諸元`（容積・総表面積・平均自由行程）のように**周波数に依らない行**は
    #   3 列目だけを埋めるので、そのまま足すと**中身の無い系列が凡例に並ぶ**。
    #   表には残す（読むためのもの）が、グラフは周波数の曲線を見る場所なので外す
    def _has_values(row):
        return any(str(v).strip() not in ("", "None") for v in row[skip:])

    drawn = [row for row in rows[1:] if _has_values(row)]
    if len(drawn) != len(rows) - 1:
        try:
            chart.series = [series for series, row
                            in zip(chart.series, rows[1:]) if _has_values(row)]
        except Exception as error:      # 外せなくてもグラフ自体は出る
            print(f"[Excel] 空の系列を外せませんでした: "
                  f"{type(error).__name__}: {error}")
            drawn = rows[1:]

    # 系列名は「受音点＋項目」を並べたもの（表の左側の列をつなげる）
    for series, row in zip(chart.series, drawn):
        label = " ".join(str(v) for v in row[:skip] if v)
        series.tx = None
        try:
            from openpyxl.chart.series import SeriesLabel
            from openpyxl.chart.data_source import StrRef
            series.tx = SeriesLabel(v=label)
        except Exception:      # 系列名が付かなくてもグラフ自体は出る
            pass
    sheet.add_chart(chart, f"{get_column_letter(columns + 2)}2")
    return chart


def main():
    import argparse

    p = argparse.ArgumentParser(
        description="結果一式を 1 つの Excel ファイルにまとめる（計算はやり直さない）")
    p.add_argument("folder", help="プロジェクトフォルダ")
    p.add_argument("--template", help="雛形の xlsx（体裁とグラフを残したまま値を入れる）")
    a = p.parse_args()

    project = pj.Project.load(a.folder)
    print(write(project, template=a.template))


if __name__ == "__main__":
    main()
