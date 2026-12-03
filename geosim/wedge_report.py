"""吸音楔の帳票描画と PDF・PNG・Excel・CSV 出力（Qt 非依存）。"""

from dataclasses import dataclass
from datetime import date
from functools import lru_cache
from pathlib import Path
import re

import numpy as np
from matplotlib import font_manager, rc_context
from matplotlib.backends.backend_agg import RendererAgg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.ticker import FixedLocator, FormatStrFormatter, NullFormatter

import absorption as ab
from table import write_frequency_table
import wedge_absorber as wa
from wedge_project import BAND, CONTINUOUS, METRICS, ridge_count
import wedge_room_report as room_report


A4_DETAIL = (210, 297)
A4_COMPARISON = (297, 210)
MAX_SERIES = 10
VARIABLES = ("{日付}", "{ページ}", "{総ページ}", "{ページ名}", "{条件名}", "{条件数}", "{プロジェクト}")


@dataclass(frozen=True)
class ReportPage:
    kind: str
    title: str
    keys: tuple[str | int, ...]

    @property
    def size_mm(self):
        return A4_COMPARISON if self.kind in ("comparison", "room_graph") else A4_DETAIL


def comparison_groups(project):
    checked = [c.key for c in project.conditions if c.compare]
    if not project.doc.comparison_groups:
        return [checked[i:i + MAX_SERIES] for i in range(0, len(checked), MAX_SERIES)]
    active = set(checked)
    return [[key for key in group if key in active] for group in project.doc.comparison_groups]


def report_pages(project, room_result=None, *, wedge=True):
    pages = []
    if wedge and project.doc.detail:
        pages.extend(ReportPage("detail", c.name, (c.key,)) for c in project.conditions)
    if wedge and project.doc.comparison:
        pages.extend(ReportPage("comparison", f"条件比較 {i}", tuple(keys))
                     for i, keys in enumerate(comparison_groups(project), 1) if keys)
    return pages + (room_report.room_pages(room_result) if project.doc.inverse_square else [])


def expand_variables(text, page, project, index, total):
    names = {c.key: c.name for c in project.conditions}
    condition_names = [names[key] for key in page.keys if key in names]
    replacements = dict(zip(VARIABLES, (
        project.doc.date or date.today().strftime("%Y/%m/%d"), str(index + 1), str(total),
        page.title, "、".join(condition_names), str(len(condition_names)),
        project.doc.project_name,
    )))
    return re.sub("|".join(map(re.escape, VARIABLES)), lambda m: replacements[m.group()], text)


# TubeAnalyzer の common/mpl_style.py の use_report_font と同じ優先順。
_JAPANESE_FONTS = ("BIZ UDGothic", "Meiryo", "Yu Gothic", "IPAGothic", "Noto Sans CJK JP", "Noto Sans JP")
_JAPANESE = re.compile(r"[\u3000-\u30ff\u3400-\u9fff\uf900-\ufaff\uff00-\uffef]")
_LATIN_RUN = re.compile(r"[A-Za-z0-9²³]+(?:[./:_+\-][A-Za-z0-9²³]+)*")


@lru_cache(maxsize=1)
def report_families():
    available = {f.name for f in font_manager.fontManager.ttflist}
    japanese = next((name for name in _JAPANESE_FONTS if name in available), "DejaVu Sans")
    latin = "Times New Roman" if "Times New Roman" in available else "DejaVu Serif"
    return latin, japanese


def report_style():
    latin, japanese = report_families()
    return {"font.family": [latin, japanese], "axes.unicode_minus": False,
            "mathtext.fontset": "custom", "mathtext.rm": latin,
            "mathtext.it": f"{latin}:italic", "mathtext.bf": f"{latin}:bold",
            "pdf.fonttype": 42}


def _fix_mixed_fonts(fig):
    # TubeAnalyzer と同様、PDF バックエンドでの和文・英数字切替の位置ずれを避ける。
    latin, japanese = report_families()
    for ax in fig.axes:
        ax.get_xticklabels()
        ax.get_yticklabels()
    for artist in fig.findobj(Text):
        value = artist.get_text()
        if not value:
            continue
        if not _JAPANESE.search(value):
            artist.set_fontfamily([latin, japanese])
            artist.set_parse_math(False)
            continue
        artist.set_fontfamily(japanese)
        if "$" in value:
            artist.set_parse_math(False)
            continue
        command = "mathbf" if artist.get_fontweight() in ("bold", 700) else "mathrm"

        def wrap(match):
            run = match.group().replace("_", r"\_").replace("-", r"\text{-}")
            return "$\\" + command + "{" + run + "}$"

        artist.set_text(_LATIN_RUN.sub(wrap, value))


def _prepare(fig, size):
    fig.clear()
    fig.set_facecolor("white")
    fig.set_size_inches(*(mm / 25.4 for mm in size), forward=False)


def _page_text(fig, doc, expand):
    alignment = ((.045, "left"), (.5, "center"), (.955, "right"))
    for part, y, size in (("header", .975, doc.header_font), ("footer", .03, doc.footer_font)):
        for field, (x, align) in zip(("left", "center", "right"), alignment):
            value = expand(getattr(doc, f"{part}_{field}"))
            if value:
                fig.text(x, y, value, ha=align, va="center", fontsize=size,
                         color="black")


def _cutoff(result):
    return f"{result.cutoff:.1f}" if result.cutoff is not None else "未到達"


def _hz(frequency):
    return f"{frequency:.4g}"


def _table(ax, headers, values, fontsize, widths):
    ax.set_axis_off()
    table = ax.table(cellText=values, colLabels=headers, cellLoc="center",
                     bbox=(0, 0, 1, 1), colWidths=widths)
    table.auto_set_font_size(False)
    for (row, column), cell in table.get_celld().items():
        cell.set_facecolor("white")
        cell.set_edgecolor("#3a3a3a")
        cell.set_linewidth(.4)
        cell.set_fontsize(fontsize)
        if row and column == 0:
            cell.set_text_props(ha="left")
            cell.PAD = .04
    return table


def _selected_columns(count, limit):
    # 連続周波数の全点は Excel・CSV に出す。A4 上では判読できる列数に収める。
    return np.unique(np.linspace(0, count - 1, min(count, limit), dtype=int))


def _frequency_table(fig, box, pairs, metric, doc, cols, *, comparison):
    first = pairs[0][1]
    values = [[c.name] + [f"{r.rows[metric][i]:.{doc.decimals}f}" for i in cols] + [_cutoff(r)]
              for c, r in pairs]
    names_width = .22 if comparison else .23
    cutoff_width = .067 if comparison else .09
    width = (1 - names_width - cutoff_width) / len(cols)
    font = min(doc.font_size, (9 if comparison else 8.5) * 15 / max(15, len(cols)))
    table = _table(fig.add_axes(box),
                   ["条件"] + [_hz(first.frequencies[i]) for i in cols] + ["fc [Hz]"],
                   values, font, [names_width] + [width] * len(cols) + [cutoff_width])
    renderer = RendererAgg(1, 1, fig.dpi)
    available = box[2] * fig.bbox.width * names_width * .90
    for row in range(1, len(values) + 1):
        text = table[row, 0].get_text()
        text.set_parse_math(False)
        measured = text.get_window_extent(renderer).width
        if measured > available:
            text.set_fontsize(font * available / measured)


def draw_result_plot(ax, pairs, metric, mode, *, detail=False, line_width=1., marker_size=5.,
                     fontsize=9.):
    """帳票と計算画面で同じ系列色・軸を使う。帯域平均は帯域の値を結ぶ。"""
    if not pairs:
        return
    first = pairs[0][1]
    ax.set_xscale("log")
    low, high = first.curve_frequencies[[0, -1]]
    margin = 1.10 if low == high else 1.025
    ax.set_xlim(low / margin, high * margin)
    nominal = [hz for hz in ab.THIRD_OCTAVE_NOMINAL if low <= hz <= high]
    if low == high or not nominal:
        nominal = [low] if low == high else list(np.geomspace(low, high, 4))
    label_step = max(1, (len(nominal) + 13) // 14)
    major = nominal[::label_step]
    # 1/3 オクターブの間を細かく分割して、九大検討書と同じく対数の補助目盛を入れる。
    minor = wa.frequency_grid(low, high, divisions=24)
    ax.xaxis.set_major_locator(FixedLocator(major))
    ax.set_xticklabels([_hz(f) for f in major])
    ax.xaxis.set_minor_locator(FixedLocator(minor))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.grid(axis="x", which="minor", color="#c6c6c6", linewidth=.28)
    ax.grid(which="major", color="#737373", linewidth=.45)
    ax.set_axisbelow(True)
    if metric in ("|R|", "吸音率"):
        ax.set_ylim(0, 1)
        ax.set_yticks(np.linspace(0, 1, 11))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    if metric == "|R|":
        ax.axhline(.1, color="#454545", linewidth=.8, linestyle="--")
    ax.set_xlabel("周波数 [Hz]", fontsize=fontsize)
    ax.set_ylabel(METRICS[metric], fontsize=fontsize)
    ax.tick_params(labelsize=fontsize)
    for condition, result in pairs:
        if mode == BAND or (not detail and mode != CONTINUOUS):
            x, y = result.frequencies, result.rows[metric]
            indices = slice(None)
        else:
            x, y = result.curve_frequencies, result.curve_rows[metric]
            indices = _selected_columns(len(x), 14).tolist()
        ax.plot(x, y, color=condition.color, marker=condition.marker,
                markevery=indices, markersize=marker_size if not detail or len(x) == 1 else 0,
                linewidth=line_width, label=condition.name)


def _specifications(args, condition):
    mm = lambda key: f"{args[key] * 1000:g} mm"
    taper, cut = args["taper_length"], args["cut_length"]
    face = args["width"] * wa._taper_fraction(taper, cut, 0) if taper else args["width"]
    thermal = "等温"
    if args["thermal"] == "relaxation":
        ft = args["relaxation_frequency"]
        if ft is None:
            ft = wa.relaxation_frequency_from_flow(args["flow_resistance"], args["temperature"])
            thermal = f"熱緩和（自動） f_T = {ft:.5g} Hz"
        else:
            thermal = f"熱緩和（手入力） f_T = {ft:.5g} Hz"
    return [
        ("流れ抵抗", f"{args['flow_resistance']:g} Pa·s/m²", "流れ抵抗比 r_y/r_x", f"{args['ry_ratio']:g}"),
        ("体積弾性率", thermal, "温度", f"{args['temperature']:g} ℃"),
        ("残存テーパ T", mm("taper_length"), "ベース B", mm("base_length")),
        ("切り落とし", mm("cut_length"), "空気層", mm("air_length")),
        ("カット面の幅", f"{face * 1000:g} mm" if taper else "―", "山 1 つの幅 W", mm("width")),
        ("ブロック幅", f"{float(condition.width):g} mm", "山数", str(ridge_count(condition))),
        ("段数／モード数", f"{args['segments']}／{args['modes']}", "位相の基準面", mm("reference_plane")),
    ]


def draw_detail_page(fig, project, condition, result, expand=None):
    """A4 縦。1 条件の形状・仕様・反射率を 1 ページにまとめる。"""
    doc = project.doc
    if expand is None:
        page = ReportPage("detail", condition.name, (condition.key,))
        expand = lambda value: expand_variables(value, page, project, 0, 1)
    with rc_context(report_style()):
        _prepare(fig, A4_DETAIL)
        _page_text(fig, doc, expand)
        if doc.recipient.strip():
            recipient = doc.recipient.strip()
            if not recipient.endswith("御中"):
                recipient += " 御中"
            fig.text(.065, .945, expand(recipient), fontsize=doc.font_size)
        if doc.project_name:
            fig.text(.935, .945, doc.project_name, ha="right", fontsize=doc.font_size)
        title = fig.text(.5, .91, expand(doc.title), ha="center", fontsize=doc.title_font, weight="bold")
        if title.get_text().strip():
            extent = title.get_window_extent(RendererAgg(1, 1, fig.dpi))
            (x0, y), (x1, _) = fig.transFigure.inverted().transform(extent.get_points())
            fig.add_artist(Line2D([x0, x1], [y-.002, y-.002], transform=fig.transFigure,
                                  color="black", linewidth=.65))
        # 並びは上から 表-1 計算条件 → 表-2 結果 → 図-1 グラフ → 図-2 形状（12-03 ユーザー指示）。
        fig.text(.5, .862, "表-1  計算条件", ha="center", fontsize=doc.font_size)
        table = fig.add_axes((.08, .735, .84, .117))
        table.axis("off")
        specs = table.table(cellText=_specifications(result.args, condition), cellLoc="left",
                            colWidths=(.21, .34, .23, .22), bbox=(0, 0, 1, 1))
        specs.auto_set_font_size(False)
        for (_, col), cell in specs.get_celld().items():
            cell.set_fontsize(min(doc.font_size, 9))
            cell.set_linewidth(.45)
            cell.set_facecolor("#f4f4f4" if col % 2 == 0 else "white")
        # 横の周波数列を保ち、広い帯域でも縦帳票では複数段に分けて掲載する。
        cols = _selected_columns(len(result.frequencies), 66)
        blocks = np.array_split(cols, (len(cols) + 21) // 22)
        fig.text(.5, .712, f"表-2  計算結果　{project.frequency.frequency_mode}  |R|（周波数 [Hz]）",
                 ha="center", fontsize=doc.font_size)
        for i, columns in enumerate(blocks):
            _frequency_table(fig, (.08, .662 - .043 * i, .84, .038), [(condition, result)],
                             "|R|", doc, columns, comparison=False)
        table_bottom = .662 - .043 * (len(blocks) - 1)
        if len(cols) < len(result.frequencies):
            fig.text(.08, table_bottom - .014, "表は代表点。全周波数の値は Excel・CSV に出力できます。",
                     fontsize=6)
        plot = fig.add_axes((.16, .415, .73, table_bottom - .045 - .415))
        draw_result_plot(plot, [(condition, result)], "|R|", project.frequency.frequency_mode,
                         detail=True, line_width=doc.line_width, marker_size=doc.marker_size,
                         fontsize=doc.font_size)
        fig.text(.5, .360, "図-1  音圧反射率グラフ", ha="center", fontsize=doc.font_size)
        ax = fig.add_axes((.08, .094, .84, .247))
        wa.draw_wedge_shape(ax, **result.args, ridges=ridge_count(condition), show_notes=False)
        ax.set_title("")
        fig.text(.5, .070, "図-2  吸音材形状", ha="center", fontsize=doc.font_size)
        _fix_mixed_fonts(fig)


def draw_comparison_page(fig, project, pairs, expand=None):
    """A4 横。TubeAnalyzer と同じ系列順で比較する。"""
    if not 1 <= len(pairs) <= MAX_SERIES:
        raise ValueError("比較帳票の条件は 1 ページにつき 1〜10 条件にしてください")
    doc = project.doc
    metric = doc.comparison_metric
    if expand is None:
        page = ReportPage("comparison", "条件比較 1", tuple(c.key for c, _ in pairs))
        expand = lambda value: expand_variables(value, page, project, 0, 1)
    with rc_context(report_style()):
        _prepare(fig, A4_COMPARISON)
        _page_text(fig, doc, expand)
        fig.text(.5, .928, expand(doc.title), ha="center", fontsize=doc.title_font, weight="bold")
        fig.text(.045, .892, f"{METRICS[metric]}  ／  {project.frequency.frequency_mode} [Hz]",
                 fontsize=doc.font_size)
        height = .022 * (1 + max(4, len(pairs)))
        bottom = .874 - height
        count = len(pairs[0][1].frequencies)
        cols = _selected_columns(count, 34)
        _frequency_table(fig, (.045, bottom, .91, height), pairs, metric, doc, cols, comparison=True)
        if len(cols) < count:
            fig.text(.045, bottom - .021, "表は代表点。全周波数の値は Excel・CSV に出力できます。",
                     fontsize=7)
        plot = fig.add_axes((.135, .202, .75, bottom - .245))
        draw_result_plot(plot, pairs, metric, project.frequency.frequency_mode,
                         line_width=doc.line_width, marker_size=doc.marker_size, fontsize=doc.font_size)
        handles, labels = plot.get_legend_handles_labels()
        columns = min(4, len(labels))
        # matplotlib の列優先を行優先に並べ替える。
        order = [i for column in range(columns) for i in range(column, len(labels), columns)]
        labels = [name if len(name) <= 22 else name[:21] + "…" for name in labels]
        fig.legend([handles[i] for i in order], [labels[i] for i in order], loc="lower center",
                   bbox_to_anchor=(.5, .065), ncols=columns, frameon=True, fancybox=False,
                   framealpha=1, edgecolor="#444", fontsize=min(9, doc.font_size))
        _fix_mixed_fonts(fig)


def draw_page(fig, project, results, pages, index, room_result=None):
    page = pages[index]
    expand = lambda value: expand_variables(value, page, project, index, len(pages))
    if page.kind in ("room", "room_graph"):
        room_report.draw_page(fig, project, page, room_result, expand)
        return
    by_key = {condition.key: condition for condition in project.conditions}
    pairs = [(by_key[key], results[key]) for key in page.keys]
    if page.kind == "detail":
        draw_detail_page(fig, project, *pairs[0], expand=expand)
    else:
        draw_comparison_page(fig, project, pairs, expand=expand)


def save_report(path, project, results, pages, *, pdf=True, png=False, room_result=None):
    """path は拡張子なしの出力先。PDF は全ページ、PNG はページごと。"""
    if not pages:
        raise ValueError("出力する帳票ページを選んでください")
    path = Path(path)
    saved = []
    if pdf:
        target = path.parent / f"{path.name}.pdf"
        with rc_context(report_style()), PdfPages(target) as document:
            for index in range(len(pages)):
                fig = Figure()
                draw_page(fig, project, results, pages, index, room_result)
                document.savefig(fig)
        saved.append(target)
    if png:
        for index in range(len(pages)):
            target = path.parent / f"{path.name}_{index + 1:02d}.png"
            fig = Figure()
            draw_page(fig, project, results, pages, index, room_result)
            with rc_context(report_style()):
                fig.savefig(target, dpi=180)
            saved.append(target)
    return saved


def export_excel(path, project, results):
    from openpyxl import Workbook
    from openpyxl.styles import Font

    book = Workbook()
    conditions = book.active
    conditions.title = "条件"
    option_fields = ("dimensions", "tip_mode", "auto_thermal")
    conditions.append(["条件", "周波数の方式", "流れ抵抗 [Pa·s/m²]", "r_y/r_x", "体積弾性率",
                       "f_T [Hz]", "温度 [℃]", "残存 T [mm]", "ベース B [mm]", "切り落とし [mm]",
                       "空気層 [mm]", "カット面の幅 [mm]", "ブロック幅 [mm]", "山数", "山 1 つの幅 W [mm]", "段数", "モード数",
                       "基準面 [mm]", "寸法の入れ方", "先端の入れ方", "熱緩和の自動見積り"])
    for c in project.conditions:
        a = results[c.key].args
        taper, cut = a["taper_length"], a["cut_length"]
        ft = a["relaxation_frequency"]
        if a["thermal"] == "relaxation" and ft is None:
            ft = wa.relaxation_frequency_from_flow(a["flow_resistance"], a["temperature"])
        numeric = [a[k] * 1000 for k in ("taper_length", "base_length", "cut_length", "air_length")]
        face = a["width"] * 1000 * wa._taper_fraction(taper, cut, 0) if taper else None
        conditions.append([c.name, project.frequency.frequency_mode, a["flow_resistance"],
                           a["ry_ratio"], c.thermal, ft, a["temperature"], *numeric, face,
                           float(c.width), ridge_count(c), a["width"] * 1000,
                           a["segments"], a["modes"], a["reference_plane"] * 1000,
                           *(getattr(c, key) for key in option_fields)])
    first = results[project.conditions[0].key]
    for metric in first.rows:
        sheet = book.create_sheet({"|R|": "音圧反射率", "吸音率": "吸音率", "位相_rad": "位相_rad"}[metric])
        sheet.append(["条件", "fc [Hz]", *map(float, first.frequencies)])
        for c in project.conditions:
            r = results[c.key]
            sheet.append([c.name, r.cutoff, *map(float, r.rows[metric])])
        sheet.freeze_panes = "C2"
        for row in sheet.iter_rows(min_row=2, min_col=3):
            for cell in row:
                cell.number_format = "0" + ("." + "0" * project.doc.decimals if project.doc.decimals else "")
    for sheet in book:
        sheet.freeze_panes = sheet.freeze_panes or "B2"
        sheet.column_dimensions["A"].width = 24
        sheet.column_dimensions["B"].width = 20 if sheet == conditions else 12
        for cell in sheet[1]:
            cell.font = Font(bold=True)
        for row in sheet.iter_rows(min_row=2, max_col=1):
            # 条件名が = で始まっても文字として記録する。
            row[0].data_type = "s"
    book.save(path)
    return Path(path)


def export_csv(path, project, results):
    frequencies = results[project.conditions[0].key].frequencies
    rows = [(f"{c.name}／{METRICS[metric]}", values)
            for c in project.conditions for metric, values in results[c.key].rows.items()]
    return Path(write_frequency_table(path, frequencies, rows, label="条件／指標", frequency_fmt=".15g"))



def export_comparison(path, project, results, pages, *, excel):
    """指定した比較ページと縦軸の全周波数を、表データとして出力する。"""
    import csv

    names = {c.key: c.name for c in project.conditions}
    metric = project.doc.comparison_metric
    first = results[pages[0].keys[0]]
    rows = [["比較ページ", "条件", "指標", "fc [Hz]", *map(float, first.frequencies)]]
    rows.extend([page.title, names[key], METRICS[metric], results[key].cutoff,
                 *map(float, results[key].rows[metric])]
                for page in pages for key in page.keys)
    if excel:
        from openpyxl import Workbook
        from openpyxl.styles import Font

        book = Workbook()
        sheet = book.active
        sheet.title = "条件比較"
        for row in rows:
            sheet.append(row)
        for row in sheet.iter_rows(min_row=2):
            for cell in row[:3]:
                cell.data_type = "s"
            for cell in row[4:]:
                cell.number_format = "0" + ("." + "0"*project.doc.decimals if project.doc.decimals else "")
        for cell in sheet[1]:
            cell.font = Font(bold=True)
        sheet.freeze_panes = "E2"
        sheet.column_dimensions["A"].width = 15
        sheet.column_dimensions["B"].width = 26
        sheet.column_dimensions["C"].width = 18
        book.save(path)
    else:
        with open(path, "w", encoding="utf-8-sig", newline="") as handle:
            csv.writer(handle).writerows(rows)
