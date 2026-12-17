"""逆二乗の帳票と、帯域を横に並べた CSV・Excel。"""

import csv

import numpy as np

import wedge_project as model
from wedge_room import notes, TRACE_NAMES
from wedge_room_draw import BANDS_PER_PAGE, deviation_legend, draw_deviation_grid, draw_room
from wedge_absorber import BAND_SAMPLE_COUNT


EVALUATION_HEADERS = ("実評価範囲 [m]", "点数", "到達状況")


def room_pages(result):
    from wedge_report import ReportPage

    if result is None:
        return []
    pages = [ReportPage("room", "逆二乗　計算条件・結果", ())]
    starts = range(0, len(result.frequencies), BANDS_PER_PAGE)
    for index, trace in enumerate(result.geometry.traces):
        name = TRACE_NAMES[trace.index].replace("垂直（真上）方向", "真上方向")
        for part, start in enumerate(starts, 1):
            suffix = f"（{part}/{len(starts)}）" if len(starts) > 1 else ""
            pages.append(ReportPage("room_graph", f"{name} シミュレーション結果{suffix}",
                                    (index, start)))
    return pages


def _mm(values):
    return " × ".join(f"{v*1000:g}" for v in values)


def _reflection_row(geometry):
    names = ("X低", "X高", "Y低", "Y高", "床", "天井")
    values = "、".join(f"{name} {d*1000:.10g}" for name, d in zip(names, geometry.offsets))
    return "反射面", f"{geometry.reflection_plane}（d = {values} mm）"


def specifications(result):
    g, r = result.geometry, result.settings
    rows = [
        ("室の種類", r.room_kind),
        ("躯体内寸 X×Y×Z [mm]", _mm(g.shell)),
        ("楔先端間 X×Y×Z [mm]", _mm(g.size)),
        ("楔先端の低い角 X・Y・Z [mm]", _mm(g.lower)),
        ("音源 X・Y・Z [mm]", f"{r.source_mode}　{_mm(g.source)}"),
        ("反射次数・足し方", f"{r.reflection_order} 次・{r.summation}"),
        ("基準・周波数", f"{r.reference}・{r.room_frequency} {result.frequencies[0]:g}〜{result.frequencies[-1]:g} Hz"),
        ("温度・湿度・空気吸収", f"{r.room_temperature} ℃・{r.humidity} %・{'あり' if r.air_absorption else 'なし'}"),
        ("音速 [m/s]", f"{result.sound_speed:.3f}"),
        _reflection_row(g),
        ("測定／成立範囲 [m]", f"{r.measurement_range}／{r.evaluation_range}（始点・刻み 0.1 m）"),
    ]
    for name, face in zip(model.FACE_NAMES, g.faces):
        if face is None:
            rows.append((name, "剛（R＝1）"))
        else:
            rows.append((name, f"{face.condition.name}　奥行き {face.depth*1000:g} mm、"
                               f"幅 {face.block*1000:g} mm、{face.ridges} 山"))
    return rows


def tables(result):
    bands = result.frequencies
    deviations = [["測線", "距離_m", "X_mm", "Y_mm", "Z_mm", "成立範囲内", *(f"dL_{f:g}Hz" for f in bands)]]
    summary = [["測線", "区分", *EVALUATION_HEADERS, *(f"dL_{f:g}Hz" for f in bands)]]
    settings = [["項目", "値"], *specifications(result)]
    r = result.settings
    settings.extend([["周波数の入力下限 [Hz]", float(r.room_f_min)],
                     ["周波数の入力上限 [Hz]", float(r.room_f_max)],
                     ["帯域内の計算点数", BAND_SAMPLE_COUNT if r.room_frequency == model.BAND else 1]])
    for i, note in enumerate(notes(r), 1):
        settings.append([f"注記 {i}", note])
    for trace, delta, maximum in zip(result.geometry.traces, result.deviations, result.maximum):
        deviations.extend([trace.name, round(float(r), 10), *map(float, point*1000), bool(ok), *map(float, row)]
                          for r, point, ok, row in zip(trace.distances, trace.points, trace.evaluate, delta))
        evaluation = trace.evaluation_summary(r.evaluation_range)
        summary.extend(([trace.name, "最大 |ΔL| [dB]", *evaluation, *map(float, maximum)],
                        [trace.name, "許容 [dB]", *evaluation, *map(float, result.tolerance)],
                        [trace.name, "参考評価", *evaluation,
                         *["超過" if v > t else "許容内" for v, t in zip(maximum, result.tolerance)]]))
        settings.append([f"{trace.name}の計算範囲 [m]",
                         f"{trace.distances[0]:g}〜{trace.distances[-1]:g}"])
        if trace.warning:
            settings.append([f"{trace.name}の範囲調整", trace.warning])
    for face_name, face, d in zip(model.FACE_NAMES, result.geometry.faces, result.geometry.offsets):
        settings.append([f"{face_name}　反射面の距離 d [mm]", float(d*1000)])
        if face:
            for label, key, scale in (("残存テーパ [mm]", "taper_length", 1000),
                                      ("ベース [mm]", "base_length", 1000),
                                      ("空気層 [mm]", "air_length", 1000),
                                      ("切り落とし [mm]", "cut_length", 1000),
                                      ("山幅 [mm]", "width", 1000),
                                      ("流れ抵抗", "flow_resistance", 1),
                                      ("流れ抵抗比", "ry_ratio", 1),
                                      ("モード数", "modes", 1), ("段数", "segments", 1),
                                      ("楔の温度 [℃]", "temperature", 1)):
                settings.append([f"{face_name}　{label}", face.args[key]*scale])
            settings.append([f"{face_name}　体積弾性率", face.condition.thermal])
            if face.condition.thermal == model.RELAXATION:
                settings.append([f"{face_name}　熱緩和 f_T [Hz]",
                                 face.args["relaxation_frequency"] if face.args["relaxation_frequency"] is not None
                                 else "流れ抵抗から見積もり"])
    return {"距離別偏差": deviations, "最大偏差と許容": summary, "計算条件": settings}


def export_csv(path, result):
    with open(path, "w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle)
        for name, rows in tables(result).items():
            writer.writerow([name])
            writer.writerows(rows)
            writer.writerow([])


def export_excel(path, result, decimals=3):
    from openpyxl import Workbook
    from openpyxl.styles import Font, PatternFill
    from openpyxl.utils import get_column_letter

    book = Workbook()
    book.remove(book.active)
    for name, rows in tables(result).items():
        sheet = book.create_sheet(name)
        for row in rows:
            sheet.append(row)
            for cell in sheet[sheet.max_row]:
                if isinstance(cell.value, str):
                    cell.data_type = "s"
                elif type(cell.value) is float:
                    cell.number_format = "0" + ("." + "0"*decimals if decimals else "")
        for cell in sheet[1]:
            cell.font = Font(bold=True, color="FFFFFF")
            cell.fill = PatternFill("solid", fgColor="2C5A85")
        if name == "最大偏差と許容":
            excess = PatternFill("solid", fgColor="F8DDD7")
            band_start = len(EVALUATION_HEADERS) + 2
            for row in sheet.iter_rows(min_row=4):
                if row[1].value == "参考評価":
                    for cell in row[band_start:]:
                        if cell.value == "超過":
                            cell.fill = excess
                            sheet.cell(cell.row-2, cell.column).fill = excess
        sheet.freeze_panes = {"距離別偏差": "G2", "最大偏差と許容": "F2", "計算条件": "B2"}[name]
        widths = {"距離別偏差": (30, 20), "最大偏差と許容": (30, 20, 20, 8, 22),
                  "計算条件": (30, 72)}[name]
        for i in range(1, sheet.max_column + 1):
            sheet.column_dimensions[get_column_letter(i)].width = widths[i-1] if i <= len(widths) else 13
    book.save(path)


def draw_page(fig, project, page, result, expand):
    import wedge_report as report
    from matplotlib import rc_context

    doc = project.doc
    with rc_context(report.report_style()):
        report._prepare(fig, page.size_mm)
        report._page_text(fig, doc, expand)
        if doc.recipient.strip():
            recipient = doc.recipient.strip()
            if not recipient.endswith("御中"):
                recipient += " 御中"
            fig.text(.065, .945, expand(recipient), fontsize=doc.font_size)
        if doc.project_name:
            fig.text(.93, .945, doc.project_name, ha="right", fontsize=doc.font_size)
        fig.text(.5, .905, page.title, ha="center", fontsize=doc.title_font, weight="bold")
        if page.kind == "room_graph":
            index, start = page.keys
            columns = range(start, min(start + BANDS_PER_PAGE, len(result.frequencies)))
            draw_deviation_grid(fig, result, index, columns, rows=4, compact=True,
                                line_width=doc.line_width)
            deviation_legend(fig, y=.092, fontsize=7)
        else:
            _draw_overview(fig, doc, result, report)
        report._fix_mixed_fonts(fig)


def _draw_overview(fig, doc, result, report):
    g, r = result.geometry, result.settings
    direction_names = [t.name for t in g.traces]
    directions = "\n".join("、".join(direction_names[i:i+4]) for i in range(0, len(direction_names), 4))
    fig.text(.5, .870, "表-1  計算条件", ha="center", fontsize=doc.font_size)
    settings = [
        ("室の種類", r.room_kind),
        ("温度・湿度", f"{r.room_temperature} ℃・{r.humidity} %"),
        ("躯体内寸 X×Y×Z [mm]", _mm(g.shell)),
        ("楔先端間 X×Y×Z [mm]", _mm(g.size)),
        ("音源 X・Y・Z [mm]", f"{r.source_mode}　{_mm(g.source)}"),
        ("測定方向", directions),
        ("対象帯域", f"{r.room_frequency}　{result.frequencies[0]:g}〜{result.frequencies[-1]:g} Hz"),
        _reflection_row(g),
        ("測定／成立範囲 [m]", f"{r.measurement_range}／{r.evaluation_range}"),
    ]
    # 小数の桁数が多い場合も面名と距離が離れない位置で折り返す。
    for i, (label, value) in enumerate(settings):
        if label == "反射面" and len(value) > 60:
            settings[i] = (label, value.replace("、Y高", "、\nY高"))
    ax = fig.add_axes((.07, .682, .86, .172))
    ax.axis("off")
    table = ax.table(cellText=settings, cellLoc="left", colWidths=(.25, .75), bbox=(0, 0, 1, 1))
    table.auto_set_font_size(False)
    for (row, col), cell in table.get_celld().items():
        cell.set_fontsize(min(doc.font_size, 8))
        cell.set_linewidth(.4)
        cell.PAD = .04
        if "\n" in settings[row][1]:
            cell.set_height(cell.get_height()*1.65)
        if col == 0:
            cell.set_facecolor("#edf1f5")

    lower = .114
    top = .397
    fig.text(.5, .658, "図-1  平面・断面（矢印は測定方向の投影）", ha="center", fontsize=doc.font_size)
    draw_room(fig, g, box=(.065, .443, .87, .198), compact=True, side_by_side=True)
    fig.text(.5, .429, "※吸音材の割り付けはイメージです。d は楔先端から躯体側への距離。"
             "楔中央は残存テーパの中間（平板は 0 mm）。", ha="center", fontsize=7)
    fig.text(.5, .409, "表-2  最大 |ΔL| [dB]（着色は許容超過・参考）", ha="center", fontsize=doc.font_size)
    n_bands = len(result.frequencies)
    blocks = np.array_split(np.arange(n_bands), (n_bands + 12)//13)
    block_height = min(.022 * (len(g.traces) + 2), (top - lower) / len(blocks))
    for i, columns in enumerate(blocks):
        ax = fig.add_axes((.07, top-(i+1)*block_height+.009, .86, block_height-.01))
        headers = ["測線／帯域 [Hz]", *(f"{result.frequencies[j]:g}" for j in columns)]
        values = [["許容 [dB]", *(f"±{result.tolerance[j]:g}" for j in columns)]]
        for trace, row in zip(g.traces, result.maximum):
            values.append([trace.name, *(f"{row[j]:.2f}" for j in columns)])
        table = report._table(ax, headers, values, 6.1, [.22] + [.78/len(columns)]*len(columns))
        for row_index, row in enumerate(result.maximum, 2):
            for column_index, j in enumerate(columns, 1):
                if row[j] > result.tolerance[j]:
                    table[row_index, column_index].set_facecolor("#f8ddd7")

    short = [f"{t.name}（{t.distances[t.evaluate][-1]:g} m）" for t in g.traces
             if t.evaluation_summary(r.evaluation_range)[2]]
    if short:
        y = top - len(blocks)*block_height - .008
        fig.text(.07, y, f"※指定の成立範囲 {float(r.evaluation_range):g} m に未到達の測線",
                 fontsize=7)
        for i in range(0, len(short), 3):
            fig.text(.085, y-.014*(i//3+1), "、".join(short[i:i+3]), fontsize=7)
