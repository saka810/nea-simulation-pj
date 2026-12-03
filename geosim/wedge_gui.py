"""PySide6 版の吸音楔の条件入力・計算・帳票出力。"""

from copy import deepcopy
from dataclasses import replace
import math
import os
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

from PySide6.QtCore import QEvent, QObject, QPointF, QSize, Qt, QThread, QTimer, Signal, Slot
from PySide6.QtGui import QAction, QColor, QIcon, QKeySequence, QPainter, QPixmap, QPolygonF
from PySide6.QtWidgets import (
    QAbstractSpinBox, QApplication, QCheckBox, QComboBox, QDialog, QDialogButtonBox,
    QDoubleSpinBox, QFileDialog, QFormLayout, QFrame, QGridLayout, QGroupBox, QHBoxLayout,
    QHeaderView, QInputDialog, QLabel, QLineEdit, QListWidget, QListWidgetItem, QMainWindow,
    QMessageBox, QPushButton, QScrollArea, QSizePolicy, QSplitter, QSpinBox, QStackedWidget, QTableWidget,
    QTableWidgetItem, QVBoxLayout, QWidget,
)
from matplotlib import rc_context
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure

import dialog_dirs as dd
import wedge_absorber as wa
import wedge_help as guide_text
import wedge_project as model
import wedge_report as report
from wedge_room_page import RoomPage
import wedge_room_report as room_report
import wedge_theme as theme
from wedge_shell import Page, PageStack, StepRail


# 配る EXE の版（窓の表題と EXE のフォルダ名 吸音楔計算_v1_0 に使う。tools/wedge_gui.spec が読む）
APP_VERSION = "1.1"
PROJECT_FILTER = "吸音楔プロジェクト (*.json);;すべてのファイル (*)"
FORMATS = (("pdf", "PDF（全ページ）"), ("png", "PNG（ページごと）"),
           ("excel", "Excel"), ("csv", "CSV"))
ALIGN_CENTER = Qt.AlignmentFlag.AlignCenter
CHECKED = Qt.CheckState.Checked
UNCHECKED = Qt.CheckState.Unchecked
USER_ROLE = Qt.ItemDataRole.UserRole
HEADER_FIELDS = ("header_left", "header_center", "header_right")
FOOTER_FIELDS = ("footer_left", "footer_center", "footer_right")
DOCUMENT_FIELDS = (("recipient", "宛先"), ("project_name", "物件名"), ("title", "表題"),
                   ("date", "日付"))
CONDITION_FIELDS = (
    ("材料", (
        ("flow_resistance", "流れ抵抗 [Pa·s/m²]", 100),
        ("ry_ratio", "流れ抵抗比 r_y/r_x", .1),
        ("thermal", "体積弾性率", (model.ISOTHERMAL, model.RELAXATION)),
        ("auto_thermal", "熱緩和 f_T", "流れ抵抗から見積もる"),
        ("relaxation_frequency", "熱緩和 f_T [Hz]", 10),
        ("temperature", "温度 [℃]", 1),
    )),
    ("形状寸法 [mm]", (
        ("dimensions", "寸法の入れ方", (model.REMAINING, model.LEGACY)),
        ("taper_length", "残存テーパ長 T", 10),
        ("base_length", "ベース長 B", 10),
        ("air_length", "背後の空気層", 10),
        ("width", "ブロック幅", 10),
        ("ridges", "山数", 1),
        ("tip_mode", "先端の入れ方", (model.CUT_LENGTH, model.CUT_WIDTH)),
        ("cut_length", model.CUT_LENGTH, 1),
        ("cut_width", model.CUT_WIDTH, 1),
    )),
    ("計算", (
        ("segments", "テーパの段数", 1),
        ("modes", "モード数", 1),
        ("reference_plane", "位相の基準面 [mm]", 1),
    )),
)


def button(label, callback, role="quiet"):
    control = theme.set_role(QPushButton(label), role)
    control.clicked.connect(callback)
    return control


def combo(labels, callback):
    control = QComboBox()
    control.addItems(labels)
    control.currentTextChanged.connect(callback)
    return control


def check_box(label, callback):
    control = QCheckBox(label)
    control.toggled.connect(callback)
    return control


def block(widget, method, value):
    previous = widget.blockSignals(True)
    try:
        method(value)
    finally:
        widget.blockSignals(previous)


def scroll_panel(widget):
    scroll = QScrollArea()
    scroll.setFrameShape(QScrollArea.Shape.NoFrame)
    scroll.setWidgetResizable(True)
    scroll.setWidget(widget)
    return scroll


class NumericInput(QAbstractSpinBox):
    """文字入力をそのままモデルに渡し、計算 API の検査結果を表示する。"""

    textChanged = Signal(str)

    def __init__(self, step, integer=False):
        super().__init__()
        self.step = step
        self.convert = int if integer else float
        self.lineEdit().textChanged.connect(self.textChanged)

    def setText(self, text):
        self.lineEdit().setText(text)

    def stepEnabled(self):
        return self.StepEnabledFlag.StepUpEnabled | self.StepEnabledFlag.StepDownEnabled

    def stepBy(self, steps):
        try:
            value = self.convert(self.lineEdit().text())
        except ValueError:
            return
        if math.isfinite(value):
            updated = value + steps * self.step
            self.setText(str(updated) if self.convert is int else f"{updated:.12g}")


# 標準から変えた項目のラベル（藍の地で目立たせる。太字だけでは BIZ UDPGothic で見分けにくい）
CHANGED_STYLE = f"color: {theme.ACC}; background: {theme.ACC_SOFT}; font-weight: bold; padding: 1px 4px; border-radius: 3px;"


def same_as_standard(key, value):
    """標準値と同じか。数値は 4000 と 4000.0 を同じとみなす。"""
    standard = guide_text._DEFAULTS[key]
    if isinstance(standard, bool) or not isinstance(standard, str):
        return value == standard
    try:
        return math.isclose(float(value), float(standard))
    except (TypeError, ValueError):
        return str(value) == standard


class FocusWatcher(QObject):
    """入力欄が選ばれたら、その項目の手引きを出す。"""

    def __init__(self, callback, parent):
        super().__init__(parent)
        self.callback = callback

    def eventFilter(self, watched, event):
        if event.type() == QEvent.Type.FocusIn or (
                event.type() == QEvent.Type.MouseButtonPress and isinstance(watched, theme.HelpMark)):
            self.callback(watched.property("help_key"))
        return False


class InputGuide(QFrame):
    """選んだ入力欄の「気をつけること」と標準値を出す（説明は wedge_help.py の 1 か所）。"""

    EMPTY = ("入力欄を選ぶと、気をつけることと標準値がここに出ます。\n"
             "藍の地の項目は、標準から変えてあります。")

    def __init__(self, reset):
        super().__init__()
        self.setObjectName("InputGuide")
        self.setStyleSheet(f"#InputGuide {{ background: {theme.ACC_SOFT}; border: 1px solid {theme.LINE}; }}")
        self.key = None
        layout = QVBoxLayout(self)
        layout.setContentsMargins(10, 8, 10, 8)
        head = QHBoxLayout()
        self.title = QLabel("入力の手引き")
        self.title.setStyleSheet("font-weight: bold;")
        head.addWidget(self.title, 1)
        self.reset_button = button("標準に戻す", lambda: reset(self.key))
        self.reset_button.setVisible(False)
        head.addWidget(self.reset_button)
        layout.addLayout(head)
        self.standard = QLabel()
        self.standard.setWordWrap(True)
        self.standard.setStyleSheet(f"color: {theme.ACC};")
        self.standard.setVisible(False)
        layout.addWidget(self.standard)
        self.caution = QLabel(self.EMPTY)
        self.caution.setWordWrap(True)
        layout.addWidget(self.caution)

    def show_key(self, key, changed=False):
        if key not in guide_text.ALL_HELP:
            return
        self.key = key
        title, _, caution = guide_text.ALL_HELP[key]
        self.title.setText(title)
        self.standard.setText(guide_text.standard_text(key)
                              + ("　← いまは標準から変えてあります" if changed else ""))
        self.standard.setVisible(True)
        self.caution.setText(caution)
        self.reset_button.setVisible(changed)


class ElidedLabel(QLabel):
    """狭い欄では末尾を省略し、ツールチップで全文を表示する。"""

    def __init__(self):
        super().__init__()
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)

    def set_note(self, value):
        self.setToolTip(value)
        self.setAccessibleDescription(value)
        self._fit()

    def _fit(self):
        self.setText(self.fontMetrics().elidedText(self.toolTip(), Qt.TextElideMode.ElideRight, self.width()))

    def resizeEvent(self, event):
        self._fit()
        super().resizeEvent(event)


class CalculationWorker(QObject):
    completed = Signal(object, object)

    def __init__(self, project, calculate=model.calculate_project):
        super().__init__()
        self.project = project
        self.calculate = calculate

    @Slot()
    def run(self):
        try:
            results = self.calculate(self.project)
        except Exception as error:
            self.completed.emit(None, error)
        else:
            self.completed.emit(results, None)


class A4Canvas(FigureCanvasQTAgg):
    """TubeAnalyzer の A4Canvas と同じく、用紙の寸法を保って表示の縮尺を変える。"""

    def __init__(self):
        super().__init__(Figure(facecolor="white"))

    def resizeEvent(self, event):
        width = self.figure.get_figwidth()
        self.figure.set_dpi(max(10., event.size().width() * self.device_pixel_ratio / width))
        super().resizeEvent(event)

    def draw(self):
        with rc_context(report.report_style()):
            super().draw()


class PaperPreview(QWidget):
    def __init__(self):
        super().__init__()
        self.setMinimumSize(300, 365)
        self.size_mm = report.A4_DETAIL
        self.fit_mode = "page"
        self.scale = 1.
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        controls = QHBoxLayout()
        self.zoom_out = button("−", lambda: self.zoom(1 / 1.2))
        self.zoom_out.setAccessibleName("プレビューを縮小")
        self.zoom_in = button("＋", lambda: self.zoom(1.2))
        self.zoom_in.setAccessibleName("プレビューを拡大")
        self.fit_page = button("ページ全体", lambda: self.fit("page"))
        self.fit_width = button("幅に合わせる", lambda: self.fit("width"))
        self.zoom_label = QLabel()
        for control in (self.zoom_out, self.zoom_in, self.fit_page, self.fit_width, self.zoom_label):
            controls.addWidget(control)
        controls.addStretch()
        layout.addLayout(controls)
        self.stack = QStackedWidget()
        layout.addWidget(self.stack, 1)
        self.scroll = QScrollArea()
        self.scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self.scroll.setAlignment(ALIGN_CENTER)
        self.scroll.viewport().setStyleSheet(f"background: {theme.BG};")
        self.canvas = A4Canvas()
        self.scroll.setWidget(self.canvas)
        self.canvas.installEventFilter(self)
        self.scroll.viewport().installEventFilter(self)
        self.stack.addWidget(self.scroll)
        self.message = theme.dim_label(QLabel("計算すると、ここで帳票を確認できます。"))
        self.message.setAlignment(ALIGN_CENTER)
        self.message.setWordWrap(True)
        self.stack.addWidget(self.message)
        self.show_message(self.message.text())

    def sizeHint(self):
        return QSize(590, 660)

    def _place(self):
        available = self.scroll.maximumViewportSize()
        width, height = self.size_mm
        if self.fit_mode == "page":
            self.scale = max(.1, min((available.width()-16)/width, (available.height()-16)/height))
        elif self.fit_mode == "width":
            pixels = available.width()-16
            if pixels * height / width > available.height():
                pixels -= self.scroll.verticalScrollBar().sizeHint().width()
            self.scale = max(.1, pixels / width)
        self.canvas.setFixedSize(max(1, round(self.scale * width)), max(1, round(self.scale * height)))
        self.zoom_label.setText(f"{self.scale * 25.4 / self.canvas.logicalDpiX():.0%}")

    def fit(self, mode):
        self.fit_mode = mode
        self._place()
        self.scroll.horizontalScrollBar().setValue(0)
        self.scroll.verticalScrollBar().setValue(0)

    def zoom(self, factor, point=None):
        if self.stack.currentWidget() is not self.scroll:
            return
        viewport = self.scroll.viewport()
        point = viewport.rect().center() if point is None else point
        local = self.canvas.mapFrom(viewport, point)
        old_scale = self.scale
        self.fit_mode = None
        self.scale = min(12., max(.25, self.scale * factor))
        self._place()
        ratio = self.scale / old_scale
        for bar, target, origin in ((self.scroll.horizontalScrollBar(), local.x(), point.x()),
                                    (self.scroll.verticalScrollBar(), local.y(), point.y())):
            bar.setValue(round(target * ratio - origin))

    def eventFilter(self, watched, event):
        if event.type() == QEvent.Type.Wheel:
            if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
                delta = event.angleDelta().y() or event.pixelDelta().y()
                point = self.scroll.viewport().mapFromGlobal(event.globalPosition().toPoint())
                if delta:
                    self.zoom(1.2 if delta > 0 else 1 / 1.2, point)
                return True
            if watched is self.canvas:
                self.scroll.wheelEvent(event)
                return True
        return super().eventFilter(watched, event)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self.stack.currentWidget() is self.scroll:
            self._place()

    def _set_controls_enabled(self, enabled):
        for control in (self.zoom_out, self.zoom_in, self.fit_page, self.fit_width, self.zoom_label):
            control.setEnabled(enabled)

    def show_message(self, message):
        self.canvas.hide()
        self.message.setText(message)
        self.stack.setCurrentWidget(self.message)
        self.zoom_label.clear()
        self._set_controls_enabled(False)

    def show_page(self, project, results, pages, index, room_result=None):
        self.size_mm = pages[index].size_mm
        report.draw_page(self.canvas.figure, project, results, pages, index, room_result)
        self.stack.setCurrentWidget(self.scroll)
        self._place()
        self.canvas.show()
        self._set_controls_enabled(True)
        self.canvas.draw_idle()


def wedge_icon(condition):
    pixmap = QPixmap(59, 32)
    pixmap.fill(Qt.GlobalColor.transparent)
    try:
        a = model.reflection_arguments(condition)
    except ValueError:
        return QIcon(pixmap)
    taper, cut, base = a["taper_length"], a["cut_length"], a["base_length"]
    if not taper and not base:
        return QIcon(pixmap)
    depth = taper + base
    start = 4
    scale = min(50 / depth, 26 / a["width"])
    knee, end = start + taper * scale, start + depth * scale
    half = a["width"] * scale / 2
    face = half * wa._taper_fraction(taper, cut, 0) if taper else half
    points = ((start, 16 - face), (knee, 16 - half), (end, 16 - half),
              (end, 16 + half), (knee, 16 + half), (start, 16 + face))
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setPen(Qt.PenStyle.NoPen)
    painter.setBrush(QColor(condition.color))
    painter.drawPolygon(QPolygonF([QPointF(x, y) for x, y in points]))
    painter.end()
    icon = QIcon(pixmap)
    icon.addPixmap(pixmap, QIcon.Mode.Selected)
    return icon


class MainWindow(QMainWindow):
    def __init__(self, project=None):
        super().__init__()
        self.project = project if project is not None else model.Project()
        self.path = None
        self.dirty = False
        self._loading = False
        self._thread = self._worker = None
        self._result_key = None
        self.results = None
        self.result_mode = None
        self.preview_index = 0
        self.pages = []
        self._last_doc_edit = None
        self._condition_index = 0
        self.resize(1460, 874)
        self.setMinimumSize(960, 630)

        root = QWidget()
        layout = QHBoxLayout(root)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.rail, self.tabs = StepRail(), PageStack()
        self.rail.setFixedWidth(174)
        layout.addWidget(self.rail)
        layout.addWidget(self.tabs, 1)
        self.setCentralWidget(root)
        self.shape_timer = QTimer(self, singleShot=True, interval=300)
        self.shape_timer.timeout.connect(self.draw_shape)
        self.preview_timer = QTimer(self, singleShot=True, interval=200)
        self.preview_timer.timeout.connect(self.redraw_preview)
        self._build_conditions()
        self._build_calculation()
        self.room_page = RoomPage(self, NumericInput, InputGuide, CalculationWorker)
        self.room_index = self._add_page("逆二乗", self.room_page, self.room_page.bar)
        self._build_output()
        self.rail.currentChanged.connect(self.tabs.setCurrentIndex)
        self.tabs.currentChanged.connect(self._page_changed)
        self.rail.set_current(0)
        self._build_menu()
        self._refresh_project()

    def _add_page(self, name, content, bar=None):
        self.tabs.addWidget(Page(name, content, bar))
        return self.rail.add_step(name, self.tabs.count())

    def _page_changed(self, index):
        self.rail.set_current(index)
        if index == self.output_index:
            self.redraw_preview()
        elif index == self.room_index:
            self.room_page.redraw()

    def _build_conditions(self):
        split = QSplitter(Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)
        listing = QWidget()
        column = QVBoxLayout(listing)
        listing.setMinimumWidth(218)
        column.addWidget(theme.heading("条件一覧"))
        self.condition_list = QListWidget()
        self.condition_list.setIconSize(QSize(59, 32))
        self.condition_list.setSpacing(3)
        self.condition_list.currentRowChanged.connect(self._select_condition)
        self.condition_list.itemDoubleClicked.connect(lambda _: self.rename_condition())
        column.addWidget(self.condition_list, 1)
        for actions in ((("追加", self.add_condition), ("複製", self.duplicate_condition),
                         ("削除", self.delete_condition)),
                        (("名前変更", self.rename_condition), ("↑", lambda: self.move_condition(-1)),
                         ("↓", lambda: self.move_condition(1)))):
            row = QHBoxLayout()
            for label, callback in actions:
                control = button(label, callback)
                if label in ("↑", "↓"):
                    control.setToolTip("条件を上へ移動" if label == "↑" else "条件を下へ移動")
                    control.setFixedWidth(34)
                row.addWidget(control)
            column.addLayout(row)
        split.addWidget(listing)

        form = QWidget()
        fields = QVBoxLayout(form)
        self.condition_inputs, self.condition_labels, self.condition_rows = {}, {}, {}
        self.focus_watcher = FocusWatcher(self._show_guide, self)
        for name, specs in CONDITION_FIELDS:
            group = QGroupBox(name)
            grid = QFormLayout(group)
            for key, label, spec in specs:
                if isinstance(spec, tuple):
                    edit = combo(spec, lambda value, k=key: self._change_condition(k, value))
                elif isinstance(spec, str):
                    edit = check_box(spec, lambda value, k=key: self._change_condition(k, value))
                else:
                    edit = NumericInput(spec, key in ("segments", "modes", "ridges"))
                    edit.textChanged.connect(lambda value, k=key: self._change_condition(k, value))
                self.condition_inputs[key] = edit
                self.condition_labels[key] = QLabel(label)
                self.condition_rows[key] = self._with_guide(key, edit, self.condition_labels[key])
                if key == "width":
                    block_row = QHBoxLayout()
                    block_row.setContentsMargins(0, 0, 0, 0)
                    block_row.addWidget(self.condition_rows[key], 2)
                    grid.addRow(self.condition_labels[key], block_row)
                elif key == "ridges":
                    edit.setFixedWidth(54)
                    block_row.addWidget(self.condition_labels[key])
                    block_row.addWidget(self.condition_rows[key])
                    self.single_width = QLabel()
                    self.single_width.setWordWrap(True)
                    self.single_width.setStyleSheet("color: #2c5a85;")
                    grid.addRow("", self.single_width)
                else:
                    grid.addRow(self.condition_labels[key], self.condition_rows[key])
            fields.addWidget(group)
        fields.addStretch()
        form_scroll = scroll_panel(form)
        middle = QWidget()
        middle_column = QVBoxLayout(middle)
        middle_column.setContentsMargins(0, 0, 0, 0)
        middle_column.addWidget(form_scroll, 1)
        self.condition_guide = InputGuide(self._reset_condition_field)
        middle_column.addWidget(self.condition_guide)
        middle.setMinimumWidth(340)
        split.addWidget(middle)

        diagram = QWidget()
        right = QVBoxLayout(diagram)
        right.addWidget(theme.heading("寸法入り形状図"))
        self.shape_canvas = FigureCanvasQTAgg(Figure(facecolor=theme.SURF))
        self.shape_canvas.setMinimumSize(225, 340)
        right.addWidget(self.shape_canvas, 1)
        self.shape_note = theme.dim_label(ElidedLabel())
        right.addWidget(self.shape_note)
        self.shape_canvas.mpl_connect("resize_event", lambda _: self.draw_shape())
        split.addWidget(diagram)
        split.setStretchFactor(2, 1)
        split.setSizes([218, 370, 600])
        self._add_page("条件", split)

    def _build_calculation(self):
        split = QSplitter(Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)
        left = QWidget()
        column = QVBoxLayout(left)
        left.setMinimumWidth(245)
        self.frequency_labels = {}
        frequencies = QGroupBox("周波数（全条件共通）")
        form = QFormLayout(frequencies)
        self.frequency_inputs = {
            "frequency_mode": combo(model.FREQUENCY_MODES,
                                    lambda value: self._change_frequency("frequency_mode", value)),
            "f_min": NumericInput(10), "f_max": NumericInput(10), "frequencies": QLineEdit(),
        }
        for key, label in (("frequency_mode", "方式"), ("f_min", "下限 [Hz]"),
                           ("f_max", "上限 [Hz]"), ("frequencies", "周波数 [Hz]")):
            edit = self.frequency_inputs[key]
            if key != "frequency_mode":
                edit.textChanged.connect(lambda value, k=key: self._change_frequency(k, value))
            self.frequency_labels[key] = QLabel(label)
            form.addRow(self.frequency_labels[key], self._with_guide(key, edit, self.frequency_labels[key]))
        self.frequency_inputs["frequency_mode"].setMinimumWidth(188)
        column.addWidget(frequencies)
        self.frequency_guide = InputGuide(self._reset_frequency_field)
        column.addWidget(self.frequency_guide)
        column.addWidget(theme.heading("比較に入れる条件"))
        self.comparison_list = QListWidget()
        self.comparison_list.itemChanged.connect(self._toggle_comparison)
        column.addWidget(self.comparison_list, 1)
        split.addWidget(left)

        right = QWidget()
        view = QVBoxLayout(right)
        metric_row = QHBoxLayout()
        metric_row.addWidget(QLabel("縦軸"))
        self.metric_combo = QComboBox()
        for key, label in model.METRICS.items():
            self.metric_combo.addItem(label, key)
        self.metric_combo.currentIndexChanged.connect(self._change_metric)
        metric_row.addWidget(self.metric_combo)
        metric_row.addStretch()
        view.addLayout(metric_row)
        self.result_canvas = FigureCanvasQTAgg(Figure(facecolor=theme.SURF))
        self.result_canvas.setMinimumSize(380, 290)
        view.addWidget(self.result_canvas, 4)
        view.addWidget(theme.heading("計算値"))
        self.result_table = QTableWidget()
        self.result_table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        self.result_table.verticalHeader().hide()
        self.result_table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        self.result_table.horizontalHeader().setDefaultSectionSize(82)
        self.result_table.setMinimumHeight(155)
        view.addWidget(self.result_table, 2)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        split.setSizes([287, 860])

        bar = theme.ActionBar()
        self.calculate_button = button("全条件を計算", self.request_calculation, "primary")
        self.calculation_status = QLabel()
        bar.add_status(self.calculation_status)
        bar.add_buttons(self.calculate_button)
        self._add_page("計算・比較", split, bar)

    def _build_output(self):
        split = QSplitter(Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)
        form = QWidget()
        column = QVBoxLayout(form)
        self.doc_inputs = {}
        group = QGroupBox("ヘッダー・フッター")
        grid = QGridLayout(group)
        self.variable_combo = QComboBox()
        self.variable_combo.addItems(("変数を入れる…", *report.VARIABLES))
        self.variable_combo.activated.connect(self._insert_variable)
        self.variable_target = theme.dim_label(QLabel("挿入先  フッター右"))
        grid.addWidget(self.variable_target, 0, 0, 1, 2)
        grid.addWidget(self.variable_combo, 0, 2, 1, 2)
        for i, side in enumerate(("左", "中央", "右"), 1):
            grid.addWidget(theme.dim_label(QLabel(side)), 1, i)
            grid.setColumnStretch(i, 2 if i == 1 else 1)
        self.document_edit_labels = {}
        for row, (part, keys) in enumerate((("ヘッダー", HEADER_FIELDS), ("フッター", FOOTER_FIELDS)), 2):
            grid.addWidget(QLabel(part), row, 0)
            for i, key in enumerate(keys, 1):
                edit = self._doc_edit(key)
                self.document_edit_labels[edit] = part + ("左", "中央", "右")[i - 1]
                grid.addWidget(edit, row, i)
        self._last_doc_edit = self.doc_inputs["footer_right"]
        QApplication.instance().focusChanged.connect(self._remember_doc_edit)
        column.addWidget(group)

        group = QGroupBox("宛先・物件名・表題・日付")
        document = QFormLayout(group)
        for key, label in DOCUMENT_FIELDS:
            edit = self._doc_edit(key)
            self.document_edit_labels[edit] = label
            document.addRow(label, self._with_guide(key, edit))
        self.doc_inputs["recipient"].setPlaceholderText("宛先名（御中を付けて印字）")
        self.doc_inputs["date"].setPlaceholderText("空欄の場合、{日付} は今日")
        column.addWidget(group)

        group = QGroupBox("文字・線の大きさ")
        sizes = QGridLayout(group)
        for index, (key, (low, high, label)) in enumerate(model.DOC_SIZES.items()):
            edit = QSpinBox() if key == "decimals" else QDoubleSpinBox()
            if key != "decimals":
                edit.setDecimals(1)
                edit.setSingleStep(.1 if key == "line_width" else .5)
                edit.setSuffix(" pt")
            edit.setRange(low, high)
            edit.valueChanged.connect(lambda value, k=key: self._change_doc(k, value))
            self.doc_inputs[key] = edit
            sizes.addWidget(QLabel(label), index // 2, index % 2 * 2)
            sizes.addWidget(edit, index // 2, index % 2 * 2 + 1)
        column.addWidget(group)

        group = QGroupBox("出力する結果")
        options = QVBoxLayout(group)
        for key, label in (("detail", "楔（各条件）"), ("comparison", "条件比較"),
                           ("inverse_square", "逆二乗")):
            self.doc_inputs[key] = check_box(label, lambda value, k=key: self._change_doc(k, value))
            options.addWidget(self.doc_inputs[key])
        comparison_row = QHBoxLayout()
        comparison_row.addWidget(QLabel("比較の縦軸"))
        self.doc_inputs["comparison_metric"] = combo(("|R|", "吸音率"),
                                                     lambda v: self._change_doc("comparison_metric", v))
        comparison_row.addWidget(self.doc_inputs["comparison_metric"])
        self.edit_pages = button("ページごとの条件…", self.edit_comparison_groups)
        comparison_row.addWidget(self.edit_pages)
        options.addLayout(comparison_row)
        column.addWidget(group)
        column.addStretch(1)
        left = scroll_panel(form)
        left.setMinimumWidth(398)
        split.addWidget(left)

        right = QWidget()
        preview_layout = QVBoxLayout(right)
        page_row = QHBoxLayout()
        self.prev_page = button("◀", lambda: self._step_preview(-1))
        self.prev_page.setAccessibleName("前のページ")
        self.next_page = button("▶", lambda: self._step_preview(1))
        self.next_page.setAccessibleName("次のページ")
        self.page_label = ElidedLabel()
        page_row.addWidget(self.prev_page)
        page_row.addWidget(self.page_label, 1)
        page_row.addWidget(self.next_page)
        preview_layout.addLayout(page_row)
        self.preview = PaperPreview()
        preview_layout.addWidget(self.preview, 1)
        split.addWidget(right)
        split.setStretchFactor(1, 1)
        split.setSizes([525, 650])

        bar = theme.ActionBar()
        self.doc_inputs["output_dir"] = theme.mono(self._doc_edit("output_dir"))
        self.doc_inputs["output_dir"].setPlaceholderText("出力先のフォルダ")
        self.doc_inputs["basename"] = self._doc_edit("basename")
        self.doc_inputs["basename"].setMaximumWidth(220)
        bar.add_row("出力先", self.doc_inputs["output_dir"], button("参照…", self.choose_folder),
                    12, QLabel("ファイル名"), self.doc_inputs["basename"])
        for key, label in FORMATS:
            self.doc_inputs[key] = check_box(label, lambda value, k=key: self._change_doc(k, value))
        bar.add_left(*(self.doc_inputs[key] for key, _ in FORMATS))
        self.export_button = button("出力する", self.export, "primary")
        self.output_status = QLabel()
        bar.add_buttons(self.export_button)
        bar.add_status(self.output_status)
        self.output_index = self._add_page("体裁・出力", split, bar)

    def _doc_edit(self, key):
        edit = QLineEdit()
        edit.textChanged.connect(lambda value: self._change_doc(key, value))
        self.doc_inputs[key] = edit
        return edit

    def _remember_doc_edit(self, old, new):
        if new in self.document_edit_labels:
            self._last_doc_edit = new
            self.variable_target.setText("挿入先  " + self.document_edit_labels[new])

    def _insert_variable(self, index):
        if index:
            self._last_doc_edit.insert(self.variable_combo.itemText(index))
            self._last_doc_edit.setFocus()
            self.variable_combo.setCurrentIndex(0)

    def _build_menu(self):
        menu = self.menuBar().addMenu("ファイル")
        for label, shortcut, callback in (
            ("新規", QKeySequence.StandardKey.New, self.new_project),
            ("開く…", QKeySequence.StandardKey.Open, self.open_project),
            ("保存", QKeySequence.StandardKey.Save, self.save_project),
            ("名前を付けて保存…", QKeySequence.StandardKey.SaveAs, lambda: self.save_project(True)),
        ):
            action = QAction(label, self)
            action.setShortcut(shortcut)
            action.triggered.connect(callback)
            menu.addAction(action)

    def _set_widgets(self, widgets, data):
        for key, widget in widgets.items():
            value = getattr(data, key)
            if isinstance(widget, QComboBox):
                setter = widget.setCurrentText
            elif isinstance(widget, QCheckBox):
                setter = widget.setChecked
            elif isinstance(widget, (QSpinBox, QDoubleSpinBox)):
                setter = widget.setValue
            else:
                setter = widget.setText
            block(widget, setter, value)
            if isinstance(widget, QLineEdit):
                widget.setCursorPosition(0)

    def _refresh_project(self):
        self._loading = True
        try:
            self._condition_index = 0
            self.preview_index = 0
            self.results = self._result_key = None
            self._set_widgets(self.frequency_inputs, self.project.frequency)
            self._set_widgets(self.doc_inputs, self.project.doc)
            self._refresh_lists()
            self._refresh_condition_form()
            self._refresh_frequency_form()
            index = self.metric_combo.findData(self.project.metric)
            block(self.metric_combo, self.metric_combo.setCurrentIndex, index)
        finally:
            self._loading = False
        self.room_page.refresh(reset_result=True)
        self.dirty = False
        self._update_title()
        self.draw_shape()
        self.refresh_results()
        self._update_state()
        self.redraw_preview()

    def _condition_item(self, c):
        item = QListWidgetItem(wedge_icon(c), f"{c.name}\n{c.flow_resistance} Pa·s/m²  ／  {c.thermal}")
        item.setToolTip(f"{c.name}\n流れ抵抗  {c.flow_resistance} Pa·s/m²\n体積弾性率  {c.thermal}")
        item.setData(USER_ROLE, c.key)
        item.setSizeHint(QSize(174, 53))
        return item

    def _refresh_lists(self):
        selections = (self.condition_list, self.comparison_list)
        for widget in selections:
            widget.blockSignals(True)
            widget.clear()
        try:
            for c in self.project.conditions:
                self.condition_list.addItem(self._condition_item(c))
                item = QListWidgetItem(wedge_icon(c), c.name)
                item.setData(USER_ROLE, c.key)
                item.setCheckState(CHECKED if c.compare else UNCHECKED)
                self.comparison_list.addItem(item)
            self.condition_list.setCurrentRow(self._condition_index)
        finally:
            for widget in selections:
                widget.blockSignals(False)

    def _select_condition(self, index):
        if 0 <= index < len(self.project.conditions):
            self._condition_index = index
            self._refresh_condition_form()
            self.shape_timer.start()

    def _refresh_condition_form(self):
        c = self.project.conditions[self._condition_index]
        self._set_widgets(self.condition_inputs, c)
        self._show_condition_fields()

    def _show_condition_fields(self):
        c = self.project.conditions[self._condition_index]
        manual = c.thermal == model.RELAXATION and not c.auto_thermal
        visible = {
            "auto_thermal": c.thermal == model.RELAXATION,
            "relaxation_frequency": manual,
            "cut_length": c.tip_mode == model.CUT_LENGTH,
            "cut_width": c.tip_mode == model.CUT_WIDTH,
        }
        for key, show in visible.items():
            self.condition_rows[key].setVisible(show)
            self.condition_labels[key].setVisible(show)
        self.condition_labels["taper_length"].setText(
            "切断前のテーパ長 TL" if c.dimensions == model.LEGACY else "残存テーパ長 T")
        try:
            width = float(c.width)
            ridges = model.ridge_count(c)
            if not math.isfinite(width) or width <= 0:
                raise ValueError("ブロック幅は正の数値にしてください")
            self.single_width.setText(f"→ 山 1 つの幅 W ＝ {width:g} ÷ {ridges} ＝ {width/ridges:g}")
        except ValueError as error:
            self.single_width.setText(str(error) if c.ridges and c.width else "ブロック幅と山数を入力してください")
        self._mark_changed()

    def _with_guide(self, key, edit, label=None):
        """入力欄の右に「?」を付け、選んだときに手引きを出す（説明は wedge_help.py）。"""
        tip = guide_text.tooltip(key)
        inner = edit.lineEdit() if isinstance(edit, QAbstractSpinBox) else None
        for widget in (edit, label, inner):
            if widget is not None:
                widget.setToolTip(tip)
        for widget in (edit, inner):
            if widget is not None:
                widget.setProperty("help_key", key)
                widget.installEventFilter(self.focus_watcher)
        box = QWidget()
        row = QHBoxLayout(box)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(6)
        row.addWidget(edit, 1)
        mark = theme.HelpMark(tip)
        mark.setProperty("help_key", key)
        mark.installEventFilter(self.focus_watcher)
        row.addWidget(mark)
        return box

    def _guide_for(self, key):
        if key in guide_text.CONDITION_HELP:
            return self.condition_guide, self.project.conditions[self._condition_index]
        if key in guide_text.FREQUENCY_HELP:
            return self.frequency_guide, self.project.frequency
        if key in guide_text.ROOM_HELP:
            return self.room_page.guide, self.project.room
        return None, None

    def _show_guide(self, key):
        panel, data = self._guide_for(key)
        if panel is not None:
            changed = (self.room_page.differs_from_default(key) if key in guide_text.ROOM_HELP
                       else not same_as_standard(key, getattr(data, key)))
            panel.show_key(key, changed)

    def _mark_changed(self):
        """標準から変えた項目のラベルを藍の太字にする。"""
        c = self.project.conditions[self._condition_index]
        for labels, data in ((self.condition_labels, c), (self.frequency_labels, self.project.frequency)):
            for key, label in labels.items():
                changed = not same_as_standard(key, getattr(data, key))
                label.setStyleSheet(CHANGED_STYLE if changed else "")
        for panel in (self.condition_guide, self.frequency_guide):
            if panel.key is not None:
                self._show_guide(panel.key)

    def _reset_condition_field(self, key):
        if key is None:
            return
        self._change_condition(key, guide_text._DEFAULTS[key])
        self._loading = True
        try:
            self._refresh_condition_form()
        finally:
            self._loading = False

    def _reset_frequency_field(self, key):
        if key is None:
            return
        self._change_frequency(key, guide_text._DEFAULTS[key])
        self._set_widgets(self.frequency_inputs, self.project.frequency)
        self._mark_changed()

    def _change_condition(self, key, value):
        if self._loading:
            return
        condition = self.project.conditions[self._condition_index]
        setattr(condition, key, value)
        self._show_condition_fields()
        item = self.condition_list.item(self._condition_index)
        updated = self._condition_item(condition)
        item.setText(updated.text())
        item.setToolTip(updated.toolTip())
        item.setIcon(updated.icon())
        compared = self.comparison_list.item(self._condition_index)
        block(self.comparison_list, compared.setIcon, updated.icon())
        self.shape_timer.start()
        self._touch()

    def _new_condition(self, original=None):
        conditions = self.project.conditions
        names = {c.name for c in conditions}
        base = "条件" if original is None else original.name + " の複製"
        index = 1
        while f"{base} {index}" in names:
            index += 1
        name = f"{base} {index}" if original is None or base in names else base
        used = {c.series for c in conditions}
        series = next(i for i in range(len(conditions) + 1) if i not in used)
        new = (model.Condition(name=name, series=series) if original is None
               else replace(original, name=name, key=model.new_id(), series=series))
        conditions.insert(self._condition_index + 1, new)
        self._condition_index += 1
        self._condition_order_changed()

    def add_condition(self):
        self._new_condition()

    def duplicate_condition(self):
        self._new_condition(self.project.conditions[self._condition_index])

    def delete_condition(self):
        if len(self.project.conditions) == 1:
            self.statusBar().showMessage("条件を 1 件以上残してください。", 4000)
            return
        condition = self.project.conditions.pop(self._condition_index)
        self._condition_index = min(self._condition_index, len(self.project.conditions) - 1)
        self.project.doc.comparison_groups = [
            [key for key in group if key != condition.key] for group in self.project.doc.comparison_groups
        ]
        assigned = [face for face, key in self.project.room.face_keys.items() if key == condition.key]
        for face in assigned:
            del self.project.room.face_keys[face]
        if assigned:
            self.statusBar().showMessage("削除した条件の割り当てを先頭の条件に戻しました。", 6000)
        self._condition_order_changed()

    def rename_condition(self):
        c = self.project.conditions[self._condition_index]
        name, accepted = QInputDialog.getText(self, "条件名を変更", "条件名", text=c.name)
        if accepted and name.strip() and name.strip() != c.name:
            c.name = name.strip()
            self._condition_order_changed()

    def move_condition(self, offset):
        index = self._condition_index
        target = index + offset
        conditions = self.project.conditions
        if 0 <= target < len(conditions):
            conditions[index], conditions[target] = conditions[target], conditions[index]
            self._condition_index = target
            self._condition_order_changed()

    def _condition_order_changed(self):
        self.room_page.refresh()
        self._refresh_lists()
        self._refresh_condition_form()
        self.draw_shape()
        self._touch()
        self.refresh_results()

    def draw_shape(self):
        c = self.project.conditions[self._condition_index]
        fig = self.shape_canvas.figure
        fig.clear()
        ax = fig.add_axes((.02, .03, .96, .94))
        try:
            args = model.reflection_arguments(c)
            notes = wa.shape_notes(**args)
            wa.draw_wedge_shape(ax, **args, ridges=model.ridge_count(c), show_notes=False, fontsize=9)
            ax.set_title("")
        except ValueError as error:
            ax.set_axis_off()
            self.shape_note.set_note(str(error))
            theme.set_tone(self.shape_note, "error")
        else:
            if c.tip_mode == model.CUT_WIDTH:
                notes.append(f"換算後の切り落とし長 {args['cut_length'] * 1000:.5g} mm")
            self.shape_note.set_note(" ／ ".join(notes))
            theme.set_tone(self.shape_note, None)
        self.shape_canvas.draw_idle()

    def _refresh_frequency_form(self):
        single = self.project.frequency.frequency_mode == model.SINGLE
        for key in ("f_min", "f_max", "frequencies"):
            self.frequency_inputs[key].setEnabled(single == (key == "frequencies"))
        phase_index = self.metric_combo.findData("位相_rad")
        self.metric_combo.model().item(phase_index).setEnabled(self.project.frequency.frequency_mode != model.BAND)

    def _change_frequency(self, key, value):
        setattr(self.project.frequency, key, value)
        self._refresh_frequency_form()
        self._mark_changed()
        if self.project.frequency.frequency_mode == model.BAND and self.project.metric == "位相_rad":
            self.metric_combo.setCurrentIndex(0)
        self._touch()

    def _toggle_comparison(self, item):
        for c in self.project.conditions:
            if c.key == item.data(USER_ROLE):
                c.compare = item.checkState() == CHECKED
                break
        self._touch()
        self.refresh_results()

    def _change_metric(self):
        self.project.metric = self.metric_combo.currentData()
        self._touch()
        self.refresh_results()

    def _change_doc(self, key, value):
        if not self._loading:
            setattr(self.project.doc, key, value)
            self._touch()

    @property
    def current_results(self):
        return self.results is not None and self._result_key == self.project.calculation_key()

    def _touch(self):
        self.dirty = True
        self._update_title()
        self._update_state()
        self.room_page.settings_changed()
        if self.tabs.currentIndex() == self.output_index:
            self.preview_timer.start()

    def _update_title(self):
        name = self.path.stem if self.path else "無題"
        self.setWindowTitle(f"{name}{' *' if self.dirty else ''} — 吸音楔の計算 v{APP_VERSION}")

    def _update_state(self, error=None):
        running = self._thread is not None
        fresh = self.current_results
        if running:
            status = "計算中…"
        elif error is not None:
            condition_name = getattr(error, "condition_name", "")
            status = f"{condition_name}  {error}" if condition_name else str(error)
        elif fresh:
            status = f"{len(self.results)} 条件の計算が完了しました。"
        elif self.results is not None:
            status = "計算結果が古いです。全条件を再計算してください。"
        else:
            status = "条件と周波数を設定して計算してください。"
        self.calculation_status.setText(status)
        theme.set_tone(self.calculation_status, "error" if error is not None else
                       "warn" if self.results is not None and not fresh and not running else None)
        self.calculate_button.setEnabled(not running)
        self.rail.set_state(0, f"{len(self.project.conditions)} 条件")
        self.rail.set_state(1, "計算中" if running else "計算済み" if fresh else
                            "古い結果" if self.results is not None else "未計算",
                            done=fresh, warn=self.results is not None and not fresh and not running)
        doc = self.project.doc
        has_report_format = doc.pdf or doc.png
        enabled_formats = has_report_format or doc.excel or doc.csv
        room_result = self.room_page.current_result
        room_stale = self.room_page.result is not None and room_result is None
        has_pages = bool(report.report_pages(self.project, room_result, wedge=fresh))
        selection = doc.detail or doc.comparison or doc.inverse_square
        any_fresh = fresh or room_result is not None
        self.edit_pages.setEnabled(doc.comparison)
        self.doc_inputs["comparison_metric"].setEnabled(doc.comparison)
        self.export_button.setEnabled(has_pages and enabled_formats and not running
                                      and self.room_page.thread is None)
        if not selection:
            self.output_status.setText("楔（各条件）・条件比較・逆二乗から出力する結果を選んでください。")
        elif not any_fresh:
            self.output_status.setText("計算結果が古いため出力できません。" if self.results or room_stale
                                       else "出力するには楔または逆二乗を計算してください。")
        elif not has_pages:
            self.output_status.setText("選んだ結果を計算するか、比較に載せる条件を選んでください。")
        elif not enabled_formats:
            self.output_status.setText("出力形式を選んでください。")
        elif (doc.inverse_square and room_stale
              or (doc.detail or doc.comparison) and self.results is not None and not fresh):
            self.output_status.setText("選んだ結果の一部が古いため、最新の結果を出力します。")
        else:
            self.output_status.clear()

    def request_calculation(self):
        if self._thread is not None:
            return
        snapshot = deepcopy(self.project)
        self._pending_key = snapshot.calculation_key()
        self._pending_mode = snapshot.frequency.frequency_mode
        self._pending_result = None
        self._thread = QThread(self)
        self._worker = CalculationWorker(snapshot)
        self._worker.moveToThread(self._thread)
        self._thread.started.connect(self._worker.run)
        self._worker.completed.connect(self._receive_calculation)
        self._worker.completed.connect(self._thread.quit)
        self._thread.finished.connect(self._worker.deleteLater)
        self._thread.finished.connect(self._calculation_finished)
        self._thread.finished.connect(self._thread.deleteLater)
        self._thread.start()
        self._update_state()

    @Slot(object, object)
    def _receive_calculation(self, results, error):
        self._pending_result = results, error

    @Slot()
    def _calculation_finished(self):
        self._thread = self._worker = None
        results, error = self._pending_result
        if self._pending_key == self.project.calculation_key():
            if error is None:
                self.results, self._result_key, self.result_mode = results, self._pending_key, self._pending_mode
        else:
            error = None
        self._update_state(error)
        self.refresh_results()
        if self.tabs.currentIndex() == self.output_index:
            self.redraw_preview()

    def refresh_results(self):
        figure = self.result_canvas.figure
        figure.clear()
        ax = figure.add_axes((.105, .18, .84, .73))
        table = self.result_table
        table.clear()
        table.setRowCount(0)
        table.setColumnCount(0)
        metric = self.project.metric
        pairs = [(c, self.results[c.key]) for c in self.project.conditions
                 if self.results and c.compare and c.key in self.results and metric in self.results[c.key].rows]
        if not pairs:
            ax.set_axis_off()
            ax.text(.5, .5, "比較に入れる条件を選ぶと、ここに計算結果を表示します。"
                    if self.results else "計算結果はここに表示されます。",
                    ha="center", va="center", color=theme.SUB, transform=ax.transAxes)
        else:
            report.draw_result_plot(ax, pairs, metric, self.result_mode, fontsize=9.)
            if len(pairs) <= report.MAX_SERIES:
                ax.legend(loc="best", fontsize=8, ncols=2 if len(pairs) > 5 else 1)
            frequencies = pairs[0][1].frequencies
            table.setColumnCount(len(frequencies) + 2)
            table.setRowCount(len(pairs))
            table.setHorizontalHeaderLabels(["条件", "fc [Hz]", *[f"{f:.6g} Hz" for f in frequencies]])
            table.setColumnWidth(0, 175)
            for row, (c, result) in enumerate(pairs):
                values = [c.name, f"{result.cutoff:.1f}" if result.cutoff is not None else "未到達",
                          *[f"{v:.5g}" for v in result.rows[metric]]]
                for col, value in enumerate(values):
                    item = QTableWidgetItem(value)
                    if col == 0:
                        item.setToolTip(c.name)
                    else:
                        item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                    table.setItem(row, col, item)
        self.result_canvas.draw_idle()

    def edit_comparison_groups(self):
        editor = ComparisonPagesDialog(self.project, self)
        if editor.exec() == QDialog.DialogCode.Accepted:
            self.project.doc.comparison_groups = editor.result_groups
            self.preview_index = 0
            self._touch()

    def redraw_preview(self):
        room_result = self.room_page.current_result
        self.pages = report.report_pages(self.project, room_result, wedge=self.current_results)
        self.preview_index = max(0, min(self.preview_index, len(self.pages) - 1))
        self.prev_page.setEnabled(self.preview_index > 0)
        self.next_page.setEnabled(self.preview_index + 1 < len(self.pages))
        if not self.pages:
            self.page_label.set_note("帳票プレビュー")
            self.preview.show_message("計算結果が古いです。全条件を再計算してください。" if self.results
                                      and not self.current_results else
                                      "帳票の種類と載せる条件を選んでください。" if self.current_results else
                                      "計算すると、ここで帳票を確認できます。")
            return
        page = self.pages[self.preview_index]
        orientation = "A4 横" if page.size_mm == report.A4_COMPARISON else "A4 縦"
        self.page_label.set_note(f"{self.preview_index + 1} / {len(self.pages)}  {orientation}  {page.title}")
        self.preview.show_page(self.project, self.results, self.pages, self.preview_index, room_result)

    def _step_preview(self, offset):
        self.preview_index += offset
        self.redraw_preview()

    def choose_folder(self):
        chosen = QFileDialog.getExistingDirectory(
            self, "出力先を選ぶ", self.project.doc.output_dir or dd.base_dir(dd.OUTPUT))
        if chosen:
            dd.remember(dd.OUTPUT, chosen)
            self.doc_inputs["output_dir"].setText(chosen)

    def export(self):
        wedge = self.current_results
        room_result = self.room_page.current_result
        if (not wedge and room_result is None) or self._thread is not None or self.room_page.thread is not None:
            self._update_state()
            return
        doc = self.project.doc
        pages = report.report_pages(self.project, room_result, wedge=wedge)
        if not pages:
            self._update_state()
            return
        detail = any(page.kind == "detail" for page in pages)
        comparison = [page for page in pages if page.kind == "comparison"]
        room_selected = any(page.kind == "room" for page in pages)
        try:
            if not doc.output_dir.strip():
                raise ValueError("出力先のフォルダを指定してください。")
            folder = Path(doc.output_dir.strip())
            if not folder.is_dir():
                raise ValueError("指定した出力先のフォルダが見つかりません。")
            name = doc.basename.strip()
            if (not name or name in (".", "..") or name.endswith(".")
                    or any(char in '<>:"/\\|?*' or ord(char) < 32 for char in name)):
                raise ValueError("出力に使えるファイル名を入力してください。")
            names = ([f"{name}.pdf"] if doc.pdf else [])
            if doc.png:
                names.extend(f"{name}_{i + 1:02d}.png" for i in range(len(pages)))
            formats = [ext for enabled, ext in ((doc.excel, "xlsx"), (doc.csv, "csv")) if enabled]
            if detail:
                names.extend(f"{name}.{ext}" for ext in formats)
            if comparison:
                names.extend(f"{name}_条件比較.{ext}" for ext in formats)
            if room_selected:
                names.extend(f"{name}_逆二乗.{ext}" for ext in formats)
            if not names:
                raise ValueError("出力形式を選んでください。")
            existing = [name for name in names if (folder / name).exists()]
            if existing and QMessageBox.question(
                self, "上書きの確認", f"同名のファイルが {len(existing)} 件あります。上書きしますか？",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            ) != QMessageBox.StandardButton.Yes:
                return
            remaining_pngs = []
            if doc.png:
                page_name = re.compile(re.escape(os.path.normcase(name)) + r"_([0-9]{2,})\.png")
                for target in sorted(folder.iterdir()):
                    match = page_name.fullmatch(os.path.normcase(target.name))
                    if match and int(match[1]) > len(pages) and target.is_file():
                        remaining_pngs.append(target)
            delete_pngs = remaining_pngs and QMessageBox.question(
                self, "前回の PNG の削除確認",
                "今回のページ数を超える PNG が残っています。削除しますか？\n\n"
                + "\n".join(target.name for target in remaining_pngs),
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            ) == QMessageBox.StandardButton.Yes
            # 各形式の描画・生成がすべて成功してから出力先へ移す。
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try:
                with TemporaryDirectory(dir=folder, prefix=".wedge-") as temp:
                    base = Path(temp) / name
                    if doc.pdf or doc.png:
                        report.save_report(base, self.project, self.results, pages, pdf=doc.pdf, png=doc.png,
                                           room_result=room_result)
                    if doc.excel and detail:
                        report.export_excel(base.parent / f"{name}.xlsx", self.project, self.results)
                    if doc.csv and detail:
                        report.export_csv(base.parent / f"{name}.csv", self.project, self.results)
                    if comparison:
                        for ext in formats:
                            report.export_comparison(base.parent / f"{name}_条件比較.{ext}",
                                                     self.project, self.results, comparison, excel=ext == "xlsx")
                    if doc.excel and room_selected:
                        room_report.export_excel(base.parent / f"{name}_逆二乗.xlsx", room_result, doc.decimals)
                    if doc.csv and room_selected:
                        room_report.export_csv(base.parent / f"{name}_逆二乗.csv", room_result)
                    for filename in names:
                        (base.parent / filename).replace(folder / filename)
                    if delete_pngs:
                        for target in remaining_pngs:
                            target.unlink(missing_ok=True)
            finally:
                QApplication.restoreOverrideCursor()
        except (ValueError, OSError, ArithmeticError) as error:
            QMessageBox.warning(self, "出力できません", str(error))
            return
        dd.remember(dd.OUTPUT, folder)
        status = f"{len(names)} ファイルを出力しました。  {folder}"
        if remaining_pngs and not delete_pngs:
            status = f"今回のページ数を超える PNG が {len(remaining_pngs)} 件残っています。\n{status}"
        self.output_status.setText(status)

    def _may_discard(self):
        if not self.dirty:
            return True
        answer = QMessageBox.warning(
            self, "保存の確認", "プロジェクトの変更を保存しますか？",
            QMessageBox.StandardButton.Save | QMessageBox.StandardButton.Discard | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Save,
        )
        if answer == QMessageBox.StandardButton.Save:
            return self.save_project()
        return answer == QMessageBox.StandardButton.Discard

    def new_project(self):
        if self._may_discard():
            self.path = None
            self.project = model.Project()
            previous_dir = dd.base_dir(dd.PROJECT)
            dd.forget()
            if previous_dir:
                dd.remember(dd.PROJECT, previous_dir)
            self._refresh_project()
            self.rail.set_current(0)

    def open_project(self):
        if not self._may_discard():
            return
        path, _ = QFileDialog.getOpenFileName(self, "プロジェクトを開く", dd.base_dir(dd.PROJECT), PROJECT_FILTER)
        if path:
            try:
                project = model.load_project(path)
            except (OSError, ValueError) as error:
                QMessageBox.warning(self, "プロジェクトを開けません", str(error))
                return
            self.project, self.path = project, Path(path)
            self._reset_dialog_dirs()
            self._refresh_project()
            self.rail.set_current(0)

    def save_project(self, save_as=False):
        path = self.path
        if save_as or path is None:
            suggested = dd.suggest(dd.PROJECT, path.name if path else "吸音楔.json")
            dialog = QFileDialog(self, "プロジェクトを保存", str(Path(suggested).parent), PROJECT_FILTER)
            dialog.setAcceptMode(QFileDialog.AcceptMode.AcceptSave)
            dialog.setDefaultSuffix("json")
            dialog.selectFile(Path(suggested).name)
            if dialog.exec() != QDialog.DialogCode.Accepted:
                return False
            path = Path(dialog.selectedFiles()[0])
        try:
            model.save_project(path, self.project)
        except (OSError, ValueError) as error:
            QMessageBox.warning(self, "プロジェクトを保存できません", str(error))
            return False
        self.path = path
        self.dirty = False
        self._reset_dialog_dirs()
        self._update_title()
        self.statusBar().showMessage(f"{path.name} を保存しました。", 3500)
        return True

    def _reset_dialog_dirs(self):
        output = self.project.doc.output_dir
        dd.reset_to_project(self.path, {dd.OUTPUT: [output]} if output else None)

    def closeEvent(self, event):
        if self._thread is not None or self.room_page.thread is not None:
            self.statusBar().showMessage("計算完了後に閉じてください。", 4000)
            event.ignore()
        elif self._may_discard():
            event.accept()
        else:
            event.ignore()


class ComparisonPagesDialog(QDialog):
    """各 A4 横ページに載せる条件を選ぶ。"""

    def __init__(self, project, parent=None):
        super().__init__(parent)
        self.setWindowTitle("比較帳票のページ")
        self.resize(520, 455)
        self.conditions = [c for c in project.conditions if c.compare]
        self.groups = report.comparison_groups(project) or [[]]
        self.result_groups = []
        self.page = 0
        layout = QVBoxLayout(self)
        nav = QHBoxLayout()
        self.pages = QComboBox()
        self.pages.currentIndexChanged.connect(self._change_page)
        nav.addWidget(self.pages, 1)
        nav.addWidget(button("ページ追加", self._add_page))
        nav.addWidget(button("ページ削除", self._delete_page))
        layout.addLayout(nav)
        self.listing = QListWidget()
        self.listing.itemChanged.connect(self._check_item)
        layout.addWidget(self.listing, 1)
        self.count = QLabel()
        self.count.setWordWrap(True)
        layout.addWidget(self.count)
        controls = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        controls.accepted.connect(self._save)
        controls.rejected.connect(self.reject)
        layout.addWidget(button("自動分割に戻す", self._reset, "link"))
        layout.addWidget(controls)
        self._reload()

    def _reload(self):
        self.pages.blockSignals(True)
        self.pages.clear()
        self.pages.addItems([f"比較ページ {i + 1}" for i in range(len(self.groups))])
        self.pages.setCurrentIndex(self.page)
        self.pages.blockSignals(False)
        self._change_page(self.page)

    def _change_page(self, index):
        self.page = index
        selected = set(self.groups[index])
        self.listing.blockSignals(True)
        self.listing.clear()
        for c in self.conditions:
            item = QListWidgetItem(wedge_icon(c), c.name)
            item.setData(USER_ROLE, c.key)
            item.setCheckState(CHECKED if c.key in selected else UNCHECKED)
            self.listing.addItem(item)
        self.listing.blockSignals(False)
        self._show_count()

    def _show_count(self):
        self.count.setText(f"{len(self.groups[self.page])} / {report.MAX_SERIES} 条件" if self.conditions else
                           "計算・比較画面で比較に入れる条件を選んでください。")

    def _check_item(self, item):
        group = self.groups[self.page]
        key = item.data(USER_ROLE)
        if item.checkState() == CHECKED:
            if len(group) >= report.MAX_SERIES:
                block(self.listing, item.setCheckState, UNCHECKED)
                self.count.setText("1 ページに載せられる条件は最大 10 件です。")
                return
            group.append(key)
        else:
            group.remove(key)
        self._show_count()

    def _add_page(self):
        self.groups.append([])
        self.page = len(self.groups) - 1
        self._reload()

    def _delete_page(self):
        self.groups.pop(self.page)
        self.groups = self.groups or [[]]
        self.page = min(self.page, len(self.groups) - 1)
        self._reload()

    def _save(self):
        for group in self.groups:
            included = set(group)
            group[:] = [c.key for c in self.conditions if c.key in included]
        self.result_groups = self.groups
        self.accept()

    def _reset(self):
        self.result_groups = []
        self.accept()


def self_test(folder):
    """EXE の中で計算と全形式の出力が動くかを確かめる（WedgeAbsorber.exe を環境変数 WEDGE_SELF_TEST=出力先 で起動）。

    画面を出さずに見本の 2 条件を計算し、PDF・PNG・Excel・CSV を書いて終わる。tools/build_wedge_exe.py が使う
    （EXE では必要なモジュールが抜けても、画面の操作をするまで気づけないため。2026-12-03）。
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    wa.use_japanese_font()
    project = model.Project([model.Condition(name="標準楔", cut_length="20", air_length="30"),
                             model.Condition(name="熱緩和", series=1, thermal=model.RELAXATION)])
    results = model.calculate_project(project)
    pages = report.report_pages(project)
    report.save_report(folder / "self_test", project, results, pages, pdf=True, png=True)
    report.export_excel(folder / "self_test.xlsx", project, results)
    report.export_csv(folder / "self_test.csv", project, results)
    model.save_project(folder / "self_test.json", project)
    # 逆二乗（v1.1〜）も EXE の中で計算・帳票・Excel・CSV まで通す。
    import wedge_room as room
    room_result = room.calculate(project)
    room_pages = report.report_pages(project, room_result, wedge=False)
    report.save_report(folder / "self_test_room", project, results, room_pages, pdf=True,
                       room_result=room_result)
    room_report.export_excel(folder / "self_test_逆二乗.xlsx", room_result)
    room_report.export_csv(folder / "self_test_逆二乗.csv", room_result)
    return 0


def run_self_test():
    """環境変数 WEDGE_SELF_TEST のフォルダに自己点検の出力を書く（起動画面は出さない）。"""
    app = QApplication.instance() or QApplication(sys.argv)  # noqa: F841  EXE の Qt の読み込みも確かめる
    return self_test(os.environ["WEDGE_SELF_TEST"])


def create_main_window():
    """本画面を作る（QApplication・アイコン・テーマ・起動画面は wedge_entry が先に用意する）。"""
    wa.use_japanese_font()
    return MainWindow()


def main():
    """直接起動（python wedge_gui.py）も起動画面つきの wedge_entry に回す。"""
    import wedge_entry
    return wedge_entry.main()


if __name__ == "__main__":
    sys.exit(main())
