"""吸音楔計算の第 3 手順。入力、室図、測線別の結果を表示する。"""

from copy import deepcopy

from matplotlib import rc_context
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
from matplotlib.figure import Figure
from PySide6.QtCore import QEvent, QSignalBlocker, Qt, QThread, QTimer, Slot
from PySide6.QtGui import QColor
from PySide6.QtWidgets import (
    QCheckBox, QComboBox, QFormLayout, QGroupBox, QHBoxLayout, QHeaderView, QLabel,
    QPushButton, QRadioButton, QScrollArea, QSplitter, QTableWidget, QTableWidgetItem,
    QVBoxLayout, QWidget,
)

import wedge_help as help_text
import wedge_project as model
import wedge_report as report
import wedge_room as room
from wedge_room_draw import COLORS, draw_deviation_grid, draw_perspective, draw_room
import wedge_theme as theme


class RoomPage(QWidget):
    def __init__(self, window, numeric_input, input_guide, worker):
        super().__init__()
        self.window = window
        self.numeric_input = numeric_input
        self.worker_class = worker
        self.thread = self.worker = None
        self.result = self.result_key = None
        self.error = ""
        self.loading = False
        self.inputs, self.labels, self.rows = {}, {}, {}
        self.face_inputs, self.trace_inputs, self.kind_inputs = {}, {}, {}
        self.timer = QTimer(self, interval=300, singleShot=True)
        self.timer.timeout.connect(self.redraw)
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        split = QSplitter(Qt.Orientation.Horizontal)
        split.setChildrenCollapsible(False)
        layout.addWidget(split)
        left = QWidget()
        left.setMinimumWidth(370)
        col = QVBoxLayout(left)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self.form_widget = QWidget()
        self.form_column = QVBoxLayout(self.form_widget)
        self.form_column.setContentsMargins(0, 0, 8, 0)
        scroll.setWidget(self.form_widget)
        col.addWidget(scroll, 1)
        self.guide = input_guide(self.reset_field)
        col.addWidget(self.guide)
        split.addWidget(left)
        self.build_form()

        right = QWidget()
        right.setMinimumWidth(345)
        visual = QVBoxLayout(right)
        visual.addWidget(theme.heading("室の図と計算結果"))
        views = QHBoxLayout()
        self.view_buttons = []
        self.view = 0
        for view, label in enumerate(("平面・断面", "パース", "結果")):
            control = QPushButton(label)
            control.clicked.connect(lambda _, i=view: self.set_view(i))
            self.view_buttons.append(control)
            views.addWidget(control)
        views.addStretch()
        visual.addLayout(views)
        self.result_trace = QComboBox()
        self.result_trace.setAccessibleName("表示する測線")
        self.result_trace.currentIndexChanged.connect(self.redraw)
        visual.addWidget(self.result_trace)
        self.figure = Figure(facecolor=theme.SURF)
        self.canvas = FigureCanvasQTAgg(self.figure)
        self.canvas.setMinimumHeight(350)
        self.plot_scroll = QScrollArea()
        self.plot_scroll.setWidgetResizable(True)
        self.plot_scroll.setFrameShape(QScrollArea.Shape.NoFrame)
        self.plot_scroll.setWidget(self.canvas)
        visual.addWidget(self.plot_scroll, 1)
        self.table = QTableWidget()
        table_font = self.table.font()
        table_font.setPointSize(8)
        self.table.setFont(table_font)
        self.table.horizontalHeader().setFont(table_font)
        self.table.setMinimumHeight(128)
        self.table.setMaximumHeight(182)
        self.table.verticalHeader().hide()
        self.table.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOn)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Stretch)
        self._table_layout = None
        self.table.viewport().installEventFilter(self)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        visual.addWidget(self.table)
        self.note = theme.dim_label(QLabel())
        self.note.setWordWrap(True)
        visual.addWidget(self.note)
        split.addWidget(right)
        split.setSizes([370, 1050])
        split.setStretchFactor(1, 1)

        self.bar = theme.ActionBar()
        self.status = QLabel()
        self.calculate_button = theme.set_role(QPushButton("逆二乗を計算"), "primary")
        self.calculate_button.clicked.connect(self.calculate)
        self.bar.add_buttons(self.calculate_button)
        self.bar.add_status(self.status)

    @property
    def settings(self):
        return self.window.project.room

    @property
    def current_result(self):
        if self.result is not None and self.result_key == room.calculation_key(self.window.project):
            return self.result
        return None

    def group(self, title):
        group = QGroupBox(title)
        self.form_column.addWidget(group)
        return QFormLayout(group)

    def add_input(self, layout, key, options=None, *, step=1, integer=False):
        title = help_text.ALL_HELP[key][0]
        if options is not None:
            edit = QComboBox()
            edit.addItems(options)
            edit.currentTextChanged.connect(lambda value: self.change(key, value))
        elif isinstance(help_text._DEFAULTS[key], bool):
            edit = QCheckBox("空気吸収を入れる")
            edit.toggled.connect(lambda value: self.change(key, value))
        else:
            edit = self.numeric_input(step, integer)
            edit.textChanged.connect(lambda value: self.change(key, value))
        label = QLabel(title)
        row = self.window._with_guide(key, edit, label)
        layout.addRow(label, row)
        self.inputs[key], self.labels[key], self.rows[key] = edit, label, row

    def build_form(self):
        form = self.group("室")
        kinds = QWidget()
        buttons = QHBoxLayout(kinds)
        buttons.setContentsMargins(0, 0, 0, 0)
        for kind in (model.HEMI, model.ANECHOIC):
            option = QRadioButton(kind)
            option.toggled.connect(lambda checked, value=kind: self.change_kind(value) if checked else None)
            self.kind_inputs[kind] = option
            buttons.addWidget(option)
        form.addRow("室の種類", self.window._with_guide("room_kind", kinds))
        for axis in "xyz":
            self.add_input(form, f"room_{axis}", step=100)
        self.dimensions = QLabel()
        self.dimensions.setWordWrap(True)
        self.dimensions.setStyleSheet("color: #2c5a85;")
        form.addRow(self.dimensions)

        form = self.group("楔の割り当て")
        for name in (*model.FACE_NAMES[:4], "天井", "床"):
            edit = QComboBox()
            edit.currentIndexChanged.connect(lambda _, face=name: self.change_face(face))
            form.addRow(name, self.window._with_guide("face_keys", edit))
            self.face_inputs[name] = edit

        form = self.group("音源と計算")
        self.add_input(form, "source_mode", (model.FLOOR_CENTER, model.ROOM_CENTER, model.CUSTOM_SOURCE))
        for axis in "xyz":
            self.add_input(form, f"source_{axis}", step=100)
        self.add_input(form, "reflection_plane", model.REFLECTION_PLANES)
        self.add_input(form, "reflection_offset_mm", step=10)
        self.add_input(form, "reflection_order", integer=True)
        self.add_input(form, "summation", (model.COMPLEX_SUM, model.ENERGY_SUM))
        self.add_input(form, "room_frequency", (model.BAND, model.ROOM_SINGLE))
        self.add_input(form, "room_f_min", step=10)
        self.add_input(form, "room_f_max", step=100)
        self.add_input(form, "air_absorption")
        self.add_input(form, "room_temperature")
        self.add_input(form, "humidity", step=5)

        form = self.group("測線")
        traces = QWidget()
        choices = QVBoxLayout(traces)
        choices.setContentsMargins(0, 0, 0, 0)
        choices.setSpacing(2)
        for i, name in enumerate(room.TRACE_NAMES):
            check = QCheckBox(f"{i + 1}  {name}")
            check.setStyleSheet(f"color: {COLORS[i]};")
            check.toggled.connect(self.change_traces)
            choices.addWidget(check)
            self.trace_inputs[i] = check
        form.addRow(self.window._with_guide("traces", traces))
        self.add_input(form, "measurement_range", step=.1)
        self.add_input(form, "evaluation_range", step=.1)
        self.add_input(form, "reference", (model.LEAST_SQUARES, model.DIRECT))

    def refresh(self, *, reset_result=False):
        if reset_result:
            self.result = self.result_key = None
            self.error = ""
            self.set_view(0, redraw=False)
        self.loading = True
        try:
            hemi = self.settings.room_kind == model.HEMI
            for kind, edit in self.kind_inputs.items():
                edit.setChecked(kind == self.settings.room_kind)
            source = self.inputs["source_mode"]
            source.clear()
            source.addItems((model.FLOOR_CENTER, model.ROOM_CENTER, model.CUSTOM_SOURCE) if hemi
                            else (model.ROOM_CENTER, model.CUSTOM_SOURCE))
            self.window._set_widgets(self.inputs, self.settings)
            for name, edit in self.face_inputs.items():
                edit.clear()
                if name == "床" and hemi:
                    edit.addItem("剛（半無響室）")
                    edit.setEnabled(False)
                else:
                    edit.setEnabled(True)
                    conditions = self.window.project.conditions
                    edit.addItem(f"先頭の条件（{conditions[0].name}）", None)
                    for condition in conditions:
                        edit.addItem(condition.name, condition.key)
                    edit.setCurrentIndex(max(0, edit.findData(self.settings.face_keys.get(name))))
            for i, check in self.trace_inputs.items():
                check.setChecked(i in self.settings.traces)
        finally:
            self.loading = False
        self.settings_changed()

    def change_kind(self, kind):
        if self.loading:
            return
        settings = self.settings
        settings.room_kind = kind
        if settings.source_mode != model.CUSTOM_SOURCE:
            settings.source_mode = self.default_for("source_mode")
        settings.traces = self.default_for("traces")
        self.refresh()
        self.changed()

    def change(self, key, value):
        if not self.loading:
            setattr(self.settings, key, value)
            self.changed()

    def change_face(self, name):
        if not self.loading:
            key = self.face_inputs[name].currentData()
            if key is None:
                self.settings.face_keys.pop(name, None)
            else:
                self.settings.face_keys[name] = key
            self.changed()

    def change_traces(self):
        if not self.loading:
            self.settings.traces = [i for i, check in self.trace_inputs.items() if check.isChecked()]
            self.changed()

    def reset_field(self, key):
        if key is None:
            return
        if key == "room_kind":
            self.change_kind(model.HEMI)
            return
        setattr(self.settings, key, self.default_for(key))
        self.refresh()
        self.changed()

    def default_for(self, key):
        kind = model.HEMI if key == "room_kind" else self.settings.room_kind
        return getattr(model.RoomSettings(room_kind=kind), key)

    def differs_from_default(self, key):
        value, default = getattr(self.settings, key), self.default_for(key)
        if isinstance(default, str):
            try:
                return float(value) != float(default)
            except ValueError:
                pass
        return value != default

    def changed(self):
        self.error = ""
        self.settings_changed()
        self.window._touch()

    def settings_changed(self):
        self.inputs["reflection_offset_mm"].setEnabled(self.settings.reflection_plane == model.CUSTOM_PLANE)
        custom = self.settings.source_mode == model.CUSTOM_SOURCE
        for axis in "xyz":
            for control in (self.labels[f"source_{axis}"], self.rows[f"source_{axis}"]):
                control.setVisible(custom)
        for key, label in self.labels.items():
            label.setStyleSheet(f"color: {theme.ACC}; background: {theme.ACC_SOFT}; font-weight: bold;"
                                if self.differs_from_default(key) else "")
        if self.guide.key:
            self.window._show_guide(self.guide.key)
        self.update_state()
        if self.window.tabs.currentIndex() == self.window.room_index:
            self.timer.start()

    def update_state(self):
        fresh = self.current_result is not None
        stale = self.result is not None and not fresh
        running = self.thread is not None
        self.calculate_button.setEnabled(not running)
        self.status.setText("逆二乗を計算中…" if running else self.error if self.error else
                            "計算結果が古いです。逆二乗を再計算してください。" if stale else
                            "計算が完了しました。出力は「体裁・出力」で行えます。" if fresh else
                            "室、楔、音源と測線を設定して計算してください。")
        theme.set_tone(self.status, "error" if self.error else "warn" if stale else None)
        self.window.rail.set_state(self.window.room_index, "計算中" if running else "計算済み" if fresh else "古い結果" if stale
                                   else self.settings.room_kind, done=fresh, warn=stale)

    def set_view(self, view, *, redraw=True):
        self.view = view
        for i, button in enumerate(self.view_buttons):
            theme.set_role(button, "primary" if i == view else "quiet")
        if redraw:
            self.redraw()

    def redraw(self):
        self.figure.clear()
        showing_result = self.view == 2
        result = self.current_result
        rows = (len(result.frequencies)+1)//2 if showing_result and result is not None else 0
        self.canvas.setMinimumHeight(max(350, 145*rows + 30))
        self.result_trace.setVisible(showing_result and result is not None)
        self.table.setVisible(showing_result and result is not None)
        self.note.setText(" ".join(room.notes(self.settings)[:2]))
        try:
            geometry = result.geometry if result else room.geometry_for(self.window.project)
            self.dimensions.setText("楔先端間　" + " × ".join(f"{v*1000:g}" for v in geometry.size) + " mm")
            warnings = " ／ ".join(t.warning for t in geometry.traces if t.warning)
            with rc_context(report.report_style()):
                if showing_result:
                    if result:
                        index = max(0, self.result_trace.currentIndex())
                        draw_deviation_grid(self.figure, result, index, range(len(result.frequencies)), rows=rows)
                        self.plot_scroll.verticalScrollBar().setValue(0)
                    else:
                        self.figure.text(.5, .5, "逆二乗を計算してください", ha="center")
                elif self.view == 1:
                    draw_perspective(self.figure, geometry)
                else:
                    draw_room(self.figure, geometry)
            if showing_result and result:
                boundary = float(result.settings.evaluation_range)
                short = [f"{trace.name}（{trace.distances[trace.evaluate][-1]:g} m）"
                         for trace in result.geometry.traces if trace.evaluation_summary(boundary)[2]]
                self.note.setText("\n".join(filter(None, (
                    "赤破線：偏差　青線：許容上限　赤線：許容下限",
                    result.geometry.traces[index].warning,
                    "表の着色は許容偏差の超過を示します（参考）。",
                    f"指定の成立範囲 {boundary:g} m に未到達の測線　" + "、".join(short) if short else ""))))
            else:
                self.note.setText("\n".join(filter(None, (warnings, *room.notes(self.settings)[:2]))))
        except ValueError as error:
            self.dimensions.setText(str(error))
            self.figure.text(.5, .5, "室の入力を確認してください", ha="center")
        # 遅延描画でも帳票と同じ日本語フォントを使用する。
        with rc_context(report.report_style()):
            report._fix_mixed_fonts(self.figure)
            self.canvas.draw()

    def calculate(self):
        if self.thread is not None:
            return
        self.project_in_progress = self.window.project
        snapshot = deepcopy(self.window.project)
        self.pending_key = room.calculation_key(snapshot)
        self.pending_result = None
        self.error = ""
        self.thread = QThread(self)
        self.worker = self.worker_class(snapshot, room.calculate)
        self.worker.moveToThread(self.thread)
        self.thread.started.connect(self.worker.run)
        self.worker.completed.connect(self.receive_result)
        self.worker.completed.connect(self.thread.quit)
        self.thread.finished.connect(self.worker.deleteLater)
        self.thread.finished.connect(self.calculation_finished)
        self.thread.finished.connect(self.thread.deleteLater)
        self.thread.start()
        self.update_state()
        self.window._update_state()

    @Slot(object, object)
    def receive_result(self, result, error):
        self.pending_result = result, error

    @Slot()
    def calculation_finished(self):
        self.thread = self.worker = None
        result, error = self.pending_result
        if (self.project_in_progress is self.window.project
                and self.pending_key == room.calculation_key(self.window.project)):
            if error:
                self.error = str(error)
                self.result = self.result_key = None
            else:
                self.result, self.result_key = result, self.pending_key
                self.fill_table(result)
                self.set_view(2, redraw=False)
        self.update_state()
        self.window._update_state()
        if self.window.tabs.currentIndex() == self.window.output_index:
            self.window.redraw_preview()
        elif self.window.tabs.currentIndex() == self.window.room_index:
            self.redraw()

    def fill_table(self, result):
        with QSignalBlocker(self.result_trace):
            self.result_trace.clear()
            self.result_trace.addItems([t.name for t in result.geometry.traces])
        self._layout_table(result)

    def eventFilter(self, watched, event):
        if watched is self.table.viewport() and event.type() == QEvent.Type.Resize:
            result = self.current_result
            if result is not None:
                self._layout_table(result)
        return super().eventFilter(watched, event)

    def _layout_table(self, result):
        # 狭い窓や帯域が多い条件では、後続の帯域を下の段に送る。
        traces = result.geometry.traces
        heading = "最大|ΔL|[dB]／帯域[Hz]"
        # 見出しは数字だけにし（単位は左上に 1 回）、幅は見出し側の書体と余白で測る（12-04 見出しの欠けの修正）。
        headers = [f"{f:g}" for f in result.frequencies]
        metrics, head_metrics = self.table.fontMetrics(), self.table.horizontalHeader().fontMetrics()
        width = lambda texts: max(max(map(metrics.horizontalAdvance, texts)),
                                  max(map(head_metrics.horizontalAdvance, texts)))
        name_width = width([heading, *(t.name for t in traces)]) + 16
        band_width = width([*headers, *(f"{v:.2f}" for v in result.maximum.flat)]) + 16
        count = max(1, min(len(headers), (self.table.viewport().width() - name_width)//band_width))
        if self._table_layout == (id(result), count, name_width):
            return
        self._table_layout = (id(result), count, name_width)
        self.table.clear()
        self.table.setColumnCount(count + 1)
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(0, name_width)
        self.table.setHorizontalHeaderLabels([heading, *headers[:count]])
        blocks = (len(headers) + count - 1)//count
        self.table.setRowCount(blocks*(len(traces)+1)-1)
        row = 0
        for start in range(0, len(headers), count):
            end = start + count
            if start:
                for j, value in enumerate([heading, *headers[start:end]]):
                    item = QTableWidgetItem(value)
                    item.setBackground(QColor("#eef1f3"))
                    if j:
                        item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                    self.table.setItem(row, j, item)
                row += 1
            for trace, values in zip(traces, result.maximum):
                self.table.setItem(row, 0, QTableWidgetItem(trace.name))
                for j, (value, tolerance) in enumerate(zip(values[start:end], result.tolerance[start:end]), 1):
                    item = QTableWidgetItem(f"{value:.2f}")
                    item.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
                    item.setToolTip(f"{'超過' if value > tolerance else '許容内'}（参考）／許容 ±{tolerance:g} dB")
                    if value > tolerance:
                        item.setBackground(QColor("#f8ddd7"))
                    self.table.setItem(row, j, item)
                row += 1
