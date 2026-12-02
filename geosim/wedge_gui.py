"""吸音楔の寸法確認と反射係数の比較画面。"""

import json
from dataclasses import dataclass
from pathlib import Path
from queue import Empty, Queue
from threading import Thread
import tkinter as tk
from tkinter import filedialog, ttk

import numpy as np
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from matplotlib.ticker import FixedLocator, FuncFormatter

import absorption as ab
import dialog_dirs as dd
import plots
from table import write_frequency_table
import wedge_absorber as wa


REMAINING = "残存テーパ＋切り落とし"
LEGACY = "旧 EXE（TL＝切断前、CL）"
CUT_LENGTH = "切り落とし長"
CUT_WIDTH = "カット面の幅"
ISOTHERMAL = "等温"
RELAXATION = "熱緩和"
THIRD = "1/3 オクターブ中心"
BAND = "1/3 オクターブ帯域平均"
OCTAVE = "1/1 オクターブ中心"
SINGLE = "単一周波数"
CONTINUOUS = "連続（1/24 oct）"
FREQUENCY_MODES = (THIRD, BAND, OCTAVE, SINGLE, CONTINUOUS)
METRICS = {"|R|": "|R|", "吸音率": "吸音率 α", "位相_rad": "位相 [rad]"}
DEFAULT_INPUTS = {
    "flow_resistance": "4000", "ry_ratio": "1.0", "thermal": ISOTHERMAL,
    "auto_thermal": True, "relaxation_frequency": "1000", "temperature": "20",
    "dimensions": REMAINING, "taper_length": "200", "tip_mode": CUT_LENGTH,
    "cut_length": "0", "cut_width": "0", "base_length": "100", "air_length": "0",
    "width": "200", "reference_plane": "0", "segments": "20", "modes": "2",
    "frequency_mode": THIRD, "f_min": "50", "f_max": "1000", "frequencies": "125",
}


def _number(values, key, label, convert=float):
    try:
        return convert(values[key])
    except (TypeError, ValueError):
        kind = "整数" if convert is int else "数値"
        raise ValueError(f"{label}には{kind}を入力してください") from None


def reflection_arguments(values):
    """画面の文字列と mm 寸法を計算 API の引数に変換する（Tk に依存しない）。"""
    def metres(key, label):
        return _number(values, key, label) / 1000

    taper = metres("taper_length", "テーパ長")
    base = metres("base_length", "ベース長")
    air = metres("air_length", "空気層")
    width = metres("width", "ベース幅 W")
    legacy = values["dimensions"] == LEGACY
    if values["tip_mode"] == CUT_WIDTH:
        cut = wa.cut_length_from_width(taper, width, metres("cut_width", CUT_WIDTH),
                                       legacy=legacy)
    else:
        cut = metres("cut_length", CUT_LENGTH)
    dimensions = (wa.from_legacy_dimensions(taper, base, air, cut, width) if legacy else
                  dict(taper_length=taper, base_length=base, air_length=air,
                       width=width, cut_length=cut))
    thermal = "relaxation" if values["thermal"] == RELAXATION else "isothermal"
    manual_thermal = thermal == "relaxation" and not values["auto_thermal"]
    args = dict(
        **dimensions, flow_resistance=_number(values, "flow_resistance", "流れ抵抗"),
        ry_ratio=_number(values, "ry_ratio", "流れ抵抗比"),
        temperature=_number(values, "temperature", "温度"),
        reference_plane=metres("reference_plane", "位相の基準面"),
        segments=_number(values, "segments", "段数", int),
        modes=_number(values, "modes", "モード数", int),
    )
    wa._check_inputs(**args)
    args.update(thermal=thermal, relaxation_frequency=(
        _number(values, "relaxation_frequency", "熱緩和の周波数") if manual_thermal else None))
    return args


@dataclass
class ReflectionResult:
    frequencies: np.ndarray
    rows: dict
    curve_frequencies: np.ndarray
    curve_rows: dict
    cutoff: float | None
    mode: str
    label: str
    inputs: dict


def _reflection_rows(reflection):
    return {"|R|": abs(reflection), "位相_rad": np.angle(reflection),
            "吸音率": wa.absorption_coefficient(reflection)}


def calculate(values, args):
    """表の点と連続曲線を計算する。ワーカースレッドから呼び出す。"""
    mode = values["frequency_mode"]
    if mode == SINGLE:
        try:
            frequencies = wa._check_frequencies(
                [float(part.strip()) for part in values["frequencies"].split(",")])
        except ValueError:
            raise ValueError("周波数は正の数をカンマで区切って入力してください") from None
        low, high = min(frequencies), max(frequencies)
    else:
        low = _number(values, "f_min", "周波数の下限")
        high = _number(values, "f_max", "周波数の上限")
    curve_frequencies = wa.frequency_grid(low, high)
    if mode in (THIRD, BAND, OCTAVE):
        nominal = ab.THIRD_OCTAVE_NOMINAL if mode != OCTAVE else ab.THIRD_OCTAVE_NOMINAL[1::3]
        frequencies = np.array([f for f in nominal if low <= f <= high])
        if not frequencies.size:
            raise ValueError("指定範囲に中心周波数の呼び値がありません")
        if mode == BAND:
            magnitude, absorption = wa.band_reflection(frequencies, **args)
            rows = {"|R|": magnitude, "吸音率": absorption}
        else:
            rows = _reflection_rows(wa.wedge_reflection(ab.exact_midband(frequencies), **args))
    elif mode == SINGLE:
        rows = _reflection_rows(wa.wedge_reflection(frequencies, **args))
    curve_rows = _reflection_rows(wa.wedge_reflection(curve_frequencies, **args))
    if mode == CONTINUOUS:
        frequencies, rows = curve_frequencies, curve_rows
    cutoff = wa.cutoff_frequency(**args, f_min=min(10., low), f_max=high)
    label = f"{args['flow_resistance']:g}・{values['thermal']}"
    return ReflectionResult(frequencies, rows, curve_frequencies, curve_rows, cutoff,
                            mode, label, values)


class WedgeApp:
    def __init__(self, root):
        self.root = root
        root.title("吸音楔の計算 — NEA GeoSim")
        root.geometry("1160x860")
        root.minsize(820, 620)
        plots.use_japanese_font()
        self.inputs = {key: (tk.BooleanVar if isinstance(value, bool) else tk.StringVar)(
            root, value=value) for key, value in DEFAULT_INPUTS.items()}
        self.auto = tk.BooleanVar(root, value=True)
        self.metric = tk.StringVar(root, value="|R|")
        self.label = tk.StringVar(root)
        self.status = tk.StringVar(root)
        self.cut_note = tk.StringVar(root)
        self.thermal_note = tk.StringVar(root)
        self.shape_note = tk.StringVar(root)
        self.result = None
        self.comparisons = []
        self._revision = 0
        self._shape_timer = self._auto_timer = None
        self._loading = self._working = False
        self._pending = None
        self._finished = Queue()
        self.entries = {}
        self._build()
        for variable in self.inputs.values():
            variable.trace_add("write", self._input_changed)
        self._input_changed()
        self._poll_results()

    def _build(self):
        frame = ttk.Frame(self.root, padding=10)
        frame.pack(fill="both", expand=True)
        frame.columnconfigure(1, weight=1)
        frame.rowconfigure(0, weight=1)
        left = ttk.Frame(frame, padding=(0, 0, 10, 0))
        left.grid(row=0, column=0, sticky="nsew")
        left.rowconfigure(0, weight=1)
        pane = tk.Canvas(left, width=343, highlightthickness=0)
        pane.grid(row=0, column=0, sticky="nsew")
        scrollbar = ttk.Scrollbar(left, orient="vertical", command=pane.yview)
        scrollbar.grid(row=0, column=1, sticky="ns")
        pane.configure(yscrollcommand=scrollbar.set)
        form = ttk.Frame(pane, padding=(0, 0, 6, 0))
        window = pane.create_window(0, 0, anchor="nw", window=form)
        form.bind("<Configure>", lambda event: pane.configure(scrollregion=pane.bbox("all")))
        pane.bind("<Configure>", lambda event: pane.itemconfigure(window, width=event.width))
        self._build_inputs(form)
        for widget in (pane, form, *form.winfo_children()):
            self._bind_scroll(widget, pane)

        actions = ttk.Frame(left, padding=(0, 8, 0, 0))
        actions.grid(row=1, column=0, columnspan=2, sticky="ew")
        ttk.Button(actions, text="計算", command=self.request_calculation).grid(
            row=0, column=0, sticky="ew", padx=(0, 5), pady=2)
        ttk.Checkbutton(actions, text="自動計算", variable=self.auto, command=self._auto_changed
                        ).grid(row=0, column=1, sticky="w")
        ttk.Button(actions, text="条件を開く…", command=self._open).grid(
            row=1, column=0, sticky="ew", padx=(0, 5), pady=2)
        self.save_button = ttk.Button(actions, text="結果を保存…", command=self._save)
        self.save_button.grid(row=1, column=1, sticky="ew")

        tabs = ttk.Notebook(frame)
        tabs.grid(row=0, column=1, sticky="nsew")
        figures = ttk.Frame(tabs, padding=5)
        table = ttk.Frame(tabs, padding=5)
        tabs.add(figures, text="形状・グラフ")
        tabs.add(table, text="表")
        figures.columnconfigure(0, weight=1)
        figures.rowconfigure(0, weight=1, uniform="figures")
        figures.rowconfigure(3, weight=1, uniform="figures")
        self.shape = Figure(figsize=(6.6, 3), layout="tight")
        self.shape_ax = self.shape.subplots()
        self.shape_canvas = FigureCanvasTkAgg(self.shape, master=figures)
        self.shape_canvas.get_tk_widget().grid(row=0, column=0, sticky="nsew")
        # 計算条件の注記は狭い枠では楔に重なるので図の外に出す（保存する PNG には枠で入る）
        ttk.Label(figures, textvariable=self.shape_note, foreground="#555", anchor="w").grid(
            row=1, column=0, sticky="ew", padx=5, pady=(2, 4))
        tools = ttk.Frame(figures, padding=(5, 0))
        tools.grid(row=2, column=0, sticky="ew")
        ttk.Label(tools, text="縦軸").pack(side="left")
        axis = ttk.Combobox(tools, state="readonly", width=10, values=tuple(METRICS.values()))
        axis.set(METRICS[self.metric.get()])
        axis.pack(side="left", padx=(4, 10))
        axis.bind("<<ComboboxSelected>>", lambda event: self._metric_changed(axis.current()))
        self.axis_selector = axis
        ttk.Label(tools, text="比較名").pack(side="left")
        ttk.Entry(tools, textvariable=self.label, width=13).pack(side="left", padx=4)
        self.compare_button = ttk.Button(tools, text="比較に残す", command=self._compare)
        self.compare_button.pack(side="left", padx=(0, 4))
        ttk.Button(tools, text="比較を消す", command=self._clear_comparisons).pack(side="left")
        self.graph = Figure(figsize=(6.6, 3), layout="tight")
        self.graph_ax = self.graph.subplots()
        self.graph_canvas = FigureCanvasTkAgg(self.graph, master=figures)
        self.graph_canvas.get_tk_widget().grid(row=3, column=0, sticky="nsew")
        self._draw_graph()

        table.columnconfigure(0, weight=1)
        table.rowconfigure(0, weight=1)
        self.tree = ttk.Treeview(table, show=("tree", "headings"), selectmode="none")
        self.tree.heading("#0", text="周波数 [Hz]")
        self.tree.column("#0", width=105, stretch=False)
        bar = ttk.Scrollbar(table, orient="horizontal", command=self.tree.xview)
        self.tree.configure(xscrollcommand=bar.set)
        self.tree.grid(row=0, column=0, sticky="nsew")
        bar.grid(row=1, column=0, sticky="ew")
        self.status_label = ttk.Label(frame, textvariable=self.status, anchor="w", wraplength=0)
        self.status_label.grid(row=1, column=0, columnspan=2, sticky="ew", pady=(6, 0))
        self.status_label.bind("<Configure>", self._wrap_status)

    def _wrap_status(self, event):
        if event.width != self.root.winfo_pixels(self.status_label.cget("wraplength")):
            self.status_label.configure(wraplength=event.width)

    def _bind_scroll(self, widget, pane):
        if not isinstance(widget, ttk.Combobox):
            widget.bind("<MouseWheel>", lambda event: pane.yview_scroll(
                -1 if event.delta > 0 else 1, "units"))
        widget.bind("<Button-4>", lambda event: pane.yview_scroll(-1, "units"))
        widget.bind("<Button-5>", lambda event: pane.yview_scroll(1, "units"))
        for child in widget.winfo_children():
            self._bind_scroll(child, pane)

    def _build_inputs(self, form):
        def group(title):
            section = ttk.LabelFrame(form, text=title, padding=(7, 3))
            section.pack(fill="x", pady=(0, 5))
            section.columnconfigure(1, weight=1)
            return section

        def field(section, row, key, label, choices=()):
            caption = ttk.Label(section, text=label)
            caption.grid(row=row, column=0, sticky="w", padx=(0, 5), pady=1)
            widget = (ttk.Combobox(section, values=choices, state="readonly", width=19,
                                   textvariable=self.inputs[key]) if choices else
                      ttk.Entry(section, width=12, textvariable=self.inputs[key]))
            widget.grid(row=row, column=1, sticky="ew", pady=1)
            self.entries[key] = widget
            return caption

        material = group("材料")
        field(material, 0, "flow_resistance", "流れ抵抗 [Pa·s/m²]")
        field(material, 1, "ry_ratio", "流れ抵抗比 r_y/r_x")
        field(material, 2, "thermal", "体積弾性率", (ISOTHERMAL, RELAXATION))
        self.auto_thermal = ttk.Checkbutton(material, text="流れ抵抗から自動",
                                            variable=self.inputs["auto_thermal"])
        self.auto_thermal.grid(row=3, column=1, sticky="w")
        field(material, 4, "relaxation_frequency", "熱緩和 f_T [Hz]")
        ttk.Label(material, textvariable=self.thermal_note, foreground="#666").grid(
            row=5, column=1, sticky="w")
        field(material, 6, "temperature", "温度 [℃]")

        geometry = group("形状寸法 [mm]")
        field(geometry, 0, "dimensions", "寸法の入れ方", (REMAINING, LEGACY))
        self.taper_caption = field(geometry, 1, "taper_length", "残存テーパ長")
        field(geometry, 2, "tip_mode", "先端の指定", (CUT_LENGTH, CUT_WIDTH))
        self.cut_labels = [
            field(geometry, 3, "cut_length", CUT_LENGTH),
            field(geometry, 3, "cut_width", CUT_WIDTH),
        ]
        ttk.Label(geometry, textvariable=self.cut_note, foreground="#666").grid(
            row=4, column=0, columnspan=2, sticky="w")
        field(geometry, 5, "base_length", "ベース長")
        field(geometry, 6, "air_length", "空気層")
        field(geometry, 7, "width", "ベース幅 W")
        field(geometry, 8, "reference_plane", "位相の基準面")

        solver = group("計算")
        field(solver, 0, "segments", "段数")
        field(solver, 1, "modes", "モード数")
        frequency = group("周波数 [Hz]")
        field(frequency, 0, "frequency_mode", "方式", FREQUENCY_MODES)
        field(frequency, 1, "f_min", "下限")
        field(frequency, 2, "f_max", "上限")
        field(frequency, 3, "frequencies", "周波数（カンマ区切り）")

    def _snapshot(self):
        return {key: variable.get() for key, variable in self.inputs.items()}

    def _set_status(self, message, error=False):
        self.status.set(message)
        self.status_label.configure(foreground="#a51e22" if error else "")

    def _cancel_timer(self, name):
        timer = getattr(self, name)
        if timer is not None:
            self.root.after_cancel(timer)
            setattr(self, name, None)

    def _input_changed(self, *_):
        if self._loading:
            return
        self._revision += 1
        self._pending = None
        self.label.set("")
        self._cancel_timer("_shape_timer")
        self._shape_timer = self.root.after(300, self._draw_shape)
        values = self._snapshot()
        thermal = values["thermal"] == RELAXATION
        self.auto_thermal.state(["!disabled" if thermal else "disabled"])
        self.entries["relaxation_frequency"].state(
            ["!disabled" if thermal and not values["auto_thermal"] else "disabled"])
        width_mode = values["tip_mode"] == CUT_WIDTH
        for index, key in enumerate(("cut_length", "cut_width")):
            for widget in (self.cut_labels[index], self.entries[key]):
                if index == width_mode:
                    widget.grid()
                else:
                    widget.grid_remove()
        self.taper_caption.configure(text="切断前のテーパ長 TL" if values["dimensions"] == LEGACY
                                     else "残存テーパ長")
        single = values["frequency_mode"] == SINGLE
        for key in ("f_min", "f_max", "frequencies"):
            self.entries[key].state(["!disabled" if single == (key == "frequencies")
                                     else "disabled"])
        self._set_status("入力を更新しました（グラフと表は前回の結果）"
                         if self.result is not None else "入力を更新しました")
        self._update_actions()
        self._auto_changed()

    def _auto_changed(self):
        self._cancel_timer("_auto_timer")
        if self.auto.get():
            self._auto_timer = self.root.after(800, self.request_calculation)

    def _draw_shape(self):
        self._shape_timer = None
        values = self._snapshot()
        self.cut_note.set("")
        self.thermal_note.set("")
        self.shape_note.set("")
        ax = self.shape_ax
        ax.clear()
        try:
            args = reflection_arguments(values)
            wa.draw_wedge_shape(ax, **args, show_notes=False)
            self.shape_note.set("条件：" + "／".join(wa.shape_notes(**args)))
            if values["tip_mode"] == CUT_WIDTH:
                self.cut_note.set(f"換算後の切り落とし長 {args['cut_length'] * 1000:.5g} mm")
            if args["thermal"] == "relaxation" and values["auto_thermal"]:
                ft = wa.relaxation_frequency_from_flow(args["flow_resistance"], args["temperature"])
                self.thermal_note.set(f"見積り {ft:.5g} Hz")
        except ValueError as error:
            ax.set_axis_off()
            self._set_status(str(error), error=True)
        self.shape_canvas.draw_idle()

    def request_calculation(self):
        self._cancel_timer("_auto_timer")
        if self._working:
            self._pending = self._revision
            self._set_status("計算中…")
            return
        revision = self._revision
        values = self._snapshot()
        try:
            args = reflection_arguments(values)
        except ValueError as error:
            self._set_status(str(error), error=True)
            return
        self._set_status("計算中…")
        self._working = True

        def work():
            try:
                result = calculate(values, args)
            except Exception as error:
                self._finished.put((revision, None, error))
            else:
                self._finished.put((revision, result, None))

        Thread(target=work, daemon=True).start()

    def _poll_results(self):
        try:
            revision, result, error = self._finished.get_nowait()
        except Empty:
            pass
        else:
            self._working = False
            if revision == self._revision:
                if error is None:
                    self.result = result
                    if not self.label.get():
                        self.label.set(result.label)
                    self._draw_graph()
                    self._fill_table()
                    self._set_status(f"計算完了（{len(result.frequencies)} 周波数）")
                else:
                    self._set_status(str(error), error=True)
                self._update_actions()
            pending, self._pending = self._pending, None
            if pending == self._revision and revision != self._revision:
                self.request_calculation()
        self.root.after(50, self._poll_results)

    def _update_actions(self):
        current = self.result is not None and self.result.inputs == self._snapshot()
        self.save_button.state(["!disabled" if current else "disabled"])
        self.compare_button.state(["!disabled" if current and len(self.comparisons) < 6
                                   else "disabled"])

    def _metric_changed(self, index):
        self.metric.set(tuple(METRICS)[index])
        self._draw_graph()

    def _compare(self):
        self.comparisons.append((self.label.get().strip() or self.result.label, self.result))
        self._draw_graph()
        self._update_actions()

    def _clear_comparisons(self):
        self.comparisons.clear()
        self._draw_graph()
        self._update_actions()

    def _draw_graph(self):
        ax = self.graph_ax
        ax.clear()
        metric = self.metric.get()
        ax.set(xscale="log", xlabel="周波数 [Hz]", ylabel=METRICS[metric])
        ax.xaxis.set_major_locator(FixedLocator(ab.THIRD_OCTAVE_NOMINAL))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, pos: f"{value:g}"))
        ax.tick_params(axis="x", labelrotation=45, labelsize=8)
        ax.grid(True, alpha=.25)
        if metric != "位相_rad":
            ax.axhline(.1 if metric == "|R|" else .99, color="#777", lw=.8, ls="--")
        curves = [(name, result, f"C{index + 1}")
                  for index, (name, result) in enumerate(self.comparisons)]
        if self.result is not None:
            curves.append(("現在", self.result, "C0"))
        for name, result, color in curves:
            cutoff = f"{result.cutoff:.3g} Hz" if result.cutoff is not None else "探索範囲で未到達"
            label = f"{name}（fc {cutoff}）"
            ax.plot(result.curve_frequencies, result.curve_rows[metric], color=color,
                    lw=1.1, alpha=.55, label=label)
            if metric in result.rows and result.mode != CONTINUOUS:
                ax.plot(result.frequencies, result.rows[metric], color=color, ls="none",
                        marker="s" if result.mode == BAND else "o", ms=4)
            elif len(result.curve_frequencies) == 1:
                ax.plot(result.curve_frequencies, result.curve_rows[metric], color=color,
                        ls="none", marker="o", ms=4)
        if curves:
            ax.legend(fontsize=8, ncol=2 if len(curves) > 3 else 1, loc="best")
        else:
            ax.set_xlim(50, 1000)
        if metric == "位相_rad":
            ax.set_title("複素偏角（帯域平均の位相点なし）" if any(
                result.mode == BAND for _, result, _ in curves) else "複素偏角", fontsize=9)
        self.graph_canvas.draw_idle()

    def _fill_table(self):
        result = self.result
        self.tree.delete(*self.tree.get_children())
        columns = [f"f{index}" for index in range(len(result.frequencies))]
        self.tree.configure(columns=columns)
        for column, frequency in zip(columns, result.frequencies):
            self.tree.heading(column, text=f"{frequency:.8g}")
            self.tree.column(column, width=75, stretch=False, anchor="e")
        for name, values in result.rows.items():
            self.tree.insert("", "end", text=name, values=[f"{value:.7g}" for value in values])
        self.tree.xview_moveto(0)

    def _save(self):
        path = filedialog.asksaveasfilename(
            parent=self.root, title="結果を保存", initialdir=dd.base_dir(dd.OUTPUT),
            initialfile="吸音楔.csv", defaultextension=".csv", filetypes=[("CSV", "*.csv")])
        if not path:
            return
        path = Path(path)
        result = self.result
        if result is None or result.inputs != self._snapshot():
            self._set_status("現在の入力で計算してから保存してください", error=True)
            return
        if self._shape_timer is not None:
            self._cancel_timer("_shape_timer")
            self._draw_shape()
        try:
            write_frequency_table(path, result.frequencies, result.rows, frequency_fmt=".15g")
            # 保存する形状図は単独実行と同じ関数で描く（注記の枠も入る）
            args = reflection_arguments(result.inputs)
            wa.plot_wedge_shape(path.with_name(path.stem + "_形状.png"),
                                **args)
            self.graph.savefig(path.with_name(path.stem + "_グラフ.png"), dpi=150)
            conditions = {"inputs": result.inputs, "auto_calculate": self.auto.get(),
                          "metric": self.metric.get(), "comparison_label": self.label.get()}
            path.with_name(path.stem + "_条件.json").write_text(
                json.dumps(conditions, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        except (OSError, ValueError) as error:
            self._set_status(f"保存できませんでした。{error}", error=True)
            return
        dd.remember(dd.OUTPUT, path)
        self._set_status(f"保存しました（{path.name}、形状・グラフ PNG、条件 JSON）")

    def _open(self):
        path = filedialog.askopenfilename(
            parent=self.root, title="条件を開く", initialdir=dd.base_dir(dd.IMPORT),
            filetypes=[("条件 JSON", "*.json"), ("すべてのファイル", "*.*")])
        if not path:
            return
        try:
            conditions = json.loads(Path(path).read_text(encoding="utf-8-sig"))
            values = _read_conditions(conditions)
        except (OSError, ValueError) as error:
            self._set_status(f"条件を開けませんでした。{error}", error=True)
            return
        dd.remember(dd.IMPORT, path)
        self._loading = True
        try:
            for key, value in values.items():
                self.inputs[key].set(value)
            self.auto.set(conditions["auto_calculate"])
            self.metric.set(conditions["metric"])
            self.axis_selector.set(METRICS[self.metric.get()])
        finally:
            self._loading = False
        self._input_changed()
        self.label.set(conditions.get("comparison_label", ""))
        self._draw_graph()
        self._set_status(f"条件を開きました（{Path(path).name}）")


def _read_conditions(conditions):
    if not isinstance(conditions, dict) or not isinstance(conditions.get("inputs"), dict):
        raise ValueError("吸音楔の条件 JSON を選んでください")
    values = conditions["inputs"]
    if any(not isinstance(values.get(key), type(default)) for key, default in DEFAULT_INPUTS.items()):
        raise ValueError("条件 JSON の入力項目が不足しているか形式が違います")
    choices = {
        "dimensions": (REMAINING, LEGACY), "tip_mode": (CUT_LENGTH, CUT_WIDTH),
        "thermal": (ISOTHERMAL, RELAXATION), "frequency_mode": FREQUENCY_MODES,
    }
    if (any(values[key] not in allowed for key, allowed in choices.items())
            or not isinstance(conditions.get("auto_calculate"), bool)
            or not isinstance(conditions.get("comparison_label", ""), str)
            or conditions.get("metric") not in tuple(METRICS)):
        raise ValueError("条件 JSON の選択項目を確認してください")
    return {key: values[key] for key in DEFAULT_INPUTS}


def main():
    dd.enable_persistence("nea-wedge-absorber", kinds=dd.ALL)
    root = tk.Tk()
    WedgeApp(root)
    root.mainloop()


if __name__ == "__main__":
    main()
