"""計算条件を入力するウィンドウ（TODO G-7 の入口）。

**最終的には 1 つのウィンドウで完結する GUI にする**予定だが、
どんな情報が要るかがまだ固まっていないので、いまは
「必要なウィンドウをそのとき出す」形にしてある（`app.py` が順に開く）。

ここで決めるもの:

    モデル        DXF ファイル
    吸音率        CSV ファイルと、その値が垂直入射か残響室法か
    プロジェクト  保存先フォルダ（既存なら条件を読み込む）
    計算条件      音線数 / 最大反射回数 / 受音球の半径 / インパルス応答の長さ / バンド数
    大気条件      温度 / 湿度 / 気圧（**音速と空気吸収の両方が連動する**）
    法線          自動 / CAD のまま など

**tkinter（標準ライブラリ）で書いている。** 依存を増やさないため。
3D 表示が要るところ（法線の確認・可視化）は PyVista 側の別ウィンドウに任せる。
"""

import os
import subprocess
import sys
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import dialog_dirs as dd

import parallel
import project as pj
import source_mix as sx

# ★**音源が複数あるときの結果の見方**（2026-09-15 ユーザー要望。不具合報告 ⑨）。
#   音源ごとの計算（個別）は必ず行うので、ここで選ぶのは「合成」をどれにするか
MIX_CHOICES = sx.MIX_CHOICES

BAND_CHOICES = [("8 バンド（63〜8k Hz）", 8), ("6 バンド（125〜4k Hz）", 6)]
# ★インパルス応答の合成のやり方（2026-08-23 ユーザー指摘）。
# 査読論文 Toyoda & Sakayoshi (2021) 式(2) の厳密解をそのまま解くか、
# 時間領域に置いてから FFT するか。**波動解と突き合わせるときは厳密版**
IMPULSE_CHOICES = [("高速（時間領域→FFT。指標を出すならこれで足りる）", "fast"),
                   ("厳密（式(2) をそのまま。波動解と比べるとき）", "exact")]
# ★**閉じたモデルを想定するか**（2026-08-28 ユーザー要望
# 「そもそも閉じてる必要のないモデルもあるので、閉じたモデルを想定する場合に限ります」）。
# 自由端があること自体はモデルの側では良し悪しが決まらないので、ここで言ってもらう
CLOSED_CHOICES = [("自動（決めつけず、どちらの可能性も知らせる）", pj.CLOSED_AUTO),
                  ("閉じている（自由端があれば作図ミスとして知らせる）", pj.CLOSED_YES),
                  ("閉じていない（反射板だけなど。自由端を指摘しない）",
                   pj.CLOSED_NO)]
NORMAL_CHOICES = [("自動（閉じていれば内向き、開いていれば CAD のまま）", "auto"),
                  ("CAD の巻き順をそのまま使う", "cad"),
                  ("面ごとに室内側へ揃える", "inward"),
                  ("シェル単位で空気側へ揃える", "shells"),
                  ("全反転", "flip")]

# ★**区分ごとに分けてある**（2026-08-21 ユーザー要望）
GEOMETRY_FIELDS = [
    ("rays", "音線数（指定のとき）", int, "「指定」のときだけ使う。少ないと後半を見落とす"),
    ("nref", "最大反射回数（指定のとき）", int,
     "「指定」のときだけ使う。足りないと残響の後半が欠けて短く出る"),
    ("nref_margin", "反射回数の余裕（自動のとき）", float,
     "試し追跡の最大反射回数に掛ける。既定 1.25（豊田氏は正確さ重視で 10）"),
    ("radius", "受音球の半径 [m]", float,
     "★経路を見つけるための網。小さすぎると残響が短く出る"),
    ("max_time", "インパルス応答の長さ [s]", float, "残響時間より十分長くとる"),
]
ROOM_FIELDS = [
    ("volume", "室容積 [m³]", float, "空欄なら閉じた形状から自動算出"),
]
# ★**RTany ― 減衰曲線をどこで読むか**（2026-09-15 ユーザー指示）。
#   EDT / T20 / T30 は今までどおり必ず出る。RTany はそれに足す 1 本で、
#   **減衰が二段階になる室でどこを読むかを設計者が決める**ためのもの
DECAY_FIELDS = [
    ("rt_any_start_db", "RTany 開始 [dB]", float,
     "空欄なら RTany を出さない。既定 -5（T30 と同じ）"),
    ("rt_any_end_db", "RTany 終了 [dB]", float,
     "既定 -35（T30 と同じ）。前半だけ読むなら -15 など"),
]
# ★音線数の決め方（2026-10-21。豊田氏の修正版の改善 3。`ray_count.py`）。
#   ユーザー指示「計算時間優先で、任意で本数を決めたい場合もあります。
#   その場合、足りない時は、精度怪しい、という表示を出すようにしてください」
RAYS_MODE_CHOICES = [("自動（計算方法ごとの推奨本数）", "auto"),
                     ("指定（推奨より少なければ注意を表示）", "manual")]
RAYS_QUALITY_CHOICES = [(pj.RAYS_QUALITIES[key] + ("（既定）" if key == "standard" else ""), key)
                        for key in ("fast", "standard", "strict")]
CALC_METHOD_CHOICES = [(label, key) for key, label in pj.CALC_METHODS.items()]
# ★反射回数の上限の決め方（2026-10-30。豊田氏の修正版 10-23 版の改善 7）。
#   固定の 120 回だと小さい室では応答の長さまで届かなかった（JR 研修室で 1.5 s）
NREF_MODE_CHOICES = [("自動（試し追跡で応答の長さまでの反射回数を数える）", "auto"),
                     ("指定（「最大反射回数」の回数で打ち切る）", "manual")]
CPU_MODE_CHOICES = [("半分（既定）", "half"), ("全部", "all"),
                    ("1/4", "quarter"), ("数を指定", "manual")]
DECAY_FIT_CHOICES = [("ISO 3382（区間の全点に直線を当てる）", "least_squares"),
                     ("2 点法（開始 dB と終了 dB を横切る時刻の差）", "crossing")]
SOURCE_FIELDS = [
    # 音圧レベルの絶対値・STI の SNR に要る（2026-08-21 ユーザー要望）
    ("source_power_db", "音源 PWL [dB]", float,
     "空欄なら音圧レベルは相対値（Lw=0 dB）"),
    ("noise_level_db", "背景騒音 [dB]", float,
     "STI の SNR に使う。PWL と両方要る"),
]
# 大気は説明なしで 1 行に収める（ユーザー判断）
ATMOSPHERE_FIELDS = [
    ("temperature", "温度 [℃]", float, ""),
    ("humidity", "相対湿度 [%]", float, ""),
    ("pressure", "気圧 [kPa]", float, ""),
]
NUMBER_FIELDS = (GEOMETRY_FIELDS + ROOM_FIELDS + DECAY_FIELDS + SOURCE_FIELDS
                 + ATMOSPHERE_FIELDS)

# インパルス応答の長さを理論残響時間の何倍にするか（1 秒単位に切り上げる）。
# T30 は 35 dB 減るまで見るので 0.58 倍あれば測れるが、余裕を見て 1.5 倍
MAX_TIME_MARGIN = 1.5


# ファイルダイアログの用途（用途ごとに最後のフォルダを覚える）と記録の置き場の名前
DIALOG_APP = "nea-simulation-pj"
DIALOG_DXF = "dxf"
DIALOG_CONDITION = "condition"
DIALOG_OTHER = "import"


def estimate_volume(dxf_path, unit=None):
    """DXF から室容積の目安を出す（統計残響式の入力を埋めるため）。

    閉じていれば符号付き体積、閉じていなければ**床面積 × 天井高**で見積もる。
    板の寄せ集めモデルでは容積が自動で決まらず、空欄のままだと統計残響式が
    黙って飛ばされる（実際にそれで比較できない結果が出た）ので、
    ここで目安を出して入力欄に入れられるようにした。

    **総表面積も一緒に返す**。統計残響式に効くのは容積だけでなく面積もで、
    「拾えている面が想定どおりか」を確かめる目安になるため（2026-08-19 ユーザー要望）。

    戻り値 (容積 [m³], 総表面積 [m²], 求め方の説明)。
    容積が求められなければ (None, 総表面積, 理由)。
    """
    import numpy as np
    import read_dxffile as rd

    # ★法線を揃えてから読む。CAD のままだと**天井の法線も上を向いている**ことがあり、
    #   「法線が真上＝床」で拾うと天井まで床に数えて容積が倍になる（実際になった）
    model = rd.read_model(dxf_path, unit=unit, orient_normals="auto", verbose=False)
    if not model.mesh:
        return None, 0.0, "面が読めません"
    area = float(model.surface_area)
    if model.volume:
        # `read_model` が法線から発散定理で出した値。辺が 1 対 1 で閉じていなくても
        # （T 字接合でも）正しく、家具・反射板の体積も引かれている
        return float(model.volume), area, f"囲まれた形状の空気容積（{model.volume_source}）"

    # 床（法線がほぼ真上＝室内を向いている水平面）の面積 × 高さ。
    # 壁が鉛直な部屋ならこれで足りる
    floor = 0.0
    for face in model.mesh:
        v = face.vertexes
        if face.normal[2] > 0.9:
            floor += 0.5 * float(np.linalg.norm(
                np.cross(v[1] - v[0], v[2] - v[0])))
    height = float(model.extents[1][2] - model.extents[0][2])
    if floor <= 0.0 or height <= 0.0:
        return None, area, "床が見つからないので見積もれません"
    return floor * height, area, f"床 {floor:.1f} m² × 高さ {height:.2f} m の目安"


class SetupWindow:
    """条件入力のウィンドウ。`run()` が (Project, 押されたボタン) を返す。

    ボタンは 'run'（計算する）/ 'run_all'（**全条件を一括**）/
    'normals'（面を確認する。法線と吸音材）/ 'view'（前回の結果を見る）/ None（閉じた）。
    """

    def __init__(self, project=None, folder=None):
        self.project = project or pj.Project.load(folder or os.getcwd())
        self.action = None
        self.root = None
        self._ray_note_job = None
        # ★ファイルダイアログの初期フォルダ（`Desktop/Claude/CLAUDE.md` の全アプリ共通の約束。
        #   2026-09-30 ユーザー指示）。前回のプロジェクトのフォルダを読み、
        #   開いているプロジェクトがあればその中身で覚え直す
        dd.enable_persistence(DIALOG_APP)
        self._reset_dialog_dirs()

    def _reset_dialog_dirs(self):
        """**プロジェクトを開いた・切り替えたときに呼ぶ**。用途ごとの記憶を捨て、
        そのプロジェクトのフォルダ・DXF・条件表の場所を入れ直す（案件 A の DXF の場所で
        案件 B のダイアログが開かないように）。project.json が無いフォルダ（起動したときの
        作業フォルダなど）はプロジェクトとして覚えない。"""
        p = self.project
        if not pj.Project.exists(p.folder):
            return
        seeds = {DIALOG_DXF: [p.dxf_path], DIALOG_CONDITION: [p.condition_path]}
        dd.reset_to_project(p.folder, {k: [c for c in v if c] for k, v in seeds.items()})

    # ---- 組み立て ------------------------------------------------------

    def run(self):
        self.root = tk.Tk()
        self.root.title("NEA GeoSim（ネアシム） — 計算条件")
        # ★**ボタンが隠れない大きさで開く**（2026-08-24 ユーザー指摘。
        #   900 px だと「面を確認」のボタンが右へ押し出されて見えなかった）。
        #   `minsize` も入れて、**縮めても隠れない**ようにする
        self.root.geometry("1180x840")
        self.root.minsize(1040, 560)

        # ★**縦にスクロールできるようにする**（2026-08-21 ユーザー指摘。
        #   画面を広げないと下のボタンが見切れていた）。
        #   ボタンは下に固定し、条件の並びだけを送る
        buttons = ttk.Frame(self.root, padding=(14, 0, 14, 12))
        buttons.pack(side="bottom", fill="x")
        canvas = tk.Canvas(self.root, highlightthickness=0, borderwidth=0)
        bar = ttk.Scrollbar(self.root, orient="vertical", command=canvas.yview)
        canvas.configure(yscrollcommand=bar.set)
        bar.pack(side="right", fill="y")
        canvas.pack(side="left", fill="both", expand=True)

        outer = ttk.Frame(canvas, padding=14)
        window = canvas.create_window((0, 0), window=outer, anchor="nw")

        def fit(_event=None):
            canvas.configure(scrollregion=canvas.bbox("all"))
            canvas.itemconfigure(window, width=canvas.winfo_width())

        outer.bind("<Configure>", fit)
        canvas.bind("<Configure>", fit)
        # マウスホイールで送る（Windows は <MouseWheel>）
        canvas.bind_all("<MouseWheel>",
                        lambda e: canvas.yview_scroll(-e.delta // 120, "units"))

        self._build_files(outer)
        self._build_numbers(outer)
        self._build_options(outer)
        self._build_buttons(buttons)
        for key in ("folder", "dxf", "condition_csv", "condition_sheet", "rays_mode", "rays_quality",
                    "rays", "max_time", "radius", "calc_method", "volume", "band_number",
                    "orient_normals", "closed_model", "temperature", "humidity", "pressure"):
            self.vars[key].trace_add("write", self._schedule_ray_note)
        self._load_into_widgets()

        self.root.mainloop()
        return self.project, self.action

    def _section(self, parent, title):
        frame = ttk.LabelFrame(parent, text=title, padding=10)
        frame.pack(fill="x", pady=(0, 12))
        frame.columnconfigure(1, weight=1)
        return frame

    def _build_files(self, parent):
        frame = self._section(parent, "ファイル")
        self.vars = {}

        rows = [
            ("folder", "プロジェクトフォルダ", "dir",
             "結果と図をここに保存します。既存フォルダを選ぶと前回の条件を読み込みます"),
            # ★対象室の名前。**空欄なら DXF のファイル名を使う**（2026-08-21 ユーザー要望。
            #   「DXF のファイル名は物件名や部屋名」）。結果ファイル名の頭になる
            ("name", "対象室名（任意）", "text",
             "結果ファイル名の頭に付きます。**空欄なら DXF のファイル名**を使います"),
            ("dxf", "モデル（DXF）", "file", "室形状。音源・受音点も src / rec レイヤから読みます"),
            # ★条件はファイルで選ぶ。用意していなければ「条件表を作成」で作る。
            #   xlsx なら**シート 1 枚が条件 1 つ**で、シート名が条件名になる
            ("condition_csv", "条件表（xlsx）", "file",
             "レイヤー名 → 材料番号の対応表。**シート 1 枚が条件 1 つ**です"
             "（用意が無ければ下の「条件表を作成」で作れます）"),
        ]
        for row, (key, label, kind, hint) in enumerate(rows):
            ttk.Label(frame, text=label).grid(row=row * 2, column=0, sticky="w", pady=2)
            var = tk.StringVar()
            self.vars[key] = var
            entry = ttk.Entry(frame, textvariable=var)
            entry.grid(row=row * 2, column=1, sticky="ew", padx=8)
            if kind != "text":      # 名前は手で書くので「参照…」は付けない
                ttk.Button(frame, text="参照…", width=8,
                           command=lambda k=key, t=kind: self._browse(k, t)
                           ).grid(row=row * 2, column=2)
            if key == "condition_csv":
                # ★条件（シート）を選ぶ。xlsx はシート 1 枚が条件 1 つ
                cell = ttk.Frame(frame)
                cell.grid(row=row * 2 + 1, column=1, columnspan=2, sticky="w",
                          padx=8)
                ttk.Label(cell, text="条件（シート）").pack(side="left")
                self.vars["condition_sheet"] = tk.StringVar()
                self.sheet_box = ttk.Combobox(
                    cell, textvariable=self.vars["condition_sheet"],
                    width=24, state="readonly", values=[])
                self.sheet_box.pack(side="left", padx=6)
                ttk.Button(cell, text="条件表を作成", width=14,
                           command=self._create_condition_table).pack(side="left",
                                                                      padx=4)
                ttk.Button(cell, text="開く", width=6,
                           command=self._open_condition_table).pack(side="left")
                continue        # 補足はこの行で使ったので下の Label は出さない
            ttk.Label(frame, text=hint, foreground="#666").grid(
                row=row * 2 + 1, column=1, columnspan=2, sticky="w", padx=8)

    def _number_row(self, frame, row, key, label, hint, width=14):
        """数値の入力欄 1 行（見出し・欄・補足）。戻り値は補足を置く枠。"""
        ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=2)
        var = tk.StringVar()
        self.vars[key] = var
        ttk.Entry(frame, textvariable=var, width=width).grid(row=row, column=1,
                                                            sticky="w", padx=8)
        cell = ttk.Frame(frame)
        cell.grid(row=row, column=2, sticky="w")
        if hint:
            ttk.Label(cell, text=hint, foreground="#666").pack(side="right")
        return cell

    def _build_numbers(self, parent):
        """計算条件。**区分ごとに枠を分ける**（2026-08-21 ユーザー要望）。

        幾何音響の設定（音線数・反射回数・受音球・応答の長さ）と、
        室の情報（容積）、音源の情報（PWL・騒音）、大気（1 行で済ませる）を分ける。
        """
        frame = self._section(parent, "計算条件（幾何音響）")
        ttk.Label(frame, text="計算方法").grid(row=0, column=0, sticky="w", pady=3)
        self.vars["calc_method"] = method = tk.StringVar()
        ttk.Combobox(frame, textvariable=method, state="readonly", width=52,
                     values=list(pj.CALC_METHODS.values())).grid(
                         row=0, column=1, columnspan=2, sticky="w", padx=8)
        for row, (key, label, _type, hint) in enumerate(GEOMETRY_FIELDS, 1):
            cell = self._number_row(frame, row, key, label, hint)
            if key == "rays":
                # 音線がどう飛ぶかは**室形状と関係ない**ので、ここで先に見られる
                ttk.Button(cell, text="音線の飛び方を見る", width=18,
                           command=self._show_directions).pack(side="left",
                                                               padx=(0, 8))
            if key == "max_time":
                # ★容積・表面積・平均吸音率から理論上の残響時間を出して決める
                ttk.Button(cell, text="残響から推定", width=14,
                           command=self._estimate_max_time).pack(side="left",
                                                                 padx=(0, 8))
        # ★音線数の決め方と、その見込み（期待値・見落とし・精度の注意）
        row = len(GEOMETRY_FIELDS) + 1
        ttk.Label(frame, text="音線数の決め方").grid(row=row, column=0, sticky="w", pady=3)
        var = tk.StringVar()
        self.vars["rays_mode"] = var
        line = ttk.Frame(frame)
        line.grid(row=row, column=1, columnspan=2, sticky="w", padx=8)
        ttk.Combobox(line, textvariable=var, state="readonly", width=34,
                     values=[text for text, _ in RAYS_MODE_CHOICES]).pack(side="left")
        ttk.Label(line, text="基準").pack(side="left", padx=(12, 4))
        self.vars["rays_quality"] = tk.StringVar()
        self.rays_quality_combo = ttk.Combobox(
            line, textvariable=self.vars["rays_quality"], state="readonly", width=12,
            values=[text for text, _ in RAYS_QUALITY_CHOICES])
        self.rays_quality_combo.pack(side="left")
        self.ray_note = tk.Label(frame, text="", justify="left", anchor="w",
                                 wraplength=760)
        self.ray_note.grid(row=row + 1, column=0, columnspan=3, sticky="w", pady=(4, 0))
        ttk.Label(frame, text="最大反射回数の決め方").grid(row=row + 2, column=0,
                                                          sticky="w", pady=3)
        nref_var = tk.StringVar()
        self.vars["nref_mode"] = nref_var
        ttk.Combobox(frame, textvariable=nref_var, state="readonly", width=52,
                     values=[text for text, _ in NREF_MODE_CHOICES]).grid(
                         row=row + 2, column=1, columnspan=2, sticky="w", padx=8)
        cores = parallel.logical_cores()
        ttk.Label(frame, text=f"使うコア数（この PC は論理 {cores} コア）").grid(
            row=row + 3, column=0, sticky="w", pady=3)
        self.vars["cpu_mode"] = cpu_mode = tk.StringVar()
        self.vars["cpu_count"] = cpu_count = tk.StringVar()
        ttk.Combobox(frame, textvariable=cpu_mode, state="readonly", width=17,
                     values=[label for label, _ in CPU_MODE_CHOICES]).grid(
                         row=row + 3, column=1, sticky="w", padx=8)
        count_field = ttk.Spinbox(frame, from_=1, to=cores, textvariable=cpu_count, width=7)
        count_field.grid(row=row + 3, column=2, sticky="w")
        cpu_mode.trace_add("write", lambda *_: count_field.configure(
            state="normal" if cpu_mode.get() == "数を指定" else "disabled"))

        frame = self._section(parent, "室（統計残響式に使う）")
        cell = self._number_row(frame, 0, "volume", "室容積 [m³]",
                                "空欄なら閉じた形状から自動算出")
        ttk.Button(cell, text="モデルから見積", width=16,
                   command=self._estimate_volume).pack(side="left", padx=(0, 8))
        self.room_note = ttk.Label(frame, text="", foreground="#3a6ea5",
                                   justify="left")
        self.room_note.grid(row=1, column=0, columnspan=3, sticky="w", pady=(4, 0))

        # ★**減衰曲線の読み方**（2026-09-15 ユーザー指示）。
        #   EDT / T20 / T30 は今までどおり必ず出る。ここで決めるのは
        #   **RTany**（設計者が自分で区間を決めて読む 1 本）と、直線の当て方
        frame = self._section(parent, "減衰曲線の読み方（EDT / T20 / T30 は常に出ます）")
        for row, (key, label, _type, hint) in enumerate(DECAY_FIELDS):
            self._number_row(frame, row, key, label, hint)
        ttk.Label(frame, text="読み取り方").grid(row=len(DECAY_FIELDS), column=0,
                                            sticky="w", pady=3)
        var = tk.StringVar()
        self.vars["decay_fit"] = var
        ttk.Combobox(frame, textvariable=var, state="readonly", width=44,
                     values=[text for text, _ in DECAY_FIT_CHOICES]).grid(
                         row=len(DECAY_FIELDS), column=1, sticky="w", padx=8)
        ttk.Label(frame, foreground="#3a6ea5", justify="left",
                  text="★減衰が二段階になる室では、T30 を 1 本の直線で読むこと自体に"
                       "無理があります。どこを読むかは設計者が決めてください"
                  ).grid(row=len(DECAY_FIELDS) + 1, column=0, columnspan=3,
                         sticky="w", pady=(4, 0))

        frame = self._section(parent, "音源（音圧レベル・STI に使う）")
        for row, (key, label, _type, hint) in enumerate(SOURCE_FIELDS):
            self._number_row(frame, row, key, label, hint)

        # ★大気は 1 行で済ませる（説明は要らないというユーザー判断 2026-08-21）
        frame = self._section(parent, "大気（音速と空気吸収が決まる）")
        line = ttk.Frame(frame)
        line.grid(row=0, column=0, sticky="w")
        for key, label, _type, _hint in ATMOSPHERE_FIELDS:
            ttk.Label(line, text=label).pack(side="left")
            var = tk.StringVar()
            self.vars[key] = var
            ttk.Entry(line, textvariable=var, width=8).pack(side="left",
                                                            padx=(4, 14))

    def _build_options(self, parent):
        frame = self._section(parent, "設定")

        def combo(row, key, label, choices):
            ttk.Label(frame, text=label).grid(row=row, column=0, sticky="w", pady=3)
            var = tk.StringVar()
            self.vars[key] = var
            box = ttk.Combobox(frame, textvariable=var, state="readonly", width=52,
                               values=[text for text, _ in choices])
            box.grid(row=row, column=1, sticky="w", padx=8)
            return box

        # ★吸音率の種類は**条件表の「吸音率」シート**に材料ごとに書くので、
        #   ここには置かない（2026-08-21 ユーザー指摘）
        combo(0, "band_number", "周波数バンド", BAND_CHOICES)
        combo(1, "orient_normals", "法線の向き", NORMAL_CHOICES)
        combo(2, "closed_model", "閉じたモデル", CLOSED_CHOICES)
        combo(3, "impulse_method", "インパルス応答の合成", IMPULSE_CHOICES)
        # ★音源が 2 点以上あるときだけ効く（1 点なら何も変わらない）
        combo(4, "source_combination", "音源が複数のとき", MIX_CHOICES)
        self.vars["statistical"] = tk.BooleanVar()
        ttk.Checkbutton(frame, text="統計残響式（Sabine / Eyring / Eyring-Knudsen）も計算する",
                        variable=self.vars["statistical"]).grid(row=5, column=1,
                                                                sticky="w", padx=8)

        self.vars["direct_only"] = tk.BooleanVar()
        ttk.Checkbutton(frame, text="直接音のみ（反射を計算しない）",
                        variable=self.vars["direct_only"]).grid(row=6, column=1, sticky="w", padx=8)

        ttk.Button(frame, text="受音点格子（水平・客席面）を編集",
                   command=self._edit_receiver_grid).grid(row=6, column=2, sticky="w")

    def _edit_receiver_grid(self):
        import json
        from pathlib import Path
        import receiver_grid as grid
        import run_project

        error = self._collect()
        if error:
            messagebox.showerror("受音点格子", error)
            return
        path = Path(self.project.path(grid.FILENAME))
        try:
            if not path.exists():
                low, high = run_project._model_for(self.project).extents
                spec = {"enabled": True,
                        "x": [low[0], high[0]], "y": [low[1], high[1]], "height": grid.HEIGHT,
                        "spacing": grid.SPACING, "margin": grid.MARGIN}
                with path.open("x", encoding="utf-8") as stream:
                    json.dump(spec, stream, indent=2)
            subprocess.Popen(["notepad.exe", str(path)])
            self.status.config(text="格子が有効な間はファイルで指定した格子点を受音点に使います"
                                    "（止めるときは \"enabled\": false）")
        except (OSError, ValueError, TypeError) as error:
            messagebox.showerror("受音点格子", str(error))

    def _build_buttons(self, parent):
        """下端のボタン。**状態の文とボタンで行を分ける**（2026-08-24 ユーザー指摘）。

        以前は 1 行に「状態の文（左）＋ボタン（右）」を詰めていたので、
        窓が狭いと**ボタンが右へ押し出されて見えなかった**
        （「面を確認」が消えていた）。行を分け、ボタンは `grid` で並べて
        **足りなければ 2 段目に折り返す**ようにした。
        """
        # ① 状態の文（左のログっぽいもの）は独立した行
        line = ttk.Frame(parent)
        line.pack(fill="x", pady=(4, 2))
        self.status = ttk.Label(line, text="", foreground="#333", anchor="w",
                                justify="left")
        self.status.pack(side="left", fill="x", expand=True)

        # ② ボタンの行。**右端から並べる**が、幅が足りなければ折り返す
        frame = ttk.Frame(parent)
        frame.pack(fill="x", pady=(2, 0))
        self._button_row = frame

        # （左寄りの補助的なもの → 右寄りの本命）の順に並べる
        items = [
            ("条件だけ保存", self._on_save),
            # ★測定点の並び（`結果/recN/` の N をどの点にするか。2026-09-15 ユーザー要望）
            ("音源属性表を作成", self._on_source_attributes),
            ("測定点の並び…", self._on_point_order),
            ("面を確認…（法線・吸音材）", self._on_normals),
            ("前回の結果を見る", self._on_view),
            # ★可聴化（2026-09-26 ユーザー要望）。ブラウザの窓で開くので、
            #   この画面は閉じずに並べて使える
            ("可聴化…", self._on_auralize),
            # ★結果を窓に並べて条件・足し方（位相考慮／エネルギー和）で見比べる
            #   （2026-09-30 ユーザー要望）。可聴化と同じくブラウザの窓で開く
            ("結果を見比べる…", self._on_compare),
            # ★同じフォルダの条件表を全部回す（2026-08-21 ユーザー要望）。
            #   経路は吸音に依らないので 2 件目以降は一瞬で終わる（F-9）
            ("全条件を一括 ▶▶", self._on_run_all),
            ("計算する ▶", self._on_run),
            ("閉じる", self._close),
        ]
        self._buttons = []
        for text, command in items:
            button = ttk.Button(frame, text=text, command=command)
            self._buttons.append(button)
            if text == "前回の結果を見る":
                self.view_button = button
        self._layout_buttons()
        frame.bind("<Configure>", lambda _e: self._layout_buttons())

    def _layout_buttons(self):
        """ボタンを幅に合わせて並べ直す。**入りきらなければ 2 段にする。**

        ★隠さないのが約束（ユーザー指摘）。`pack(side="right")` は入りきらない
        ぶんを黙って画面外へ出してしまうので、`grid` で段を作る。
        """
        frame = getattr(self, "_button_row", None)
        if frame is None:
            return
        width = frame.winfo_width() or 1
        needed = [b.winfo_reqwidth() + 8 for b in self._buttons]
        # 1 行に何個入るか（最低 1 個）
        per_row, total = 0, 0
        for w in needed:
            if total + w > width and per_row:
                break
            total += w
            per_row += 1
        per_row = max(1, per_row)
        if per_row == getattr(self, "_button_per_row", None):
            return                          # 並びが変わらないなら触らない
        self._button_per_row = per_row
        for b in self._buttons:
            b.grid_forget()
        for index, button in enumerate(self._buttons):
            row, column = divmod(index, per_row)
            button.grid(row=row, column=column, padx=4, pady=2, sticky="ew")
        for column in range(per_row):
            frame.columnconfigure(column, weight=1)

    # ---- 値のやりとり --------------------------------------------------

    def _load_into_widgets(self):
        p = self.project
        self.vars["folder"].set(p.folder)
        self.vars["name"].set(p.name or "")
        self.vars["dxf"].set(p.dxf_path or "")
        self.vars["condition_csv"].set(p.condition_csv and
                                       (p.resolve(p.condition_csv) or "") or "")
        self._refresh_sheets(p.condition_sheet or "")
        for key, _label, _type, _hint in NUMBER_FIELDS:
            value = getattr(p, key)
            self.vars[key].set("" if value is None else str(value))
        self._set_combo("band_number", BAND_CHOICES, p.band_number)
        self._set_combo("orient_normals", NORMAL_CHOICES, p.orient_normals)
        self._set_combo("closed_model", CLOSED_CHOICES,
                        getattr(p, "closed_model", pj.CLOSED_AUTO))
        self._set_combo("decay_fit", DECAY_FIT_CHOICES,
                        getattr(p, "decay_fit", "least_squares"))
        self._set_combo("rays_mode", RAYS_MODE_CHOICES, getattr(p, "rays_mode", "manual"))
        self._set_combo("rays_quality", RAYS_QUALITY_CHOICES, p.rays_quality)
        self._set_combo("calc_method", CALC_METHOD_CHOICES, p.calc_method)
        self._set_combo("nref_mode", NREF_MODE_CHOICES, getattr(p, "nref_mode", "manual"))
        if isinstance(p.cpu_mode, str) and p.cpu_mode in parallel.CPU_LABELS:
            self._set_combo("cpu_mode", CPU_MODE_CHOICES, p.cpu_mode)
        else:
            self.vars["cpu_mode"].set(f"不正な設定 {p.cpu_mode!r}")
        self.vars["cpu_count"].set(str(p.cpu_count))
        self._set_combo("source_combination", MIX_CHOICES,
                        getattr(p, "source_combination", sx.MIX_ALL))
        self._set_combo("impulse_method", IMPULSE_CHOICES,
                        getattr(p, "impulse_method", "fast"))
        self.vars["direct_only"].set(p.direct_only)
        self.vars["statistical"].set(bool(p.statistical))
        self._schedule_ray_note()
        self._show_status()

    def _set_combo(self, key, choices, value):
        for text, item in choices:
            if item == value:
                self.vars[key].set(text)
                return
        self.vars[key].set(choices[0][0])

    def _combo_value(self, key, choices):
        text = self.vars[key].get()
        for label, value in choices:
            if label == text:
                return value
        return choices[0][1]

    def _collect(self):
        """ウィジェットの値を Project に取り込む。問題があれば文字列で返す。"""
        folder = self.vars["folder"].get().strip()
        if not folder:
            return "プロジェクトフォルダを指定してください"
        dxf = self.vars["dxf"].get().strip()
        if not dxf or not os.path.exists(dxf):
            return "DXF ファイルが見つかりません"

        if os.path.abspath(folder) != self.project.folder:
            # フォルダを変えたら、そのフォルダの既存条件を土台にする
            self.project = pj.Project.load(folder)
            self._reset_dialog_dirs()

        self.project.dxf = dxf
        # 対象室名。**空欄のままにする**（空なら DXF のファイル名が使われる）
        self.project.name = self.vars["name"].get().strip()
        # 条件表と条件シート。**シート名が条件名**になり、結果ファイル名にも入る
        self.project.condition_csv = self.vars["condition_csv"].get().strip()
        self.project.condition_sheet = self.vars["condition_sheet"].get().strip()
        for key, _label, cast, _hint in NUMBER_FIELDS:
            text = self.vars[key].get().strip()
            if not text:
                # 空欄を「未入力（None）」として扱う条件。既定値に戻してはいけない
                # （PWL は None のとき相対値、0 dB のときは絶対値 0 dB を意味する）
                setattr(self.project, key,
                        None if pj.DEFAULTS[key] is None else pj.DEFAULTS[key])
                continue
            try:
                setattr(self.project, key, cast(float(text)) if cast is int
                        else cast(text))
            except ValueError:
                return f"{_label} の値が数値になっていません: {text!r}"

        self.project.band_number = self._combo_value("band_number", BAND_CHOICES)
        self.project.orient_normals = self._combo_value("orient_normals",
                                                        NORMAL_CHOICES)
        self.project.closed_model = self._combo_value("closed_model",
                                                      CLOSED_CHOICES)
        self.project.decay_fit = self._combo_value("decay_fit", DECAY_FIT_CHOICES)
        self.project.rays_mode = self._combo_value("rays_mode", RAYS_MODE_CHOICES)
        self.project.rays_quality = self._combo_value("rays_quality", RAYS_QUALITY_CHOICES)
        self.project.calc_method = self._combo_value("calc_method", CALC_METHOD_CHOICES)
        self.project.nref_mode = self._combo_value("nref_mode", NREF_MODE_CHOICES)
        cpu_mode = self.vars["cpu_mode"].get()
        modes = dict(CPU_MODE_CHOICES)
        if cpu_mode not in modes:
            return f"使うコア数の決め方を選び直してください（{cpu_mode}）"
        self.project.cpu_mode = modes[cpu_mode]
        if self.project.cpu_mode == "manual":
            try:
                count = int(self.vars["cpu_count"].get())
            except ValueError:
                return "使うコア数は 1 以上の整数で指定してください"
            if count < 1:
                return "使うコア数は 1 以上の整数で指定してください"
            self.project.cpu_count = count
        self.project.source_combination = self._combo_value("source_combination",
                                                            MIX_CHOICES)
        self.project.impulse_method = self._combo_value("impulse_method",
                                                        IMPULSE_CHOICES)
        self.project.direct_only = self.vars["direct_only"].get()
        self.project.statistical = bool(self.vars["statistical"].get())
        return None

    def _show_status(self):
        parts = []
        if pj.Project.exists(self.project.folder):
            parts.append("既存プロジェクトを読み込みました")
        if os.path.exists(self.project.path(pj.NORMALS_FILE)):
            flipped, _ = self.project.load_flipped_faces()
            parts.append(f"法線の指定あり（{len(flipped)} 枚反転）")
        if pj.has_results(self.project):
            parts.append("計算結果あり")
        self.status.config(text="   ".join(parts))

    # ---- ボタン --------------------------------------------------------

    def _browse(self, key, kind):
        # ★初期フォルダ（全アプリ共通の約束）：①欄にパスが入っていればそこ
        #   ②無ければ用途ごとに最後に使ったフォルダ ③それも無ければプロジェクトのフォルダ。
        #   以前は作業フォルダ（geosim/）から始まっていた
        use = {"dir": dd.PROJECT, "dxf": DIALOG_DXF,
               "condition_csv": DIALOG_CONDITION}.get(kind if kind == "dir" else key, DIALOG_OTHER)
        current = self.vars[key].get().strip()
        start = current if os.path.isdir(current) else os.path.dirname(current)
        if not (start and os.path.isdir(start)):
            start = dd.base_dir(use)
        if kind == "dir":
            path = filedialog.askdirectory(title="プロジェクトフォルダ", initialdir=start or None)
            if path:
                self.vars[key].set(os.path.normpath(path))
                # そのフォルダに project.json があれば読み込んで反映する
                if pj.Project.exists(path):
                    self.project = pj.Project.load(path)
                    self._load_into_widgets()
                    self._reset_dialog_dirs()
                else:
                    dd.reset_to_project(path)
            return
        if key == "dxf":
            patterns = [("DXF", "*.dxf"), ("すべて", "*.*")]
        elif key == "condition_csv":
            # 条件表は xlsx が本命。昔の CSV も選べるようにしておく
            patterns = [("条件表", "*.xlsx *.xlsm *.csv"), ("すべて", "*.*")]
        else:
            patterns = [("CSV", "*.csv"), ("すべて", "*.*")]
        path = filedialog.askopenfilename(title="ファイルを選ぶ", filetypes=patterns,
                                          initialdir=start or None)
        if path:
            dd.remember(use, path)
            self.vars[key].set(os.path.normpath(path))
            if key == "condition_csv":
                self._refresh_sheets()      # 選んだ表の条件シートを並べ直す

    def _on_source_attributes(self):
        from source_attributes import create_template
        from run_project import _sources

        try:
            error = self._collect()
            if error:
                raise ValueError(error)
            names = [f"src{i + 1}" for i, _ in enumerate(_sources(self.project))]
            if not names:
                raise ValueError("音源が見つかりません。DXF または音源座標を確認してください")
            path = create_template(self.project.folder, names)
        except FileExistsError:
            messagebox.showinfo("音源属性表", "プロジェクト直下の既存の音源.xlsxを編集してください")
        except Exception as error:
            messagebox.showerror("音源属性表を作成できません", str(error))
        else:
            messagebox.showinfo("音源属性表", f"作成しました: {path}")

    def _on_point_order(self):
        """**測定点の並び**を直す窓を開く（`測定点順.json`）。

        ★CAD に描いた順がそのまま `rec1` `rec2` …になるので、ラベル（R1…）と
        ずれることがある（実案件で `rec1` が R4 になっていた。2026-09-15）。
        並べ替えは**次の計算から効く**（計算済みの結果フォルダは並べ替えない）。
        """
        self._collect()
        folder = self.vars["folder"].get().strip()
        if not folder or not os.path.isdir(folder):
            messagebox.showerror("測定点の並び",
                                 "先にプロジェクトフォルダを決めてください")
            return
        if not self.project.dxf_path or not os.path.exists(self.project.dxf_path):
            messagebox.showerror("測定点の並び", "先に DXF を選んでください")
            return
        import point_order as po

        try:
            po.edit(self.project, parent=self.root)
        except Exception as e:
            messagebox.showerror("測定点の並びを開けませんでした",
                                 f"{type(e).__name__}: {e}")

    def _schedule_ray_note(self, *_args):
        # 条件シートやフォルダの切替で複数の欄が変わるときは、更新後に一度だけ読む。
        if self._ray_note_job is None:
            self._ray_note_job = self.root.after_idle(self._update_ray_note)

    def _update_ray_note(self):
        """音線数の見込みを欄の下に出す。★足りなければ赤で「精度が怪しい」。"""
        self._ray_note_job = None
        from copy import copy
        import opening_flux
        from run_project import _model_for, _ray_plan_for

        mode = self._combo_value("rays_mode", RAYS_MODE_CHOICES)
        method = self._combo_value("calc_method", CALC_METHOD_CHOICES)
        self.rays_quality_combo.configure(state="readonly" if mode == "auto" and method != "ray" else "disabled")
        try:
            folder = os.path.abspath(self.vars["folder"].get().strip())
            preview = copy(self.project) if folder == self.project.folder else pj.Project.load(folder)
            for key in ("dxf", "condition_csv", "condition_sheet"):
                setattr(preview, key, self.vars[key].get().strip())
            preview.rays_mode, preview.calc_method = mode, method
            preview.rays_quality = self._combo_value("rays_quality", RAYS_QUALITY_CHOICES)
            for key, choices in (("band_number", BAND_CHOICES), ("orient_normals", NORMAL_CHOICES),
                                 ("closed_model", CLOSED_CHOICES)):
                setattr(preview, key, self._combo_value(key, choices))
            for key in ("max_time", "radius", "volume", "temperature", "humidity", "pressure"):
                value = self.vars[key].get().strip()
                setattr(preview, key, float(value) if value else pj.DEFAULTS[key])
            if mode == "manual":
                preview.rays = int(float(self.vars["rays"].get() or pj.DEFAULTS["rays"]))
            needs_statistics = mode == "auto" and method != "ray" and preview.rays_quality != "strict"
            needs_volume = method != "image" and preview.volume is None
            model = (_model_for(preview) if (needs_statistics or needs_volume)
                     and preview.dxf_path and os.path.isfile(preview.dxf_path) else None)
            has_opening = needs_statistics and opening_flux.read(preview) is not None
            plan, _ = _ray_plan_for(preview, model, has_opening=has_opening)
        except Exception as error:
            self.ray_note.configure(text=f"音線数の見込みを出せません。{error}", fg="#666")
            return
        text = plan.summary()
        if (basis := plan.basis_summary()):
            text = f"{basis}\n{text}"
        if (warning := plan.warning()):
            self.ray_note.configure(text=f"{text}\n{warning}", fg="#b3261e")
        elif mode == "auto" and plan.rays > 5_000_000:
            self.ray_note.configure(
                text=f"{text}\n★本数が多いので時間がかかります。急ぐときは「指定」で減らせます"
                     "（減らしすぎると「精度が怪しい」と出ます）", fg="#8a5a00")
        else:
            self.ray_note.configure(text=text, fg="#3a6ea5")

    def _show_directions(self):
        """音線がどの向きへ飛ぶかを見る（室形状は関係ないので単体で開ける）。"""
        text = self.vars["rays"].get().strip()
        try:
            total = int(float(text))
        except ValueError:
            messagebox.showerror("音線数を確認してください",
                                 f"数値になっていません: {text!r}")
            return
        if total < 1:
            messagebox.showerror("音線数を確認してください", "1 以上にしてください")
            return
        import view_directions

        # 保存先はプロジェクトフォルダが決まっているときだけ（`図/画面/`）
        folder = self.vars["folder"].get().strip()
        save_dir = None
        if folder and os.path.isdir(folder):
            import project as pj
            save_dir = os.path.join(folder, pj.SCREENSHOT_DIR)
        try:
            view_directions.show(total=total, save_dir=save_dir)
        except Exception as e:
            messagebox.showerror("表示できませんでした", f"{type(e).__name__}: {e}")

    def _room_summary(self):
        """いまの条件で**容積・総表面積・平均吸音率・理論残響時間**を出す。

        ★「モデルから見積」と「残響から推定」で共通に使う（2026-08-21 ユーザー要望）。
        平均吸音率は**上で選んだ条件（シート）に則った**値にする
        （条件表の材料番号 → 吸音率シート → 安全率まで通した結果）。

        戻り値 dict … 'volume' / 'area' / 'note' / 'alpha'（(nf,) or None）/
                      'frequencies' / 'reverberation'（統計残響式の結果 or None）
        """
        problem = self._collect()
        if problem:
            raise ValueError(problem)
        self.project.save()

        import absorption as ab
        import condition_table as ct
        import reverberation as rv
        import run_project

        model = run_project._model_for(self.project)
        area = float(model.surface_area)
        volume = self.project.volume or (abs(model.volume) if model.volume else None)
        note = ("指定した室容積" if self.project.volume
                else (f"囲まれた形状から（{model.volume_source}）"
                      if model.volume else "容積が決まりません"))
        if volume is None:
            # 閉じていないモデルは床面積 × 高さで見積もる（従来と同じ手）
            volume, area_guess, note = estimate_volume(self.project.dxf_path,
                                                       unit=self.project.unit)
            area = area or area_guess
        statistical = None
        if volume:
            statistical = rv.statistical_reverberation(
                model.mesh, abs(volume), atmosphere=self._atmosphere(),
                frequencies=ab.frequency_bands(self.project.band_number, self.project.band_width,
                                               self.project.band_start),
                convert_to_random=ct.reflection_model(self.project) == "impedance", verbose=False)
        return {"volume": volume, "area": area, "note": note,
                "model": model, "statistical": statistical}

    def _atmosphere(self):
        from atmosphere import Atmosphere
        return Atmosphere(temperature=self.project.temperature,
                          humidity=self.project.humidity,
                          pressure=self.project.pressure)

    def _estimate_volume(self):
        """モデルから容積を見積もり、**表面積と平均吸音率も併せて出す**。

        ユーザー要望（2026-08-21）：入力するのは容積だけで、
        表面積と平均吸音率は**確認のための表示**（入力欄は作らない）。
        """
        try:
            found = self._room_summary()
        except ValueError as error:
            messagebox.showwarning("条件を確認してください", str(error))
            return
        except Exception as e:
            messagebox.showerror("見積もれませんでした", f"{type(e).__name__}: {e}")
            return

        volume, area = found["volume"], found["area"]
        if volume:
            self.vars["volume"].set(f"{volume:.2f}")
        lines = [f"総表面積 {area:.1f} m²",
                 (f"室容積 {volume:.2f} m³（{found['note']}）" if volume
                  else f"室容積は決まりません（{found['note']}）")]
        statistical = found["statistical"]
        if statistical is not None:
            alpha = statistical["mean_absorption"]
            frequencies = statistical["frequencies"]
            lines.append("平均吸音率 ᾱ（条件『"
                         + (self.project.condition_label or "既定") + "』）")
            lines.append("  " + " / ".join(f"{f:.0f}Hz {a:.2f}"
                                           for f, a in zip(frequencies, alpha)))
            lines.append(f"  平均自由行程 4V/S = "
                         f"{4.0 * volume / area:.2f} m" if area else "")
        else:
            lines.append("平均吸音率は出せません（容積か材料が決まっていません）")
        self.room_note.configure(text=chr(10).join(l for l in lines if l))
        self._show_status()

    def _estimate_max_time(self):
        """理論上の残響時間から**インパルス応答の長さ**を決める（1 秒刻み）。

        ★容積・表面積・平均吸音率がそろえば残響時間は式で出る、というユーザー指摘。
        いちばん長いバンドの理論値（Eyring-Knudsen）の **1.5 倍**を取って
        1 秒単位に切り上げる。T30 は 35 dB 減るまで見るので `0.58 × T60` あれば
        足りるが、初期の遅れと余裕を見て 1.5 倍にしてある。
        入力欄はそのまま残すので、任意の値も打ち込める。
        """
        try:
            found = self._room_summary()
        except ValueError as error:
            messagebox.showwarning("条件を確認してください", str(error))
            return
        except Exception as e:
            messagebox.showerror("推定できませんでした", f"{type(e).__name__}: {e}")
            return

        statistical = found["statistical"]
        if statistical is None:
            messagebox.showwarning(
                "推定できませんでした",
                "室容積か材料が決まっていないので理論残響時間が出せません。"
                "「モデルから見積」で容積を入れてから試してください。")
            return
        import numpy as np

        times = np.asarray(statistical["eyring_knudsen"], dtype=float)
        if not np.any(np.isfinite(times)):
            times = np.asarray(statistical["sabine"], dtype=float)
        longest = float(np.nanmax(times))
        want = max(1.0, float(np.ceil(longest * MAX_TIME_MARGIN)))
        self.vars["max_time"].set(f"{want:.0f}")
        band = statistical["frequencies"][int(np.nanargmax(times))]
        messagebox.showinfo(
            "インパルス応答の長さ",
            f"{want:.0f} 秒を入れました。{chr(10)}{chr(10)}"
            f"理論上いちばん長いのは {band:.0f} Hz の {longest:.2f} 秒"
            f"（Eyring-Knudsen）。{chr(10)}"
            f"その {MAX_TIME_MARGIN:g} 倍を 1 秒単位に切り上げています"
            f"（T30 は 35 dB 減るまで見るので、"
            f"理論値の 0.58 倍あれば測れます）。{chr(10)}"
            f"任意の値を打ち込んでも構いません。")

    def _on_save(self):
        error = self._collect()
        if error:
            messagebox.showerror("入力を確認してください", error)
            return
        path = self.project.save()
        self._show_status()
        messagebox.showinfo("保存しました", f"条件を保存しました:\n{path}")

    def _on_normals(self):
        error = self._collect()
        if error:
            messagebox.showerror("入力を確認してください", error)
            return
        self.project.save()
        self.action = "normals"
        self.root.destroy()

    def _on_run_all(self):
        """同じフォルダの材料条件表を**全部**回す（一括計算）。"""
        import condition_table as ct

        problem = self._collect()
        if problem:
            messagebox.showwarning("条件を確認してください", problem)
            return
        found = ct.discover(self.project.folder)
        if not found:
            messagebox.showinfo(
                "条件表がありません",
                f"{self.project.folder} に材料条件表が見つかりません。"
                f"「材料条件表を開く」で作ってから、条件ごとに名前を付けて"
                f"保存してください。")
            return
        names = chr(10).join("  ・" + ct.label_of(f, sheet) for f, sheet in found)
        if not messagebox.askokcancel(
                "全条件を一括計算",
                f"{len(found)} 条件を続けて計算します。{chr(10)}{chr(10)}{names}{chr(10)}{chr(10)}"
                f"音線追跡は 1 回だけで、2 件目以降は吸音率を当て直すだけなので"
                f"すぐ終わります。"):
            return
        self.action = "run_all"
        self.root.destroy()

    def _refresh_sheets(self, chosen=None):
        """条件表の中の条件シートを読んで、コンボボックスに並べる。"""
        import condition_table as ct

        file_name = self.vars["condition_csv"].get().strip()
        if not file_name:
            file_name = self.project.condition_path
        names = [n for n in ct.sheets(file_name) if n]
        # ★先頭に空欄を置く。**選ばなければ結果ファイル名に条件名を付けない**
        #   （条件表を作った瞬間に名前が変わって、前の結果と揃わなくなるのを防ぐ。
        #     読むときは最初のシートの割り当てを使う）
        self.sheet_box.configure(values=[""] + names)
        current = (chosen if chosen is not None
                   else self.vars["condition_sheet"].get()).strip()
        self.vars["condition_sheet"].set(current if current in names else "")

    def _create_condition_table(self):
        """**DXF のレイヤから条件表（xlsx）を作る**（ユーザー要望 2026-08-21）。

        「吸音率」シートに材料一覧、条件シートにレイヤーと材料番号の欄が入る。
        既にあるファイルは上書きせず、面数・面積だけ更新する。
        """
        import condition_table as ct
        import run_project

        problem = self._collect()
        if problem:
            messagebox.showwarning("条件を確認してください", problem)
            return
        try:
            self.project.save()
            model = run_project._model_for(self.project)
            library = run_project._library_for(self.project)
            if library is None:
                messagebox.showwarning(
                    "吸音率の一覧がありません",
                    "吸音率（CSV）を指定すると、その材料一覧を「吸音率」シートに"
                    "書き込みます。指定しないまま作ると番号を手で書くことになります。")
            path = ct.create(self.project, model, library)
        except Exception as e:
            messagebox.showerror("条件表を作れませんでした",
                                 f"{type(e).__name__}: {e}")
            return
        self.vars["condition_csv"].set(path)
        self._refresh_sheets()
        layers = len(getattr(model, "layer_counts", {}) or {})
        messagebox.showinfo(
            "条件表を作りました",
            f"{path}{chr(10)}{chr(10)}レイヤー {layers} 件を並べました。"
            f"Excel で「材料番号」の列に番号を入れてください"
            f"（材料名は隣に自動で出ます）。"
            f"{chr(10)}条件を増やすときはシートを複製して名前を変えます。")
        self._open_condition_table()

    def _open_condition_table(self):
        """条件表を既定のアプリ（Excel など）で開く。無ければ作る。"""
        import condition_table as ct

        problem = self._collect()
        if problem:
            messagebox.showwarning("条件を確認してください", problem)
            return
        path = ct.path(self.project)
        if not os.path.exists(path):
            self._create_condition_table()
            return
        try:
            os.startfile(path)
        except Exception:
            messagebox.showinfo("条件表", f"ここにあります: {path}")

    def _on_view(self):
        """計算し直さずに、保存済みの結果を開く。"""
        if not pj.has_results(self.project):
            messagebox.showinfo("結果がありません",
                                f"{self.project.folder} にまだ計算結果がありません。\n"
                                f"「計算する ▶」を先に実行してください。")
            return
        self.action = "view"
        self.root.destroy()

    def _on_auralize(self):
        """インパルス応答をドライソースに畳み込んで聴く画面（`auralize.py`）を開く。

        ★**この画面は閉じない**（別のプロセスで立ち上げ、ブラウザの窓で開く）。
        条件を直して計算し直したら、可聴化の画面の「結果を読み直す」で取り込める。
        """
        error = self._collect()
        if error:
            messagebox.showerror("入力を確認してください", error)
            return
        if not pj.has_results(self.project):
            messagebox.showinfo("結果がありません",
                                f"{self.project.folder} にまだ計算結果がありません。\n"
                                f"「計算する ▶」を先に実行してください。")
            return
        script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "auralize.py")
        subprocess.Popen([sys.executable, script, self.project.folder],
                         cwd=os.path.dirname(script))
        self.status.config(text="可聴化の画面をブラウザで開きます（結果を読むので少し待ちます）")

    def _on_compare(self):
        """計算結果を窓に並べて見比べる画面（`result_viewer.py`）を開く。

        ★**この画面は閉じない**（別のプロセスで立ち上げ、ブラウザの窓で開く）。
        計算し直したら、見比べる画面の「結果を読み直す」で取り込める。
        """
        error = self._collect()
        if error:
            messagebox.showerror("入力を確認してください", error)
            return
        if not pj.has_results(self.project):
            messagebox.showinfo("結果がありません",
                                f"{self.project.folder} にまだ計算結果がありません。\n"
                                f"「計算する ▶」を先に実行してください。")
            return
        script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "result_viewer.py")
        subprocess.Popen([sys.executable, script, self.project.folder],
                         cwd=os.path.dirname(script))
        self.status.config(text="結果を見比べる画面をブラウザで開きます")

    def _on_run(self):
        error = self._collect()
        if error:
            messagebox.showerror("入力を確認してください", error)
            return
        self.action = "run"
        self.root.destroy()

    def _close(self):
        self.action = None
        self.root.destroy()


def ask(project=None, folder=None):
    """条件入力ウィンドウを開く。(Project, 'run'|'normals'|None) を返す。

    'normals' は**面の確認ウィンドウ**（`face_editor.py`。法線と吸音材）。
    キーの名前は project.json 側との互換のためそのままにしてある。
    """
    return SetupWindow(project=project, folder=folder).run()


if __name__ == "__main__":
    import sys

    result, action = ask(folder=sys.argv[1] if len(sys.argv) > 1 else None)
    print(f"action={action}\n{result.summary()}")
