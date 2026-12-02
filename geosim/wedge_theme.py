"""TubeAnalyzer の theme.py から 2026-12-03 に転記。

画面の見た目（配色・書体・部品の形）と、見た目に関わる小さな部品。

**DA 分析（`da_analyzer/theme.py`）の写し**（2026-09-25）。meas_project のアプリを
行き来しても迷わないよう見た目を揃えている。直すときは両方を見ること
（共通化は別途）。このアプリで変えたのは印の書き出し先のフォルダ名だけ。

以下は DA 分析での考え方（このアプリでも同じ。グラフの系列色＝報告書の赤・青・緑…は
画面の部品に使わない）。

- **色はグラフの色の意味を避ける。** 波形分析・時間波形出力では、緑 = 分析範囲、
  灰 = 除外、橙・黄緑 = 帯域の線、紫 = メモ、と色に意味がある。操作と選択は藍 1 色、
  済みの印だけ緑にして、グラフの色と取り違えないようにする
- **目立たせるのは左の手順欄だけ。** 他は静かにする（`app_shell.StepRail`）
- **文字の色はパレット、枠や部品の形はスタイルシート**に分ける。
  補足文の灰色は `common.qt_widgets.dim_label()` がパレットの「無効時の文字色」で
  付けているので、スタイルシートで `QWidget { color: … }` と書くと全部黒に戻ってしまう

チェックボックス等の印は SVG をキャッシュフォルダに書き出して `url()` で指す
（スタイルシートは Qt のリソースかファイルしか指せない。EXE に datas を足さずに
済むようにコードの中に持っている）。
"""

from __future__ import annotations

import os
import tempfile
from pathlib import Path

from PySide6.QtCore import QEvent, QObject, Qt
from PySide6.QtGui import QColor, QFont, QFontDatabase, QPalette
from PySide6.QtWidgets import (
    QAbstractScrollArea, QAbstractSpinBox, QApplication, QComboBox, QFrame,
    QGridLayout, QHBoxLayout, QLabel, QProgressBar, QPushButton, QToolTip,
    QVBoxLayout, QWidget,
)

def dim_label(label: QLabel) -> QLabel:
    """補足文をパレットの無効時の文字色で表示する。"""
    palette = label.palette()
    palette.setColor(QPalette.ColorRole.WindowText,
                     palette.color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.WindowText))
    label.setPalette(palette)
    return label

# ---------------------------------------------------------------------------
# 色
# ---------------------------------------------------------------------------
BG = "#E9ECEF"        # 下地（左の手順欄・メニュー）
SURF = "#FFFFFF"      # 面（本題・表・入力欄）
SURF2 = "#F4F6F8"     # 表の見出し・控えめなボタン
INK = "#1E2933"       # 文字
SUB = "#5B6772"       # 補足の文字
LINE = "#CDD3D9"      # 罫線・枠
ACC = "#2C5A85"       # 操作・選択（藍）
ACC_SOFT = "#D8E3EE"  # 選択行の地
OK = "#3D7A57"        # 済み
WARN = "#A8701A"      # 注意
STOP = "#A83A3A"      # 停止・エラー

# 書体。BIZ UD は Windows 10（1809）以降に標準で入っている。無い端末では順に代える
UI_FONTS = ("BIZ UDPGothic", "Yu Gothic UI", "Meiryo UI")
MONO_FONTS = ("BIZ UDGothic", "MS Gothic")
UI_PT = 10.0

_ICONS = {
    "check.svg": '<svg xmlns="http://www.w3.org/2000/svg" width="14" height="14" '
                 'viewBox="0 0 14 14"><path d="M3 7.2l2.6 2.6L11 4.4" fill="none" '
                 'stroke="#FFFFFF" stroke-width="2" stroke-linecap="round" '
                 'stroke-linejoin="round"/></svg>',
    "check_off.svg": '<svg xmlns="http://www.w3.org/2000/svg" width="14" height="14" '
                     'viewBox="0 0 14 14"><path d="M3 7.2l2.6 2.6L11 4.4" fill="none" '
                     'stroke="#8C959E" stroke-width="2" stroke-linecap="round" '
                     'stroke-linejoin="round"/></svg>',
    "dot.svg": '<svg xmlns="http://www.w3.org/2000/svg" width="14" height="14" '
               'viewBox="0 0 14 14"><circle cx="7" cy="7" r="3" fill="#FFFFFF"/></svg>',
    "down.svg": '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="6" '
                'viewBox="0 0 10 6"><path d="M1 1l4 4 4-4" fill="none" stroke="#5B6772" '
                'stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/></svg>',
    "up.svg": '<svg xmlns="http://www.w3.org/2000/svg" width="10" height="6" '
              'viewBox="0 0 10 6"><path d="M1 5l4-4 4 4" fill="none" stroke="#5B6772" '
              'stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/></svg>',
}


def _first_family(candidates) -> str:
    have = set(QFontDatabase.families())
    for name in candidates:
        if name in have:
            return name
    return candidates[-1]


def _icon_dir() -> str:
    """印の SVG を書き出したフォルダ（スタイルシートに書くので / 区切り）。"""
    base = Path(os.environ.get("LOCALAPPDATA") or tempfile.gettempdir())
    folder = base / "nea-wedge-absorber" / "theme"
    try:
        folder.mkdir(parents=True, exist_ok=True)
        for name, svg in _ICONS.items():
            path = folder / name
            if not path.exists() or path.read_text(encoding="utf-8") != svg:
                path.write_text(svg, encoding="utf-8")
    except OSError:
        folder = Path(tempfile.mkdtemp(prefix="wedge_theme_"))
        for name, svg in _ICONS.items():
            (folder / name).write_text(svg, encoding="utf-8")
    return str(folder).replace("\\", "/")


def mono_family() -> str:
    return _first_family(MONO_FONTS)


def _palette() -> QPalette:
    """明るい配色に固定する（Windows がダークでも同じ見た目にする）。"""
    pal = QPalette()
    roles = {
        QPalette.ColorRole.Window: SURF,
        QPalette.ColorRole.WindowText: INK,
        QPalette.ColorRole.Base: SURF,
        QPalette.ColorRole.AlternateBase: SURF2,
        QPalette.ColorRole.Text: INK,
        QPalette.ColorRole.Button: SURF,
        QPalette.ColorRole.ButtonText: INK,
        QPalette.ColorRole.Highlight: ACC_SOFT,
        QPalette.ColorRole.HighlightedText: INK,
        QPalette.ColorRole.ToolTipBase: SURF,
        QPalette.ColorRole.ToolTipText: INK,
        QPalette.ColorRole.PlaceholderText: "#8C959E",
        QPalette.ColorRole.Link: ACC,
        QPalette.ColorRole.Mid: LINE,
        QPalette.ColorRole.Dark: "#9AA3AC",
        QPalette.ColorRole.Light: SURF,
        QPalette.ColorRole.Midlight: SURF2,
        QPalette.ColorRole.Shadow: "#7C868F",
    }
    for role, color in roles.items():
        pal.setColor(role, QColor(color))
    # 無効時の文字色 = 補足文の色（`dim_label()` がこれを使う）
    for role in (QPalette.ColorRole.WindowText, QPalette.ColorRole.Text,
                 QPalette.ColorRole.ButtonText):
        pal.setColor(QPalette.ColorGroup.Disabled, role, QColor(SUB))
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Base, QColor(SURF2))
    pal.setColor(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Button, QColor(SURF2))
    return pal


def stylesheet(icons: str, mono: str) -> str:
    return f"""
QMainWindow, QMenuBar {{ background: {BG}; }}
QMenuBar {{ border-bottom: 1px solid {LINE}; }}
QMenuBar::item {{ padding: 4px 10px; background: transparent; }}
QMenuBar::item:selected {{ background: {ACC_SOFT}; }}
QMenu {{ background: {SURF}; border: 1px solid {LINE}; padding: 4px 0; }}
QMenu::item {{ padding: 5px 28px 5px 20px; }}
QMenu::item:selected {{ background: {ACC_SOFT}; color: {INK}; }}
QMenu::separator {{ height: 1px; background: {LINE}; margin: 4px 8px; }}
QStatusBar {{ background: {BG}; border-top: 1px solid {LINE}; }}
QToolTip {{ background: {SURF}; color: {INK}; border: 1px solid {LINE}; padding: 6px 8px; }}

/* ---- まとまり（QGroupBox）は枠を付けず、見出し＋上の罫線で区切る ---- */
/* 見出しの太さは QGroupBox::title には効かないので QGroupBox に書き、
   中身へ伝わる分は `QGroupBox *` で元に戻す */
QGroupBox {{
    border: none; border-top: 1px solid {LINE};
    margin-top: 28px; padding-top: 10px;
    font-weight: bold; font-size: 11pt;
}}
QGroupBox * {{ font-weight: normal; font-size: {UI_PT:g}pt; }}
QGroupBox::title {{
    subcontrol-origin: margin; subcontrol-position: top left;
    left: 0px; top: 4px; padding: 0;
}}
QGroupBox::indicator {{ width: 14px; height: 14px; }}

/* ---- 入力欄 ---- */
QLineEdit, QComboBox, QSpinBox, QDoubleSpinBox, QDateEdit, QTimeEdit, QDateTimeEdit {{
    background: {SURF}; border: 1px solid {LINE}; border-radius: 3px;
    padding: 2px 6px; min-height: 20px;
    selection-background-color: {ACC}; selection-color: white;
}}
QLineEdit:focus, QComboBox:focus, QSpinBox:focus, QDoubleSpinBox:focus,
QDateEdit:focus, QTimeEdit:focus, QDateTimeEdit:focus {{ border: 1px solid {ACC}; }}
QLineEdit:disabled, QComboBox:disabled, QSpinBox:disabled, QDoubleSpinBox:disabled,
QDateEdit:disabled, QTimeEdit:disabled, QDateTimeEdit:disabled {{ background: {SURF2}; }}
QLineEdit[mono="true"] {{ font-family: "{mono}"; }}
QComboBox::drop-down {{ border: none; width: 20px; }}
QComboBox::down-arrow, QDateEdit::down-arrow, QDateTimeEdit::down-arrow {{
    image: url({icons}/down.svg); width: 10px; height: 6px; }}
QDateEdit::drop-down, QDateTimeEdit::drop-down {{ border: none; width: 20px; }}
QComboBox QAbstractItemView {{
    background: {SURF}; border: 1px solid {LINE};
    selection-background-color: {ACC_SOFT}; selection-color: {INK}; outline: 0;
}}
QSpinBox::up-button, QDoubleSpinBox::up-button, QTimeEdit::up-button, QDateEdit::up-button,
QSpinBox::down-button, QDoubleSpinBox::down-button, QTimeEdit::down-button, QDateEdit::down-button {{
    border: none; width: 16px; }}
QSpinBox::up-arrow, QDoubleSpinBox::up-arrow, QTimeEdit::up-arrow, QDateEdit::up-arrow {{
    image: url({icons}/up.svg); width: 9px; height: 5px; }}
QSpinBox::down-arrow, QDoubleSpinBox::down-arrow, QTimeEdit::down-arrow, QDateEdit::down-arrow {{
    image: url({icons}/down.svg); width: 9px; height: 5px; }}

/* ---- ボタン ---- */
/* QToolButton（グラフのツールバー等）には当てない。当てると matplotlib の
   ツールバーのアイコンが描かれなくなった（2026-09-25） */
QPushButton {{
    background: {SURF}; border: 1px solid {LINE}; border-radius: 3px;
    padding: 3px 12px; min-height: 20px;
}}
QPushButton:hover {{ border-color: #9FB3C6; background: #F7F9FB; }}
QPushButton:pressed {{ background: {ACC_SOFT}; }}
QPushButton:focus {{ border-color: {ACC}; }}
QPushButton:checked {{ background: {ACC_SOFT}; border-color: {ACC}; }}
QPushButton:disabled {{ background: {SURF2}; border-color: #DDE1E5; }}
QPushButton[role="primary"] {{
    background: {ACC}; border: 1px solid {ACC}; color: white;
    font-size: 11pt; font-weight: bold; padding: 7px 26px;
}}
QPushButton[role="primary"]:hover {{ background: #244D73; }}
QPushButton[role="primary"]:disabled {{ background: #9DB0C3; border-color: #9DB0C3; color: #EEF2F6; }}
/* 画面の中の主な操作（波形分析の「分析データを作る」など）。固定欄の primary より小さい */
QPushButton[role="accent"] {{ background: {ACC}; border: 1px solid {ACC}; color: white;
    font-weight: bold; }}
QPushButton[role="accent"]:hover {{ background: #244D73; }}
QPushButton[role="accent"]:disabled {{ background: #9DB0C3; border-color: #9DB0C3; color: #EEF2F6; }}
QPushButton[role="stop"] {{ color: {STOP}; font-weight: bold; padding: 7px 16px; }}
QPushButton[role="stop"]:disabled {{ color: #C5CBD1; }}
QPushButton[role="quiet"] {{ background: {SURF2}; border: 1px solid transparent; padding: 3px 10px; }}
QPushButton[role="quiet"]:hover {{ border-color: {LINE}; }}
QPushButton[role="link"] {{ background: transparent; border: none; color: {ACC};
    padding: 3px 4px; text-decoration: underline; }}

/* ---- チェック・ラジオ ---- */
QCheckBox, QRadioButton {{ spacing: 7px; }}
QCheckBox::indicator, QRadioButton::indicator, QGroupBox::indicator {{
    width: 14px; height: 14px; border: 1px solid #7E8993; background: {SURF}; }}
QCheckBox::indicator, QGroupBox::indicator {{ border-radius: 3px; }}
QRadioButton::indicator {{ border-radius: 8px; }}
QCheckBox::indicator:hover, QRadioButton::indicator:hover {{ border-color: {ACC}; }}
QCheckBox::indicator:checked, QGroupBox::indicator:checked {{
    background: {ACC}; border-color: {ACC}; image: url({icons}/check.svg); }}
QRadioButton::indicator:checked {{
    background: {ACC}; border-color: {ACC}; image: url({icons}/dot.svg); }}
QCheckBox::indicator:disabled, QRadioButton::indicator:disabled {{
    background: {SURF2}; border-color: #C5CBD1; }}
QCheckBox::indicator:checked:disabled {{
    background: #C5CBD1; border-color: #C5CBD1; image: url({icons}/check.svg); }}
QRadioButton::indicator:checked:disabled {{
    background: #C5CBD1; border-color: #C5CBD1; image: url({icons}/dot.svg); }}
/* 表・一覧の中のチェック（「使用」の列、波形分析の帯域の一覧）も同じ印にする */
QTableView::indicator, QListView::indicator {{
    width: 14px; height: 14px; border: 1px solid #7E8993; border-radius: 3px;
    background: {SURF}; }}
QTableView::indicator:checked, QListView::indicator:checked {{
    background: {ACC}; border-color: {ACC}; image: url({icons}/check.svg); }}

/* ---- 表 ---- */
QTableView, QTableWidget, QListView, QListWidget, QTreeView {{
    background: {SURF}; border: 1px solid {LINE}; gridline-color: #E3E7EB;
    selection-background-color: {ACC_SOFT}; selection-color: {INK};
    alternate-background-color: {SURF2};
}}
QHeaderView::section {{
    background: {SURF2}; color: {SUB}; border: none;
    border-right: 1px solid #E3E7EB; border-bottom: 1px solid {LINE};
    padding: 4px 6px;
}}
QTableCornerButton::section {{ background: {SURF2}; border: none;
    border-bottom: 1px solid {LINE}; }}
QTableView QLineEdit, QTableWidget QLineEdit {{ border-radius: 0; padding: 0 4px; }}
/* 表の中に置いた入力欄は行の高さに収める */
QTableView QComboBox, QTableWidget QComboBox, QTableView QDateTimeEdit, QTableWidget QDateTimeEdit {{
    border-radius: 0; padding: 0 4px; min-height: 16px; }}

/* 共通部品（common.qt_widgets）の時分秒の欄は幅が固定なので、
   この書体・余白でも秒の「0.000s」が欠けない幅に広げる。\n   時・分は 40px だと「30m」の m が欠けて「30r」に見えたので 54px（2026-10-06） */
DurationInput QSpinBox {{ min-width: 62px; max-width: 62px; }}
DurationInput QDoubleSpinBox {{ min-width: 70px; max-width: 70px; }}

/* ---- タブ（波形分析の右の欄など、画面の中で使うもの） ---- */
QTabWidget::pane {{ border: 1px solid {LINE}; top: -1px; background: {SURF}; }}
QTabBar::tab {{
    background: {BG}; border: 1px solid {LINE}; border-bottom: none;
    padding: 5px 14px; margin-right: 2px; color: {SUB};
    border-top-left-radius: 3px; border-top-right-radius: 3px;
}}
QTabBar::tab:selected {{ background: {SURF}; color: {INK}; font-weight: bold; }}

QProgressBar {{ border: 1px solid {LINE}; border-radius: 3px; background: {SURF2};
    text-align: center; min-height: 16px; max-height: 16px; }}
QProgressBar::chunk {{ background: {ACC}; border-radius: 2px; }}
QSplitter::handle {{ background: {BG}; }}
QScrollArea {{ background: transparent; }}

/* ---- 画面の骨組み（app_shell.py・下の固定欄） ---- */
#StepRail {{ background: {BG}; border-right: 1px solid {LINE}; }}
#Step {{ border: none; border-left: 3px solid transparent; background: transparent;
    text-align: left; padding: 0; border-radius: 0; }}
#Step:hover {{ background: #E1E5E9; }}
#Step[current="true"] {{ background: {SURF}; border-left: 3px solid {ACC}; }}
#Step QLabel#StepTitle {{ font-size: 11pt; }}
#Step[current="true"] QLabel#StepTitle {{ font-weight: bold; color: {ACC}; }}
#Step QLabel#StepState {{ color: {SUB}; font-size: 9pt; }}
#Step QLabel#StepState[state="warn"] {{ color: {WARN}; }}
QLabel#StepNum {{ border: 1px solid #8C959E; border-radius: 11px; color: {SUB};
    font-family: "{mono}"; font-size: 9pt; background: transparent; }}
QLabel#StepNum[state="done"] {{ background: {OK}; border-color: {OK}; color: white; }}
QLabel#StepNum[state="current"] {{ background: {ACC}; border-color: {ACC}; color: white; }}
QLabel#RailGroup {{ color: {SUB}; font-size: 9pt; }}
#Page {{ background: {SURF}; }}
QLabel#PageTitle {{ font-size: 15pt; font-weight: bold; }}
#ActionBar {{ background: {SURF}; border-top: 1px solid {LINE}; }}
#IntervalStrip {{ background: {SURF}; border-bottom: 1px solid {LINE}; }}
QLabel#IntervalRange {{ font-family: "{mono}"; font-size: 10.5pt; }}
#IntervalEditor {{ background: {SURF2}; border-bottom: 1px solid {LINE}; }}
QLabel#HelpMark {{ border: 1px solid {LINE}; border-radius: 8px; color: {SUB};
    font-size: 8pt; background: {SURF}; }}
QLabel#HelpMark:hover {{ border-color: {ACC}; color: {ACC}; }}
QLabel[tone="warn"] {{ color: {WARN}; }}
QLabel[tone="error"] {{ color: {STOP}; }}
QLabel[tone="ok"] {{ color: {OK}; }}
QLabel[tone="h2"] {{ font-weight: bold; font-size: 11pt; }}
"""


def apply(app: QApplication):
    """アプリ全体に見た目を当てる（`main.main()` と `app_entry.py` の両方から呼ぶ）。"""
    app.setStyle("Fusion")
    app.setPalette(_palette())
    font = QFont(_first_family(UI_FONTS))
    font.setPointSizeF(UI_PT)
    font.setHintingPreference(QFont.HintingPreference.PreferNoHinting)
    app.setFont(font)
    app.setStyleSheet(stylesheet(_icon_dir(), mono_family()))
    # 参照を持っておかないと GC で消えて効かなくなる
    if getattr(app, "_wedge_wheel_guard", None) is None:
        app._wedge_wheel_guard = WheelGuard(app)
        app.installEventFilter(app._wedge_wheel_guard)


class WheelGuard(QObject):
    """スクロールの途中で、コンボ・数値の欄の値がホイールで変わるのを防ぐ（2026-09-25）。

    画面をホイールで下へ送っていると、カーソルの下に来たコンボ（時間変動の
    「グラフの印」など）の値が気付かないうちに変わってしまう、という指摘。

    - **コンボはホイールで変えない**（開いた一覧の中はふつうにスクロールできる。
      一覧は別のウィジェットなのでここでは止めない）
    - **数値・日時の欄は、クリックして入力中（フォーカスがある）ときだけ**ホイールで変わる
    - 止めたホイールは、外側のスクロールできる所（表 → 画面）へ回すので、
      画面のスクロールは途切れない
    """

    def eventFilter(self, obj, event):
        if event.type() != QEvent.Type.Wheel:
            return False
        if isinstance(obj, QComboBox):
            pass
        elif isinstance(obj, QAbstractSpinBox):
            if obj.hasFocus():
                return False
        else:
            return False
        self._forward(obj, event)
        return True

    @staticmethod
    def _forward(obj, event):
        """いちばん近い、その向きにまだスクロールできる外側へ渡す。"""
        dy = event.angleDelta().y()
        w = obj.parentWidget()
        while w is not None:
            if isinstance(w, QAbstractScrollArea):
                bar = w.verticalScrollBar()
                if bar.maximum() > bar.minimum() and (
                        (dy < 0 and bar.value() < bar.maximum())
                        or (dy > 0 and bar.value() > bar.minimum())):
                    QApplication.sendEvent(bar, event)
                    return
            w = w.parentWidget()


# ---------------------------------------------------------------------------
# 部品
# ---------------------------------------------------------------------------
def repolish(widget: QWidget):
    """動的プロパティを変えたあとにスタイルを当て直す。"""
    st = widget.style()
    st.unpolish(widget)
    st.polish(widget)
    widget.update()


def set_role(button: QPushButton, role: str) -> QPushButton:
    """ボタンの役割（primary / stop / quiet / link）。見た目はスタイルシートが決める。"""
    button.setProperty("role", role)
    repolish(button)
    return button


def set_tone(label: QLabel, tone: str | None) -> QLabel:
    """文字の調子（warn / error / ok / h2 / None）。"""
    label.setProperty("tone", tone or "")
    repolish(label)
    return label


def mono(edit: QWidget) -> QWidget:
    """パスや時刻の欄を等幅にする（桁と区切りが縦に揃う）。"""
    edit.setProperty("mono", True)
    repolish(edit)
    return edit


def heading(text: str) -> QLabel:
    """まとまりの見出し（QGroupBox を使わないところ用）。"""
    return set_tone(QLabel(text), "h2")


class HelpMark(QLabel):
    """「?」の印。載せると説明が出る。押しても出る（載せて待たなくてよい）。

    画面に直に書いていた長い説明は、慣れた人には毎回読み飛ばす壁になるので
    ここへ移す（2026-09-25）。
    """

    def __init__(self, tip: str, parent=None):
        super().__init__("?", parent)
        self.setObjectName("HelpMark")
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.setFixedSize(16, 16)
        self.setToolTip(tip)
        self.setCursor(Qt.CursorShape.WhatsThisCursor)

    def mousePressEvent(self, event):
        QToolTip.showText(self.mapToGlobal(self.rect().bottomLeft()), self.toolTip(), self)


def columns(*cols, stretch=None, spacing: int = 28) -> QWidget:
    """まとまりを左右の列に並べる。`cols` は列ごとのウィジェットの並び（上から）。

    各列の下には伸びしろを入れるので、高さの違う列を並べても上揃えになる。
    列はそれぞれウィジェットなので、`box.cols[i].setVisible(False)` で列ごと隠すと
    残りの列が幅いっぱいに広がる（周波数特性の騒音／振動の切り替えで使う）。
    """
    box = QWidget()
    row = QHBoxLayout(box)
    row.setContentsMargins(0, 0, 0, 0)
    row.setSpacing(spacing)
    box.cols = []
    for i, widgets in enumerate(cols):
        holder = QWidget()
        col = QVBoxLayout(holder)
        col.setContentsMargins(0, 0, 0, 0)
        col.setSpacing(10)
        for w in widgets:
            col.addWidget(w)
        col.addStretch(1)
        row.addWidget(holder, stretch[i] if stretch else 1)
        box.cols.append(holder)
    return box


def with_help(widget: QWidget, tip: str) -> QWidget:
    """ウィジェットの右に「?」を付けて1つにまとめる。"""
    box = QWidget()
    lay = QHBoxLayout(box)
    lay.setContentsMargins(0, 0, 0, 0)
    lay.setSpacing(6)
    lay.addWidget(widget)
    lay.addWidget(HelpMark(tip))
    lay.addStretch()
    return box


class ActionBar(QFrame):
    """タブの下に固定する実行欄（出力先・進み具合・実行ボタン）。

    スクロールの一番下にあると、項目の多いタブでは実行ボタンが見えなかった。
    タブは自分の出力先の欄とボタンをここに入れ、`main.py` がスクロールの外に置く。

        ┌──────────────────────────────────────────────────────────┐
        │ 出力先 [......................] [参照…]   [確認] [▶ 実行] [停止] │
        │ （状態の文字）                          [進み具合━━━━━━━]   │
        └──────────────────────────────────────────────────────────┘
    """

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("ActionBar")
        outer = QVBoxLayout(self)
        outer.setContentsMargins(28, 10, 20, 10)
        outer.setSpacing(6)
        top = QHBoxLayout()
        top.setSpacing(16)
        self._rows = QGridLayout()
        self._rows.setHorizontalSpacing(8)
        self._rows.setVerticalSpacing(6)
        self._rows.setColumnStretch(1, 1)
        top.addLayout(self._rows, 1)
        self._buttons = QHBoxLayout()
        self._buttons.setSpacing(8)
        top.addLayout(self._buttons)
        outer.addLayout(top)
        self._bottom = QHBoxLayout()
        self._bottom.setSpacing(12)
        outer.addLayout(self._bottom)
        self._n = 0

    def add_row(self, label: str, *widgets):
        """左側に「見出し ＋ 欄」の行を足す。"""
        lab = dim_label(QLabel(label))
        self._rows.addWidget(lab, self._n, 0)
        box = QHBoxLayout()
        box.setSpacing(6)
        for w in widgets:
            if isinstance(w, int):
                box.addSpacing(w)
            else:
                box.addWidget(w, 1 if w is widgets[0] else 0)
        self._rows.addLayout(box, self._n, 1)
        self._n += 1

    def add_left(self, *widgets):
        """左側に、見出しの無いボタン等の並びを足す（左詰め）。"""
        box = QHBoxLayout()
        box.setSpacing(6)
        for w in widgets:
            box.addWidget(w)
        box.addStretch()
        self._rows.addLayout(box, self._n, 0, 1, 2)
        self._n += 1

    def add_buttons(self, *buttons):
        for b in buttons:
            self._buttons.addWidget(b, 0, Qt.AlignmentFlag.AlignVCenter)

    def add_status(self, status: QLabel, progress: QProgressBar | None = None):
        status.setWordWrap(True)
        self._bottom.addWidget(status, 1)
        if progress is not None:
            progress.setFixedWidth(260)
            self._bottom.addWidget(progress)

