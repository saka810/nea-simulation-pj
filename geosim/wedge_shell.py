"""TubeAnalyzer の app_shell.py から 2026-12-03 に転記。

画面の骨組み: 左の手順欄（StepRail）と、本題の入れ物（Page）。

**DA 分析（`da_analyzer/app_shell.py`）の写し**（2026-09-25）。以下は DA 分析での経緯。

2026-09-25 に上の横タブから置き換えた。横タブだと「読み込み → 校正 → 指標算出」の
順番も、どこまで済んだかも画面から分からなかったため。

    ┌────────────┬──────────────────────────────┐
    │ ✓ 読み込み  │ 指標算出                      │
    │   2フォルダ │ （タブの中身。ここだけスクロール）│
    │ ✓ 校正     │                              │
    │ ③ 指標算出  ├──────────────────────────────┤
    │ 結果から作る │ 出力先 [....]   [▶ 実行] [停止] │ ← ActionBar（固定）
    │   時間波形… │                              │
    └────────────┴──────────────────────────────┘

番号は**本当に順番がある 1〜3 にだけ**付ける。結果から作る3つは順不同なので付けない。
"""

from __future__ import annotations

from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QFrame, QHBoxLayout, QLabel, QPushButton, QScrollArea, QStackedWidget,
    QVBoxLayout, QWidget,
)

import wedge_theme as theme


class _Step(QPushButton):
    """手順欄の1行（番号・名前・状態）。ボタンなのでキーボードでも選べる。"""

    def __init__(self, num: int | None, title: str):
        super().__init__()
        self.setObjectName("Step")
        self.setCursor(Qt.CursorShape.PointingHandCursor)
        self.num = num
        lay = QHBoxLayout(self)
        lay.setContentsMargins(14, 9, 10, 9)
        lay.setSpacing(10)
        if num is not None:
            self.badge = QLabel(str(num))
            self.badge.setObjectName("StepNum")
            self.badge.setFixedSize(22, 22)
            self.badge.setAlignment(Qt.AlignmentFlag.AlignCenter)
            lay.addWidget(self.badge, 0, Qt.AlignmentFlag.AlignTop)
        else:
            self.badge = None
            lay.addSpacing(32)
        col = QVBoxLayout()
        col.setSpacing(1)
        self.title = QLabel(title)
        self.title.setObjectName("StepTitle")
        col.addWidget(self.title)
        self.state = QLabel("")
        self.state.setObjectName("StepState")
        self.state.setVisible(False)
        col.addWidget(self.state)
        lay.addLayout(col, 1)
        for w in (self.title, self.state):
            w.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        if self.badge is not None:
            self.badge.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
        self._done = False

    # QPushButton の既定の大きさは文字から決まるので、中に置いた行の大きさを返す
    def sizeHint(self):
        return self.layout().sizeHint()

    def minimumSizeHint(self):
        return self.layout().minimumSize()

    def set_current(self, on: bool):
        self.setProperty("current", on)
        theme.repolish(self)
        for w in (self.title, self.state):
            theme.repolish(w)
        self._paint_badge()

    def set_state(self, text: str, done: bool = False, warn: bool = False):
        self._done = done
        self.state.setText(text)
        self.state.setVisible(bool(text))
        self.state.setProperty("state", "warn" if warn else "")
        theme.repolish(self.state)
        self._paint_badge()
        self.updateGeometry()

    def _paint_badge(self):
        if self.badge is None:
            return
        current = bool(self.property("current"))
        if self._done:
            self.badge.setText("✓")
            state = "done"
        else:
            self.badge.setText(str(self.num))
            state = "current" if current else ""
        self.badge.setProperty("state", state)
        theme.repolish(self.badge)


class StepRail(QFrame):
    """左の手順欄。`currentChanged(index)` で本題を切り替える。"""

    currentChanged = Signal(int)

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName("StepRail")
        self.setFixedWidth(200)
        self._lay = QVBoxLayout(self)
        self._lay.setContentsMargins(0, 12, 0, 12)
        self._lay.setSpacing(2)
        self._lay.addStretch(1)
        self._steps: list[_Step] = []
        self._current = -1

    def add_step(self, title: str, num: int | None = None) -> int:
        step = _Step(num, title)
        idx = len(self._steps)
        step.clicked.connect(lambda: self.set_current(idx))
        self._lay.insertWidget(self._lay.count() - 1, step)
        self._steps.append(step)
        return idx

    def add_group(self, text: str):
        """番号の無い行の上に付ける小見出し。"""
        self._lay.insertSpacing(self._lay.count() - 1, 14)
        lab = QLabel(text)
        lab.setObjectName("RailGroup")
        lab.setContentsMargins(16, 0, 0, 4)
        self._lay.insertWidget(self._lay.count() - 1, lab)

    def set_current(self, idx: int):
        if idx == self._current or not (0 <= idx < len(self._steps)):
            return
        self._current = idx
        for i, s in enumerate(self._steps):
            s.set_current(i == idx)
        self.currentChanged.emit(idx)

    def current(self) -> int:
        return self._current

    def set_state(self, idx: int, text: str, done: bool = False, warn: bool = False):
        self._steps[idx].set_state(text, done=done, warn=warn)

    def step(self, idx: int) -> _Step:
        return self._steps[idx]


class Page(QFrame):
    """本題の入れ物。見出し・スクロールする中身・下の固定欄（あれば）。"""

    def __init__(self, title: str, content: QWidget, action_bar: QWidget | None = None):
        super().__init__()
        self.setObjectName("Page")
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        head = QLabel(title)
        head.setObjectName("PageTitle")
        head.setContentsMargins(28, 16, 28, 2)
        lay.addWidget(head)
        # 表やリストに最低高さを持たせているので、画面の小さいノートPCだと
        # 縦に収まらないことがある。中身だけスクロールで逃がす
        area = QScrollArea()
        area.setWidgetResizable(True)
        area.setFrameShape(QScrollArea.Shape.NoFrame)
        content.setContentsMargins(20, 0, 20, 8)
        area.setWidget(content)
        lay.addWidget(area, 1)
        if action_bar is not None:
            lay.addWidget(action_bar)
        self.content = content


class PageStack(QStackedWidget):
    """本題の切り替え。`QTabWidget` と同じ呼び方（`setCurrentIndex` 等）で使える。

    マニュアルのスクリーンショット（`docs/make_shots.py`）が `win.tabs.setCurrentIndex()`
    で画面を切り替えているので、名前と呼び方を揃えてある。
    """
