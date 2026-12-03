"""吸音楔計算の起動口（EXE の入口・吸音楔計算.bat の起動先）。

EXE は画面が出るまで 10 秒ほどかかる（matplotlib・numpy の読み込み）ので、
音響管分析（Claude プロジェクト tube_analyzer/app_entry.py）と同じく、重い wedge_gui を読む**前**に
「吸音楔計算 起動中...」の起動画面を出す（2026-12-03 ユーザー）。
このファイルは PySide6 と wedge_theme・dialog_dirs（どちらも軽い）だけを先に読む。
"""

import os
from pathlib import Path
import sys
import time

APP_TITLE = "吸音楔計算"
SPLASH_MINIMUM_MS = 700  # すぐ消えて読めない、を防ぐ（Claude プロジェクト common/startup_splash.py と同じ）


def app_icon():
    """アプリのアイコン（3 山の楔。資料/アイコン候補/吸音楔計算 の S_D を採用。2026-12-03 ユーザー）。

    EXE では _internal（sys._MEIPASS）に、リポジトリでは geosim/ にある。無ければ Qt の既定のまま。
    """
    from PySide6.QtGui import QIcon
    folder = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent))
    path = folder / "wedge_icon.ico"
    return QIcon(str(path)) if path.exists() else QIcon()


def set_taskbar_id():
    """python.exe から起動したときだけ、タスクバーに Python でなく楔のアイコンを出す。

    EXE では付けない。付けると Windows がタスクバーのボタンを EXE 本体でなく登録のない識別名で扱い、
    汎用のアイコンになった（EXE 本体・窓のアイコンは楔なのに。2026-12-03 に確かめた）。
    EXE では識別名なしで、EXE 本体のアイコン（spec の icon=）がそのまま出る。
    """
    if sys.platform == "win32" and not getattr(sys, "frozen", False):
        import ctypes
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("NEA.WedgeAbsorber")


def show_splash(app):
    """藍の地に楔のアイコン・アプリ名・「起動中...」を描いた起動画面をすぐ出す。"""
    from PySide6.QtCore import QRect, Qt
    from PySide6.QtGui import QColor, QFont, QPainter, QPixmap
    from PySide6.QtWidgets import QSplashScreen
    import wedge_theme as theme

    pixmap = QPixmap(480, 200)
    pixmap.fill(QColor(theme.ACC))
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    icon = app_icon()
    if not icon.isNull():
        painter.drawPixmap(QRect(208, 18, 64, 64), icon.pixmap(64, 64))
    font = QFont(app.font())
    font.setPointSize(24)
    font.setBold(True)
    painter.setFont(font)
    painter.setPen(QColor("white"))
    painter.drawText(QRect(0, 86, 480, 50), Qt.AlignmentFlag.AlignHCenter, APP_TITLE)
    font = QFont(app.font())
    font.setPointSize(11)
    painter.setFont(font)
    painter.setPen(QColor(theme.ACC_SOFT))
    painter.drawText(QRect(0, 146, 480, 30), Qt.AlignmentFlag.AlignHCenter, "起動中...")
    painter.end()

    splash = QSplashScreen(pixmap, Qt.WindowType.WindowStaysOnTopHint)
    splash.show()
    app.processEvents()
    probe = os.environ.get("WEDGE_SPLASH_PROBE", "").strip()
    if probe:  # EXE の点検用（tools/build_wedge_exe.py）。ふだんは何も書かない
        Path(probe).mkdir(parents=True, exist_ok=True)
        pixmap.save(str(Path(probe) / "splash.png"), "PNG")
    return splash


def finish_splash(app, splash, window, shown_at):
    """本画面を出してから、最低表示時間が過ぎたら起動画面を閉じる。"""
    from PySide6.QtCore import QEventLoop, QTimer
    window.show()
    app.processEvents()
    remain_ms = SPLASH_MINIMUM_MS - int((time.monotonic() - shown_at) * 1000)
    if remain_ms > 0:
        loop = QEventLoop()
        QTimer.singleShot(remain_ms, loop.quit)
        loop.exec()
    splash.finish(window)


def main():
    if os.environ.get("WEDGE_SELF_TEST"):  # 自己点検は起動画面なしで（wedge_gui.main が受け持つ）
        import wedge_gui
        return wedge_gui.run_self_test()
    from PySide6.QtWidgets import QApplication
    import dialog_dirs as dd
    import wedge_theme as theme

    dd.enable_persistence("nea-wedge-absorber")
    set_taskbar_id()
    app = QApplication.instance() or QApplication(sys.argv)
    app.setWindowIcon(app_icon())
    theme.apply(app)
    splash = show_splash(app)
    shown_at = time.monotonic()

    import wedge_gui  # ここで matplotlib・numpy を読む（数秒）。起動画面はその間出ている
    window = wedge_gui.create_main_window()
    finish_splash(app, splash, window, shown_at)
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
