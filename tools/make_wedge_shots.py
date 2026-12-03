"""吸音楔のマニュアル用画像を撮る。

リポジトリ直下で .venv/Scripts/python tools/make_wedge_shots.py [出力先] を実行。
出力先の既定は docs/画像/吸音楔。前回のフォルダ設定は保存しない。
"""

import argparse
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "geosim"))

from PySide6.QtCore import QEventLoop, Qt, QTimer
from PySide6.QtGui import QFontDatabase
from PySide6.QtWidgets import QApplication

import wedge_gui as gui
import wedge_project as model
import wedge_report as report


def capture(window, app, target):
    for _ in range(4):
        app.processEvents()
    if not window.grab().save(str(target)):
        raise OSError(f"画像を保存できませんでした。{target}")
    print(target)


def main():
    parser = argparse.ArgumentParser(description="吸音楔の操作画面と帳票の画像を保存します。")
    parser.add_argument("folder", nargs="?", type=Path, default=ROOT / "docs" / "画像" / "吸音楔")
    out = parser.parse_args().folder.resolve()
    out.mkdir(parents=True, exist_ok=True)
    os.environ["DIALOG_DIRS_NO_PERSIST"] = "1"
    app = QApplication([])
    if "BIZ UDGothic" not in QFontDatabase.families() and os.name == "nt":
        # Windows のオフスクリーン環境ではシステムフォントが列挙されないことがある。
        fonts = Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"
        for path in sorted(fonts.glob("BIZ-UDGothic*.ttc")):
            QFontDatabase.addApplicationFont(str(path))
    gui.theme.apply(app)
    gui.wa.use_japanese_font()
    conditions = [
        model.Condition(name="標準楔", width="600", ridges="3", taper_length="450",
                        cut_length="90", air_length="50"),
        model.Condition(name="熱緩和・先端幅指定", series=1, flow_resistance="5000",
                        thermal=model.RELAXATION, ry_ratio="1.2", taper_length="240",
                        tip_mode=model.CUT_WIDTH, cut_width="45", air_length="30"),
    ]
    project = model.Project(conditions, model.FrequencySettings(f_min="63", f_max="500"))
    project.doc.recipient = "国立大学法人 ○○大学"
    project.doc.project_name = "半無響室 吸音材の検討"
    window = gui.MainWindow(project)
    window.setAttribute(Qt.WidgetAttribute.WA_DontShowOnScreen)
    window.show()
    try:
        window._show_guide("air_length")  # 入力の手引きの見本（標準から変えた項目）
        capture(window, app, out / "wedge_conditions.png")
        window.rail.set_current(1)
        window.request_calculation()
        loop = QEventLoop()
        window._thread.finished.connect(loop.quit)
        QTimer.singleShot(60000, loop.quit)
        loop.exec()
        if not window.current_results:
            raise RuntimeError(window.calculation_status.text())
        window._show_guide("f_max")
        capture(window, app, out / "wedge_comparison.png")
        window.rail.set_current(window.output_index)
        capture(window, app, out / "wedge_output.png")
        window._step_preview(2)
        capture(window, app, out / "wedge_output_comparison.png")
        report.save_report(out / "wedge_report", project, window.results, window.pages, pdf=False, png=True)
        window.rail.set_current(window.room_index)
        room_page = window.room_page
        window._show_guide("room_kind")
        capture(window, app, out / "wedge_room_plan.png")
        room_page.calculate()
        loop = QEventLoop()
        room_page.thread.finished.connect(loop.quit)
        QTimer.singleShot(60000, loop.quit)
        loop.exec()
        if room_page.current_result is None:
            raise RuntimeError(room_page.status.text())
        capture(window, app, out / "wedge_room_result.png")
        room_page.change_kind(model.ANECHOIC)
        room_page.change("source_mode", model.CUSTOM_SOURCE)
        for axis, value in zip("xyz", ("2400", "2000", "1500")):
            room_page.change(f"source_{axis}", value)
        room_page.refresh()
        room_page.set_view(1)
        window._show_guide("source_mode")
        capture(window, app, out / "wedge_room_perspective.png")
    finally:
        if window._thread is not None:
            window._thread.quit()
            window._thread.wait()
            app.processEvents()
        if window.room_page.thread is not None:
            window.room_page.thread.quit()
            window.room_page.thread.wait()
            app.processEvents()
        window.dirty = False
        window.close()


if __name__ == "__main__":
    main()
