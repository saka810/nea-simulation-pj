"""win32 バックエンドで GLLViewer を動かす小道具（UIA は一部の操作で固まるため）。

操作の前後に画面上部へ帯を出す `operating()` もここにある（SoundVision 側でも使う）。
GLLViewer の場所が違う PC では、環境変数 GLLVIEWER_EXE で指定する。
"""
import os
import time
import warnings

from pywinauto import Application

warnings.filterwarnings("ignore")
EXE = os.environ.get("GLLVIEWER_EXE", r"C:\Program Files (x86)\AFMG\EASE GLLViewer\EASE GLLViewer.exe")


import contextlib
import subprocess
import sys
import tempfile
from pathlib import Path


@contextlib.contextmanager
def operating(text, countdown=3):
    """操作の前に帯を出して countdown 秒待ち、終わったら「終了」を出して消す。"""
    flag = Path(tempfile.mkdtemp()) / "done"
    proc = subprocess.Popen([sys.executable, str(Path(__file__).with_name("overlay.py")),
                             text, str(countdown), str(flag)])
    time.sleep(countdown)
    try:
        yield
    finally:
        flag.touch()
        try:
            proc.wait(timeout=5)
        except subprocess.TimeoutExpired:
            proc.kill()


def app():
    return Application(backend="win32").connect(path=EXE, timeout=10)


def file_dialog(title, path, wait=6):
    """標準のファイル画面（#32770）にパスを入れて Enter。"""
    a = app()
    dlg = a.window(title=title, class_name="#32770")
    dlg.wait("exists visible", timeout=20)
    edit = dlg.child_window(control_id=1148, class_name="Edit")
    edit.set_edit_text(path)
    edit.type_keys("{ENTER}")
    time.sleep(wait)


def main_window():
    return app().window(title_re="View GLL:.*")


def menu(path, wait=3):
    """WinForms の MenuStrip を UIA で探し、マウスのクリックでたどる（Invoke だとモーダル画面で固まる）。"""
    u = Application(backend="uia").connect(path=EXE, timeout=10)
    w = u.window(title_re="View GLL:.*")
    w.set_focus()
    from pywinauto import Desktop
    for name in path.split("->"):
        # 開いている（画面に見えている）メニュー項目の中から名前で選ぶ。
        # 同じ名前（Clipboard など）が別の子メニューにもあるので、見えているものだけを見る。
        for _ in range(20):
            hits = [m for top in Desktop(backend="uia").windows(process=w.process_id())
                    for m in top.descendants(control_type="MenuItem")
                    if m.element_info.name == name and m.is_visible()
                    and m.rectangle().width() > 0]
            if hits:
                break
            time.sleep(0.5)
        else:
            raise RuntimeError(f"メニュー項目 {name!r} が見えません")
        hits[-1].click_input()
        time.sleep(0.8)
    time.sleep(wait)


def find(cls, text):
    for c in main_window().descendants():
        if cls in c.class_name() and c.window_text().startswith(text):
            return c.handle


def send_table_to_clipboard():
    """File → Send Table To → Clipboard。子メニューは部品として見えないのでキーで選ぶ。"""
    import win32clipboard as cb
    from pywinauto import keyboard
    cb.OpenClipboard(); cb.EmptyClipboard(); cb.CloseClipboard()
    menu("File", wait=1)
    keyboard.send_keys("{DOWN 9}"); time.sleep(0.4)
    keyboard.send_keys("{RIGHT}"); time.sleep(0.4)
    keyboard.send_keys("{ENTER}"); time.sleep(3)
    cb.OpenClipboard()
    try:
        return cb.GetClipboardData(cb.CF_UNICODETEXT) if cb.IsClipboardFormatAvailable(cb.CF_UNICODETEXT) else ""
    finally:
        cb.CloseClipboard()
