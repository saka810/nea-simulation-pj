"""SoundVision の操作（画面の座標でクリックし、画面写真で確かめる）。

SoundVision は JUCE で作られていて、ボタンやメニューを部品の名前で指定できない。
そのため「前面が SoundVision であることを確かめてから座標をクリック → 画面写真を撮って目で確かめる」を 1 手ずつ繰り返す。
前面が SoundVision でなければ押さずに止める（別の窓を誤って押さないため）。

使い方（tools\\gll_sv\\.venv の python で）:
    sv.py open <プロジェクト.xmlp>        起動してプロジェクトを開く（40 秒待つ）
    sv.py front                           SoundVision を前に出して撮る
    sv.py shot                            画面全体を sv_view.png に撮る（1920 幅は 0.75 倍、狭い画面は等倍）
    sv.py zoom X0 Y0 X1 Y1                その範囲を等倍で sv_zoom.png に撮る
    sv.py click X Y 説明 / dclick X Y 説明  クリック・ダブルクリック（座標は画面の実ピクセル）
    sv.py key "{ESC}" 説明                キー操作
★プロジェクトは保存しない（Ctrl+S・保存ボタンを押さない）。
写真の置き場は環境変数 SV_SHOT_DIR（既定はこのフォルダの _shots。Git 管理外）。
"""
import ctypes
import os
import subprocess
import sys
import time
from pathlib import Path

from PIL import ImageGrab
from pywinauto import Desktop, keyboard, mouse

import w32

EXE = os.environ.get("SOUNDVISION_EXE", r"C:\Program Files\L-Acoustics\Soundvision 2026.4\Soundvision.exe")
SHOTS = Path(os.environ.get("SV_SHOT_DIR", Path(__file__).with_name("_shots")))
u32 = ctypes.windll.user32


def sv_window():
    ws = [w for w in Desktop(backend="win32").windows() if w.window_text().startswith("L-Acoustics Soundvision")]
    return ws[0] if ws else None


def fg_pid():
    pid = ctypes.c_ulong()
    u32.GetWindowThreadProcessId(u32.GetForegroundWindow(), ctypes.byref(pid))
    return pid.value


def ensure_front():
    """前面が SV（本体か SV が出した画面）であることを確かめる。違えば本体を前に出し、それでも違えば止める。"""
    w = sv_window()
    if w is None:
        raise SystemExit("SoundVision の窓がありません")
    if fg_pid() != w.process_id():
        try:
            w.set_focus()
        except Exception:
            pass
        time.sleep(0.5)
    if fg_pid() != w.process_id():
        buf = ctypes.create_unicode_buffer(512)
        u32.GetWindowTextW(u32.GetForegroundWindow(), buf, 512)
        raise SystemExit(f"前面が SoundVision ではないので押しません: {buf.value!r}")


def shot(name="sv_view.png", box=None, scale=None):
    SHOTS.mkdir(exist_ok=True)
    im = ImageGrab.grab(all_screens=True)
    if scale is None:  # 1920 幅なら 0.75 倍、狭い画面（リモートを返した後の 1024×768 など）は等倍
        scale = 0.75 if im.width > 1400 else 1
    im = im.crop(box) if box else im
    if scale != 1:
        im = im.resize((int(im.width * scale), int(im.height * scale)))
    im.save(SHOTS / name)
    print(SHOTS / name)


def main(argv):
    cmd = argv[0]
    if cmd == "open":
        with w32.operating("SoundVision を起動してプロジェクトを開きます"):
            subprocess.Popen([EXE, argv[1]])
            time.sleep(40)
        w = sv_window()
        print(w.window_text() if w else "SoundVision の窓が見つかりません")
    elif cmd == "front":
        with w32.operating("SoundVision を前に出します"):
            ensure_front()
            time.sleep(1)
    elif cmd in ("click", "dclick", "key"):
        with w32.operating(f"SoundVision：{argv[-1]}"):
            ensure_front()
            if cmd == "key":
                keyboard.send_keys(argv[1])
            else:
                x, y = int(argv[1]), int(argv[2])
                (mouse.double_click if cmd == "dclick" else mouse.click)(coords=(x, y))
            time.sleep(2.5)
    if cmd == "zoom":
        shot("sv_zoom.png", tuple(map(int, argv[1:5])), scale=1)
    else:
        shot()


if __name__ == "__main__":
    main(sys.argv[1:])
