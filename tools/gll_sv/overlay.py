"""画面上部に「Claude が操作します」の帯を出す（別プロセス）。

使い方: overlay.py <内容> <カウントダウン秒> <終了の合図ファイル>
  カウントダウン中は黄色で「あと N 秒で操作を始めます」、
  その後は赤で「操作中」。合図ファイルができたら緑で「終了」を 1.5 秒出して閉じる。
フォーカスを奪わない（WS_EX_NOACTIVATE）・クリックを素通しする（WS_EX_TRANSPARENT）。
"""
import ctypes
import sys
import time
import tkinter as tk
from pathlib import Path

text, countdown, done_flag = sys.argv[1], int(sys.argv[2]), Path(sys.argv[3])

root = tk.Tk()
root.overrideredirect(True)
root.attributes("-topmost", True)
root.attributes("-alpha", 0.9)
width = min(1400, root.winfo_screenwidth() - 40)
root.geometry(f"{width}x48+{(root.winfo_screenwidth() - width) // 2}+8")
label = tk.Label(root, font=("Yu Gothic UI", 13, "bold"), fg="black", anchor="center",
                 wraplength=width - 20)
label.pack(fill="both", expand=True)

# フォーカスを奪わず、クリックも下の窓へ通す
root.update_idletasks()
hwnd = ctypes.windll.user32.GetParent(root.winfo_id())
GWL_EXSTYLE, WS_EX_NOACTIVATE, WS_EX_TRANSPARENT, WS_EX_LAYERED, WS_EX_TOOLWINDOW = -20, 0x08000000, 0x20, 0x80000, 0x80
style = ctypes.windll.user32.GetWindowLongW(hwnd, GWL_EXSTYLE)
ctypes.windll.user32.SetWindowLongW(hwnd, GWL_EXSTYLE,
                                    style | WS_EX_NOACTIVATE | WS_EX_TRANSPARENT | WS_EX_LAYERED | WS_EX_TOOLWINDOW)

start = time.time()
finished_at = None


def tick():
    global finished_at
    elapsed = time.time() - start
    if finished_at is None and done_flag.exists():
        finished_at = time.time()
    if finished_at is not None:
        label.config(text=f"✔ Claude の操作が終わりました：{text}", bg="#7CD992")
        if time.time() - finished_at > 1.5:
            root.destroy()
            return
    elif elapsed < countdown:
        label.config(text=f"⚠ あと {countdown - int(elapsed)} 秒で Claude が操作を始めます：{text}", bg="#FFD84D")
    else:
        label.config(text=f"● Claude が操作中です（マウス・キーに触らないでください）：{text}", bg="#FF6B6B")
    if elapsed > 3600:            # 念のため 1 時間で閉じる
        root.destroy()
        return
    root.after(200, tick)


tick()
root.mainloop()
