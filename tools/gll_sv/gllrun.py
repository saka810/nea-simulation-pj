"""GLLViewer の操作：GLL を開く → 構成（xglc）を開く → バルーン計算 → ポーラーの表を帯域ごとに取る。

どの関数も、呼ぶ側で `w32.operating(...)` の帯に囲んで使う（画面を動かすため）。
"""
import re
import time
from pathlib import Path

from pywinauto import keyboard
from pywinauto.controls.win32_controls import ButtonWrapper, ComboBoxWrapper, EditWrapper

import w32

BANDS = [63, 125, 250, 500, 1000, 2000, 4000, 8000]
# 計算設定の画面（Calculation Parameters）の分解能の並び。1 = Intermediate (5°)
RESOLUTION_5DEG = 1
INPUT_SIGNALS = ("AES2 Broadband (Pink Noise)", "AES2 Band-Pass (Pink Noise)", "IEC 60268-1 (Program)",
                 "EIA-426B (Music)", "IEC 60268-16:2020 (Speech)", "Custom")


def dismiss_messages():
    """「書き出せません」などの小さな通知（#32770）が出ていれば閉じる。"""
    for w in w32.app().windows():
        if w.class_name() == "#32770" and w.is_visible() and w.window_text() == "":
            w.set_focus(); keyboard.send_keys("{ENTER}"); time.sleep(0.5)


def close_calculation_dialog():
    """計算設定の画面が開いたままなら Cancel で閉じる。"""
    try:
        d = w32.app().window(title="Calculation Parameters")
        if d.exists(timeout=1):
            d.child_window(title="&Cancel").click_input(); time.sleep(1)
    except Exception:
        pass


def restart_with(path, timeout=90):
    """GLLViewer を閉じて起動し直し、起動時に出る「Open GLL File」の画面で GLL を開く。

    GLLViewer は 32 ビット版で、長く使うと GLL を開くときに OutOfMemoryException の通知が出て止まる
    （2026-12-09。そのあと全構成が連鎖して失敗した）。構成ごとに起動し直してメモリを空にする。
    """
    import subprocess
    subprocess.run(["taskkill", "/IM", Path(w32.EXE).name, "/F"], capture_output=True)
    time.sleep(3)
    subprocess.Popen([w32.EXE])
    started = time.time()
    while True:
        try:
            w32.app().window(title="Open GLL File", class_name="#32770").wait("exists visible", timeout=5)
            break
        except Exception:
            if time.time() - started > timeout:
                raise RuntimeError("GLLViewer を起動し直しましたが「Open GLL File」の画面が出ません")
    w32.file_dialog("Open GLL File", str(path), wait=6)
    w32.main_window().wait("exists visible", timeout=60)
    dismiss_messages()
    w32.main_window().maximize()  # 小さい画面（リモートを返した後の 1024×768）で窓がはみ出さないように
    time.sleep(1)


def open_gll(path):
    """新しい GLL を開く（File → Open GLL）。"""
    w32.main_window().set_focus()
    w32.menu("File", wait=0.8)
    keyboard.send_keys("{DOWN}{ENTER}")
    time.sleep(2)
    w32.file_dialog("Open GLL File", str(path), wait=6)


def open_configuration(path):
    """構成を開く（File → Open Configuration）。"""
    w32.main_window().set_focus()
    w32.menu("File", wait=0.8)
    keyboard.send_keys("{DOWN 2}{ENTER}")
    time.sleep(2)
    w32.file_dialog("Open GLL Configuration File", str(path), wait=4)


def calculate(distance=None, input_signal=None, resolution=RESOLUTION_5DEG, timeout=900):
    """Calculate → Balloon。分解能・距離 [m]・入力信号を設定し、空気吸収を外して計算する。

    distance / input_signal が None なら画面の値のまま（既定は距離 100 m）。
    戻り値は (画面の距離欄の値, 計算にかかった秒)。
    """
    w32.menu("Calculate->Balloon", wait=2)
    d = w32.app().window(title="Calculation Parameters")
    d.wait("exists visible", timeout=20)
    combos = sorted((c for c in d.descendants() if "COMBOBOX" in c.class_name()),
                    key=lambda c: c.rectangle().top)
    ComboBoxWrapper(combos[0].handle).select(resolution)           # 上が分解能
    dist = combos[1]                                                # 下が距離（入力できる選択欄）
    if distance is not None:
        edit = [c for c in dist.children() if "EDIT" in c.class_name()]
        if edit:
            EditWrapper(edit[0].handle).set_edit_text(str(distance))
        else:
            dist.click_input(); keyboard.send_keys("^a" + str(distance))
    if input_signal is not None:
        d.child_window(title=input_signal).click_input()
    air = ButtonWrapper(d.child_window(title="Enable Air Attenuation").handle)
    if air.get_check_state():                                       # 空気吸収は geosim 側で掛ける
        air.click_input()
    shown = dist.window_text()
    d.child_window(title="&OK").click_input()
    start = time.time(); time.sleep(3)
    main = w32.main_window()
    while time.time() - start < timeout:      # 計算中の進捗画面が消え、主画面が操作できるまで待つ
        others = [w for w in w32.app().windows() if w.is_visible() and w.handle != main.handle]
        if not others and main.is_enabled():
            break
        time.sleep(1)
    time.sleep(2)
    return shown, round(time.time() - start)


def _frequency_combo():
    """Frequency: の右の選択欄（中身が「〇〇 Hz」の COMBOBOX）。"""
    for c in w32.main_window().descendants():
        if "COMBOBOX" in c.class_name() and re.fullmatch(r"[\d.]+ Hz", c.window_text()):
            return c.handle
    raise RuntimeError("周波数の選択欄が見つかりません")


def polar_tables(bands=BANDS):
    """ポーラーを 1/1 オクターブで表示し、帯域ごとに表を返す {帯域: (生の文字, [(角度, 水平, 垂直)])}。"""
    main = w32.main_window(); main.set_focus()
    keyboard.send_keys("^+p"); time.sleep(3)                        # Graphs → Polars
    bw = ComboBoxWrapper(w32.find("COMBOBOX", "1/"))
    if bw.selected_text() != "1/1 Octave":
        bw.select("1/1 Octave"); time.sleep(2)
    tables = {}
    for band in bands:
        ComboBoxWrapper(_frequency_combo()).select(f"{band} Hz"); time.sleep(1.5)
        text = w32.send_table_to_clipboard()
        tables[band] = (text, parse(text))
    return tables


def sensitivity_table():
    """Graphs → Sensitivity の表（周波数, 2.83 V・1 m の音圧）の生の文字。"""
    keyboard.send_keys("^+s"); time.sleep(3)
    text = w32.send_table_to_clipboard()
    dismiss_messages()
    return text


def parse(text):
    rows = []
    for line in text.splitlines():
        parts = line.strip().split("\t")
        if len(parts) == 3 and re.fullmatch(r"-?[\d.]+", parts[0]):
            rows.append(tuple(float(p) for p in parts))
    return rows


def tilted_copy(src, angle, folder):
    """構成ファイルの最上位の "Angle" だけを書き換えた写しを作る（元のファイルは触らない）。
    ※試した結果、Angle を変えてもポーラーの表は変わらなかった（README 参照）。"""
    text = Path(src).read_text(encoding="latin-1")
    new, n = re.subn(r'^(    "Angle", )[-\d.]+', lambda m: f"{m.group(1)}{angle:.2f}", text, count=1, flags=re.M)
    if n != 1:
        raise ValueError(f"{src}: 最上位の Angle が見つかりません")
    out = Path(folder) / f"{Path(src).stem}_tilt{angle:+05.1f}.xglc"
    out.write_text(new, encoding="latin-1")
    return out
