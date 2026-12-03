# -*- mode: python ; coding: utf-8 -*-
"""吸音楔計算（geosim/wedge_gui.py）の PyInstaller 設定。音響管分析の tube_analyzer.spec と同じ作り。

直接は使わず tools/build_wedge_exe.py から呼ぶ（説明書・見本・はじめに.txt の同梱と OneDrive への配置もそちら）。
"""

from pathlib import Path
import re

import PySide6

ROOT = Path(SPECPATH).parent
GEOSIM = ROOT / "geosim"
# 版は wedge_gui.APP_VERSION（窓の表題と同じ値）から。1.0 → 1_0
APP_VERSION = re.search(r'^APP_VERSION = "([^"]+)"', (GEOSIM / "wedge_gui.py").read_text(encoding="utf-8"),
                        re.M).group(1)

a = Analysis(
    [str(GEOSIM / "wedge_entry.py")],  # 起動画面を先に出す軽い入口（wedge_gui は中で読む）
    # geosim はベア名インポート（from mesh import Mesh）なので、探す場所に足す
    pathex=[str(GEOSIM)],
    binaries=[],
    # 窓・タスクバーのアイコン（wedge_entry.app_icon() が _internal から読む。起動画面にも描く）
    datas=[(str(GEOSIM / "wedge_icon.ico"), ".")],
    hiddenimports=[
        "openpyxl",
        "matplotlib.backends.backend_agg",
        "matplotlib.backends.backend_pdf",
        "matplotlib.backends.backend_qtagg",
    ],
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    # 吸音楔は 3D 表示（PyVista・VTK）と scipy を使わない。入ると EXE が数百 MB 増える
    # （wedge_absorber.use_japanese_font() を足して plots → view_model_gui の読み込みを切った。2026-12-03）
    excludes=["pyvista", "vtk", "vtkmodules", "scipy", "pandas", "IPython", "notebook", "tkinter",
              "PySide6.QtWebEngineCore", "PySide6.QtWebEngineWidgets", "PySide6.Qt3DCore"],
    noarchive=False,
)

# PyInstaller が Python 本体側の古い VC++ ランタイムを入れると、PySide6 の import が
# 「DLL load failed」で落ちることがある（音響管分析・DA 分析で起きた）。Qt と同じ一式にそろえる
PYSIDE_DIR = Path(PySide6.__file__).resolve().parent
VC_RUNTIME_NAMES = ("concrt140.dll", "msvcp140.dll", "msvcp140_1.dll", "msvcp140_2.dll",
                    "msvcp140_codecvt_ids.dll", "vcruntime140.dll", "vcruntime140_1.dll")
vc_names = {name.lower() for name in VC_RUNTIME_NAMES}
a.binaries = [entry for entry in a.binaries if Path(entry[0]).name.lower() not in vc_names]
for name in VC_RUNTIME_NAMES:
    source = PYSIDE_DIR / name
    if source.is_file():
        a.binaries.append((name, str(source), "BINARY"))
# PATH 上の別版の ICU を拾うと起動時にプロシージャ不一致になる（DA 分析と同じ）
a.binaries = [entry for entry in a.binaries
              if Path(entry[0]).name.lower() not in {"icuuc.dll", "icudt78.dll"}]

pyz = PYZ(a.pure, a.zipped_data)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="WedgeAbsorber",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    console=False,
    disable_windowed_traceback=False,
    icon=str(GEOSIM / "wedge_icon.ico"),  # EXE ファイル自体のアイコン
)

coll = COLLECT(
    exe,
    a.binaries,
    a.zipfiles,
    a.datas,
    strip=False,
    upx=False,
    name="吸音楔計算_v" + APP_VERSION.replace(".", "_"),
)
