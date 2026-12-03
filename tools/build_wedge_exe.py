"""吸音楔計算を EXE にして、説明書・見本・はじめに.txt を同梱する。--deploy で OneDrive にも置く。

リポジトリ直下で
    .venv\\Scripts\\python tools\\build_wedge_exe.py            # dist\\吸音楔計算_v<版> を作る
    .venv\\Scripts\\python tools\\build_wedge_exe.py --deploy   # ＋ OneDrive の 00_Python\\EXE\\02_計算・選定 に写す

★OneDrive は E ドライブに移っている（2026-12-03 ユーザー）。場所は環境変数 OneDriveCommercial／OneDrive から取り、
  決め打ちしない。同じ版のフォルダがすでにあるときは上書きせずに止める（人が置いた物を消さない）。
"""

import argparse
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "geosim"))

DEPLOY_SUBDIR = Path("00_Python") / "EXE" / "02_計算・選定"


def app_version():
    text = (ROOT / "geosim" / "wedge_gui.py").read_text(encoding="utf-8")
    return re.search(r'^APP_VERSION = "([^"]+)"', text, re.M).group(1)


def write_sample(path):
    """見本.json（取説の画面写真と同じ 2 条件）。"""
    import wedge_project as model
    conditions = [
        model.Condition(name="標準楔", cut_length="20", air_length="30"),
        model.Condition(name="熱緩和・先端幅指定", series=1, flow_resistance="5000",
                        thermal=model.RELAXATION, ry_ratio="1.2", taper_length="240",
                        tip_mode=model.CUT_WIDTH, cut_width="45", air_length="30"),
    ]
    project = model.Project(conditions, model.FrequencySettings(f_min="50", f_max="1000"))
    project.doc.project_name = "見本"
    model.save_project(path, project)


def build():
    version = app_version()
    name = "吸音楔計算_v" + version.replace(".", "_")
    dist = ROOT / "dist"
    subprocess.run([sys.executable, "-m", "PyInstaller", str(ROOT / "tools" / "wedge_gui.spec"),
                    "--noconfirm", "--distpath", str(dist), "--workpath", str(ROOT / "build" / "wedge")],
                   check=True, cwd=ROOT)
    folder = dist / name
    for text in ("はじめに.txt", "変更点.txt"):
        body = (ROOT / "tools" / "wedge_exe" / text).read_text(encoding="utf-8").replace("{VERSION}", version)
        # メモ帳で開く人が多いので BOM 付き UTF-8・CRLF にする
        (folder / text).write_text(body, encoding="utf-8-sig", newline="\r\n")
    manual = ROOT / "docs" / "pdf" / "吸音楔計算_取説.pdf"
    if not manual.exists():
        raise SystemExit(f"説明書の PDF がありません。先に docs\\build_pdf.py で作ってください：{manual}")
    shutil.copy2(manual, folder / manual.name)
    write_sample(folder / "見本.json")
    self_test(folder)
    print(f"[EXE] {folder}")
    return folder


def self_test(folder):
    """できた EXE で計算と全形式の出力を試す（wedge_gui.self_test）。抜けたモジュールはここで見つかる。"""
    expected = {"self_test.pdf", "self_test_01.png", "self_test_02.png", "self_test_03.png",
                "self_test.xlsx", "self_test.csv", "self_test.json",
                "self_test_room.pdf", "self_test_逆二乗.xlsx", "self_test_逆二乗.csv"}
    with tempfile.TemporaryDirectory() as out:
        env = dict(os.environ, WEDGE_SELF_TEST=out)
        result = subprocess.run([str(folder / "WedgeAbsorber.exe")], env=env, timeout=300)
        made = {path.name for path in Path(out).iterdir()}
        if result.returncode != 0 or not expected <= made:
            raise SystemExit(f"EXE の自己点検に失敗しました（終了コード {result.returncode}、"
                             f"足りないファイル {sorted(expected - made)}）")
    print("[EXE] 自己点検 OK（楔と逆二乗の計算・PDF・PNG・Excel・CSV・保存）")


def onedrive_root():
    for key in ("OneDriveCommercial", "OneDrive"):
        value = os.environ.get(key)
        if value and Path(value).is_dir():
            return Path(value)
    raise SystemExit("OneDrive のフォルダが見つかりません（環境変数 OneDriveCommercial／OneDrive）")


def deploy(folder):
    target_dir = onedrive_root() / DEPLOY_SUBDIR
    if not target_dir.is_dir():
        raise SystemExit(f"配置先がありません：{target_dir}")
    target = target_dir / folder.name
    if target.exists():
        raise SystemExit(f"同じ版のフォルダがすでにあります（上書きしません）：{target}\n"
                         "版を上げる（wedge_gui.APP_VERSION）か、古い方を手で片付けてください。")
    shutil.copytree(folder, target)
    print(f"[OneDrive] {target}")


def main():
    parser = argparse.ArgumentParser(description="吸音楔計算の EXE を作ります。")
    parser.add_argument("--deploy", action="store_true", help="OneDrive の 00_Python\\EXE\\02_計算・選定 にも写す")
    args = parser.parse_args()
    folder = build()
    if args.deploy:
        deploy(folder)


if __name__ == "__main__":
    main()
