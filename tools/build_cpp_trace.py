"""任意の C++ 共有追跡ライブラリをビルドする。DLL は Git 管理外。"""
import argparse
from pathlib import Path
import subprocess
import sys


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default="g++", help="C++17 対応の g++")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    build = root / "build"
    build.mkdir(exist_ok=True)
    windows = sys.platform == "win32"
    target = build / ("geosim_trace.dll" if windows else "geosim_trace.so")
    # 高次反射で経路が変わるため fast-math と積和融合は使わない。
    subprocess.run([args.compiler, "-std=c++17", "-O3", "-ffp-contract=off", "-Wall",
                    "-Wextra", "-shared", "-static" if windows else "-fPIC",
                    str(root / "geosim" / "path.cpp"), "-o", str(target)], check=True)
    print("ビルド完了", target)


if __name__ == "__main__":
    main()
