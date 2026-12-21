"""EXE にまとめた状態で Numba の追跡が動くかを確かめる（PyInstaller 用の小さな入口）。

EXE の中で、箱のモデルを従来の追跡と Numba の追跡の両方で追い、結果が同じかを表示する。
終了コードは 0＝一致、1＝相違、2＝Numba を使えなかった（従来の追跡に戻った）。

作り方と動かし方（リポジトリ直下で。出力先は好きな作業フォルダでよい）:
    .venv\\Scripts\\python.exe -m PyInstaller --noconfirm --onedir --console --name numba_exe_check ^
        --paths geosim --distpath <作業フォルダ>\\dist --workpath <作業フォルダ>\\build ^
        --specpath <作業フォルダ> tools\\numba_exe_check.py
    <作業フォルダ>\\dist\\numba_exe_check\\numba_exe_check.exe test.dxf
"""
import os
import sys
import time

if not getattr(sys, "frozen", False):       # 素の Python で試すとき用
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "geosim"))

import numpy as np


def main():
    print(f"EXE の中か: {bool(getattr(sys, 'frozen', False))} / Python {sys.version.split()[0]} / numpy {np.__version__}")
    started = time.perf_counter()
    import numba_trace as nt
    print(f"numba_trace の読み込み {time.perf_counter() - started:.2f} 秒 / Numba を使えるか: {nt.available()}")
    if not nt.available(verbose=False):
        return 2
    import numba
    from numba import config
    print(f"numba {numba.__version__} / 変換結果の保存先の指定 NUMBA_CACHE_DIR = {config.CACHE_DIR or '（なし）'}")

    import loop_reflectionmesh as lr
    import read_dxffile as rd
    import sound_ray as sr

    mesh = rd.read_model(sys.argv[1], verbose=False).mesh
    source = np.array([0.45, 1.02, 0.48])
    receivers = np.array([[1., 1., .5], [.6, 2.5, .25], [.25, .75, .3]])
    dirs = np.vstack((np.eye(3), -np.eye(3), sr.soundray_generator(3000)))

    def run(fn, workers):
        stats = {}
        started = time.perf_counter()
        paths, hits = fn(source, receivers, dirs, 30, mesh, .23, max_length=16., stats=stats,
                         workers=workers, receive_hits=True)
        return paths, hits, stats, time.perf_counter() - started

    base_paths, base_hits, base_stats, base_seconds = run(lr.loop, 1)
    paths, hits, stats, first = run(nt.loop, 4)
    _, _, _, second = run(nt.loop, 4)
    same = (paths == base_paths and stats == base_stats
            and all(np.array_equal(getattr(h, key), getattr(b, key))
                    for h, b in zip(hits, base_hits) for key in ("ray_id", "distance", "chord", "direction")))
    print(f"従来 {base_seconds:.2f} 秒 / Numba 1 回目 {first:.2f} 秒（変換または読み込みを含む）/ 2 回目 {second:.3f} 秒")
    print(f"受音 {sum(map(len, base_paths)):,} 件 / 打ち切り {base_stats}")
    print("結果: 従来とすべて一致" if same else "結果: ★相違あり")
    return 0 if same else 1


if __name__ == "__main__":
    sys.exit(main())
