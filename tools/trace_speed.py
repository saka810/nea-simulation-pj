"""共有追跡の 3 つの実装（従来・Numba・C++）を、実案件のモデルで照合して速さを測る。

プロジェクトは読むだけで、何も書き換えない。C++ の DLL が無ければ C++ は飛ばす。

    .venv\\Scripts\\python.exe tools\\trace_speed.py "C:\\...\\プロジェクト" [速さを測る本数] [照合する本数]

出すもの:
  1. 照合   … 各音源で全方位から抜いた音線を 3 つの実装で追い、反射面の並び・音線番号・
              打ち切り本数・距離・球内距離・入射方向が従来と同じかを見る
  2. 速さ   … 追跡だけ（Python のリストに直す手間を除く）を Numba と C++ で交互に測る
  3. 伸び方 … Numba のスレッド数を変えたときの速さ（コアを有効に使えているか）
"""
import os
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "geosim"))

import numpy as np

import loop_reflectionmesh as lr
import mesh_method as mm
import numba_trace as nt
import project as pj
import run_project as rp
import sound_ray as sr

CHUNK = 5000


def main():
    p = pj.Project.load(sys.argv[1])
    n_speed = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
    n_check = int(sys.argv[3]) if len(sys.argv) > 3 else 1000
    model = rp._model_for(p)
    rec = np.ascontiguousarray(rp._receivers(p), dtype=float)
    sources = [np.ascontiguousarray(s, dtype=float) for s in rp._sources(p, model)]
    mesh = rp._tracing_mesh(p, model)
    faces = mm.collision_arrays(mesh, p.two_sided)
    air = rp.Atmosphere(temperature=p.temperature, humidity=p.humidity, pressure=p.pressure)
    length = air.sound_velocity * p.max_time
    every = sr.soundray_generator(max(p.rays, n_speed))
    print(f"パッチ {faces.count} 枚 / 受音点 {len(rec)} 点 / 音源 {len(sources)} 点 / "
          f"半径 {p.radius} m / {p.max_time} 秒 / 上限 {p.nref} 回 / 論理コア {os.cpu_count()}")

    implementations = [("従来", lr.loop), ("Numba", nt.loop)]
    library = None
    try:
        import cpp_trace as cpp
        library = cpp._library()
        implementations.append(("C++", cpp.loop))
    except (RuntimeError, ImportError) as error:
        print(f"C++ 版は飛ばします: {error}")

    def pick(count):
        return np.ascontiguousarray(every[np.linspace(0, len(every) - 1, count, dtype=int)])

    started = time.perf_counter()
    nt.timed_sample(sources[0], rec, every[:8], p.nref, mesh, faces, p.radius, length)
    print(f"Numba の変換（初回）または読み込み {time.perf_counter() - started:.1f} 秒")

    print(f"\n【1. 照合】各音源 {n_check:,} 本")
    dirs = pick(n_check)
    for s, source in enumerate(sources, 1):
        results = {}
        for name, fn in implementations:
            stats = {}
            started = time.perf_counter()
            paths, hits = fn(source, rec, dirs, p.nref, mesh, p.radius, max_length=length,
                             stats=stats, receive_hits=True, two_sided=p.two_sided)
            results[name] = (paths, hits, stats, time.perf_counter() - started)
        base_paths, base_hits, base_stats, seconds = results["従来"]
        print(f" 音源{s}: 従来 {seconds:.1f} 秒（{n_check / seconds:,.0f} 本/秒）/ "
              f"受音 {sum(map(len, base_paths)):,} 件 / 打ち切り {base_stats}")
        for name, _ in implementations[1:]:
            paths, hits, stats, seconds = results[name]
            same = (paths == base_paths and stats == base_stats
                    and all(np.array_equal(getattr(h, key), getattr(b, key))
                            for h, b in zip(hits, base_hits)
                            for key in ("ray_id", "distance", "chord", "direction")))
            print(f"   {name:5s} {seconds:6.2f} 秒  従来と{'すべて一致' if same else '★相違あり'}")

    scene = nt._scene(mesh, faces)
    source = sources[0]

    def numba_only(part, workers):
        def chunk(start):
            block = part[start:start + CHUNK]
            buf = np.empty((max(256, len(block) * 4), 9))
            walls = np.empty(len(buf) * 64, dtype=np.int32)
            n = nt._trace_rays(*scene, bool(faces.two_sided), block, source, rec, int(p.nref),
                               float(p.radius), float(length), buf, walls, np.zeros(4, dtype=np.int64))
            assert n >= 0
            return n
        with ThreadPoolExecutor(workers) as executor:
            return sum(executor.map(chunk, range(0, len(part), CHUNK)))

    def cpp_only(part, workers):
        patches, edges = cpp._geometry(mesh, faces)

        def chunk(start):
            block = part[start:start + CHUNK]
            buf = np.empty((max(256, len(block) * 4), 9))
            walls = np.empty(len(buf) * 64, dtype=np.int32)
            counts = np.zeros(3, dtype=np.int32)
            n = library(len(patches), patches.ctypes.data, edges.ctypes.data, faces.two_sided,
                        len(block), block.ctypes.data, source.ctypes.data, len(rec), rec.ctypes.data,
                        p.nref, p.radius, length, buf.ctypes.data, len(buf), walls.ctypes.data,
                        len(walls), counts.ctypes.data)
            assert n >= 0
            return n
        with ThreadPoolExecutor(workers) as executor:
            return sum(executor.map(chunk, range(0, len(part), CHUNK)))

    def best(fn, part, workers, repeat=2):
        seconds = []
        for _ in range(repeat):
            started = time.perf_counter()
            fn(part, workers)
            seconds.append(time.perf_counter() - started)
        return len(part) / min(seconds)

    half = max(1, (os.cpu_count() or 2) // 2)
    if library is not None:
        print(f"\n【2. 速さ】追跡だけ・音源 1（本/秒）")
        for workers, count in ((1, n_speed // 10), (half, n_speed)):
            part = pick(count)
            rates = {name: best(fn, part, workers) for name, fn in (("C++", cpp_only), ("Numba", numba_only))}
            print(f" {workers:2d} スレッド {count:>9,} 本  C++ {rates['C++']:>8,.0f} / Numba {rates['Numba']:>8,.0f}  "
                  f"→ Numba は C++ の {rates['C++'] / rates['Numba']:.2f} 倍の時間")

    print(f"\n【3. 伸び方】Numba・追跡だけ・音源 1")
    base = None
    for workers in sorted({1, 2, max(2, half // 2), half, os.cpu_count() or half}):
        rate = best(numba_only, pick(n_speed if workers > 2 else n_speed // 10 * workers), workers)
        base = base or rate
        print(f" {workers:2d} スレッド  {rate:>8,.0f} 本/秒  1 スレッドの {rate / base:5.2f} 倍"
              f"（スレッドあたりの効率 {rate / base / workers:4.0%}）")


if __name__ == "__main__":
    main()
