"""共有追跡用の任意の C++ 実装。後段は loop_reflectionmesh.loop と共通。"""
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys

import numpy as np

RAY_CHUNK = 20000


def _library():
    name = "geosim_trace.dll" if sys.platform == "win32" else "geosim_trace.so"
    # PyInstaller では binaries の配置先を "." にする。作業フォルダからは探さない。
    folder = Path(getattr(sys, "_MEIPASS", Path(__file__).resolve().parent.parent / "build"))
    lib = folder / name
    try:
        fn = ct.CDLL(str(lib)).trace_v1
    except (OSError, AttributeError) as error:
        raise RuntimeError(f"{lib} を読み込めません。tools/build_cpp_trace.py で"
                           f"ビルドし直してください（{error}）") from error
    ptr, integer, real = ct.c_void_p, ct.c_int, ct.c_double
    fn.argtypes = [integer, ptr, ptr, integer, integer, ptr, ptr, integer, ptr, integer,
                   real, real, ptr, integer, ptr, integer, ptr]
    fn.restype = integer
    return fn


def _geometry(mesh, faces):
    # パッチ内の全三角形を含む境界箱。代表面番号は探索順に依存させない。
    vertices = np.asarray([m.vertexes for m in mesh], dtype=float)
    low = np.full((faces.count, 3), np.inf)
    high = -low
    np.minimum.at(low, faces.patch_of_face, vertices.min(axis=1))
    np.maximum.at(high, faces.patch_of_face, vertices.max(axis=1))
    patches = np.column_stack((faces.origin, faces.patch_normal, faces.u, faces.v, low, high,
                               faces.d, faces.edge_start[:-1], faces.edge_count, faces.face_of_patch))
    edges = np.column_stack((faces.ex0, faces.ey0, faces.ex1, faces.ey1))
    return np.ascontiguousarray(patches, dtype=np.float64), np.ascontiguousarray(edges, dtype=np.float64)


def loop(soundsource_point, receiver_point, soundray_list, nref, mesh, sphere_radius,
         recorder=None, ray_chunk=RAY_CHUNK, two_sided=False, progress=None,
         max_length=None, stats=None, workers=1, pool=None, *, receive_hits=False,
         arrival_directions=True):
    """1 音源 × 複数受音点。受音点別、塊別、反射次数別、音線番号順に返す。"""
    import loop_reflectionmesh as lr
    import mesh_method as mm

    source = np.ascontiguousarray(soundsource_point, dtype=np.float64)
    rec = np.ascontiguousarray(receiver_point, dtype=np.float64)
    rays = np.asarray(soundray_list, dtype=np.float64)
    if (source.shape != (3,) or rec.ndim != 2 or rec.shape[1] != 3 or not len(rec)
            or rays.ndim != 2 or rays.shape[1] != 3 or not len(rays) or not 0 <= nref < 2**31
            or not 0 < sphere_radius < np.inf or ray_chunk <= 0):
        raise ValueError("C++ 共有追跡の音源・受音点・音線または追跡設定が不正です")
    lengths = np.linalg.norm(rays, axis=1)
    if (not np.all(np.isfinite(source)) or not np.all(np.isfinite(rec))
            or not np.all(np.isfinite(lengths) & (lengths > 0))):
        raise ValueError("座標または音線の方向が不正です")
    if not mesh:
        raise ValueError("C++ 共有追跡には反射面が必要です")
    faces = pool.faces if pool is not None else mm.collision_arrays(mesh, two_sided=two_sided)
    if faces.face_count != len(mesh) or faces.two_sided != two_sided:
        raise ValueError("共有した交差判定と面数または両面判定の設定が異なります")
    patches, edges = _geometry(mesh, faces)
    trace = _library()
    paths = [[] for _ in rec]
    rows = [[] for _ in rec]
    workers = max(1, int(workers))
    print(f"[C++] 共有追跡 {len(rays):,} 本、{len(rec)} 点、{workers} スレッド")

    def chunk(start, stop):
        directions = np.ascontiguousarray(rays[start:stop] / lengths[start:stop, None])
        capacity = max(256, len(directions) * 2)
        # 受音件数、反射面の延べ数を別々に見積もる。容量不足時はこの束だけ再試行。
        wall_capacity = capacity * min(64, max(1, nref))
        while max(capacity, wall_capacity) < 2**31:
            buf = np.empty((capacity, 9), dtype=np.float64)
            walls = np.empty(wall_capacity, dtype=np.int32)
            counts = np.zeros(3, dtype=np.int32)
            n = trace(len(patches), patches.ctypes.data, edges.ctypes.data, faces.two_sided,
                      len(directions), directions.ctypes.data, source.ctypes.data, len(rec),
                      rec.ctypes.data, nref, sphere_radius, np.inf if max_length is None else max_length,
                      buf.ctypes.data, capacity, walls.ctypes.data, len(walls), counts.ctypes.data)
            if n == -1:
                capacity *= 2
                wall_capacity *= 2
                continue
            if n < 0 or counts.sum() != stop - start:
                raise RuntimeError("C++ 追跡の終了本数が一致しません")
            buf[:n, 0] += start
            return buf[:n], walls, counts
        raise OverflowError("受音履歴が大きすぎます。ray_chunk を小さくしてください")

    # 完了順に依存させず、保持するバッファ数をスレッド数に制限する。
    with ThreadPoolExecutor(workers) as executor:
        for base in range(0, len(rays), workers * ray_chunk):
            end = min(base + workers * ray_chunk, len(rays))
            jobs = [executor.submit(chunk, start, min(start + ray_chunk, end))
                    for start in range(base, end, ray_chunk)]
            for future in jobs:
                data, walls, counts = future.result()
                if stats is not None:
                    for key, number in zip(("length", "nref", "escaped"), counts):
                        stats[key] = stats.get(key, 0) + int(number)
                order = np.lexsort((data[:, 0], data[:, 2], data[:, 1]))
                for j in range(len(rec)):
                    block = data[order[data[order, 1] == j]]
                    if len(block):
                        paths[j].extend(walls[pos:pos+k].tolist()
                                        for k, pos in block[:, 2:4].astype(np.int64).tolist())
                        if receive_hits:
                            rows[j].append(block[:, [4, 5, 0, 6, 7, 8]].copy())
            if progress:
                progress(end / len(rays))

    # 表示用に間引いた軌跡だけは従来の記録処理で生成。受音履歴・集計には混ぜない。
    if recorder is not None:
        ids = np.flatnonzero(recorder.recording_mask(np.arange(len(rays))))
        for start in range(0, len(ids), 512):
            selected = ids[start:start+512]
            lr._trace_chunk(np.broadcast_to(source, (len(selected), 3)), rec, rays[selected],
                            selected, np.zeros(len(selected), dtype=int), nref, mesh, faces,
                            sphere_radius, [[[] for _ in rec]], recorder, max_length=max_length)
    if not receive_hits:
        return paths
    hits = []
    for blocks in rows:
        x = np.concatenate(blocks) if blocks else np.empty((0, 6))
        hits.append(lr.ReceiveHits(x[:, 0], x[:, 1], x[:, 2], x[:, 3:] if arrival_directions else None))
    return paths, hits
