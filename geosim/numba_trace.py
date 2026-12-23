"""共有追跡の Numba 実装（2026-12-21）。後段は loop_reflectionmesh.loop と共通。

`loop_reflectionmesh.loop`（元コード 545〜717 行）と**同じ結果を速く出す**ための別実装。
Python の書き方のまま Numba で機械語にするので、C++ 版（`cpp_trace.py`・`path.cpp`）と違って
コンパイラも DLL も要らない（2026-12-21 ユーザー判断「Python をベースに Numba で高速化」）。

速い理由は 2 つ:
  1. **当たる候補を先に絞る**。同一平面パッチを軸平行の箱でまとめた木（BVH）を作り、
     音線が通らない枝と、いまの最寄りより遠い枝を調べない。
     従来は音線 1 本ごとに全パッチを調べていた（`mesh_method.PatchArrays.nearest_hit`）。
  2. **音線 1 本ずつのループを機械語で回す**。GIL を放すのでスレッドで並列に回せる。

散乱なしの結果を従来と**ビット単位で揃える**ための約束（変えるときは試験 [96] で照合する）:
  - 交差判定の入れ物は従来と同じ `mesh_method.collision_arrays`（同一平面パッチ）。
    履歴に書くのは `face_of_patch` の代表面番号（`nearest_hit` の戻り値と同じ番号）
  - 同じ距離で当たったら**元のパッチ番号が若いほう**を採る（箱の木で並べ替えても変えない）
  - 積和の順序は numpy の einsum／norm に合わせて固定（`(x·x + z·z) + y·y` など）。
    fastmath は使わない（高次反射で経路が変わるため）
  - 受音判定 → 打ち切り → 壁 ID 追記 → 反射、の順（元コードのまま）。受音しても止めない
  - 戻す順は塊別・反射次数別・音線番号順（従来の束ごとの処理と同じ並び）

参照実装は `loop_reflectionmesh.loop`（消さない）。Numba が入っていない環境では
`available()` が理由を告げ、呼び出し側（`run_project._shared_trace_backend`）が従来の追跡を使う。
"""
from concurrent.futures import ThreadPoolExecutor
from time import perf_counter

import numpy as np

try:
    from numba import njit
    _IMPORT_ERROR = None
except Exception as error:       # 入っていない・版が合わない。理由は available() が告げる
    _IMPORT_ERROR = error

    def njit(*_args, **_kwargs):
        return lambda function: function

_CACHE_ERROR = None      # 変換結果を保存できなかった理由（保存できていれば None）


def _compiled(function):
    """Numba で機械語にする。変換結果は保存して次回の起動を速くする（`cache=True`）。

    保存先は、ふだんはソースの隣の `__pycache__`、EXE にまとめたときは
    `%LOCALAPPDATA%\\numba\\Cache`（2026-12-21 に PyInstaller の onedir で確認）。
    ★どこにも書けない環境では Numba が変換の時点で例外を出すので、保存をあきらめて
      毎回変換する（数秒）。追跡そのものは止めない。理由は `loop` が 1 回告げる。
    """
    global _CACHE_ERROR
    try:
        return njit(nogil=True, cache=True, error_model="numpy")(function)
    except Exception as error:
        _CACHE_ERROR = error
        return njit(nogil=True, error_model="numpy")(function)

RAY_CHUNK = 20000        # 一度に追跡する本数。`loop_reflectionmesh.loop` の既定と同じ
_told = False


def available(verbose=True):
    """Numba が使えるか。使えないときは理由を 1 回だけ告げる（黙って遅くしない）。"""
    global _told
    if _IMPORT_ERROR is None:
        return True
    if verbose and not _told:
        _told = True
        print(f"[追跡] Numba を読み込めないので従来の追跡を使います（結果は同じで、時間がかかります）。"
              f"`pip install -r requirements.txt` で入ります: "
              f"{type(_IMPORT_ERROR).__name__}: {_IMPORT_ERROR}")
    return False


def _scene(mesh, faces):
    """箱の木と、葉の順に並べ替えたパッチの配列一式を作る。

    分け方は「いちばん長い軸の中央値で 2 分、葉は 4 枚以下」。箱には各軸 1 μm の余裕を持たせる。
    木の形が変わっても、最寄りの面と同点の決め方が同じなので結果は変わらない。
    """
    vertices = np.asarray([m.vertexes for m in mesh], dtype=float)
    lo = np.full((faces.count, 3), np.inf)
    hi = -lo
    # パッチ内の全三角形を含む箱
    np.minimum.at(lo, faces.patch_of_face, vertices.min(axis=1))
    np.maximum.at(hi, faces.patch_of_face, vertices.max(axis=1))
    lo -= 1e-6
    hi += 1e-6

    order = np.arange(faces.count)
    nodes = []          # (箱の下端, 上端, パッチの始まり, 終わり, 左の子, 右の子)

    def build(a, b):
        index = len(nodes)
        ids = order[a:b]
        node_lo, node_hi = lo[ids].min(axis=0), hi[ids].max(axis=0)
        nodes.append(None)
        left = right = -1
        if b - a > 4:
            axis = int(np.argmax(node_hi - node_lo))
            order[a:b] = ids[np.argsort(lo[ids, axis] + hi[ids, axis], kind="stable")]
            middle = (a + b) // 2
            left = build(a, middle)
            right = build(middle, b)
        nodes[index] = (node_lo, node_hi, a, b, left, right)
        return index

    build(0, faces.count)

    def sorted_array(values, dtype=np.float64):
        return np.ascontiguousarray(np.asarray(values)[order], dtype=dtype)

    return (np.array([n[0] for n in nodes]), np.array([n[1] for n in nodes]),
            np.array([n[2] for n in nodes], dtype=np.int64), np.array([n[3] for n in nodes], dtype=np.int64),
            np.array([n[4] for n in nodes], dtype=np.int64), np.array([n[5] for n in nodes], dtype=np.int64),
            sorted_array(faces.origin), sorted_array(faces.patch_normal),
            sorted_array(faces.u), sorted_array(faces.v), sorted_array(lo), sorted_array(hi),
            sorted_array(faces.d), sorted_array(faces.edge_start[:-1], np.int64),
            sorted_array(faces.edge_count, np.int64),
            order.astype(np.int64),                       # 元のパッチ番号（同点の決着に使う）
            sorted_array(faces.face_of_patch, np.int64),  # 履歴に書く代表面番号
            np.ascontiguousarray(np.column_stack((faces.ex0, faces.ey0, faces.ex1, faces.ey1)),
                                 dtype=np.float64))


@_compiled
def _entry(node_lo, node_hi, n, ox, oy, oz, ix, iy, iz):
    """音線が箱 n に入るまでの距離。通らなければ inf。"""
    near = 0.0
    far = np.inf
    for k in range(3):
        o = ox if k == 0 else (oy if k == 1 else oz)
        inv = ix if k == 0 else (iy if k == 1 else iz)
        if np.isinf(inv):                       # 軸に平行な音線
            if o < node_lo[n, k] or o > node_hi[n, k]:
                return np.inf
            continue
        a = (node_lo[n, k] - o) * inv
        b = (node_hi[n, k] - o) * inv
        small = b if b < a else a
        large = b if a < b else a
        if near < small:
            near = small
        if large < far:
            far = large
    return near if near <= far else np.inf


@_compiled
def _mix64(value):
    # SplitMix64 の出力変換。状態を共有せず、同じ反射の抽選を後段でも再現する。
    z = np.uint64(value)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)
    return z ^ (z >> np.uint64(31))


@_compiled
def _draw(seed, ray, step, component):
    key = _mix64(np.uint64(seed) + np.uint64(0x9e3779b97f4a7c15) * np.uint64(ray + 1))
    value = _mix64(np.uint64(key) ^ np.uint64(3 * step + component))
    return (np.uint64(value) >> np.uint64(11)) * (1.0 / 9007199254740992.0)


@_compiled
def _lambert(nx, ny, nz, dot, seed, ray, step):
    # 入射側を向く法線と直交基底を作り、単位円板の一様分布を半球に持ち上げる。
    if dot > 0.0:
        nx, ny, nz = -nx, -ny, -nz
    if abs(nz) < 0.9:
        tx, ty, tz = -ny, nx, 0.0
    else:
        tx, ty, tz = 0.0, -nz, ny
    length = np.sqrt(tx * tx + ty * ty + tz * tz)
    tx, ty, tz = tx / length, ty / length, tz / length
    u = _draw(seed, ray, step, 1)
    phi = (2.0 * np.pi) * _draw(seed, ray, step, 2)
    a, b, c = np.sqrt(u) * np.cos(phi), np.sqrt(u) * np.sin(phi), np.sqrt(1.0 - u)
    return (a * tx + b * (ny * tz - nz * ty) + c * nx,
            a * ty + b * (nz * tx - nx * tz) + c * ny,
            a * tz + b * (nx * ty - ny * tx) + c * nz)


@_compiled
def _correct(power, walls, offsets, rays, values, probability, seed, node_offsets=None):
    # 選ばれた枝の帯域別の比率を選択確率で割る。履歴ごとの補正配列は保存しない。
    # 表示用の節点には各反射までの累積補正、受音には最後の補正だけを掛ける。
    factor = np.empty(power.shape[1])
    for i in range(len(rays)):
        factor[:] = 1.0
        end = offsets[i + 1] if i + 1 < len(rays) else len(walls)
        for j in range(offsets[i], end):
            face = walls[j]
            p = probability[face]
            if 0.0 < p < 1.0:
                diffuse = _draw(seed, rays[i], j - offsets[i], 0) < p
                for band in range(power.shape[1]):
                    s = values[face, band]
                    factor[band] *= s / p if diffuse else (1.0 - s) / (1.0 - p)
            if node_offsets is not None:
                power[node_offsets[i] + 1 + j - offsets[i]] *= factor
        if node_offsets is None:
            power[i] *= factor


class Scattering:
    """DXF の面順に確定した散乱条件。全て 0 なら従来と同じ None を渡す。"""

    @classmethod
    def prepare(cls, layers, table, frequencies, seed):
        if not table:
            return None
        zero = np.zeros(len(frequencies))
        values = np.array([table.get(layer, zero) for layer in layers], dtype=float)
        if (values.shape != (len(layers), len(frequencies)) or not np.isfinite(values).all()
                or np.any((values < 0) | (values > 1))):
            raise ValueError("散乱係数は各帯域について 0〜1 の有限値で指定してください")
        if not values.any():
            return None
        if type(seed) is not int or not 0 <= seed < 2**63:
            raise ValueError("散乱の乱数の種は 0〜2^63−1 の整数で指定してください")
        return cls(values, frequencies, seed)

    def __init__(self, values, frequencies, seed):
        self.values = values
        self.frequencies = np.asarray(frequencies)
        self.seed = seed
        self.probability = values.mean(axis=1)
        self.varying = bool(np.any(values != values[:, :1]))

    def faces(self, mesh, two_sided):
        import mesh_method as mm
        # 同じ材料でも散乱が異なる境界を越えてパッチにまとめない。
        keys = [(face.material, tuple(row)) for face, row in zip(mesh, self.values)]
        if len(mesh) != len(self.values):
            raise ValueError("散乱係数と追跡面の数が一致しません")
        return mm.collision_arrays(mesh, two_sided=two_sided, patch_keys=keys)

    def correct(self, power, walls, offsets, rays, node_offsets=None):
        if self.varying:
            _correct(power, walls, offsets, rays, self.values, self.probability, self.seed, node_offsets)
            if not np.isfinite(power).all():
                raise ArithmeticError("散乱の帯域補正が有限値になりません。散乱係数と反射上限を確認してください")

    def replay(self, directions, normals, incoming, faces, rays, step):
        """間引き表示用の音線も、本追跡と同じ抽選と反射方向にする。"""
        for j in np.flatnonzero(self.probability[faces]):
            ray = int(rays[j])
            if _draw(self.seed, ray, step, 0) < self.probability[faces[j]]:
                v = np.array(_lambert(*normals[j], incoming[j] @ normals[j], self.seed, ray, step))
                directions[j] = v / np.linalg.norm(v)


@_compiled
def _trace_rays(node_lo, node_hi, node_start, node_end, node_left, node_right,
                p_orig, p_n, p_u, p_v, p_lo, p_hi, p_d, p_start, p_count, p_idx, p_face,
                edges, both, dirs, source, rec, limit, radius, maxlen, out, walls, stats,
                probability=None, seed=0, first_ray=0):
    """音線の塊 1 つを追跡する。戻り値は受音件数。入れ物が足りなければ -1。

    out の 1 行 = [音線番号, 受音点, 反射回数, walls 内の位置, 到達距離, 球内の通過距離, 入射方向 xyz]
    walls       = 受音した経路の反射面番号（代表面）を詰めて並べたもの（元コード traceff）
    stats       = [応答の長さで打ち切り, 反射回数の上限, 壁に当たらず抜けた, 追った区間の数]
    """
    count = dirs.shape[0]
    n_rec = rec.shape[0]
    capacity = out.shape[0]
    wall_capacity = walls.shape[0]
    total = 0
    offset = 0
    path = np.empty(limit + 1, dtype=np.int32)      # 元コードの tractmp
    stack_node = np.empty(128, dtype=np.int64)
    stack_dist = np.empty(128, dtype=np.float64)

    for i in range(count):
        ox, oy, oz = source[0], source[1], source[2]
        dx, dy, dz = dirs[i, 0], dirs[i, 1], dirs[i, 2]
        dist = 0.0          # 音源からここまでの伝搬距離（修正版の plen）
        last = -1           # 直前に当たったパッチ。両面判定で当たり直すのを防ぐ
        # ■反射回数ループ■ 元コード 545 行 do k = 0, nref（k = 0 は直接音の区間）
        for k in range(limit + 1):
            stats[3] += 1
            ix, iy, iz = 1.0 / dx, 1.0 / dy, 1.0 / dz
            best = np.inf
            best_id = -1
            bx = by = bz = 0.0

            # ■壁面ループ■ 元コード 576〜636 行。箱の木で候補を絞ってから同じ判定をする
            stack_node[0] = 0
            stack_dist[0] = 0.0
            top = 1
            while top > 0:
                top -= 1
                n = stack_node[top]
                entry = stack_dist[top]
                if entry == np.inf or entry > best + 1e-7:
                    continue
                if node_left[n] >= 0:
                    left, right = node_left[n], node_right[n]
                    d_left = _entry(node_lo, node_hi, left, ox, oy, oz, ix, iy, iz)
                    d_right = _entry(node_lo, node_hi, right, ox, oy, oz, ix, iy, iz)
                    if d_left > d_right:
                        d_left, d_right = d_right, d_left
                        left, right = right, left
                    # 近いほうを先に調べるため、遠いほうを先に積む
                    stack_node[top] = right
                    stack_dist[top] = d_right
                    top += 1
                    stack_node[top] = left
                    stack_dist[top] = d_left
                    top += 1
                    continue
                for j in range(node_start[n], node_end[n]):
                    nx, ny, nz = p_n[j, 0], p_n[j, 1], p_n[j, 2]
                    denom = (dx * nx + dz * nz) + dy * ny
                    if both:
                        if j == last or denom == 0.0:
                            continue
                    elif denom >= 0.0:          # 裏から当たる面は見ない
                        continue
                    t = -(((ox * nx + oz * nz) + oy * ny) + p_d[j]) / denom
                    if t <= 0.0 or t > best + 1e-7:
                        continue
                    px, py, pz = ox + dx * t, oy + dy * t, oz + dz * t
                    if (px < p_lo[j, 0] or px > p_hi[j, 0] or py < p_lo[j, 1] or py > p_hi[j, 1]
                            or pz < p_lo[j, 2] or pz > p_hi[j, 2]):
                        continue
                    # パッチの内外。外周の辺を横切る回数の偶奇（`PatchArrays.inside` と同じ）
                    rx, ry, rz = px - p_orig[j, 0], py - p_orig[j, 1], pz - p_orig[j, 2]
                    x = (rx * p_u[j, 0] + rz * p_u[j, 2]) + ry * p_u[j, 1]
                    y = (rx * p_v[j, 0] + rz * p_v[j, 2]) + ry * p_v[j, 1]
                    inside = False
                    for e in range(p_start[j], p_start[j] + p_count[j]):
                        ey0, ey1 = edges[e, 1], edges[e, 3]
                        if (ey0 > y) != (ey1 > y):
                            ex0, ex1 = edges[e, 0], edges[e, 2]
                            if x < ex0 + (y - ey0) * (ex1 - ex0) / (ey1 - ey0):
                                inside = not inside
                    if not inside:
                        continue
                    sx, sy, sz = px - ox, py - oy, pz - oz
                    distance = np.sqrt((sx * sx + sy * sy) + sz * sz)
                    # ★同じ距離なら元のパッチ番号が若いほう（従来の決め方）
                    if (best_id < 0 or distance < best
                            or (distance == best and p_idx[j] < p_idx[best_id])):
                        best = distance
                        best_id = j
                        bx, by, bz = px, py, pz

            # 受音判定（元コード 649〜669 行）。★壁 ID の追記より前。直接音の履歴は長さ 0
            for r in range(n_rec):
                vx, vy, vz = rec[r, 0] - ox, rec[r, 1] - oy, rec[r, 2] - oz
                proj = (dx * vx + dz * vz) + dy * vy
                along = proj if proj > 0.0 else 0.0
                if best < along:
                    along = best
                cx = ox + dx * along - rec[r, 0]
                cy = oy + dy * along - rec[r, 1]
                cz = oz + dz * along - rec[r, 2]
                # ★応答の長さの外で受音したものは数えない（修正版 424 行と同じ条件）
                if dist + along - radius > maxlen or np.sqrt((cx * cx + cy * cy) + cz * cz) > radius:
                    continue
                if total >= capacity or k > wall_capacity - offset:
                    return -1
                qx, qy, qz = vx - dx * proj, vy - dy * proj, vz - dz * proj
                half = radius * radius - ((qx * qx + qz * qz) + qy * qy)
                half = np.sqrt(half) if half > 0.0 else 0.0
                upper = proj + half
                if best < upper:
                    upper = best
                lower = proj - half
                if lower < 0.0:
                    lower = 0.0
                chord = upper - lower
                if chord < 0.0:
                    chord = 0.0
                out[total, 0] = i
                out[total, 1] = r
                out[total, 2] = k
                out[total, 3] = offset
                out[total, 4] = dist + along
                out[total, 5] = chord
                out[total, 6] = dx
                out[total, 7] = dy
                out[total, 8] = dz
                total += 1
                for m in range(k):
                    walls[offset + m] = path[m]
                offset += k

            # 当たる壁がなければ終了（元コード 709〜712 行）
            if best_id < 0:
                stats[2] += 1
                break
            dist += best
            # 次の区間の始点が応答の長さを超えたら追跡をやめる（修正版 438 行）
            if dist - radius > maxlen:
                stats[0] += 1
                break
            if k == limit:
                stats[1] += 1
                break
            # 一時反射履歴に壁面番号を書き込み（元コード 677 行）
            last = best_id
            path[k] = p_face[best_id]
            # 次回の基点 = 最寄り面との交点（元コード 680〜694 行）
            ox, oy, oz = bx, by, bz
            # 反射音線のベクトル v' = v − 2(v·n)n（元コード 697〜706 行）
            nx, ny, nz = p_n[best_id, 0], p_n[best_id, 1], p_n[best_id, 2]
            twice = 2.0 * ((dx * nx + dz * nz) + dy * ny)
            rx, ry, rz = dx - nx * twice, dy - ny * twice, dz - nz * twice
            if probability is not None:
                p = probability[path[k]]
                if p > 0.0 and _draw(seed, first_ray + i, k, 0) < p:
                    rx, ry, rz = _lambert(nx, ny, nz, twice, seed, first_ray + i, k)
            length = np.sqrt((rx * rx + ry * ry) + rz * rz)
            dx, dy, dz = rx / length, ry / length, rz / length
    return total


def _check(source, rec, rays, lengths, nref, sphere_radius, ray_chunk, mesh):
    if (source.shape != (3,) or rec.ndim != 2 or rec.shape[1] != 3 or not len(rec)
            or rays.ndim != 2 or rays.shape[1] != 3 or not len(rays) or not 0 <= nref < 2**31
            or not 0 < sphere_radius < np.inf or ray_chunk <= 0):
        raise ValueError("Numba 共有追跡の音源・受音点・音線または追跡設定が不正です"
                         "（音源は 1 点、受音点は (R,3)、音線は (N,3)）")
    if (not np.all(np.isfinite(source)) or not np.all(np.isfinite(rec))
            or not np.all(np.isfinite(lengths) & (lengths > 0))):
        raise ValueError("座標または音線の方向が不正です")
    if not mesh:
        raise ValueError("Numba 共有追跡には反射面が必要です")


def loop(soundsource_point, receiver_point, soundray_list, nref, mesh, sphere_radius,
         recorder=None, ray_chunk=RAY_CHUNK, two_sided=False, progress=None,
         max_length=None, stats=None, workers=1, pool=None, *, receive_hits=False,
         arrival_directions=True, scattering=None):
    """1 音源 × 複数受音点の音線追跡。引数と戻り値は `loop_reflectionmesh.loop` と同じ。

    戻り値は受音点ごとの反射面 ID 履歴（塊別・反射次数別・音線番号順）。
    `receive_hits=True` なら (履歴, ReceiveHits のリスト)。
    `workers` はスレッド数（プロセスは増やさない。`pool` は交差判定の入れ物を借りるだけ）。
    """
    import loop_reflectionmesh as lr
    import mesh_method as mm

    if _IMPORT_ERROR is not None:
        raise RuntimeError(f"Numba を読み込めません: {_IMPORT_ERROR}")
    source = np.ascontiguousarray(soundsource_point, dtype=np.float64)
    rec = np.ascontiguousarray(receiver_point, dtype=np.float64)
    rays = np.asarray(soundray_list, dtype=np.float64)
    lengths = np.linalg.norm(rays, axis=1) if rays.ndim == 2 else np.empty(0)
    _check(source, rec, rays, lengths, nref, sphere_radius, ray_chunk, mesh)
    if scattering is not None:
        faces = scattering.faces(mesh, two_sided)
    else:
        faces = pool.faces if pool is not None else mm.collision_arrays(mesh, two_sided=two_sided)
    if faces.face_count != len(mesh) or faces.two_sided != two_sided:
        raise ValueError("共有した交差判定と面数または両面判定の設定が異なります")
    scene = _scene(mesh, faces)
    limit_length = np.inf if max_length is None else float(max_length)
    paths = [[] for _ in rec]
    rows = [[] for _ in rec]
    workers = max(1, int(workers))
    print(f"[Numba] 共有追跡 {len(rays):,} 本、{len(rec)} 点、{workers} スレッド")
    global _told
    if _CACHE_ERROR is not None and not _told:
        _told = True
        print(f"[Numba] 変換結果を保存できないので、起動のたびに変換します（数秒。結果は同じ）: "
              f"{type(_CACHE_ERROR).__name__}: {_CACHE_ERROR}")

    def chunk(start, stop):
        directions = np.ascontiguousarray(rays[start:stop] / lengths[start:stop, None])
        capacity = max(256, len(directions) * 2)
        # 受音件数と反射面の延べ数を別々に見積もる。足りなければこの束だけやり直す
        wall_capacity = capacity * min(64, max(1, nref))
        while max(capacity, wall_capacity) < 2**31:
            buf = np.empty((capacity, 9), dtype=np.float64)
            walls = np.empty(wall_capacity, dtype=np.int32)
            counts = np.zeros(4, dtype=np.int64)
            n = _trace_rays(*scene, bool(faces.two_sided), directions, source, rec, int(nref),
                            float(sphere_radius), limit_length, buf, walls, counts,
                            None if scattering is None else scattering.probability,
                            0 if scattering is None else scattering.seed, start)
            if n == -1:
                capacity *= 2
                wall_capacity *= 2
                continue
            if n < 0 or counts[:3].sum() != stop - start:
                raise RuntimeError("Numba 追跡の終了本数が一致しません")
            buf[:n, 0] += start
            return buf[:n], walls, counts
        raise OverflowError("受音履歴が大きすぎます。ray_chunk を小さくしてください")

    # 完了順に依らない並びにし、同時に持つ入れ物の数をスレッド数までに抑える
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

    # 表示用に間引いた軌跡だけは従来の記録処理で作る。受音履歴・集計には混ぜない
    if recorder is not None:
        recorder.scattering = scattering
        ids = np.flatnonzero(recorder.recording_mask(np.arange(len(rays))))
        for start in range(0, len(ids), 512):
            selected = ids[start:start+512]
            lr._trace_chunk(np.broadcast_to(source, (len(selected), 3)), rec, rays[selected],
                            selected, np.zeros(len(selected), dtype=int), nref, mesh, faces,
                            sphere_radius, [[[] for _ in rec]], recorder, max_length=max_length,
                            scattering=scattering)
    if not receive_hits:
        return paths
    hits = []
    for blocks in rows:
        x = np.concatenate(blocks) if blocks else np.empty((0, 6))
        hits.append(lr.ReceiveHits(x[:, 0], x[:, 1], x[:, 2], x[:, 3:] if arrival_directions else None))
    return paths, hits


def timed_sample(source, receivers, directions, nref, mesh, faces, radius, max_length, scattering=None):
    """計算時間の見積もり用に少しだけ追跡する。→ (1 本あたりの秒数, 1 本あたりの区間数)

    `loop_reflectionmesh.timed_sample` の Numba 版。従来の追跡で測った時間を
    Numba の見積もりに使うと数十倍長く出てしまうので、同じ実装で測る。
    初回の変換（機械語にする時間）は測る前に済ませる。
    """
    source = np.ascontiguousarray(source, dtype=np.float64)
    rec = np.ascontiguousarray(np.atleast_2d(np.asarray(receivers, dtype=np.float64)))
    rays = np.asarray(directions, dtype=np.float64)
    rays = np.ascontiguousarray(rays / np.linalg.norm(rays, axis=1)[:, None])
    scene = _scene(mesh, faces)

    def run(part):
        capacity = max(256, len(part) * 4)
        while True:
            buf = np.empty((capacity, 9), dtype=np.float64)
            walls = np.empty(capacity * min(64, max(1, nref)), dtype=np.int32)
            counts = np.zeros(4, dtype=np.int64)
            start = perf_counter()
            n = _trace_rays(*scene, bool(faces.two_sided), part, source, rec, int(nref),
                            float(radius), float(max_length), buf, walls, counts,
                            None if scattering is None else scattering.probability,
                            0 if scattering is None else scattering.seed, 0)
            if n != -1:
                return perf_counter() - start, int(counts[3])
            capacity *= 2

    run(rays[:1])                                           # 変換を済ませる
    # 全方位から均等に抜く。短すぎて時計の粗さに埋もれるなら全部で測り直す
    part = np.ascontiguousarray(rays[::max(1, len(rays) // 256)])
    seconds, segments = run(part)
    if seconds < 0.2 and len(rays) > len(part):
        part = rays
        seconds, segments = run(part)
    return seconds / len(part), segments / len(part)
