"""音線追跡ループ（パイプライン③）。**音線を飛ばし、受音に至った経路の反射面 ID 列を残す。**

元コード `backtrace.f90` 524〜717 行。

音源から全方向へ出した音線を 1 本ずつ（実際は束で）追い、反射のたびに
「どの面に当たったか」を積む。受音球を通過した時点の履歴が 1 つの経路になる。

出力は `history_2dim`（経路ごとの反射面 ID 列。元コード `traceff`）。
可視化用の軌跡は本線と目的が違うので、`ray_recorder.RayRecorder` に**別チャンネル**で記録する。

`traceff` の読み解き（受音判定と履歴追加の順序など）は下のコメントに詳しく書いてある。
"""


from contextlib import nullcontext
from itertools import groupby
from time import perf_counter

import numpy as np

import mesh_method as mm
import parallel
import receiver_sphere as rs


# 目的：音線を追跡し、受音に至った経路が「どの壁面をどの順に反射したか」を記録する
# 元コード backtrace.f90 524〜717 行
#
# ------------------------------------------------------------------------------
# 【traceff の扱い】2026-08-12 に元コードを読み解いて確定（12/04 の疑問1〜4への回答）
#
# 元コードは 2 つの配列を使い分けている。
#   tractmp(0:nref+1)   … 一時反射履歴。音線 1 本ごとに初期化し、反射のたびに壁 ID を追記
#   traceff(count,0:nref) … 受音した瞬間のスナップショットを貯める 2 次元配列
#
# 鍵は「受音判定（663行）が壁 ID の追記（677行）より前にある」こと。
# 受音した時点の履歴は "そこまでに済んだ反射" であるべきで、これから当たる壁は含めない。
# したがって受音と衝突は独立した条件で、
#   ・壁 ID の追記      → 衝突するたびに無条件
#   ・スナップショット保存 → 受音するたび
#
#   [疑問1] do j のループを k ループの外に出せるか
#       → 出せない。1 本の音線が別々の k で複数回受音しうるので、受音の瞬間ごとに要る。
#   [疑問2] nray*nref*nref 回まわるのか
#       → まわらない。do j = 0, nref のコピーは受音時のみ（count 回）。
#         固定長配列の行まるごとコピーなだけで、Python なら list() のコピー 1 回で等価。
#   [疑問3] do j = 0, nref を do j = 0, k にしてよいか
#       → よい。k+1 以降は必ず 0。0 埋めが要るのは Fortran が固定長配列＋traceffn（有効反射回数）
#         で行長を管理しているため。Python の可変長リストなら 0 埋め自体が不要。
#   [疑問4] inside かつ collision を条件にしてよいか
#       → よくない。両者は独立。上記のとおり追記条件が別。
# ------------------------------------------------------------------------------
def loop(soundsource_point, receiver_point, soundray_list, nref, mesh, sphere_radius,
         recorder=None, ray_chunk=20000, two_sided=False, progress=None,
         max_length=None, stats=None, workers=1, pool=None, *, receive_hits=False,
         arrival_directions=True):
    """音線追跡。

    引数:
        soundsource_point : (3,) | (S,3)
            音源座標。**複数渡せる**（2026-08-21）。音線は音源から出るので受音点の
            ようには共有できない（音源の数だけ音線が要る）が、音源ごとの音線を
            1 本の配列に並べて追跡するので配列演算の効率はそのまま活きる。
            複数渡すと戻り値が **[音源][受音点]** の入れ子になる
        receiver_point    : (3,) | (R,3)
            受音点座標。**複数渡せる**（2026-08-21）。追跡は受音点に依らないので、
            受音球をいくつ置いても**追跡は 1 回で済む**。
            1 点なら従来どおり経路のリスト、複数なら**受音点ごとのリスト**を返す
        soundray_list     : (nray,3) 音源から出る音線の単位ベクトル群
        nref              : int      最大反射回数
        mesh              : list[Mesh] 室形状
        sphere_radius     : float    受音球の半径
        recorder          : RayRecorder | None
            渡すと可視化用の軌跡を副チャンネルで記録する（本線の結果には影響しない）。
            詳細は ray_recorder.py と docs/出力・可視化方針.md を参照。
        ray_chunk         : int  一度にまとめて追跡する音線の本数（メモリと速度の兼ね合い）
        two_sided         : bool 面の裏からの入射も当てるか。mesh_method.FaceArrays を参照
        max_length        : float | None
            ★伝搬距離の上限 [m]（2026-10-21。豊田氏の修正版の改善 3）。
            ふつうは「音速 × 応答の長さ」。これを超えた音線は追跡をやめ、
            受音もこの距離まで（`経路の長さ − 受音半径 ≦ max_length`）に限る。
            応答の外に届く経路は使わないので、**その分の計算を省くだけ**。
            None なら従来どおり反射回数（nref）だけで打ち切る
        stats             : dict | None
            渡すと打ち切りの内訳を足し込む（`length` 距離で打ち切り /
            `nref` 反射回数の上限に達した / `escaped` 壁に当たらず抜けた）。
            ★`max_length` があるときの `nref` は「**応答の長さ以内なのに**反射回数が
            足りなかった」音線の数（多ければ nref を増やす）

    【2026-08-14 高速化（TODO F-1）】
    元コードは「音線 1 本ずつ × 面 1 枚ずつ」の二重ループだったが、Python では
    ループ 1 回あたりの手間が大きすぎて実用速度に届かなかった。
    そこで **音線を束にして、全面との交差判定を 1 回の配列演算で行う**形に書き直した。
    処理の順序（受音判定 → 打ち切り → 壁 ID 追記 → 反射）は元コードのまま。
    計算式・比較・同点の扱いも同じなので、結果はビット単位で一致する。

    戻り値:
        list[list[int]] 受音した経路ごとの反射面 ID 履歴（元コード traceff 相当）
        反射した順に面 ID が並ぶ。**反射回数 = len(history)**。
        直接音（無反射）で受音した経路は空リストになる。
        receive_hits=True のときは (履歴, ReceiveHits) を返す。
        距離・弦長・音線番号は履歴と同じ順で、複数点の入れ子も同じ形になる。

        【番兵 -1 について】2026-08-14 に廃止（TODO A-9）。
        元コードは `tractmp(0) = -1`、`tractmp(k+1) = jtmp` と 1 つずらして詰めており、
        バックトレース側は `tracred(i,k)` を **k = 1 から** 読む（元コード 903行）。
        つまり添字 0 の -1 は**一度も参照されない固定長配列のパディング**でしかない。
        Python は可変長リストなので持つ意味がなく、持っていると
        `mesh[history[0]]` が -1 で最後の面を指す事故のもとになるため落とした。
    """
    receivers = np.atleast_2d(np.asarray(receiver_point, dtype=float))
    sources = np.atleast_2d(np.asarray(soundsource_point, dtype=float))
    one_receiver = np.asarray(receiver_point, dtype=float).ndim == 1
    one_source = np.asarray(soundsource_point, dtype=float).ndim == 1

    faces = pool.faces if pool is not None else mm.collision_arrays(mesh, two_sided=two_sided)
    soundray_list = np.atleast_2d(np.asarray(soundray_list, dtype=float))
    n_direction = len(soundray_list)

    # ★音源が複数あるときは、**音源ごとの音線を 1 本の配列に並べて**まとめて追跡する。
    #   音線は音源から出るので受音点のようには共有できないが（音源の数だけ音線が要る）、
    #   束を大きくすれば配列演算の効率はそのまま活きる。
    #   どの音源から出た音線かは `ray_source` で持つ
    directions = np.tile(soundray_list, (len(sources), 1))
    origins = np.repeat(sources, n_direction, axis=0)
    ray_source = np.repeat(np.arange(len(sources)), n_direction)
    ray_ids = np.tile(np.arange(n_direction), len(sources))

    results = [[[] for _ in receivers] for _ in sources]
    hits = [[[] for _ in receivers] for _ in sources] if receive_hits else None

    # 音線を塊に分けて処理する。1 塊のなかは配列演算なので Python のループが回らない
    step = max(1, int(ray_chunk))
    total = len(directions)
    from ray_recorder import RayRecorder
    if workers > 1 and recorder is not None and type(recorder) is not RayRecorder:
        print("[音線追跡] 独自の軌跡レコーダーを使うため、追跡は 1 コアで行います")
        workers = 1
    if workers > 1 and total > 1:
        args = (origins, receivers, directions, ray_ids, ray_source, nref, mesh,
                sphere_radius, results, recorder, max_length, stats, step, progress,
                hits, arrival_directions)
        if pool is None:
            with parallel.RunPool(workers, mesh, faces=faces) as local:
                _trace_parallel(local, *args)
        else:
            _trace_parallel(pool, *args)
    else:
        for start in range(0, total, step):
            stop = min(start + step, total)
            _trace_chunk(origins[start:stop], receivers,
                         directions[start:stop], ray_ids[start:stop],
                         ray_source[start:stop],
                         nref, mesh, faces, sphere_radius, results, recorder,
                         max_length=max_length, stats=stats, hits=hits,
                         arrival_directions=arrival_directions)
            if progress is not None:
                progress(stop / total)

    def shape(rows):
        if one_source:
            return rows[0][0] if one_receiver else rows[0]
        return [r[0] for r in rows] if one_receiver else rows

    if hits is not None:
        hits = [[ReceiveHits.from_rows(rows, arrival_directions) for rows in source]
                for source in hits]
        return shape(results), shape(hits)
    return shape(results)


class ReceiveHits:
    """反射履歴と同じ順の到達距離・球内通過距離・出射音線番号・入射方向。"""

    def __init__(self, distance, chord, ray_id, direction=None):
        self.distance = np.asarray(distance, dtype=float)
        self.chord = np.asarray(chord, dtype=float)
        self.ray_id = np.asarray(ray_id, dtype=np.int64)
        self.direction = None if direction is None else np.asarray(direction, dtype=np.float32)

    @classmethod
    def from_rows(cls, rows, arrival_directions):
        if not rows:
            return cls([], [], [], np.empty((0, 3)) if arrival_directions else None)
        return cls(*zip(*rows))


class _RecorderEvents:
    """記録対象の交点だけ返し、親側で本来のレコーダーに渡す。"""

    def __init__(self, selected):
        self.selected = selected
        self.events = []

    def recording_mask(self, ray_ids):
        return self.selected

    def start_ray(self, ray_index, direction, origin):
        self.events.append(("start_ray", (ray_index, direction.copy(), origin.copy()), {}))

    def mark_receive(self, step, *, ray_index):
        self.events.append(("mark_receive", (step,), {"ray_index": ray_index}))

    def add_reflection(self, node, face, direction, mesh_face, *, ray_index):
        self.events.append(("add_reflection", (node.copy(), face, direction.copy()),
                            {"ray_index": ray_index}))

    def end_ray(self, termination, *, ray_index):
        self.events.append(("end_ray", (termination,), {"ray_index": ray_index}))


def _trace_job(faces, _absorption, group, origins, receivers, directions, ray_ids,
               sources, n_sources, nref, radius, max_length, selected, receive_hits,
               arrival_directions):
    results = [[[] for _ in receivers] for _ in range(n_sources)]
    hits = [[[] for _ in receivers] for _ in range(n_sources)] if receive_hits else None
    stats = {}
    recorder = None if selected is None else _RecorderEvents(selected)
    # ★ワーカーの中でさらに小さく刻む（`parallel.ray_piece`）。交差判定の一時配列を
    #   キャッシュに収めるため。親から細かく配ると受け渡しの回数が増えて親が詰まるので、
    #   刻むのはここで行う。並びは親が元の塊ごとに反射回数順へ戻す（`_trace_parallel`）
    piece = parallel.ray_piece(faces)
    for start in range(0, len(directions), piece):
        part = slice(start, start + piece)
        if recorder is not None:
            recorder.selected = selected[part]
        _trace_chunk(origins[part], receivers, directions[part], ray_ids[part], sources[part],
                     nref, None, faces, radius, results, recorder,
                     max_length=max_length, stats=stats, hits=hits,
                     arrival_directions=arrival_directions)
    return group, results, hits, stats, () if recorder is None else recorder.events


def _trace_parallel(pool, origins, receivers, directions, ray_ids, sources, nref, mesh,
                    radius, results, recorder, max_length, stats, step, progress, hits,
                    arrival_directions):
    total = len(directions)
    tasks = ((stop - start, (group, origins[start:stop], receivers, directions[start:stop],
                            ray_ids[start:stop], sources[start:stop], len(results),
                            nref, radius, max_length,
                            None if recorder is None else recorder.recording_mask(ray_ids[start:stop]),
                            hits is not None, arrival_directions))
             for group, start, stop in parallel.chunks(total, step, pool.workers))
    for _, parts in groupby(pool.map(_trace_job, tasks, total, progress), key=lambda part: part[0]):
        combined = [[[] for _ in receivers] for _ in results]
        combined_hits = [[[] for _ in receivers] for _ in results] if hits is not None else None
        for _, histories, received, counts, events in parts:
            for dest, rows in zip(combined, histories):
                for paths, additions in zip(dest, rows):
                    paths.extend(additions)
            if combined_hits is not None:
                for dest, rows in zip(combined_hits, received):
                    for dest_hits, additions in zip(dest, rows):
                        dest_hits.extend(additions)
            if stats is not None:
                for key, value in counts.items():
                    stats[key] = stats.get(key, 0) + value
            for name, args, kwargs in events:
                if name == "add_reflection":
                    args += (mesh[args[1]],)
                getattr(recorder, name)(*args, **kwargs)
        for source, (dest, rows) in enumerate(zip(results, combined)):
            for receiver, (paths, additions) in enumerate(zip(dest, rows)):
                # 元の塊の中では反射回数順。同じ回数の中では元の音線番号順。
                # （安定な並べ替えなので、刻んだ順＝音線番号順は保たれる）
                if hits is None:
                    additions.sort(key=len)
                    paths.extend(additions)
                else:
                    order = sorted(range(len(additions)), key=lambda index: len(additions[index]))
                    paths.extend(additions[index] for index in order)
                    received = combined_hits[source][receiver]
                    hits[source][receiver].extend(received[index] for index in order)


def sample_reflections(soundsource_point, soundray_list, mesh, max_length,
                       sphere_radius=0.0, cap=1_000_000, two_sided=False,
                       ray_chunk=20000, workers=1, pool=None, progress=None):
    """**反射回数の上限を決めるための試し追跡**（2026-10-30。豊田氏の修正版
    backtrace_rev.f90 10-23 版の改善 7）。

    音線を伝搬距離 `max_length`（＝音速 × 応答の長さ）に達するまで**反射回数の
    制限なしで**追い、何回反射したかを数える。受音は見ない（履歴も持たない）ので軽い。
    修正版の 378〜481 行と同じ手順（`cap` は無限ループよけの打ち切り＝`nrefcap`）。

    戻り値: dict
        `max` 最大反射回数（修正版の kmax）/ `mean` 平均 /
        `escaped` 壁に当たらず抜けた本数 / `capped` `cap` に達した本数 / `rays` 本数
    """
    sources = np.atleast_2d(np.asarray(soundsource_point, dtype=float))
    faces = pool.faces if pool is not None else mm.collision_arrays(mesh, two_sided=two_sided)
    soundray_list = np.atleast_2d(np.asarray(soundray_list, dtype=float))
    directions_all = np.tile(soundray_list, (len(sources), 1))
    origins_all = np.repeat(sources, len(soundray_list), axis=0)

    step = max(1, int(ray_chunk))
    rays = len(directions_all)

    def collect(pool):
        tasks = ((stop - start, (origins_all[start:stop], directions_all[start:stop],
                                max_length, sphere_radius, cap))
                 for _, start, stop in parallel.chunks(rays, step, pool.workers if pool else 1))
        if pool is not None:
            yield from pool.map(_sample_job, tasks, rays, progress)
        else:
            done = 0
            for size, args in tasks:
                yield _sample_chunk(faces, None, *args)
                done += size
                if progress is not None:
                    progress(done / rays)

    kmax, total, escaped, capped = 0, 0, 0, 0
    with (parallel.RunPool(workers, mesh, faces=faces)
          if workers > 1 and pool is None and rays > 1 else nullcontext(pool)) as active_pool:
        for peak, reflections, lost, limited in collect(active_pool):
            kmax = max(kmax, peak)
            total += reflections
            escaped += lost
            capped += limited
    return {"max": kmax, "mean": total / rays if rays else 0.0,
            "escaped": escaped, "capped": capped, "rays": rays}


def _sample_job(faces, _absorption, ray_origins, directions, max_length, sphere_radius, cap):
    """ワーカー側の試し追跡。`_trace_job` と同じ理由で、中で小さく刻んで足し合わせる。"""
    piece = parallel.ray_piece(faces)
    kmax = total = escaped = capped = 0
    for start in range(0, len(directions), piece):
        part = slice(start, start + piece)
        peak, reflections, lost, limited = _sample_chunk(
            faces, None, ray_origins[part], directions[part], max_length, sphere_radius, cap)
        kmax = max(kmax, peak)
        total += reflections
        escaped += lost
        capped += limited
    return kmax, total, escaped, capped


def _sample_chunk(faces, _absorption, ray_origins, directions, max_length, sphere_radius, cap):
    origins = ray_origins.copy()
    escaped = capped = 0
    directions = directions / np.linalg.norm(directions, axis=1)[:, None]
    travelled = np.zeros(len(origins))
    count = np.zeros(len(origins), dtype=np.int64)
    last_face = np.full(len(origins), -1, dtype=np.int64)
    alive = np.arange(len(origins))
    while len(alive):
        hit_id, distance, node = faces.nearest_hit(
            origins[alive], directions[alive],
            ignore=last_face[alive] if faces.two_sided else None)
        collision = hit_id >= 0
        escaped += int(np.count_nonzero(~collision))
        alive, hit_id, distance, node = (alive[collision], hit_id[collision],
                                         distance[collision], node[collision])
        travelled[alive] += distance
        # ★修正版と同じ順：距離が応答の長さ（受音球の半径ぶんの余裕込み）を
        #   超えたらその反射は数えずにやめる。本番の追跡（`_trace_chunk`）と同じ条件
        going = travelled[alive] - sphere_radius <= max_length
        alive, hit_id, node = alive[going], hit_id[going], node[going]
        at_cap = count[alive] >= cap
        capped += int(np.count_nonzero(at_cap))
        alive, hit_id, node = alive[~at_cap], hit_id[~at_cap], node[~at_cap]
        count[alive] += 1
        last_face[alive] = hit_id
        origins[alive] = node
        normal = faces.normal[hit_id]
        d = directions[alive]
        reflected = d - 2.0 * np.einsum("ij,ij->i", d, normal)[:, None] * normal
        directions[alive] = reflected / np.linalg.norm(reflected, axis=1)[:, None]
    return int(count.max(initial=0)), int(count.sum()), escaped, capped


class _TraceProbe:
    def __init__(self):
        self.start = perf_counter()
        self.deadline = self.start + 2.0
        self.segments = 0
        self.receiver_seconds = 0.0
        self.remaining = 0.0


def timed_sample(source, receivers, directions, nref, faces, radius, max_length):
    """約 2 秒まで本追跡と同じ処理を測り、残った区間を伝搬距離から換算する。"""
    points = np.asarray(receivers)
    if len(points) > 8:
        indexes = np.linspace(0, len(points) - 1, 8, dtype=int)
        points = points[indexes]
    size = len(directions)
    probe = _TraceProbe()
    _trace_chunk(np.broadcast_to(source, directions.shape), points, directions,
                 np.arange(size), np.zeros(size, dtype=int), nref, None, faces, radius,
                 [[[] for _ in points]], None, max_length=max_length, probe=probe)
    seconds = perf_counter() - probe.start
    if len(points):
        seconds += probe.receiver_seconds * (len(receivers) / len(points) - 1)
    segments = probe.segments + probe.remaining
    return seconds * segments / probe.segments / size, segments / size


def report_stats(stats, nref, limited=True):
    """打ち切りの内訳を知らせる（修正版 backtrace_rev.f90 の表示と同じ）。

    ★応答の長さで打ち切っているときに `nref` で止まった音線が多ければ、
      **反射回数が足りず応答の後ろが欠けている**ので nref を増やすよう言う。
    """
    if not stats:
        return
    escaped, capped = stats.get("escaped", 0), stats.get("nref", 0)
    if limited:
        print(f"[音線追跡] 応答の長さで打ち切り {stats.get('length', 0):,} 本 / "
              f"反射回数の上限（{nref} 回）で打ち切り {capped:,} 本 / "
              f"壁に当たらず抜けた {escaped:,} 本")
        if capped:
            print(f"[音線追跡] ★応答の長さに届く前に反射回数の上限で止まった音線が "
                  f"{capped:,} 本あります。多ければ最大反射回数を増やしてください")
    else:
        print(f"[音線追跡] 反射回数の上限（{nref} 回）で打ち切り {capped:,} 本 / "
              f"壁に当たらず抜けた {escaped:,} 本")


def _trace_chunk(ray_origins, receivers, soundray_list, ray_ids, ray_source,
                 nref, mesh, faces, sphere_radius, results, recorder,
                 max_length=None, stats=None, probe=None, hits=None, arrival_directions=False,
                 scattering=None):
    """音線の塊 1 つぶんを追跡する。処理の順序は元コードと同じ。

    `receivers` は (R,3)、`ray_origins` は音線ごとの出発点 (A,3)、
    `ray_source` はその音線がどの音源から出たか (A,)。
    **`results[音源][受音点]` へ経路を積む。**
    """
    n_ray = len(soundray_list)

    origins = np.array(ray_origins, dtype=float, copy=True)
    directions = soundray_list / np.linalg.norm(soundray_list, axis=1)[:, None]

    # 反射履歴。元コードの固定長配列 tractmp と同じ持ち方にした。
    # 可変長リストを音線ごとに持つより、行をスライスするだけで済むので速い
    last_step = nref if probe is None else min(nref, 255)
    history = np.full((n_ray, last_step + 1), -1, dtype=np.int64)
    depth = np.zeros(n_ray, dtype=np.int64)      # 各音線がこれまでに反射した回数

    # まだ追跡中の音線（元コードで exit していないもの）の添字
    alive = np.arange(n_ray)

    # 直前に当たった面。両面判定のとき同じ面に当たり直すのを防ぐために持つ
    # （mesh_method.FaceArrays.nearest_hit の ignore を参照）
    last_face = np.full(n_ray, -1, dtype=np.int64)

    # 記録対象の音線だけを相手にする。
    # ここを全音線で回すと、せっかく配列演算にしても Python のループが復活してしまう
    if recorder is None:
        recorded = np.zeros(n_ray, dtype=bool)
    else:
        recorded = recorder.recording_mask(ray_ids)
        for i in np.nonzero(recorded)[0]:
            recorder.start_ray(int(ray_ids[i]), directions[i], origins[i])
    termination = np.full(n_ray, "nref", dtype=object)
    # 音源からここまでの伝搬距離（`max_length` で打ち切るため。修正版の plen）
    travelled = np.zeros(n_ray)
    counts = {"length": 0, "nref": 0, "escaped": 0}

    # ■反射回数ループ■ 元コード 545行 do k = 0, nref
    # k = 0 は直接音の区間。k = nref まで回すので反射回数は 0〜nref 回になる。
    for k in range(last_step + 1):
        if len(alive) == 0:
            break
        if probe is not None:
            if k and perf_counter() >= probe.deadline:
                break
            probe.segments += len(alive)

        origin_alive = origins[alive]
        direction_alive = directions[alive]

        # ■壁面ループ■ 元コード 576行 do j = 1, sfcount をまとめて処理
        # 向き判定・t>0 判定・交点算出・三角形内部判定・距離算出・最寄り面の決定を
        # 1 回の配列演算で行う（元コード 579〜636行）
        hit_id, min_distance, node = faces.nearest_hit(
            origin_alive, direction_alive,
            ignore=last_face[alive] if faces.two_sided else None)

        # 受音判定（元コード 649〜663行）
        # ★ 壁 ID の追記より前に行う。この時点の履歴が「そこまでに済んだ反射」になる
        #
        # ★**受音点ごとに判定する。**追跡そのものは受音点に依らない（受音しても
        #   音線は打ち切られない）ので、受音球をいくつ置いても追跡は 1 回で済む。
        #   受音点ごとに追い直していたときは、その回数だけ全部やり直していた
        if probe is not None:
            receive_start = perf_counter()
        for r, receiver in enumerate(receivers):
            received = rs.inside_sphere_batch(sphere_radius, direction_alive, origin_alive,
                                               receiver, min_distance, geometry=hits is not None)
            if hits is not None:
                inside, along, chord = received
            else:
                inside = received
            if max_length is not None:
                # ★応答の長さの外で受音したものは数えない（修正版 424 行と同じ条件）
                if hits is None:
                    along = np.einsum("ij,ij->i", direction_alive, receiver[None, :] - origin_alive)
                    along = np.clip(along, 0.0, min_distance)
                inside &= travelled[alive] + along - sphere_radius <= max_length
            inside_rows = np.flatnonzero(inside)
            if hits is not None and arrival_directions:
                # 受音した行だけ取り出す。最後の区間の単位ベクトルは交差判定で計算済み。
                incoming = direction_alive[inside_rows].tolist()
            else:
                incoming = None
            for row, local in enumerate(inside_rows):
                ray = alive[local]
                # 受音経路として保存（元コード 666〜669行 traceff への書き込み）
                results[int(ray_source[ray])][r].append(
                    history[ray, :depth[ray]].tolist())
                if hits is not None:
                    hit = (travelled[ray] + along[local], chord[local], ray_ids[ray])
                    hits[int(ray_source[ray])][r].append(hit if incoming is None else (*hit, incoming[row]))
                if recorded[ray]:
                    recorder.mark_receive(k, ray_index=int(ray_ids[ray]))
        if probe is not None:
            probe.receiver_seconds += perf_counter() - receive_start

        # 当たる壁がなければその音線は終了（元コード 709〜712行）
        collision = hit_id >= 0
        termination[alive[~collision]] = "no_hit"
        counts["escaped"] += int(np.count_nonzero(~collision))

        if max_length is not None or hits is not None:
            travelled[alive[collision]] += min_distance[collision]
        if max_length is not None:
            # ★次の区間の始点が応答の長さに当たる距離を超えたら追跡をやめる
            #   （修正版 438 行。その先で受音しても応答の外なので使わない）
            over = np.zeros(len(alive), dtype=bool)
            over[collision] = travelled[alive[collision]] - sphere_radius > max_length
            termination[alive[over]] = "length"
            counts["length"] += int(np.count_nonzero(over))
            collision = collision & ~over

        alive_next = alive[collision]
        if len(alive_next) == 0:
            alive = alive_next
            break

        hit_id = hit_id[collision]
        node = node[collision]
        direction_hit = direction_alive[collision]

        # 一時反射履歴に壁面番号を書き込み（元コード 677行）
        # ★ 受音したかどうかに関わらず、衝突のたびに無条件で追記する
        history[alive_next, depth[alive_next]] = hit_id
        depth[alive_next] += 1
        last_face[alive_next] = hit_id

        if recorder is not None:
            for local in np.nonzero(recorded[alive_next])[0]:
                ray = alive_next[local]
                recorder.add_reflection(node[local], int(hit_id[local]),
                                        direction_hit[local], None if mesh is None else mesh[hit_id[local]],
                                        ray_index=int(ray_ids[ray]))

        # 次回の基点 = 最寄り面との交点（元コード 680〜694行）
        origins[alive_next] = node

        # 反射音線のベクトル（元コード 697〜706行）
        # v' = v - 2(v·n)n を計算して正規化する。
        # **scalar 版は `sound_ray.reflection_generator()`**（音線 1 本ぶん）。
        # ここは束ごと処理するので式を展開して書いてあるが、中身は同じ。
        # 両者が一致することは tests の「音線追跡」で確認している
        normal_hit = faces.normal[hit_id]
        reflected = direction_hit - 2.0 * np.einsum(
            "ij,ij->i", direction_hit, normal_hit)[:, None] * normal_hit
        outgoing = reflected / np.linalg.norm(reflected, axis=1)[:, None]
        if scattering is not None:
            scattering.replay(outgoing, normal_hit, direction_hit, hit_id, ray_ids[alive_next], k)
        directions[alive_next] = outgoing

        alive = alive_next

    if probe is not None and len(alive):
        reflected = depth[alive]
        distance = travelled[alive]
        # 生き残った音線は、これまでの平均区間長で打ち切り距離までの区間数を推定する。
        left = np.maximum(max_length + sphere_radius - distance, 0.0)
        extra = np.divide(left * reflected, distance,
                          out=np.full(len(alive), nref + 1.0), where=distance > 0)
        probe.remaining = float(np.minimum(np.ceil(extra), nref + 1 - reflected).sum())

    # 反射回数の上限まで回っても追跡が続いていた音線（＝nref で打ち切った）
    counts["nref"] += int(len(alive))
    if stats is not None:
        for key, value in counts.items():
            stats[key] = stats.get(key, 0) + value

    if recorder is not None:
        for ray in np.nonzero(recorded)[0]:
            recorder.end_ray(termination[ray], ray_index=int(ray_ids[ray]))
