"""同じ平面の上で分かれている面を、1 枚の面にまとめ直す（2026-12-14）。

利用者の要望「同じ面にすでに面があっても、変に分裂しているから、
これで一つの面にしてほしい」から作った。面が分かれて見える原因は 3 つある。

  1. **辺の分け方が違う**（T 字接合）。隣の三角形と辺をまるごと共有していないので、
     `read_dxffile.coplanar_groups`（辺を共有＋同一平面）が別の面と数える
  2. **レイヤが違う**（同じ壁なのに材料の名前が 2 つ）
  3. 立体の足し引きで出来た**細かい三角形**（面としては 1 枚でも、外周に要らない点が残る）

どれも「選んだ三角形の**外周だけを取り出して、張り直す**」で直る。ここはその計算だけを
受け持ち、**画面を持たない**（`face_builder.FaceSet` から呼ぶ。試験もここを見る）。

## 約束

- ★**形は変えない**。まとめる前後で面積が合わなければ `ValueError`（黙って変な面を作らない）
- 同じ平面に乗っていない（`plane_limit` 超）・離れている・重なっている、は**理由を付けて断る**
- 穴（開口など、選んだ面に囲まれた抜け）は**穴のまま残す**。ふさがない
- 外周の上の「一直線に並んだ途中の点」は落とす。ただし `keep` に渡した点
  （＝まとめない隣の面が使っている頂点）は残す。落とすと隣との継ぎ目が T 字になるため
"""

from collections import Counter

import numpy as np

import dxf_faces
import read_dxffile as rd

# 同じ頂点とみなす丸め（`face_builder.FaceSet.vertices` と同じ 6 桁）
DECIMALS = 6
# 頂点が辺の上に乗っているとみなす距離 [m]（T 字接合を見つける）
ON_EDGE = 1.0e-5
# まとめる前後の面積の食い違いをどこまで許すか（比）
AREA_MISMATCH = 1.0e-6


def _key(point):
    return tuple(np.round(np.asarray(point, dtype=float)[:3], DECIMALS))


def _area(triangle):
    t = np.asarray(triangle, dtype=float)
    return 0.5 * float(np.linalg.norm(np.cross(t[1] - t[0], t[2] - t[0])))


def _signed_area(flat, loop):
    p = flat[loop]
    q = np.roll(p, -1, axis=0)
    return 0.5 * float(np.sum(p[:, 0] * q[:, 1] - q[:, 0] * p[:, 1]))


def neighbour_points(triangles, chosen):
    """`chosen` 以外の三角形が使っている頂点（`merge_faces` の `keep` に渡す）。"""
    chosen = set(int(j) for j in chosen)
    return [point for j, triangle in enumerate(triangles) if j not in chosen
            for point in np.asarray(triangle, dtype=float)]


def merge_faces(triangles, keep=(), plane_limit=rd.COPLANAR_DISTANCE):
    """同じ平面の三角形の集まりを、外周から張り直す。

    引数:
        triangles    [(3,3), …] まとめたい三角形（単位 m。巻き順は揃っていなくてよい）
        keep         外周の上にあっても落とさない点（隣の面の頂点）
        plane_limit  平面からのずれをどこまで許すか [m]
    戻り値: dict
        triangles  張り直した三角形 [(3,3), …]（巻き順＝元の面の多数派の向き）
        outer      外周（一周する順の点）
        holes      穴の輪のリスト（無ければ空）
        area       面積 [m2]
        dropped    落とした点の数（外周の上の途中の点）
    まとめられないときは理由を付けて `ValueError`。
    """
    source = [np.asarray(t, dtype=float)[:, :3] for t in triangles]
    source = [t for t in source if _area(t) > 1.0e-12]
    if not source:
        raise ValueError("まとめる面がありません")
    areas = np.array([_area(t) for t in source])

    # ---- 平面を決める（法線は面積の重み付き。向きは「いちばん大きい三角形」に揃えて足す）
    normals = np.array([np.cross(t[1] - t[0], t[2] - t[0]) for t in source])
    reference = normals[int(np.argmax(areas))]
    sign = np.where(normals @ reference < 0.0, -1.0, 1.0)
    normal = (normals * sign[:, None]).sum(axis=0)
    normal = normal / np.linalg.norm(normal)
    facing = float(np.sum(areas * sign))          # 元の面の多数派がどちらを向いているか
    origin = np.average([t.mean(axis=0) for t in source], axis=0, weights=areas)

    # ---- 頂点に番号を振る
    index, points = {}, []
    corners = []
    for t in source:
        row = []
        for point in t:
            k = _key(point)
            if k not in index:
                index[k] = len(points)
                points.append(point)
            row.append(index[k])
        corners.append(row)
    points = np.array(points)
    offset = np.abs((points - origin) @ normal)
    if float(offset.max()) > plane_limit:
        raise ValueError(f"選んだ面が同じ平面に乗っていません"
                         f"（ずれ {float(offset.max()) * 1000:.1f} mm）。"
                         "同じ平面の面だけを選んでください")

    # ---- 面の中の 2 次元座標（つながり方を調べるためだけに使う。出す座標は元の頂点）
    axis = np.eye(3)[int(np.argmin(np.abs(normal)))]
    u = np.cross(normal, axis)
    u = u / np.linalg.norm(u)
    v = np.cross(normal, u)
    flat = np.stack([(points - origin) @ u, (points - origin) @ v], axis=1)

    # ---- 重なりを先に見る（ある三角形の重心が、別の三角形の内側にある）
    #      ★辺の突き合わせだけでは、面の中に丸ごと乗った小さな面を「離れた面」と見誤る
    tri = flat[np.array(corners)]                              # (M,3,2)
    centre = tri.mean(axis=1)                                  # (M,2)
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]

    def side(p, q):
        """各重心（行）が、各三角形（列）の辺 p→q のどちら側か。"""
        return ((q[None, :, 0] - p[None, :, 0]) * (centre[:, None, 1] - p[None, :, 1])
                - (q[None, :, 1] - p[None, :, 1]) * (centre[:, None, 0] - p[None, :, 0]))
    s1, s2, s3 = side(a, b), side(b, c), side(c, a)
    edge = 1.0e-9
    inside = (((s1 > edge) & (s2 > edge) & (s3 > edge))
              | ((s1 < -edge) & (s2 < -edge) & (s3 < -edge)))
    np.fill_diagonal(inside, False)
    if bool(inside.any()):
        raise ValueError("選んだ面どうしが重なっています。重なった面を先に消してください")

    # ---- 辺を、その上に乗っている頂点で刻む（T 字接合を「共有した辺」に直す）
    pieces = Counter()
    for row in corners:
        if _signed_area(flat, row) < 0.0:         # 2 次元で反時計回りに揃える
            row = [row[0], row[2], row[1]]
        for a, b in ((row[0], row[1]), (row[1], row[2]), (row[2], row[0])):
            span = flat[b] - flat[a]
            length = float(np.linalg.norm(span))
            along = (flat - flat[a]) @ span / (length * length)
            away = np.abs((flat[:, 0] - flat[a, 0]) * span[1]
                          - (flat[:, 1] - flat[a, 1]) * span[0]) / length
            margin = ON_EDGE / length
            on = np.nonzero((away <= ON_EDGE) & (along > margin)
                            & (along < 1.0 - margin))[0]
            chain = [a] + [int(j) for j in on[np.argsort(along[on])]] + [b]
            for start, end in zip(chain[:-1], chain[1:]):
                pieces[(start, end)] += 1

    # ---- 向かい合わせの辺を消すと、外周と穴の辺だけが残る
    if any(count > 1 for count in pieces.values()):
        raise ValueError("選んだ面どうしが重なっています。重なった面を先に消してください")
    border = [edge for edge in pieces if (edge[1], edge[0]) not in pieces]
    if not border:
        raise ValueError("外周を取り出せませんでした")
    outgoing = {}
    for start, end in border:
        outgoing.setdefault(start, []).append(end)

    def next_corner(previous, here):
        """点で触れ合う所では、**同じかたまりに沿って**進む（内側を左に見て回る）。"""
        choices = outgoing[here]
        if len(choices) == 1:
            return choices.pop()
        back = flat[previous] - flat[here]
        base = np.arctan2(back[1], back[0])

        def turn(end):
            out = flat[end] - flat[here]
            return (base - np.arctan2(out[1], out[0])) % (2.0 * np.pi) or 2.0 * np.pi
        best = min(choices, key=turn)
        choices.remove(best)
        return best

    loops = []
    for start, _ in border:
        if not outgoing.get(start):
            continue
        loop = [start, outgoing[start].pop()]
        while loop[-1] != start:
            if not outgoing.get(loop[-1]):
                raise ValueError("外周がつながりませんでした（面が重なっているかもしれません）")
            loop.append(next_corner(loop[-2], loop[-1]))
        loops.append(loop[:-1])

    outers = [loop for loop in loops if _signed_area(flat, loop) > 0.0]
    holes = [loop for loop in loops if _signed_area(flat, loop) <= 0.0]
    total = float(areas.sum())
    enclosed = sum(_signed_area(flat, loop) for loop in loops)
    if abs(enclosed - total) > AREA_MISMATCH * total + 1.0e-12:
        raise ValueError("選んだ面どうしが重なっています。重なった面を先に消してください")
    if len(outers) != 1:
        raise ValueError(f"選んだ面が {len(outers)} つに離れています。"
                         "つながっている面だけを選んでください")

    # ---- 外周の上の途中の点を落とす（隣の面が使っている点は残す）
    kept = {_key(point) for point in keep}
    dropped = 0

    def simplify(loop):
        nonlocal dropped
        loop = list(loop)
        changed = True
        while changed and len(loop) > 3:
            changed = False
            for i in range(len(loop)):
                before, here, after = loop[i - 1], loop[i], loop[(i + 1) % len(loop)]
                if _key(points[here]) in kept:
                    continue
                span = flat[after] - flat[before]
                length = float(np.linalg.norm(span))
                if length <= ON_EDGE:
                    continue
                step = flat[here] - flat[before]
                away = abs(step[0] * span[1] - step[1] * span[0]) / length
                along = float(step @ span) / (length * length)
                if away <= ON_EDGE and 0.0 < along < 1.0:
                    del loop[i]
                    dropped += 1
                    changed = True
                    break
        return loop

    outer = simplify(outers[0])
    holes = [simplify(loop) for loop in holes]
    if len(outer) < 3:
        raise ValueError("外周が面になりませんでした")

    # ---- 張り直す
    ring = [tuple(points[j]) for j in outer]
    hole_rings = [[tuple(points[j]) for j in loop] for loop in holes]
    if hole_rings:
        made = dxf_faces.triangles_with_holes([ring] + hole_rings)
        if made is None:
            raise ValueError("穴のある外周を三角形に割れませんでした")
    else:
        made, info = rd.triangulate_polygon(ring)
        if info.get("failed"):
            raise ValueError("外周を三角形に割れませんでした")
    direction = normal if facing >= 0.0 else -normal
    result = []
    for triangle in made:
        triangle = np.array(triangle, dtype=float)
        if _area(triangle) <= 1.0e-12:
            continue
        if float(np.cross(triangle[1] - triangle[0],
                          triangle[2] - triangle[0]) @ direction) < 0.0:
            triangle = triangle[[0, 2, 1]]
        result.append(triangle)
    got = sum(_area(t) for t in result)
    if not result or abs(got - total) > 1.0e-4 * total + 1.0e-9:
        raise ValueError(f"張り直した面の面積が合いません"
                         f"（元 {total:.4f} m2 → {got:.4f} m2）。まとめるのをやめました")
    return {"triangles": result,
            "outer": [np.array(p) for p in ring],
            "holes": [[np.array(p) for p in loop] for loop in hole_rings],
            "area": got, "dropped": dropped}
