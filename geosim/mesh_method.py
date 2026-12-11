"""音線と三角形の交差判定。**`Mesh` が値だけを持つので、計算はこちらに置く。**

元コード `backtrace.f90` 579〜636 行（音線ループの中の面との判定）。

同じ判定が **2 通り**入っている。**どちらも消さないこと。**

| 実装 | 何を扱うか | 用途 |
|---|---|---|
| `PatchArrays` | 音線の束 × **同一平面パッチ** | **本番**（F-4。`collision_arrays()` が返す） |
| `FaceArrays` | 音線の束 × 全**三角形** | 一致確認の基準。F-1 で作ったもの |
| `collision_distance` ほか | 音線 1 本 × 面 1 枚 | **参照実装**。元コードの二重ループをそのまま写したもの |

scalar 版は読みやすさと「ベクトル化版が正しいことの基準」のために残してある。
両者が一致することを `tests/test_geosim.py` の
「ベクトル化した交差判定（scalar 版との一致）」で確認している。

| 記号 | 意味 | 元コードの変数 |
|---|---|---|
| `t` | 交点パラメータ。基点から交点までの距離 | `t` |
| `d` | 平面の方程式 `ax+by+cz+d=0` の定数項 | `d` |
| `node` | 音線と面の交点 | `vnode` |
"""


import numpy as np


# ------------------------------------------------------------------------------
# ベクトル化した交差判定（F-1 高速化。2026-08-14 追加）
#
# 下の scalar 版（collision_distance など）は「音線 1 本 × 面 1 枚」を 1 回ずつ扱う。
# 元コードの二重ループをそのまま写したもので読みやすいが、
# 音線 n 本 × 反射 k 回 × 面 m 枚ぶん Python のループが回るので実用速度に届かない。
#
# FaceArrays は面をまとめて配列にしておき、**音線の束 × 全面**を一度の配列演算で処理する。
# 計算している中身は scalar 版とまったく同じ（同じ式・同じ比較・同じ同点の扱い）なので、
# 結果はビット単位で一致する（tests/test_geosim.py で確認）。
# ------------------------------------------------------------------------------

class FaceArrays:
    """メッシュを配列にまとめた入れ物。交差判定を配列演算で行うために使う。

    面ごとに毎回計算していた値（平面の d、三角形の辺ベクトル）を前もって持っておく。

    two_sided
        既定（False）は **面の表側（法線の側）から来た音線しか当たらない**。
        CAD 側で法線が空気側を向いていることを前提にした、元コードと同じ扱い。
        法線が逆を向いた面はすり抜けるので、モデルの誤りが結果に出て気づける。

        True にすると裏からの入射も当てる。CAD で面を 1 枚ずつ描いた「板の寄せ集め」
        モデルは、巻き順や押し出し方向で法線がまちまちになりがちで、
        そのままだと壁が抜ける。反射ベクトル v - 2(v·n)n も
        エネルギー減衰の cosθ = |v·n| も法線の向きに依らないので、
        当たり判定だけ両面にすれば板モデルがそのまま計算できる。
    """

    def __init__(self, mesh, two_sided=False):
        self.two_sided = bool(two_sided)
        self.count = len(mesh)
        if self.count == 0:
            raise ValueError("メッシュが空です")
        self.vertexes = np.array([np.asarray(m.vertexes, dtype=float) for m in mesh])
        self.normal = np.array([np.asarray(m.normal, dtype=float) for m in mesh])

        self.v0 = self.vertexes[:, 0, :]
        self.v1 = self.vertexes[:, 1, :]
        self.v2 = self.vertexes[:, 2, :]

        # 平面の方程式 n·x + d = 0 の d（scalar 版 parameter_d と同じ）
        self.d = -np.einsum("ij,ij->i", self.normal, self.v0)
        # **面ごと**の「その面の平面上の点」。虚音源を束で作るのに使う
        # （loop_noredundancy._image_source_table）
        self.plane_point = self.v0
        # 経路の照合に使う平面の番号。三角形単位の参照実装なので**三角形そのまま**
        # （平面でまとめるのは本番の PatchArrays._planes）
        self.plane_of_face = np.arange(self.count, dtype=np.int64)

        # 三角形内部の判定に使う辺ベクトル。
        # scalar 版は innerproduct_from3vertexes(node, 頂点0, 頂点1, 頂点2) と
        #             innerproduct_from3vertexes(node, 頂点1, 頂点2, 頂点0) を呼ぶので、
        # 基準点は頂点0と頂点1、辺はそれぞれ (v1-v0, v2-v0) と (v2-v1, v0-v1)
        self.edge_from_v0_a = self.v1 - self.v0
        self.edge_from_v0_b = self.v2 - self.v0
        self.edge_from_v1_a = self.v2 - self.v1
        self.edge_from_v1_b = self.v0 - self.v1

    def nearest_hit(self, origins, directions, chunk_elements=4_000_000, ignore=None):
        """音線の束について、最も手前で当たる面を求める。

        引数:
            origins    (A,3) 各音線の基点
            directions (A,3) 各音線の方向（単位ベクトル前提）
            chunk_elements   一度に扱う (音線×面) の要素数の上限。メモリ対策
            ignore     (A,) | None  音線ごとに「当てない面」の番号（-1 なら無し）。
                **反射直後は直前に当たった面を必ず渡すこと**（two_sided のとき必須）。
                基点が面の上に乗っているので、丸め誤差で t がごくわずかな正になり、
                同じ面にもう一度当たってしまう（いわゆる self-intersection）。
                片面判定なら反射後の音線は裏側を向くので裏面が捨てられて起きないが、
                両面判定では捨てられないため、その面を明示的に外す必要がある。
                直線は同じ平面と 2 回は交わらないので、外しても取りこぼしは無い。

        戻り値:
            hit_id   (A,)  面のインデックス。当たらなければ -1
            distance (A,)  基点から交点までの距離。当たらなければ inf
            node     (A,3) 交点座標。当たらなければ基点をそのまま返す

        同点（同じ距離の面が複数）のときは**面インデックスの小さいほうを採る**。
        scalar 版が `distance_j < min_distance`（狭義の不等号）で先勝ちにしているのと同じ。
        """
        origins = np.atleast_2d(np.asarray(origins, dtype=float))
        directions = np.atleast_2d(np.asarray(directions, dtype=float))
        n_ray = len(origins)
        if ignore is not None:
            ignore = np.asarray(ignore, dtype=np.int64).reshape(n_ray)

        hit_id = np.full(n_ray, -1, dtype=np.int64)
        distance = np.full(n_ray, np.inf)
        node = origins.copy()

        # (音線 × 面) の要素数が大きくなりすぎないよう音線側を分割する
        step = max(1, int(chunk_elements // self.count))
        for start in range(0, n_ray, step):
            stop = min(start + step, n_ray)
            block_id, block_distance, block_node = self._nearest_hit_block(
                origins[start:stop], directions[start:stop],
                None if ignore is None else ignore[start:stop])
            hit_id[start:stop] = block_id
            distance[start:stop] = block_distance
            node[start:stop] = block_node
        return hit_id, distance, node

    def _nearest_hit_block(self, origins, directions, ignore=None):
        """`nearest_hit` の 1 ブロック分。(hit_id, distance, node) を返す。"""
        n_ray = len(origins)
        hit_id = np.full(n_ray, -1, dtype=np.int64)
        distance = np.full(n_ray, np.inf)
        node = origins.copy()

        # 音線が面の表側から向かっているか（scalar 版 collision_distance の最初の判定）
        # 束の大きさで BLAS の積和順が変わると、交点と到来方向が丸めの桁で変わる。
        denominator = np.einsum("ij,kj->ik", directions, self.normal)  # (A,M)
        numerator = np.einsum("ij,kj->ik", origins, self.normal) + self.d[None, :]
        if self.two_sided:
            candidate = denominator != 0.0     # 面と平行でなければ表裏どちらでも当てる
        else:
            candidate = denominator < 0.0

        # 交点パラメータ t（scalar 版 parameter_t と同じ）。t > 0 の面だけ残す
        with np.errstate(divide="ignore", invalid="ignore"):
            t = -numerator / denominator
        candidate &= t > 0.0

        if ignore is not None:
            has_ignore = ignore >= 0
            if np.any(has_ignore):
                rows = np.nonzero(has_ignore)[0]
                candidate[rows, ignore[rows]] = False

        ray_index, face_index = np.nonzero(candidate)
        if len(ray_index) == 0:
            return hit_id, distance, node

        # ここから先は「候補になった (音線, 面) の組」だけを 1 次元で扱う。
        # (A, M, 3) の配列を作らずに済むのでメモリが小さくなる
        origin_candidate = origins[ray_index]
        node_candidate = (origin_candidate
                          + t[ray_index, face_index][:, None] * directions[ray_index])

        inside = _inside_triangle_batch(
            node_candidate, self.v0[face_index], self.v1[face_index],
            self.edge_from_v0_a[face_index], self.edge_from_v0_b[face_index],
            self.edge_from_v1_a[face_index], self.edge_from_v1_b[face_index])
        if not np.any(inside):
            return hit_id, distance, node

        ray_index = ray_index[inside]
        face_index = face_index[inside]
        node_candidate = node_candidate[inside]
        # scalar 版と同じく交点と基点の距離を取る（|t| ではなく実際のノルム）
        distance_candidate = np.linalg.norm(
            node_candidate - origin_candidate[inside], axis=1)

        # 音線ごとに最短のものを選ぶ。
        # lexsort は安定なので、距離が同じなら元の並び（面インデックス昇順）が保たれる。
        # scalar 版が「先に見つけた面を残す」のと同じ結果になる
        order = np.lexsort((distance_candidate, ray_index))
        ray_sorted = ray_index[order]
        first = np.empty(len(ray_sorted), dtype=bool)
        first[0] = True
        np.not_equal(ray_sorted[1:], ray_sorted[:-1], out=first[1:])

        winner = order[first]
        rays = ray_sorted[first]
        hit_id[rays] = face_index[winner]
        distance[rays] = distance_candidate[winner]
        node[rays] = node_candidate[winner]
        return hit_id, distance, node


def _inside_triangle_batch(node, v0, v1, edge0a, edge0b, edge1a, edge1b):
    """交点が三角形の内部にあるかの判定（ベクトル化）。

    scalar 版 `collision_detection` + `innerproduct_from3vertexes` と同じ計算。
    頂点 0 と頂点 1 のそれぞれを基準に「交点までのベクトル」と「2 辺」の外積を取り、
    その内積が**両方とも 0 以下**なら内部（元コード 625 行 `.le. 0`）。
    """
    to_v0 = node - v0
    cross_a = np.cross(to_v0, edge0a)
    cross_b = np.cross(to_v0, edge0b)
    inner_0 = np.einsum("ij,ij->i", cross_a, cross_b)

    to_v1 = node - v1
    cross_c = np.cross(to_v1, edge1a)
    cross_d = np.cross(to_v1, edge1b)
    inner_1 = np.einsum("ij,ij->i", cross_c, cross_d)

    return (inner_0 <= 0.0) & (inner_1 <= 0.0)


# ------------------------------------------------------------------------------
# 同一平面パッチ単位の交差判定（F-4。2026-08-19 追加）
#
# **三角形に割るのは「ねじれのない面」を保証するためであって、判定の都合ではない。**
# 同一平面に並んだ三角形は、まとめて 1 枚の多角形として扱ってよい（ユーザー指摘）。
#
# `FaceArrays` は音線 × **三角形** の (A,M) 配列を作るのが主なコストなので、
# M を減らすのがそのまま効く。同一平面・辺で連結・同じ材料・同じ法線の向きの
# 三角形をまとめて 1 パッチにすると:
#
#   ModelTest  68 枚 → 16 パッチ（4.2 倍）
#   階段教室  272 枚 → 68 パッチ（4.0 倍）
#   視聴覚室  292 枚 → 114 パッチ（2.6 倍）
#
# おまけが 2 つある。
#   ・**面の内部に辺が無くなる**。辺のすぐ近くを通る音線のあいまいさは総辺長に比例
#     するので、外周だけになれば減る（三角形の辺 816 本 → 外周 406 本）
#   ・**経路の重複削除が効く**。壁 1 枚を通る経路は、どの三角形に当たったかに関係なく
#     同じ鏡像なので、パッチ単位にすると同じ経路として畳まれる
#
# 材料で割るのを忘れないこと。視聴覚室では扉・窓が壁の帯と同じ平面で接しており、
# 同一平面だけでまとめると 18 パッチで材料が混ざった。
# ------------------------------------------------------------------------------

# 判定用パッチの「同一平面」のしきい値。
# ★`read_dxffile.COPLANAR_*`（1°／1 mm）より**厳しくする**。あちらは編集画面で
#   「壁 1 枚」を選びやすくするための緩い値で、判定に使うと**形が変わる**。
#   実測（階段教室）：1°／1 mm だと代表面の平面から最大 3.5 mm ずれた三角形まで
#   同じパッチに入り、交点距離が 3.15 mm 動いた。0.1°／0.1 mm ならずれは 0.7 µm で、
#   パッチ数は 68 → 70 とほとんど変わらない
PATCH_ANGLE_DEGREES = 0.1
PATCH_DISTANCE = 1.0e-4         # [m]


def coplanar_patches(triangles, normals, materials=None,
                     angle_degrees=PATCH_ANGLE_DEGREES, distance=PATCH_DISTANCE,
                     tol=1.0e-9):
    """交差判定に使うパッチ番号 (M,) を返す。

    条件は 4 つとも満たすこと。

    1. **同一平面で辺を共有**（`read_dxffile.coplanar_groups`）
    2. **同じ材料**。まとめると吸音率が引けなくなるため
    3. **同じ法線の向き**。まとめると反射方向が決まらないため
    """
    import read_dxffile as rd      # 循環しない（read_dxffile は mesh_method を使わない）

    normals = np.asarray(normals, dtype=float)
    group = rd.coplanar_groups(triangles, normals, angle_degrees=angle_degrees,
                               distance=distance, tol=tol)
    if not len(group):
        return np.zeros(0, dtype=np.int64)

    # グループの代表の法線と向きが揃っているか（coplanar_groups は絶対値で比べるので
    # 裏返った面が同じグループに入りうる）
    first = {}
    for j, g in enumerate(group):
        first.setdefault(int(g), j)
    side = np.array([1 if float(np.dot(normals[j], normals[first[int(group[j])]])) >= 0.0
                     else -1 for j in range(len(group))])
    material = ([None] * len(group) if materials is None else list(materials))

    label, patch = {}, np.empty(len(group), dtype=np.int64)
    for j in range(len(group)):
        key = (int(group[j]), side[j], material[j])
        patch[j] = label.setdefault(key, len(label))
    return patch


def anchor_faces(triangles, labels):
    """ラベル（パッチ・面グループ）ごとに**いちばん大きい三角形**の番号を返す。
    → {ラベル: 三角形の番号}

    ★法線の矢印を**面ごとに 1 本**立てる根元に使う（2026-09-24 ユーザー指摘
    「計算上三角形要素で見てないのであれば，三角形要素の表示はやめてほしい」）。
    三角形ごとに立てると分割がそのまま見えてしまう。パッチの重心は
    L 字やドーナツだと面の外に出るので、面の上に必ず載る最大の三角形の重心を使う。
    HTML 版（`view_model`）と PyVista 版（`view_model_gui` / `face_editor`）で共用。
    """
    best = {}
    for j, (label, tri) in enumerate(zip(labels, triangles)):
        v = np.asarray(tri, dtype=float)
        area = 0.5 * float(np.linalg.norm(np.cross(v[1] - v[0], v[2] - v[0])))
        key = label if not isinstance(label, np.integer) else int(label)
        if key not in best or area > best[key][0]:
            best[key] = (area, j)
    return {key: j for key, (area, j) in best.items()}


# 本番でどちらを使うか。**音線追跡とバックトレースで必ず同じもの**を使うこと
# （反射面の番号を突き合わせるので、片方だけパッチにすると経路が全部却下される）。
# 三角形版に戻したいときはここを FaceArrays にする
def collision_arrays(mesh, two_sided=False, *, patch_keys=None):
    """本番で使う交差判定の入れ物を作る。既定は同一平面パッチ単位。"""
    if not mesh:
        return _FreeSpace(two_sided)
    return PatchArrays(mesh, two_sided=two_sided, patch_keys=patch_keys)


class _FreeSpace:
    """全ての面を透明にしたとき、どの音線にも衝突はない。"""
    normal = np.empty((0, 3))
    count = face_count = 0
    patch_of_face = np.empty(0, dtype=np.int64)
    face_of_patch = patch_of_face

    def __init__(self, two_sided):
        self.two_sided = two_sided

    def nearest_hit(self, origins, directions, ignore=None):
        origins = np.atleast_2d(origins)
        return np.full(len(origins), -1, dtype=int), np.full(len(origins), np.inf), origins.copy()


class PatchArrays:
    """**同一平面パッチ単位**の交差判定。`FaceArrays` と入れ替えて使える。

    `nearest_hit()` の引数と戻り値は `FaceArrays` と同じで、`hit_id` も
    **三角形のインデックス**を返す（そのパッチの代表面）。下流はパッチを知らなくてよい。
    代表面を返してよいのは、パッチの中では法線も材料も同じだからで、
    そうなるように `coplanar_patches()` が割っている。

    判定の中身は「平面との交点を 1 回求め、外周多角形の内側かを交差数で数える」。
    偶数なら外、奇数なら内（even-odd）。外周は輪に並べ替えず**辺の集まりのまま**扱う
    ので、穴の開いた面もそのまま正しく判定できる。
    """

    def __init__(self, mesh, two_sided=False, tol=1.0e-9, *, patch_keys=None):
        self.two_sided = bool(two_sided)
        self.face_count = len(mesh)
        if self.face_count == 0:
            raise ValueError("メッシュが空です")

        triangles = [tuple(np.asarray(m.vertexes, dtype=float)) for m in mesh]
        face_normal = np.array([np.asarray(m.normal, dtype=float) for m in mesh])
        self.patch_of_face = coplanar_patches(
            triangles, face_normal, [m.material for m in mesh] if patch_keys is None else patch_keys, tol=tol)
        self.count = int(self.patch_of_face.max()) + 1

        self.face_of_patch = np.zeros(self.count, dtype=np.int64)
        for j in range(self.face_count - 1, -1, -1):
            self.face_of_patch[self.patch_of_face[j]] = j    # 若い番号を代表にする

        # `normal` は **FaceArrays と同じく面インデックス**で引ける形にしておく
        # （呼び出し側が `faces.normal[hit_id]` と書いているため）。
        # 判定に使うパッチごとの法線は `patch_normal`
        self.normal = face_normal
        # **面ごと**の「その面の平面上の点」。虚音源を束で作るのに使う
        # （パッチの中は同一平面なので、面自身の頂点を使えば 1 本ずつの版と一致する）
        self.plane_point = np.array([t[0] for t in triangles])
        self.patch_normal = face_normal[self.face_of_patch]
        self.origin = np.array([triangles[j][0] for j in self.face_of_patch])
        self.d = -np.einsum("ij,ij->i", self.patch_normal, self.origin)

        # 面上の 2 軸。法線といちばん揃っていない座標軸から作れば安定する
        axis = np.eye(3)[np.argmin(np.abs(self.patch_normal), axis=1)]
        u = np.cross(self.patch_normal, axis)
        u /= np.linalg.norm(u, axis=1, keepdims=True)
        self.u = u
        self.v = np.cross(self.patch_normal, u)

        self._build_outlines(triangles, tol)
        self.plane_of_face = self._planes(triangles)

    def _planes(self, triangles, distance=PATCH_DISTANCE):
        """面ごとに「どの平面か」の番号（その平面の代表三角形のインデックス）を返す。

        ★**経路の照合はパッチではなく平面で行う**（2026-10-21。豊田氏の修正版
        backtrace_rev.f90 の改善 2）。虚音源の位置は**どの平面で映したか**だけで
        決まり、レイヤにもつながりにも依らない。パッチは吸音率を引くために
        レイヤで割ってあるので、同じ平面の別レイヤに当たっただけの正しい経路を
        バックトレースが捨てていた（hall1.dxf で可視な虚音源が 61,667 → 73,817）。

        同じ平面とみなすのは、**法線の向きが揃っていて、片方のパッチの全頂点が
        もう片方の平面から `distance` 以内**のとき。角度ではなく頂点の距離で見るので、
        離れたパッチどうしでも形が狂わない（遠いほど角度の誤差は大きく効く）。
        """
        vertices = [[] for _ in range(self.count)]
        for j, tri in enumerate(triangles):
            vertices[int(self.patch_of_face[j])].extend(tri)
        vertices = [np.asarray(v, dtype=float) for v in vertices]
        unit = self.patch_normal / np.linalg.norm(self.patch_normal, axis=1, keepdims=True)
        offset = -np.einsum("ij,ij->i", unit, self.origin)

        plane_of_patch = np.arange(self.count, dtype=np.int64)
        for q in range(self.count):
            for p in range(q):
                if plane_of_patch[p] != p:
                    continue                       # 代表どうしだけを比べる
                if float(np.dot(unit[p], unit[q])) <= 0.0:
                    continue                       # 向きが逆なら別の鏡
                gap = np.abs(vertices[q] @ unit[p] + offset[p])
                if float(gap.max()) <= distance:
                    plane_of_patch[q] = p
                    break
        self.plane_count = int(len(np.unique(plane_of_patch)))
        return self.face_of_patch[plane_of_patch[self.patch_of_face]]

    def _build_outlines(self, triangles, tol):
        """パッチごとの外周辺を 2 次元で持つ（CSR 風に 1 本の配列に詰める）。

        外周＝**そのパッチの中で 1 回しか現れない辺**。輪に並べ替える必要はない
        （交差数は辺の集まりのまま数えられる）。
        """
        digits = int(round(-np.log10(tol)))
        shared = [dict() for _ in range(self.count)]
        for j, (x1, x2, x3) in enumerate(triangles):
            p = int(self.patch_of_face[j])
            for a, b in ((x1, x2), (x2, x3), (x3, x1)):
                ka = tuple(np.round(a, digits))
                kb = tuple(np.round(b, digits))
                key = (ka, kb) if ka <= kb else (kb, ka)
                shared[p][key] = shared[p].get(key, 0) + 1

        starts, x0, y0, x1, y1 = [0], [], [], [], []
        for p in range(self.count):
            for (ka, kb), n in shared[p].items():
                if n != 1:
                    continue                      # 内部の辺は外周ではない
                for point, xs, ys in ((ka, x0, y0), (kb, x1, y1)):
                    rel = np.asarray(point, dtype=float) - self.origin[p]
                    xs.append(float(np.dot(rel, self.u[p])))
                    ys.append(float(np.dot(rel, self.v[p])))
            starts.append(len(x0))
        self.edge_start = np.array(starts, dtype=np.int64)
        self.edge_count = np.diff(self.edge_start)
        self.ex0 = np.array(x0); self.ey0 = np.array(y0)
        self.ex1 = np.array(x1); self.ey1 = np.array(y1)

    # ---- 判定 ------------------------------------------------------------

    def inside(self, points, patch_index, chunk_elements=4_000_000, strict=False):
        """交点がそのパッチの多角形の内側か（交差数の偶奇）。"""
        points = np.atleast_2d(np.asarray(points, dtype=float))
        patch_index = np.asarray(patch_index, dtype=np.int64)
        result = np.zeros(len(points), dtype=bool)
        counts = self.edge_count[patch_index]
        if not len(points) or counts.sum() == 0:
            return result

        # 辺の本数ぶんに展開するので、要素数を見ながら区切る
        step = max(1, int(chunk_elements // max(1, int(counts.max()))))
        for start in range(0, len(points), step):
            stop = min(start + step, len(points))
            result[start:stop] = self._inside_block(points[start:stop],
                                                    patch_index[start:stop], strict)
        return result

    def _inside_block(self, points, patch_index, strict=False):
        rel = points - self.origin[patch_index]
        x = np.einsum("ij,ij->i", rel, self.u[patch_index])
        y = np.einsum("ij,ij->i", rel, self.v[patch_index])

        counts = self.edge_count[patch_index]
        total = int(counts.sum())
        if total == 0:
            return np.zeros(len(points), dtype=bool)
        # (点, その点のパッチの辺) の組をまっすぐな 1 次元に展開する
        which = np.repeat(np.arange(len(points)), counts)
        offset = np.repeat(np.cumsum(counts) - counts, counts)
        edge = self.edge_start[patch_index][which] + (np.arange(total) - offset)

        ey0, ey1 = self.ey0[edge], self.ey1[edge]
        ex0, ex1 = self.ex0[edge], self.ex1[edge]
        yy, xx = y[which], x[which]
        # その辺が点の高さをまたぐか（またがない辺は数えない）
        straddle = (ey0 > yy) != (ey1 > yy)
        with np.errstate(divide="ignore", invalid="ignore"):
            crossing_x = ex0 + (yy - ey0) * (ex1 - ex0) / (ey1 - ey0)
        counted = straddle & (xx < crossing_x)
        odd = np.bincount(which, weights=counted.astype(np.int64),
                          minlength=len(points)).astype(np.int64)
        inside = (odd % 2) == 1
        if strict:
            # 格子点が開口の縁・穴の縁と重なったら除く。三角形の内部の辺は含まない。
            dx, dy = ex1 - ex0, ey1 - ey0
            tol = 1e-9
            edge_hit = (abs((xx - ex0) * dy - (yy - ey0) * dx) <= tol * np.hypot(dx, dy))
            edge_hit &= (xx >= np.minimum(ex0, ex1) - tol) & (xx <= np.maximum(ex0, ex1) + tol)
            edge_hit &= (yy >= np.minimum(ey0, ey1) - tol) & (yy <= np.maximum(ey0, ey1) + tol)
            inside[which[edge_hit]] = False
        return inside

    def nearest_hit(self, origins, directions, chunk_elements=4_000_000, ignore=None):
        """`FaceArrays.nearest_hit` と同じ引数・戻り値。中身がパッチ単位になっただけ。"""
        origins = np.atleast_2d(np.asarray(origins, dtype=float))
        directions = np.atleast_2d(np.asarray(directions, dtype=float))
        n_ray = len(origins)
        if ignore is not None:
            ignore = np.asarray(ignore, dtype=np.int64).reshape(n_ray)

        hit_id = np.full(n_ray, -1, dtype=np.int64)
        distance = np.full(n_ray, np.inf)
        node = origins.copy()

        step = max(1, int(chunk_elements // self.count))
        for start in range(0, n_ray, step):
            stop = min(start + step, n_ray)
            block = self._nearest_hit_block(
                origins[start:stop], directions[start:stop],
                None if ignore is None else ignore[start:stop])
            hit_id[start:stop], distance[start:stop], node[start:stop] = block
        return hit_id, distance, node

    def _nearest_hit_block(self, origins, directions, ignore=None):
        n_ray = len(origins)
        hit_id = np.full(n_ray, -1, dtype=np.int64)
        distance = np.full(n_ray, np.inf)
        node = origins.copy()

        # 束を分けても同じ交点になるよう、座標 3 成分の積和順を固定する。
        denominator = np.einsum("ij,kj->ik", directions, self.patch_normal)  # (A,P)
        numerator = np.einsum("ij,kj->ik", origins, self.patch_normal) + self.d[None, :]
        if self.two_sided:
            candidate = denominator != 0.0
        else:
            candidate = denominator < 0.0
        with np.errstate(divide="ignore", invalid="ignore"):
            t = -numerator / denominator
        candidate &= t > 0.0

        if ignore is not None:
            has_ignore = ignore >= 0
            if np.any(has_ignore):
                rows = np.nonzero(has_ignore)[0]
                # `ignore` は面の番号で来るので、そのパッチを外す
                candidate[rows, self.patch_of_face[ignore[rows]]] = False

        ray_index, patch_index = np.nonzero(candidate)
        if len(ray_index) == 0:
            return hit_id, distance, node

        origin_candidate = origins[ray_index]
        node_candidate = (origin_candidate
                          + t[ray_index, patch_index][:, None] * directions[ray_index])

        hit = self.inside(node_candidate, patch_index)
        if not np.any(hit):
            return hit_id, distance, node

        ray_index = ray_index[hit]
        patch_index = patch_index[hit]
        node_candidate = node_candidate[hit]
        distance_candidate = np.linalg.norm(
            node_candidate - origin_candidate[hit], axis=1)

        order = np.lexsort((distance_candidate, ray_index))
        ray_sorted = ray_index[order]
        first = np.empty(len(ray_sorted), dtype=bool)
        first[0] = True
        np.not_equal(ray_sorted[1:], ray_sorted[:-1], out=first[1:])

        winner = order[first]
        rays = ray_sorted[first]
        hit_id[rays] = self.face_of_patch[patch_index[winner]]
        distance[rays] = distance_candidate[winner]
        node[rays] = node_candidate[winner]
        return hit_id, distance, node


# 7/9打ち合わせ用


# 注意として　音線ベクトルsound_rayは必ずしも音源から出ていない。
# 壁面から反射した音についてsound_rayとしている場合がある（むしろ圧倒的にそっちが多い）
# sound_ray: 元コードvrayに相当
# soundray_comesfrom: 元コードviniに相当
# 一度も反射していない場合　soundray_comesfrom は音源位置と同じ


# 壁に音線が衝突をしたかを判断する
# 衝突判定collisionとその時の距離distanceを返す
# OK
def collision_distance(sound_ray, soundray_comesfrom, normal, vertexes):
    """音線 1 本と面 1 枚の交差判定。**参照実装**（本番は `FaceArrays`）。

    戻り値 `(当たったか, 基点から交点までの距離)`。当たらなければ `(False, 0.0)`。
    `v・n < 0`（法線に向かって進む）ときだけ当たりとするので、**面は片側だけ反射する**。
    """
    collision = False
    distance = 0.0

    # 音線ベクトル reflection_rayとメッシュ法線の内積を計算
    if np.dot(sound_ray, normal) < 0:
        # 平面の方程式ax + by + cz + d = 0のdを算出
        # 頂点一つと法線の掛け算であっている。 頂点は任意で良い。
        # d = -np.dot(normal, vertexes[0])

        # 直線と壁面が交わるときのパラメータtを算出
        t = parameter_t(sound_ray, soundray_comesfrom, normal, vertexes)

        #  基点から音線方向を向いて正の方向にある面を検出
        if t > 0:
            # 交点nodeを計算
            # node = soundray_comesfrom + t * sound_ray
            node = node_renew(sound_ray, soundray_comesfrom, t)

            # 元コード　頂点2を基準とした面を張るベクトルとと交点までのベクトルの外積の内積を算出
            # なぜ2?
            # 四角形か？
            # 三角形で　頂点　0 1 2があり　0を引き算の後ろと仮定して書いた場合
            # innerproduct_from3vertexes(node,vertex_origin,vertex_1,vertex_2)を使う
            # inner_product_0 = innerproduct_from3vertexes(node, vertexes[0], vertexes[1], vertexes[2])

            # 元コード　頂点3を基準とした面を張るベクトルとと交点までのベクトルの外積の内積を算出
            # なぜ3?
            # 三角形で　頂点　0 1 2があり　1を引き算の後ろと仮定して書いた場合
            # inner_product_1 = innerproduct_from3vertexes(node, vertexes[1], vertexes[2], vertexes[0])

            # if inner_product_0<0 and inner_product_1 < 0:
            #     collision = True

            collision = collision_detection(node, vertexes)

            distance = np.linalg.norm(soundray_comesfrom - node, ord=2)

    return collision, distance


# 内積を２つ計算し音線と壁が衝突しているかを判定する
# OK
def collision_detection(node, vertexes):
    """交点が三角形の内側にあるか（書籍 式2.50）。**参照実装**。

    2 頂点を基準に外積の内積を取り、**どちらも負なら内側**。
    """
    collision = False
    inner_product_0 = innerproduct_from3vertexes(node, vertexes[0], vertexes[1], vertexes[2])
    inner_product_1 = innerproduct_from3vertexes(node, vertexes[1], vertexes[2], vertexes[0])

    # 2026-08-12 修正: 元コード625行は inpro(1) .le. 0 .and. inpro(2) .le. 0。
    # 旧実装は < 0 で、辺・頂点ちょうどに当たった音線（inpro = 0）を取りこぼしていた。
    if inner_product_0 <= 0 and inner_product_1 <= 0:
        collision = True

    return collision


# 外積を2つ計算し、その外積の内積を計算する
# OK
def innerproduct_from3vertexes(node, vertex_origin, vertex_1, vertex_2):
    """`vertex_origin` を基準に、面を張る 2 辺と交点までのベクトルの外積どうしの内積。

    内側判定の材料。負なら交点がその 2 辺の間にある。
    """
    # 頂点 vertex_originを基準とした面を張るベクトルとと交点までのベクトルの外積の内積を算出
    # 三角形で　頂点　origin 1 2があり　vertex_originを引き算の後ろと仮定して書いた場合

    # vertexes_origin = np.array([np.zeros(3)], [np.zeros(3)])
    # 書き方変更
    # 2026-08-12 修正: (3, 2) → (2, 3)。3 次元ベクトル 2 本を格納するので行が 2・列が 3。
    # 旧実装のままだと vertexes_toorigin[0] = vertex_1 - vertex_origin で
    # 形状 (3,) を (2,) に代入することになり ValueError。
    vertexes_toorigin = np.zeros((2, 3))

    # node_origin = np.array(np.zeros(3))

    # vertex_originを基点に三角形を考える
    vertexes_toorigin[0] = vertex_1 - vertex_origin
    vertexes_toorigin[1] = vertex_2 - vertex_origin
    node_toorigin = node - vertex_origin

    # 外積2個を計算
    cross_product_0 = np.cross(node_toorigin, vertexes_toorigin[0])
    cross_product_1 = np.cross(node_toorigin, vertexes_toorigin[1])
    # 外積2個から 内積 １つ目 を計算
    inner_product = np.dot(cross_product_0, cross_product_1)

    return inner_product


# 平面の方程式ax + by + cz + d = 0のdを算出
# 頂点一つと法線の掛け算であっている。 頂点は任意で良い。
# OK
def parameter_d(normal, vertex):
    """平面の方程式 `ax+by+cz+d=0` の定数項 `d = -n・x`。頂点はどれでもよい。"""
    # d = -np.dot(normal, vertexes[0])
    d = -np.dot(normal, vertex)
    return d


# 直線と壁面が交わるときのパラメータtを算出
# OK
def parameter_t(sound_ray, soundray_comesfrom, normal, vertexes):
    """音線と平面の交点パラメータ `t = -(n・p0 + d) / (n・v)`。

    `t > 0` なら基点から見て**前方**にある。距離そのもの（音線は単位ベクトル）。
    """
    # 平面の方程式ax + by + cz + d = 0のdを算出
    # 頂点一つと法線の掛け算であっている。 頂点は任意で良い。
    # d = -np.dot(normal, vertexes[0])
    d = parameter_d(normal, vertexes[0])

    # 直線と壁面が交わるときのパラメータtを算出
    t = np.dot(normal, soundray_comesfrom) + d
    t = -t / np.dot(normal, sound_ray)
    return t

# 元コード 388行目
# OK
def node_renew(sound_ray, soundray_comesfrom, t):
    """交点の座標 `q = p0 + t v`。次の区間の基点になる。"""
    # new_node = np.array(np.zeros(3))
    new_node = soundray_comesfrom + t * sound_ray
    return new_node
