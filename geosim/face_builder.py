"""面を張る・消すウィンドウ ― **頂点をクリックして面を作る**（2026-12-14）。

利用者の要望「3D 空間上で頂点位置を指定して、面を作るみたいなことが、
カーソル操作でできるようになったりするかな？」から作った。それまでモデルの手直しは
「画面の写しに赤線 → スクリプトで直す」か CAD に戻るかの二択で、
**面 1 枚を足す・消すだけの直し**に手間がかかっていた。

`face_editor.py`（法線・吸音材）とは**別の画面**にしてある。向こうは
「面の番号は変わらない」ことを前提に `normals.json` / `materials.json` を
面番号で持っている。こちらは面を足し引きするので番号が変わる。混ぜると
保存済みの指定が**黙って別の面に付く**。

## 約束

- ★**元の DXF は書き換えない**。保存は必ず**別名の新しい DXF**
  （`元の名前_編集_01.dxf` …連番）。計算中の版と直している版を分けるため
  （2026-12-14 利用者「版は、今計算で回しているのとは別で進める」）。
- ★`project.json` も書き換えない。新しい DXF を使うかどうかは利用者が設定で選ぶ。
- 保存する DXF は**三角形（3DFACE）＋ 元の POINT（音源・受音点）**。
  読み込み側の同一平面パッチが 1 枚の面にまとめ直すので、見た目も計算も面単位のまま。
  巻き順は**いまの法線**（自動補正・`normals.json` を当てたあと）に合わせて書く。
- ★面番号が変わるので、**元の `normals.json` / `materials.json` は新しい DXF に使えない**。
  保存のときにそう知らせる（黙って持ち越さない）。

## 点の決め方

画面は 2 次元なので、クリックだけでは奥行きが決まらない。そこで

1. **画面の上でクリックした位置にいちばん近い既存の頂点に吸い付かせる**（既定。
   壁を透かして描いているので、手前の壁ごしに奥の頂点も拾える）
2. `k` で「クリックした位置そのまま（面の上）」に切り替える
3. 左の X / Y / Z の欄に数字を入れて足す（拾った点の座標が入るので、
   「この頂点の真上 2 m」のような点は、拾ってから Z だけ直して足す）

の 3 通りを用意した。既存の頂点を使えば継ぎ目がずれない（開いた辺を作らない）。

## 操作

    クリック      点を拾う（外周を一周する順に 3 点以上）
    Enter / b     拾った点で面を張る
    BackSpace     最後の点を取り消す      Esc  拾った点を全部やめる
    k             吸着の切り替え（頂点 ⇔ クリックした位置）
    l             張る面のレイヤを、最後にクリックした面のレイヤにする
    r             枠で面を選ぶ（もう一度押すと解除）    0  選択を解除
    y             選ぶ単位（面グループ ⇔ 三角形）
    Delete / d    選んだ面を消す
    i             選んだ面の向きを反転（選択が空なら最後に張った面）
    u             元に戻す
    n             法線の矢印
    z / x / c / v 視点
    s             別名の DXF に保存して閉じる    q  保存せずに閉じる

赤い線は**自由端**（面の抜け）、橙の線は **T 字接合**（辺の分け方が違うだけ）。
面を張って赤い線が消えれば、そこは閉じた。
"""

import os

import numpy as np
import pyvista as pv

import dxf_faces
import mesh_method as mm
import read_dxffile as rd
import view_model_gui as vg
from view_model import LAYER_PALETTE

TEXT_COLOR = "#d6dae2"
SELECTED_COLOR = "#ffd166"      # 選んでいる面（face_editor と同じ色）
ADDED_COLOR = "#ffffff"         # この画面で張った面の**枠**（面の色はレイヤの色のまま）
PICK_COLOR = "#ff4fd8"          # 拾った点と、その外周の下書き
FREE_EDGE_COLOR = "#e5484d"     # 自由端（面の抜け）
TEE_EDGE_COLOR = "#f6903d"      # T 字接合
PATCH_EDGE_COLOR = "#3a4150"

# 拾った点が「同じ点」とみなされる距離 [m]（二度押しを 1 点にする）
SAME_POINT = 1.0e-6
# 4 点以上で張るとき、平面からのずれをどこまで許すか [m]。
# 読み込み側の同一平面の判定（`read_dxffile.COPLANAR_DISTANCE`）と揃える
PLANE_LIMIT = rd.COPLANAR_DISTANCE
# 三角形に割ったあとの面積が外周の面積とどれだけ違ったら「交差している」とみなすか
AREA_MISMATCH = 0.01
LABEL_LINES = 8
STATUS_LINES = 4                # 下の一言に確保する行数
STATUS_WIDTH = 20               # その 1 行に入れる文字数（全角で数えて欄に収まる幅）
CLICK_SLOP = 4                  # これ以上動いたらドラッグ（回転）とみなす [px]


def _unit(vector):
    size = float(np.linalg.norm(vector))
    return vector / size if size > 0.0 else vector


def _triangle_normal(triangle):
    v = np.asarray(triangle, dtype=float)
    return np.cross(v[1] - v[0], v[2] - v[0])


def _polygon_normal(points):
    """外周の向き（Newell の方法）。長さは面積の 2 倍。"""
    p = np.asarray(points, dtype=float)
    q = np.roll(p, -1, axis=0)
    return np.array([np.sum((p[:, 1] - q[:, 1]) * (p[:, 2] + q[:, 2])),
                     np.sum((p[:, 2] - q[:, 2]) * (p[:, 0] + q[:, 0])),
                     np.sum((p[:, 0] - q[:, 0]) * (p[:, 1] + q[:, 1]))])


def insunits_for(scale):
    """1 単位が `scale` m の図面の $INSUNITS。分からなければ None。"""
    for code, metre in rd.INSUNITS_TO_METER.items():
        if metre and np.isclose(metre, scale, rtol=1e-9, atol=0.0):
            return code
    return None


class FaceSet:
    """面（三角形）の集まりと、その足し引き。**画面を持たない**（試験はここを見る）。

    `triangles` は [(3,3) の配列, …]（単位 m。**巻き順が法線**）、
    `layers` は面ごとの DXF レイヤ名、`points` は元の図面の POINT
    [(レイヤ, (x, y, z)), …]（**図面の単位のまま**。音源・受音点を書き戻すため）。
    """

    def __init__(self, triangles, layers, points=None, unit_scale=1.0,
                 toward=None):
        self.triangles = [np.array(t, dtype=float) for t in triangles]
        self.layers = [str(name) for name in layers]
        if len(self.triangles) != len(self.layers):
            raise ValueError("面の数とレイヤの数が合いません")
        self.points = list(points or [])
        self.unit_scale = float(unit_scale)
        # 新しい面の法線を向ける先（室内の点。ふつうは 1 つ目の音源）
        self.toward = None if toward is None else np.asarray(toward, dtype=float)
        self.added = [False] * len(self.triangles)   # この画面で張った面か
        self.history = []
        self.count_added = 0
        self.count_removed = 0
        self._groups = None

    @classmethod
    def from_model(cls, model, dxf_path=None):
        """読み込んだモデルから作る。巻き順は**いまの法線**に合わせ直す。"""
        triangles = []
        for face in model.mesh:
            v = np.array(face.vertexes, dtype=float)
            if float(np.dot(_triangle_normal(v), np.asarray(face.normal))) < 0.0:
                v = v[[0, 2, 1]]
            triangles.append(v)
        layers = (list(model.face_layers)
                  if len(model.face_layers) == len(model.mesh)
                  else [face.material for face in model.mesh])
        points = dxf_faces.read_points(dxf_path) if dxf_path else []
        toward = model.source_points[0] if model.source_points else None
        return cls(triangles, layers, points=points,
                   unit_scale=model.unit_scale, toward=toward)

    # ---- 調べる --------------------------------------------------------

    def __len__(self):
        return len(self.triangles)

    @property
    def dirty(self):
        return bool(self.history)

    def normals(self):
        if not self.triangles:
            return np.zeros((0, 3))
        return np.array([_unit(_triangle_normal(t)) for t in self.triangles])

    def vertices(self, faces=None):
        """頂点の一覧（重複なし）(K,3)。`faces` を渡せばその面のものだけ。"""
        chosen = (self.triangles if faces is None
                  else [self.triangles[j] for j in faces])
        if not chosen:
            return np.zeros((0, 3))
        return np.unique(np.round(np.concatenate(chosen), 6), axis=0)

    def snap(self, point, limit=None, faces=None):
        """`point` にいちばん近い頂点。→ (頂点, 距離)。範囲外・頂点なしは (None, 距離)。"""
        vertices = self.vertices(faces)
        if not len(vertices):
            return None, float("inf")
        distance = np.linalg.norm(vertices - np.asarray(point, dtype=float), axis=1)
        nearest = int(np.argmin(distance))
        if limit is not None and distance[nearest] > float(limit):
            return None, float(distance[nearest])
        return vertices[nearest].copy(), float(distance[nearest])

    def groups(self):
        """面グループ（同一平面で連結した三角形）の番号 (M,)。"""
        if self._groups is None:
            self._groups = (rd.coplanar_groups(self.triangles, self.normals())
                            if self.triangles else np.zeros(0, dtype=np.int64))
        return self._groups

    def expand(self, faces):
        """三角形の集まりを、それを含む面グループ全体に広げる。"""
        faces = [int(j) for j in faces if 0 <= int(j) < len(self)]
        if not faces:
            return set()
        group = self.groups()
        return set(np.nonzero(np.isin(group, group[faces]))[0].tolist())

    def covered(self, point, tolerance=1.0e-4):
        """`point` がいまある面の上に乗っているか（二重に張るのを止めるため）。

        ★「同じ 3 点の三角形があるか」では足りない。四角形は対角線の引き方が
        2 通りあり、同じ場所でも違う三角形になる（重なった面が黙って出来る）。
        """
        if not self.triangles:
            return False
        point = np.asarray(point, dtype=float)
        t = np.asarray(self.triangles)
        a, u, v = t[:, 0], t[:, 1] - t[:, 0], t[:, 2] - t[:, 0]
        normal = np.cross(u, v)
        size = np.linalg.norm(normal, axis=1)
        ok = size > 1.0e-12
        w = point - a
        distance = np.abs(np.einsum("ij,ij->i", normal, w)) / np.where(ok, size, 1.0)
        uu = np.einsum("ij,ij->i", u, u)
        uv = np.einsum("ij,ij->i", u, v)
        vv = np.einsum("ij,ij->i", v, v)
        wu = np.einsum("ij,ij->i", w, u)
        wv = np.einsum("ij,ij->i", w, v)
        det = np.where(ok, uu * vv - uv * uv, 1.0)
        s = (wu * vv - wv * uv) / det
        r = (wv * uu - wu * uv) / det
        inside = (s >= -1e-9) & (r >= -1e-9) & (s + r <= 1.0 + 1e-9)
        return bool(np.any(ok & (distance <= tolerance) & inside))

    def area(self, faces=None):
        chosen = range(len(self)) if faces is None else faces
        return float(sum(0.5 * np.linalg.norm(_triangle_normal(self.triangles[j]))
                         for j in chosen))

    def edge_report(self):
        """開いた辺。→ {"free": 自由端の線分, "tee": T 字接合の線分}

        自由端だけが本当の穴（`read_dxffile.uncovered_open_edges` と同じ判定）。
        """
        if not self.triangles:
            return {"free": [], "tee": []}
        opened = rd.open_edge_segments(self.triangles)
        free = rd.uncovered_open_edges(self.triangles)
        free_keys = {(tuple(np.round(a, 6)), tuple(np.round(b, 6))) for a, b in free}
        free_keys |= {(b, a) for a, b in free_keys}
        tee = [(a, b) for a, b in opened
               if (tuple(np.round(a, 6)), tuple(np.round(b, 6))) not in free_keys]
        return {"free": list(free), "tee": tee}

    # ---- 直す ----------------------------------------------------------

    def _touch(self):
        self._groups = None

    def add_polygon(self, points, layer, toward=None):
        """外周の点（一周する順）から面を張る。→ 足した三角形の番号のリスト

        張れないときは**理由を付けて `ValueError`**（黙って変な面を作らない）。
        向きは `toward`（無ければ `self.toward`）の側。どちらも無ければ拾った順のまま。
        """
        ring = []
        for point in points:
            point = np.asarray(point, dtype=float)[:3]
            if ring and np.linalg.norm(point - ring[-1]) <= SAME_POINT:
                continue
            ring.append(point)
        if len(ring) > 1 and np.linalg.norm(ring[0] - ring[-1]) <= SAME_POINT:
            ring.pop()
        if len(ring) < 3:
            raise ValueError("点が 3 つ要ります（同じ点は 1 つに数えます）")
        for a in range(len(ring)):
            for b in range(a + 1, len(ring)):
                if np.linalg.norm(ring[a] - ring[b]) <= SAME_POINT:
                    raise ValueError(f"{a + 1} 点目と {b + 1} 点目が同じ場所です。"
                                     "外周を一周する順に 1 回ずつ拾ってください")
        error = dxf_faces.plane_error([tuple(p) for p in ring])
        if error > PLANE_LIMIT:
            raise ValueError(f"点が同じ平面に乗っていません（ずれ {error * 1000:.1f} mm）。"
                             "3 点ずつに分けて張ってください")
        normal = _polygon_normal(ring)
        outline_area = 0.5 * float(np.linalg.norm(normal))
        if outline_area <= 1.0e-12:
            # 外周の面積が 0 でも、点が広がっていれば「8 の字」に交差している
            spread = max(float(np.linalg.norm(np.cross(ring[a] - ring[0],
                                                       ring[b] - ring[0])))
                         for a in range(1, len(ring)) for b in range(a + 1, len(ring)))
            if spread > 1.0e-12:
                raise ValueError("外周が交差しています。"
                                 "点を外周を一周する順に拾い直してください")
            raise ValueError("点が一直線に並んでいて、面になりません")
        pieces, info = rd.triangulate_polygon(ring)
        pieces = [np.array(t, dtype=float) for t in pieces
                  if np.linalg.norm(_triangle_normal(t)) > 1.0e-12]
        if not pieces or info.get("failed"):
            raise ValueError("この外周は三角形に割れませんでした。"
                             "点の順番（外周を一周する順）を確かめてください")
        pieces_area = sum(0.5 * float(np.linalg.norm(_triangle_normal(t)))
                          for t in pieces)
        if abs(pieces_area - outline_area) > AREA_MISMATCH * outline_area:
            raise ValueError("外周が交差しています。"
                             "点を外周を一周する順に拾い直してください")

        target = self.toward if toward is None else np.asarray(toward, dtype=float)
        direction = _unit(normal)
        if target is None:
            # 音源の無い図面：まず**隣の面の巻き順**に合わせ、隣が無ければ囲まれ具合で決める
            vote = self._neighbour_vote(ring)
            if vote < 0:
                direction = -direction
            elif vote == 0:
                target = self._inside_hint(ring, direction)
        if target is not None:
            centre = np.mean(ring, axis=0)
            if float(np.dot(direction, target - centre)) < 0.0:
                direction = -direction
        oriented = []
        for piece in pieces:
            if self.covered(piece.mean(axis=0)):
                raise ValueError("同じ場所にすでに面があります")
            if float(np.dot(_triangle_normal(piece), direction)) < 0.0:
                piece = piece[[0, 2, 1]]
            oriented.append(piece)

        first = len(self.triangles)
        self.triangles += oriented
        self.layers += [str(layer)] * len(oriented)
        self.added += [True] * len(oriented)
        self.history.append(("add", len(oriented)))
        self.count_added += len(oriented)
        self._touch()
        return list(range(first, first + len(oriented)))

    def _neighbour_vote(self, ring):
        """隣の面の巻き順から、拾った順のままでよいか。→ +1 そのまま / -1 逆 / 0 分からない

        向きの揃った面どうしは、**共有する辺を互いに逆向きにたどる**。
        いまある面が外周の辺を「拾った順と同じ向き」にたどっていれば、新しい面は逆にする。
        穴をふさぐときは周りの面が必ず隣にあるので、これがいちばん確か
        （穴のそばでは「囲まれ具合」は表も裏もほぼ同じになり、当てにならない）。
        """
        def key(point):
            return tuple(np.round(np.asarray(point, dtype=float), 6))

        wanted = {}
        for a in range(len(ring)):
            wanted[(key(ring[a]), key(ring[(a + 1) % len(ring)]))] = True
        same = opposite = 0
        for triangle in self.triangles:
            k = [key(p) for p in triangle]
            for a in range(3):
                edge = (k[a], k[(a + 1) % 3])
                if edge in wanted:
                    same += 1
                elif (edge[1], edge[0]) in wanted:
                    opposite += 1
        if same == opposite:
            return 0
        return 1 if opposite > same else -1

    def _inside_hint(self, ring, direction):
        """音源が無い図面で、新しい面の「室内側」を当てる。→ 室内側の点 | None

        面の重心から両側へ少し離れた 2 点のうち、**いまある面に囲まれている側**
        （`read_dxffile.encloses_point`。全方向へレイを飛ばして当たる割合）を室内とみなす。
        差が付かなければ None（拾った順のまま。`i` で直せる）。
        """
        if not self.triangles:
            return None
        centre = np.mean(ring, axis=0)
        points = np.concatenate(self.triangles)
        step = 0.02 * float(np.linalg.norm(points.max(axis=0) - points.min(axis=0)))
        try:
            plus = rd.encloses_point(self.triangles, centre + direction * step)
            minus = rd.encloses_point(self.triangles, centre - direction * step)
        except Exception as error:      # 判定できなくても張ること自体は続ける
            print(f"[face_builder] 室内側を判定できませんでした"
                  f"（{type(error).__name__}: {error}）。拾った順の向きにします")
            return None
        if abs(plus - minus) < 0.05:
            return None
        return centre + direction * step * (1.0 if plus > minus else -1.0)

    def remove(self, faces):
        """面を消す。→ 消した枚数"""
        faces = sorted({int(j) for j in faces if 0 <= int(j) < len(self)})
        if not faces:
            return 0
        kept = [(j, self.triangles[j], self.layers[j], self.added[j]) for j in faces]
        for j in reversed(faces):
            del self.triangles[j], self.layers[j], self.added[j]
        self.history.append(("remove", kept))
        self.count_removed += len(faces)
        self._touch()
        return len(faces)

    def flip(self, faces):
        """面の向き（巻き順）を反転する。→ 反転した枚数"""
        faces = sorted({int(j) for j in faces if 0 <= int(j) < len(self)})
        for j in faces:
            self.triangles[j] = self.triangles[j][[0, 2, 1]]
        if faces:
            self.history.append(("flip", faces))
            self._touch()
        return len(faces)

    def undo(self):
        """直前の操作を取り消す。→ 何を取り消したかの一言（無ければ None）"""
        if not self.history:
            return None
        kind, data = self.history.pop()
        if kind == "add":
            del self.triangles[-data:], self.layers[-data:], self.added[-data:]
            self.count_added -= data
            message = f"張った面（三角形 {data} 枚）を取り消しました"
        elif kind == "remove":
            for j, triangle, layer, added in data:
                self.triangles.insert(j, triangle)
                self.layers.insert(j, layer)
                self.added.insert(j, added)
            self.count_removed -= len(data)
            message = f"消した面（三角形 {len(data)} 枚）を戻しました"
        else:
            for j in data:
                self.triangles[j] = self.triangles[j][[0, 2, 1]]
            message = f"向きの反転（{len(data)} 枚）を取り消しました"
        self._touch()
        return message

    # ---- 保存 ----------------------------------------------------------

    def save(self, path):
        """**新しい DXF** に書く（3DFACE ＋ 元の POINT）。→ 書いたパス

        ★すでにあるファイルには書かない（元の図面・前の版を上書きしないため）。
        """
        if os.path.exists(path):
            raise FileExistsError(f"すでにあるので書きません: {path}")
        if not self.triangles:
            raise ValueError("面が 1 枚もありません。保存しません")
        insunits = insunits_for(self.unit_scale)
        if insunits is None:
            # 図面の単位を $INSUNITS で表せない。m に直して書く（POINT も同じく直す）
            insunits, divide, point_scale = 6, 1.0, self.unit_scale
        else:
            divide, point_scale = self.unit_scale, 1.0
        triangles = [(layer, tuple(tuple(p / divide) for p in triangle))
                     for layer, triangle in zip(self.layers, self.triangles)]
        points = [(layer, tuple(float(c) * point_scale for c in xyz))
                  for layer, xyz in self.points]
        return dxf_faces.write_faces_dxf(path, [], insunits=insunits,
                                         triangles=triangles, points=points)


def next_save_path(dxf_path):
    """`元の名前_編集_01.dxf` … まだ無い連番のパス（元と同じフォルダ）。"""
    folder = os.path.dirname(os.path.abspath(dxf_path))
    stem = os.path.splitext(os.path.basename(dxf_path))[0]
    # 編集した版をさらに編集しても `_編集_01_編集_01` と伸びないようにする
    head, _, tail = stem.rpartition("_編集_")
    if head and tail.isdigit():
        stem = head
    return vg.next_free_path(folder, stem + "_編集", suffix=".dxf")


def stale_face_files(dxf_path):
    """面番号で持っている指定のうち、このフォルダにあるもの（新しい DXF には使えない）。"""
    folder = os.path.dirname(os.path.abspath(dxf_path))
    return [name for name in ("normals.json", "materials.json")
            if os.path.exists(os.path.join(folder, name))]


# ---- 画面 -------------------------------------------------------------------

def layer_colour_map(names, layer_colors=None):
    """レイヤ名 → 色。**確認用の HTML（`view_model.build_payload`）と同じ決め方**。

    名前順に `LAYER_PALETTE` を配り、`layer_colors`（{レイヤ名: "#RRGGBB"}）に
    あるレイヤはその色にする。★レイヤ名が「指定の名前＋`_`＋何か」
    （例：材料名のあとに階・方位を付けた `RC_1F_西`）なら、いちばん長く一致する
    指定の色を使う（材料別の図面と階方位別の図面で同じ色になるように）。
    """
    names = sorted(names)
    colours = {name: LAYER_PALETTE[k % len(LAYER_PALETTE)]
               for k, name in enumerate(names)}
    given = {str(key): "#" + str(value).lstrip("#")
             for key, value in (layer_colors or {}).items()}
    for name in names:
        if name in given:
            colours[name] = given[name]
            continue
        heads = [key for key in given if name.startswith(key + "_")]
        if heads:
            colours[name] = given[max(heads, key=len)]
    return colours


def _hex_to_rgb(code):
    code = code.lstrip("#")
    return np.array([int(code[i:i + 2], 16) for i in (0, 2, 4)], dtype=np.uint8)


def _line_mesh(segments):
    points = np.array([p for a, b in segments for p in (a, b)], dtype=float)
    lines = np.hstack([[2, 2 * i, 2 * i + 1] for i in range(len(segments))])
    return pv.PolyData(points, lines=lines.astype(np.int64))


class FaceBuilder:
    """`FaceSet` を画面に出して、クリックで面を張る・枠で選んで消す。"""

    def __init__(self, faces, dxf_path=None, title="面の編集",
                 source_points=(), receiver_points=(), layer_colors=None):
        self.faces = faces
        self.dxf_path = dxf_path
        self.title = title
        self.source_points = [np.asarray(p, dtype=float) for p in source_points]
        self.receiver_points = [np.asarray(p, dtype=float) for p in receiver_points]
        # レイヤの一覧は開いたときのもので固定する（新しいレイヤ名は作れない）
        self.layer_names = sorted(set(faces.layers))
        if not self.layer_names:
            raise ValueError("面が 1 枚もありません。面の編集は開けません")
        # ★色は**確認用の HTML（`view_model.py`）と同じ決め方**（2026-12-14 ユーザー要望
        #   「表示の仕方も今までの html と同じ配色で」）：名前順に配り、指定があれば上書き
        self.layer_colour = layer_colour_map(self.layer_names, layer_colors)
        self.build_layer = 0            # 張る面のレイヤ（`layer_names` の番号）
        self.picked = []                # 拾った点
        self.selection = set()
        self.by_group = True
        self.snap_to_vertex = True
        points = np.concatenate(faces.triangles)
        self.lo, self.hi = points.min(axis=0), points.max(axis=0)
        self.diagonal = float(np.linalg.norm(self.hi - self.lo))
        self.snap_limit = float(min(1.0, max(0.05, 0.05 * self.diagonal)))
        self.entry = [float(c) for c in (self.lo + self.hi) / 2.0]   # X / Y / Z の欄
        self.last_layer = None          # 最後にクリックした面のレイヤ
        self.last_added = []
        self.show_normals = False
        self.saved_path = None

        self.plotter = None
        self.panel = None
        self.registry = {}
        self.extra = {}                 # 重ねて描くもの（名前 → actor）
        self.label = None
        self.status = None
        self.entry_controls = []
        self.layer_control = None
        self._press = None
        self._pending = None
        self._renderer = None
        self.snap_pixels = 14.0         # 画面の上で頂点に吸い付く範囲 [px]

    # ---- 状態の表示 ----------------------------------------------------

    def _say(self, message, kind="ok"):
        print(f"[face_builder] {message}")
        if self.status is not None:
            # `reserve_text` は切り詰めも折り返しもしないので、こちらで折る
            lines = [message[i:i + STATUS_WIDTH]
                     for i in range(0, len(message), STATUS_WIDTH)]
            vg.set_actor_text(self.status, "\n".join(lines[:STATUS_LINES]))
        if self.plotter is not None and kind == "error":
            try:
                vg.notice(self.plotter, message, kind="error")
            except Exception:
                pass
        if self.plotter is not None:
            self.plotter.render()

    def _notice(self, message, kind="ok"):
        self._say(message, kind)

    def _refresh_label(self, report):
        if self.label is None:
            return
        faces = self.faces
        lines = [f"面 {len(faces)} 枚（三角形） {faces.area():.1f} m2",
                 f"自由端 {len(report['free'])} 本"
                 + ("（閉）" if not report["free"] else "")
                 + f" / T字 {len(report['tee'])} 本",
                 f"張った {faces.count_added} 枚 / 消した {faces.count_removed} 枚"
                 + ("（未保存）" if faces.dirty else ""),
                 f"張るレイヤ: {self.build_layer + 1} "
                 f"{self.layer_names[self.build_layer]}"[:30],
                 "吸着: " + (f"頂点（{self.snap_pixels:.0f} px 以内）"
                           if self.snap_to_vertex else "クリックした位置"),
                 f"拾った点 {len(self.picked)} 個"
                 + ("（Enter で張る）" if len(self.picked) >= 3 else "")]
        if self.selection:
            lines.append(f"選択 {len(self.selection)} 枚 "
                         f"{faces.area(sorted(self.selection)):.1f} m2")
        vg.set_actor_text(self.label, "\n".join(lines[:LABEL_LINES]))

    # ---- 描く ----------------------------------------------------------

    def _colours(self):
        colours = np.zeros((len(self.faces), 3), dtype=np.uint8)
        for j, layer in enumerate(self.faces.layers):
            colours[j] = _hex_to_rgb(self.layer_colour.get(layer, "#8b929e"))
        if self.selection:
            colours[sorted(self.selection)] = _hex_to_rgb(SELECTED_COLOR)
        return colours

    def _surface(self, faces, colours):
        if not len(faces):
            return pv.PolyData()
        points = np.concatenate([self.faces.triangles[j] for j in faces])
        cells = np.hstack([[3, 3 * i, 3 * i + 1, 3 * i + 2]
                           for i in range(len(faces))])
        surface = pv.PolyData(points, faces=cells.astype(np.int64))
        surface.cell_data["face_id"] = np.asarray(faces, dtype=np.int64)
        surface.cell_data["rgb"] = colours[faces]
        # ★描き直しでデータを差し替えるので、**色の配列を「使う配列」に指名しておく**。
        #   忘れると差し替えたあとの面が真っ黒になる（2026-12-14 試し撮りで発覚）
        surface.set_active_scalars("rgb", preference="cell")
        return surface

    def _outline(self, faces, labels):
        if not len(faces):
            return pv.PolyData()
        triangles = np.array([self.faces.triangles[j] for j in faces])
        normals = self.faces.normals()[faces]
        segments = rd.patch_outline_segments(triangles, normals, labels=labels[faces])
        if not len(segments):
            return pv.PolyData()
        return _line_mesh([(a, b) for a, b in segments])

    def _overlay(self, name, mesh, **style):
        """重ねて描くものを差し替える（無ければ消すだけ）。"""
        old = self.extra.pop(name, None)
        if old is not None:
            self.plotter.remove_actor(old, render=False)
        if mesh is None or mesh.n_points == 0:
            return
        self.extra[name] = self.plotter.add_mesh(mesh, pickable=False,
                                                 reset_camera=False, **style)

    def rebuild(self, render=True):
        """面を足し引きしたあとに、全部を描き直す。"""
        faces = self.faces
        colours = self._colours()
        layer_of = np.array([self.layer_names.index(name) if name in self.layer_colour
                             else -1 for name in faces.layers], dtype=np.int64)
        labels = (mm.coplanar_patches([tuple(t) for t in faces.triangles],
                                      faces.normals(), faces.layers)
                  if len(faces) else np.zeros(0, dtype=np.int64))
        labels = np.asarray(labels)
        for k, name in enumerate(self.layer_names):
            members = np.nonzero(layer_of == k)[0]
            entry = self.registry[name]
            entry["face"].mapper.SetInputData(self._surface(members, colours))
            if entry["edge"] is not None:
                entry["edge"].mapper.SetInputData(self._outline(members, labels))
        self._draw_edges_and_picks(render=False)
        if render:
            self.plotter.render()

    def _draw_edges_and_picks(self, render=True):
        report = self.faces.edge_report()
        self._overlay("free", _line_mesh(report["free"]) if report["free"] else None,
                      color=FREE_EDGE_COLOR, line_width=4, lighting=False,
                      render_lines_as_tubes=True)
        self._overlay("tee", _line_mesh(report["tee"]) if report["tee"] else None,
                      color=TEE_EDGE_COLOR, line_width=2, lighting=False)
        self._draw_added()
        self._draw_picks()
        self._draw_selection()
        self._draw_normals()
        self._refresh_label(report)
        if render:
            self.plotter.render()

    def _draw_picks(self):
        if not self.picked:
            self._overlay("pick_points", None)
            self._overlay("pick_lines", None)
            return
        points = np.array(self.picked)
        self._overlay("pick_points", pv.PolyData(points), color=PICK_COLOR,
                      point_size=14, render_points_as_spheres=True, lighting=False)
        if len(points) >= 2:
            ring = list(points) + ([points[0]] if len(points) >= 3 else [])
            self._overlay("pick_lines",
                          _line_mesh(list(zip(ring[:-1], ring[1:]))),
                          color=PICK_COLOR, line_width=3, lighting=False)
        else:
            self._overlay("pick_lines", None)

    def _draw_selection(self):
        if not self.selection:
            self._overlay("selection", None)
            return
        chosen = np.array(sorted(self.selection))
        triangles = np.array([self.faces.triangles[j] for j in chosen])
        segments = rd.patch_outline_segments(
            triangles, self.faces.normals()[chosen],
            labels=np.zeros(len(chosen), dtype=np.int64))
        self._overlay("selection",
                      _line_mesh([(a, b) for a, b in segments]) if len(segments) else None,
                      color=SELECTED_COLOR, line_width=4, lighting=False,
                      render_lines_as_tubes=True)

    def _draw_added(self):
        """この画面で張った面を白い枠で囲む（面の色はレイヤの色のままにする）。"""
        chosen = np.array([j for j, flag in enumerate(self.faces.added) if flag],
                          dtype=np.int64)
        if not len(chosen):
            self._overlay("added", None)
            return
        triangles = np.array([self.faces.triangles[j] for j in chosen])
        segments = rd.patch_outline_segments(
            triangles, self.faces.normals()[chosen],
            labels=np.zeros(len(chosen), dtype=np.int64))
        self._overlay("added",
                      _line_mesh([(a, b) for a, b in segments]) if len(segments) else None,
                      color=ADDED_COLOR, line_width=3, lighting=False)

    def _draw_normals(self):
        if not self.show_normals or not len(self.faces):
            self._overlay("normals", None)
            return
        # 張った面と選んだ面だけに立てる（全部に立てると読めない）
        chosen = sorted(set(self.selection)
                        | {j for j, flag in enumerate(self.faces.added) if flag})
        if not chosen:
            self._overlay("normals", None)
            return
        cloud = pv.PolyData(np.array([self.faces.triangles[j].mean(axis=0)
                                      for j in chosen]))
        cloud["vector"] = self.faces.normals()[chosen]
        self._overlay("normals",
                      cloud.glyph(orient="vector", scale=False,
                                  factor=self.diagonal * 0.08,
                                  geom=pv.Arrow(tip_length=0.3, shaft_radius=0.02,
                                                tip_radius=0.07)),
                      color=PICK_COLOR, lighting=False)

    # ---- 点を拾う ------------------------------------------------------

    def _visible_faces(self):
        hidden = {name for name, entry in self.registry.items()
                  if entry.get("visible") is False}
        if not hidden:
            return None
        return [j for j, name in enumerate(self.faces.layers) if name not in hidden]

    def add_point(self, point, snapped=None):
        point = np.asarray(point, dtype=float)[:3]
        if any(np.linalg.norm(point - p) <= SAME_POINT for p in self.picked):
            self._say("その点はもう拾ってあります")
            return False
        self.picked.append(point)
        self.entry = [float(c) for c in point]
        for control, value in zip(self.entry_controls, self.entry):
            control["show"](value)
            control["value"] = value
        how = "" if snapped is None else f"（頂点へ {snapped * 1000:.0f} mm 寄せた）"
        self._say(f"{len(self.picked)} 点目 "
                  f"({point[0]:.3f}, {point[1]:.3f}, {point[2]:.3f}){how}")
        self._draw_edges_and_picks()
        return True

    def _snap_on_screen(self, x, y):
        """画面の上で (x, y) にいちばん近い頂点。→ (頂点, 画面での距離 px) | (None, 距離)

        ★**3 次元の距離でなく画面の上の距離**で選ぶ。壁を透かして描いているので、
        クリックした位置にある面（手前の壁）と、狙った頂点（奥の面）が別のことが多い。
        同じ画素に重なる頂点があれば、手前のものを取る。
        """
        vertices = self.faces.vertices(self._visible_faces())
        renderer = self._renderer
        if renderer is None or not len(vertices):
            return None, float("inf")
        camera = renderer.GetActiveCamera()
        matrix = camera.GetCompositeProjectionTransformMatrix(
            renderer.GetTiledAspectRatio(), -1.0, 1.0)
        m = np.array([[matrix.GetElement(i, j) for j in range(4)] for i in range(4)])
        clip = np.c_[vertices, np.ones(len(vertices))] @ m.T
        front = clip[:, 3] > 1.0e-9
        if not np.any(front):
            return None, float("inf")
        width, height = renderer.GetRenderWindow().GetSize()
        x0, y0, x1, y1 = renderer.GetViewport()
        ndc = clip[:, :2] / np.where(front, clip[:, 3], 1.0)[:, None]
        px = (x0 + (ndc[:, 0] + 1.0) / 2.0 * (x1 - x0)) * width
        py = (y0 + (ndc[:, 1] + 1.0) / 2.0 * (y1 - y0)) * height
        distance = np.where(front, np.hypot(px - x, py - y), np.inf)
        nearest = float(distance.min())
        if nearest > self.snap_pixels:
            return None, nearest
        close = np.nonzero(distance <= nearest + 2.0)[0]
        chosen = close[np.argmin(clip[close, 3])]      # 重なっていれば手前
        return vertices[chosen].copy(), nearest

    def click(self, position, face_id=None, screen=None):
        """3D の側をクリックした。

        `position` は当たった面の上の点（何にも当たらなければ None）、`face_id` は
        当たった面、`screen` は画面の座標。`screen` が無いとき（試験など）は
        3 次元の距離で頂点を探す。
        """
        if face_id is not None and 0 <= face_id < len(self.faces):
            self.last_layer = self.faces.layers[face_id]
        if not self.snap_to_vertex:
            if position is None:
                self._say("面の上でクリックしてください（何もない所は拾えません）")
                return False
            return self.add_point(position)
        if screen is not None:
            vertex, pixels = self._snap_on_screen(*screen)
            if vertex is None:
                self._say(f"近くに頂点がありません（いちばん近い頂点まで {pixels:.0f} px）。"
                          "頂点の近くを押すか、k で吸着を切り替えてください")
                return False
            return self.add_point(vertex)
        if position is None:
            return False
        vertex, distance = self.faces.snap(position, limit=self.snap_limit,
                                           faces=self._visible_faces())
        if vertex is None:
            self._say(f"近くに頂点がありません（いちばん近い頂点まで {distance:.2f} m）。"
                      "頂点の近くを押すか、k で吸着を切り替えてください")
            return False
        return self.add_point(vertex, snapped=distance)

    def add_entry_point(self):
        """X / Y / Z の欄の座標を点に足す。"""
        return self.add_point(np.array(self.entry, dtype=float))

    def pop_point(self):
        if self.picked:
            self.picked.pop()
            self._say(f"最後の点を取り消しました（残り {len(self.picked)} 点）")
            self._draw_edges_and_picks()

    def clear_points(self):
        if self.picked:
            self.picked = []
            self._say("拾った点をやめました")
            self._draw_edges_and_picks()

    # ---- 面を張る・消す ------------------------------------------------

    def make_face(self):
        if len(self.picked) < 3:
            self._say("点が 3 つ要ります（面の頂点をクリックして拾ってください）",
                      kind="error")
            return False
        layer = self.layer_names[self.build_layer]
        try:
            created = self.faces.add_polygon(self.picked, layer)
        except ValueError as error:
            self._say(f"張れません：{error}", kind="error")
            return False
        self.last_added = created
        self.picked = []
        self.selection = set()
        self.rebuild(render=False)
        report = self.faces.edge_report()
        self._say(f"面を張りました（レイヤ {layer}、{self.faces.area(created):.2f} m2、"
                  f"自由端は残り {len(report['free'])} 本）")
        return True

    def delete_selection(self):
        if not self.selection:
            self._say("消す面が選ばれていません（r で枠を出して囲んでください）",
                      kind="error")
            return False
        area = self.faces.area(sorted(self.selection))
        count = self.faces.remove(self.selection)
        self.selection = set()
        self.last_added = []
        self.rebuild(render=False)
        self._say(f"面を消しました（三角形 {count} 枚、{area:.2f} m2）。u で戻せます")
        return True

    def flip_selection(self):
        target = sorted(self.selection) or [j for j in self.last_added
                                            if j < len(self.faces)]
        if not target:
            self._say("反転する面がありません（面を選ぶか、張った直後に押してください）",
                      kind="error")
            return False
        self.faces.flip(target)
        self.show_normals = True
        self.rebuild(render=False)
        self._say(f"{len(target)} 枚の向きを反転しました（矢印が法線です）")
        return True

    def undo(self):
        message = self.faces.undo()
        if message is None:
            self._say("戻せる操作がありません")
            return False
        self.selection = set()
        self.last_added = []
        self.rebuild(render=False)
        self._say(message)
        return True

    def select(self, faces):
        faces = {int(j) for j in faces if 0 <= int(j) < len(self.faces)}
        if self.by_group:
            faces = self.faces.expand(faces)
        self.selection |= faces
        self.rebuild(render=False)
        self._say(f"{len(self.selection)} 枚を選んでいます（Delete で消す / i で反転）")

    def clear_selection(self):
        self.selection = set()
        self.rebuild(render=False)
        self._say("選択を解除しました")

    def toggle_unit(self):
        self.by_group = not self.by_group
        self._say("選ぶ単位: " + ("面グループ" if self.by_group else "三角形"))

    def toggle_snap(self):
        self.snap_to_vertex = not self.snap_to_vertex
        self._say("吸着: " + ("いちばん近い頂点" if self.snap_to_vertex
                             else "クリックした位置そのまま（面の上）"))
        self._draw_edges_and_picks()

    def toggle_normals(self):
        self.show_normals = not self.show_normals
        self._draw_edges_and_picks()

    def set_build_layer(self, value):
        self.build_layer = max(0, min(len(self.layer_names) - 1,
                                      int(round(float(value))) - 1))
        self._draw_edges_and_picks()

    def use_clicked_layer(self):
        if self.last_layer not in self.layer_colour:
            self._say("まだ面をクリックしていません", kind="error")
            return
        index = self.layer_names.index(self.last_layer)
        if self.layer_control is not None:
            self.layer_control["set"](index + 1)
        self.set_build_layer(index + 1)
        self._say(f"張る面のレイヤを『{self.last_layer}』にしました")

    # ---- 保存 ----------------------------------------------------------

    def save(self, path=None):
        """別名の DXF に書く。→ 書いたパス（書かなければ None）"""
        if not self.faces.dirty:
            self._say("変更がないので保存しません")
            return None
        if path is None:
            if not self.dxf_path:
                self._say("元の DXF が分からないので保存先を決められません", kind="error")
                return None
            path = next_save_path(self.dxf_path)
        self.saved_path = self.faces.save(path)
        report = self.faces.edge_report()
        print(f"[face_builder] 保存しました: {self.saved_path}")
        print(f"[face_builder]   三角形 {len(self.faces)} 枚 / "
              f"自由端 {len(report['free'])} 本 / T字 {len(report['tee'])} 本")
        if self.dxf_path:
            print(f"[face_builder]   元の図面はそのままです: {self.dxf_path}")
            stale = stale_face_files(self.dxf_path)
            if stale:
                print(f"[face_builder] ★注意: {' / '.join(stale)} は面番号で指定を"
                      "持っています。新しい DXF は面番号が変わるので、"
                      "そのままでは使えません（新しい DXF で面の確認をやり直してください）")
        return self.saved_path

    def _save_and_close(self):
        try:
            self.save()
        except Exception as error:
            self._say(f"保存できません：{type(error).__name__}: {error}", kind="error")
            return
        self.plotter.close()

    # ---- ウィンドウ ----------------------------------------------------

    def _watch_clicks(self):
        """左クリック（押して動かさずに離す）を拾う。ドラッグは回転なので触らない。"""
        interactor = getattr(getattr(self.plotter, "iren", None), "interactor", None)
        if interactor is None:
            return
        from vtkmodules.vtkRenderingCore import vtkCellPicker
        picker = vtkCellPicker()
        picker.SetTolerance(0.0005)
        # ★3D 側のレンダラを名指しする（左の欄を作ったあとは、そちらが
        #   「選ばれているレンダラ」になっていることがある）
        if self.panel is not None:
            self.panel._model()
        renderer = self.plotter.renderer

        def on_press(caller, _event):
            self._press = caller.GetEventPosition()

        def on_release(caller, _event):
            # ★ここでは**覚えるだけ**。受け身の見張りの中で描画を足すと VTK が
            #   「Passive observer should not call AddObserver…」と警告する
            x, y = caller.GetEventPosition()
            start, self._press = self._press, None
            if start is None or abs(x - start[0]) + abs(y - start[1]) > CLICK_SLOP:
                return
            self._pending = (int(x), int(y))

        def flush(*_):
            if self._pending is None:
                return
            (x, y), self._pending = self._pending, None
            if self.panel is not None and x <= self.panel.width:
                return                      # 左の欄のクリックは欄のもの
            if self.panel is not None and self.panel._editing is not None:
                return                      # 数字を打っている最中
            position, face_id = None, None
            if picker.Pick(x, y, 0, renderer) and picker.GetCellId() >= 0:
                position = np.array(picker.GetPickPosition(), dtype=float)
                data = picker.GetDataSet()
                found = (pv.wrap(data).cell_data.get("face_id")
                         if data is not None else None)
                if found is not None and picker.GetCellId() < len(found):
                    face_id = int(found[picker.GetCellId()])
            self.click(position, face_id, screen=(x, y))

        # 左の欄のクリック（優先度 10）より後に見る
        interactor.AddObserver("LeftButtonPressEvent", on_press, 5.0)
        tag = interactor.AddObserver("LeftButtonReleaseEvent", on_release, 5.0)
        # ★★「離した」は**受け身の見張り**にしないと届かない（2026-12-14 に模擬操作で発覚）。
        #   VTK の回転の操作は、押した瞬間にマウスの出来事を独り占めする（GrabFocus）。
        #   以後の「動かした」「離した」は他の見張りに配られないが、
        #   受け身（passive）の見張りにだけは先に配られる
        command = interactor.GetCommand(tag)
        if command is not None:
            command.PassiveObserverOn()
        # 保留したクリックは、回転の操作が終わった合図で処理する。
        # 合図が来ない操作形式に備えて、次にマウスが動いたときにも見る
        style = interactor.GetInteractorStyle()
        if style is not None:
            style.AddObserver("EndInteractionEvent", flush)
        interactor.AddObserver("MouseMoveEvent", flush, 5.0)
        self._renderer = renderer

    def _rubber_band(self, picked):
        if picked is None:
            return
        blocks = list(picked) if isinstance(picked, pv.MultiBlock) else [picked]
        ids = []
        for block in blocks:
            if block is None or block.n_cells == 0:
                continue
            found = block.cell_data.get("face_id")
            if found is not None:
                ids.append(np.asarray(found).ravel())
        if not ids:
            self._say("枠の中に面がありませんでした")
            return
        self.select(np.concatenate(ids))

    def show(self, off_screen=False, screenshot=None, window_size=(1280, 860),
             opacity=0.55, panel=None):
        """ウィンドウを開く。保存した DXF のパス（保存しなければ None）を返す。"""
        want_panel = (not off_screen) if panel is None else bool(panel)
        self.plotter, panel = vg.make_plotter(self.title, window_size, off_screen,
                                              panel=want_panel, screen="builder")
        self.panel = panel
        font = vg.japanese_font()

        faces = self.faces
        colours = self._colours()
        labels = np.asarray(mm.coplanar_patches([tuple(t) for t in faces.triangles],
                                                faces.normals(), faces.layers))
        self.registry = {}
        for name in self.layer_names:
            members = np.array([j for j, layer in enumerate(faces.layers)
                                if layer == name], dtype=np.int64)
            actor = self.plotter.add_mesh(
                self._surface(members, colours), scalars="rgb", rgb=True,
                show_scalar_bar=False, show_edges=False, opacity=opacity,
                backface_params={"opacity": opacity * vg.BACKFACE_OPACITY_RATIO})
            outline = self._outline(members, labels)
            edge_actor = None
            if outline.n_points:
                edge_actor = self.plotter.add_mesh(outline, color=PATCH_EDGE_COLOR,
                                                   line_width=2, lighting=False,
                                                   pickable=False)
            self.registry[name] = {"face": actor, "edge": edge_actor, "arrow": None,
                                   "colour": self.layer_colour[name],
                                   "opacity": opacity, "visible": True}
        vg._attach(self.plotter, "geosim_layers", self.registry)
        vg._attach(self.plotter, "geosim_panel", panel)

        radius = self.diagonal * 0.012
        for points, colour in [(self.source_points, "#ff5f5f"),
                               (self.receiver_points, "#4dd0a0")]:
            for point in points:
                self.plotter.add_mesh(pv.Sphere(radius=radius, center=point),
                                      color=colour, lighting=False, pickable=False)
        self.plotter.add_axes(color=TEXT_COLOR)
        self.plotter.show_bounds(grid="back", location="outer", ticks="outside",
                                 font_size=9, color="#7f8794", xtitle="X [m]",
                                 ytitle="Y [m]", ztitle="Z [m]")

        if panel is not None:
            self._build_panel(panel, font)
        else:
            self.label = self.plotter.add_text(" ", position=(14, window_size[1] - 150),
                                               font_size=10, color=TEXT_COLOR,
                                               font_file=font)

        for key, action in (("z", self.plotter.view_xy), ("x", self.plotter.view_xz),
                            ("c", self.plotter.view_yz),
                            ("v", self.plotter.view_isometric),
                            ("Return", self.make_face), ("KP_Enter", self.make_face),
                            ("b", self.make_face),
                            ("BackSpace", self.pop_point),
                            ("Escape", self.clear_points),
                            ("k", self.toggle_snap), ("l", self.use_clicked_layer),
                            ("0", self.clear_selection), ("y", self.toggle_unit),
                            ("Delete", self.delete_selection),
                            ("d", self.delete_selection),
                            ("i", self.flip_selection), ("u", self.undo),
                            ("n", self.toggle_normals),
                            ("s", self._save_and_close)):
            self.plotter.add_key_event(key, action)

        self.plotter.enable_cell_picking(callback=self._rubber_band, through=False,
                                         show_message=False, color=SELECTED_COLOR)
        if not off_screen:
            self._watch_clicks()

        self._draw_edges_and_picks(render=False)
        if panel is not None:
            panel.enable_value_input()
            panel.relayout()
        self.plotter.view_isometric()
        if off_screen:
            if screenshot:
                self.plotter.screenshot(screenshot)
            self.plotter.close()
            return self.saved_path
        vg.finish_window(self.plotter)
        self.plotter.show()
        if self.faces.dirty and self.saved_path is None:
            print("[face_builder] 保存せずに閉じました（変更は残っていません）")
        return self.saved_path

    def _build_panel(self, panel, font):
        panel.screen_title(self.title, note="設定・操作（左）／モデル（右）")
        self.label = panel.reserve_text(LABEL_LINES)
        self.status = panel.reserve_text(STATUS_LINES, size=9, color="#ffd166")

        panel.heading("面を張る")
        panel.button("拾った点で面を張る（Enter）", self.make_face, colour="#2f6f9f")
        panel.button("最後の点を取り消す（BackSpace）", self.pop_point)
        self.layer_control = panel.slider(
            "張る面のレイヤ番号", (1, max(1, len(self.layer_names))),
            self.build_layer + 1, self.set_build_layer, fmt="%.0f", step=1)
        panel.button("クリックした面のレイヤにする（l）", self.use_clicked_layer)
        panel.slider("吸着する範囲 [px]", (3.0, 80.0), self.snap_pixels,
                     lambda v: (setattr(self, "snap_pixels", float(v)),
                                self._draw_edges_and_picks()),
                     fmt="%.0f", step=1)
        panel.button("吸着を切り替える（k）", self.toggle_snap)

        panel.heading("座標を打って点を足す [m]")
        margin = max(1.0, 0.5 * self.diagonal)
        self.entry_controls = []
        for axis, name in enumerate("XYZ"):
            def store(value, axis=axis):
                self.entry[axis] = float(value)
            self.entry_controls.append(panel.slider(
                name, (float(self.lo[axis] - margin), float(self.hi[axis] + margin)),
                self.entry[axis], store, fmt="%.3f", step=0.1))
        panel.button("この座標を点に足す", self.add_entry_point)

        panel.heading("面を消す・直す")
        panel.button("選んだ面を消す（Delete）", self.delete_selection,
                     colour="#5a2a2e")
        panel.button("向きを反転（i）", self.flip_selection)
        panel.button("元に戻す（u）", self.undo)

        controls = vg.LayerControls(panel, names=self.layer_names,
                                    heading="レイヤ表示", notice=self._notice)
        for k, name in enumerate(self.layer_names):
            count = sum(1 for layer in self.faces.layers if layer == name)
            callback = _visibility(self.plotter, self.registry[name])
            widget = panel.checkbox(f"{k + 1}: {name} ({count})", True, callback,
                                    colour=self.layer_colour[name])
            controls.add(widget, callback)
        self.layer_controls = controls
        vg.add_opacity_control(self.plotter, font=font, panel=panel, target_key="o")

        panel.help_list([
            "クリック  面の頂点を拾う（外周を一周する順）",
            "Enter / b  拾った点で面を張る",
            "BackSpace  最後の点を取り消す    Esc  全部やめる",
            "k  吸着（頂点 ⇔ クリックした位置）",
            "l  張るレイヤをクリックした面に合わせる",
            "r  枠で面を選ぶ（もう一度押すと解除）    0  選択を解除",
            "y  選ぶ単位（面グループ ⇔ 三角形）",
            "Delete / d  選んだ面を消す    i  向きを反転",
            "u  元に戻す    n  法線の矢印",
            "z / x / c / v  視点    o  不透明度の対象",
            "PageUp / PageDown  左の欄を送る",
            "s  別名の DXF に保存して閉じる    q  保存せずに閉じる",
        ], title="操作",
            note="赤い線＝自由端（面の抜け）、橙＝T字接合。"
                 "元の DXF は書き換えず、別名で保存します。")
        panel.enable_scroll()


def _visibility(plotter, entry):
    """レイヤの表示 ON/OFF（面と輪郭をまとめて切り替える）。"""
    def callback(flag):
        for key in ("face", "edge"):
            actor = entry.get(key)
            if actor is not None:
                actor.SetVisibility(flag)
        entry["visible"] = bool(flag)
        plotter.render()
    return callback


def build(dxf_path, unit=None, model=None, off_screen=False, screenshot=None,
          title=None, layer_colors=None, show_points=False):
    """DXF を開いて面を張る・消す。→ 保存した新しい DXF のパス（保存しなければ None）"""
    if model is None:
        model = rd.read_model(dxf_path, unit=unit, orient_normals="auto",
                              verbose=False)
    # ★単位が当て推量のままでは開かない。保存する DXF に**推量の単位を書き込んで
    #   しまう**うえ、平面の許容（1 mm）も狂う（mm の図面を m と読むと 1000 倍緩い）
    if "仮定" in str(getattr(model, "unit_source", "")):
        raise ValueError(
            "図面に単位（$INSUNITS）が書かれていないので、面の編集は開きません。"
            "`--unit mm` のように単位を付けるか、プロジェクトフォルダ"
            "（project.json に単位がある）を指定してください")
    faces = FaceSet.from_model(model, dxf_path)
    name = os.path.splitext(os.path.basename(dxf_path))[0]
    window = FaceBuilder(faces, dxf_path=dxf_path,
                         title=title or f"{name} — 面の編集（張る・消す）",
                         # ★音源・受音点は**既定では描かない**（2026-12-14 ユーザー要望
                         #   「音源受音点はとりあえずいらない」。形を触るのに邪魔）。
                         #   描かなくても、保存する DXF には元の POINT を引き継ぐ
                         source_points=model.source_points if show_points else (),
                         receiver_points=model.receiver_points if show_points else (),
                         layer_colors=layer_colors)
    return window.show(off_screen=off_screen, screenshot=screenshot)


def main():
    import argparse

    p = argparse.ArgumentParser(
        description="面の編集（頂点をクリックして面を張る・面を消す）。"
                    "元の DXF は書き換えず、別名の DXF に保存する")
    p.add_argument("target", help="DXF ファイル、またはプロジェクトフォルダ")
    p.add_argument("--unit", help="図面の単位（mm / m など。省略すると図面から判定）")
    p.add_argument("--layer-colors",
                   help='レイヤの色の JSON（{"レイヤ名": "#RRGGBB", ...}。'
                        "確認用の HTML と同じ指定）。無いレイヤは順に配る")
    p.add_argument("--points", action="store_true",
                   help="音源・受音点も描く（既定は描かない）")
    p.add_argument("--screenshot", help="画像に書き出して終了（確認用）")
    a = p.parse_args()

    layer_colors = None
    if a.layer_colors:
        import json
        with open(a.layer_colors, encoding="utf-8-sig") as f:
            layer_colors = json.load(f)

    model = None
    dxf_path, unit = a.target, a.unit
    if os.path.isdir(a.target):
        import face_editor
        import project as pj

        project = pj.Project.load(a.target)
        if not project.dxf_path:
            raise SystemExit(f"{a.target} に project.json が無いか、DXF が設定されていません")
        dxf_path, unit = project.dxf_path, project.unit
        # 法線の手直し（normals.json）を当てた状態から始める
        model = face_editor.load_model_for(project, verbose=False)
    elif not os.path.isfile(a.target):
        raise SystemExit(f"見つかりません: {a.target}")
    try:
        saved = build(dxf_path, unit=unit, model=model,
                      off_screen=a.screenshot is not None, screenshot=a.screenshot,
                      layer_colors=layer_colors, show_points=a.points)
    except ValueError as error:
        raise SystemExit(f"[face_builder] {error}")
    if saved:
        print(f"[face_builder] 新しい DXF: {saved}")
        print("[face_builder] 計算に使うときは、設定画面で DXF をこのファイルに"
              "切り替えてください（自動では切り替えません）")


if __name__ == "__main__":
    main()
