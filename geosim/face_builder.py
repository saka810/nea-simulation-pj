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

## 下絵・作業面・吸着（同日追加）

利用者の要望「おおもとの 3D データ（組から受領したやつ）があるから、そこに、簡略化する面を
任意にペタッと張り付けたり、描いたりしていけるようなのとか作れたりしないかな」
「スナップ機能は、直角や延長などが必要になるね」から足した。

- **下絵**（`--underlay`）：元の 3D データを薄く出す。触れない・保存しない。
  下絵の端点・中点は**クリックで当たった三角形のものだけ**を候補にする。
- **作業面**：あるあいだ、クリックは「視線と作業面の交点」に落ちる（奥行きが決まる）。
  下絵の面を最初にクリックすると、その面が自動で作業面になる（1 枚張ったら外れる）。
  `a` → クリックで、好きな面（下絵でも、いまの面でも）を作業面に固定できる。
- **吸着**：端点 → 交点 → 中点 → 直角 → 延長 → 軸 の順（計算は `snap_tools.py`）。
  白い丸がカーソルの下の候補。直角・延長は「直前の辺」と「拾った点に付いている既存の辺」、
  交点は最後の点と最初の点から出るガイドどうし（長方形の 4 つ目の角が取れる）。
- **何もない所から描く**：まだ無い DXF の名前を渡す（`--unit` と `--underlay` が要る）。
  レイヤ名は `--layer-colors` の名前から取る。

## 頂点の引き寄せ・見る方向（2026-12-17 追加）

- **頂点の引き寄せ**：拾った点がいまの頂点でないとき（下絵＝元の形に合わせて拾うと
  そうなる）、張るときに**近くのいまの頂点をその点へ動かす**。その頂点を使っている
  ほかの面も一緒に動くので、自由端にならない。動かす頂点は拾った時点で緑の線で見せる。
  範囲は左の欄（既定 0.3 m。0 で引き寄せない）。そのあと平面からずれていれば、
  従来どおり平面にそろえて 1 枚で張る。
- **下の面を寄せて張り替える**（同じ範囲）：新しい面の平面からその範囲にあって向きが
  ほぼ同じ面は「同じ面」とみなし、その頂点を新しい面の**角へ**（遠ければ**辺の上へ**）
  寄せてから、まとめて張り替える。角へ寄せてつぶれた細い面は消える。
  きっかけ：r57 で 4 つの頂点を拾って張ったら、下の面が 47〜55 mm ずれていて張り替えから
  漏れ、新しい面と二重になって対角線まで赤（自由端）になった。範囲が 0 のときは、
  漏れる面があれば張らずに知らせる。
- **見る方向**：東西南北と上下の 6 方向（`--north +X` で東西南北の呼び名。無ければ軸の名）。
  室の箱の中心から見て、その方向にいちばん寄っている面と下絵だけを出す。四隅など
  どちらとも言える面は両方に出す（`DIRECTION_MARGIN`）。★出していない面は、クリックの
  当たり・吸着の候補・張り替え・引き寄せからも外す（見えない物を触らせない）。

## 操作

    クリック      点を拾う（外周を一周する順に 3 点以上）
    a             次にクリックした面を作業面にする
    h             下絵を出す・隠す
    Enter / b     拾った点で面を張る
    BackSpace     最後の点を取り消す      Esc  拾った点を全部やめる
    k             吸着の切り替え（あり ⇔ なし）
    g             見る方向を順に切り替える（全体 → 6 方向。左の欄のボタンでも）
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
import snap_tools as st
import view_model_gui as vg
from view_model import LAYER_PALETTE

TEXT_COLOR = "#d6dae2"
SELECTED_COLOR = "#ffd166"      # 選んでいる面（face_editor と同じ色）
ADDED_COLOR = "#ffffff"         # この画面で張った面の**枠**（面の色はレイヤの色のまま）
PICK_COLOR = "#ff4fd8"          # 拾った点と、その外周の下書き
FREE_EDGE_COLOR = "#e5484d"     # 自由端（面の抜け）
TEE_EDGE_COLOR = "#f6903d"      # T 字接合
PATCH_EDGE_COLOR = "#3a4150"
UNDERLAY_COLOR = "#aab2c0"      # 下絵（受領した元の 3D データなど。触れない）
PLANE_COLOR = "#4cc9f0"         # 作業面の格子
HOVER_SECONDS = 0.04            # カーソルの下の吸着を調べ直す間隔 [s]
SLOW_PICK_SECONDS = 0.03        # 面に当てる判定がこれより遅ければ、動かしている間は省く

# 拾った点が「同じ点」とみなされる距離 [m]（二度押しを 1 点にする）
SAME_POINT = 1.0e-6
# 4 点以上で張るとき、平面からのずれをどこまで許すか [m]。
# 読み込み側の同一平面の判定（`read_dxffile.COPLANAR_DISTANCE`）と揃える
PLANE_LIMIT = rd.COPLANAR_DISTANCE
# 三角形に割ったあとの面積が外周の面積とどれだけ違ったら「交差している」とみなすか
AREA_MISMATCH = 0.01
LABEL_LINES = 10
# 平面からずれた外周を「頂点を平面にそろえて 1 枚で張る」のを許す上限。ずれが外周の
# 差し渡しの BEND_RATIO 倍まで、かつ BEND_LIMIT [m] まで。超えたら張らない（拾い間違いを疑う）
BEND_RATIO = 0.05
BEND_LIMIT = 0.5
BEND_ANGLE_COS = 0.94           # そろえて張るとき、張り替えてよい面の向きのずれ（約 20 度まで）
WELD_LIMIT = 2.0e-6             # いまある頂点に揃える距離 [m]（丸めの誤差ぶん）
CLIP_STEP = 1.0                 # 手前を隠す位置の刻み [m]
# 手前を隠すときに一緒に切る「重ねて描くもの」（拾った点・作業面・候補の丸は切らない）
CLIPPED_OVERLAYS = ("free", "tee", "added", "selection", "normals")
STATUS_LINES = 8                # 下の一言に確保する行数（4 行では「頂点を動かした」が切れた）
# 張るとき、拾った点へ引き寄せる（動かす）いまの頂点を探す範囲の既定 [m]。0 なら引き寄せない
PULL_LIMIT = 0.3
PULL_COLOR = "#7CFC9A"          # 引き寄せる頂点から拾った点への線
# 見る方向（6 方向）。室の箱の中心から見て、その方向にいちばん寄っている面だけを出す。
# 隣の方向との境（四隅・壁と天井の取り合い）は、この幅ぶん両方に出す
#（箱の中心 0 〜 壁 1 に直した座標での幅）
DIRECTION_MARGIN = 0.3
DIRECTIONS = ((0, 1.0), (0, -1.0), (1, 1.0), (1, -1.0), (2, 1.0), (2, -1.0))
AXIS_NAMES = ("+X", "-X", "+Y", "-Y", "上", "下")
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


def direction_scores(triangles, lo, hi):
    """三角形ごとの、6 方向（`DIRECTIONS` の順）への寄り具合 (N,6)。

    重心を「箱の中心 0 〜 壁 1」に直した座標。東の壁の面なら東の値が 1 に近い。
    """
    triangles = np.asarray(triangles, dtype=float).reshape(-1, 3, 3)
    lo, hi = np.asarray(lo, dtype=float), np.asarray(hi, dtype=float)
    half = np.maximum((hi - lo) / 2.0, 1.0e-9)
    u = (triangles.mean(axis=1) - (lo + hi) / 2.0) / half
    return np.stack([sign * u[:, axis] for axis, sign in DIRECTIONS], axis=1)


def direction_mask(scores, direction, margin=DIRECTION_MARGIN):
    """`direction`（`DIRECTIONS` の番号）で出す三角形 (N,) の真偽。

    その方向にいちばん寄っている面と、いちばん寄っている方向との差が `margin`
    以内の面（＝四隅など、どちらとも言える面。2026-12-17 利用者「四隅とかは
    微妙なラインなので表示する」）。
    """
    scores = np.asarray(scores, dtype=float).reshape(-1, 6)
    if not len(scores):
        return np.zeros(0, dtype=bool)
    return scores[:, int(direction)] >= scores.max(axis=1) - float(margin)


def direction_names(north=None):
    """6 方向の呼び名。`north`（"+X" など）を渡せば東西南北で呼ぶ。

    東は、上から見て北から時計回りに 90 度（北 = +X なら 東 = -Y）。
    """
    if north is None:
        return list(AXIS_NAMES)
    key = str(north).strip().upper()
    if key not in ("+X", "-X", "+Y", "-Y"):
        raise ValueError(f"北の向きは +X / -X / +Y / -Y のどれかです: {north!r}")
    east = {"+X": "-Y", "-Y": "-X", "-X": "+Y", "+Y": "+X"}[key]
    opposite = {"+X": "-X", "-X": "+X", "+Y": "-Y", "-Y": "+Y"}
    compass = {key: "北", opposite[key]: "南", east: "東", opposite[east]: "西"}
    return [f"{compass[name]}（{name}）" for name in AXIS_NAMES[:4]] + ["上", "下"]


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
        # 直前の `add_polygon` が張り替えた（＝下にあって消した）面のレイヤ名
        self.last_replaced = []
        # 直前の `add_polygon` が頂点を平面にそろえたときの、動かした最大の距離 [m]
        # （平らなら 0）と、一緒に動いたいまの面（三角形）の枚数
        self.last_bend = 0.0
        self.last_moved = 0
        # 直前の `add_polygon` が拾った点へ引き寄せた頂点 [(元の位置, 動かした先), …] と、
        # 頂点を動かしたせいで平らでなくなった（折れ目が入った）ほかの面グループの数
        self.last_pulled = []
        self.last_creased = 0
        # 直前の `add_polygon` が、下にあった面の頂点を新しい面の角へ寄せた数・辺の上へ
        # 寄せた数・寄せられずに中に残した数（残すと、そこにつながる面が自由端になる）
        self.last_absorbed = (0, 0, 0)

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
        """頂点の一覧（重複なし）(K,3)。`faces` を渡せばその面のものだけ。

        ★座標は**丸めずに元の値のまま**返す（重複の判定だけ 1 µm に丸める）。
        丸めた点で面を張ると、隣の面の頂点と 1 µm 未満ずれて、辺の突き合わせの
        桁の境目で「自由端」になることがある（2026-12-15 r57 の張り替えで発覚）。
        """
        chosen = (self.triangles if faces is None
                  else [self.triangles[j] for j in faces])
        if not chosen:
            return np.zeros((0, 3))
        points = np.concatenate(chosen)
        _, first = np.unique(np.round(points, 6), axis=0, return_index=True)
        return points[first].copy()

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

    def pull_targets(self, points, limit, faces=None):
        """拾った点ごとに、そこへ**引き寄せる（動かす）いまの頂点**。→ [頂点 | None, …]

        拾った点がいまの頂点でないとき、`limit` [m] 以内でいちばん近い頂点を
        その点へ動かす（2026-12-17 利用者「頂点をいい感じに調整して、指定した頂点で
        1 枚の面を作成してほしい」。下絵＝元の形に合わせて点を拾うと、いまの頂点と
        少し違う場所になる。動かさずに張ると、隣の面が付いてこずに自由端になる）。
        ★拾った点そのものが頂点のもの・ほかの点がもう取った頂点は選ばない。
        `faces` を渡せば、その面の頂点だけから探す（画面では表示中の面）。
        """
        points = [np.asarray(p, dtype=float)[:3] for p in points]
        targets = [None] * len(points)
        vertices = self.vertices(faces)
        if not len(vertices) or float(limit) <= 0.0 or not points:
            return targets
        cloud = np.asarray(points)
        gap = np.linalg.norm(vertices[:, None, :] - cloud[None, :, :], axis=2)   # (V, P)
        on_vertex = gap.min(axis=0) <= WELD_LIMIT         # 拾った点が頂点そのもの
        taken = gap.min(axis=1) <= WELD_LIMIT             # 拾った点になっている頂点
        order = sorted((float(gap[:, k].min()), k) for k in range(len(points))
                       if not on_vertex[k])
        for _nearest, k in order:                          # 近い組から先に決める
            distance = np.where(taken, np.inf, gap[:, k])
            best = int(np.argmin(distance))
            if distance[best] <= float(limit):
                targets[k] = vertices[best].copy()
                taken[best] = True
        return targets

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

    def covered(self, point, tolerance=1.0e-4, facing=None):
        """`point` がいまある面の上に乗っているか（二重に張るのを止めるため）。

        `facing`（向き）を渡せば、**同じ向きの面だけ**を見る。厚みのない板の表と裏
        （段床と段床裏など。背中合わせで同じ場所にある）は二重ではないので。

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
        if facing is not None:
            ok = ok & (normal @ np.asarray(facing, dtype=float) > 0.0)
        return bool(np.any(ok & (distance <= tolerance) & inside))

    def under_polygon(self, ring, tolerance=1.0e-4, faces=None, slack=0.0):
        """外周 `ring` と同じ平面にあって重なる、いまの面。→ (中に収まる面, はみ出す面)

        `faces` を渡せば、その面だけを調べる（画面では表示中のレイヤの面）。
        `slack` [m] は平面からのずれの許し（外周そのものが平面からずれているとき、
        そのずれぶん）。許すときは、**向きがほぼ同じ面だけ**を数える（外周の縁に立つ
        小さな立ち上がりなどを巻き込まないため）。

        「中に収まる面」は 3 頂点とも外周の中（辺の上を含む）にある三角形で、
        新しい面に**張り替えて**よいもの。「はみ出す面」は重心か頂点の一部が中に
        入っているのに収まりきらない三角形（張り替えると穴か二重ができる）。
        """
        if not self.triangles:
            return [], []
        ring = np.asarray(ring, dtype=float)
        normal = _unit(_polygon_normal(ring))
        origin = ring.mean(axis=0)
        t = np.asarray(self.triangles)
        flat = np.abs((t - origin) @ normal).max(axis=1) <= PLANE_LIMIT + float(slack)
        if slack > 0.0:
            own = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
            size = np.linalg.norm(own, axis=1)
            flat &= np.abs(own @ normal) >= BEND_ANGLE_COS * np.where(size > 0, size, np.inf)
        if faces is not None:
            allowed = np.zeros(len(t), dtype=bool)
            allowed[[int(j) for j in faces]] = True
            flat &= allowed
        if not flat.any():
            return [], []
        axis_u = _unit(ring[1] - ring[0])
        axis_v = np.cross(normal, axis_u)
        ring2 = np.c_[(ring - origin) @ axis_u, (ring - origin) @ axis_v]

        def within(points, margin):
            """外周の中か。`margin` > 0 なら辺の上も中、< 0 なら辺から離れた内側だけ。"""
            points = np.asarray(points, dtype=float).reshape(-1, 2)
            a, b = ring2, np.roll(ring2, -1, axis=0)
            inside = np.zeros(len(points), dtype=bool)
            nearest = np.full(len(points), np.inf)
            for p, q in zip(a, b):
                d = q - p
                crosses = (p[1] > points[:, 1]) != (q[1] > points[:, 1])
                with np.errstate(divide="ignore", invalid="ignore"):
                    x = p[0] + (points[:, 1] - p[1]) * d[0] / (q[1] - p[1])
                inside ^= crosses & (points[:, 0] < x)
                s = np.clip(((points - p) @ d) / max(float(d @ d), 1e-30), 0.0, 1.0)
                nearest = np.minimum(nearest, np.linalg.norm(points - (p + s[:, None] * d),
                                                             axis=1))
            return (inside | (nearest <= margin)) if margin >= 0 else \
                (inside & (nearest > -margin))

        contained, partial = [], []
        for j in np.nonzero(flat)[0]:
            corners = np.c_[(t[j] - origin) @ axis_u, (t[j] - origin) @ axis_v]
            probes = np.r_[corners, (corners + np.roll(corners, -1, axis=0)) / 2.0,
                           corners.mean(axis=0)[None]]
            if within(probes, tolerance).all():
                contained.append(int(j))
            elif within(probes, -tolerance).any():
                partial.append(int(j))
        return contained, partial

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

    def add_polygon(self, points, layer, toward=None, replaceable=None,
                    pull=0.0, pull_faces=None):
        """外周の点（一周する順）から面を張る。→ 足した三角形の番号のリスト

        張れないときは**理由を付けて `ValueError`**（黙って変な面を作らない）。
        向きは `toward`（無ければ `self.toward`）の側。どちらも無ければ拾った順のまま。

        ★外周の中に収まるいまの面は、**新しい面に張り替える**（消してから張る。
        取り消しは 1 回で両方戻る。消した面のレイヤ名は `last_replaced`）。
        細かく割れた面を 1 枚にまとめる・角の欠けを一緒にふさぐための動き
        （2026-12-15 利用者「もう面があるから選べないよってなると困る」）。
        外周からはみ出す面と重なるときは張らない。`replaceable` を渡せば、張り替えて
        よい面をそれに限る（画面では表示中のレイヤの面。隠した面は消さない）。
        表と裏の面（背中合わせ）が両方とも中に収まるときは、どちらを張り替えるのか
        決められないので張らない。

        ★点が平面から少しずれているとき（隣の面と頂点を共有するとどうしてもずれる）は、
        **頂点を平面にそろえて 1 枚の平らな面を張る**（2026-12-15 利用者「折らずに
        素直にその頂点を使って 1 つの面を作ってほしい」）。そろえる先は点にいちばん
        近い平面（動く量が最小）。★その頂点を使っている**ほかの面の頂点も一緒に動かす**
        （動かさないと隙間が空く）。動かした最大の距離は `last_bend`、一緒に動いた
        面の枚数は `last_moved`。取り消しは 1 回で頂点も戻る。ずれが大きすぎるとき・
        動かすと隣の面がつぶれる（裏返る）ときは張らない。

        ★`pull` [m] > 0 なら、いまの頂点でない点について、その範囲でいちばん近い
        **いまの頂点をその点へ動かしてから**張る（`pull_targets`。つながる面も一緒に
        動くので自由端にならない。2026-12-17）。動かした組は `last_pulled`、
        そのせいで平らでなくなったほかの面グループの数は `last_creased`。
        """
        moves = []
        try:
            return self._add_polygon(points, layer, toward, replaceable, moves,
                                     pull, pull_faces)
        except ValueError:
            for j, k, former in reversed(moves):
                self.triangles[j][k] = former
            if moves:
                self._touch()
            self.last_bend, self.last_moved = 0.0, 0
            self.last_pulled, self.last_creased = [], 0
            self.last_absorbed = (0, 0, 0)
            raise

    def _absorb(self, ring, reach, tight, faces, moves):
        """新しい面の下にある「少しずれた面」を、張り替えられる形に寄せる。

        → (中に収まる面, はみ出す面, つぶれた面, (角へ寄せた数, 辺へ寄せた数, 残した数))

        外周 `ring` の平面から `reach` [m] 以内にあって向きがほぼ同じ面は、新しい面と
        **同じ面を表している**とみなす（2026-12-17 r57：下の面が 47〜55 mm ずれていて
        張り替えの対象から漏れ、新しい面と二重になって対角線が自由端になった）。
        それらの頂点のうち外周の角でないものを、`reach` 以内なら**いちばん近い角へ**、
        角が遠ければ**いちばん近い辺の上へ**動かす（その頂点を使うほかの面も一緒に動く）。
        角へ寄せてつぶれた面（細い三角形）は消す。どちらにも届かない頂点は動かさない。
        裏向きの面は、`tight` [m]（もとの許し）より離れていれば別の面として触らない。
        """
        corners = np.asarray(ring, dtype=float)
        ends = np.roll(corners, -1, axis=0)
        normal = _unit(_polygon_normal(corners))
        origin = corners.mean(axis=0)

        def under():
            contained, partial = self.under_polygon(corners, faces=faces,
                                                    slack=max(reach, tight))
            found = contained + partial
            if not found:
                return [], []
            side = np.array([float(np.dot(_triangle_normal(self.triangles[j]), normal))
                             for j in found])
            front = 1.0 if side.sum() >= 0.0 else -1.0
            keep = set()
            for j, value in zip(found, side):
                off = float(np.abs((self.triangles[j] - origin) @ normal).max())
                if value * front > 0.0 or off <= PLANE_LIMIT + tight:
                    keep.add(j)
            return ([j for j in contained if j in keep], [j for j in partial if j in keep])

        def destination(vertex):
            gap = np.linalg.norm(corners - vertex, axis=1)
            if gap.min() <= WELD_LIMIT:
                return None, None               # もう角にいる
            if gap.min() <= reach:
                return corners[int(np.argmin(gap))].copy(), "corner"
            best, where = np.inf, None
            for a, b in zip(corners, ends):
                along = b - a
                t = float(np.clip(((vertex - a) @ along) / max(float(along @ along), 1e-30),
                                  0.0, 1.0))
                foot = a + t * along
                distance = float(np.linalg.norm(vertex - foot))
                if distance < best:
                    best, where = distance, foot
            if best <= WELD_LIMIT:
                return None, None               # もう辺の上にいる
            if best <= reach:
                return where, "edge"
            return None, "left"

        contained, partial = under()
        counts = {"corner": 0, "edge": 0, "left": 0}
        pairs, seen = [], set()
        for j in contained + partial:
            for vertex in self.triangles[j]:
                key = tuple(np.round(vertex, 6))
                if key in seen:
                    continue
                seen.add(key)
                target, kind = destination(vertex)
                if kind is not None:
                    counts[kind] += 1
                if target is not None:
                    pairs.append((vertex.copy(), target))
        if not pairs:
            return contained, partial, [], (0, 0, counts["left"])
        touched = {}
        for j, triangle in enumerate(self.triangles):
            for k in range(3):
                for old, new in pairs:
                    if np.linalg.norm(triangle[k] - old) <= WELD_LIMIT:
                        touched.setdefault(j, _triangle_normal(triangle))
                        moves.append((j, k, triangle[k].copy()))
                        triangle[k] = new.copy()
                        break
        self._touch()
        contained, partial = under()
        inside = set(contained)
        crushed = []
        for j, before in touched.items():
            after = _triangle_normal(self.triangles[j])
            if float(np.linalg.norm(after)) <= 1.0e-9:
                crushed.append(j)               # 角や辺へ寄せてつぶれた面。消す
            elif j not in inside and float(np.dot(before, after)) <= 0.0:
                raise ValueError(
                    "下にある面の頂点を新しい面の角・辺へ寄せると、つながる面が裏返ります。"
                    "「引き寄せる範囲」を小さくするか、その面を先に消してください")
        return (contained, [j for j in partial if j not in crushed], sorted(crushed),
                (counts["corner"], counts["edge"], counts["left"]))

    def _crease_count(self, groups_before, touched, skip):
        """頂点を動かしたせいで平らでなくなった面グループの数（`skip` の面は数えない）。"""
        if groups_before is None or not touched:
            return 0
        skip = set(skip)
        count = 0
        for group in {int(groups_before[j]) for j in touched if j not in skip}:
            members = [j for j in np.nonzero(groups_before == group)[0] if j not in skip]
            if len(members) < 2:
                continue
            biggest = max(members, key=lambda j: float(np.linalg.norm(
                _triangle_normal(self.triangles[j]))))
            normal = _unit(_triangle_normal(self.triangles[biggest]))
            cloud = np.concatenate([self.triangles[j] for j in members])
            if float(np.abs((cloud - self.triangles[biggest][0]) @ normal).max()) > PLANE_LIMIT:
                count += 1
        return count

    def _add_polygon(self, points, layer, toward, replaceable, moves,
                     pull=0.0, pull_faces=None):
        self.last_replaced = []
        self.last_bend = 0.0
        self.last_moved = 0
        self.last_pulled = []
        self.last_creased = 0
        self.last_absorbed = (0, 0, 0)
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
        # いまある頂点とほぼ同じ点（丸めた座標・打ち込んだ座標）は、その頂点そのものに揃える
        existing = self.vertices()
        if len(existing):
            for k, point in enumerate(ring):
                distance = np.linalg.norm(existing - point, axis=1)
                nearest = int(np.argmin(distance))
                if distance[nearest] <= WELD_LIMIT:
                    ring[k] = existing[nearest].copy()
        for a in range(len(ring)):
            for b in range(a + 1, len(ring)):
                if np.linalg.norm(ring[a] - ring[b]) <= SAME_POINT:
                    raise ValueError(f"{a + 1} 点目と {b + 1} 点目が同じ場所です。"
                                     "外周を一周する順に 1 回ずつ拾ってください")
        # 拾った点へ、近くのいまの頂点を引き寄せる（つながる面ごと動かす）
        groups_before = None
        if float(pull) > 0.0 and self.triangles:
            groups_before = np.asarray(self.groups()).copy()
            targets = self.pull_targets(ring, pull, faces=pull_faces)
            pairs = [(old, new) for old, new in zip(targets, ring) if old is not None]
            if pairs:
                touched = {}
                for j, triangle in enumerate(self.triangles):
                    for k in range(3):
                        for old, new in pairs:
                            if np.linalg.norm(triangle[k] - old) <= WELD_LIMIT:
                                touched.setdefault(j, _triangle_normal(triangle))
                                moves.append((j, k, triangle[k].copy()))
                                triangle[k] = new.copy()
                                break
                far = max(float(np.linalg.norm(new - old)) for old, new in pairs)
                for j, before in touched.items():
                    after = _triangle_normal(self.triangles[j])
                    if (float(np.linalg.norm(after)) <= 1.0e-12
                            or float(np.dot(before, after)) <= 0.0):
                        raise ValueError(
                            f"拾った点へ頂点を引き寄せると（最大 {far * 1000:.0f} mm 動かす）、"
                            "つながる面がつぶれるか裏返ります。引き寄せる範囲を小さくするか、"
                            "その面を先に消してください")
                self.last_pulled = [(old.copy(), new.copy()) for old, new in pairs]
                self._touch()
        solid = ring                    # 拾った点そのもの（面の頂点になる）
        normal = _polygon_normal(solid)
        height = (np.asarray(solid) - np.mean(solid, axis=0)) @ _unit(normal)
        error = max(float(np.abs(height).max()) if np.isfinite(height).all() else 0.0,
                    dxf_faces.plane_error([tuple(p) for p in solid]))
        bent = error > PLANE_LIMIT
        if bent:
            span = max(float(np.linalg.norm(a - b)) for a in solid for b in solid)
            allowed = min(BEND_LIMIT, BEND_RATIO * span)
            if error > allowed:
                raise ValueError(
                    f"点が同じ平面から大きくずれています（ずれ {error * 1000:.0f} mm。"
                    f"そろえて張れるのは {allowed * 1000:.0f} mm まで）。"
                    "点の拾い間違いがないか確かめるか、分けて張ってください")
            # 点にいちばん近い平面（最小二乗）へ、各点をまっすぐ落とす
            cloud = np.asarray(solid)
            middle = cloud.mean(axis=0)
            fitted = np.linalg.svd(cloud - middle)[2][-1]
            if float(np.dot(fitted, normal)) < 0.0:
                fitted = -fitted
            height = (cloud - middle) @ fitted
            ring = [p - h * fitted for p, h in zip(solid, height)]
            error = float(np.abs(height).max())
            # その頂点を使っているいまの面も一緒に動かす（つながりを保つ）
            touched = {}
            for j, triangle in enumerate(self.triangles):
                for k in range(3):
                    for old, new in zip(solid, ring):
                        if np.linalg.norm(triangle[k] - old) <= WELD_LIMIT:
                            touched.setdefault(j, _triangle_normal(triangle))
                            moves.append((j, k, triangle[k].copy()))
                            triangle[k] = new
                            break
            for j, before in touched.items():
                after = _triangle_normal(self.triangles[j])
                # 3 頂点とも外周の点の面（＝これから張り替える面）は、平らになるだけなので見ない
                if (float(np.linalg.norm(after)) <= 1.0e-12
                        or float(np.dot(before, after)) <= 0.0):
                    raise ValueError(
                        f"頂点を平面にそろえると（最大 {error * 1000:.0f} mm 動かす）、"
                        "隣の小さな面がつぶれるか裏返ります。その面を先に消すか、"
                        "分けて張ってください")
            self._touch()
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

        tight = error if bent else 0.0
        if float(pull) > 0.0:
            replaced, partial, crushed, self.last_absorbed = self._absorb(
                ring, float(pull), tight, replaceable, moves)
            replaced = sorted(set(replaced) | set(crushed))
        else:
            replaced, partial = self.under_polygon(ring, faces=replaceable, slack=tight)
            if bent:
                # ★そろえる許しの幅まで広げて見て、張り替えから漏れる面があれば止める
                #   （黙って二重に張らない。引き寄せを使えばその面ごと張り替えられる）
                wider = self.under_polygon(ring, faces=replaceable, slack=allowed)
                missed = (set(wider[0]) | set(wider[1])) - set(replaced) - set(partial)
                if missed:
                    raise ValueError(
                        f"下に、少しずれた面が {len(missed)} 枚あります（張り替えの対象から"
                        "漏れて二重になります）。「引き寄せる範囲」を 0 より大きくして"
                        "張るか、その面を先に消してください")
        if replaced:
            side = np.array([float(np.dot(_triangle_normal(self.triangles[j]), normal))
                             for j in replaced])
            if (side > 0.0).any() and (side < 0.0).any():
                raise ValueError("表向きと裏向きの面（背中合わせ）が両方この中にあります。"
                                 "張り替えない方のレイヤを非表示にしてから張ってください")

        target = self.toward if toward is None else np.asarray(toward, dtype=float)
        direction = _unit(normal)
        if replaced:
            # 張り替えるときは、下にあった面の向き（面積で重みを付けた法線の和）に合わせる
            former = np.sum([_triangle_normal(self.triangles[j]) for j in replaced], axis=0)
            if float(np.dot(direction, former)) < 0.0:
                direction = -direction
            target = None
        elif target is None:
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
        # はみ出す面は、新しい面と**同じ向き**のものだけが困る（背中合わせの裏の面は別物）
        partial = [j for j in partial
                   if float(np.dot(_triangle_normal(self.triangles[j]), direction)) > 0.0]
        if partial:
            raise ValueError(f"いまある面（{len(partial)} 枚）と一部だけ重なっています。"
                             "その面の頂点まで含めて囲むか、先にその面を消してください")
        oriented = []
        for piece in pieces:
            if float(np.dot(_triangle_normal(piece), direction)) < 0.0:
                piece = piece[[0, 2, 1]]
            oriented.append(piece)

        kept = [(j, self.triangles[j], self.layers[j], self.added[j]) for j in replaced]
        creased = self._crease_count(groups_before, {j for j, _k, _p in moves}, replaced)
        for j in reversed(replaced):
            del self.triangles[j], self.layers[j], self.added[j]
        if any(self.covered(piece.mean(axis=0), facing=direction) for piece in oriented):
            # 収まる面を除いても、まだ同じ向きの面に乗っている。元に戻して断る
            for j, triangle, name, flag in kept:
                self.triangles.insert(j, triangle)
                self.layers.insert(j, name)
                self.added.insert(j, flag)
            raise ValueError("同じ場所にすでに面があります")

        self.last_creased = creased
        first = len(self.triangles)
        self.last_bend = error if bent else 0.0
        self.last_moved = len({j for j, _k, _p in moves})
        self.triangles += oriented
        self.layers += [str(layer)] * len(oriented)
        self.added += [True] * len(oriented)
        if kept:
            self.history.append(("replace", (kept, len(oriented))))
            self.count_removed += len(kept)
            self.last_replaced = [name for _j, _t, name, _f in kept]
        else:
            self.history.append(("add", len(oriented)))
        self.count_added += len(oriented)
        if moves:
            # 頂点を動かしたことも同じ 1 回の取り消しで戻す。★動かした面の番号は
            # 張り替えで消す**前**のものなので、戻すのは張り替えを戻した**あと**
            self.history.append(("moved", (list(moves), self.history.pop())))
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
        if kind == "moved":
            moves, inner = data
            self.history.append(inner)
            message = self.undo()
            for j, k, former in reversed(moves):
                self.triangles[j][k] = former
            self._touch()
            return message + "（動かした頂点も戻しました）"
        if kind == "add":
            del self.triangles[-data:], self.layers[-data:], self.added[-data:]
            self.count_added -= data
            message = f"張った面（三角形 {data} 枚）を取り消しました"
        elif kind == "replace":
            kept, count = data
            del self.triangles[-count:], self.layers[-count:], self.added[-count:]
            for j, triangle, layer, added in kept:
                self.triangles.insert(j, triangle)
                self.layers.insert(j, layer)
                self.added.insert(j, added)
            self.count_added -= count
            self.count_removed -= len(kept)
            message = (f"張り替え（張った {count} 枚・消した {len(kept)} 枚）を"
                       "取り消しました")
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
                 source_points=(), receiver_points=(), layer_colors=None,
                 underlay=None, north=None, direction=None):
        self.faces = faces
        # 下絵（三角形 (N,3,3) [m]）。受領した元の 3D データを薄く出して、
        # その上に簡略化した面を描く。編集も保存もしない
        self.underlay = (None if underlay is None or not len(underlay)
                         else np.asarray(underlay, dtype=np.float32).reshape(-1, 3, 3))
        self.dxf_path = dxf_path
        self.title = title
        self.source_points = [np.asarray(p, dtype=float) for p in source_points]
        self.receiver_points = [np.asarray(p, dtype=float) for p in receiver_points]
        # レイヤの一覧は開いたときのもので固定する。★色の指定にある名前も入れる
        # （何もない所から描くとき・まだ使っていない材料の面を張るときに選べるように）
        self.layer_names = sorted(set(faces.layers) | {str(k) for k in (layer_colors or {})})
        if not self.layer_names:
            raise ValueError("面もレイヤ名もありません。面の編集は開けません"
                             "（何もない所から描くときは `--layer-colors` でレイヤ名を渡す）")
        # ★色は**確認用の HTML（`view_model.py`）と同じ決め方**（2026-12-14 ユーザー要望
        #   「表示の仕方も今までの html と同じ配色で」）：名前順に配り、指定があれば上書き
        self.layer_colour = layer_colour_map(self.layer_names, layer_colors)
        self.build_layer = 0            # 張る面のレイヤ（`layer_names` の番号）
        self.picked = []                # 拾った点
        self.selection = set()
        self.by_group = True
        self.snap_to_vertex = True      # 吸着（端点・中点・交点・直角・延長・軸）を使うか
        clouds = [np.concatenate(faces.triangles)] if len(faces) else []
        if self.underlay is not None:
            clouds.append(np.asarray([self.underlay.reshape(-1, 3).min(axis=0),
                                      self.underlay.reshape(-1, 3).max(axis=0)],
                                     dtype=float))
        if not clouds:
            raise ValueError("面も下絵もありません。面の編集は開けません")
        points = np.concatenate(clouds)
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
        self.snap_pixels = 14.0         # 画面の上で吸い付く範囲 [px]
        # 作業面（`snap_tools.Plane`）。あるあいだ、クリックは視線と作業面の交点に落ちる
        self.plane = None
        self.plane_auto = False         # 下絵をクリックして自動で決まった面か（張ったら外す）
        self.arm_plane = False          # 次のクリックで作業面を決める
        self.outline_segments = np.zeros((0, 2, 3))    # いまの面の外周（中点・延長の候補）
        self.underlay_actor = None
        self.underlay_data = None
        self.underlay_opacity = 0.35
        self._picker = None
        self._pick_seconds = 0.0
        self._hover_time = 0.0
        self.hover = None               # (点, 吸着の種類)。カーソルの下の候補
        # 手前を隠す（視線に垂直な切断面。視点を回すと付いてくる）。
        # ★表示だけでなく、クリックの当たりと吸着の候補からも外す
        #   （見えない手前の壁や頂点を拾わないように）
        self.clip_front = False
        self.clip_offset = 0.0          # 切る位置 [m]（注視点から。＋で奥へ）
        self.clip_control = None
        self._clip_plane = None
        self._model_renderer = None
        # 張るとき、拾った点へ近くのいまの頂点を引き寄せる範囲 [m]（0 で引き寄せない）
        self.pull_limit = PULL_LIMIT
        # 見る方向（`DIRECTIONS` の番号。None は全体）。その方向の面と下絵だけを出し、
        # ★出していない物はクリックの当たり・吸着の候補・張り替えからも外す
        self.direction_names = direction_names(north)
        self.direction = None
        # 方向を分ける箱は**いまの面**の範囲（下絵は室の外まで広がっていることがある）
        if len(faces):
            cloud = np.concatenate(faces.triangles)
            self.box = (cloud.min(axis=0), cloud.max(axis=0))
        else:
            self.box = (self.lo, self.hi)
        self._underlay_scores = None
        self._locator = None
        if direction is not None:
            self.direction = self._direction_index(direction)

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
                 "吸着: " + (f"あり（{self.snap_pixels:.0f} px 以内）"
                           if self.snap_to_vertex else "なし"),
                 "作業面: " + ("なし" if self.plane is None
                             else ("あり（下絵から自動）" if self.plane_auto else "あり")),
                 "手前: " + (f"隠す（切る位置 {self.clip_offset:+.1f} m）"
                           if self.clip_front else "出す"),
                 "方向: " + ("全体" if self.direction is None
                            else self.direction_names[self.direction])
                 + (f" / 引き寄せ {self.pull_limit:.2f} m" if self.pull_limit > 0.0
                    else " / 引き寄せなし"),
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
        if self.clip_front and name in CLIPPED_OVERLAYS and self._clip_plane is not None:
            self.extra[name].mapper.AddClippingPlane(self._clip_plane)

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
        shown = self._direction_shown()
        for k, name in enumerate(self.layer_names):
            members = np.nonzero((layer_of == k) if shown is None
                                 else ((layer_of == k) & shown))[0]
            entry = self.registry[name]
            entry["face"].mapper.SetInputData(self._surface(members, colours))
            if entry["edge"] is not None:
                entry["edge"].mapper.SetInputData(self._outline(members, labels))
        visible = self._visible_faces()
        chosen = (np.arange(len(faces)) if visible is None
                  else np.asarray(visible, dtype=np.int64))
        if len(chosen):
            self.outline_segments = np.asarray(rd.patch_outline_segments(
                np.array([faces.triangles[j] for j in chosen]),
                faces.normals()[chosen], labels=labels[chosen]),
                dtype=float).reshape(-1, 2, 3)
        else:
            self.outline_segments = np.zeros((0, 2, 3))
        self._draw_edges_and_picks(render=False)
        if render:
            self.plotter.render()

    def _draw_plane(self):
        if self.plane is None:
            self._overlay("plane", None)
            return
        centre = self.picked[-1] if self.picked else self.plane.origin
        self._overlay("plane",
                      _line_mesh(self.plane.grid(centre, 0.12 * self.diagonal, cells=8)),
                      color=PLANE_COLOR, line_width=1, lighting=False, opacity=0.55)

    def _draw_hover(self):
        if self.hover is None:
            self._overlay("hover_point", None)
            self._overlay("hover_line", None)
            return
        point, _kind = self.hover
        self._overlay("hover_point", pv.PolyData(np.array([point])), color="#ffffff",
                      point_size=11, render_points_as_spheres=True, lighting=False)
        if self.picked:
            self._overlay("hover_line", _line_mesh([(self.picked[-1], point)]),
                          color=PICK_COLOR, line_width=1, lighting=False, opacity=0.8)
        else:
            self._overlay("hover_line", None)

    def _draw_edges_and_picks(self, render=True):
        report = self.faces.edge_report()
        self._overlay("free", _line_mesh(report["free"]) if report["free"] else None,
                      color=FREE_EDGE_COLOR, line_width=4, lighting=False,
                      render_lines_as_tubes=True)
        self._overlay("tee", _line_mesh(report["tee"]) if report["tee"] else None,
                      color=TEE_EDGE_COLOR, line_width=2, lighting=False)
        self._draw_added()
        self._draw_plane()
        self._draw_picks()
        self._draw_selection()
        self._draw_normals()
        self._refresh_label(report)
        if render:
            self.plotter.render()

    def _draw_picks(self):
        if not self.picked:
            for name in ("pick_points", "pick_lines", "pull_lines", "pull_points"):
                self._overlay(name, None)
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
        # 張るときに動かす頂点（元の位置 → 拾った点）を先に見せる（黙って動かさない）
        pulls = [(old, new) for old, new in zip(self._pull_targets(), self.picked)
                 if old is not None]
        self._overlay("pull_lines", _line_mesh(pulls) if pulls else None,
                      color=PULL_COLOR, line_width=4, lighting=False)
        self._overlay("pull_points",
                      pv.PolyData(np.array([old for old, _new in pulls])) if pulls else None,
                      color=PULL_COLOR, point_size=12, render_points_as_spheres=True,
                      lighting=False)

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
        shown = self._direction_shown()
        if not hidden and shown is None:
            return None
        return [j for j, name in enumerate(self.faces.layers)
                if name not in hidden and (shown is None or shown[j])]

    # ---- 見る方向 ------------------------------------------------------

    def _direction_index(self, value):
        """方向の指定（番号・"東"・"+X"・"上" など）→ `DIRECTIONS` の番号 | None（全体）"""
        if value is None:
            return None
        if isinstance(value, (int, np.integer)):
            if not 0 <= int(value) < len(DIRECTIONS):
                raise ValueError(f"方向の番号は 0〜5 です: {value}")
            return int(value)
        key = str(value).strip()
        if key in ("全体", "all", ""):
            return None
        for k, (axis_name, name) in enumerate(zip(AXIS_NAMES, self.direction_names)):
            if key.upper() == axis_name.upper() or key == name or key == name[0]:
                return k
        raise ValueError(f"方向が分かりません: {value!r}（"
                         + " / ".join(self.direction_names) + " / 全体）")

    def _direction_shown(self):
        """いまの方向で出す面 (M,) の真偽。全体なら None。"""
        if self.direction is None or not len(self.faces):
            return None
        return direction_mask(direction_scores(self.faces.triangles, *self.box),
                              self.direction)

    def _underlay_shown(self):
        """いまの方向で出す下絵の三角形 (N,3,3)。"""
        if self.underlay is None or self.direction is None:
            return self.underlay
        if self._underlay_scores is None:
            self._underlay_scores = direction_scores(
                self.underlay, *self.box).astype(np.float32)
        return self.underlay[direction_mask(self._underlay_scores, self.direction)]

    def _underlay_mesh(self):
        triangles = self._underlay_shown()
        count = len(triangles)
        if not count:
            return pv.PolyData()
        cells = np.c_[np.full(count, 3), np.arange(3 * count).reshape(count, 3)]
        return pv.PolyData(np.asarray(triangles).reshape(-1, 3),
                           faces=cells.ravel().astype(np.int64))

    def _attach_locator(self):
        """下絵に当てる判定の探索の木を、いま出している下絵に付け直す。"""
        if self._picker is None:
            return
        self._picker.RemoveAllLocators()
        self._locator = None
        if self.underlay_data is None or self.underlay_data.n_cells == 0:
            return
        # 下絵は三角形が多いので、当てる判定に探索の木を付ける（無いと 1 回が秒単位）
        from vtkmodules.vtkCommonDataModel import vtkStaticCellLocator
        locator = vtkStaticCellLocator()
        locator.SetDataSet(self.underlay_data)
        locator.BuildLocator()
        self._picker.AddLocator(locator)
        self._locator = locator

    def set_direction(self, value):
        """見る方向を切り替える（None・"全体" で全部出す）。"""
        try:
            self.direction = self._direction_index(value)
        except ValueError as error:
            self._say(str(error), kind="error")
            return False
        self.hover = None
        self.selection = set()          # 隠れた面を選んだままにしない
        if self.underlay_actor is not None:
            self.underlay_data = self._underlay_mesh()
            self.underlay_actor.mapper.SetInputData(self.underlay_data)
            self._attach_locator()
        self.rebuild(render=False)
        shown = self._direction_shown()
        count = len(self.faces) if shown is None else int(shown.sum())
        under = "" if self.underlay is None else f"、下絵 {len(self._underlay_shown()):,} 枚"
        name = "全体" if self.direction is None else self.direction_names[self.direction]
        self._say(f"方向：{name}（面 {count} 枚{under}）"
                  + ("" if self.direction is None
                     else "。ほかの方向の面は隠し、クリックにも当てません"))
        return True

    def cycle_direction(self):
        order = [None] + list(range(len(DIRECTIONS)))
        self.set_direction(order[(order.index(self.direction) + 1) % len(order)])

    def set_pull_limit(self, value):
        self.pull_limit = max(0.0, float(value))
        self._draw_edges_and_picks()

    def _pull_targets(self):
        """拾った点ごとの、張るときに引き寄せる頂点（無ければ None）。"""
        if self.pull_limit <= 0.0 or not self.picked:
            return [None] * len(self.picked)
        return self.faces.pull_targets(self.picked, self.pull_limit,
                                       faces=self._visible_faces())

    def add_point(self, point, snapped=None, kind=None):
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
        if kind is not None:
            how = f"［{kind}］"
        if self.plane is not None and abs(self.plane.distance(point)) > PLANE_LIMIT:
            how += f"（作業面から {abs(self.plane.distance(point)) * 1000:.0f} mm 離れた点）"
        self.hover = None
        target = self._pull_targets()[-1]
        if target is not None:
            how += (f"。★張るとき、近くの頂点を {np.linalg.norm(point - target) * 1000:.0f} mm "
                    "ここへ動かします（緑の線。つながる面も一緒に動きます）")
        self._say(f"{len(self.picked)} 点目 "
                  f"({point[0]:.3f}, {point[1]:.3f}, {point[2]:.3f}){how}")
        self._draw_edges_and_picks()
        return True

    # ---- 手前を隠す ----------------------------------------------------

    def cut(self):
        """いまの切断面 (面の上の点, 奥向きの単位ベクトル)。隠していなければ None。"""
        renderer = self._model_renderer
        if not self.clip_front or renderer is None:
            return None
        camera = renderer.GetActiveCamera()
        try:
            return st.front_cut(camera.GetPosition(), camera.GetFocalPoint(),
                                self.clip_offset)
        except ValueError:
            return None

    def _clip_mappers(self):
        actors = [entry[key] for entry in self.registry.values()
                  for key in ("face", "edge") if entry.get(key) is not None]
        if self.underlay_actor is not None:
            actors.append(self.underlay_actor)
        actors += [self.extra[name] for name in CLIPPED_OVERLAYS if name in self.extra]
        return [actor.mapper for actor in actors]

    def _update_clip(self, *_):
        """描く直前に、切断面をいまの視点に合わせる。"""
        cut = self.cut()
        if cut is None or self._clip_plane is None:
            return
        origin, direction = cut
        self._clip_plane.SetOrigin(*origin)
        self._clip_plane.SetNormal(*direction)

    def _apply_clip(self):
        if self._clip_plane is None:
            from vtkmodules.vtkCommonDataModel import vtkPlane
            self._clip_plane = vtkPlane()
        for mapper in self._clip_mappers():
            mapper.RemoveAllClippingPlanes()
            if self.clip_front:
                mapper.AddClippingPlane(self._clip_plane)
        self._update_clip()

    def toggle_clip(self):
        self.clip_front = not self.clip_front
        self._apply_clip()
        self.hover = None
        self._say("手前を隠しました（視点を回すと付いてきます。[ ] で切る位置）"
                  if self.clip_front else "手前を出しました")
        self._draw_edges_and_picks()

    def set_clip_offset(self, value):
        self.clip_offset = float(value)
        self._update_clip()
        self._draw_edges_and_picks()

    def nudge_clip(self, step):
        if not self.clip_front:
            self._say("先に t で手前を隠してください")
            return
        limit = 0.5 * self.diagonal
        value = float(np.clip(self.clip_offset + step, -limit, limit))
        if self.clip_control is not None:
            self.clip_control["set"](value)
        self.set_clip_offset(value)

    def _seen(self, points):
        """隠した手前にある点を、吸着の候補から外す。"""
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        cut = self.cut()
        if cut is None or not len(points):
            return points
        return points[st.behind_cut(points, *cut)]

    def _projector(self):
        """いまの視点の「世界 ⇔ 画面」（`snap_tools.Projector`）。画面が無ければ None。"""
        renderer = self._renderer
        if renderer is None:
            return None
        matrix = renderer.GetActiveCamera().GetCompositeProjectionTransformMatrix(
            renderer.GetTiledAspectRatio(), -1.0, 1.0)
        return st.Projector([[matrix.GetElement(i, j) for j in range(4)]
                             for i in range(4)],
                            renderer.GetViewport(), renderer.GetRenderWindow().GetSize())

    def working_plane(self):
        """ガイド（直角・軸）に使う面。作業面が無ければ、拾った 3 点以上の面。"""
        if self.plane is not None:
            return self.plane
        if len(self.picked) >= 3:
            try:
                return st.Plane.from_points(self.picked)
            except ValueError:
                return None
        return None

    def resolve(self, screen, position=None, hit_triangle=None, projector=None):
        """画面の点から、吸着した点を決める。→ (点 | None, 種類)

        `position` は面に当たった点（当たらなければ None）、`hit_triangle` は
        当たった三角形の 3 頂点（下絵の端点・中点はここからだけ取る。下絵は頂点が
        何百万もあり、ダクトなど要らない物も多いので、全部を候補にはしない）。
        """
        projector = projector or self._projector()
        if projector is None:
            return (None if position is None else np.asarray(position, dtype=float),
                    st.FREE)
        base = position
        if self.plane is not None:
            base = self.plane.intersect(*projector.ray(*screen))
        if not self.snap_to_vertex:
            return (None, st.NONE) if base is None else (np.asarray(base, float), st.FREE)
        endpoints = [self.faces.vertices(self._visible_faces())]
        midpoints = [st.edge_midpoints(self.outline_segments)]
        if hit_triangle is not None:
            corners = np.asarray(hit_triangle, dtype=float).reshape(3, 3)
            endpoints.append(corners)
            midpoints.append((corners + np.roll(corners, -1, axis=0)) / 2.0)
        guides = st.guide_lines(self.picked, self.working_plane(),
                                edges=self._edges_at_anchors())
        point, kind, _distance = st.resolve(
            screen, projector, base=base,
            endpoints=self._seen(np.concatenate(endpoints)),
            midpoints=self._seen(np.concatenate(midpoints)), guides=guides,
            pixels=self.snap_pixels, scale=self.diagonal)
        return point, kind

    def _edges_at_anchors(self):
        """最初と最後に拾った点に付いている、いまの面の外周の辺（延長のガイド用）。"""
        if not self.picked or not len(self.outline_segments):
            return []
        anchors = [self.picked[-1]] + ([self.picked[0]] if len(self.picked) >= 2 else [])
        found = []
        for anchor in anchors:
            near = np.linalg.norm(self.outline_segments - anchor, axis=2).min(axis=1) <= 1e-6
            found += [(a, b) for a, b in self.outline_segments[near]]
        return found

    def set_plane(self, plane, auto=False, message=None):
        self.plane, self.plane_auto, self.arm_plane = plane, bool(auto), False
        if message:
            self._say(message)
        self._draw_edges_and_picks()

    def arm_plane_pick(self):
        self.arm_plane = True
        self._say("作業面にする面をクリックしてください（下絵でも、いまの面でも）")

    def plane_horizontal(self):
        if not self.picked:
            self._say("先に点を 1 つ拾ってください（その高さの水平な面にします）", kind="error")
            return
        self.set_plane(st.Plane.horizontal(self.picked[-1]),
                       message=f"作業面：水平（Z = {self.picked[-1][2]:.3f} m）")

    def plane_vertical(self):
        if len(self.picked) < 2:
            self._say("先に点を 2 つ拾ってください（その 2 点を通る鉛直の面にします）",
                      kind="error")
            return
        try:
            plane = st.Plane.vertical(self.picked[-2], self.picked[-1])
        except ValueError as error:
            self._say(str(error), kind="error")
            return
        self.set_plane(plane, message="作業面：最後の 2 点を通る鉛直の面")

    def plane_from_picked(self):
        try:
            plane = st.Plane.from_points(self.picked)
        except ValueError as error:
            self._say(str(error), kind="error")
            return
        self.set_plane(plane, message="作業面：拾った点を通る面")

    def clear_plane(self):
        self.set_plane(None, message="作業面をやめました")

    def click(self, position, face_id=None, screen=None, hit_triangle=None,
              on_underlay=False):
        """3D の側をクリックした。

        `position` は当たった面の上の点（何にも当たらなければ None）、`face_id` は
        当たったいまの面、`hit_triangle` は当たった三角形の 3 頂点、`on_underlay` は
        それが下絵かどうか、`screen` は画面の座標。`screen` が無いとき（試験など）は
        3 次元の距離で頂点を探す。
        """
        if face_id is not None and 0 <= face_id < len(self.faces):
            self.last_layer = self.faces.layers[face_id]
        if self.arm_plane:
            if hit_triangle is None:
                self._say("面に当たりませんでした。作業面にする面の上をクリックしてください")
                return False
            try:
                plane = st.Plane.from_points(hit_triangle)
            except ValueError as error:
                self._say(str(error), kind="error")
                return False
            self.set_plane(plane, message="作業面を決めました。以後のクリックはこの面の上に落ちます")
            return False
        if screen is None:
            return self._click_without_screen(position)
        point, kind = self.resolve(screen, position, hit_triangle)
        if point is None:
            self._say("ここは拾えません（面も作業面もない所です）。"
                      "面の上を押すか、a で作業面を決めてください")
            return False
        # ★下絵の面を最初にクリックしたら、その面を作業面にする（「貼り付ける」ための既定）。
        #   いまの面の頂点どうしをつなぐとき（下絵に当たらない・端点に吸着）は決めない
        if (self.plane is None and not self.picked and on_underlay
                and hit_triangle is not None):
            try:
                self.plane = st.Plane.from_points(hit_triangle)
                self.plane_auto = True
                if kind == st.FREE:
                    point = self.plane.project(point)
            except ValueError:
                pass
        return self.add_point(point, kind=kind)

    def _click_without_screen(self, position):
        if position is None:
            return False
        if not self.snap_to_vertex:
            return self.add_point(position)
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
        if self.plane_auto:
            self.plane, self.plane_auto = None, False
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
            # 張り替えてよいのは表示中のレイヤの面だけ（隠した面は消さない）
            visible = self._visible_faces()
            created = self.faces.add_polygon(self.picked, layer, replaceable=visible,
                                             pull=self.pull_limit, pull_faces=visible)
        except ValueError as error:
            self._say(f"張れません：{error}", kind="error")
            return False
        self.last_added = created
        self.picked = []
        if self.plane_auto:             # 下絵から自動で決めた作業面は、1 枚張ったら外す
            self.plane, self.plane_auto = None, False
        self.selection = set()
        self.rebuild(render=False)
        report = self.faces.edge_report()
        swapped = self.faces.last_replaced
        note = ""
        pulled = self.faces.last_pulled
        if pulled:
            far = max(float(np.linalg.norm(new - old)) for old, new in pulled)
            note += (f"、★頂点 {len(pulled)} 個を拾った点へ最大 {far * 1000:.0f} mm "
                     "動かしました")
        if swapped:
            others = sorted(set(swapped) - {layer})
            note = (f"、下にあった {len(swapped)} 枚を張り替え"
                    + (f"（★別レイヤ {'・'.join(others)} も {layer} に変わりました）"
                       if others else ""))
        if self.faces.last_bend > 0.0:
            note += (f"、★頂点を最大 {self.faces.last_bend * 1000:.0f} mm 動かして"
                     "平らにそろえました")
        to_corner, to_edge, left = self.faces.last_absorbed
        if to_corner or to_edge:
            note += (f"、★下にあった面の頂点を、角へ {to_corner} 個・辺の上へ {to_edge} 個"
                     "寄せました")
        if left:
            note += (f"、★中に残った頂点 {left} 個（寄せる範囲の外。そこにつながる面が"
                     "赤い線になります）")
        if self.faces.last_moved:
            note += f"（つながる面 {self.faces.last_moved} 枚も一緒に動きました）"
        if self.faces.last_creased:
            note += (f"、★頂点が動いて、ほかの面 {self.faces.last_creased} か所に"
                     "折れ目が入りました（気になれば、その面も囲んで張り直す）")
        self._say(f"面を張りました（自由端は残り {len(report['free'])} 本、"
                  f"レイヤ {layer}、{self.faces.area(created):.2f} m2{note}）")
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
        self._say("吸着: " + ("あり（端点・中点・交点・直角・延長・軸）"
                             if self.snap_to_vertex
                             else "なし（クリックした位置そのまま）"))
        self._draw_edges_and_picks()

    def toggle_underlay(self):
        if self.underlay_actor is None:
            self._say("下絵はありません（`--underlay` で渡します）")
            return
        shown = not bool(self.underlay_actor.GetVisibility())
        self.underlay_actor.SetVisibility(shown)
        # 隠した下絵には当てない（透けて見えない物を拾わないように）
        self.underlay_actor.SetPickable(shown)
        self._say("下絵を" + ("出しました" if shown else "隠しました"))

    def set_underlay_opacity(self, value):
        self.underlay_opacity = float(value)
        if self.underlay_actor is not None:
            self.underlay_actor.GetProperty().SetOpacity(self.underlay_opacity)
            self.plotter.render()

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
        if self.dxf_path and os.path.exists(self.dxf_path):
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

        def pick(x, y):
            """(当たった点, いまの面の番号, 当たった三角形の 3 頂点, 下絵か)"""
            import time
            began = time.perf_counter()
            position, face_id, corners, on_underlay = None, None, None, False
            if picker.Pick(x, y, 0, renderer) and picker.GetCellId() >= 0:
                position = np.array(picker.GetPickPosition(), dtype=float)
                data = picker.GetDataSet()
                cell = data.GetCell(picker.GetCellId()) if data is not None else None
                if cell is not None and cell.GetNumberOfPoints() >= 3:
                    corners = np.array([cell.GetPoints().GetPoint(i) for i in range(3)])
                on_underlay = data is not None and data is self.underlay_data
                if data is not None and not on_underlay:
                    found = pv.wrap(data).cell_data.get("face_id")
                    if found is not None and picker.GetCellId() < len(found):
                        face_id = int(found[picker.GetCellId()])
            self._pick_seconds = time.perf_counter() - began
            return position, face_id, corners, on_underlay

        def outside(x):
            if self.panel is not None and x <= self.panel.width:
                return True                 # 左の欄は欄のもの
            return self.panel is not None and self.panel._editing is not None

        def flush(*_):
            if self._pending is None:
                return
            (x, y), self._pending = self._pending, None
            if outside(x):
                return
            position, face_id, corners, on_underlay = pick(x, y)
            self.click(position, face_id, screen=(x, y), hit_triangle=corners,
                       on_underlay=on_underlay)

        def hover(caller, _event):
            """カーソルの下の吸着の候補を出す（押していないときだけ）。"""
            import time
            if self._press is not None or self._pending is not None or self.arm_plane:
                return
            now = time.perf_counter()
            if now - self._hover_time < HOVER_SECONDS:
                return
            self._hover_time = now
            x, y = caller.GetEventPosition()
            before = self.hover
            if outside(x) or (not self.picked and self.plane is None):
                self.hover = None
            else:
                position, corners = None, None
                # 面に当てる判定が重いモデル（大きな下絵）では、動かしている間は省く
                if self._pick_seconds <= SLOW_PICK_SECONDS:
                    position, _face, corners, _under = pick(x, y)
                point, kind = self.resolve((x, y), position, corners)
                self.hover = None if point is None else (point, kind)
            if self.hover is None and before is None:
                return
            self._draw_hover()
            if self.status is not None and self.hover is not None:
                point, kind = self.hover
                length = ("" if not self.picked else
                          f"  長さ {np.linalg.norm(point - self.picked[-1]):.3f} m")
                vg.set_actor_text(self.status, f"［{kind}］{length}\n"
                                  f"({point[0]:.3f}, {point[1]:.3f}, {point[2]:.3f})")
            self.plotter.render()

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
        interactor.AddObserver("MouseMoveEvent", hover, 4.0)
        self._renderer = renderer
        self._picker = picker
        self._attach_locator()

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
        self._model_renderer = self.plotter.renderer
        self._model_renderer.AddObserver("StartEvent", self._update_clip)
        font = vg.japanese_font()

        faces = self.faces
        colours = self._colours()
        labels = (np.asarray(mm.coplanar_patches([tuple(t) for t in faces.triangles],
                                                 faces.normals(), faces.layers))
                  if len(faces) else np.zeros(0, dtype=np.int64))
        # まだ面の無いレイヤ（色の指定だけにある名前）も、あとで面を足せるように入れ物を作る
        if self.underlay is not None:
            # 入れ物は全体で作り（空だと描けない）、方向があればすぐ差し替える
            count = len(self.underlay)
            cells = np.c_[np.full(count, 3), np.arange(3 * count).reshape(count, 3)]
            self.underlay_data = pv.PolyData(self.underlay.reshape(-1, 3),
                                             faces=cells.ravel().astype(np.int64))
            self.underlay_actor = self.plotter.add_mesh(
                self.underlay_data, color=UNDERLAY_COLOR, opacity=self.underlay_opacity,
                show_edges=False, smooth_shading=False)
            if self.direction is not None:
                self.underlay_data = self._underlay_mesh()
                self.underlay_actor.mapper.SetInputData(self.underlay_data)
        self.registry = {}
        for name in self.layer_names:
            members = np.array([j for j, layer in enumerate(faces.layers)
                                if layer == name], dtype=np.int64)
            surface = self._surface(members, colours)
            if not len(members):
                # 空のままでは色の配列が無くて描けない。面積のない三角形 1 枚で
                # 入れ物だけ作り、すぐ空に差し替える
                surface = pv.PolyData(np.tile(self.lo, (3, 1)),
                                      faces=np.array([3, 0, 1, 2], dtype=np.int64))
                surface.cell_data["face_id"] = np.array([-1], dtype=np.int64)
                surface.cell_data["rgb"] = np.zeros((1, 3), dtype=np.uint8)
                surface.set_active_scalars("rgb", preference="cell")
            actor = self.plotter.add_mesh(
                surface, scalars="rgb", rgb=True,
                show_scalar_bar=False, show_edges=False, opacity=opacity,
                backface_params={"opacity": opacity * vg.BACKFACE_OPACITY_RATIO})
            if not len(members):
                actor.mapper.SetInputData(pv.PolyData())
            outline = self._outline(members, labels)
            hollow = outline.n_points == 0
            if hollow:                  # 面と同じく、入れ物だけ作って空に差し替える
                outline = _line_mesh([(self.lo, self.lo)])
            edge_actor = self.plotter.add_mesh(outline, color=PATCH_EDGE_COLOR,
                                               line_width=2, lighting=False,
                                               pickable=False)
            if hollow:
                edge_actor.mapper.SetInputData(pv.PolyData())
            self.registry[name] = {"face": actor, "edge": edge_actor, "arrow": None,
                                   "colour": self.layer_colour[name],
                                   "opacity": opacity, "visible": True}
        vg._attach(self.plotter, "geosim_layers", self.registry)
        vg._attach(self.plotter, "geosim_panel", panel)
        if len(faces):
            self.outline_segments = np.asarray(rd.patch_outline_segments(
                np.array(faces.triangles), faces.normals(), labels=labels),
                dtype=float).reshape(-1, 2, 3)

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
                            ("a", self.arm_plane_pick), ("h", self.toggle_underlay),
                            ("0", self.clear_selection), ("y", self.toggle_unit),
                            ("Delete", self.delete_selection),
                            ("d", self.delete_selection),
                            ("i", self.flip_selection), ("u", self.undo),
                            ("n", self.toggle_normals),
                            ("t", self.toggle_clip),
                            ("g", self.cycle_direction),
                            ("bracketleft", lambda: self.nudge_clip(-CLIP_STEP)),
                            ("bracketright", lambda: self.nudge_clip(CLIP_STEP)),
                            ("s", self._save_and_close)):
            self.plotter.add_key_event(key, action)

        self.plotter.enable_cell_picking(callback=self._rubber_band, through=False,
                                         show_message=False, color=SELECTED_COLOR)
        if not off_screen:
            self._watch_clicks()

        if self.clip_front:             # 開く前から「手前を隠す」にしてあったとき
            self._apply_clip()
        if self.direction is not None:  # 開く前から方向を決めてあったとき
            self.rebuild(render=False)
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

        panel.slider("引き寄せる範囲 [m]", (0.0, 5.0), self.pull_limit,
                     self.set_pull_limit, fmt="%.2f", step=0.05)

        panel.heading("見る方向（g で順に）")
        panel.button("全体", lambda: self.set_direction(None), colour="#2f6f9f")
        for k, name in enumerate(self.direction_names):
            panel.button(name, lambda k=k: self.set_direction(k))

        panel.heading("作業面（クリックが落ちる面）")
        panel.button("クリックした面を作業面にする（a）", self.arm_plane_pick,
                     colour="#2f6f9f")
        panel.button("水平の面（最後の点の高さ）", self.plane_horizontal)
        panel.button("鉛直の面（最後の 2 点を通る）", self.plane_vertical)
        panel.button("拾った点を通る面", self.plane_from_picked)
        panel.button("作業面をやめる", self.clear_plane)
        if self.underlay is not None:
            panel.heading(f"下絵（三角形 {len(self.underlay):,} 枚）")
            panel.slider("下絵の不透明度", (0.0, 1.0), self.underlay_opacity,
                         self.set_underlay_opacity, fmt="%.2f", step=0.05)
            panel.button("下絵を出す・隠す（h）", self.toggle_underlay)

        panel.heading("手前を隠す（断面で見る）")
        panel.button("手前を隠す・出す（t）", self.toggle_clip, colour="#2f6f9f")
        half = max(1.0, 0.5 * self.diagonal)
        self.clip_control = panel.slider(
            "切る位置 [m]（＋で奥へ）", (-half, half), self.clip_offset,
            self.set_clip_offset, fmt="%.1f", step=CLIP_STEP)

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
            "クリック  点を拾う（外周を一周する順）。白い丸が吸着の候補",
            "吸着：端点 → 交点 → 中点 → 直角 → 延長 → 軸",
            "a  次にクリックした面を作業面にする",
            "下絵を最初にクリックすると、その面が作業面になる",
            "h  下絵を出す・隠す",
            "t  手前を隠す・出す    [ / ]  切る位置を手前へ・奥へ",
            "g  見る方向を順に切り替える（全体 → 6 方向）",
            "緑の線＝張るときに拾った点へ動かす頂点（引き寄せる範囲 0 でなし）",
            "Enter / b  拾った点で面を張る",
            "BackSpace  最後の点を取り消す    Esc  全部やめる",
            "k  吸着（あり ⇔ なし）",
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


def load_underlay(path, unit=None):
    """下絵のファイルを読む。→ 三角形 (N,3,3) float32 [m]

    | 形式 | 中身 |
    |---|---|
    | `.npz` | 配列 `triangles`（(N,3,3)、**単位 m**）。大きな元データ向け |
    | `.dxf` | ネアシムが読める図面（`unit` で単位。無ければ図面から） |
    | `.stl` / `.obj` / `.ply` / `.vtp` | PyVista が読める網（`unit` で単位。無ければ m） |

    ★`pickle` は読まない（開くだけでコードが動く形式なので、道具の入口にしない）。
    受領データからの取り出しは案件ごとの道具でやり、ここには `.npz` で渡す。
    """
    extension = os.path.splitext(path)[1].lower()
    if not os.path.isfile(path):
        raise ValueError(f"下絵が見つかりません: {path}")
    if extension == ".npz":
        with np.load(path, allow_pickle=False) as data:
            if "triangles" not in data:
                raise ValueError(f"{path} に配列 `triangles` がありません")
            triangles = np.asarray(data["triangles"], dtype=np.float32)
    elif extension == ".dxf":
        model = rd.read_model(path, unit=unit, orient_normals="cad", verbose=False)
        if "仮定" in str(getattr(model, "unit_source", "")):
            raise ValueError("下絵の図面に単位がありません。`--underlay-unit mm` のように"
                             "付けてください")
        triangles = np.array([f.vertexes for f in model.mesh], dtype=np.float32)
    else:
        scale = 1.0
        if unit is not None:
            key = str(unit).strip().lower()
            if key not in rd.UNIT_ALIAS:
                raise ValueError(f"未知の単位指定: {unit!r}")
            scale = rd.UNIT_ALIAS[key]
        mesh = pv.read(path).extract_surface().triangulate()
        cells = mesh.faces.reshape(-1, 4)[:, 1:]
        triangles = (np.asarray(mesh.points, dtype=np.float32)[cells] * scale)
    triangles = triangles.reshape(-1, 3, 3)
    if not len(triangles) or not np.all(np.isfinite(triangles)):
        raise ValueError(f"下絵に使える三角形がありません（空か、数でない値があります）: {path}")
    return triangles


def build(dxf_path, unit=None, model=None, off_screen=False, screenshot=None,
          title=None, layer_colors=None, show_points=False, underlay=None,
          north=None, direction=None):
    """DXF を開いて面を張る・消す。→ 保存した新しい DXF のパス（保存しなければ None）

    `dxf_path` のファイルが**まだ無い**ときは、何もない所から描き始める
    （下絵の上に一から描くとき。`unit` と、レイヤ名を決める `layer_colors` が要る）。
    """
    name = os.path.splitext(os.path.basename(dxf_path))[0]
    if model is None and not os.path.exists(dxf_path):
        if unit is None:
            raise ValueError("新しく描き始めるときは、保存する図面の単位を "
                             "`--unit mm` のように付けてください")
        key = str(unit).strip().lower()
        if key not in rd.UNIT_ALIAS:
            raise ValueError(f"未知の単位指定: {unit!r}")
        if underlay is None:
            raise ValueError("新しく描き始めるときは下絵（`--underlay`）が要ります")
        faces = FaceSet([], [], unit_scale=rd.UNIT_ALIAS[key])
        window = FaceBuilder(faces, dxf_path=dxf_path,
                             title=title or f"{name} — 面の編集（下絵から描く）",
                             layer_colors=layer_colors, underlay=underlay,
                             north=north, direction=direction)
        return window.show(off_screen=off_screen, screenshot=screenshot)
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
    window = FaceBuilder(faces, dxf_path=dxf_path,
                         title=title or f"{name} — 面の編集（張る・消す）",
                         # ★音源・受音点は**既定では描かない**（2026-12-14 ユーザー要望
                         #   「音源受音点はとりあえずいらない」。形を触るのに邪魔）。
                         #   描かなくても、保存する DXF には元の POINT を引き継ぐ
                         source_points=model.source_points if show_points else (),
                         receiver_points=model.receiver_points if show_points else (),
                         layer_colors=layer_colors, underlay=underlay,
                         north=north, direction=direction)
    return window.show(off_screen=off_screen, screenshot=screenshot)


def main():
    import argparse

    p = argparse.ArgumentParser(
        description="面の編集（点をクリックして面を張る・面を消す）。"
                    "元の DXF は書き換えず、別名の DXF に保存する")
    p.add_argument("target", help="DXF ファイル、またはプロジェクトフォルダ。"
                                  "まだ無い DXF の名前なら、何もない所から描き始める")
    p.add_argument("--unit", help="図面の単位（mm / m など。省略すると図面から判定）")
    p.add_argument("--layer-colors",
                   help='レイヤの色の JSON（{"レイヤ名": "#RRGGBB", ...}。'
                        "確認用の HTML と同じ指定）。無いレイヤは順に配る")
    p.add_argument("--underlay",
                   help="下絵（元の 3D データなど。.npz / .dxf / .stl / .obj / .ply）。"
                        "薄く出して、その上に面を描く。保存はしない")
    p.add_argument("--underlay-unit", help="下絵の単位（.npz は m 固定なので不要）")
    p.add_argument("--north", choices=["+X", "-X", "+Y", "-Y"],
                   help="北の向き。渡すと「見る方向」のボタンを東西南北で呼ぶ"
                        "（無ければ +X / -X / +Y / -Y / 上 / 下）")
    p.add_argument("--direction",
                   help="開いたときの見る方向（東・+X・上 など。無ければ全体）")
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
        if not (a.target.lower().endswith(".dxf") and a.underlay
                and os.path.isdir(os.path.dirname(os.path.abspath(a.target)))):
            raise SystemExit(f"見つかりません: {a.target}"
                             "（何もない所から描き始めるなら、保存する .dxf の名前と "
                             "`--underlay` を付けます）")
        print(f"[face_builder] {a.target} はまだ無いので、何もない所から描き始めます")
    try:
        underlay = None
        if a.underlay:
            underlay = load_underlay(a.underlay, unit=a.underlay_unit)
            print(f"[face_builder] 下絵: 三角形 {len(underlay):,} 枚（{a.underlay}）")
        saved = build(dxf_path, unit=unit, model=model,
                      off_screen=a.screenshot is not None, screenshot=a.screenshot,
                      layer_colors=layer_colors, show_points=a.points,
                      underlay=underlay, north=a.north, direction=a.direction)
    except ValueError as error:
        raise SystemExit(f"[face_builder] {error}")
    if saved:
        print(f"[face_builder] 新しい DXF: {saved}")
        print("[face_builder] 計算に使うときは、設定画面で DXF をこのファイルに"
              "切り替えてください（自動では切り替えません）")


if __name__ == "__main__":
    main()
