"""作図の吸着（スナップ）と作業面 ― `face_builder.py` の画面から使う幾何だけの部品。

2026-12-14 ユーザー要望から作った。

> おおもとの 3D データ（組から受領したやつ）があるから、そこに、簡略化する面を
> 任意にペタッと張り付けたり、描いたりしていけるようなのとか作れたりしないかな
> スナップ機能は、直角や延長などが必要になるね

**画面（VTK）に触らない**。受け取るのは「世界座標 → 画面」の行列と点の配列だけなので、
画面を出さずに試験できる（試験 [94]）。

## 考え方

- **作業面**（`Plane`）：クリックした面（下絵の壁など）の平面。作業面があるあいだ、
  クリックは「視線と作業面の交点」に落ちる。画面は 2 次元なので、こうしないと奥行きが決まらない。
- **吸着の候補**は 2 種類ある。
  - 点の候補（端点・中点・交点）… 画面の上でカーソルから `pixels` 以内にあれば、その点にする
  - 線の候補（ガイド。直角・延長・軸）… 画面の上でカーソルが線から `pixels` 以内なら、
    線の上でカーソルにいちばん近い点にする
- **優先順**：端点 → 交点（ガイドどうし）→ 中点 → ガイド（直角 → 延長 → 軸）→ 吸着なし。
  同じ種類の中では画面の上で近いもの、重なれば手前。
"""

import numpy as np

# 吸着の種類（画面の一言にそのまま出す）
END = "端点"
MID = "中点"
CROSS = "交点"
PERPENDICULAR = "直角"
EXTENSION = "延長"
AXIS = "軸"
FREE = "面の上"
NONE = "吸着なし"

GUIDE_ORDER = (PERPENDICULAR, EXTENSION, AXIS)
PARALLEL_LIMIT = 1.0e-9


def _unit(vector):
    vector = np.asarray(vector, dtype=float)
    size = float(np.linalg.norm(vector))
    return vector / size if size > 0.0 else vector


class Plane:
    """作業面。`origin` を通り `normal` に直交する平面。

    `u` は面の中の**水平な向き**（面が水平なら X）、`v` はそれに直角な面の中の向き
    （壁なら上、斜面ならいちばん急な向き）。ガイドの「軸」とグリッドの向きに使う。
    """

    def __init__(self, origin, normal):
        self.origin = np.asarray(origin, dtype=float)
        self.normal = _unit(normal)
        if float(np.linalg.norm(self.normal)) == 0.0:
            raise ValueError("作業面の向きが決まりません（面積のない面です）")
        up = np.array([0.0, 0.0, 1.0])
        u = np.cross(up, self.normal)
        if float(np.linalg.norm(u)) < 1.0e-6:       # 水平な面
            u = np.array([1.0, 0.0, 0.0])
        self.u = _unit(u)
        self.v = _unit(np.cross(self.normal, self.u))

    @classmethod
    def from_points(cls, points):
        """3 点以上を通る平面（いちばん面積の大きい 3 点の組で向きを決める）。"""
        p = np.asarray(points, dtype=float)
        if len(p) < 3:
            raise ValueError("作業面には点が 3 つ要ります")
        best, normal = 0.0, None
        for a in range(1, len(p) - 1):
            for b in range(a + 1, len(p)):
                cross = np.cross(p[a] - p[0], p[b] - p[0])
                size = float(np.linalg.norm(cross))
                if size > best:
                    best, normal = size, cross
        if normal is None or best <= 1.0e-12:
            raise ValueError("点が一直線に並んでいて、作業面が決まりません")
        return cls(p.mean(axis=0), normal)

    @classmethod
    def horizontal(cls, point):
        return cls(point, [0.0, 0.0, 1.0])

    @classmethod
    def vertical(cls, first, second):
        """2 点を通る鉛直の面（壁を描くとき）。2 点が真上・真下なら決まらない。"""
        first, second = np.asarray(first, dtype=float), np.asarray(second, dtype=float)
        along = second - first
        along[2] = 0.0
        if float(np.linalg.norm(along)) <= 1.0e-9:
            raise ValueError("2 点が真上・真下に並んでいて、鉛直の面が決まりません")
        return cls(first, np.cross(along, [0.0, 0.0, 1.0]))

    def distance(self, point):
        """点の、面からの符号つき距離。"""
        return float(np.dot(np.asarray(point, dtype=float) - self.origin, self.normal))

    def project(self, point):
        point = np.asarray(point, dtype=float)
        return point - self.distance(point) * self.normal

    def intersect(self, start, end):
        """線分ではなく**直線** start→end と面の交点。平行なら None。"""
        start, end = np.asarray(start, dtype=float), np.asarray(end, dtype=float)
        direction = end - start
        denominator = float(np.dot(direction, self.normal))
        if abs(denominator) <= PARALLEL_LIMIT * max(1.0, float(np.linalg.norm(direction))):
            return None
        t = float(np.dot(self.origin - start, self.normal)) / denominator
        return start + t * direction

    def grid(self, centre, size, cells=8):
        """面の上の格子（線分の列）。作業面を目で見るため。"""
        centre = self.project(centre)
        half = 0.5 * float(size)
        steps = np.linspace(-half, half, int(cells) + 1)
        segments = []
        for s in steps:
            segments.append((centre + s * self.u - half * self.v,
                             centre + s * self.u + half * self.v))
            segments.append((centre - half * self.u + s * self.v,
                             centre + half * self.u + s * self.v))
        return segments


class Projector:
    """世界座標 ⇔ 画面の座標 [px]。VTK の合成行列（世界 → クリップ）から作る。

    `matrix` は 4×4（列ベクトルに左から掛ける向き）、`viewport` は
    (x0, y0, x1, y1)（ウィンドウに対する割合）、`window` は (幅, 高さ) [px]。
    """

    def __init__(self, matrix, viewport=(0.0, 0.0, 1.0, 1.0), window=(1, 1)):
        self.matrix = np.asarray(matrix, dtype=float).reshape(4, 4)
        self.inverse = np.linalg.inv(self.matrix)
        self.viewport = tuple(float(v) for v in viewport)
        self.window = (float(window[0]), float(window[1]))

    def to_screen(self, points):
        """点 (N,3) → (画面の座標 (N,2), 奥行き (N,), 視点の前にあるか (N,))"""
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        clip = np.c_[points, np.ones(len(points))] @ self.matrix.T
        front = clip[:, 3] > 1.0e-9
        w = np.where(front, clip[:, 3], 1.0)
        x0, y0, x1, y1 = self.viewport
        px = (x0 + (clip[:, 0] / w + 1.0) / 2.0 * (x1 - x0)) * self.window[0]
        py = (y0 + (clip[:, 1] / w + 1.0) / 2.0 * (y1 - y0)) * self.window[1]
        return np.c_[px, py], clip[:, 3], front

    def ray(self, x, y):
        """画面の点 (x, y) を通る視線。→ (手前の点, 奥の点)"""
        x0, y0, x1, y1 = self.viewport
        nx = ((x / self.window[0]) - x0) / (x1 - x0) * 2.0 - 1.0
        ny = ((y / self.window[1]) - y0) / (y1 - y0) * 2.0 - 1.0
        ends = []
        for depth in (-1.0, 1.0):
            h = self.inverse @ np.array([nx, ny, depth, 1.0])
            ends.append(h[:3] / h[3])
        return ends[0], ends[1]


def closest_on_line(point, direction, start, end):
    """直線（`point` を通り `direction` の向き）の上で、直線 start→end にいちばん近い点。

    平行なら None。ガイドの上の「カーソルの下の点」を出すのに使う
    （start→end が視線）。
    """
    d1 = _unit(direction)
    d2 = _unit(np.asarray(end, dtype=float) - np.asarray(start, dtype=float))
    r = np.asarray(point, dtype=float) - np.asarray(start, dtype=float)
    b = float(np.dot(d1, d2))
    denominator = 1.0 - b * b
    if denominator <= 1.0e-12:
        return None
    t = (b * float(np.dot(d2, r)) - float(np.dot(d1, r))) / denominator
    return np.asarray(point, dtype=float) + t * d1


def line_intersection(p1, d1, p2, d2, tolerance=1.0e-6):
    """2 本の直線の交点。平行・ねじれ（`tolerance` より離れている）なら None。"""
    p1, p2 = np.asarray(p1, dtype=float), np.asarray(p2, dtype=float)
    a = closest_on_line(p1, d1, p2, p2 + _unit(d2))
    b = closest_on_line(p2, d2, p1, p1 + _unit(d1))
    if a is None or b is None or float(np.linalg.norm(a - b)) > tolerance:
        return None
    return (a + b) / 2.0


def guide_lines(picked, plane=None, edges=()):
    """拾った点から出るガイド。→ [(種類, 通る点, 向き), …]

    最後の点と最初の点のそれぞれから、次の向きに出す。

    - **延長**：直前の辺（最後の点）／最初の辺（最初の点）の向き、
      その点に付いている既存の辺（`edges` = [(始点, 終点), …]）の向き
    - **直角**：上の向きに、作業面の中で直角な向き（作業面が要る）
    - **軸**：作業面があれば面の中の水平と、それに直角な向き。無ければ X・Y・Z

    最初の点からも出すのは、**閉じる角**を取るため（最後の点からの直角と、
    最初の点からの直角の交点が、長方形の 4 つ目の角になる）。
    """
    picked = [np.asarray(p, dtype=float) for p in picked]
    if not picked:
        return []
    guides = []

    def add(kind, point, direction):
        direction = _unit(direction)
        if float(np.linalg.norm(direction)) == 0.0:
            return
        if plane is not None:
            # 作業面の外へ出る向きは使わない（面の上に描いているので）
            if abs(float(np.dot(direction, plane.normal))) > 1.0e-6:
                return
        for other_kind, other_point, other_direction in guides:
            if (np.allclose(other_point, point)
                    and abs(abs(float(np.dot(other_direction, direction))) - 1.0) < 1.0e-9):
                return                  # 同じ線（先に入れた種類を残す）
        guides.append((kind, point, direction))

    anchors = [(picked[-1], picked[-2] if len(picked) >= 2 else None)]
    if len(picked) >= 2:
        anchors.append((picked[0], picked[1]))
    for anchor, neighbour in anchors:
        along = []
        if neighbour is not None:
            along.append(anchor - neighbour)
        for a, b in edges:
            a, b = np.asarray(a, dtype=float), np.asarray(b, dtype=float)
            if np.linalg.norm(a - anchor) <= 1.0e-6:
                along.append(b - a)
            elif np.linalg.norm(b - anchor) <= 1.0e-6:
                along.append(a - b)
        # 直角を先に入れる（同じ線になったとき「直角」の名前を残す）
        if plane is not None:
            for direction in along:
                add(PERPENDICULAR, anchor, np.cross(plane.normal, direction))
        for direction in along:
            add(EXTENSION, anchor, direction)
        if plane is not None:
            add(AXIS, anchor, plane.u)
            add(AXIS, anchor, plane.v)
        else:
            for axis in np.eye(3):
                add(AXIS, anchor, axis)
    return guides


def resolve(cursor, projector, base=None, endpoints=(), midpoints=(), guides=(),
            pixels=14.0, scale=1.0):
    """カーソルの位置から、吸着した点を決める。→ (点 | None, 種類, 画面での距離 [px])

    `cursor` は画面の座標 (x, y)、`base` は吸着しないときの点（作業面との交点や
    面に当たった点。無ければ None）、`scale` はモデルの大きさ [m]（交点の許容に使う）。
    """
    cursor = np.asarray(cursor, dtype=float)
    start, end = projector.ray(cursor[0], cursor[1])

    def nearest_point(points):
        points = np.asarray(points, dtype=float).reshape(-1, 3)
        if not len(points):
            return None, np.inf
        screen, depth, front = projector.to_screen(points)
        distance = np.where(front, np.hypot(screen[:, 0] - cursor[0],
                                            screen[:, 1] - cursor[1]), np.inf)
        best = float(distance.min())
        if best > pixels:
            return None, best
        close = np.nonzero(distance <= best + 2.0)[0]
        return points[close[np.argmin(depth[close])]].copy(), best

    point, distance = nearest_point(endpoints)
    if point is not None:
        return point, END, distance

    guides = list(guides)
    crossings = []
    for a in range(len(guides)):
        for b in range(a + 1, len(guides)):
            if np.allclose(guides[a][1], guides[b][1]):
                continue                # 同じ点から出る線どうしは、その点で交わるだけ
            hit = line_intersection(guides[a][1], guides[a][2],
                                    guides[b][1], guides[b][2],
                                    tolerance=1.0e-6 * max(1.0, float(scale)))
            if hit is not None:
                crossings.append(hit)
    point, distance = nearest_point(crossings)
    if point is not None:
        return point, CROSS, distance

    point, distance = nearest_point(midpoints)
    if point is not None:
        return point, MID, distance

    best = (None, NONE, np.inf)
    for kind in GUIDE_ORDER:
        for guide_kind, anchor, direction in guides:
            if guide_kind != kind:
                continue
            candidate = closest_on_line(anchor, direction, start, end)
            if candidate is None:
                continue
            screen, _depth, front = projector.to_screen([candidate])
            if not front[0]:
                continue
            distance = float(np.hypot(*(screen[0] - cursor)))
            if distance <= pixels and distance < best[2]:
                best = (candidate, kind, distance)
        if best[0] is not None:
            return best

    if base is not None:
        return np.asarray(base, dtype=float), FREE, 0.0
    return None, NONE, float("inf")


def front_cut(camera_position, focal_point, offset=0.0):
    """手前を隠す切断面。→ (面の上の点, 奥向きの単位ベクトル)

    視線（カメラ → 注視点）に垂直で、注視点から `offset` [m] だけ奥
    （負なら手前）を通る面。これより手前（カメラの側）を隠す。
    """
    camera_position = np.asarray(camera_position, dtype=float)
    focal_point = np.asarray(focal_point, dtype=float)
    direction = _unit(focal_point - camera_position)
    if not np.isfinite(direction).all() or not np.linalg.norm(direction) > 0.0:
        raise ValueError("カメラと注視点が同じ位置なので、手前を隠す面を決められません")
    return focal_point + float(offset) * direction, direction


def behind_cut(points, origin, direction, tolerance=1.0e-6):
    """切断面より奥（＝隠されずに見えている側）にある点か。→ 真偽の配列"""
    points = np.asarray(points, dtype=float).reshape(-1, 3)
    return (points - np.asarray(origin, dtype=float)) @ np.asarray(direction, float) \
        >= -float(tolerance)


def edge_midpoints(segments):
    segments = np.asarray(segments, dtype=float).reshape(-1, 2, 3)
    return segments.mean(axis=1)
