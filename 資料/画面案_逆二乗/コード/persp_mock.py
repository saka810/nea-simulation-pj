"""無響室・半無響室のパース図の試作（本体には組み込まない）。

matplotlib の 3D（mplot3d）は細かい面の前後関係が崩れやすいので、透視投影を自前で計算し、
面を遠い順に塗る（画家のアルゴリズム）。天井と手前の 2 面の壁は外して中を見せる（カットアウェイ）。
使い方：python persp_mock.py <出力先> [音源 X Y Z（mm）]
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, r"C:\Users\sakayoshi\Desktop\nea-simulation-pj\geosim")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection

import wedge_report

plt.rcParams.update(wedge_report.report_style())

OUT = Path(sys.argv[1])
LX, LY, LZ = 6000., 4800., 4000.          # 躯体内寸（平面・断面の試作と同じ例）
TAPER, BASE, AIR, BLOCK, N, CUT = 450., 100., 50., 600., 3, 40.
D = TAPER + BASE + AIR
ACC, RED = "#2C5A85", "#c62828"
SKIN = np.array([0xe2, 0xc8, 0x9a]) / 255.  # 今の形状図と同じ吸音材の色


def block_faces(origin, eu, ev, ew, along_v, u_len=BLOCK, v_len=BLOCK):
    """面に貼った楔ブロック 1 個の面（3 次元の多角形の並び）。

    origin＝ブロックの角（躯体の面上）、eu・ev＝面内の 2 方向、ew＝室内向きの法線。
    along_v=True なら棟が ev に平行（山が eu 方向に並ぶ）。市松は隣で True／False を入れ替える。
    """
    o = np.asarray(origin, float)
    if not along_v:
        eu, ev = ev, eu
        u_len, v_len = v_len, u_len
    w = BLOCK / N
    faces = []
    for i in range(N):
        s = i * w
        if s + w > u_len + 1:            # 端で切れる山は描かない（試作）
            break
        prof = [(s, BASE + AIR), (s + w/2 - CUT/2, D), (s + w/2 + CUT/2, D), (s + w, BASE + AIR)]
        p0 = [o + a*eu + b*ew for a, b in prof]
        p1 = [p + v_len*ev for p in p0]
        for k in range(3):               # 斜面・先端の面・斜面
            faces.append([p0[k], p0[k + 1], p1[k + 1], p1[k]])
        faces.append(p0)                 # 両端の台形（隣の向きが違うので谷に見える）
        faces.append(p1[::-1])
    return faces


def surface(origin, eu, ev, ew, len_u, len_v, phase=0):
    """躯体の 1 面に市松で楔を敷く。"""
    faces = []
    nu, nv = int(np.ceil(len_u / BLOCK - 1e-6)), int(np.ceil(len_v / BLOCK - 1e-6))
    for i in range(nu):
        for j in range(nv):
            ul = min(BLOCK, len_u - i*BLOCK)
            vl = min(BLOCK, len_v - j*BLOCK)
            o = np.asarray(origin) + i*BLOCK*np.asarray(eu) + j*BLOCK*np.asarray(ev)
            faces += block_faces(o, np.asarray(eu, float), np.asarray(ev, float), np.asarray(ew, float),
                                 (i + j + phase) % 2 == 0, ul, vl)
    return faces


class Camera:
    def __init__(self, eye, target, fov=38.):
        self.eye = np.asarray(eye, float)
        f = np.asarray(target, float) - self.eye
        self.f = f / np.linalg.norm(f)
        r = np.cross(self.f, [0, 0, 1.])
        self.r = r / np.linalg.norm(r)
        self.u = np.cross(self.r, self.f)
        self.k = 1 / np.tan(np.radians(fov / 2))

    def depth(self, p):
        return (np.asarray(p) - self.eye) @ self.f

    def project(self, p):
        q = np.asarray(p, float) - self.eye
        z = q @ self.f
        return np.c_[self.k * (q @ self.r) / z, self.k * (q @ self.u) / z]


def shade(face):
    n = np.cross(face[1] - face[0], face[2] - face[0])
    n = n / (np.linalg.norm(n) + 1e-12)
    light = np.array([.45, -.70, .55])
    light = light / np.linalg.norm(light)
    return np.clip(SKIN * (.58 + .55*max(n @ light, -.1*(n @ light))), 0, 1)


def draw(kind, source, path):
    cam = Camera(eye=(LX*1.30, -LY*1.30, LZ*1.30), target=(LX*.40, LY*.62, LZ*.40), fov=40.)
    faces = []
    # 床（無響室は楔、半無響室は剛な床）・奥の長辺壁・左の短辺壁。天井と手前・右の壁は外す
    if kind == "full":
        faces += surface((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), LX, LY)
    faces += surface((0, LY, 0), (1, 0, 0), (0, 0, 1), (0, -1, 0), LX, LZ, 1)
    faces += surface((0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 0), LY, LZ)
    faces = [np.asarray(f) for f in faces]
    order = np.argsort([-cam.depth(f.mean(axis=0)) for f in faces])

    fig = plt.figure(figsize=(6.1, 5.2), dpi=100)
    ax = fig.add_axes([0, 0, 1, .93])
    t = 220.
    # 躯体（切り口を濃い線で）と、半無響室なら剛な床
    shell = [[(0, 0, 0), (LX, 0, 0), (LX, LY, 0), (0, LY, 0)]]
    if kind == "hemi":
        ax.add_collection(PolyCollection([cam.project(shell[0])], facecolors="#cfd8dc",
                                         edgecolors="#607d8b", lw=1, zorder=0))
    edge = lambda pts, **kw: ax.plot(*cam.project(pts).T, **kw)
    for pts in ([(0, 0, -t), (0, 0, LZ + t)], [(0, LY + t, -t), (0, LY + t, LZ + t)],
                [(0, LY + t, LZ + t), (LX + t, LY + t, LZ + t)], [(0, 0, LZ + t), (0, LY + t, LZ + t)],
                [(LX + t, LY + t, -t), (LX + t, LY + t, LZ + t)], [(0, 0, -t), (LX + t, 0, -t), (LX + t, LY + t, -t)]):
        edge(pts, color="#37474f", lw=1.6, zorder=1)
    polys = [cam.project(faces[i]) for i in order]
    colors = [shade(faces[i]) for i in order]
    ax.add_collection(PolyCollection(polys, facecolors=colors, edgecolors=(.35, .26, .13, .55),
                                     linewidths=.25, zorder=2))
    # 楔先端の面（計算に使う面）
    z0 = D if kind == "full" else 0.
    x0, x1, y0, y1, z1 = D, LX - D, D, LY - D, LZ - D
    for a, b in (((x0, y1, z0), (x1, y1, z0)), ((x0, y0, z0), (x0, y1, z0)), ((x0, y1, z0), (x0, y1, z1)),
                 ((x0, y1, z1), (x1, y1, z1)), ((x0, y0, z1), (x0, y1, z1)), ((x1, y1, z0), (x1, y1, z1)),
                 ((x0, y0, z0), (x0, y0, z1))):
        edge([a, b], color=RED, lw=.9, ls="-.", zorder=3)
    if kind == "full":   # 金網床（例）
        zg = D + 120
        for x in np.arange(0, LX + 1, 400):
            edge([(x, 0, zg), (x, LY, zg)], color="#455a64", lw=.35, alpha=.55, zorder=4)
        for y in np.arange(0, LY + 1, 400):
            edge([(0, y, zg), (LX, y, zg)], color="#455a64", lw=.35, alpha=.55, zorder=4)
    # 音源と測線
    s = np.asarray(source, float)
    targets = [("① 真上", (s[0], s[1], z1)), ("② 短辺稜線方向", (x0, s[1], z1)),
               ("③ 長辺稜線方向", (s[0], y0, z1)), ("④ 隅方向", (x0, y1, z1))]
    if kind == "full":
        targets.append(("⑤ 真下", (s[0], s[1], z0)))
    ps = cam.project([s])[0]
    for label, tp in targets:
        pt = cam.project([tp])[0]
        ax.annotate("", pt, ps, arrowprops=dict(arrowstyle="-|>", lw=1.6, color=ACC, shrinkA=0,
                                                shrinkB=0, mutation_scale=11), zorder=6)
        ax.text(*pt, " " + label, color=ACC, fontsize=8.5, zorder=7, va="center",
                bbox=dict(fc="white", ec="none", pad=.6, alpha=.85))
    ax.plot(*ps, "o", ms=9, mfc=RED, mec="white", zorder=8)
    ax.text(ps[0] + .02, ps[1] - .05, "音源", color=RED, fontsize=9, zorder=8,
            bbox=dict(fc="white", ec="none", pad=.6, alpha=.85))
    allp = np.vstack(polys + [l.get_xydata() for l in ax.lines])  # 躯体の線も枠に入れる
    ax.set_xlim(allp[:, 0].min() - .05, allp[:, 0].max() + .05)
    ax.set_ylim(allp[:, 1].min() - .05, allp[:, 1].max() + .08)
    ax.set_aspect("equal")
    ax.axis("off")
    name = "無響室" if kind == "full" else "半無響室"
    fig.text(.03, .985, f"{name}　パース（天井と手前の壁は外して表示）　音源 "
             f"X {s[0]:.0f}・Y {s[1]:.0f}・Z {s[2]:.0f}", fontsize=9, va="top", color="#333")
    fig.text(.03, .01, "赤の一点鎖線＝楔先端の面。角の納まり・端で切れる山は省略", fontsize=7.5, color="#666")
    fig.savefig(path, dpi=100, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    src = tuple(float(v) for v in sys.argv[2:5]) if len(sys.argv) >= 5 else (LX/2, LY/2, LZ/2)
    draw("full", src, OUT / "パース_無響.png")
    draw("hemi", (src[0], src[1], 0.), OUT / "パース_半無響.png")
    print("ok")
