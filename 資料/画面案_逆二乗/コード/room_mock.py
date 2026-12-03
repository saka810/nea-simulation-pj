"""逆二乗タブの室の図・山数入りの楔の形状図の試作（本体には組み込まない）。"""
import sys
from pathlib import Path

sys.path.insert(0, r"C:\Users\sakayoshi\Desktop\nea-simulation-pj\geosim")
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

import wedge_absorber as wa

OUT = Path(sys.argv[1])
wa.use_japanese_font()
import wedge_report
plt.rcParams.update(wedge_report.report_style())

FILL, INK = "#e2c89a", "#5a4220"      # 今の形状図と同じ吸音材の色
FACE = "#f1e4cb"                       # 奥の壁（見えがかり）は淡く
ACC, RED = "#2C5A85", "#c62828"

# 例：躯体内寸 6000×4800×4000、楔 テーパ 450・ベース 100・空気層 50、ブロック 600 角に 3 山
LX, LY, LZ = 6000., 4800., 4000.
TAPER, BASE, AIR, BLOCK, N, CUT = 450., 100., 50., 600., 3, 40.
D = TAPER + BASE + AIR


def saw(ax, x0, along, inward, n=N, z=2):
    """切断面に出る「のこぎり形」の 1 ブロック。along・inward は単位ベクトル（2 次元）。"""
    w = BLOCK / n
    pts = []
    for i in range(n):
        s = i * w
        pts += [(s, BASE + AIR), (s + w/2 - CUT/2, D), (s + w/2 + CUT/2, D), (s + w, BASE + AIR)]
    pts = [(0, AIR)] + pts + [(BLOCK, AIR)]
    xy = [(x0[0] + a*along[0] + b*inward[0], x0[1] + a*along[1] + b*inward[1]) for a, b in pts]
    ax.add_patch(Polygon(xy, closed=True, fc=FILL, ec=INK, lw=.6, zorder=z))


def side(ax, x0, along, inward, z=2):
    """棟を横から見た 1 ブロック（棟が切断面に平行）。先端の線を細く引く。"""
    corners = [(0, AIR), (BLOCK, AIR), (BLOCK, D), (0, D)]
    xy = [(x0[0] + a*along[0] + b*inward[0], x0[1] + a*along[1] + b*inward[1]) for a, b in corners]
    ax.add_patch(Polygon(xy, closed=True, fc="#ead6b0", ec=INK, lw=.6, zorder=z))
    for b in (BASE + AIR,):
        p = [(x0[0] + a*along[0] + b*inward[0], x0[1] + a*along[1] + b*inward[1]) for a in (0, BLOCK)]
        ax.plot(*zip(*p), color=INK, lw=.4, ls=":", zorder=z)


def wall_band(ax, start, along, inward, length, phase=0):
    """壁 1 面ぶんの切断面。市松なので、のこぎり形と横向きを交互に並べる（角の納まりは省略）。"""
    k = 0
    a = 0.
    while a + BLOCK <= length + 1:
        x0 = (start[0] + a*along[0], start[1] + a*along[1])
        (saw if (k + phase) % 2 == 0 else side)(ax, x0, along, inward)
        a += BLOCK
        k += 1


def checker_face(ax, x_range, y_range, z=1, alpha=1.):
    """正面から見た楔の面（市松）。ブロックごとに棟の線を縦・横交互に引く。"""
    x0, x1 = x_range
    y0, y1 = y_range
    i = 0
    x = x0
    while x < x1 - 1:
        j = 0
        y = y0
        while y < y1 - 1:
            w, h = min(BLOCK, x1 - x), min(BLOCK, y1 - y)
            ax.add_patch(Rectangle((x, y), w, h, fc=FACE, ec="#b89a6a", lw=.5, zorder=z, alpha=alpha))
            vertical = (i + j) % 2 == 0
            for m in range(N):
                c = (m + .5) * BLOCK / N
                if vertical and c < w:
                    ax.plot([x + c]*2, [y, y + h], color="#9c7a45", lw=.8, zorder=z, alpha=alpha)
                if not vertical and c < h:
                    ax.plot([x, x + w], [y + c]*2, color="#9c7a45", lw=.8, zorder=z, alpha=alpha)
            y += BLOCK
            j += 1
        x += BLOCK
        i += 1


def hatch_slab(ax, x, y, w, h, label=None):
    ax.add_patch(Rectangle((x, y), w, h, fc="white", ec="black", hatch="////", lw=.8, zorder=1))


def dim(ax, p0, p1, text, off=(0, 0), fs=8, rot=0):
    ax.annotate("", p0, p1, arrowprops=dict(arrowstyle="<->", lw=.7, shrinkA=0, shrinkB=0))
    ax.text((p0[0] + p1[0])/2 + off[0], (p0[1] + p1[1])/2 + off[1], text, ha="center", va="center",
            fontsize=fs, rotation=rot, bbox=dict(fc="white", ec="none", pad=.5))


def traverse(ax, p0, p1, label, color=ACC, ha="left", va="bottom", dx=60, dy=60):
    ax.annotate("", p1, p0, arrowprops=dict(arrowstyle="-|>", lw=1.6, color=color,
                                            shrinkA=0, shrinkB=0, mutation_scale=11), zorder=6)
    ax.text(p1[0] + dx, p1[1] + dy, label, color=color, fontsize=8.5, ha=ha, va=va, zorder=7,
            bbox=dict(fc="white", ec="none", pad=.8, alpha=.85))


def draw_room(fig, kind):
    """kind = 'hemi'（半無響）か 'full'（無響）。上に平面図、下に断面図。"""
    t = 220.  # 躯体の厚み（描画用）
    ax1 = fig.add_axes([.06, .52, .90, .41])
    ax2 = fig.add_axes([.06, .05, .90, .40])
    cx, cy = LX/2, LY/2
    src_z = 0. if kind == "hemi" else LZ/2
    tip_floor = 0. if kind == "hemi" else D

    # ---- 平面図 ----
    ax = ax1
    for r in ((-t, -t, LX + 2*t, t), (-t, LY, LX + 2*t, t), (-t, 0, t, LY), (LX, 0, t, LY)):
        hatch_slab(ax, *r)
    if kind == "hemi":
        ax.add_patch(Rectangle((0, 0), LX, LY, fc="#eceff1", ec="none", zorder=0))
        ax.text(cx, LY*.80, "反射性の床（剛）", ha="center", fontsize=8.5, color="#607080")
    else:
        checker_face(ax, (D, LX - D), (D, LY - D), alpha=.9)
        ax.text(cx, LY*.80, "床の楔（見下ろし）", ha="center", fontsize=8.5, color="#7a5a2a",
                bbox=dict(fc="white", ec="none", pad=1, alpha=.8))
    wall_band(ax, (0, 0), (1, 0), (0, 1), LX)               # 長辺壁（手前）
    wall_band(ax, (LX, LY), (-1, 0), (0, -1), LX, 1)        # 長辺壁（奥）
    wall_band(ax, (0, LY), (0, -1), (1, 0), LY, 1)          # 短辺壁（左）
    wall_band(ax, (LX, 0), (0, 1), (-1, 0), LY)             # 短辺壁（右）
    ax.add_patch(Rectangle((D, D), LX - 2*D, LY - 2*D, fc="none", ec=RED, lw=.8, ls="-.", zorder=4))
    ax.plot(cx, cy, "o", ms=8, mfc=RED, mec="white", zorder=8)
    ax.text(cx - 140, cy - 330, "音源", color=RED, fontsize=9, zorder=8, ha="right")
    traverse(ax, (cx, cy), (D, cy), "② 短辺稜線方向", ha="left", dx=40, dy=90)
    traverse(ax, (cx, cy), (cx, D), "③ 長辺稜線方向", ha="right", dx=-60, dy=60)
    traverse(ax, (cx, cy), (LX - D, D), "④ 隅方向", ha="right", dx=-80, dy=260)
    ax.text(cx + 120, cy + 120, "① 真上（紙面の手前へ）", color=ACC, fontsize=8.5, zorder=7,
            bbox=dict(fc="white", ec="none", pad=.8, alpha=.85))
    dim(ax, (0, -t - 330), (LX, -t - 330), f"躯体内寸 {LX:.0f}")
    dim(ax, (LX + t + 330, 0), (LX + t + 330, LY), f"{LY:.0f}", rot=90)
    dim(ax, (D, LY + t + 330), (LX - D, LY + t + 330), f"楔先端間 {LX - 2*D:.0f}", fs=7.5)
    ax.set_xlim(-t - 400, LX + t + 650)
    ax.set_ylim(-t - 600, LY + t + 600)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("平面図", fontsize=10, loc="left")

    # ---- 断面図（音源を通る長手方向の断面。奥の短…長辺壁を見る） ----
    ax = ax2
    checker_face(ax, (D, LX - D), (tip_floor, LZ - D), alpha=.35)   # 奥の長辺壁（見えがかり）
    for r in ((-t, LZ, LX + 2*t, t), (-t, -t, t, LZ + 2*t), (LX, -t, t, LZ + 2*t)):
        hatch_slab(ax, *r)
    wall_band(ax, (LX, LZ), (-1, 0), (0, -1), LX)          # 天井
    wall_band(ax, (0, LZ), (0, -1), (1, 0), LZ, 1)          # 左の壁
    wall_band(ax, (LX, 0), (0, 1), (-1, 0), LZ)             # 右の壁
    if kind == "hemi":
        ax.add_patch(Rectangle((-t, -t), LX + 2*t, t, fc="#cfd8dc", ec="black", lw=1, zorder=3))
        ax.text(cx, -t/2, "反射性の床", ha="center", va="center", fontsize=8, zorder=4)
    else:
        hatch_slab(ax, -t, -t, LX + 2*t, t)
        wall_band(ax, (0, 0), (1, 0), (0, 1), LX, 1)        # 床の楔
        ax.plot([0, LX], [D + 120]*2, color="#455a64", lw=1.2, ls=(0, (6, 2)), zorder=5)
        ax.text(LX - 150, D + 200, "金網床（例）", ha="right", fontsize=7.5, color="#455a64", zorder=5)
    ax.add_patch(Rectangle((D, tip_floor), LX - 2*D, LZ - D - tip_floor, fc="none", ec=RED,
                           lw=.8, ls="-.", zorder=4))
    ax.plot(cx, src_z, "o", ms=8, mfc=RED, mec="white", zorder=8, clip_on=False)
    traverse(ax, (cx, src_z), (cx, LZ - D), "① 真上", dx=60, dy=-260)
    traverse(ax, (cx, src_z), (D, LZ - D), "② 短辺稜線方向", dx=60, dy=-330)
    if kind == "full":
        traverse(ax, (cx, src_z), (cx, D), "⑤ 真下", dx=60, dy=40)
    ax.text(LX - D - 80, LZ - D - 160, "③④ は平面図の向き", ha="right", va="top", fontsize=7.5,
            color="#555", zorder=7, bbox=dict(fc="white", ec="none", pad=.6, alpha=.85))
    dim(ax, (LX + t + 330, 0), (LX + t + 330, LZ), f"躯体内寸 {LZ:.0f}", rot=90)
    ax.set_xlim(-t - 400, LX + t + 650)
    ax.set_ylim(-t - 250, LZ + t + 250)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("断面図（音源を通る長手方向。奥の壁は見えがかり）", fontsize=10, loc="left")
    name = "半無響室" if kind == "hemi" else "無響室"
    fig.text(.06, .995, f"{name}　躯体内寸 {LX:.0f}×{LY:.0f}×{LZ:.0f}　"
             f"楔 {D:.0f}（{BLOCK:.0f} 角・{N} 山・市松）", fontsize=9, va="top", color="#333")
    fig.text(.06, .005, "赤の一点鎖線＝楔先端の面（反射の計算に使う面）。角の納まりは省略",
             fontsize=7.5, color="#666", va="bottom")


def draw_wedge_block(fig):
    """山数入りの楔の側面図（今の形状図の描き方で、ブロック 1 個を描く）。"""
    ax = fig.add_axes([.04, .04, .92, .90])
    w = BLOCK / N
    T, B, A = TAPER, BASE, AIR
    # 計算が解く 1 山（幅 W）を淡い藍で示す
    ax.add_patch(Rectangle((-80, w), T + B + A + 80, w, fc="#dfe9f3", ec="none", zorder=0))
    ax.text(-110, 1.5*w, "計算は\nこの 1 山\n（幅 W）", ha="right", va="center", fontsize=8.5, color=ACC)
    outline = [(T + B, 0)]
    for i in range(N):
        y0 = i*w
        outline += [(T, y0), (0, y0 + w/2 - CUT/2), (0, y0 + w/2 + CUT/2), (T, y0 + w)]
    outline += [(T + B, BLOCK)]
    ax.add_patch(Polygon(outline, closed=True, fc=FILL, ec=INK, lw=1.4, zorder=2))
    ax.text(T + B/2, BLOCK/2, "吸音材", ha="center", va="center", rotation=90, fontsize=9, color=INK)
    ax.add_patch(Rectangle((T + B, 0), A, BLOCK, fc="white", ec="#888", lw=.8, ls=":", zorder=1))
    ax.add_patch(Rectangle((T + B + A, -.08*BLOCK), 40, 1.16*BLOCK, fc="white", ec="black",
                           hatch="////", lw=1, zorder=2))
    ax.text(T + B + A + 20, -.12*BLOCK, "剛壁", ha="center", va="top", fontsize=9)
    for k in range(N + 1):
        ax.plot([-60, T], [k*w]*2, color="#aaa", lw=.6, ls=(0, (4, 3)), zorder=0)
    ax.annotate("", (-150, -60), (-150, -60), arrowprops=dict(arrowstyle="-"))
    ax.annotate("", (-60, 2.5*w), (-300, 2.5*w), arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.4))
    ax.text(-180, 2.5*w + 30, "入射", color=RED, fontsize=8.5, ha="center")
    xb = T + B + A + 140
    dim(ax, (xb, 0), (xb, BLOCK), f"ブロック幅 {BLOCK:.0f}", rot=90, fs=8.5)
    dim(ax, (xb - 70, w), (xb - 70, 2*w), f"W {w:.0f}", rot=90, fs=8)
    yd = BLOCK + 90
    dim(ax, (0, yd), (T, yd), f"テーパ {T:.0f}")
    dim(ax, (T, yd), (T + B, yd), "", fs=7.5)
    ax.text(T + B/2, yd + 45, f"ベース {B:.0f}", ha="center", fontsize=7.5)
    dim(ax, (T + B, yd), (T + B + A, yd), "", fs=7.5)
    ax.text(T + B + A/2, yd + 105, f"空気層 {A:.0f}", ha="center", fontsize=7.5)
    ax.text(-470, BLOCK + 260, f"{N} 山のブロック：W ＝ ブロック幅 {BLOCK:.0f} ÷ 山数 {N} ＝ {w:.0f}",
            fontsize=9.5, color="#333")
    ax.set_xlim(-480, T + B + A + 260)
    ax.set_ylim(-120, BLOCK + 300)
    ax.set_aspect("equal")
    ax.axis("off")


for kind in ("hemi", "full"):
    fig = plt.figure(figsize=(6.1, 7.9), dpi=100)
    draw_room(fig, kind)
    fig.savefig(OUT / f"room_{kind}.png", dpi=100, facecolor="white")
    plt.close(fig)
fig = plt.figure(figsize=(6.1, 6.0), dpi=100)
draw_wedge_block(fig)
fig.savefig(OUT / "wedge_block.png", dpi=100, facecolor="white")
print("ok")
