"""逆二乗の室図と偏差グラフ。画面と帳票で同じ図を使用する。"""

import numpy as np
from matplotlib.collections import LineCollection, PolyCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from wedge_absorber import _taper_fraction
from wedge_project import TIP_PLANE
from wedge_room import TRACE_NAMES


COLORS = ("#087b78", "#76339d", "#286b24", "#155db8", "#ab2973", "#3c4550", "#416900")
FILL, INK, TIP = "#e2c89a", "#5a4220", "#b43832"
REFLECTION = "#1256b0"
FLOOR = "#e5eaed"
MAX_DRAW_RIDGES = 15000


def _box(box, x, y, width, height):
    left, bottom, w, h = box
    return left + w*x, bottom + h*y, w*width, h*height


def _profile(face):
    args = face.args
    pitch = args["width"]
    if args["taper_length"] == 0:
        return np.array(((0, face.depth), (pitch, face.depth)))
    shoulder = args["air_length"] + args["base_length"]
    half_tip = pitch * _taper_fraction(args["taper_length"], args["cut_length"], 0.) / 2
    return np.array(((0, shoulder), (pitch/2 - half_tip, face.depth),
                     (pitch/2 + half_tip, face.depth), (pitch, shoulder)))


def _tiles(length, block):
    for i in range(int(np.ceil(length/block - 1e-10))):
        start = i * block
        yield start, min(block, length - start)


def _strip(ax, origin, along, inward, length, face, phase):
    origin, along, inward = map(np.asarray, (origin, along, inward))
    if face is None:
        return
    if length/face.args["width"] > MAX_DRAW_RIDGES:
        outline = np.array(((0, 0), (length, 0), (length, face.depth), (0, face.depth)))
        ax.add_collection(PolyCollection([origin + outline[:, :1]*along + outline[:, 1:]*inward],
                                         facecolor=FILL, edgecolors=INK, linewidth=.4))
        return
    profile = _profile(face)
    pitch, air = face.args["width"], face.args["air_length"]
    polygons, colors = [], []
    for index, (start, width) in enumerate(_tiles(length, face.block)):
        if (index + phase) % 2:
            outline = [(0, face.depth), (width, face.depth)]
            colors.append("#ead6b0")
        else:
            outline = []
            if face.args["taper_length"] == 0:
                outline = [(0, face.depth), (width, face.depth)]
            else:
                for offset, available in _tiles(width, pitch):
                    if available < pitch:
                        outline.extend((offset + x, y) for x, y in profile if x < available)
                        outline.append((offset + available, np.interp(available, *profile.T)))
                    else:
                        outline.extend((offset + x, y) for x, y in profile)
            colors.append(FILL)
        xy = np.array([(0, air), *outline, (width, air)])
        polygons.append(origin + (start + xy[:, :1])*along + xy[:, 1:]*inward)
    ax.add_collection(PolyCollection(polygons, facecolors=colors, edgecolors=INK, linewidth=.45, zorder=2))


def _checker(ax, width, height, face):
    if face is None:
        return
    ax.add_patch(Rectangle((0, 0), width, height, fc="#f8f2e7", ec="none", zorder=0))
    if (width/face.block + 1) * (height/face.block + 1) * face.ridges > MAX_DRAW_RIDGES:
        return
    edges, crests = [], []
    pitch = face.args["width"]
    for i, (x, w) in enumerate(_tiles(width, face.block)):
        for j, (y, h) in enumerate(_tiles(height, face.block)):
            edges.append([(x, y), (x+w, y), (x+w, y+h), (x, y+h), (x, y)])
            if face.args["taper_length"] == 0:
                continue
            if (i+j) % 2:
                crests.extend([(x, y+v), (x+w, y+v)] for v in np.arange(pitch/2, h, pitch))
            else:
                crests.extend([(x+u, y), (x+u, y+h)] for u in np.arange(pitch/2, w, pitch))
    ax.add_collection(LineCollection(edges + crests, colors="#c5ac81", linewidths=.4, zorder=1))


def _legend(fig, box, geometry, compact):
    handles = [Line2D([], [], color=COLORS[t.index], lw=1.5, label=t.name) for t in geometry.traces]
    handles += [Line2D([], [], color=TIP, marker="o", lw=0, label="音源"),
                Line2D([], [], color=TIP, ls="-.", lw=1, label="楔先端")]
    if geometry.reflection_plane != TIP_PLANE:
        handles.append(Line2D([], [], color=REFLECTION, ls="--", lw=.8, label="反射面"))
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=_box(box, 0, 0, 1, .18),
               ncols=4 if len(handles) > 9 else 3, frameon=False,
               fontsize=6 if compact else 8, columnspacing=1.0)


def _arrows(ax, geometry, project, *, compact=False):
    source = project([geometry.source])[0]
    ax.apply_aspect()
    occupied = []
    previous = []
    for trace in sorted(geometry.traces, key=lambda t: -np.linalg.norm(project(t.points[-1:])[0] - source)):
        tip = project(trace.points[-1:])[0]
        length = np.linalg.norm(tip - source)
        color = COLORS[trace.index]
        if length > 1e-10:
            direction = (tip - source) / length
            repeat = sum(np.linalg.norm(direction - old) < 1e-6 for old in previous)
            previous.append(direction)
            # 投影で重なる線は、同じ方向を保って画面上でわずかに離す。
            offset = np.array((-direction[1], direction[0])) * repeat * (np.diff(ax.get_xlim())[0] * .012)
            tip = tip + offset
            ax.annotate("", tip, source + offset, zorder=5,
                        arrowprops=dict(arrowstyle="-|>", color=color, lw=1.25,
                                        shrinkA=0, shrinkB=0, mutation_scale=9))
        point = ax.transData.transform(tip)
        for offset in ((5, 5), (5, -9), (-10, 5), (-10, -9), (14, 9), (14, -13), (-18, -13)):
            label_point = point + np.array(offset) * ax.figure.dpi / 72
            if all(np.linalg.norm(label_point - other) > (9 if compact else 12) for other in occupied):
                break
        occupied.append(label_point)
        ax.annotate(str(trace.index + 1), tip, xytext=offset, textcoords="offset points",
                    color=color, fontsize=6 if compact else 8, weight="bold", zorder=7,
                    bbox=dict(fc="white", ec="none", pad=.35, alpha=.95),
                    arrowprops=dict(arrowstyle="-", color=color, lw=.55))
    ax.plot(*source, "o", ms=5 if compact else 7, mfc=TIP, mec="white", zorder=8)


def _section(ax, geometry, *, plan, compact):
    x, y, z = geometry.shell
    lo, hi = geometry.lower, geometry.upper
    faces = geometry.faces
    height = y if plan else z
    axis = 1 if plan else 2
    ax.set_title("平面図" if plan else "長手断面図（音源を通る位置）", loc="left",
                 fontsize=8 if compact else 10)
    thickness = .027 * max(x, height)
    ax.add_patch(Rectangle((-thickness, -thickness), x+2*thickness, height+2*thickness,
                           ec="#37474f", fc="white", hatch="////", lw=.75))
    ax.add_patch(Rectangle((0, 0), x, height, ec="#37474f", fc=FLOOR if plan and faces[4] is None
                           else "white", lw=.55))
    if not plan:
        _checker(ax, x, height, faces[3])
    _strip(ax, (0, 0), (0, 1), (1, 0), height, faces[0], 0)
    _strip(ax, (x, 0), (0, 1), (-1, 0), height, faces[1], 1)
    _strip(ax, (0, 0), (1, 0), (0, 1), x, faces[axis*2], 1)
    _strip(ax, (0, height), (1, 0), (0, -1), x, faces[axis*2+1], 0)
    ax.add_patch(Rectangle((lo[0], lo[axis]), hi[0]-lo[0], hi[axis]-lo[axis],
                           fill=False, linewidth=.85, ls="-.", edgecolor=TIP, zorder=4))
    if geometry.reflection_plane != TIP_PLANE:
        low, high = geometry.reflection_lower, geometry.reflection_upper
        ax.add_patch(Rectangle((low[0], low[axis]), high[0]-low[0], high[axis]-low[axis],
                               fill=False, linewidth=.75, ls="--", edgecolor=REFLECTION, zorder=5))
    size_label = f"躯体内寸 {x*1000:g} × {height*1000:g} mm"
    ax.text(x/2, -thickness*1.45, size_label, ha="center", va="top", fontsize=6 if compact else 8)
    ax.set(xlim=(-3*thickness, x+3*thickness), ylim=(-3.5*thickness, height+2*thickness), aspect="equal")
    _arrows(ax, geometry, lambda points: np.asarray(points)[:, [0, axis]], compact=compact)
    ax.axis("off")


def draw_room(fig, geometry, *, box=(0, 0, 1, 1), compact=False, side_by_side=False):
    panels = ((.015, .26, .47, .66), (.515, .26, .47, .66)) if side_by_side else (
        (.04, .57, .92, .38), (.04, .15, .92, .38))
    for panel, plan in zip(panels, (True, False)):
        _section(fig.add_axes(_box(box, *panel)), geometry, plan=plan, compact=compact)
    _legend(fig, box, geometry, compact)


class Camera:
    def __init__(self, eye, target):
        self.eye = np.asarray(eye)
        forward = np.asarray(target) - self.eye
        self.forward = forward / np.linalg.norm(forward)
        right = np.cross(self.forward, (0, 0, 1))
        self.right = right / np.linalg.norm(right)
        self.up = np.cross(self.right, self.forward)

    def depth(self, points):
        return (np.asarray(points) - self.eye) @ self.forward

    def project(self, points):
        offset = np.asarray(points) - self.eye
        return np.column_stack((offset @ self.right, offset @ self.up)) / self.depth(points)[:, None]


def _surface(face, origin, eu, ev, normal, width, height, phase):
    origin, eu, ev, normal = map(np.asarray, (origin, eu, ev, normal))
    if face is None or (width/face.block + 1)*(height/face.block + 1)*face.ridges > MAX_DRAW_RIDGES:
        base = origin + (face.depth * normal if face else 0.)
        return [np.array([base, base+width*eu, base+width*eu+height*ev, base+height*ev])]
    polygons = []
    profile = _profile(face)
    pitch = face.args["width"]
    for i, (u, w) in enumerate(_tiles(width, face.block)):
        for j, (v, h) in enumerate(_tiles(height, face.block)):
            start = origin + u*eu + v*ev
            across, along, width_u, length_v = (ev, eu, h, w) if (i+j+phase) % 2 else (eu, ev, w, h)
            if not face.args["taper_length"]:
                base = start + face.depth*normal
                polygons.append(np.array([base, base+width_u*across,
                                          base+width_u*across+length_v*along, base+length_v*along]))
                continue
            for step, available in _tiles(width_u, pitch):
                p = profile if available == pitch else np.vstack((
                    profile[profile[:, 0] < available], [available, np.interp(available, *profile.T)]))
                p0 = start + (step+p[:, :1])*across + p[:, 1:]*normal
                p1 = p0 + length_v*along
                polygons.extend(np.array([p0[k], p0[k+1], p1[k+1], p1[k]])
                                for k in range(len(p)-1) if p[k+1, 0] > p[k, 0])
                if len(p) >= 3:
                    polygons.extend((p0, p1[::-1]))
    return polygons


def draw_perspective(fig, geometry):
    x, y, z = geometry.shell
    span = max(x, y, z)
    camera = Camera((x + .55*span, -.9*span, z + .55*span), geometry.shell/2)
    faces = geometry.faces
    polygons, base_colors = [], []
    for index, origin, u, v, normal, width, height, phase in (
        (4, (0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), x, y, 0),
        (3, (0, y, 0), (1, 0, 0), (0, 0, 1), (0, -1, 0), x, z, 1),
        (0, (0, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 0), y, z, 0),
    ):
        surface = _surface(faces[index], origin, u, v, normal, width, height, phase)
        polygons.extend(surface)
        base_colors.extend(([.72, .77, .79] if faces[index] is None else [.89, .78, .60],) * len(surface))
    depth = camera.depth([p.mean(axis=0) for p in polygons])
    order = np.argsort(-depth)
    projected = [camera.project(polygons[i]) for i in order]
    colors = []
    for i in order:
        p = polygons[i]
        normal = np.cross(p[1] - p[0], p[-1] - p[0])
        light = abs(normal @ np.array([.45, -.70, .55])) / (np.linalg.norm(normal) + 1e-14)
        colors.append(np.clip(np.array(base_colors[i]) * (.72 + .29*light), 0, 1))
    ax = fig.add_axes((.03, .16, .94, .77))
    ax.set_title("パース（天井と手前の 2 面を外して表示）", loc="left", fontsize=10)
    ax.add_collection(PolyCollection(projected, facecolors=colors, edgecolors="#76644e", linewidth=.23))
    projected_extent = list(projected)
    for lower, upper, color, style in ((np.zeros(3), geometry.shell, "#37474f", "-"),
                                       (geometry.lower, geometry.upper, TIP, "-.")):
        a, b, c = lower
        d, e, f = upper
        for edge in ([(a,b,c),(d,b,c),(d,e,c),(a,e,c),(a,b,c)],
                     [(a,b,c),(a,b,f),(a,e,f),(d,e,f),(d,e,c)], [(a,e,c),(a,e,f)]):
            xy = camera.project(edge)
            projected_extent.append(xy)
            ax.plot(*xy.T, color=color, ls=style, lw=.95, zorder=4)
    all_points = np.vstack(projected_extent)
    margin = np.ptp(all_points, axis=0).max() * .07
    ax.set(xlim=(all_points[:, 0].min()-margin, all_points[:, 0].max()+margin),
           ylim=(all_points[:, 1].min()-margin, all_points[:, 1].max()+margin), aspect="equal")
    _arrows(ax, geometry, camera.project)
    ax.axis("off")
    _legend(fig, (0, 0, 1, 1), geometry, False)


BANDS_PER_PAGE = 8
DEVIATION_COLOR = "#bd2c2c"
UPPER_COLOR = "#225fa3"
LOWER_COLOR = "#9b3737"


def draw_deviation_grid(fig, result, trace_index, columns, *, rows, compact=False, line_width=.95):
    """測線の偏差を帯域ごとに描く。距離軸の範囲は測定範囲に揃える。"""
    from matplotlib.ticker import FuncFormatter, MultipleLocator, StrMethodFormatter

    trace = result.geometry.traces[trace_index]
    end = float(result.settings.measurement_range)
    boundary = float(result.settings.evaluation_range)
    top = .828 if compact else .965
    bottom = .155 if compact else .12 / max(1, rows/3)
    step = (top - bottom) / rows
    height = fig.get_figheight()
    if not compact:
        # Qt 反映前も、スクロール領域に確保した行高を使う。
        height = max(height, (145*rows+30)/96)
    gap = 29 / (72 * height)
    font = 7 if compact else 8
    per_column = min(rows, (len(columns)+1)//2)
    for i, column in enumerate(columns):
        col, row = divmod(i, per_column)
        y = top - (row + 1)*step
        ax = fig.add_axes((.115 + .45*col, y + .55*gap, .375, step - gap))
        delta = result.deviations[trace_index][:, column]
        limit = max(3., np.ceil(np.max(np.abs(delta))))
        ax.plot(trace.distances, delta,
                color=DEVIATION_COLOR, ls="--", lw=line_width, zorder=3)
        tolerance = result.tolerance[column]
        ax.plot([0, boundary], [tolerance]*2, color=UPPER_COLOR, lw=.85)
        ax.plot([0, boundary], [-tolerance]*2, color=LOWER_COLOR, lw=.85)
        ax.axhline(0, color="#828282", lw=.55)
        ax.set(xlim=(0, end), ylim=(-limit, limit))
        ax.set_title(f"{result.frequencies[column]:g} Hz", fontsize=font + 1, pad=3)
        ax.xaxis.set_major_locator(MultipleLocator(.5 if end <= 5 else 1))
        ax.xaxis.set_major_formatter(StrMethodFormatter("{x:g}"))
        tick_step = 1 if limit <= 4 else 2
        ax.yaxis.set_major_locator(MultipleLocator(tick_step))
        # 偏差が大きい場合も目盛り線の刻みは保ち、数字だけ間引く。
        height_pt = (step - gap) * 72 * height
        label_stride = tick_step * max(1, int(np.ceil(2*limit/tick_step * font / height_pt)))
        ax.yaxis.set_major_formatter(FuncFormatter(
            lambda value, _, stride=label_stride: f"{value:g}" if round(value) % stride == 0 else ""))
        ax.tick_params(labelsize=font, length=2, pad=1.5)
        ax.grid(color="#d3d6d8", lw=.45)
        ax.set_axisbelow(True)
    fig.text(.037, (bottom + top)/2, "逆二乗則からの偏差 [dB]", rotation=90,
             ha="center", va="center", fontsize=font+1)
    fig.text(.525, bottom - (.022 if compact else .015), "音源からの距離 [m]",
             ha="center", va="center", fontsize=font+1)


def deviation_legend(fig, *, y, fontsize):
    handles = [Line2D([], [], color=color, ls=style, label=label)
               for color, style, label in ((DEVIATION_COLOR, "--", "逆二乗則からの偏差"),
                                           (UPPER_COLOR, "-", "許容上限"),
                                           (LOWER_COLOR, "-", "許容下限"))]
    fig.legend(handles=handles, loc="center", bbox_to_anchor=(.525, y), ncols=3,
               frameon=False, fontsize=fontsize)
