"""計算時のモデルと客席タイルを結果だけから復元する。"""
import json
from collections import Counter
from pathlib import Path

import numpy as np

import project as pj
from mesh import Mesh
from read_dxffile import DxfModel


def read(path):
    path = Path(path)
    if path.is_dir():
        folder = path if path.name == pj.RESULT_DIR else path / pj.RESULT_DIR
        project = pj.Project.load(folder.parent)
        saved = Path(project.existing_result_path("grid_view"))
        if not saved.is_file():
            saved = Path(project.existing_result_path("grid_view_ray"))
            if not saved.is_file():
                matches = sorted(folder.glob("*客席音圧分布.json"))
                if len(matches) != 1:
                    raise ValueError("結果フォルダの対象条件の 客席音圧分布.json を指定してください")
                saved = matches[0]
        path = saved
    data = json.loads(path.read_text(encoding="utf-8-sig"))
    model = DxfModel()
    model.mesh = [Mesh(*vertices, np.asarray(normal), name, []) for name, normal, vertices in data.pop("faces")]
    model.layer_counts = Counter(face.material for face in model.mesh)
    model.source_points = [np.asarray(p) for p in data["sources"]]
    bounds = np.vstack([f.vertexes for f in model.mesh] + [tiles(data).reshape(-1, 3)])
    model.extents = bounds.min(axis=0), bounds.max(axis=0)
    return model, data


def tiles(data):
    polygons = []
    for plane in data["planes"]:
        u, v = np.asarray(plane["axes"])
        points = np.asarray(plane["points"])
        polygons.append(points[:, None, :] + [-u-v, u-v, u+v, -u+v])
    return np.concatenate(polygons)


def attach(plotter, panel, data):
    import pyvista as pv
    quads = tiles(data)
    faces = np.column_stack((np.full(len(quads), 4), np.arange(len(quads)*4).reshape(-1, 4)))
    mesh = pv.PolyData(quads.reshape(-1, 3), faces)
    names = sorted(data["datasets"], key=lambda name: not name.startswith("合算"))
    state = [0, 0]
    def scale():
        return data.get("target_scale" if names[state[0]].endswith("_目標から逆算") else "scale")

    def values():
        levels = np.asarray(data["datasets"][names[state[0]]], float)[:, state[1]]
        if scale():
            from grid_distribution import color_indices
            return color_indices(levels, scale())
        return levels
    mesh.cell_data["Lp"] = values()
    steps = scale()
    clim = (-.5, len(steps["labels"]) - .5) if steps else data["limits"]
    actor = plotter.add_mesh(mesh, scalars="Lp", clim=clim, cmap=steps["colors"] if steps else "viridis", lighting=False,
                     nan_color="lightgrey", n_colors=len(steps["colors"]) if steps else 256,
                     annotations=dict(enumerate(steps["labels"])) if steps else None,
                     scalar_bar_args={"title": "Lp [dB]", "n_labels": 0 if steps else 5,
                                      "vertical": bool(steps)})
    def caption():
        name = names[state[0]]
        relative = "（相対）" if data["relative"] and not name.endswith("_目標から逆算") else ""
        return name + relative + "  " + data["columns"][state[1]]
    from view_model_gui import japanese_font, set_actor_text
    title = plotter.add_text(caption(), position="upper_right", font_file=japanese_font(), font_size=11)
    def change(axis, value):
        state[axis] = round(value)
        mesh.cell_data["Lp"] = values()
        limits = data["target_limits"] if names[state[0]].endswith("_目標から逆算") else data["limits"]
        steps = scale()
        if steps:
            from matplotlib.colors import to_rgba_array
            lut = actor.mapper.lookup_table
            lut.values = np.rint(255 * to_rgba_array(steps["colors"])).astype(np.uint8)
            lut.annotations = dict(enumerate(steps["labels"]))
            limits = (-.5, len(steps["labels"]) - .5)
        actor.mapper.scalar_range = limits
        set_actor_text(title, caption(), corner=3)
        plotter.render()
    if panel is not None:
        panel.heading("客席音圧分布")
        if len(names) > 1:
            panel.spinbox("音源・合算方式", (0, len(names)-1), 0, lambda k: change(0, k), fmt="%.0f", step=1)
        panel.spinbox("帯域・OA・範囲", (0, len(data["columns"])-1), 0, lambda k: change(1, k), fmt="%.0f", step=1)

