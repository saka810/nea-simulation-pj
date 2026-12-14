"""客席格子の帯域別音圧、目標 PWL、表示用スナップショット。"""
import csv
import json
from itertools import chain
from pathlib import Path

import numpy as np
from openpyxl import Workbook

import absorption as ab
import sound_level as sl
import source_mix as sx
from table import band_column


def a_correction(frequencies):
    """IEC 61672 のアナログ A 特性。1 kHz で 0 dB に正規化する。"""
    def response(f):
        x = np.square(f)
        return x**2 / ((x + 20.598997**2) * (x + 12194.217**2)
                       * np.sqrt((x + 107.65265**2) * (x + 737.86223**2)))
    return 20 * np.log10(response(ab.exact_midband(frequencies)) / response(1000.))


def range_masks(spec, frequencies, band_width):
    ranges = spec.get("ranges", [])
    if not isinstance(ranges, list):
        raise ValueError("ranges は周波数範囲の配列です")
    masks = {}
    messages = []
    for pair in ranges:
        if (not isinstance(pair, list) or len(pair) != 2
                or not all(type(x) in (int, float) and np.isfinite(x) for x in pair)
                or not 0 < pair[0] <= pair[1]):
            raise ValueError("ranges は正の周波数の [下限, 上限] を指定してください")
        low, high = pair
        name = "-".join(str(x).removesuffix(".0") for x in pair)
        mask = (low <= frequencies) & (frequencies <= high)
        if not mask.any():
            raise ValueError(f"範囲 {name} Hz に呼び中心周波数が一つもありません")
        if name not in masks:
            masks[name] = mask
            selected = frequencies[mask]
            lower, upper = ab.band_edges(selected, band_width)
            messages.append(f"{name} Hz → 中心 {selected.min():g}～{selected.max():g} Hz、"
                            f"帯域端 {lower.min():.1f}～{upper.max():.1f} Hz")
    if messages:
        print("[格子] 両端を含む呼び中心周波数で集計。実際の帯域は帯域端まで広がります。"
              + " / ".join(messages))
    return masks


def totals(bands, correction, ranges=()):
    scale = np.log(10.) / 10
    parts = [bands]
    for mask in (slice(None), *ranges):
        selected = bands[:, mask]
        present = ~np.isnan(selected).all(axis=1)
        for offsets in (0, correction[mask]):
            levels = np.full(len(bands), np.nan)
            levels[present] = np.logaddexp.reduce((selected[present] + offsets) * scale, axis=1) / scale
            parts.append(levels)
    return np.column_stack(parts)


def _mixed(items, delays, project, frequencies, methods):
    pulses = sx.merge_pulses([item["pulses"] for item in items], delays=delays)
    if pulses is None:
        return {m: np.full(len(frequencies), np.nan) for m in methods}
    args = (pulses.time, pulses.energy, pulses.distance, items[0]["atmosphere"], frequencies)
    bands = {}
    if "energy" in methods:
        bands["energy"] = sl.band_levels(*args, source_power_db=project.source_power_db,
                                          verbose=False)["levels"]
    if "coherent" in methods:
        bands["coherent"] = sl.coherent_band_levels(*args, source_power_db=project.source_power_db,
                                                     band_width=project.band_width, use_arrival_phase=True)
    return bands


def target_offset(target, columns, plane_names, values):
    band = target.get("band", "OA")
    column = {"OA": "Lp_OA_dB", "LpA_OA": "LpA_OA_dB"}.get(band) if isinstance(band, str) else None
    if column is None and isinstance(band, (int, float)):
        column = band_column("Lp", band, "dB")
    elif column is None and isinstance(band, str):
        prefix, name = ("LpA", band[4:]) if band.startswith("LpA_") else ("Lp", band)
        if "-" in name:
            column = f"{prefix}_{name}Hz_dB"
    if column not in columns:
        raise ValueError(f"逆算対象の帯域 {band!r} がありません")
    planes = target.get("planes", list(set(plane_names)))
    if not isinstance(planes, list) or not planes or set(planes) - set(plane_names):
        raise ValueError(f"逆算対象の面名を確認してください: {planes}")
    selected = np.isin(plane_names, planes)
    statistic = target.get("statistic", "mean")
    if statistic == "point":
        point = target.get("point")
        if type(point) is not int or not 1 <= point <= len(values) or not selected[point - 1]:
            raise ValueError("逆算の point は指定面に所属する受音点番号です")
        selected &= np.arange(len(values)) == point - 1
    levels = values[selected, columns.index(column)]
    # 未到達点も面積を代表するため、エネルギー 0 として平均の分母に含める。
    levels = np.where(np.isnan(levels), -np.inf, levels)
    if statistic == "mean":
        scale = np.log(10) / 10
        current = (np.logaddexp.reduce(levels * scale) - np.log(len(levels))) / scale
    elif statistic in ("max", "point"):
        current = levels.max()
    else:
        raise ValueError("逆算の statistic は mean / max / point です")
    delta = float(target["level_db"]) - current
    if not np.isfinite(delta):
        raise ValueError("逆算には有限の目標値と、対象範囲での受音が必要です")
    return delta


def _table(path, columns, rows):
    book = Workbook(write_only=True)
    sheet = book.create_sheet("計算結果")
    with path.open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        for row in chain([columns], rows):
            cells = [None if isinstance(x, float) and np.isnan(x) else
                     "−∞" if isinstance(x, float) and np.isneginf(x) else x for x in row]
            writer.writerow(cells)
            sheet.append(cells)
    book.save(path.with_suffix(".xlsx"))


def _limits(spec, datasets):
    if "color_range" in spec:
        limits = np.asarray(spec["color_range"], float)
        if limits.shape != (2,) or not np.isfinite(limits).all() or limits[1] <= limits[0]:
            raise ValueError("color_range は [下限, 上限] dB で指定してください")
        return limits.tolist()
    span = float(spec.get("color_span", 30))
    if not np.isfinite(span) or span <= 0:
        raise ValueError("color_span は正の有限値です")
    peaks = [v[np.isfinite(v)].max() for v in datasets if np.any(np.isfinite(v))]
    high = float(max(peaks, default=0))
    return [high - span, high]


def stepped_scale(limits, step):
    if type(step) not in (int, float) or not np.isfinite(step) or step <= 0:
        raise ValueError("color_step は正の有限な dB 値です")
    from matplotlib import colormaps
    from matplotlib.colors import to_hex
    low, high = limits
    count = (high - low) / step
    if count > 65534:
        raise ValueError("color_step が色範囲に対して小さすぎます")
    edges = [round(low + i * step, 12) for i in range(1, int(np.ceil(count)))]
    edges = [low, *(x for x in edges if low < x < high), high]
    labels = [f"<{low:g}", *(f"{a:g}–{b:g}" for a, b in zip(edges, edges[1:])), f">{high:g}"]
    colors = [to_hex(c) for c in colormaps["viridis"](np.linspace(0, 1, len(labels)))]
    return {"edges": edges, "labels": labels, "colors": colors}


def color_indices(values, scale):
    edges = scale["edges"]
    indices = np.searchsorted(edges, values, side="right") - (values == edges[-1])
    return np.where(np.isnan(values), np.nan, indices)


def _figures(path, planes, values, columns, limits, tag, primary, scale, suffix=""):
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    from matplotlib import colormaps
    from plots import use_japanese_font
    use_japanese_font()
    folder = Path(path.figure_dir(shared=True, source_shared=False))
    folder.mkdir(parents=True, exist_ok=True)
    corners = np.array([[-1,-1], [1,-1], [1,1], [-1,1]]) / 2
    start = 0
    for n, plane in enumerate(planes, 1):
        end = start + len(plane.points)
        polygons = plane.uv[:, None] + corners * plane.spacing
        for k, column in enumerate(columns):
            fig, ax = plt.subplots()
            try:
                layer = PolyCollection(polygons, cmap=colormaps["viridis"].with_extremes(bad="lightgrey"),
                                       edgecolors="none", clim=limits)
                layer.set_array(np.ma.masked_invalid(values[start:end, k]))
                if scale:
                    from matplotlib.colors import ListedColormap
                    layer.set_cmap(ListedColormap(scale["colors"]).with_extremes(bad="lightgrey"))
                    layer.set_clim(-.5, len(scale["colors"]) - .5)
                    layer.set_array(color_indices(values[start:end, k], scale))
                ax.add_collection(layer)
                ax.autoscale()
                ax.set(xlabel="u [m]", ylabel="v [m]", aspect="equal", title=f"{plane.name}   {column}")
                relative = path.source_power_db is None and not tag.endswith("_目標から逆算")
                bar = fig.colorbar(layer, ax=ax, label="Relative Lp [dB]" if relative else "Lp [dB]")
                if scale:
                    bar.set_ticks(range(len(scale["labels"])), labels=scale["labels"])
                fig.savefig(folder / path.prefixed(f"格子音圧_{tag}_面{n}_{column}{suffix}.png"))
                if n == 1 and k == primary:
                    fig.savefig(folder / path.prefixed(f"格子音圧分布{suffix}.png"))
            finally:
                plt.close(fig)
        start = end


def write(project, result, planes, spec, figures, *, ray=False):
    frequencies = result["frequencies"]
    ranges = range_masks(spec, frequencies, project.band_width)
    columns = [band_column("Lp", f, "dB") for f in frequencies] + ["Lp_OA_dB", "LpA_OA_dB"]
    columns.extend(f"{prefix}_{name}Hz_dB" for name in ranges for prefix in ("Lp", "LpA"))
    level_method = str(project.level_method).lower()
    methods = ["energy", "coherent"] if level_method == "both" else [level_method]
    if any(m not in ("energy", "coherent") for m in methods):
        raise ValueError("level_method は energy / coherent / both です")
    table_key, view_key, suffix = "grid_levels", "grid_view", ""
    if ray:
        methods = ["energy"]
        table_key, view_key, suffix = "grid_levels_ray", "grid_view_ray", "_音線法"
    source_results = result.get("source_results", [result])
    groups = [r.get("results", [r]) for r in source_results]
    names = [p.name for p in planes for _ in p.points]
    points = np.concatenate([p.points for p in planes])
    uv = np.concatenate([p.uv for p in planes])
    correction = a_correction(frequencies)
    data = {}
    shelves = {"合算": project}
    multi = len(groups) > 1
    for i, group in enumerate(groups, 1):
        label = f"src{i}" if multi else "合算"
        if multi:
            shelves[label] = sx.tagged(project, index=i)
        if len(group) != len(points) or not np.allclose(points, [r["receiver_point"] for r in group]):
            raise ValueError("格子と計算結果の受音点番号・座標が一致しません")
        if ray:
            ray_results = [item["ray_method"] for item in group]
            bands = np.array([item["level"]["levels"] if item["arrival_count"] else
                              np.full(len(frequencies), np.nan) for item in ray_results])
            data[label, "energy"] = totals(bands, correction, ranges.values())
            continue
        for method in methods:
            key = "coherent" if method == "coherent" else "levels"
            bands = [item["level"][key] if item["level"] else np.full(len(frequencies), np.nan)
                     for item in group]
            data[label, method] = totals(np.array(bands), correction, ranges.values())
    if multi and ray:
        # 全時間の帯域エネルギーを足す。電気遅延でエネルギー総量は変わらない。
        scale = np.log(10.) / 10
        bands = np.array([data[label, "energy"][:, :len(frequencies)]
                          for label in shelves if label != "合算"])
        missing = np.isnan(bands)
        summed = np.logaddexp.reduce(np.where(missing, -np.inf, bands) * scale, axis=0) / scale
        summed[missing.all(axis=0)] = np.nan
        data["合算", "energy"] = totals(summed, correction, ranges.values())
    elif multi:
        delays = [project._source_attributes[f"src{i+1}"].delay_ms / 1000 for i in range(len(groups))]
        mixed = [_mixed(items, delays, project, frequencies, methods) for items in zip(*groups, strict=True)]
        for method in methods:
            data["合算", method] = totals(np.array([r[method] for r in mixed]), correction, ranges.values())
    target = spec.get("target")
    if target is not None:
        if not isinstance(target, dict) or "level_db" not in target:
            raise ValueError("target に level_db を指定してください")
        for method in methods:
            values = data["合算", method]
            delta = target_offset(target, columns, names, values)
            tag = method + "_目標から逆算"
            for label in shelves:
                data[label, tag] = data[label, method] + delta
            power = sl._power_levels(project.source_power_db, len(frequencies)) + delta
            rows = [["共通（音源利得を加える前）", delta, *power]]
            for name, attr in getattr(project, "_source_attributes", {}).items():
                rows.append([name, delta, *(power + attr.gain_db)])
            _table(Path(project.result_path(table_key)).with_name(project.prefixed(f"{tag}PWL{suffix}.csv")),
                   ["目標から逆算した値", "共通オフセット_dB",
                    *[f"PWL_{f:g}Hz" for f in frequencies]], rows)
    limits_by_scale = {}
    for adjusted in {tag.endswith("_目標から逆算") for _, tag in data}:
        limits_by_scale[adjusted] = _limits(spec, [v for (_, tag), v in data.items()
                                                  if tag.endswith("_目標から逆算") == adjusted])
    scales = {flag: stepped_scale(limits, spec["color_step"]) for flag, limits in limits_by_scale.items()
              if "color_step" in spec}
    view_data = {}
    for (label, method), values in data.items():
        limits = limits_by_scale[method.endswith("_目標から逆算")]
        shelf = shelves[label]
        base = Path(shelf.result_path(table_key))
        path = base if method == methods[0] else base.with_stem(base.stem + "_" + method)
        rows = ([i+1, *pt, "到達経路なし" if np.isnan(row).all() else "受音", names[i],
                 *uv[i], method, *row] for i, (pt, row) in enumerate(zip(points, values)))
        _table(path, ["受音点", "x_m", "y_m", "z_m", "受音状態", "面名", "u_m", "v_m", "合算方式",
                      *columns], rows)
        if figures:
            primary = int(np.argmin(abs(frequencies - 1000))) if method == methods[0] else None
            _figures(shelf, planes, values, columns, limits, method, primary,
                     scales.get(method.endswith("_目標から逆算")), suffix)
        serialized = np.where(np.isfinite(values), values, None)
        if scales:
            serialized[np.isneginf(values)] = "-Infinity"
        view_data[f"{label} {method}"] = serialized.tolist()
    model = result["model"]
    snapshot = {"model_summary": model.summary(), "columns": columns, "limits": limits_by_scale[False], "target_limits": limits_by_scale.get(True),
                "datasets": view_data, "scale": scales.get(False), "target_scale": scales.get(True),
                "relative": project.source_power_db is None,
                "planes": [{"name": p.name, "points": p.points.tolist(),
                            "axes": (p.basis * p.spacing / 2).tolist()} for p in planes],
                "faces": [[f.material, f.normal.tolist(), f.vertexes.tolist()] for f in model.mesh],
                "sources": np.asarray(result.get("sources", [project.source] if project.source is not None
                                                  else model.source_points)).tolist()}
    Path(project.result_path(view_key)).write_text(json.dumps(snapshot, ensure_ascii=False,
                                                       allow_nan=False), encoding="utf-8")


def clear_previous(project):
    """棚・面数・帯域・逆算設定を変えた再実行で、同じ条件の旧出力だけを片付ける。"""
    import re
    base = Path(project.result_path("grid_levels")).parent
    shelves = [project]
    if base.is_dir():
        shelves.extend(sx.tagged(project, tag=p.name) for p in base.iterdir()
                       if p.is_dir() and re.fullmatch(r"src[1-9][0-9]*", p.name))
    method = r"(?:energy|coherent)(?:_目標から逆算)?"
    tables = rf"(?:受音点格子音圧(?:_{method})?|(?:energy|coherent)_目標から逆算PWL)(?:_音線法)?\.(?:csv|xlsx)"
    figures = rf"格子音圧(?:分布|_{method}_面\d+_LpA?_(?:OA|[\d.eE+\-]+Hz)(?:_dB)?)(?:_音線法)?\.png"
    for shelf in shelves:
        prefix = re.escape(shelf.prefixed(""))
        for folder, pattern in ((Path(shelf.result_path("grid_levels")).parent, tables),
                                (Path(shelf.figure_dir(shared=True, source_shared=False)), figures)):
            if folder.is_dir():
                for path in folder.iterdir():
                    if path.is_file() and re.fullmatch(prefix + pattern, path.name):
                        path.unlink()
    for path in project.result_candidates("grid_view_ray"):
        Path(path).unlink(missing_ok=True)

