"""音線が受音球へ運ぶ帯域別エネルギー。鏡面経路探索とは独立に追跡する。"""
import csv
from copy import copy
from pathlib import Path

import numpy as np

import absorption as ab
import mesh_method as mm
import reverberation as rv
import sound_ray as sr
from receiver_sphere import inside_sphere_batch
from source_attributes import SourceAttributes
from source_placement import hemisphere
from table import band_column, write_sectioned_table


def scattering_table(folder, layers, frequencies):
    path = Path(folder) / "散乱係数.csv"
    table = {}
    if not path.exists():
        return table
    bands = [band_column("s", f) for f in frequencies]
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        header = next(rows, [])
        if header != ["レイヤー名", *bands]:
            raise ValueError(f"{path}: 計算帯域と見出しを確認してください（レイヤー名,{','.join(bands)}）")
        for number, row in enumerate(rows, 2):
            if not row:
                continue
            name = row[0]
            if name not in layers or name in table:
                raise ValueError(f"{path}:{number}: DXF に無いレイヤまたは重複したレイヤ {name!r}")
            try:
                values = np.array(row[1:], dtype=float)
            except ValueError as error:
                raise ValueError(f"{path}:{number}: {name} の散乱係数には数値が必要です") from error
            if len(values) != len(bands) or not np.all((values >= 0) & (values <= 1)):
                raise ValueError(f"{path}:{number}: {name} の全計算帯域に 0〜1 の有限値が必要です")
            table[name] = values
    return table


def lambert(normals, rng):
    """入射側へ向けた単位法線の半球に余弦分布で放射する。"""
    axis = np.eye(3)[np.argmin(np.abs(normals), axis=1)]
    tangent = np.cross(normals, axis)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    cosine = np.sqrt(rng.random((len(normals), 1)))
    phi = rng.uniform(0, 2 * np.pi, cosine.shape)
    return (cosine * normals + np.sqrt(1 - cosine**2) *
            (np.cos(phi) * tangent + np.sin(phi) * np.cross(normals, tangent)))


def reflect(incoming, normals, scattering, energy, rng):
    projection = np.sum(incoming * normals, axis=1, keepdims=True)
    outgoing = incoming - 2 * projection * normals
    if scattering.any():
        probability = scattering.mean(axis=1, keepdims=True)
        diffuse = rng.random(probability.shape) < probability
        # 選ばれた枝の確率で割る。選ばれない枝（確率 0）の割り算は np.where が両方を
        # 計算するので警告だけ抑える（選ばれた側の確率は必ず正）。
        with np.errstate(divide="ignore", invalid="ignore"):
            energy *= np.where(diffuse, scattering, 1 - scattering) / np.where(
                diffuse, probability, 1 - probability)
        selected = diffuse[:, 0]
        inward = np.where(projection[selected] > 0, -normals[selected], normals[selected])
        outgoing[selected] = lambert(inward, rng)
    return outgoing


def validate(count, seed, radius, max_time, bin_ms):
    for value, label, minimum in ((count, "音線数", 1), (seed, "乱数の種", 0)):
        if type(value) is not int or value < minimum:
            raise ValueError(f"エコーグラムの{label}は {minimum} 以上の整数で指定してください")
    for value, label in ((radius, "受音半径"), (max_time, "応答長"), (bin_ms, "ビン幅")):
        if type(value) not in (float, int) or not np.isfinite(value) or value <= 0:
            raise ValueError(f"エコーグラムの{label}には正の有限値が必要です")


def trace(mesh, layers, table, placement, receivers, frequencies, air, emitter, *,
          count, radius, max_time, bin_ms, seed, reflection_model, two_sided):
    validate(count, seed, radius, max_time, bin_ms)
    dt = bin_ms / 1000
    bins = int(np.ceil(max_time / dt))
    if bins > 1 and (bins - 1) * dt >= max_time:
        bins -= 1  # 例：35 ms / 5 ms の浮動小数点誤差で空の最終行を作らない。
    reference = int(np.argmin(np.abs(np.log(np.asarray(frequencies) / 1000))))
    hits = np.zeros((len(receivers), bins), dtype=np.int64)
    sums = np.zeros((*hits.shape, len(frequencies)))
    squares = np.zeros(hits.shape)
    speed = air.sound_velocity
    loss = air.absorption_coefficient(ab.exact_midband(frequencies))
    rng = np.random.default_rng(seed)
    # 同じ材料を割り当てた別レイヤの散乱係数が混ざるのを防ぐ。
    faces = mm.collision_arrays(mesh, two_sided, patch_keys=[
        (face.material, layer) for face, layer in zip(mesh, layers)])
    # 遮蔽は不透過面のどちら側からでも判定する。
    barriers = copy(faces)
    barriers.two_sided = True
    alpha = np.array([face.absorption_coefficient for face in mesh])
    mirror = np.zeros(len(frequencies))
    scattering = np.array([table.get(layer, mirror) for layer in layers])
    emitter = emitter or SourceAttributes("")
    density_gain = 4 * np.pi / placement.solid_angle
    rays = sr.soundray_generator(count)
    for start in range(0, count, 4096):
        directions = rays[start:start + 4096]
        if placement.on_surface:
            directions = hemisphere(directions, placement.normal)
        origins = np.broadcast_to(placement.point, directions.shape)
        distance = np.zeros(len(origins))
        previous = None
        energy = np.ones((len(origins), len(frequencies))) * emitter.energy_weight(
            directions, frequencies, surface_q=density_gain) / (count * density_gain)
        threshold = energy * 1e-8
        while len(origins):
            face, length, node = faces.nearest_hit(origins, directions, ignore=previous)
            for index, receiver in enumerate(receivers):
                inside = inside_sphere_batch(radius, directions, origins, receiver, length)
                along = np.sum((receiver - origins[inside]) * directions[inside], axis=1)
                along = np.clip(along, 0, length[inside])
                times = (distance[inside] + along) / speed
                within = times < max_time
                if mesh and within.any():
                    rows = np.flatnonzero(inside)[within]
                    within[within] = _visible(barriers, receiver, origins, directions, rows,
                                              along[within], length, face, previous)
                b = np.minimum((times[within] / dt).astype(int), bins - 1)
                weights = energy[inside][within] * np.exp(-along[within, None] * loss)
                np.add.at(hits[index], b, 1)
                np.add.at(sums[index], b, weights)
                np.add.at(squares[index], b, weights[:, reference]**2)
            collided = (face >= 0) & (distance + length < speed * max_time)
            if not collided.any():
                break
            face = face[collided]
            incoming = directions[collided]
            normals = faces.normal[face]
            cosine = np.abs(np.sum(incoming * normals, axis=1, keepdims=True))
            energy = (energy[collided] * np.exp(-length[collided, None] * loss)
                      * sr.reflection_energy(cosine, alpha[face], reflection_model))
            outgoing = reflect(incoming, normals, scattering[face], energy, rng)
            threshold = threshold[collided]
            alive = np.any(energy > threshold, axis=1)
            directions, origins = outgoing[alive], node[collided][alive]
            distance = (distance[collided] + length[collided])[alive]
            previous, energy, threshold = face[alive], energy[alive], threshold[alive]
    effective = np.divide(sums[:, :, reference]**2, squares,
                          out=np.zeros_like(squares), where=squares > 0)
    return sums / (np.pi * radius**2), hits, effective, reference


def _visible(barriers, receiver, origins, directions, rows, reach, length, face, previous):
    """球中心と線分上の最近点の間の遮蔽。反射点から始まる距離ゼロの交差も扱う。"""
    ray = directions[rows]
    closest = origins[rows] + reach[:, None] * ray
    delta = receiver - closest
    separation = np.linalg.norm(delta, axis=1)
    blocked = np.zeros(len(rows), dtype=bool)
    ignore = np.full(len(rows), -1)
    for ids, endpoint, sign in ((face, reach == length[rows], 1),
                                (previous, reach == 0, -1)):
        if ids is None:
            continue
        end = endpoint & (ids[rows] >= 0)
        ignore[end] = ids[rows[end]]
        normal = barriers.normal[ignore[end]]
        # 終点では進行方向へ壁を抜ける場合、始点では入射側へ戻る場合に遮蔽。
        blocked[end] |= (sign * np.sum(normal * ray[end], axis=1)
                         * np.sum(normal * delta[end], axis=1) > 0)
    remote = (separation > 0) & ~blocked
    if remote.any():
        _, obstacle, _ = barriers.nearest_hit(
            closest[remote], delta[remote] / separation[remote, None], ignore=ignore[remote])
        blocked[remote] = obstacle < separation[remote]
    return ~blocked


def measures(fluence, dt):
    tail = np.cumsum(fluence[::-1], axis=0)[::-1]
    result = {name: [] for name in rv.DECAY_MEASURES}
    for energy, column in zip(fluence.T, tail.T):
        arrivals = np.flatnonzero(energy > 0)
        column = column[arrivals[0]:] if arrivals.size else column[:0]
        positive = column[column > 0]
        decay = 10 * np.log10(positive / positive[0]) if len(positive) else positive
        for name, span in rv.DECAY_MEASURES.items():
            result[name].append(rv._decay_time(decay, dt, *span))
    return result


def write(project, frequencies, fluence, hits, effective, reference, image_measures):
    from openpyxl import Workbook

    book = Workbook(write_only=True)
    sheet = book.create_sheet("音線エコーグラム")
    dt = project.ray_echogram_bin_ms
    header = ["開始_ms", "終了_ms", "命中数", band_column("N_eff", frequencies[reference]),
              *[band_column("E", f) for f in frequencies]]
    with open(project.result_path("echogram"), "w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        sheet.append(header)
        for i, row in enumerate(fluence):
            values = [i * dt, min((i + 1) * dt, project.max_time * 1000),
                      int(hits[i]), effective[i], *row]
            writer.writerow(values)
            sheet.append(values)
    rows = []
    sheet = book.create_sheet("音線法と虚音源の比較")
    sheet.append(["区分", "項目", "単位", *frequencies])
    for label, values in (("音線法", measures(fluence, dt / 1000)), ("虚音源", image_measures)):
        for name in rv.DECAY_MEASURES:
            band = values.get(name, np.full(len(frequencies), np.nan))
            rows.append((label, name, "s", band))
            sheet.append([label, name, "s", *[float(x) if np.isfinite(x) else None for x in band]])
    write_sectioned_table(project.result_path("ray_comparison"), frequencies, rows, value_label="単位")
    book.save(project.result_path("echogram_book"))
    late = hits[len(hits) // 2:]
    if np.count_nonzero(late < 100) * 2 >= len(late):
        print(f"[音線エコーグラム] {project.result_dir()}：後半の {len(late)} ビン中 "
              f"{np.count_nonzero(late < 100)} ビンが100命中未満です。音線本数を増やしてください")
