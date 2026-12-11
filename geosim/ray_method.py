"""鏡面追跡の全受音履歴からエネルギー指標と可聴化用の応答を作る。"""

import csv

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft, rfftfreq
from scipy.io import wavfile
from scipy.signal import fftconvolve, firwin

import absorption as ab
import impulse
import reverberation as rv
import sound_level as sl
from table import band_column


# 低域でも帯域幅を分解するために、帯域幅の 6 周期ぶんを FIR に使う。
KAISER_BETA = 8.6
KERNEL_PERIODS = 6
HIT_CHUNK = 4096


def kernels(frequencies, band_width, fs):
    """帯域端と、二乗和を 1 にした対称 FIR 核。"""
    lower, upper = ab.band_edges(frequencies, band_width)
    if np.any(upper >= fs / 2):
        raise ValueError("音線法の帯域上端がナイキスト周波数以上です。帯域またはサンプリング周波数を見直してください")
    result = []
    for lo, hi in zip(lower, upper):
        width = hi - lo
        taps = 2 * int(np.ceil(KERNEL_PERIODS * fs / (2 * width))) + 1
        kernel = firwin(taps, [lo, hi], pass_zero=False, fs=fs,
                        window=("kaiser", KAISER_BETA), scale=False)
        result.append((width, kernel / np.linalg.norm(kernel)))
    return result


def reconstruct_comsol(times, pressure_squared, reflections, filter_bank, fs, samples):
    """符号付き二乗和を畳み込みで作り、符号付き平方根で帯域別の応答へ戻す。"""
    sample = np.minimum(times * fs, samples - 1)
    index = sample.astype(np.int64)
    fraction = sample - index
    right = np.minimum(index + 1, samples - 1)
    parity = 1 - 2 * (reflections % 2)
    result = np.zeros((len(filter_bank), samples))
    for band, (_, kernel) in enumerate(filter_bank):
        energy = pressure_squared[:, band]
        if not np.any(energy):
            continue
        weights = parity * energy
        train = (np.bincount(index, weights * (1 - fraction), minlength=samples)
                 + np.bincount(right, weights * fraction, minlength=samples))
        squared = fftconvolve(train, kernel * np.abs(kernel), mode="same")
        total = np.abs(squared).sum()
        if total <= np.finfo(float).eps * energy.sum():
            print(f"[音線法] 帯域 {band + 1} は反射回数の符号で相殺されたため波形を再構築できません")
            continue
        # 核の重なりと応答端で失うエネルギーを帯域全体で補う。入力の絶対レベルを保つ。
        result[band] = np.sign(squared) * np.sqrt(np.abs(squared) * (energy.sum() / total))
    return result


def reconstruct(times, pressure_squared, reflections, edges, fs, samples, *, seed=(0, 0, 0)):
    """疎な到来はパルス、密な反射は帯域別エネルギーを包絡にした雑音で合成する。"""
    bands = np.zeros((len(edges), samples))
    if not len(times):
        return bands

    # 5 ms 刻みで包絡を取り、20 区間ずつ（100 ms）エネルギーを補正する。
    # 44.1 kHz では 5 ms が端数になるので、各境界を時刻から求める。
    starts = np.ceil(np.arange(int((samples - 1) * 200 // fs) + 1) * fs / 200).astype(int)
    bins = np.minimum((times * 200).astype(int), len(starts) - 1)
    reflected = reflections > 0
    # 最初に 10 ms に 10 本以上入った区間から雑音化する。疎な区間では個別の到来を
    # 残し、密になったあとの偶然の空白では切り戻さない。直接音は常にパルスにする。
    density = np.bincount(bins[reflected] // 2, minlength=(len(starts) + 1) // 2)
    dense = np.flatnonzero(density >= 10)
    late = reflected & (bins >= 2 * dense[0]) if len(dense) else np.zeros_like(reflected)
    # 同じサンプル間隔以内の疎な到来も、正負のパルスで相殺せずエネルギーで扱う。
    # 直接音はその時刻に残し、重なった反射音だけを雑音の包絡へ移す。
    order = np.flatnonzero(~late)
    if len(order) > 1:
        order = order[np.argsort(times[order])]
        close = np.diff(times[order]) < 1 / fs
        overlapping = order[np.r_[False, close] | np.r_[close, False]]
        late[overlapping] = reflected[overlapping]
    early = ~late

    windows = starts[::20]
    sample_index = np.arange(samples)
    centres = (windows + np.r_[windows[1:], samples] - 1) / 2
    # 前後をゼロ詰めし、対称フィルタの裾が応答の反対側に回り込むのを抑える。
    pad = max(64, int(np.ceil(24 * fs / np.min(edges[:, 1] - edges[:, 0]))))
    nfft = next_fast_len(samples + 2 * pad, real=True)
    frequency = rfftfreq(nfft, 1 / fs)
    early_time = times[early] + pad / fs
    # impulse_train は sqrt(energy)/距離 のパルスを置くため、距離で割る分を戻す。
    early_energy = pressure_squared[early].T
    train_energy = early_energy * early_time ** 2
    odd = reflections[early] % 2 == 1
    trains = impulse.impulse_train(train_energy[:, ~odd], early_time[~odd], nfft, 1.0,
                                   sampling_frequency=fs)
    if np.any(odd):
        trains -= impulse.impulse_train(train_energy[:, odd], early_time[odd], nfft, 1.0,
                                        sampling_frequency=fs)
    response = slice(pad, pad + samples)
    for band, (lo, hi) in enumerate(edges):
        energy = pressure_squared[:, band]
        total = energy.sum()
        if total == 0:
            continue
        # 帯域の両端 20% を滑らかに下げ、隣の帯域への漏れと時間方向の裾を抑える。
        transition = np.clip(np.minimum(frequency - lo, hi - frequency) /
                             (0.2 * (hi - lo)), 0, 1)
        taper = transition ** 3 * (10 + transition * (-15 + 6 * transition))
        pulse = irfft(rfft(trains[band], nfft) * taper, nfft)[response]
        pulse_norm = np.sqrt(np.sum(pulse ** 2))
        if pulse_norm:
            pulse *= np.sqrt(early_energy[band].sum()) / pulse_norm

        envelope = np.bincount(bins[late], energy[late], minlength=len(starts))
        tail = np.zeros(samples)
        if np.any(envelope):
            target = np.add.reduceat(envelope, np.arange(0, len(starts), 20))
            lengths = np.diff(np.r_[starts, samples])
            power = envelope / lengths
            rng = np.random.default_rng(np.random.SeedSequence((*seed, band)))
            noise = rng.standard_normal(samples) * np.repeat(np.sqrt(power), lengths)
            excitation = np.zeros(nfft)
            # 時間窓ごとの利得は雑音の入力側で補正し、出力には必ず帯域フィルタを通す。
            # 利得は窓の中央間で補間するので、窓の境界に段差を作らない。
            for iteration in range(12):
                excitation[response] = noise
                tail = irfft(rfft(excitation) * taper, nfft)[response]
                if iteration == 11:
                    break
                measured = np.add.reduceat(tail ** 2, windows)
                log_gain = np.zeros_like(target)
                active = (target > target.max() * 1e-8) & (measured > 0)
                # 到来が窓端に集中して補正しきれない場合も、利得を急変させない。
                log_gain[active] = np.clip(
                    0.5 * (np.log(target[active]) - np.log(measured[active])),
                    -np.log(2), np.log(2))
                if np.max(np.abs(log_gain)) < 0.02:
                    break
                noise *= np.exp(np.interp(sample_index, centres, log_gain))
            tail_norm = np.sqrt(np.sum(tail ** 2))
            if tail_norm:
                tail *= np.sqrt(envelope.sum()) / tail_norm
        wave = pulse + tail
        norm = np.sqrt(np.sum(wave ** 2))
        if norm:
            bands[band] = wave * (np.sqrt(total) / norm)
        else:
            print(f"[音線法] 帯域 {band + 1} の到来が相殺され、波形を再構築できません")
    return bands


class Source:
    """受音点によらない放射・反射係数・フィルタを共有する。"""

    def __init__(self, mesh, faces, placement, emitter, ray_count, frequencies,
                 band_width, atmosphere, reflection_model, fs, *, directions=None,
                 ray_ir_method="envelope"):
        from project import validate_ray_ir_method

        validate_ray_ir_method(ray_ir_method)
        self.ir_method = ray_ir_method
        self.faces = faces
        self.placement = placement
        self.emitter = emitter
        self.frequencies = frequencies
        self.atmosphere = atmosphere
        self.air_loss = atmosphere.absorption_coefficient(ab.exact_midband(frequencies))
        self.impedance = atmosphere.density * atmosphere.sound_velocity
        self.surface_q = 4 * np.pi / placement.solid_angle
        self.launch = emitter.energy_weight(directions, frequencies, self.surface_q)
        self.ray_count = ray_count
        alpha = np.asarray([face.absorption_coefficient for face in mesh])
        if reflection_model == "impedance":
            print("[音線法] 反射履歴に入射角が無いため、計算用の垂直入射吸音率を乱入射へ変換して使います")
            alpha = ab.normal_to_random(alpha)
        self.reflection = 1 - alpha
        lower, upper = ab.band_edges(frequencies, band_width)
        if np.any(upper >= fs / 2):
            raise ValueError("音線法の帯域上端がナイキスト周波数以上です。帯域またはサンプリング周波数を見直してください")
        self.edges = np.column_stack((lower, upper))
        self.filter_bank = kernels(frequencies, band_width, fs) if ray_ir_method == "comsol" else None
        self.fs = fs

    def received(self, receiver, histories, hits, radius, max_time):
        """受音球の反射音と、遮蔽を判定した点での直接音を返す。"""
        source = self.placement.point
        velocity = self.atmosphere.sound_velocity
        reflections = np.fromiter(map(len, histories), dtype=np.int64, count=len(histories))
        selected = np.flatnonzero((reflections > 0) & (hits.chord > 0) &
                                  (hits.distance < velocity * max_time))
        distance = hits.distance[selected]
        reflection_count = reflections[selected]
        received = np.empty((len(selected), len(self.frequencies)))
        receiver_volume = 4 * np.pi * radius ** 3 / 3
        for start in range(0, len(selected), HIT_CHUNK):
            end = min(start + HIT_CHUNK, len(selected))
            indices = selected[start:end]
            walls = np.fromiter((wall for i in indices for wall in histories[i]), dtype=np.int32)
            owners = np.repeat(np.arange(len(indices)), reflection_count[start:end])
            power = np.ones((len(indices), len(self.frequencies)))
            np.multiply.at(power, owners, self.reflection[walls])
            launch = (self.launch if np.ndim(self.launch) == 0 else self.launch[hits.ray_id[indices]])
            power *= launch / (self.ray_count * self.surface_q)
            received[start:end] = (power * np.exp(-distance[start:end, None] * self.air_loss)
                                   * hits.chord[indices, None] / receiver_volume)

        delta = np.asarray(receiver) - source
        source_distance = np.linalg.norm(delta)
        if source_distance <= 0:
            raise ValueError("音線法では音源と受音点を離してください")
        direction = delta / source_distance
        if source_distance < velocity * max_time:
            # 虚像法と同じ向き（受音点から音源へ）で壁との交差を調べる。
            _, barrier, _ = self.faces.nearest_hit(np.atleast_2d(receiver), -direction[None, :])
            if barrier[0] >= source_distance:
                direct = (self.emitter.energy_weight(direction[None, :], self.frequencies, self.surface_q)
                          * np.exp(-source_distance * self.air_loss) / (4 * np.pi * source_distance ** 2))
                distance = np.r_[source_distance, distance]
                reflection_count = np.r_[0, reflection_count]
                received = np.vstack([direct, received])
        return distance, received, reflection_count, source_distance


def calculate(source, receiver, histories, hits, radius, max_time, bin_ms,
              source_power_db, measures, fit, *, seed=None):
    """エコーグラム、指標、帯域再構築と合成波形を作る。"""
    if not np.isfinite(bin_ms) or bin_ms <= 0:
        raise ValueError("音線法のエコーグラムの時間刻みは正の値にしてください")
    distance, received, reflections, source_distance = source.received(
        receiver, histories, hits, radius, max_time)
    times = distance / source.atmosphere.sound_velocity
    pressure_squared = source.impedance * received
    dt = bin_ms / 1000
    bins = max(1, int(np.ceil(max_time / dt)))
    if bins > 1 and (bins - 1) * dt >= max_time:
        bins -= 1
    index = np.minimum((times / dt).astype(int), bins - 1)
    echo = np.zeros((bins, len(source.frequencies)))
    np.add.at(echo, index, pressure_squared)
    counts = np.bincount(index, minlength=bins)
    # 回帰・時刻起点の処理に 2 点必要。CSV には実際の区間だけを残す。
    energy = echo if bins > 1 else np.pad(echo, ((0, 1), (0, 0)))
    time = np.arange(len(energy)) * dt
    rt = rv.decay_measures(time, None, frequencies=source.frequencies,
                           measures=measures, fit=fit, band_energy=energy, verbose=False)
    clarity = rv.clarity_measures(time, None, frequencies=source.frequencies,
                                 band_energy=energy, verbose=False)
    level = sl.band_levels(times if len(times) else [source_distance / source.atmosphere.sound_velocity],
                           received if len(times) else np.zeros((1, len(source.frequencies))),
                           distance if len(times) else [source_distance], source.atmosphere,
                           source.frequencies, source_power_db, source_distance,
                           reflection_count=reflections if len(times) else [0],
                           already_received=True, verbose=False)
    if not len(times):
        print("[音線法] 応答の長さ以内に届く音がありません")
    fs = source.fs
    samples = max(2, int(round(max_time * fs)))
    if source.ir_method == "comsol":
        bands = reconstruct_comsol(times, pressure_squared, reflections, source.filter_bank, fs, samples)
    else:
        if seed is None:
            # プロジェクト番号のない直接呼び出しでも、音源・受音点の位置で系列を分ける。
            points = np.asarray([source.placement.point, receiver], dtype="<f8")
            seed = tuple(points.view("<u4").ravel().tolist())
        bands = reconstruct(times, pressure_squared, reflections, source.edges, fs, samples, seed=seed)
    # 虚像法は距離 1 m の無指向パルスを通過帯域で振幅 1 とする。
    # 圧力二乗からこの単位へ戻し、単位利得の通過帯域が持つ二乗和 2Δf/fs を掛ける。
    widths = source.edges[:, 1] - source.edges[:, 0]
    wave = np.sqrt(4 * np.pi / source.impedance * 2 * widths / fs) @ bands
    if source.emitter.delay_ms:
        wave = impulse.delay_waveform(wave, source.emitter.delay_ms * fs / 1000)
    return {"echo": echo, "counts": counts, "reverberation": rt, "clarity": clarity, "level": level,
            "impulse": (np.arange(len(wave)) / fs, wave), "bin_ms": bin_ms, "fs": fs,
            "ir_method": source.ir_method}


def write(project, result, frequencies):
    """機械用 CSV と可聴化用 WAV を書き、指標と時系列を Excel にまとめる。"""
    from openpyxl import Workbook
    from workbook import _as_number

    path = lambda name: project.result_path("ray_method_" + name)
    dt = result["bin_ms"]
    with open(path("echo"), "w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["開始_ms", "終了_ms", "成分数",
                         *[band_column("p2", frequency, "Pa2") for frequency in frequencies]])
        for i, row in enumerate(result["echo"]):
            writer.writerow([i * dt, min((i + 1) * dt, project.max_time * 1000),
                             result["counts"][i], *row])
    rv.write_decay_measures(path("rt"), result["reverberation"])
    rv.write_decay_curve(path("decay"), result["reverberation"])
    rv.write_clarity_measures(path("clarity"), result["clarity"])
    sl.write_levels(path("spl"), result["level"])
    time, wave = result["impulse"]
    if result["ir_method"] == "comsol":
        print("[音線法] ★可聴化用の波形（ir_音線法）は試作段階です。応答の後半がエコーグラムと合わない"
              "ことがあるので、響きの長さの判断には使わないでください（指標には影響しません）")
    impulse.write_impulse_response(path("ir"), time, wave)
    # 浮動小数点 WAV に書き、条件ごとのピーク調整やクリップを避ける。
    wavfile.write(path("wav"), int(result["fs"]), wave.astype(np.float32))

    book = Workbook(write_only=True)
    for key, title in (("rt", "残響時間"), ("clarity", "明瞭度"), ("spl", "音圧レベル"),
                       ("echo", "エコーグラム"), ("decay", "減衰曲線")):
        sheet = book.create_sheet(title)
        with open(path(key), encoding="utf-8-sig", newline="") as stream:
            for row in csv.reader(stream):
                sheet.append([_as_number(cell) for cell in row])
    book.save(path("book"))
