"""鏡面追跡の全受音履歴からエネルギー指標と可聴化用の応答を作る。"""

import csv
from itertools import chain

import numpy as np
from scipy.fft import irfft, next_fast_len, rfft, rfftfreq
from scipy.io import wavfile
from scipy.signal import butter, fftconvolve, firwin, sosfiltfilt

import absorption as ab
import impulse
import reverberation as rv
import sound_level as sl
from table import band_column


# 低域でも帯域幅を分解するために、帯域幅の 6 周期ぶんを FIR に使う。
KAISER_BETA = 8.6
KERNEL_PERIODS = 6
PULSE_SEPARATION_PERIODS = 1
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
    times = np.asarray(times, dtype=float)

    # 5 ms 刻みで包絡を取り、20 区間ずつ（100 ms）エネルギーを補正する。
    # 44.1 kHz では 5 ms が端数になるので、各境界を時刻から求める。
    starts = np.ceil(np.arange(int((samples - 1) * 200 // fs) + 1) * fs / 200).astype(int)
    bins = np.minimum((times * 200).astype(int), len(starts) - 1)
    reflected = reflections > 0
    # 最初に 10 ms に 10 本以上入った区間から雑音化する。疎な区間では個別の到来を
    # 残し、密になったあとの偶然の空白では切り戻さない。直接音は常にパルスにする。
    density = np.bincount(bins[reflected] // 2, minlength=(len(starts) + 1) // 2)
    dense = np.flatnonzero(density >= 10)
    dense_tail = reflected & (bins >= 2 * dense[0]) if len(dense) else np.zeros_like(reflected)
    order = np.flatnonzero(~dense_tail)
    order = order[np.argsort(times[order], kind="stable")]
    lengths = np.diff(np.r_[starts, samples])

    # 対称フィルタの裾が応答の反対側に回り込まないよう前後に余白を取る。
    min_width = np.min(edges[:, 1] - edges[:, 0])
    pad = max(64, int(np.ceil(24 * fs / min_width)))
    nfft = next_fast_len(samples + 2 * pad, real=True)
    frequency = rfftfreq(nfft, 1 / fs)
    response = slice(pad, pad + samples)
    for band, (lo, hi) in enumerate(edges):
        energy = pressure_squared[:, band]
        total = energy.sum()
        if total == 0:
            continue
        # 下端周波数の 1 周期より近い到来は、その帯域での干渉を抑えるため反射だけを雑音化する。
        active_order = order[energy[order] > 0]
        late = dense_tail.copy()
        separation = max(1 / fs, PULSE_SEPARATION_PERIODS / lo)
        if len(active_order) > 1:
            close = np.diff(times[active_order]) < separation
            overlapping = active_order[np.r_[False, close] | np.r_[close, False]]
            late[overlapping] = reflected[overlapping]
        sparse_reflections = active_order[reflected[active_order]]
        if len(sparse_reflections):
            first_dense_time = np.min(times, where=dense_tail & (energy > 0), initial=np.inf)
            late[sparse_reflections] |= first_dense_time - times[sparse_reflections] < separation
        early = active_order[~late[active_order]]
        early_time = times[early] + pad / fs
        # impulse_train は sqrt(energy)/距離 のパルスを置くため、距離で割る分を戻す。
        train_energy = energy[early] * early_time ** 2
        odd = reflections[early] % 2 == 1
        train = impulse.impulse_train(train_energy[None, ~odd], early_time[~odd], nfft, 1.0,
                                      sampling_frequency=fs)[0]
        if np.any(odd):
            train -= impulse.impulse_train(train_energy[None, odd], early_time[odd], nfft, 1.0,
                                           sampling_frequency=fs)[0]
        # 帯域の両端 20% を滑らかに下げ、隣の帯域への漏れと時間方向の裾を抑える。
        transition = np.clip(np.minimum(frequency - lo, hi - frequency) /
                             (0.2 * (hi - lo)), 0, 1)
        taper = transition ** 3 * (10 + transition * (-15 + 6 * transition))
        pulse = irfft(rfft(train) * taper, nfft)[response]
        pulse_norm = np.sqrt(np.sum(pulse ** 2))
        if pulse_norm:
            pulse *= np.sqrt(energy[early].sum()) / pulse_norm

        envelope = np.bincount(bins[late], energy[late], minlength=len(starts))
        wave = pulse
        if np.any(envelope):
            target = np.bincount(bins, energy, minlength=len(starts))
            rng = np.random.default_rng(np.random.SeedSequence((*seed, band)))
            direct_bin = bins[early[0]] if len(early) == 1 and not reflected[early[0]] else None
            wave = _match_envelope(pulse, envelope, target, starts, lengths, rng, taper,
                                   pad, nfft, fs, lo, hi, direct_bin)
        norm = np.sqrt(np.sum(wave ** 2))
        if norm:
            bands[band] = wave * (np.sqrt(total) / norm)
        else:
            print(f"[音線法] 帯域 {band + 1} の到来が相殺され、波形を再構築できません")
    return bands


def _match_envelope(pulse, envelope, target, starts, lengths, rng, taper, pad, nfft, fs, lo, hi,
                    direct_bin):
    """雑音を帯域に制限し、パルスを足した二乗和をエコーグラムに近づける。"""
    samples = len(pulse)
    width = hi - lo
    noise = rng.standard_normal(samples) * np.repeat(np.sqrt(envelope / lengths), lengths)
    breaks = np.arange(0, len(starts), 20)
    # 末尾まで反射が続く場合は、最後の 100 ms の前半と後半を別々に補正する。
    sustained = (len(starts) >= 20 and np.count_nonzero(envelope[-10:]) >= 5
                 and np.any(envelope[-2:]))
    if sustained:
        breaks = np.unique(np.r_[breaks[breaks < len(starts) - 20],
                                 len(starts) - 20, len(starts) - 10])
    windows = starts[breaks]
    ends = np.r_[windows[1:], samples]
    centres = (windows + ends - 1) / 2
    # 応答開始直後にも成分がある場合は、無音との境界を含む先頭窓も測り直す。
    # 過去側へ雑音を外挿せず、先頭窓に属する反射の雑音だけを補正する。
    boundary_windows = []
    if np.any(target[starts < fs / width]) and np.any(envelope[starts < ends[0]]):
        boundary_windows.append((0, 1))
    if sustained:
        boundary_windows.append((len(windows) - 2, len(windows)))
    target = np.add.reduceat(target, breaks)
    pulse_energy = np.add.reduceat(pulse ** 2, windows)
    # 雑音の入力がない窓の測定値には、隣の窓からフィルタの裾が入る。
    # その値で利得を求めると、補間を介して隣の窓の励振まで変えてしまう。
    has_noise = np.add.reduceat(envelope, breaks) > 0
    active = has_noise & (target > target.max() * 1e-8)
    direct_window = None
    direct_energy = 0.0
    if direct_bin is not None:
        index = np.searchsorted(breaks, direct_bin, side="right") - 1
        if index + 1 < len(active) and not has_noise[index] and active[index + 1]:
            direct_window = index
            direct_energy = pulse_energy[index]

    filtered_pulses = []
    if boundary_windows:
        # 切断で帯域外へ漏れる分は、前後を無音とした保存波形を帯域で測り直す。
        # 補正用の測定だけに往復フィルタを使い、保存する波形には掛けない。
        analysis_pad = int(np.ceil(24 * fs / width))
        sos = butter(8, (lo, hi), fs=fs, btype="bandpass", output="sos")

        def filter_boundary(wave, start, end):
            left = max(0, start - analysis_pad)
            right = min(samples, end + analysis_pad)
            leading = analysis_pad if left == 0 else 0
            trailing = analysis_pad if right == samples else 0
            padded = np.pad(wave[left:right], (leading, trailing))
            offset = start - left + leading
            return sosfiltfilt(sos, padded, padtype=None)[offset:offset + end - start]

        for first, stop in boundary_windows:
            component = filter_boundary(pulse, windows[first], ends[stop - 1])
            local_starts = windows[first:stop] - windows[first]
            pulse_energy[first:stop] = np.add.reduceat(component ** 2, local_starts)
            filtered_pulses.append(component)
    pulse_gain = 1.0
    sample_index = np.arange(samples)
    response = slice(pad, pad + samples)
    excitation = np.zeros(nfft)
    for iteration in range(12):
        excitation[response] = noise
        tail = irfft(rfft(excitation) * taper, nfft)[response]
        measured = np.add.reduceat(tail ** 2, windows)
        cross = np.add.reduceat(pulse * tail, windows)
        if direct_window is not None and direct_energy > 0:
            # 単独の直接音が窓境界に近いと、パルスのエネルギーが次の窓にも入る。
            # ここでは直接音の振幅だけを調整し、次の窓ではパルスの裾も含めて雑音を補正する。
            pulse_cross = cross[direct_window] / direct_energy
            pulse_target = max(0, target[direct_window] - measured[direct_window]) / direct_energy
            pulse_gain = np.clip(np.sqrt(pulse_cross ** 2 + pulse_target) - pulse_cross, .5, 2)
        if iteration == 11:
            break
        for (first, stop), component in zip(boundary_windows, filtered_pulses):
            filtered_tail = filter_boundary(tail, windows[first], ends[stop - 1])
            local_starts = windows[first:stop] - windows[first]
            measured[first:stop] = np.add.reduceat(filtered_tail ** 2, local_starts)
            cross[first:stop] = np.add.reduceat(component * filtered_tail, local_starts)
        # ||pulse + g*tail||² = target の非負の解を使い、干渉の交差項も含めて補正する。
        remaining = np.maximum(target - pulse_gain ** 2 * pulse_energy, 0)
        adjust = active & (measured > 0)
        gain = np.ones_like(target)
        normalized_cross = pulse_gain * cross[adjust] / measured[adjust]
        gain[adjust] = (np.sqrt(normalized_cross ** 2 + remaining[adjust] / measured[adjust])
                        - normalized_cross)
        log_gain = np.log(np.clip(gain, .5, 2))
        if np.max(np.abs(log_gain)) < .005:
            break
        # 利得は窓の中央間で補間し、雑音に掛けてから毎回帯域フィルタを通す。
        noise *= np.exp(np.interp(sample_index, centres, log_gain))
    return pulse_gain * pulse + tail


class Source:
    """受音点によらない放射・反射係数・フィルタを共有する。"""

    def __init__(self, mesh, faces, placement, emitter, ray_count, frequencies,
                 band_width, atmosphere, reflection_model, fs, *, directions=None,
                 ray_ir_method="envelope", direct_only=False, waveform=True, scattering=None):
        from project import validate_ray_ir_method

        validate_ray_ir_method(ray_ir_method)
        self.ir_method = ray_ir_method
        self.waveform = waveform
        self.faces = faces
        self.placement = placement
        self.emitter = emitter
        self.frequencies = frequencies
        self.band_width = band_width
        self.atmosphere = atmosphere
        self.air_loss = atmosphere.absorption_coefficient(ab.exact_midband(frequencies))
        self.impedance = atmosphere.density * atmosphere.sound_velocity
        self.surface_q = 4 * np.pi / placement.solid_angle
        self.launch = None if direct_only else emitter.energy_weight(directions, frequencies, self.surface_q)
        self.ray_count = ray_count
        alpha = np.asarray([face.absorption_coefficient for face in mesh])
        if reflection_model == "impedance" and not direct_only:
            print("[音線法] 反射履歴に入射角が無いため、計算用の垂直入射吸音率を乱入射へ変換して使います")
            alpha = ab.normal_to_random(alpha)
        self.scattering = scattering
        self.reflection = 1 - alpha
        lower, upper = ab.band_edges(frequencies, band_width)
        if waveform and np.any(upper >= fs / 2):
            raise ValueError("音線法の帯域上端がナイキスト周波数以上です。帯域またはサンプリング周波数を見直してください")
        self.edges = np.column_stack((lower, upper))
        self.filter_bank = kernels(frequencies, band_width, fs) if waveform and ray_ir_method == "comsol" else None
        self.fs = fs

    def received(self, receiver, histories, hits, radius, max_time):
        """受音球の反射音と、遮蔽を判定した点での直接音を返す。"""
        source = self.placement.point
        velocity = self.atmosphere.sound_velocity
        reflections = np.fromiter(map(len, histories), dtype=np.int64, count=len(histories))
        selected = np.flatnonzero((reflections > 0) & (hits.chord > 0) &
                                  (hits.distance < velocity * max_time))
        distance = hits.distance[selected]
        if hits.direction is None and len(selected):
            raise ValueError("音線法の受音履歴に最後の区間の入射方向がありません")
        incoming = hits.direction[selected] if len(selected) else np.empty((0, 3))
        reflection_count = reflections[selected]
        received = np.empty((len(selected), len(self.frequencies)))
        receiver_volume = 4 * np.pi * radius ** 3 / 3
        for start in range(0, len(selected), HIT_CHUNK):
            end = min(start + HIT_CHUNK, len(selected))
            indices = selected[start:end]
            counts = reflection_count[start:end]
            walls = np.fromiter(chain.from_iterable(map(histories.__getitem__, indices)),
                                dtype=np.int32, count=int(counts.sum()))
            offsets = np.r_[0, np.cumsum(counts[:-1])]
            power = np.multiply.reduceat(self.reflection[walls], offsets, axis=0)
            if self.scattering is not None:
                self.scattering.correct(power, walls, offsets, hits.ray_id[indices])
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
                incoming = np.vstack([direction, incoming])
        return distance, received, reflection_count, source_distance, incoming


def calculate(source, receiver, histories, hits, radius, max_time, bin_ms,
              source_power_db, measures, fit, *, noise_level_db=None, seed=None, direct_pulses=None):
    """エコーグラム、指標、帯域再構築と合成波形を作る。"""
    if not np.isfinite(bin_ms) or bin_ms <= 0:
        raise ValueError("音線法のエコーグラムの時間刻みは正の値にしてください")
    if direct_pulses is None:
        distance, received, reflections, source_distance, incoming = source.received(
            receiver, histories, hits, radius, max_time)
        times = distance / source.atmosphere.sound_velocity
    else:
        # 遮蔽・放射・経路長は虚像法と同じ直接音のパルス列を使う。
        times, distance = direct_pulses.time, direct_pulses.distance
        reflections = direct_pulses.reflection_count
        # 虚像法のパルス列は受音点から音源を見る向き。
        incoming = -direct_pulses.direction
        source_distance = float(np.linalg.norm(np.asarray(receiver) - source.placement.point))
        received = sl.received_energy(times, direct_pulses.energy, distance,
                                      source.atmosphere, source.frequencies)
    spectrum, total, sti = None, None, None
    if ab.is_third_octave(source.band_width):
        print("[音線法の STI] 1/3 オクターブでは出しません。STI が要るときは帯域幅を 1/1 にしてください")
    else:
        # 直接音を含む到来時刻で集計する。音源合成用には小さな複素和と総和だけを残す。
        spectrum = np.zeros((len(sl.MODULATION_FREQUENCIES), len(source.frequencies)), complex)
        for start in range(0, len(times), HIT_CHUNK):
            block = slice(start, start + HIT_CHUNK)
            spectrum += sl.modulation_sum(times[block], received[block])
        total = received.sum(axis=0)
        sti = sl.sti_from_modulation_sum(spectrum, total, source.frequencies, source.atmosphere,
                                        source_power_db, noise_level_db)
    pressure_squared = source.impedance * received
    dt = bin_ms / 1000
    bins = max(1, int(np.ceil(max_time / dt)))
    if bins > 1 and (bins - 1) * dt >= max_time:
        bins -= 1
    in_window = times < max_time
    echo_times, echo_energy, echo_reflections = times[in_window], pressure_squared[in_window], reflections[in_window]
    index = np.minimum((echo_times / dt).astype(int), bins - 1)
    echo = np.column_stack([np.bincount(index, band, minlength=bins) for band in echo_energy.T])
    counts = np.bincount(index, minlength=bins)
    rt, clarity = (echo_measures(echo, bin_ms, source.frequencies, measures, fit)
                   if direct_pulses is None else (None, None))
    level = sl.band_levels(times if len(times) else [source_distance / source.atmosphere.sound_velocity],
                           received if len(times) else np.zeros((1, len(source.frequencies))),
                           distance if len(times) else [source_distance], source.atmosphere,
                           source.frequencies, source_power_db, source_distance,
                           reflection_count=reflections if len(times) else [0],
                           already_received=True, verbose=False)
    if not len(echo_times):
        print("[音線法] 応答の長さ以内に届く音がありません")
    wave = (_waveform(source, receiver, echo_times, echo_energy, echo_reflections, max_time, seed)
            if getattr(source, "waveform", True) else None)
    direct = np.flatnonzero(echo_reflections == 0)
    arrivals = {"time": times, "distance": distance, "direction": incoming,
                "received": received, "reflections": reflections}
    return {"echo": echo, "counts": counts, "reverberation": rt, "clarity": clarity, "level": level,
            "arrivals": arrivals,
            "sti": sti, "modulation_sum": spectrum, "received_total": total,
            "impulse": wave, "arrival_count": len(times), "bin_ms": bin_ms, "fs": source.fs,
            "ir_method": source.ir_method, "max_time": max_time, "frequencies": source.frequencies,
            "first_arrival": float(echo_times.min()) if len(echo_times) else 0.0,
            "delay_ms": source.emitter.delay_ms,
            "direct_bin": int(index[direct[0]]) if len(direct) else None,
            "direct_energy": echo_energy[direct].sum(axis=0)}


def _waveform(source, receiver, times, pressure_squared, reflections, max_time, seed):
    """到来エネルギーを帯域波形に戻す。"""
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
    return np.arange(len(wave)) / fs, wave


def echo_measures(echo, bin_ms, frequencies, measures, fit):
    """指標計算で共用する。回帰・時刻起点の処理に最低 2 点必要。"""
    energy = echo if len(echo) > 1 else np.pad(echo, ((0, 1), (0, 0)))
    time = np.arange(len(energy)) * (bin_ms / 1000)
    rt = rv.decay_measures(time, None, frequencies=frequencies,
                           measures=measures, fit=fit, band_energy=energy, verbose=False)
    clarity = rv.clarity_measures(time, None, frequencies=frequencies,
                                 band_energy=energy, verbose=False)
    return rt, clarity


RAY_TABLES = (("rt", "残響時間"), ("clarity", "明瞭度"), ("spl", "音圧レベル"), ("sti", "STI"),
              ("echo", "エコーグラム"), ("decay", "減衰曲線"))


def write_workbook(project, keys):
    """音線法の CSV を対応する Excel のシートにまとめる。"""
    from openpyxl import Workbook
    from workbook import _as_number

    book = Workbook(write_only=True)
    for key, title in RAY_TABLES:
        if key not in keys:
            continue
        sheet = book.create_sheet(title)
        with open(project.result_path("ray_method_" + key), encoding="utf-8-sig", newline="") as stream:
            for row in csv.reader(stream):
                sheet.append([_as_number(cell) for cell in row])
    book.save(project.result_path("ray_method_book"))


def write(project, result, frequencies, *, warn_comsol=True):
    """機械用 CSV と可聴化用 WAV を書き、指標と時系列を Excel にまとめる。"""
    path = lambda name: project.result_path("ray_method_" + name)
    arrivals = result["arrivals"]
    header = ["reflection_count", "time_s", "distance_m", "dir_x", "dir_y", "dir_z",
              *[band_column("energy", f) for f in frequencies]]
    with open(path("pulses"), "w", encoding="utf-8", newline="") as stream:
        stream.write(",".join(header) + "\n")
        for start in range(0, len(arrivals["time"]), HIT_CHUNK):
            block = slice(start, start + HIT_CHUNK)
            rows = np.column_stack([arrivals[key][block] for key in
                                    ("reflections", "time", "distance", "direction", "received")])
            np.savetxt(stream, rows, delimiter=",", fmt="%.12g")
    dt = result["bin_ms"]
    with open(path("echo"), "w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["開始_ms", "終了_ms", "成分数",
                         *[band_column("p2", frequency, "Pa2") for frequency in frequencies]])
        for i, row in enumerate(result["echo"]):
            writer.writerow([i * dt, min((i + 1) * dt, project.max_time * 1000),
                             result["counts"][i], *row])
    keys = ["echo", "spl"]
    if result["reverberation"] is not None:
        rv.write_decay_measures(path("rt"), result["reverberation"])
        rv.write_decay_curve(path("decay"), result["reverberation"])
        keys.extend(("rt", "decay"))
    if result["clarity"] is not None:
        rv.write_clarity_measures(path("clarity"), result["clarity"])
        keys.append("clarity")
    sl.write_levels(path("spl"), result["level"])
    sti = result["sti"]
    if sti is not None:
        sl.write_sti(path("sti"), sti)
        keys.append("sti")
    if result["impulse"] is not None:
        time, wave = result["impulse"]
        if warn_comsol and result["ir_method"] == "comsol":
            print("[音線法] ★可聴化用の波形（ir_音線法）は試作段階です。応答の後半がエコーグラムと合わない"
                  "ことがあるので、響きの長さの判断には使わないでください（指標には影響しません）")
        impulse.write_impulse_response(path("ir"), time, wave)
        # 浮動小数点 WAV に書き、条件ごとのピーク調整やクリップを避ける。
        wavfile.write(path("wav"), int(result["fs"]), wave.astype(np.float32))

    write_workbook(project, keys)
