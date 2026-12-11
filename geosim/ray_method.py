"""鏡面追跡の全受音履歴からエネルギー指標と可聴化用の応答を作る。"""

import csv

import numpy as np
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


def reconstruct(times, pressure_squared, reflections, filter_bank, fs, samples):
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


class Source:
    """受音点によらない放射・反射係数・フィルタを共有する。"""

    def __init__(self, mesh, faces, placement, emitter, ray_count, frequencies,
                 band_width, atmosphere, reflection_model, fs, *, directions=None):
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
        self.filter_bank = kernels(frequencies, band_width, fs)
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
              source_power_db, measures, fit):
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
    bands = reconstruct(times, pressure_squared, reflections, source.filter_bank, fs,
                        max(2, int(round(max_time * fs))))
    # 虚像法は距離 1 m の無指向パルスを通過帯域で振幅 1 とする。
    # 圧力二乗からこの単位へ戻し、単位利得の通過帯域が持つ二乗和 2Δf/fs を掛ける。
    widths = np.array([width for width, _ in source.filter_bank])
    wave = np.sqrt(4 * np.pi / source.impedance * 2 * widths / fs) @ bands
    if source.emitter.delay_ms:
        wave = impulse.delay_waveform(wave, source.emitter.delay_ms * fs / 1000)
    return {"echo": echo, "counts": counts, "reverberation": rt, "clarity": clarity, "level": level,
            "impulse": (np.arange(len(wave)) / fs, wave), "bin_ms": bin_ms, "fs": fs}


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
    # ★再構築した波形は試作段階（2026-12-11 の実測）。大規模アリーナで帯域ごとに切ると、
    #   後半がエコーグラムと合わなかった（250 Hz〜4 kHz は 1.5 s 以降で過大、63・125 Hz は過小）。
    #   指標はエコーグラムから求めるので影響しない。直すまでは毎回知らせる（TODO.md）。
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
