"""**音源が複数あるときの結果の見方**（合成）。

2026-09-15 ユーザー要望（不具合報告 ⑨ の直し方の相談）:

> 複数音源の場合は、音源 1 つずつ計算して。その後、S1 の場合の結果を見るのか、
> S2 の結果を見るのか、S1 と S2 の結果の平均を見るのか、S1 と S2 の
> インパルス応答を重ね合わせてそこから結果を出すのか、重ね合わせる場合
> 時間遅れを考慮するのか、結果の見方は選択できるようにして欲しい。

**計算そのものは音源 1 点ずつ**（`run_project.run`）。ここはその結果を
組み合わせるだけで、★**音線追跡もバックトレースもやり直さない**
（`view_images.py` や `summary.py` と同じ流儀）。

置き場（`結果/` の下の棚）:

    結果/src1/rec1/   … 音源 1 だけの結果（S1 を見る）
    結果/src2/rec1/   … 音源 2 だけの結果（S2 を見る）
    結果/合成_平均/rec1/                   … 指標の平均（ISO 3382 の作法）
    結果/合成_重ね合わせ/rec1/             … パルス列を**時間差ありのまま**重ねる
    結果/合成_重ね合わせ_時間差なし/rec1/  … 音源ごとに直接音を 0 s に揃えてから重ねる

3 つの違い（★ここが判断の分かれ目）:

  ・**平均** … 音源位置ごとに測って平均する ISO 3382 の作法。
    「1 つずつ鳴らしたときの代表値」。干渉は起きない（別々の測定の平均なので）
  ・**重ね合わせ（時間差あり）** … **2 台を同時に鳴らした**ときの音。
    音源から受音点までの伝搬遅れがそのまま入るので、**2 つの音が干渉する**。
    PA のように実際に同時に鳴らす使い方はこれ
  ・**重ね合わせ（時間差なし）** … 音源ごとに**自分の直接音を 0 s に揃えて**から
    重ねる。伝搬距離の違いによる到達時刻のずれを消した形。
    ★**大きさ（距離減衰・空気吸収）はそのまま**で、時刻だけ揃える

音源.xlsx の利得・指向性は各棚のパルスエネルギーに織り込み済み。
個別に波形を合成し、計算時に保存した電気遅延を適用して重ねる。
レベル・STI の集計用パルスは距離を保持したまま時刻をずらす。

使い方（計算のあとで見方を足したくなったとき。計算はやり直さない）:

    cd geosim
    python source_mix.py "C:\\...\\プロジェクト"
"""

import os

import numpy as np

import absorption as ab
import loop_noredundancy as ln
import project as pj
import reverberation as rv
from atmosphere import Atmosphere

# 見方（`project.json` の `source_combination`）
MIX_NONE = "個別のみ"
MIX_AVERAGE = "平均"
MIX_SUM = "重ね合わせ"
MIX_SUM_ALIGNED = "重ね合わせ_時間差なし"
MIX_ALL = "すべて"

# 設定画面に出す選択肢（表示文, 値）。**個別（音源ごと）は必ず作る**ので、
# ここで選ぶのは「そのうえでどの合成を作るか」
MIX_CHOICES = [
    ("すべて（個別＋平均＋重ね合わせ 2 通り）", MIX_ALL),
    ("個別のみ（音源ごとの結果だけ）", MIX_NONE),
    ("個別＋平均（音源位置ごとの平均。ISO 3382 の作法）", MIX_AVERAGE),
    ("個別＋重ね合わせ（同時に鳴らす。時間差あり）", MIX_SUM),
    ("個別＋重ね合わせ（直接音を揃える。時間差なし）", MIX_SUM_ALIGNED),
]

# 棚の名前（`結果/` の下のフォルダ名）
FOLDERS = {
    MIX_AVERAGE: pj.MIX_PREFIX + "平均",
    MIX_SUM: pj.MIX_PREFIX + "重ね合わせ",
    MIX_SUM_ALIGNED: pj.MIX_PREFIX + "重ね合わせ_時間差なし",
}

# 平均のとり方。**音圧レベルだけエネルギー平均**（dB をそのまま平均してはいけない）。
# 残響時間・明瞭度・STI は算術平均（ISO 3382-1 / IEC 60268-16 の扱い）
ENERGY_AVERAGE_FILES = {"spl", "ray_method_spl"}
AVERAGE_KEYS = ("rt", "clarity", "spl", "sti")
RAY_RESULT_KEYS = tuple(key for key in pj.RESULT_FILES if key.startswith("ray_method_"))


def modes_for(value):
    """設定の値 → 作る合成のリスト。知らない値は「すべて」とみなす。"""
    value = (str(value) if value is not None else MIX_ALL).strip()
    if value == MIX_NONE:
        return []
    if value == MIX_ALL:
        return [MIX_AVERAGE, MIX_SUM, MIX_SUM_ALIGNED]
    if value in FOLDERS:
        return [value]
    return [MIX_AVERAGE, MIX_SUM, MIX_SUM_ALIGNED]


# ------------------------------------------------------------------------------
# 棚を指す Project
# ------------------------------------------------------------------------------

def tagged(project, tag=None, index=None, receiver_index=None):
    """その棚・その受音点を指す `Project` を作る（フォルダは同じ）。

    `tag` は合成の棚（`合成_平均` など）、`index` は音源の番号（1 始まり）。
    ★**中身の条件は親と同じ**にする（条件名が結果ファイル名に入るため）。
    """
    sub = pj.Project(project.folder,
                     **{k: getattr(project, k) for k in pj.DEFAULTS})
    sub._receiver_counts = getattr(project, "_receiver_counts", None)
    sub.source_tag = tag
    sub.source_index = index
    sub.receiver_index = receiver_index
    return sub


def source_tags(project):
    """`結果/` にある**音源ごと**の棚（`src1` `src2` …）。合成の棚は含まない。"""
    from source_attributes import saved_delays
    snapshot = saved_delays(project)
    if snapshot is not None:
        # 音源数を減らして再実行した場合、前回の棚を平均に含めない。
        return list(snapshot) if len(snapshot) > 1 else []
    return [name for name in project.source_folders()
            if not name.startswith(pj.MIX_PREFIX)]


def default_shelf(project, verbose=True):
    """**結果を見るときに開く棚**を返す（音源が 1 点なら `project` のまま）。

    音源が複数あると結果は `結果/src1/` … に分かれるので、`結果/` 直下を見る
    画面（3D の可視化・保存済み結果の読み出し）はそのままでは何も見つけられない。
    ★ここでは **1 番目の音源**を既定にして、そう言う（黙って空にしない）。
    他の棚を見たいときは `結果/srcM/` を直接開く。
    """
    if project.source_folder:
        return project
    tags = source_tags(project)
    if len(tags) < 2:
        return project
    if verbose:
        print(f"[合成] 音源が {len(tags)} 点あります。"
              f"ここでは『{tags[0]}』を開きます"
              f"（他は 結果/{tags[1]}/ などを直接見てください）")
    return tagged(project, tag=tags[0])


def receiver_count(project, tag):
    """その棚にある受音点フォルダの数。"""
    import run_timing
    count = run_timing.receiver_count(project, tag)
    if count is not None:
        return count
    root = os.path.join(project.path(pj.RESULT_DIR), tag)
    index = 0
    while os.path.isdir(os.path.join(root, pj.RECEIVER_DIR % (index + 1))):
        index += 1
    return index


# ------------------------------------------------------------------------------
# ① パルス列を重ねる
# ------------------------------------------------------------------------------

def merge_pulses(lists, aligned=False, delays=None):
    """パルス列を 1 本にまとめる。→ `PulseList`

    `aligned=True` なら**音源ごとに自分の最初の到来を 0 s に揃えて**から重ねる
    （＝伝搬遅れの違いを消す）。★**時刻だけ動かし、距離とエネルギーは触らない**
    （距離減衰と空気吸収は距離で決まるので、揃えても大きさは変わらない）。

    ★最初の到来 = 最短経路 = 直接音（遮られていればいちばん早い反射）。
    `argmin` で拾うので、直接音が無い配置でも破綻しない。
    """
    if delays is None:
        delays = [0.0] * len(lists)
    pairs = [(p, d) for p, d in zip(lists, delays, strict=True) if p is not None and len(p)]
    lists = [p for p, _ in pairs]
    if not lists:
        return None
    bands = {p.energy.shape[1] for p in lists}
    if len(bands) != 1:
        raise ValueError(f"音源によってバンド数が違います: {sorted(bands)}")

    times = []
    for p, delay in pairs:
        shift = float(p.time.min()) if aligned else 0.0
        times.append(p.time - shift + delay)

    out = ln.PulseList(lists[0].energy.shape[1], lists[0].sound_velocity)
    out.reflection_count = np.concatenate([p.reflection_count for p in lists])
    out.time = np.concatenate(times)
    out.distance = np.concatenate([p.distance for p in lists])
    out.direction = np.vstack([p.direction for p in lists])
    out.energy = np.vstack([p.energy for p in lists])
    return out.sort_by_time()


def read_pulses(project, tags, receiver_index):
    """音源ごとのパルス列を読む。1 つでも無ければ None。"""
    lists = []
    for order, tag in enumerate(tags):
        sub = tagged(project, tag=tag, receiver_index=receiver_index)
        path = sub.existing_result_path("pulses")
        if not os.path.exists(path):
            return None
        lists.append(ln.PulseList.from_csv(path))
    return lists


def aligned_impulse(project, lists, frequencies, air, band_width, aligned=True, delays=None):
    """音源ごとにインパルス応答を作り、**それぞれの直接音を 0 s に寄せて**足す。

    ★★**時刻をずらしたパルス列を 1 本にまとめて合成してはいけない。**
      `impulse.impulse_response` は**到来時刻から伝搬距離を出す**
      （`振幅 = √E /(t·c)`）ので、時刻をずらすと**大きさまで変わる**。
      0 s に寄せた直接音は距離 0 になって発散し、応答が丸ごと NaN になる
      （2026-09-15 に実際に踏んだ。残響時間の表が全部空になった）。
      音源ごとに**正しい時刻のまま**合成してから、**波形をずらして足す**。

    ずらす量は「その音源の最初の到来」＝直接音の時刻。サンプルに丸めるので
    端数（最大 1/2 サンプル ≒ 11 μs）のずれは残る。★**時間差を無視する**
    という指定なので、ここは端数まで合わせる意味がない。
    """
    import impulse as ir

    fs = ir.SAMPLING_FREQUENCY
    method = getattr(project, "impulse_method", "fast")
    if delays is None:
        delays = [0.0] * len(lists)
    total = None
    for one, delay in zip(lists, delays, strict=True):
        if not len(one) or np.all(one.time >= project.max_time):
            continue
        _, y = ir.impulse_response(one.time, one.energy,
                                   octave_frequencies=frequencies,
                                   atmosphere=air, band_width=band_width,
                                   max_time=project.max_time, method=method,
                                   verbose=False)
        shift = int(round(float(one.time.min()) * fs)) if aligned else 0
        if shift > 0:
            y = np.roll(y, -shift)
            y[-shift:] = 0.0
        y = ir.delay_waveform(y, delay * fs)
        if total is None:
            total = y
        else:
            if len(y) > len(total):
                total = np.pad(total, (0, len(y) - len(total)))
            total[:len(y)] += y
    if total is None:
        raise ValueError("応答時間内に届く音源がありません")
    return np.arange(len(total)) / fs, total


def _atmosphere(project):
    return Atmosphere(temperature=project.temperature,
                      humidity=project.humidity,
                      pressure=project.pressure)


def write_superposed(project, tags, mode, verbose=True):
    """パルス列を重ねて、その 1 本から指標を出し直す。→ 書いたフォルダのリスト

    やることは `procedure.process()` の後半と同じ（インパルス応答 → 残響指標 →
    明瞭度、パルス列 → 音圧レベル・STI）。**前半（音線追跡・バックトレース）は
    やり直さない**。
    """
    import impulse as ir
    import sound_level as sl

    from source_attributes import saved_delays

    snapshot = saved_delays(project)
    delays = [snapshot[tag] for tag in tags] if snapshot is not None else [0.0] * len(tags)
    aligned = (mode == MIX_SUM_ALIGNED)
    folder_tag = FOLDERS[mode]
    frequencies = ab.frequency_bands(project.band_number,
                                     getattr(project, "band_width", "1/1"),
                                     getattr(project, "band_start", None))
    air = _atmosphere(project)
    band_width = getattr(project, "band_width", "1/1")
    written = []

    for index in range(1, receiver_count(project, tags[0]) + 1):
        lists = read_pulses(project, tags, index)
        if not lists:
            if verbose:
                print(f"[合成] 受音点 {index}: パルス列がそろっていないので飛ばします")
            continue
        sub = tagged(project, tag=folder_tag, receiver_index=index)
        sub.ensure_dirs()
        # ★昔の名前が残ると結果フォルダに並んで、どちらが新しいか分からなくなる。
        #   音源に依らないもの（`結果/` 直下）は消さない（`clear_results` が守る）
        sub.clear_results(verbose=False, keep=RAY_RESULT_KEYS if project.calc_method == "both" else ())
        pulses = merge_pulses(lists, aligned=aligned, delays=delays)
        if pulses is None or not len(pulses):
            continue

        pulses.save_csv(sub.result_path("pulses"))

        impulse = aligned_impulse(project, lists, frequencies, air, band_width, aligned, delays)
        ir.write_impulse_response(sub.result_path("ir"), *impulse)
        if not project.direct_only:
            rv.reverberation_time(
                impulse[0], impulse[1], rt_filename=sub.result_path("rt"),
                decay_filename=sub.result_path("decay"), frequencies=frequencies,
                band_width=band_width, verbose=False,
                # ★読み方は音源ごとの結果と同じにする（並べて比べるので）
                measures=rv.measures_with_any(
                    getattr(project, "rt_any_start_db", None),
                    getattr(project, "rt_any_end_db", None)),
                fit=getattr(project, "decay_fit", None) or rv.DEFAULT_DECAY_FIT)
            clarity = rv.clarity_measures(impulse[0], impulse[1],
                                          frequencies=frequencies,
                                          band_width=band_width, verbose=False)
            rv.write_clarity_measures(sub.clarity_path(), clarity)

        # ★音圧レベルの音源距離は**いちばん近い音源まで**（自由音場の目安に使うだけ）。
        #   None を渡すと最短経路長＝最も近い音源の直接音になる
        level = sl.band_levels(pulses.time, pulses.energy, pulses.distance, air,
                               frequencies,
                               source_power_db=project.source_power_db,
                               reflection_count=pulses.reflection_count, verbose=False)
        if str(getattr(project, "level_method", "both")).lower() in ("coherent", "both"):
            coherent = sl.coherent_levels(pulses.time, pulses.energy,
                                          pulses.distance, air, frequencies,
                                          band_width=band_width,
                                          source_power_db=project.source_power_db,
                                          use_arrival_phase=True,
                                          reflection_count=pulses.reflection_count)
            level["coherent"] = coherent["levels"]
            if str(project.level_method).lower() == "coherent":
                level.update(coherent)
                level["excess"] = level["levels"] - level["freefield"]
        sl.write_levels(sub.result_path("spl"), level)

        if not ab.is_third_octave(band_width):
            sti = sl.speech_transmission_index(
                pulses.time, pulses.energy, pulses.distance, air, frequencies,
                source_power_db=project.source_power_db,
                noise_level_db=project.noise_level_db, verbose=False)
            sl.write_sti(sub.result_path("sti"), sti)

        written.append(sub.result_dir())
        if verbose:
            print(f"[合成] {folder_tag} / rec{index}: "
                  f"パルス {len(pulses)} 本（{' + '.join(str(len(p)) for p in lists)}）")
    return written


# ------------------------------------------------------------------------------
# ② 指標を平均する
# ------------------------------------------------------------------------------

def _average_rows(tables, energy=False):
    """同じ形の表（行のリスト）を平均する。文字の欄は 1 つ目のものを残す。

    `energy` は真偽値か、**行ごとの真偽のリスト**（`_energy_columns` が作る）。
    True の行は**エネルギー平均**（`10log10(mean(10^(L/10)))`）にする。
    ★dB をそのまま平均してはいけない（`summary.py` と同じ約束）。

    ★★**行ごとに指定できる**（2026-09-18。不具合報告 ⑮）。それまでは
    表を丸ごと 2 通り平均してから dB の行だけ差し替えていたので、
    **見出しの行（`63, 125, …, 8000`）まで数値として平均していた**。
    エネルギー平均だと `10^(8000/10)` がオーバーフローして見出しが `inf` になり、
    音源が複数のプロジェクトでは**毎回 RuntimeWarning が出ていた**
    （差し替えで捨てられるので出力は正しかったが、本物の異常が埋もれる）。
    """
    base = [list(row) for row in tables[0]]
    row_energy = (list(energy) if isinstance(energy, (list, tuple))
                  else [bool(energy)] * len(base))
    for r, row in enumerate(base):
        use_energy = row_energy[r] if r < len(row_energy) else False
        for c, cell in enumerate(row):
            values = []
            for table in tables:
                if r >= len(table) or c >= len(table[r]):
                    values = []
                    break
                try:
                    values.append(float(str(table[r][c]).strip()))
                except (TypeError, ValueError):
                    values = []
                    break
            if not values:
                continue        # 文字（項目名・評価など）はそのまま
            if use_energy:
                power = np.mean(np.power(10.0, np.array(values) / 10.0))
                mean = -np.inf if power == 0 else 10.0 * np.log10(power)
            else:
                mean = float(np.mean(values))
            base[r][c] = "%.12g" % mean
    return base


def _read_csv(path):
    import csv
    with open(path, encoding="utf-8-sig", newline="") as handle:
        return [row for row in csv.reader(handle)]


def _write_csv(path, rows):
    import csv
    os.makedirs(os.path.dirname(os.path.abspath(path)) or ".", exist_ok=True)
    with open(path, "w", encoding="utf-8-sig", newline="") as handle:
        csv.writer(handle).writerows(rows)
    return path


def _energy_columns(key, rows):
    """音圧レベルの表で**エネルギー平均にしてよい行**か（dB の行だけ）。

    `spl.csv` は区分付きの表で、`音源距離_m` のように dB でない行も混じる。
    項目名（2 列目）が `_dB` で終わる行だけをエネルギー平均にする。
    """
    if key not in ENERGY_AVERAGE_FILES:
        return [False] * len(rows)
    flags = []
    for row in rows:
        label = row[1] if len(row) > 1 else ""
        flags.append(str(label).endswith("_dB") or str(label).endswith("_db"))
    return flags


def write_average(project, tags, verbose=True):
    """音源ごとの指標を平均して `結果/合成_平均/recN/` に書く。

    ★**表（rt / clarity / spl / sti）だけ**を作る。インパルス応答や減衰曲線は
    「平均」には意味が無い（別々の測定を平均した値なので波形は存在しない）。
    """
    folder_tag = FOLDERS[MIX_AVERAGE]
    written = []
    for index in range(1, receiver_count(project, tags[0]) + 1):
        sub = tagged(project, tag=folder_tag, receiver_index=index)
        sub.ensure_dirs()
        sub.clear_results(verbose=False, keep=RAY_RESULT_KEYS if project.calc_method == "both" else ())
        made = 0
        for key in AVERAGE_KEYS:
            paths = []
            for tag in tags:
                one = tagged(project, tag=tag, receiver_index=index)
                path = one.existing_result_path(key)
                if os.path.exists(path):
                    paths.append(path)
            if len(paths) != len(tags):
                continue
            tables = [_read_csv(p) for p in paths]
            if len({len(t) for t in tables}) != 1:
                if verbose:
                    print(f"[合成] 平均: {key} の表の形が音源ごとに違うので飛ばします")
                continue
            # 行ごとに平均のとり方を変える（dB の行だけエネルギー平均。
            # ★3 列目（総合）も dB なので、その行はまとめてエネルギー平均にする）。
            # ★★以前は表を丸ごと 2 通り平均してから差し替えていたので、
            #   見出しの行まで両方で計算していた（不具合報告 ⑮）
            rows = _average_rows(tables, energy=_energy_columns(key, tables[0]))
            target = (sub.clarity_path() if key == "clarity"
                      else sub.result_path(key))
            _write_csv(target, rows)
            made += 1
        if made:
            written.append(sub.result_dir())
            if verbose:
                print(f"[合成] {folder_tag} / rec{index}: {made} 種の表を平均しました")
    return written


# ------------------------------------------------------------------------------
# ③ 鏡面音線法の結果を合わせる
# ------------------------------------------------------------------------------

def _ray_results_at(project, source_results, index):
    """指定した受音点の結果を確認し、不足や不一致のある音源を示す。"""
    reference = None
    results = []
    for number, source in enumerate(source_results, 1):
        pairs = source.get("results", [source])
        one = pairs[index - 1].get("ray_method") if index <= len(pairs) else None
        if one is None:
            raise ValueError(f"src{number} の音線法結果がありません")
        if reference is None:
            reference = one
        for key, label in (("bin_ms", "エコーグラムの時間刻み"), ("fs", "波形のサンプリング周波数"),
                           ("max_time", "応答の長さ"), ("frequencies", "周波数帯域"),
                           ("ir_method", "波形の合成方式")):
            if not np.array_equal(one[key], reference[key]):
                raise ValueError(f"src{number} の{label}が src1 と一致しません")
        if one["echo"].shape != reference["echo"].shape or len(one["counts"]) != len(one["echo"]):
            raise ValueError(f"src{number} のエコーグラムの配列の大きさが一致しません")
        if (one["impulse"] is None) != (reference["impulse"] is None):
            raise ValueError(f"src{number} の波形の有無が src1 と一致しません")
        samples = max(2, round(one["max_time"] * one["fs"]))
        samples += int(np.ceil(one["delay_ms"] * one["fs"] / 1000))
        if one["impulse"] is not None and len(one["impulse"][1]) != samples:
            raise ValueError(f"src{number} の波形の長さが電気遅延を含む応答の長さと一致しません")
        if one["max_time"] != project.max_time:
            raise ValueError(f"src{number} の応答の長さが今回の設定と一致しません")
        results.append(one)
    return results


def _echo_overlap(bin_edges, shift):
    """ずらした元の区間と、移動先の最大 2 区間との重なりを返す。"""
    bins = len(bin_edges) - 1
    if abs(shift) >= bin_edges[-1]:
        return
    first = int(np.floor(shift))
    starts = bin_edges[:-1] + shift
    ends = bin_edges[1:] + shift
    widths = np.diff(bin_edges)
    for offset in (first, first + 1):
        source = np.arange(max(0, -offset), min(bins, bins - offset))
        target = source + offset
        # 区間内のエネルギーを一様とし、重なった長さの割合で配る。
        # 通常の端数 f なら 1-f と f。末尾の短い区間も実際の幅で計算する。
        overlap = (np.minimum(ends[source], bin_edges[target + 1])
                   - np.maximum(starts[source], bin_edges[target]))
        yield source, target, np.clip(overlap / widths[source], 0, 1)


def superpose_ray(project, results, aligned=False):
    """音線法の受音エネルギーと、合成・電気遅延適用済みの波形を重ねる。"""
    import ray_method as rm
    import sound_level as sl

    first = results[0]
    if len(results) == 1 and not aligned and not first["delay_ms"]:
        return first, np.zeros(1)
    frequencies, fs, bin_ms = first["frequencies"], first["fs"], first["bin_ms"]
    echo = np.zeros_like(first["echo"])
    pressure_direct = np.zeros_like(echo)
    counts = np.zeros(len(echo))
    bin_edges = np.r_[np.arange(len(echo)), first["max_time"] * 1000 / bin_ms]
    # 波形は単独音源と同じく電気遅延ぶん末尾が延びる。
    wave = (None if first["impulse"] is None else
            np.zeros(max(len(one["impulse"][1]) for one in results)))
    discarded = []
    for one in results:
        arrival = one["first_arrival"] if aligned else 0.0
        delay = one["delay_ms"] / bin_ms
        shift = delay - np.floor(arrival * 1000 / bin_ms)
        kept = np.zeros(len(echo))
        for source, target, fraction in _echo_overlap(bin_edges, shift):
            echo[target] += one["echo"][source] * fraction[:, None]
            counts[target] += one["counts"][source] * fraction
            kept[source] += fraction
            direct_bin = one["direct_bin"]
            if direct_bin is not None and len(source) and source[0] <= direct_bin <= source[-1]:
                pos = direct_bin - source[0]
                pressure_direct[target[pos]] += one["direct_energy"] * fraction[pos]
        # 浮動小数点の丸めでは警告せず、応答の外に実際に出たエネルギーを記録する。
        lost = np.maximum(1 - kept, 0)
        lost[lost < 1e-12] = 0
        discarded.append(float(lost @ one["echo"].sum(axis=1)))

        # 個別の波形には既に電気遅延が入っている。必要なら伝搬時間だけを引く。
        if wave is not None:
            samples = one["impulse"][1][round(arrival * fs):]
            wave[:len(samples)] += samples

    rt, clarity = (None, None) if first["reverberation"] is None else rm.echo_measures(
        echo, bin_ms, frequencies,
        rv.measures_with_any(project.rt_any_start_db, project.rt_any_end_db),
        project.decay_fit or rv.DEFAULT_DECAY_FIT)
    air = _atmosphere(project)
    impedance = air.density * air.sound_velocity
    time = np.arange(len(echo)) * (bin_ms / 1000)
    # 直接音と反射音を同じ時間区間に置き、単独音源と同じ関数で SPL を求める。
    # 受音エネルギーには放射重み・距離減衰・空気吸収が入っている。
    active = (counts > 0) | np.any(echo > 0, axis=1)
    if not active.any():
        active[0] = True
    direct = pressure_direct[active]
    reflected = np.maximum(echo[active] - direct, 0)
    distance = min(one["level"]["source_distance"] for one in results)
    level = sl.band_levels(
        np.tile(time[active], 2), np.vstack((direct, reflected)) / impedance,
        atmosphere=air, frequencies=frequencies, source_power_db=project.source_power_db,
        source_distance=distance, reflection_count=np.repeat([0, 1], direct.shape[0]),
        already_received=True, verbose=False)
    sti, spectrum, total = None, None, None
    if first["modulation_sum"] is not None:
        spectrum = np.zeros_like(first["modulation_sum"])
        total = np.zeros_like(first["received_total"])
        for one in results:
            shift = one["delay_ms"] / 1000
            if aligned:
                shift -= one["first_arrival"]
            # 時刻をずらした到来の複素和に等しい。虚像法と同じく遅延後も全到来を使う。
            phase = np.exp(-2j * np.pi * sl.MODULATION_FREQUENCIES * shift)
            spectrum += phase[:, None] * one["modulation_sum"]
            total += one["received_total"]
        sti = sl.sti_from_modulation_sum(spectrum, total, frequencies, air,
                                        project.source_power_db, project.noise_level_db)
    # 到来方向は虚像法の合成パルス列と同じく到来時刻そのもので揃え、距離と重みを保つ。
    arrivals = {key: np.concatenate([one["arrivals"][key] for one in results])
                for key in ("distance", "direction", "received", "reflections")}
    arrivals["time"] = np.concatenate([
        one["arrivals"]["time"] + one["delay_ms"] / 1000
        - (one["arrivals"]["time"].min() if aligned and len(one["arrivals"]["time"]) else 0.0)
        for one in results])
    order = np.argsort(arrivals["time"], kind="stable")
    arrivals = {key: values[order] for key, values in arrivals.items()}
    return {**first, "echo": echo, "counts": counts, "reverberation": rt, "clarity": clarity,
            "arrivals": arrivals,
            "sti": sti, "modulation_sum": spectrum, "received_total": total,
            "level": level, "impulse": None if wave is None else (np.arange(len(wave)) / fs, wave)
            }, np.asarray(discarded)


def _average_ray_sti(sub, tags, index):
    """虚像法と同じ算術平均を取り、評価と帯域の備考も平均表に反映する。"""
    import sound_level as sl

    tables, notes = [], []
    for tag in tags:
        path = tagged(sub, tag=tag, receiver_index=index).existing_result_path("ray_method_sti")
        if not os.path.isfile(path):
            print(f"[音線法の合成] rec{index}: {tag} の STI が無いため STI の平均を飛ばします")
            return None
        rows = _read_csv(path)
        notes.extend(f"{tag}: {row[2]}" for row in rows if row[0] == "備考")
        tables.append([row for row in rows if row[0] != "備考"])
    layout = lambda rows: (rows[0], [(row[:2], len(row)) for row in rows[1:]])
    if any(not rows or layout(rows) != layout(tables[0]) for rows in tables):
        print(f"[音線法の合成] rec{index}: STI 表の帯域または項目が異なるため STI の平均を飛ばします")
        return None
    rows = _average_rows(tables)
    value = float(next(row[2] for row in rows if row[:2] == ["総合", "STI"]))
    for r, row in enumerate(rows[1:], 1):
        if row[:2] == ["総合", "評価"]:
            row[2] = sl.sti_rating(value)
        # どれかの音源で評価できなかった帯域は、平均表でも空欄にする。
        for c in range(3, len(row)):
            if any(not table[r][c] for table in tables):
                row[c] = ""
    if notes:
        rows.append(["備考", "重みの調整", "。".join(notes), *([""] * len(sl.STI_BANDS))])
    return rows


def _write_ray_average(sub, tags, index, results):
    import ray_method as rm

    averaged = {}
    keys = ("spl",) if results[0]["reverberation"] is None else ("rt", "clarity", "spl")
    for key in keys:
        result_key = "ray_method_" + key
        tables = []
        for tag in tags:
            path = tagged(sub, tag=tag, receiver_index=index).existing_result_path(result_key)
            if not os.path.isfile(path):
                raise ValueError(f"{tag} の音線法の {key} 表がありません")
            tables.append(_read_csv(path))
        label_count = 2 if key == "spl" else 1
        layout = lambda rows: (rows[0], [(row[:label_count], len(row)) for row in rows[1:]])
        if any(not rows or layout(rows) != layout(tables[0]) for rows in tables):
            raise ValueError(f"音線法の {key} 表の帯域または項目が音源間で一致しません")
        averaged[key] = _average_rows(tables, energy=_energy_columns(result_key, tables[0]))
    if results[0]["modulation_sum"] is not None:
        sti = _average_ray_sti(sub, tags, index)
        if sti is not None:
            averaged["sti"] = sti
    for key, rows in averaged.items():
        _write_csv(sub.result_path("ray_method_" + key), rows)
    rm.write_workbook(sub, averaged)


def _write_ray_views(project, tags, modes, source_results, verbose):
    from time import perf_counter
    import ray_method as rm

    start = perf_counter()
    if len(source_results) != len(tags):
        raise ValueError(f"音線法の音源別結果がそろっていません（{len(source_results)} / {len(tags)} 点）")
    written = []
    timing = getattr(project, "_timing", None)
    for index in range(1, receiver_count(project, tags[0]) + 1):
        targets = {mode: tagged(project, tag=FOLDERS[mode], receiver_index=index)
                   for mode in modes}
        # 両方を選んだ場合に、同じ棚の虚像法ファイルを消さない。
        for sub in targets.values():
            for key in RAY_RESULT_KEYS:
                for path in sub.result_candidates(key):
                    if os.path.isfile(path):
                        os.remove(path)
        try:
            results = _ray_results_at(project, source_results, index)
        except ValueError as error:
            print(f"[音線法の合成] rec{index} を飛ばします（{error}）")
            continue
        for mode, sub in targets.items():
            try:
                sub.ensure_dirs()
                if mode == MIX_AVERAGE:
                    _write_ray_average(sub, tags, index, results)
                else:
                    result, discarded = superpose_ray(project, results, aligned=mode == MIX_SUM_ALIGNED)
                    if discarded.any():
                        losses = "、".join(f"{tag}: {value:.6g} Pa²"
                                           for tag, value in zip(tags, discarded) if value > 0)
                        print(f"[音線法の合成] {mode} / rec{index}: "
                              f"応答の範囲外のエネルギーを切り落としました（{losses}）")
                    rm.write(sub, result, result["frequencies"], warn_comsol=False)
            except (OSError, ValueError) as error:
                print(f"[音線法の合成] {mode} / rec{index} を作れませんでした（{error}）")
                continue
            written.append(sub.result_dir())
            if verbose:
                print(f"[音線法の合成] {mode} / rec{index} を書き出しました")
    seconds = perf_counter() - start
    if timing is not None:
        timing.ray_mix = (len(tags), len(written), seconds)
    print(f"[音線法の合成] 音源 {len(tags)} 点、{len(written)} 件を書き出し、{seconds:.2f} 秒")
    return written


# ------------------------------------------------------------------------------
# まとめ
# ------------------------------------------------------------------------------

def write_all(project, verbose=True, *, source_results=None):
    """設定（`source_combination`）に従って合成を作る。→ 書いたフォルダのリスト

    音源ごとの棚が 2 つ以上そろっていないときは何もしない。
    """
    # 設定が変わっていても、保存済みパルスの計算モードで指標を選ぶ。
    if getattr(project, "_timing", None) is None:
        from copy import copy
        from run_timing import saved_info
        mode = saved_info(project).get("計算モード")
        if mode:
            project = copy(project)
            project.direct_only = mode == "直接音のみ"
    tags = source_tags(project)
    if len(tags) < 2:
        return []
    modes = modes_for(getattr(project, "source_combination", MIX_ALL))
    if not modes:
        if verbose:
            print("[合成] 設定が『個別のみ』なので合成は作りません")
        return []

    written = []
    for mode in modes if project.calc_method != "ray" else ():
        if verbose:
            print(f"\n[合成] ── {FOLDERS[mode]}（音源 {len(tags)} 点）")
        try:
            if mode == MIX_AVERAGE:
                folders = write_average(project, tags, verbose=verbose)
            else:
                folders = write_superposed(project, tags, mode, verbose=verbose)
        except Exception as error:      # 1 つ失敗しても他の見方は残す
            print(f"[合成] {FOLDERS[mode]} を作れませんでした: "
                  f"{type(error).__name__}: {error}")
            continue
        written.extend(folders)
        if folders or project.direct_only:
            _summaries(project, FOLDERS[mode], verbose=verbose)
    if project.calc_method != "image":
        if source_results is None:
            print("[音線法の合成] 音源別の計算中データが必要です。本計算と一緒に作成してください")
        else:
            written.extend(_write_ray_views(project, tags, modes, source_results, verbose))
    return list(dict.fromkeys(written))


def _summaries(project, tag, verbose=True):
    """その棚のまとめ表と Excel を作る（`summary` / `workbook` を棚ごとに呼ぶ）。"""
    shelf = tagged(project, tag=tag)
    try:
        import summary as sm
        sm.write_all(shelf, verbose=verbose)
    except Exception as error:
        print(f"[合成] まとめ表を作れませんでした: {type(error).__name__}: {error}")
    if getattr(project, "_workbooks", None) is not None:
        project._workbooks.append(shelf)
        return
    try:
        import workbook as wb
        wb.write(shelf, verbose=verbose)
    except Exception as error:
        print(f"[合成] 結果一式（Excel）を作れませんでした: "
              f"{type(error).__name__}: {error}")


def main():
    import argparse

    p = argparse.ArgumentParser(
        description="音源ごとの結果を組み合わせる（計算はやり直さない）")
    p.add_argument("folder", help="プロジェクトフォルダ")
    p.add_argument("--mode", choices=[MIX_ALL, MIX_NONE, MIX_AVERAGE,
                                      MIX_SUM, MIX_SUM_ALIGNED],
                   help="作る見方（省略すると project.json の設定）")
    a = p.parse_args()

    project = pj.Project.load(a.folder)
    if a.mode:
        project.source_combination = a.mode
    tags = source_tags(project)
    if len(tags) < 2:
        raise SystemExit(f"{a.folder} に音源ごとの結果（結果/src1, src2 …）が"
                         f"ありません。先に計算してください")
    written = write_all(project)
    print(f"[合成] {len(written)} フォルダぶん書き出しました")


if __name__ == "__main__":
    main()
