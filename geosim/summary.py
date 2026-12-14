"""受音点をまたいだ結果のまとめ表（G-21）。

受音点ごとの CSV は受音点ごとのフォルダにあるが、**全測定点を 1 つのファイルで
見たい**という要望（2026-08-21）。設計の検討では点ごとの値を並べて眺めるので、
受音点ごとに開き直すのが手間になる。

作るもの（プロジェクト直下の `結果/`。名前の頭に対象室＋条件名が付く）:

    <対象室_条件>_まとめ_残響時間.csv   EDT / T20 / T30 を受音点ごと ＋ 平均 ＋ **理論値**
                                       （Sabine / Eyring / Eyring-Knudsen）
    <対象室_条件>_まとめ_明瞭度.csv     C50 / C80 / D50 / Ts を受音点ごと ＋ 平均
    <対象室_条件>_まとめ_音圧レベル.csv  帯域別の Lp（合計・A 特性・直接音・反射音）
    <対象室_条件>_まとめ_STI.csv         STI と帯域別 MTI
    <対象室>_まとめ_条件比較.csv         **条件を横に並べた比較**（一括計算のとき）

**周波数は横**（`table.py` の共通ルール）。1 列目が「受音点」、2 列目が「項目」で、
3 列目以降が周波数。受音点ごとの CSV（`rt.csv` など）はそのまま残す。

理論値を残響時間のほうに混ぜているのは、
「音線法の値が統計残響式とどれだけ離れているか」をその場で見たいため
（実案件では 2 倍前後離れる。減衰が 2 段になるモデルでは離れるのが正しい）。
"""

import csv
import os

import numpy as np

import project as pj

# まとめ表のファイル名
REVERBERATION_FILE = "まとめ_残響時間.csv"
CLARITY_FILE = "まとめ_明瞭度.csv"
LEVEL_FILE = "まとめ_音圧レベル.csv"
STI_FILE = "まとめ_STI.csv"
# 条件（材料条件表）を横に並べた比較表。**条件名を頭に付けない**（条件をまたぐので）
CONDITION_FILE = "まとめ_条件比較.csv"
RAY_CONDITION_FILE = "まとめ_条件比較_音線法.csv"

# 音圧レベルのまとめに載せる行（`spl.csv` の項目名）。
# 自由音場（逆二乗）との比較は**入れない**（2026-08-21 ユーザー判断）
LEVEL_ROWS = ["Lp_dB", "Lp_A_dB", "直接音_dB", "反射音_dB"]

# レベルの平均は**エネルギー平均**で取る（dB をそのまま平均してはいけない）
LEVEL_ENERGY_AVERAGE = True

# `rt.csv` / `clarity.csv` から拾う行と、まとめ表での並び順
# ★RTany（利用者が決めた区間の残響時間。2026-09-15）も並べる。
#   出していないプロジェクトでは行が無いだけなので、足しておいて害はない
REVERBERATION_ROWS = ["EDT_s", "T20_s", "T30_s", "RTany_s"]
STATISTICAL_ROWS = ["sabine_s", "eyring_s", "eyring_knudsen_s"]
CLARITY_ROWS = ["C50_db", "C80_db", "D50", "Ts_s"]


def _find(project, folder, filename):
    """受音点フォルダの中からその CSV を探す。

    ファイル名の頭には対象室＋条件名が付くが、**頭を付ける前に計算した
    プロジェクトも読める**ように、付いていない名前も探す（2026-08-21）。
    """
    for name in project.name_candidates(filename):
        path = os.path.join(folder, name)
        if os.path.exists(path):
            return path
    return os.path.join(folder, project.prefixed(filename))


def results_root(project):
    """まとめ表を書く／受音点フォルダを探す根っこ（ふつうは `結果/`）。

    ★**音源が複数あるときは `結果/srcM/`**（合成なら `結果/合成_平均/` など）。
    2026-09-15、不具合報告 ⑨。`Project.result_dir(shared=True)` が
    「受音点には依らないが音源には依る」置き場を返すので、それをそのまま使う。
    """
    return project.result_dir(shared=True)


def receiver_folders(project):
    """受音点ごとの結果フォルダを順に返す [(表示名, フォルダ), …]。

    新しい置き方（2026-08-21 以降）は `結果/rec1/` `結果/rec2/` …。
    古い置き方（1 点目が `結果/` 直下、2 点目以降が `rec2/結果/`）も読める
    ようにしてある（作り直す前の結果をそのまま見たいことがあるため）。
    """
    from run_timing import receiver_count
    count = receiver_count(project, project.source_folder)
    if count is not None:
        return [(pj.RECEIVER_DIR % i, os.path.join(results_root(project), pj.RECEIVER_DIR % i))
                for i in range(1, count + 1)]
    folders = []
    index = 1
    while True:
        folder = os.path.join(results_root(project), pj.RECEIVER_DIR % index)
        if not os.path.isdir(folder):
            break
        folders.append((pj.RECEIVER_DIR % index, folder))
        index += 1
    if folders:
        return folders

    # ---- 古い置き方 ----
    folders = [("rec1", project.path(pj.RESULT_DIR))]
    index = 2
    while True:
        folder = os.path.join(project.folder, f"rec{index}", pj.RESULT_DIR)
        if not os.path.isdir(folder):
            break
        folders.append((f"rec{index}", folder))
        index += 1
    return folders


def _read(path):
    """周波数を横に並べた CSV を (周波数, {行名: 値}) で読む。無ければ (None, {})。"""
    if not os.path.exists(path):
        return None, {}
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f))
    if len(rows) < 2:
        return None, {}
    frequencies = [float(v) for v in rows[0][1:]]
    values = {r[0]: [float(v) if v else np.nan for v in r[1:]] for r in rows[1:]}
    return frequencies, values


def _write(filename, frequencies, records, extra_label=None,
           first_label="受音点"):
    """1 列目「受音点」・2 列目「項目」・3 列目以降が周波数の CSV を書く。

    `table.write_frequency_table` は 1 列目が 1 つだけなので、受音点と項目の
    2 段になるここでは使わずに書く（周波数を横に並べる約束は同じ）。
    """
    os.makedirs(os.path.dirname(os.path.abspath(filename)) or ".", exist_ok=True)

    def cell(value):
        if value is None:
            return ""
        if isinstance(value, str):
            return value
        return "" if np.isnan(value) else "%.12g" % value

    with open(filename, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        head = [first_label, "項目"] + ([extra_label] if extra_label else [])
        writer.writerow(head + [f"{v:.0f}" for v in frequencies])
        for record in records:
            if extra_label:
                who, what, extra, values = record
                lead = [who, what, cell(extra)]
            else:
                who, what, values = record
                lead = [who, what]
            band = ([""] * len(frequencies) if values is None
                    else [cell(v) for v in values])
            writer.writerow(lead + band)
    return filename


def _statistical_rows(project):
    """残響時間の理論値 {項目: (nf,)} を `結果/` 直下から読む。

    いまは『吸音率と理論値.csv』（材料別の吸音率 → 平均吸音率 → 理論値）に
    入っている。1 枚にまとめる前の `rt_statistical.csv` も読めるようにしてある。
    """
    # 「room」は受音点に依らない（`pj.SHARED_RESULTS`）ので `結果/` 直下を見る
    room = pj.read_room_csv(project.existing_result_path("room"))
    if room is not None:
        return room["sections"].get(pj.ROOM_SECTION_STATISTICAL, {})
    _, values = _read(os.path.join(project.folder, pj.RESULT_DIR,
                                   "rt_statistical.csv"))
    return values


def write_reverberation_summary(project, verbose=True):
    """残響時間のまとめ表。受音点ごと ＋ 平均 ＋ 理論値。"""
    folders = receiver_folders(project)
    frequencies, records, gathered = None, [], {k: [] for k in REVERBERATION_ROWS}

    for name, folder in folders:
        freq, values = _read(_find(project, folder, "rt.csv"))
        if freq is None:
            continue
        frequencies = frequencies or freq
        for key in REVERBERATION_ROWS:
            if key in values:
                records.append((name, key, values[key]))
                gathered[key].append(values[key])
    if frequencies is None:
        return None

    # 全測定点の平均。JIS / ISO の運用でも点の平均を代表値にするので並べておく
    for key in REVERBERATION_ROWS:
        if gathered[key]:
            records.append(("平均", key, np.nanmean(np.array(gathered[key]), axis=0)))
    # ばらつき（最大 − 最小）。点による差が見えると設計の判断に使える
    for key in REVERBERATION_ROWS:
        if len(gathered[key]) > 1:
            block = np.array(gathered[key])
            records.append(("ばらつき", key,
                            np.nanmax(block, axis=0) - np.nanmin(block, axis=0)))

    # 理論値（統計残響式）。受音点に依らないので `結果/` 直下のものを 1 回だけ。
    # 『吸音率と理論値.csv』にまとめる前の `rt_statistical.csv` も読める
    statistical = _statistical_rows(project)
    for key in STATISTICAL_ROWS:
        if key in statistical:
            records.append(("理論値", key, statistical[key]))

    path = os.path.join(results_root(project),
                        project.prefixed(REVERBERATION_FILE))
    _write(path, frequencies, records)
    project.drop_old_names(os.path.dirname(path), REVERBERATION_FILE)
    if verbose:
        print(f"[まとめ] 残響時間（{len(folders)} 点 ＋ 平均 ＋ 理論値）: {path}")
    return path


def write_clarity_summary(project, verbose=True):
    """明瞭度のまとめ表。受音点ごと ＋ 平均。"""
    folders = receiver_folders(project)
    frequencies, records, gathered = None, [], {k: [] for k in CLARITY_ROWS}

    for name, folder in folders:
        freq, values = _read(_find(project, folder, "clarity.csv"))
        if freq is None:
            continue
        frequencies = frequencies or freq
        for key in CLARITY_ROWS:
            if key in values:
                records.append((name, key, values[key]))
                gathered[key].append(values[key])
    if frequencies is None:
        return None

    for key in CLARITY_ROWS:
        if gathered[key]:
            records.append(("平均", key, np.nanmean(np.array(gathered[key]), axis=0)))
    for key in CLARITY_ROWS:
        if len(gathered[key]) > 1:
            block = np.array(gathered[key])
            records.append(("ばらつき", key,
                            np.nanmax(block, axis=0) - np.nanmin(block, axis=0)))

    path = os.path.join(results_root(project),
                        project.prefixed(CLARITY_FILE))
    _write(path, frequencies, records)
    project.drop_old_names(os.path.dirname(path), CLARITY_FILE)
    if verbose:
        print(f"[まとめ] 明瞭度（{len(folders)} 点 ＋ 平均）: {path}")
    return path


def _read_sectioned(project, folder, filename):
    """区分付きの表（`spl.csv` / `sti.csv`）を読む。無ければ None。"""
    import table as tb
    return tb.read_sectioned_table(_find(project, folder, filename))


def _level_average(values):
    """レベルの平均。**dB をそのまま平均せずエネルギーで平均する。**

    3 dB 違う 2 点の平均は 1.5 dB ではなく約 1.8 dB。
    測定点をまたいだ代表値を出すときはこちらが正しい。
    """
    block = np.array(values, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return 10.0 * np.log10(np.nanmean(10.0 ** (block / 10.0), axis=0))


def write_level_summary(project, verbose=True):
    """音圧レベルのまとめ表。受音点ごと ＋ 平均（エネルギー平均）。

    3 列目に**音源距離**を入れてある。距離と Lp を並べれば
    そのまま逆二乗（6 dB/倍距離）の確認に使える（依頼 2026-08-21）。
    """
    folders = receiver_folders(project)
    frequencies, records, gathered = None, [], {k: [] for k in LEVEL_ROWS}

    for name, folder in folders:
        table = _read_sectioned(project, folder, "spl.csv")
        if table is None:
            continue
        frequencies = frequencies if frequencies is not None else table["frequencies"]
        # ★音源距離は独立した行（2026-09-05）。**昔のファイルも読める**ように、
        #   以前の置き場（音源パワーレベルの行の 3 列目）も見る
        reference = table["section_values"].get("参考", {})
        distance = reference.get("音源距離_m") or reference.get("音源パワーレベル_dB", "")
        levels = {**table["sections"].get("音圧レベル", {}), **table["sections"].get("内訳", {})}
        for key in LEVEL_ROWS:
            if key in levels:
                records.append((name, key, distance if key == "Lp_dB" else None,
                                levels[key]))
                gathered[key].append(levels[key])
    if frequencies is None:
        return None

    for key in LEVEL_ROWS:
        if gathered[key]:
            average = (_level_average(gathered[key]) if LEVEL_ENERGY_AVERAGE
                       else np.nanmean(np.array(gathered[key]), axis=0))
            records.append(("平均", key, None, average))

    path = os.path.join(results_root(project),
                        project.prefixed(LEVEL_FILE))
    _write(path, frequencies, records, extra_label="音源距離_m")
    project.drop_old_names(os.path.dirname(path), LEVEL_FILE)
    if verbose:
        print(f"[まとめ] 音圧レベル（{len(folders)} 点 ＋ 平均）: {path}")
    return path


def write_sti_summary(project, verbose=True):
    """STI のまとめ表。受音点ごと（総合値 ＋ 帯域別 MTI）＋ 平均。"""
    folders = receiver_folders(project)
    frequencies, records, values, band_values = None, [], [], []

    for name, folder in folders:
        table = _read_sectioned(project, folder, "sti.csv")
        if table is None:
            continue
        frequencies = frequencies if frequencies is not None else table["frequencies"]
        sti = table["values"].get("STI", "")
        records.append((name, "STI", sti, table["rows"].get("MTI")))
        records.append((name, "評価", table["values"].get("評価", ""), None))
        try:
            values.append(float(sti))
        except ValueError:
            pass
        if "MTI" in table["rows"]:
            band_values.append(table["rows"]["MTI"])
    if frequencies is None:
        return None

    if values:
        import sound_level as sl
        mean = float(np.mean(values))
        records.append(("平均", "STI", "%.3f" % mean,
                        np.nanmean(np.array(band_values), axis=0)
                        if band_values else None))
        records.append(("平均", "評価", sl.sti_rating(mean), None))
        if len(values) > 1:
            records.append(("ばらつき", "STI",
                            "%.3f" % (max(values) - min(values)), None))

    path = os.path.join(results_root(project), project.prefixed(STI_FILE))
    _write(path, frequencies, records, extra_label="総合")
    project.drop_old_names(os.path.dirname(path), STI_FILE)
    if verbose:
        print(f"[まとめ] STI（{len(folders)} 点 ＋ 平均）: {path}")
    return path


def write_condition_summary(project, conditions=None, verbose=True, models=None):
    """**条件（材料条件表）を横に並べた比較表**（依頼 2026-08-21 の一括計算用）。

    1 行が「条件 × 指標」、列が周波数。どの条件がいちばん良いかを 1 枚で見る。
    載せるのは全受音点の**平均**（点ごとの値は条件別のまとめ表にある）。

        条件,項目,総合,63,125,…
        現状,T30_s,,1.282,1.027,…
        現状,STI,0.852,0.651,…
        吸音追加案,T30_s,,0.951,0.804,…

    `conditions` は条件表のパスのリスト。None ならフォルダの条件表を全部。
    結果が無い条件は飛ばす。
    """
    import condition_table as ct
    import source_mix as sx

    if conditions is None:
        conditions = ct.discover(project.folder)
    records, frequencies = [], None

    for item in conditions:
        file_name, sheet = item if isinstance(item, (tuple, list)) else (item, None)
        # ★音源ごとの棚（`結果/src1/`）を引き継ぐ（2026-09-16。不具合報告 ⑪ ⑫ の同型）。
        #   `pj.DEFAULTS` に `source_tag` / `source_index` は入っていないので、
        #   組み直すと棚が落ちて `結果/` 直下のまとめ表を探してしまう
        sub = sx.tagged(project, tag=project.source_tag,
                        index=project.source_index)
        sub.condition_csv = file_name
        sub.condition_sheet = sheet or ""
        label = sub.condition_label or "（既定）"

        if models and (file_name, sheet) in models:
            records.append((label, ct.MODEL_HEADER, models[file_name, sheet], None))

        for filename, keys, skip in (
                (REVERBERATION_FILE, ("EDT_s", "T30_s"), 2),
                (CLARITY_FILE, ("C50_db", "D50"), 2),
                (LEVEL_FILE, ("Lp_dB",), 3)):
            rows = _read_summary(sub, filename, skip)
            if rows is None:
                continue
            frequencies = frequencies if frequencies is not None else rows[0]
            for key in keys:
                if ("平均", key) in rows[1]:
                    records.append((label, key, None, rows[1][("平均", key)]))

        sti = _read_summary(sub, STI_FILE, 3)
        if sti is not None and ("平均", "STI") in sti[1]:
            records.append((label, "STI", sti[2].get(("平均", "STI"), ""),
                            sti[1][("平均", "STI")]))
            records.append((label, "評価", sti[2].get(("平均", "評価"), ""), None))

    if frequencies is None or not records:
        if verbose:
            print("[まとめ] 条件の比較表は作れません（条件ごとの結果がまだありません）")
        return None

    room = project.room_label
    name = f"{room}_{CONDITION_FILE}" if room else CONDITION_FILE
    path = os.path.join(results_root(project), name)
    _write(path, frequencies, records, extra_label="総合", first_label="条件")
    if verbose:
        conditions_found = len({r[0] for r in records})
        print(f"[まとめ] 条件の比較（{conditions_found} 条件）: {path}")
    return path


def _read_summary(project, filename, skip):
    """まとめ表を読む。戻り値 (周波数, {(受音点, 項目): 値}, {(受音点, 項目): 3 列目})。

    まとめ表は 1 列目が受音点、2 列目が項目で、`skip` が 3 なら 3 列目に
    周波数に依らない値が入る（`_write` と対応）。読めなければ None。
    """
    path = _find(project, results_root(project), filename)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8-sig", newline="") as f:
        table = [row for row in csv.reader(f) if row and any(c.strip() for c in row)]
    if len(table) < 2:
        return None

    def number(text):
        try:
            return float((text or "").strip())
        except ValueError:
            return np.nan

    frequencies = np.array([number(c) for c in table[0][skip:]])
    values, extras = {}, {}
    for row in table[1:]:
        key = (row[0].strip(), row[1].strip())
        values[key] = np.array([number(c) for c in row[skip:skip + len(frequencies)]])
        extras[key] = row[2].strip() if skip >= 3 and len(row) > 2 else ""
    return frequencies, values, extras


def _ray_condition_rows(project):
    """当該条件の全受音点を揃えてから、虚像法と同じ項目・平均方法で集計する。"""
    import absorption as ab
    from sound_level import _band_index, sti_rating

    direct_only = project.direct_only or (project.nref_mode == "manual" and project.nref == 0)
    files = pj.RESULT_FILES
    required = [("spl", ("Lp_dB",))]
    if not direct_only:
        required = [("rt", ("EDT_s", "T30_s")), ("clarity", ("C50_db", "D50")), *required]
    folders = receiver_folders(project)
    if not folders:
        raise ValueError("比較対象の受音点がありません")
    bands = None
    values = {item: [] for _, items in required for item in items}
    sti_tables = []
    for rec, folder in folders:
        for key, items in required:
            filename = files["ray_method_" + key]
            if key == "spl":
                table = _read_sectioned(project, folder, filename)
                freq, rows = ((table["frequencies"], table["sections"].get("音圧レベル", {}))
                              if table else (None, {}))
            else:
                freq, rows = _read(_find(project, folder, filename))
            if freq is None or any(item not in rows for item in items):
                raise ValueError(f"{rec} の {filename} または比較項目がありません")
            if bands is None:
                bands = np.asarray(freq)
            if not np.array_equal(bands, freq) or any(len(rows[item]) != len(bands) for item in items):
                raise ValueError(f"{rec} の {filename} の周波数帯域または列数が一致しません")
            for item in items:
                values[item].append(rows[item])
        if not ab.is_third_octave(project.band_width):
            filename = files["ray_method_sti"]
            sti = _read_sectioned(project, folder, filename)
            # 音が届く STI 帯域があるときは、その受音点にも STI の結果が要る。
            columns = _band_index(bands)
            if sti is None and np.any(np.isfinite(np.asarray(values["Lp_dB"][-1])[columns[columns >= 0]])):
                raise ValueError(f"{rec} の {filename} がありません")
            if sti is not None:
                if "MTI" not in sti["rows"] or not sti["values"].get("STI"):
                    raise ValueError(f"{rec} の {filename} に STI または MTI がありません")
                sti_tables.append(sti)

    label = project.condition_label or "（既定）"
    records = [(label, item, None, _level_average(rows) if item == "Lp_dB" else _available_mean(rows))
               for item, rows in values.items()]
    if sti_tables:
        overall = np.mean([float(table["values"]["STI"]) for table in sti_tables])
        # STI は 125 Hz から始まる。列番号ではなく周波数で合わせる。
        mti = [dict(zip(table["frequencies"], table["rows"]["MTI"], strict=True))
               for table in sti_tables]
        band_values = _available_mean([[row.get(f, np.nan) for f in bands] for row in mti])
        records.extend(((label, "STI", f"{overall:.3f}", band_values),
                        (label, "評価", sti_rating(overall), None)))
    elif not ab.is_third_octave(project.band_width):
        print(f"[音線法の条件比較] {project.source_folder or '単一音源'} / {label}: "
              "音線法の STI が全受音点で出力されていないため、STI 欄を省きます")
    return bands, records


def _available_mean(rows):
    """欠測を除く算術平均。全点が欠測の帯域は空欄のままにする。"""
    block = np.asarray(rows, dtype=float)
    count = np.sum(~np.isnan(block), axis=0)
    return np.divide(np.nansum(block, axis=0), count,
                     out=np.full(count.shape, np.nan), where=count != 0)


def write_ray_condition_summary(project, conditions, verbose=True):
    """音線法の条件比較 CSV と Excel を棚ごとに書く。"""
    from source_mix import tagged
    from workbook import write_ray_comparison

    room = project.room_label
    name = f"{room}_{RAY_CONDITION_FILE}" if room else RAY_CONDITION_FILE
    path = os.path.join(results_root(project), name)
    records, frequencies = [], None
    for condition, shelves in conditions:
        sub = tagged(condition, tag=project.source_tag)
        try:
            if project.source_tag not in shelves:
                raise ValueError("この棚の音線法の結果がありません")
            bands, rows = _ray_condition_rows(sub)
            if frequencies is not None and not np.array_equal(frequencies, bands):
                raise ValueError("他の条件と周波数帯域が一致しません")
        except (ValueError, OSError, IndexError, csv.Error) as error:
            print(f"[音線法の条件比較] {project.source_folder or '単一音源'} / "
                  f"{sub.condition_label or '（既定）'} を飛ばします（{error}）")
            continue
        frequencies = bands
        records.extend(rows)
    if not records:
        # 今回そろった結果がないとき、前回の比較を残さない。
        for old in (path, os.path.splitext(path)[0] + ".xlsx"):
            if os.path.isfile(old):
                os.remove(old)
        return None
    _write(path, frequencies, records, extra_label="総合", first_label="条件")
    write_ray_comparison(path)
    if verbose:
        print(f"[音線法の条件比較] {len({row[0] for row in records})} 条件: {path}")
    return path


def write_all(project, verbose=True):
    """まとめ表をすべて書く。書けたファイルのパスのリストを返す。"""
    written = []
    tables = [(REVERBERATION_FILE, write_reverberation_summary),
              (CLARITY_FILE, write_clarity_summary),
              (LEVEL_FILE, write_level_summary), (STI_FILE, write_sti_summary)]
    for filename, write in tables:
        skip = project.direct_only and filename in (REVERBERATION_FILE, CLARITY_FILE)
        result = None if skip else write(project, verbose=verbose)
        if result:
            written.append(result)
        else:
            # 同じ条件で直接音のみ・全点遮蔽に切り替えたときに前回値を残さない。
            path = os.path.join(results_root(project), project.prefixed(filename))
            if os.path.isfile(path):
                os.remove(path)
    return written


def main():
    import argparse

    p = argparse.ArgumentParser(
        description="受音点をまたいだ結果のまとめ表を作る（計算はやり直さない）")
    p.add_argument("folder", help="プロジェクトフォルダ")
    a = p.parse_args()

    project = pj.Project.load(a.folder)
    written = write_all(project)
    if not written:
        raise SystemExit(f"{a.folder} に結果が見つかりません（先に計算してください）")


if __name__ == "__main__":
    main()
