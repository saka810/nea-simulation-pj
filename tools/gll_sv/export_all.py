"""全構成（中身の同じ xglc は 1 回だけ）を GLLViewer で計算し、指向性の表を書き出す。

使い方（リポジトリ直下で）:
    tools\\gll_sv\\.venv\\Scripts\\python tools\\gll_sv\\export_all.py <音源データのフォルダ> [--distance 30]
        [--input-signal "AES2 Band-Pass (Pink Noise)"] [--out <書き出し先>] [--only 構成名 ...] [--redo]

音源データのフォルダには GLL\\*.gll と xglc\\*.xglc がある前提。GLL は xglc の "Used System" と
同じ名前のファイル（例 "機種名" → GLL\機種名.gll）を自動で選ぶ。

出力（<書き出し先>\\<構成名>\\）:
  raw_<帯域>Hz.txt / raw_sensitivity.txt … GLLViewer が出した表そのまま
  ポーラー_全周.csv … angle_deg, H_63Hz…, V_63Hz…（各断面を 0° で 0 dB に揃えた値）
  水平.csv / 垂直_全周.csv / 垂直.csv（前方 −90〜90 だけ）… polar_to_directivity.py の入力
  指向性.csv … polar_to_directivity.py で作った球の指向性（72×37 方向）。音源.xlsx から参照する
  感度.csv  … 帯域, 正面 1 m の音圧 [dB]（2.83 Vrms）
直下に 構成の対応.csv（同じ中身の構成）・書き出しログ.json・設定.json（距離など）。
"""
import argparse
import csv
import hashlib
import json
import re
import subprocess
import time
import traceback
from collections import OrderedDict
from pathlib import Path

import gllrun as g
import w32

REPO = Path(__file__).resolve().parents[2]
BANDS = g.BANDS


def groups(data):
    """中身（md5）で構成をまとめ、機種ごとに並べる。"""
    seen = OrderedDict()
    for f in sorted((data / "xglc").glob("*.xglc")):
        raw = f.read_bytes()
        system = re.search(rb'"Used System", "([^"]+)"', raw).group(1).decode("latin-1")
        seen.setdefault(hashlib.md5(raw).hexdigest(), {"system": system, "files": []})["files"].append(f)
    return sorted(seen.values(), key=lambda v: (v["system"], v["files"][0].name))


def sensitivity_at(text, bands):
    freq = {}
    for line in text.splitlines():
        p = line.strip().split("\t")
        if len(p) == 2 and re.fullmatch(r"[\d.]+", p[0]):
            freq[float(p[0])] = float(p[1])
    out = {}
    for b in bands:
        near = min(freq, key=lambda f: abs(f - b))
        out[b] = freq[near] if abs(near / b - 1) < 0.05 else None
    return out


def write_tables(folder, tables, sens_text):
    """GLLViewer の表から CSV 一式を作る。"""
    for b in BANDS:
        text, rows = tables[b]
        (folder / f"raw_{b}Hz.txt").write_text(text, encoding="utf-8")
        if f"Frequency: {b}Hz" not in text or len(rows) != 72:
            raise RuntimeError(f"{b} Hz の表が想定と違います（{len(rows)} 行）")
    (folder / "raw_sensitivity.txt").write_text(sens_text, encoding="utf-8")
    angles = [r[0] for r in tables[BANDS[0]][1]]
    H, V = {}, {}
    for b in BANDS:
        rows = tables[b][1]
        h0, v0 = rows[0][1], rows[0][2]          # 0°（正面）で 0 dB に揃える
        H[b] = [r[1] - h0 for r in rows]
        V[b] = [r[2] - v0 for r in rows]

    def table(name, header, items):
        with open(folder / name, "w", newline="", encoding="utf-8-sig") as s:
            w = csv.writer(s); w.writerow(header); w.writerows(items)

    table("ポーラー_全周.csv", ["angle_deg"] + [f"H_{b}Hz" for b in BANDS] + [f"V_{b}Hz" for b in BANDS],
          ([a] + [round(H[b][i], 2) for b in BANDS] + [round(V[b][i], 2) for b in BANDS]
           for i, a in enumerate(angles)))
    table("水平.csv", ["angle_deg"] + BANDS, ([a] + [round(H[b][i], 2) for b in BANDS] for i, a in enumerate(angles)))
    # 垂直は 90°=上、270°=下（GLLViewer の角度のまま）。全周版と前方だけの版
    table("垂直_全周.csv", ["angle_deg"] + BANDS, ([a] + [round(V[b][i], 2) for b in BANDS] for i, a in enumerate(angles)))
    front = []
    for i, a in enumerate(angles):
        signed = a if a <= 180 else a - 360
        if -90 <= signed <= 90:
            front.append([signed] + [round(V[b][i], 2) for b in BANDS])
    table("垂直.csv", ["angle_deg"] + BANDS, front)
    sens = sensitivity_at(sens_text, BANDS)
    table("感度.csv", ["band_Hz", "sensitivity_dB_2.83V_1m"], ([b, sens[b]] for b in BANDS))


def make_directivity(folder):
    """geosim の変換ツールで球の指向性 CSV を作る（本体の .venv を使う）。"""
    python = REPO / ".venv" / "Scripts" / "python.exe"
    subprocess.run([str(python), "polar_to_directivity.py", str(folder / "水平.csv"),
                    str(folder / "垂直_全周.csv"), str(folder / "指向性.csv"), "--step", "5"],
                   cwd=REPO / "geosim", check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("data", type=Path, help="GLL と xglc のフォルダがある音源データのフォルダ")
    p.add_argument("--out", type=Path, help="書き出し先（既定は <data>\\GLL書き出し）")
    p.add_argument("--distance", type=float, help="バルーンの計算距離 [m]（省略時は画面の値のまま）")
    p.add_argument("--input-signal", choices=g.INPUT_SIGNALS, help="入力信号（帯域ごとのポーラーには効かなかった）")
    p.add_argument("--distance-csv", type=Path,
                   help="構成ごとの距離の表（列「構成」と「最適距離_m」）。ここにある構成は --distance より優先")
    p.add_argument("--only", nargs="*", help="この構成名だけ書き出す")
    p.add_argument("--redo", action="store_true", help="書き出し済みの構成もやり直す")
    a = p.parse_args()
    out = a.out or a.data / "GLL書き出し"
    out.mkdir(parents=True, exist_ok=True)
    per_config = {}
    if a.distance_csv:
        per_config = {r["構成"]: float(r["最適距離_m"]) for r in csv.DictReader(open(a.distance_csv, encoding="utf-8-sig"))}
    items = groups(a.data)
    missing = [it["files"][0].stem for it in items if a.distance_csv and it["files"][0].stem not in per_config and a.distance is None]
    if missing:  # 距離の表に無い構成を画面の値のまま黙って書き出さない
        raise SystemExit(f"距離の表に無い構成があります（--distance で既定値も渡すこと）: {missing}")
    (out / "設定.json").write_text(json.dumps({"distance_m": a.distance, "distance_per_config_m": per_config or None,
                                              "input_signal": a.input_signal,
                                              "resolution": "Intermediate (5°)", "air_attenuation": False},
                                             ensure_ascii=False, indent=1), encoding="utf-8")
    with open(out / "構成の対応.csv", "w", newline="", encoding="utf-8-sig") as s:
        w = csv.writer(s); w.writerow(["書き出しフォルダ", "機種", "同じ中身の構成ファイル"])
        for it in items:
            w.writerow([it["files"][0].stem, it["system"], " / ".join(f.name for f in it["files"])])
    log_path = out / "書き出しログ.json"
    previous = []  # 一部だけやり直すときは前回のログを残し、やり直した構成だけ差し替える
    if a.only and log_path.exists():
        previous = [r for r in json.loads(log_path.read_text(encoding="utf-8")) if r["構成"] not in a.only]
    log, current_gll = [], None
    for n, it in enumerate(items, 1):
        name = it["files"][0].stem
        if a.only and name not in a.only:
            continue
        folder = out / name
        if (folder / "指向性.csv").exists() and not a.redo:
            log.append({"構成": name, "結果": "済み（飛ばした）"}); continue
        gll = a.data / "GLL" / f"{it['system']}.gll"
        started = time.time()
        for attempt in (1, 2):  # 表が空で返ることがたまにある（40 件中 6 件）ので 1 回だけやり直す
            try:
                if not gll.exists():
                    raise FileNotFoundError(f"{gll} がありません（xglc の Used System と同じ名前の GLL が必要）")
                with w32.operating(f"GLLViewer：{n}/{len(items)} {name} を計算して表を書き出し中"):
                    g.restart_with(gll); current_gll = gll  # 毎回起動し直す（長く使うとメモリ不足で止まるため）
                    g.open_configuration(it["files"][0])
                    distance = per_config.get(name, a.distance)
                    shown, _ = g.calculate(distance, a.input_signal)
                    tables = g.polar_tables()
                    sens = g.sensitivity_table()
                folder.mkdir(parents=True, exist_ok=True)
                write_tables(folder, tables, sens)
                make_directivity(folder)
                log.append({"構成": name, "結果": "OK", "指定距離_m": distance, "距離欄": shown,
                            "試行": attempt, "秒": round(time.time() - started)})
                break
            except Exception as e:
                traceback.print_exc()
                g.dismiss_messages(); current_gll = None
                if attempt == 2 or isinstance(e, FileNotFoundError):
                    log.append({"構成": name, "結果": f"失敗: {e}"})
                    break
                print(f"{name}: 失敗したのでやり直します（{e}）", flush=True)
        print(log[-1], flush=True)
        log_path.write_text(json.dumps(previous + log, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
