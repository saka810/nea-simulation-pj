"""音源.xlsx（下書き）に SV 帳票の向き・利得・遅延・位置を入れ、指向性ファイルを指定のフォルダへ向け直す。
その場で直す（体裁は触らない）。行は「構成（xglc）」列の名前で SV の音源と照合する。
方位角：geosim は +X から反時計回り、SV は -90°＝-X・0°＝+Y なので 90 - SV。仰角＝SV の Top site（最上段の箱。全体の Site は吊り具の角度）。
利得＝音源の Gain ＋所属グループの Gain の合計。遅延＝音源の Delay ＋所属グループの Delay の合計。
直す前の写しを「音源_SV反映前.xlsx」として残す。
使い方（本体の .venv で）: fill_source_xlsx.py <音源.xlsx> <SV音源一覧.csv> <指向性を使う GLL書き出しフォルダ>"""
import csv, shutil, sys
from copy import copy
from pathlib import Path
from openpyxl import load_workbook

xlsx, sources_csv, gll_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
mapping = {}  # 構成ファイル名 → 書き出しフォルダ
for r in csv.DictReader(open(gll_dir / "構成の対応.csv", encoding="utf-8-sig")):
    for f in r["同じ中身の構成ファイル"].split("/"):
        mapping[f.strip().removesuffix(".xglc")] = r["書き出しフォルダ"]
src = {r["name"]: r for r in csv.DictReader(open(sources_csv, encoding="utf-8-sig"))}
backup = xlsx.with_name(xlsx.stem + "_SV反映前.xlsx")
if not backup.exists():  # 最初の写しを上書きしない
    shutil.copy2(xlsx, backup)
wb = load_workbook(xlsx); ws = wb.active
head = [c.value for c in ws[1]]
col = {h: i + 1 for i, h in enumerate(head)}
extra = ["SV位置X [m]", "SV位置Y [m]", "SV位置Z [m]"]
for h in extra:
    if h not in col:
        c = ws.cell(row=1, column=ws.max_column + 1, value=h)
        src_cell = ws.cell(row=1, column=col["構成（xglc）"])
        c.font, c.fill, c.border, c.alignment = (copy(src_cell.font), copy(src_cell.fill), copy(src_cell.border), copy(src_cell.alignment))
        col[h] = c.column
done = []
for row in range(2, ws.max_row + 1):
    cfg = ws.cell(row=row, column=col["構成（xglc）"]).value
    if not cfg:
        continue
    s = src[cfg]  # 無ければ KeyError で止める（黙って 0 のままにしない）
    gain = float(s["gain"]) + sum(float(g) for g in s["group_gains"].split(" / ") if g)
    vals = {"利得 [dB]": round(gain, 2), "遅延 [ms]": round(float(s["delay"]) + sum(float(d) for d in s.get("group_delays", "").split(" / ") if d), 3),
            "方位角 [度]": round((90 - float(s["azimuth"])) % 360, 2), "仰角 [度]": float(s["top_site"]),
            "指向性ファイル": str(gll_dir / mapping[cfg] / "指向性.csv"),
            "SV位置X [m]": float(s["x"]), "SV位置Y [m]": float(s["y"]), "SV位置Z [m]": float(s["z"])}
    for k, v in vals.items():
        ws.cell(row=row, column=col[k], value=v)
    if "要入力" in col:
        ws.cell(row=row, column=col["要入力"], value="DXF の src 点を SV 位置に置く（角度・利得・遅延は SV 帳票 2026-12-09 から反映済み）")
    done.append(ws.cell(row=row, column=col["名前"]).value)
wb.save(xlsx)
print(len(done), "rows updated")
