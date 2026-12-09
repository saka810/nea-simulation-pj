"""SV の音源（帳票）と客席の面（座標表）から、構成ごとの代表の投射距離を出す。
客席の面を 0.5 m 間隔で点に分け（聴取高さ＝面の Z＋聴取レベル）、各音源から見た方向の指向性（GLL 100 m 計算の
指向性.csv・2 kHz）と距離で重み付けし（面積 × 10^(dB/10) / r²＝客席へ届くエネルギー。-20 dB より弱い方向は 0）、
距離の重み付き中央値（届くエネルギーの半分がこれより近くに落ちる距離）を代表とする。
音源の向き：SV の方位角は -90°＝-X、0°＝+Y（上から見て時計回りが負）、仰角は Top site（最上段の箱の角度。全体の Site は吊り具の角度で、小型機では違う）。
最適距離＝max(代表の投射距離, 音源長の 2.5 倍)。後者は近すぎて GLL の形が崩れないための下限（説明会で聞いた目安）。
使い方（本体の .venv で）: throw_distance.py <客席.json> <SV音源一覧.csv> <GLL書き出しフォルダ> <出力.csv>"""
import csv, json, math, sys
from pathlib import Path
import numpy as np

aud = json.load(open(sys.argv[1], encoding="utf-8"))
src = list(csv.DictReader(open(sys.argv[2], encoding="utf-8-sig")))
gll = Path(sys.argv[3])          # GLL書き出し（構成ごとのフォルダ）
mapping = list(csv.DictReader(open(gll / "構成の対応.csv", encoding="utf-8-sig")))
out = Path(sys.argv[4])
BAND = "2000.0"

# 客席の点
P, A = [], []
for s in aud:
    pts = np.array(s["points"], float)
    lev = s.get("level") or 1.2
    for i in range(1, len(pts) - 1):  # 扇形に三角形へ
        a, b, c = pts[0], pts[i], pts[i + 1]
        area = 0.5 * np.linalg.norm(np.cross(b - a, c - a))
        n = max(1, int(math.ceil(math.sqrt(area) / 0.5)))
        for u in range(n):
            for v in range(n - u):
                w1, w2 = (u + 1 / 3) / n, (v + 1 / 3) / n
                p = a + w1 * (b - a) + w2 * (c - a)
                P.append(p + [0, 0, lev]); A.append(area / (n * n))
P = np.array(P); A = np.array(A)
print(len(P), "listener points, area", round(A.sum()), "m2")


def directivity(folder):
    rows = list(csv.DictReader(open(folder / "指向性.csv", encoding="utf-8-sig")))
    table = {(round(float(r["azimuth_deg"])) % 360, round(float(r["elevation_deg"]))): float(r[BAND]) for r in rows}
    return table


def throw(s, table):
    az, site = math.radians(float(s["azimuth"])), math.radians(float(s["top_site"]))
    f = np.array([math.sin(az) * math.cos(site), math.cos(az) * math.cos(site), math.sin(site)])
    l = np.cross([0, 0, 1], f); l /= np.linalg.norm(l)
    u = np.cross(f, l)
    v = P - np.array([float(s["x"]), float(s["y"]), float(s["z"])])
    r = np.linalg.norm(v, axis=1)
    azl = (np.degrees(np.arctan2(v @ l, v @ f)) % 360)
    el = np.degrees(np.arcsin(np.clip((v @ u) / r, -1, 1)))
    ka = (np.round(azl / 5) * 5).astype(int) % 360
    ke = (np.round(el / 5) * 5).astype(int)
    db = np.array([table.get((a, e), -99) for a, e in zip(ka, ke)])
    o = np.argsort(r)
    def quant(w):
        cw = np.cumsum(w[o]) / w.sum()
        return [float(r[o][np.searchsorted(cw, p)]) for p in (0.5, 0.25, 0.75)]
    d_only = quant(A * np.where(db > -20, 10 ** (db / 10), 0))
    energy = quant(A * np.where(db > -20, 10 ** (db / 10), 0) / r ** 2)  # 客席へ届くエネルギー
    return (*energy, d_only[0])


res = []
for m in mapping:
    folder = gll / m["書き出しフォルダ"]
    table = directivity(folder)
    members = [x.strip().removesuffix(".xglc") for x in m["同じ中身の構成ファイル"].split("/")]
    per = []
    for name in members:
        s = next(x for x in src if x["name"] == name)
        med, q1, q3, dmed = throw(s, table)
        per.append((name, med, q1, q3, float(s["height"]), dmed))
    med = float(np.median([p[1] for p in per]))
    H = max(p[4] for p in per)
    d_opt = max(round(med), math.ceil(2.5 * H))
    res.append({"構成": m["書き出しフォルダ"], "機種": m["機種"], "台数": len(per), "高さ_m": H,
                "投射距離_中央値_m": round(med, 1), "参考_指向性だけの重み_m": round(float(np.median([p[5] for p in per])), 1),
                "四分位_m": " / ".join(f"{p[0]}: {p[2]:.0f}–{p[3]:.0f}" for p in per),
                "音源長の2.5倍_m": round(2.5 * H, 1), "最適距離_m": d_opt})
    print(f"{m['書き出しフォルダ']:<14} H{H:5.2f}  med {med:5.1f}  2.5H {2.5*H:5.1f}  -> {d_opt:3d} m   ", "; ".join(f"{p[0].split()[1]} {p[1]:.0f} ({p[2]:.0f}-{p[3]:.0f})" for p in per))
w = csv.DictWriter(open(out, "w", newline="", encoding="utf-8-sig"), fieldnames=list(res[0]))
w.writeheader(); w.writerows(res)
