"""distance_study.py の結果を重ねた図と数値表を作る（geosim 本体の .venv で動かす。matplotlib を使う）。

使い方:
    .venv\\Scripts\\python tools\\gll_sv\\distance_compare.py <音源データのフォルダ> <構成名> [--reference 100]
出力: <音源データ>\\GLL書き出し_距離比較\\<構成名>\\距離比較_ポーラー.png・距離比較_数値.csv
数値は、垂直の前方（±90°）の最大の向き・−6 dB 幅と、基準の距離との前方 ±60° の平均差 [dB]。
"""
import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BANDS = [125, 250, 500, 1000, 2000, 4000, 8000]
plt.rcParams["font.family"] = ["Yu Gothic", "Meiryo"]


def load(folder):
    with (folder / "ポーラー_全周.csv").open(encoding="utf-8-sig") as s:
        rows = list(csv.DictReader(s))
    a = np.array([float(r["angle_deg"]) for r in rows])
    H = {b: np.array([float(r[f"H_{b}Hz"]) for r in rows]) for b in BANDS}
    V = {b: np.array([float(r[f"V_{b}Hz"]) for r in rows]) for b in BANDS}
    return a, H, V


def peak_and_width(a, v):
    signed = np.where(a > 180, a - 360, a)
    m = np.abs(signed) <= 90
    s, x = signed[m], v[m]
    order = np.argsort(s); s, x = s[order], x[order]
    k = np.argmax(x)
    inside = s[x >= x[k] - 6]
    return s[k], inside.max() - inside.min() + 5


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("data", type=Path)
    p.add_argument("config")
    p.add_argument("--reference", type=float, default=100, help="差を測る基準の距離 [m]")
    a = p.parse_args()
    base = a.data / "GLL書き出し_距離比較" / a.config
    folders = sorted((f for f in base.glob("*m") if (f / "ポーラー_全周.csv").exists()),
                     key=lambda f: float(f.name[:-1]))
    data = {float(f.name[:-1]): load(f) for f in folders}
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(data)))
    fig = plt.figure(figsize=(20, 11))
    fig.suptitle(f"{a.config}：計算距離によるポーラーの違い  上段＝垂直（右が正面・上が天井）、下段＝水平", fontsize=13)
    for c, b in enumerate([250, 1000, 2000, 4000, 8000]):
        for r, key in enumerate("VH"):
            ax = fig.add_subplot(2, 5, r * 5 + c + 1, projection="polar")
            for (d, (ang, H, V)), col in zip(data.items(), colors):
                y = (V if key == "V" else H)[b]
                ax.plot(np.radians(np.r_[ang, 360]), np.r_[y, y[0]] - y.max(), color=col, lw=1.4, label=f"{d:g} m")
            ax.set_ylim(-40, 3); ax.set_yticks([-30, -20, -10, 0])
            ax.set_title(f"{'垂直' if key == 'V' else '水平'} {b} Hz", fontsize=10, pad=12)
            if r == 0 and c == 0:
                ax.legend(loc="lower left", fontsize=8, bbox_to_anchor=(-0.45, -0.35))
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(base / "距離比較_ポーラー.png", dpi=100)
    ref = data.get(a.reference)
    lines = ["帯域,距離_m,垂直の最大の向き_deg,垂直の-6dB幅_deg,基準との差_前方平均_dB"]
    for b in BANDS:
        for d, (ang, H, V) in data.items():
            pk, w = peak_and_width(ang, V[b])
            diff = ""
            if ref is not None:
                m = np.abs(np.where(ang > 180, ang - 360, ang)) <= 60
                v1, v0 = V[b] - V[b].max(), ref[2][b] - ref[2][b].max()
                diff = f"{np.mean(np.abs(v1[m] - v0[m])):.1f}"
            lines.append(f"{b},{d:g},{pk:.0f},{w:.0f},{diff}")
    (base / "距離比較_数値.csv").write_text("﻿" + "\n".join(lines), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
