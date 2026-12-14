"""SV 帳票の文字から音源ごとの位置・向き・利得・遅延を表にする。

帳票はツールバーの REPORT → Save の PDF を `pdftotext -layout` で文字にしたもの。
★保存先のパスに日本語があると SV が PDF 作成エラーになる。英字だけのフォルダに保存してから移す。
★仰角に使うのは top_site（最上段の箱の角度）。site はアレイ全体（吊り具）の角度で、小型機では違う。
使い方: sv_report.py <帳票.txt> <出力.csv>"""
import csv, re, sys
txt = open(sys.argv[1], encoding="utf-8", errors="replace").read()
txt = txt.replace(chr(12), chr(10))
txt = re.sub(r"\n\s*Page \d+ of \d+\s*\n", "\n", txt)
num = r"(-?[\d.]+)"
rows = []
# 見出し（Group / Source）を順にたどる。Group の階層は番号から推定し（n 番は直前の n-1 番と兄弟）、上位の Group の利得・遅延を積む（★遅延もグループに付くことがある。2026-12-14 に取り出し漏れで判明）
heads = list(re.finditer(r"^\s*(\d+)\. (Group|Source): (.+)$", txt, re.M))
group_stack = []  # (name, gain, 番号, delay)
for i, m in enumerate(heads):
    end = heads[i + 1].start() if i + 1 < len(heads) else len(txt)
    block = txt[m.end():end]
    kind, name = m.group(2), m.group(3).strip()
    if kind == "Group":
        g = re.search(r"^Gain:\s*" + num + " dB", block, re.M)
        d = re.search(r"^Delay:\s*" + num + " ms", block, re.M)
        n = int(m.group(1))
        if n > 1:  # 番号が n なら、直前の n-1 番の Group と兄弟（その階層まで戻って置き換える）
            while group_stack and group_stack[-1][2] != n - 1:
                group_stack.pop()
            group_stack.pop()
        group_stack.append((name, float(g.group(1)) if g else 0.0, n, float(d.group(1)) if d else 0.0))
        continue
    def f(pat):
        r = re.search(pat, block, re.M)
        return r.groups() if r else None
    p = f(r"^Position \(X; Y; Z, m\): " + num + "; " + num + "; " + num)
    rows.append(dict(
        name=name,
        groups=" / ".join(gs[0] for gs in group_stack),
        config=(f(r"^Configuration: (.+)$") or [""])[0].strip(),
        x=p[0] if p else "", y=p[1] if p else "", z=p[2] if p else "",
        site=(f(r"^Site: " + num) or [""])[0],
        azimuth=(f(r"^Azimuth: " + num) or [""])[0],
        top_site=(f(r"^Top site: " + num) or [""])[0],
        bottom_site=(f(r"^Bottom site: " + num) or [""])[0],
        bottom_z=(f(r"^Bottom elevation: " + num) or [""])[0],
        height=(f(r"^Spatial dimensions \(X; Y; Z, m\): " + num + "; " + num + "; " + num) or ["", "", ""])[2],
        gain=(f(r"^Gain:\s*" + num) or ["0"])[0],
        delay=(f(r"^Delay:\s*" + num) or ["0"])[0],
        group_gains=" / ".join(f"{gs[1]:g}" for gs in group_stack if gs[1]),
        group_delays=" / ".join(f"{gs[3]:g}" for gs in group_stack if gs[3]),
    ))
w = csv.DictWriter(open(sys.argv[2], "w", newline="", encoding="utf-8-sig"), fieldnames=list(rows[0]))
w.writeheader(); w.writerows(rows)
print(len(rows), "sources")
for r in rows:
    print(f"{r['name']:<20} {r['x']:>7} {r['y']:>7} {r['z']:>6} site{r['site']:>5} az{r['azimuth']:>7} top{r['top_site']:>5} bot{r['bottom_site']:>6} g{r['gain']:>5} d{r['delay']:>7}  [{r['group_gains']}|{r['group_delays']}] {r['groups'][-40:]}")
