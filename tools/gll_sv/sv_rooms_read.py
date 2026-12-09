"""SV の座標表を読む：数字は OCR、符号（マイナス）は画素で判定する。
OCR はマイナスを「•」「.」にしたり落としたりするので、OCR の先頭の記号は捨て、
セルの最初の数字の左隣（文字の上端から 3〜6 行下）に淡い横棒があるかで符号を決める。
読めないセルは報告し、面ごと除外する（黙って使わない。画像を見て手で足す）。
OCR は Windows 標準（sv_ocr.ps1）。ocr.jsonl が無ければ、画像を 3 倍に拡大して自動で OCR する。
使い方: sv_rooms_read.py <sv_rooms_walk の撮影フォルダ> <ocr.jsonl> <出力.json>
出力の surfaces は同じ形の面（配置違いの写しのグループ）を 1 つにまとめたもの。"""
import json, re, subprocess, sys
from pathlib import Path
from PIL import Image

caps = Path(sys.argv[1]); ocr = Path(sys.argv[2]); out = Path(sys.argv[3])
if not ocr.exists():
    big = caps.with_name(caps.name + "_x3"); big.mkdir(exist_ok=True)
    for f in caps.glob("*.png"):
        im = Image.open(f).convert("L"); im.resize((im.width * 3, im.height * 3), Image.LANCZOS).save(big / f.name)
    subprocess.run(["powershell", "-NoProfile", "-ExecutionPolicy", "Bypass", "-File",
                    str(Path(__file__).with_name("sv_ocr.ps1")), "-Dir", str(big), "-Out", str(ocr)], check=True)
log = [d for d in json.load(open(caps / "log.json")) if "x" in d]
recs = {json.loads(l)["file"]: json.loads(l)["words"] for l in open(ocr, encoding="utf-8")}
DIG = re.compile(r"^\d+(\.\d{1,2})?$")


def hlines(im):
    w, h = im.size; px = im.load()
    hl = [y for y in range(h) if sum(px[x, y] < 128 for x in range(w)) > 0.9 * w]
    return [y for i, y in enumerate(hl) if i == 0 or y - hl[i - 1] > 1]


def vlines(im, y0, y1):
    w, h = im.size; px = im.load()
    v = [x for x in range(w) if all(px[x, y] < 128 for y in range(y0 + 1, y1))]
    return [x for i, x in enumerate(v) if i == 0 or x - v[i - 1] > 1]


def has_minus(cell):
    w, h = cell.size; px = cell.load()
    dark = [(x, y) for x in range(w) for y in range(h) if px[x, y] < 128]
    if not dark:
        return None
    xd = min(x for x, _ in dark); top = min(y for _, y in dark)
    region = [(x, y) for x in range(max(0, xd - 7), xd - 1) for y in range(h) if px[x, y] < 215]
    if not region:
        return False
    ys = {y - top for _, y in region}
    return ys <= {3, 4, 5, 6}


def name_of(step):
    ws = recs.get(f"n{step:04d}.png", [])
    if not ws:
        return ""
    y0 = min(w["y"] for w in ws)
    return " ".join(w["t"] for w in sorted(ws, key=lambda w: w["x"]) if w["y"] - y0 < 15)


surfaces, issues = [], []
for d in log:
    if not d.get("surface"):
        continue
    step = d["step"]
    im = Image.open(caps / f"t{step:04d}.png").convert("L")
    words = recs.get(f"t{step:04d}.png", [])
    hl = hlines(im)
    pts, bad = [], []
    for y0, y1 in zip(hl, hl[1:]):
        if not (12 <= y1 - y0 <= 24):
            continue
        band = im.crop((0, y0 + 1, im.width, y1))
        if sum(band.getdata()) / (band.width * band.height) < 128:
            band = band.point(lambda v: 255 - v)
        vl = vlines(im, y0, y1)
        if len(vl) < 4:
            continue
        cy = (y0 + y1) / 2 * 3
        row_words = [w for w in words if abs(w["y"] + w["h"] / 2 - cy) < 20]
        if not any(w["t"] == "Point" for w in row_words):
            continue  # 見出しの行など
        bounds = vl + [im.width] if len(vl) == 4 else vl[:5]
        xyz = []
        for c in (1, 2, 3):
            cx0, cx1 = bounds[c] + 2, bounds[c + 1] - 1
            t = "".join(w["t"] for w in sorted(row_words, key=lambda w: w["x"]) if cx0 * 3 - 10 <= w["x"] < cx1 * 3)
            t = t.replace(",", ".").replace("I", "1").replace("l", "1").replace("O", "0").replace("o", "0")
            t = re.sub(r"^[^\d]+", "", t)
            m = has_minus(band.crop((cx0, 0, cx1, band.height)))
            if not DIG.match(t) or m is None:
                bad.append((c, t)); xyz.append(None); continue
            xyz.append(-float(t) if m else float(t))
        if None in xyz:
            continue
        pts.append(tuple(xyz))
    level = None
    for w in words:
        if w["x"] > 1150 and w["y"] < 60 and re.match(r"^\d+(\.\d+)?$", w["t"]):
            level = float(w["t"])
    rec = {"step": step, "name": name_of(step), "level": level, "points": pts}
    if bad or len(pts) < 3:
        rec["bad"] = bad
        issues.append(rec)
    else:
        surfaces.append(rec)

# 同じ面を 2 度撮ったもの（判定の迷いで同じ行に留まった）を除く
uniq, seen = [], set()
for s in surfaces:
    key = tuple(map(tuple, s["points"]))
    if key in seen:
        continue
    seen.add(key); uniq.append(s)
json.dump({"surfaces": uniq, "issues": issues}, open(out, "w", encoding="utf-8"), ensure_ascii=False, indent=0)
print(len(uniq), "surfaces ok (", len(surfaces) - len(uniq), "duplicates dropped );", len(issues), "with issues")
for s in issues:
    print("  ", s["step"], s["name"], s.get("bad"), len(s["points"]))
