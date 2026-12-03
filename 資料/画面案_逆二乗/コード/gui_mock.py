"""取説用の画面写真に試作の図を差し込んで「画面に載せた見え方」を作る（試作）。"""
import sys
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

S = Path(sys.argv[1])
SHOT = Path(r"C:\Users\sakayoshi\Desktop\nea-simulation-pj\docs\画像\吸音楔\wedge_conditions.png")
OUT = Path(sys.argv[2])
R = r"C:\Windows\Fonts\BIZ-UDGothicR.ttc"
B = r"C:\Windows\Fonts\BIZ-UDGothicB.ttc"
f13 = ImageFont.truetype(R, 14, index=1)    # index=1 が BIZ UDPGothic
f12 = ImageFont.truetype(R, 12, index=1)
fb16 = ImageFont.truetype(B, 16, index=1)
fb20 = ImageFont.truetype(B, 20, index=1)
INK, ACC, LINE, SOFT, GRAY = "#1E2933", "#2C5A85", "#CDD3D9", "#D8E3EE", "#5F6B76"


def paste_fig(img, fig_path, box):
    x0, y0, x1, y1 = box
    fig = Image.open(fig_path).convert("RGB")
    scale = min((x1 - x0) / fig.width, (y1 - y0) / fig.height)
    fig = fig.resize((int(fig.width*scale), int(fig.height*scale)), Image.LANCZOS)
    d = ImageDraw.Draw(img)
    d.rectangle(box, fill="white")
    img.paste(fig, (x0 + (x1 - x0 - fig.width)//2, y0))


def field(d, x, y, label, value, w=200, combo=False, changed=False):
    if changed:
        d.rounded_rectangle((x - 6, y - 3, x + d.textlength(label, font=f13) + 6, y + 19), 3, fill=SOFT)
    d.text((x, y), label, font=f13, fill=INK)
    fx = x + 130
    d.rectangle((fx, y - 4, fx + w, y + 20), fill="white", outline="#9aa5b1")
    d.text((fx + 6, y - 1), value, font=f13, fill=INK)
    if combo:
        d.polygon([(fx + w - 18, y + 5), (fx + w - 8, y + 5), (fx + w - 13, y + 11)], fill=GRAY)
    d.text((fx + w + 10, y - 1), "?", font=f12, fill="#8a96a3")


# ---- 1) 条件タブ：山数を入れる形 ----
img = Image.open(SHOT).convert("RGB")
d = ImageDraw.Draw(img)
# 「ベース全幅 W」の行を「ブロック幅」「山数」の 2 行に（下の 2 行は 1 行ぶん下げて描き直す）
d.rectangle((455, 412, 838, 505), fill="white")
field(d, 468, 418, "ブロック幅", "600", w=90)
d.text((468 + 130 + 90 + 30, 418), "山数", font=f13, fill=INK)
d.rectangle((468 + 130 + 90 + 70, 414, 468 + 130 + 90 + 120, 438), fill="white", outline="#9aa5b1")
d.text((468 + 130 + 90 + 78, 417), "3", font=f13, fill=INK)
d.text((468 + 130, 446), "→ 山 1 つの幅 W ＝ 600 ÷ 3 ＝ 200", font=f12, fill=ACC)
for yy, val in ((338, "450"), (396, "50")):
    d.rectangle((572, yy - 9, 780, yy + 9), fill="white")
    d.text((574, yy - 9), val, font=f13, fill=INK)
field(d, 468, 474, "先端の入れ方", "切り落とし長", combo=True)
paste_fig(img, S / "wedge_block.png", (848, 95, 1455, 835))
d = ImageDraw.Draw(img)
d.rectangle((848, 60, 1455, 94), fill="white")
d.text((852, 70), "寸法入り形状図", font=fb16, fill=INK)
img.save(OUT / "画面案_条件_山数.png")

# ---- 2) 逆二乗タブ：室の図に切り替わる ----
def inverse_tab(kind, view, source, fig_path, out_name):
  global d, y
  img = Image.open(SHOT).convert("RGB")
  d = ImageDraw.Draw(img)
  # 左の手順欄に ④ を足して選択中にする
  d.rectangle((0, 30, 173, 870), fill="#E9ECEF")
  steps = [("条件", "2 条件"), ("計算・比較", "計算済み"), ("体裁・出力", ""), ("逆二乗", "半無響室" if kind == "hemi" else "無響室")]
  for i, (name, sub) in enumerate(steps):
      y = 40 + i*52
      if i == 3:
          d.rectangle((0, y - 4, 173, y + 44), fill="white")
          d.rectangle((0, y - 4, 4, y + 44), fill=ACC)
          d.ellipse((14, y + 6, 34, y + 26), fill=ACC)
          d.text((20, y + 7), "4", font=f12, fill="white")
      else:
          d.ellipse((14, y + 6, 34, y + 26), outline="#8a96a3")
          d.text((20, y + 7), str(i + 1), font=f12, fill=GRAY)
      d.text((46, y + 2), name, font=f13 if i != 3 else fb16, fill=INK)
      if sub:
          d.text((46, y + 22), sub, font=f12, fill=GRAY)
  # 真ん中から左を室の入力に描き替える
  d.rectangle((178, 30, 840, 870), fill="white")
  d.text((202, 38), "逆二乗", font=fb20, fill=INK)
  y = 80


  def head(text):
      global y
      d.text((202, y), text, font=fb16, fill=INK)
      d.line((202, y + 26, 830, y + 26), fill=LINE)
      y += 40


  head("室")
  d.text((214, y), "室の種類", font=f13, fill=INK)
  for k, (lab, on) in enumerate((("半無響室（床は剛）", kind == "hemi"), ("無響室", kind == "full"))):
      cx = 344 + k*190
      d.ellipse((cx, y + 1, cx + 16, y + 17), outline=ACC if on else "#9aa5b1", width=2)
      if on:
          d.ellipse((cx + 4, y + 5, cx + 12, y + 13), fill=ACC)
      d.text((cx + 22, y), lab, font=f13, fill=INK)
  y += 34
  for lab, val in (("躯体内寸 長辺 X", "6000"), ("躯体内寸 短辺 Y", "4800"), ("躯体内寸 高さ Z", "4000")):
      field(d, 214, y, lab, val, w=120)
      d.text((214 + 130 + 120 + 30, y), "mm", font=f12, fill=GRAY)
      y += 32
  d.text((214, y), "楔先端間（計算の面）：4800 × 3600 × " + ("3400" if kind == "hemi" else "2800") + "　← 楔の奥行き 600 を差し引き", font=f12, fill=ACC)
  y += 34
  head("楔の割り当て")
  for lab, val in (("壁（4 面）", "標準楔"), ("天井", "標準楔")):
      field(d, 214, y, lab, val, w=200, combo=True)
      y += 32
  d.text((214, y), "床", font=f13, fill=INK)
  d.text((344, y), "剛（半無響室）", font=f13, fill=GRAY) if kind == "hemi" else field(d, 214, y, "床", "標準楔", w=200, combo=True)
  y += 36
  head("音源と計算")
  field(d, 214, y, "音源の位置", source[0], w=200, combo=True)
  y += 32
  if source[1]:  # 「任意」のときだけ座標の欄を出す（躯体の隅を原点にした mm）
      for k, (axis, v) in enumerate(zip("XYZ", source[1])):
          xx = 344 + k*96
          d.text((xx, y), axis, font=f13, fill=INK)
          d.rectangle((xx + 16, y - 4, xx + 82, y + 20), fill="white", outline="#9aa5b1")
          d.text((xx + 22, y - 1), v, font=f13, fill=INK)
      d.text((344 + 3*96 + 4, y), "mm（躯体の隅から）", font=f12, fill=GRAY)
      y += 32
  field(d, 214, y, "反射回数", "5", w=80)
  y += 32
  field(d, 214, y, "足し方", "複素和（位相を含む）", w=200, combo=True)
  y += 32
  field(d, 214, y, "周波数", "1/3 オクターブ帯域平均", w=200, combo=True)
  y += 36
  head("測線")
  for lab, on in (("① 真上", True), ("② 短辺稜線方向", True), ("③ 長辺稜線方向", True), ("④ 隅方向", True)) + ((("⑤ 真下", True),) if kind == "full" else ()):
      d.rectangle((214, y + 1, 230, y + 17), outline=ACC, width=2, fill=ACC if on else "white")
      d.text((217, y - 1), "✓", font=f13, fill="white")
      d.text((240, y), lab, font=f13, fill=INK)
      y += 28
  field(d, 214, y + 4, "刻み・範囲", "0.1 m ・ 0.5 m〜先端の手前", w=220)
  d.rounded_rectangle((640, 818, 830, 852), 4, fill=ACC)
  d.text((672, 826), "逆二乗を計算", font=fb16, fill="white")
  d.line((842, 60, 842, 860), fill=LINE, width=2)
  paste_fig(img, fig_path, (848, 132, 1455, 868))
  d = ImageDraw.Draw(img)
  d.rectangle((848, 60, 1455, 94), fill="white")
  d.text((852, 70), "室の図（音源と測線）", font=fb16, fill=INK)
  for k, lab in enumerate(("平面・断面", "パース")):
      on = (k == 0) == (view == "plan")
      x0 = 852 + k*104
      d.rectangle((x0, 100, x0 + 100, 126), fill=ACC if on else "white", outline=ACC)
      d.text((x0 + 50 - d.textlength(lab, font=f13)/2, 104), lab, font=f13, fill="white" if on else ACC)
  img.save(OUT / out_name)


inverse_tab("hemi", "plan", ("床の中心", None), S / "room_hemi.png", "画面案_逆二乗_半無響.png")
inverse_tab("full", "persp", ("任意（座標を入れる）", ("2400", "2000", "1500")), S / "off" / "パース_無響.png", "画面案_逆二乗_無響_パース.png")
print("ok")
