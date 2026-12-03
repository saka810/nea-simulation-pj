"""原寸PNGからWindows用のアイコンと実寸比較一覧を書き出す。"""

import json
from math import ceil
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


BASE = Path(__file__).resolve().parents[1]
SIZES = {(size, size) for size in (16, 20, 24, 32, 40, 48, 64, 128, 256)}
FONT = Path("C:/Windows/Fonts/BIZ-UDGothicR.ttc")
DARK = "#1E2933"
INK = "#172C35"


def add_safe_margin(image):
    """輪郭が端に近い場合は、画像の端の地色を延ばして余白を足す。"""
    size = image.width
    left, top, right, bottom = image.convert("L").point(
        [255 if level < 215 else 0 for level in range(256)]
    ).getbbox()
    margin = min(left, top, size - right, size - bottom)
    target = 0.075
    padding = ceil((target * size - margin) / (1 - 2 * target))
    if padding <= 0:
        return image

    padded_size = size + 2 * padding
    horizontal = Image.new("RGBA", (padded_size, size))
    horizontal.paste(image, (padding, 0))
    horizontal.paste(image.crop((0, 0, 1, size)).resize((padding, size)), (0, 0))
    horizontal.paste(image.crop((size - 1, 0, size, size)).resize((padding, size)), (padding + size, 0))
    padded = Image.new("RGBA", (padded_size, padded_size))
    padded.paste(horizontal, (0, padding))
    padded.paste(horizontal.crop((0, 0, padded_size, 1)).resize((padded_size, padding)), (0, 0))
    padded.paste(horizontal.crop((0, size - 1, padded_size, size)).resize((padded_size, padding)), (0, padding + size))
    return padded


def export_icon(identifier):
    """原寸を保持して512 pxに縮小し、指定された9サイズをICOに格納する。"""
    raw = BASE / "原寸PNG" / f"{identifier}.png"
    with Image.open(raw) as source:
        if source.format != "PNG" or source.width != source.height:
            raise ValueError(f"原寸を正方形のPNGにしてください。 {raw.name}")
        icon = add_safe_margin(source.convert("RGBA")).resize((512, 512), Image.Resampling.LANCZOS)
    if icon.getchannel("A").getextrema() != (255, 255):
        raise ValueError(f"白い地を不透明にしてください。 {raw.name}")
    icon.save(BASE / "PNG" / f"{identifier}.png")
    path = BASE / "ICO" / f"{identifier}.ico"
    icon.save(path, format="ICO", sizes=sorted(SIZES))
    with Image.open(path) as saved:
        if saved.ico.sizes() != SIZES:
            raise ValueError(f"ICOに必要なサイズがそろっていません。 {path.name}")
        return {size: saved.ico.getimage((size, size)).convert("RGB")
                for size in (16, 32, 48, 256)}


def contact_sheet(previews):
    """比較欄へICOの各画像を実画素のまま貼り付ける。"""
    canvas = Image.new("RGB", (1008, 911), "#EEF1F2")
    draw = ImageDraw.Draw(canvas)
    title = ImageFont.truetype(FONT, 32)
    subtitle = ImageFont.truetype(FONT, 17)
    heading = ImageFont.truetype(FONT, 21)
    label = ImageFont.truetype(FONT, 13)
    draw.text((28, 21), "吸音楔計算　アプリアイコン候補", fill=INK, font=title)
    draw.text((30, 65), "ICOの実寸見本　画像を等倍で表示して比較", fill="#46616A", font=subtitle)

    for index, (design, icons) in enumerate(previews):
        x = 24 + (index % 3) * 324
        y = 104 + (index // 3) * 400
        draw.rounded_rectangle((x, y, x + 311, y + 385), radius=12, fill="#FFFFFF", outline="#D6DFE1")
        draw.text((x + 19, y + 15), f"{design['id'][-1]}　{design['案名']}", fill=INK, font=heading)
        canvas.paste(icons[256], (x + 28, y + 49))
        draw.text((x + 282, y + 44), "256 px", fill="#526A73", font=label, anchor="rs")

        for offset, size, background, caption in (
            (52, 48, "#EEF1F2", "48 px"),
            (121, 32, "#EEF1F2", "32 px"),
            (190, 16, "#EEF1F2", "16 px"),
            (259, 32, DARK, "32 px 暗色"),
        ):
            center = x + offset
            draw.rectangle((center - 29, y + 310, center + 28, y + 365), fill=background)
            canvas.paste(icons[size], (center - size // 2, y + 338 - size // 2))
            draw.text((center, y + 379), caption, fill=INK, font=label, anchor="ms")
    canvas.save(BASE / "一覧.png")


def main():
    designs = json.loads((BASE / "データ.json").read_text(encoding="utf-8-sig"))
    if [design["id"] for design in designs] != [f"W_{letter}" for letter in "ABCDEF"]:
        raise ValueError("データ.jsonにA〜Fの案を順番に登録してください。")
    for folder in ("PNG", "ICO"):
        (BASE / folder).mkdir(exist_ok=True)
    contact_sheet([(design, export_icon(design["id"])) for design in designs])
    print("6案の512 px PNG、9サイズ入りICO、比較一覧を書き出しました。")


if __name__ == "__main__":
    main()
