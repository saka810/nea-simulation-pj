"""原寸PNGからWindows用のアイコンと実寸比較一覧を書き出す。"""

import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


BASE = Path(__file__).resolve().parents[1]
SIZES = {(size, size) for size in (16, 20, 24, 32, 40, 48, 64, 128, 256)}
FONT = Path("C:/Windows/Fonts/BIZ-UDGothicR.ttc")
DARK = "#1E2933"
INK = "#172C35"


def frame_icon(image):
    """透過画像の外形を切り出し、長辺の両端に約8%の余白を取る。"""
    alpha = image.getchannel("A")
    bounds = alpha.point(lambda value: 255 if value >= 32 else 0).getbbox()
    if bounds is None or alpha.getextrema()[0] != 0:
        raise ValueError("絵柄があり背景が透過した画像を指定してください。")
    subject = image.crop(bounds)
    scale = 430 / max(subject.size)
    subject = subject.resize(tuple(round(length * scale) for length in subject.size), Image.Resampling.LANCZOS)
    icon = Image.new("RGBA", (512, 512))
    icon.paste(subject, ((512 - subject.width) // 2, (512 - subject.height) // 2))
    return icon


def render_side_svgs():
    """側面図のSVGを1024 pxの透過PNGに描画する。"""
    from PySide6.QtCore import QSize
    from PySide6.QtGui import QImage, QPainter
    from PySide6.QtSvg import QSvgRenderer

    for identifier in ("S_C", "S_D"):
        svg = BASE / "コード" / f"{identifier}.svg"
        renderer = QSvgRenderer(str(svg))
        if not renderer.isValid():
            raise ValueError(f"SVGを読み込めません。 {svg.name}")
        image = QImage(QSize(1024, 1024), QImage.Format.Format_ARGB32_Premultiplied)
        image.fill(0)
        painter = QPainter(image)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        renderer.render(painter)
        painter.end()
        if not image.save(str(BASE / "原寸PNG" / f"{identifier}.png")):
            raise OSError(f"原寸PNGを保存できません。 {identifier}")


def export_icon(identifier):
    """原寸を保持して512 pxに縮小し、指定された9サイズをICOに格納する。"""
    raw = BASE / "原寸PNG" / f"{identifier}.png"
    with Image.open(raw) as source:
        if source.format != "PNG" or source.width != source.height:
            raise ValueError(f"原寸を正方形のPNGにしてください。 {raw.name}")
        icon = frame_icon(source.convert("RGBA"))
    icon.save(BASE / "PNG" / f"{identifier}.png")
    path = BASE / "ICO" / f"{identifier}.ico"
    icon.save(path, format="ICO", sizes=sorted(SIZES))
    with Image.open(path) as saved:
        if saved.ico.sizes() != SIZES:
            raise ValueError(f"ICOに必要なサイズがそろっていません。 {path.name}")
        return {size: saved.ico.getimage((size, size)).convert("RGBA")
                for size in (16, 32, 48, 256)}


def contact_sheet(previews):
    """比較欄へICOの各画像を実画素のまま貼り付ける。"""
    canvas = Image.new("RGB", (688, 916), "#EEF1F2")
    draw = ImageDraw.Draw(canvas)
    title = ImageFont.truetype(FONT, 32)
    subtitle = ImageFont.truetype(FONT, 17)
    heading = ImageFont.truetype(FONT, 21)
    label = ImageFont.truetype(FONT, 13)
    draw.text((28, 21), "吸音楔計算　アプリアイコン候補", fill=INK, font=title)
    draw.text((30, 65), "ICOの実寸見本　画像を等倍で表示して比較", fill="#46616A", font=subtitle)

    for index, (design, icons) in enumerate(previews):
        x = 24 + (index % 2) * 328
        y = 101 + (index // 2) * 401
        draw.rounded_rectangle((x, y, x + 311, y + 390), radius=12, fill="#FFFFFF", outline="#D6DFE1")
        draw.text((x + 19, y + 15), f"{design['id']}　{design['案名']}", fill=INK, font=heading)
        canvas.paste(icons[256], (x + 28, y + 49), icons[256])
        draw.text((x + 282, y + 44), "256 px", fill="#526A73", font=label, anchor="rs")

        for offset, size, background, caption in (
            (52, 48, "#EEF1F2", "48 px"),
            (121, 32, "#EEF1F2", "32 px"),
            (190, 16, "#EEF1F2", "16 px"),
            (259, 32, DARK, "32 px 暗色"),
        ):
            center = x + offset
            draw.rectangle((center - 29, y + 310, center + 28, y + 365), fill=background)
            canvas.paste(icons[size], (center - size // 2, y + 338 - size // 2), icons[size])
            draw.text((center, y + 379), caption, fill=INK, font=label, anchor="ms")
    canvas.save(BASE / "一覧.png")


def main():
    designs = json.loads((BASE / "データ.json").read_text(encoding="utf-8-sig"))
    if [design["id"] for design in designs] != [f"S_{letter}" for letter in "ABCD"]:
        raise ValueError("データ.jsonにS_A〜S_Dの案を順番に登録してください。")
    for folder in ("原寸PNG", "PNG", "ICO"):
        (BASE / folder).mkdir(exist_ok=True)
    render_side_svgs()
    contact_sheet([(design, export_icon(design["id"])) for design in designs])
    print("4案の512 px PNG、9サイズ入りICO、比較一覧を書き出しました。")


if __name__ == "__main__":
    main()
