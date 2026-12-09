"""SV の 3D ROOM DATA の木を 1 行ずつたどり、客席の面の座標表を撮る（読むのは sv_rooms_read.py）。

前提：3D ROOM DATA を浮いた小窓にして 1024×768 の画面の上いっぱいに広げ、Audiences の面を 1 つ選んで
右に Name/X/Y/Z の表が出ている状態（TREE・TABLE の座標はこの配置で測った値。画面が違えば測り直す）。
使い方（tools\\gll_sv\\.venv の python で）: sv_rooms_walk.py <撮影先フォルダ> <最大の手数>
面なら表（Name/X/Y/Z）を撮って ↓、グループなら → を 2 回（閉じていれば開いて最初の子へ）。
選択行の帯の左端（＝木の深さ）が開始時の根より浅く／同じになったら止める。"""
import sys, time, json
from pathlib import Path
from PIL import ImageGrab
from pywinauto import keyboard
sys.path.insert(0, str(Path(__file__).resolve().parent))
import w32, sv

OUT = Path(sys.argv[1]); OUT.mkdir(exist_ok=True)
MAXSTEP = int(sys.argv[2])
TREE = (22, 140, 545, 655)      # 木の範囲
TABLE = (558, 140, 1002, 650)   # 右の表の範囲

def state():
    im = ImageGrab.grab()
    # 選択行：木の中で暗い帯（列 x=300 を縦に見る）
    px = im.load()
    rows = [y for y in range(TREE[1], TREE[3]) if sum(px[300, y][:3]) < 200]
    if not rows:
        return im, None, None
    y1 = rows[0]
    while y1 + 1 in rows:
        y1 += 1
    rows = list(range(rows[0], y1 + 1))  # 最初の暗い帯だけ（下の枠線を含めない）
    y0 = rows[0]; yc = rows[0] + 1  # 帯の上端（文字のない高さ）で左端を探す
    x = 300
    while x > TREE[0] and sum(px[x - 1, yc][:3]) < 200:
        x -= 1
    # 表の見出し（Name/X/Y/Z）の灰色の帯があるか＝面か
    is_surface = sum(px[615, 178][:3]) < 450 and sum(px[615, 178][:3]) > 150
    return im, (x, y0, rows[-1]), is_surface

log = []
with w32.operating("SoundVision：客席の面の座標を順に読み取ります（数分）"):
    sv.ensure_front()
    from pywinauto import mouse
    _, sel0, _ = state()
    mouse.click(coords=(250, (sel0[1] + sel0[2]) // 2))  # 選択中の行を押して木にキー入力を向ける
    time.sleep(0.4); keyboard.send_keys("{HOME}")  # 木の先頭（Audiences）へ
    root_x = None
    for step in range(MAXSTEP):
        time.sleep(0.45)
        im, sel, surf = state()
        if sel is None:
            log.append({"step": step, "err": "no selection"}); break
        x, y0, y1 = sel
        if root_x is None:
            root_x = x
        elif x <= root_x and step > 0 and log and log[-1].get("x", 99) > root_x:
            log.append({"step": step, "stop": "back to root level", "x": x}); break
        im.crop(TABLE).save(OUT / f"t{step:04d}.png")
        im.crop((x, y0, 545 - 60, y1 + 1)).save(OUT / f"n{step:04d}.png")
        log.append({"step": step, "x": x, "surface": bool(surf)})
        if surf:
            keyboard.send_keys("{DOWN}")
        else:
            keyboard.send_keys("{RIGHT}"); time.sleep(0.3); keyboard.send_keys("{RIGHT}")
json.dump(log, open(OUT / "log.json", "w"), indent=0)
print(len(log), log[-3:])
