"""取説（docs/吸音楔計算_取説.md）の入力項目の表を wedge_help.py から書き直す。

リポジトリ直下で .venv/Scripts/python tools/make_wedge_manual.py を実行。
表は <!-- 表:材料 --> と <!-- /表 --> のあいだだけを書き換える（ほかの文章は触らない）。
説明を直すときは geosim/wedge_help.py を直してからこれを走らせる（テスト [74] が食い違いを見つける）。
"""

from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "geosim"))

import wedge_help  # noqa: E402

MANUAL = ROOT / "docs" / "吸音楔計算_取説.md"
PATTERN = re.compile(r"(<!-- 表:(.+?) -->\n).*?(<!-- /表 -->)", re.S)


def fill(text):
    return PATTERN.sub(lambda m: m.group(1) + wedge_help.markdown_table(m.group(2)) + "\n" + m.group(3), text)


if __name__ == "__main__":
    text = MANUAL.read_text(encoding="utf-8")
    MANUAL.write_text(fill(text), encoding="utf-8", newline="")
    print(MANUAL)
