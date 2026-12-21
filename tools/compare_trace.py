"""別々のフォルダで同じ条件を回した結果を照合。入力と既存結果は書き換えない。"""
import argparse
from collections import Counter
import csv
import filecmp
from pathlib import Path

import numpy as np


def arrays(a, b):
    """npz の格納日時・圧縮方法には依存しない。型、形、順序、値は厳密に比較。"""
    diff = []
    counts = [0, 0]
    with np.load(a, allow_pickle=False) as left, np.load(b, allow_pickle=False) as right:
        for key in sorted(set(left.files) | set(right.files)):
            if key not in left.files or key not in right.files:
                diff.append(key)
                continue
            x, y = left[key], right[key]
            if key in ("ray_id", "reflection_count"):
                counts = [len(x), len(y)]
            if x.dtype != y.dtype or not np.array_equal(x, y, equal_nan=x.dtype.kind == "f"):
                diff.append(key)
    return counts, diff


def table(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return dict(csv.reader(stream))


def save(folder, name, header, rows):
    with (folder / name).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def compare(reference, candidate, output):
    def files(folder):
        return {p.relative_to(folder) for p in folder.rglob("*")
                if p.is_file() and p.suffix.lower() in (".npz", ".csv", ".wav")}

    if reference.resolve() == candidate.resolve():
        raise ValueError("比較元と比較先に別の結果フォルダを指定してください")
    if any(output.resolve().is_relative_to(folder.resolve()) for folder in (reference, candidate)):
        raise ValueError("照合結果の出力先は比較する2つの結果フォルダの外に指定してください")
    left, right = files(reference), files(candidate)
    if not left or not right:
        raise ValueError("比較できるファイルがありません")
    output.mkdir(parents=True, exist_ok=True)
    detail, stages, timing, errors = [], [], [], []
    totals = Counter()
    for rel in sorted(left | right):
        a, b = reference / rel, candidate / rel
        counts, diff = ["", ""], []
        if rel not in left or rel not in right:
            diff = ["比較元なし" if rel not in left else "比較先なし"]
        elif rel.name.endswith("計算情報.csv"):
            x, y = table(a), table(b)
            for key in ("音線数", "最大反射回数", "受音球の半径 [m]", "応答の長さ [s]",
                        "計算方法", "音源数", "音源×受音点の組数", "実行時に選んだコア数",
                        "追跡の実行回数", "バックトレースの実行回数", "虚像経路再利用の組数"):
                if key not in x or x[key] != y.get(key):
                    errors.append((str(rel), key))
            for key in ("追跡", "重複削除", "バックトレース", "インパルス応答", "指標",
                        "音線法後段", "音線法出力", "実測合計"):
                s, t = (float(z[key + " [s]"]) for z in (x, y))
                timing.append((str(rel), key, s, t, s/t if t else ""))
                totals[key, 0] += s
                totals[key, 1] += t
                if key not in stages:
                    stages.append(key)
            continue
        elif rel.suffix == ".npz":
            counts, diff = arrays(a, b)
        elif not filecmp.cmp(a, b, shallow=False):
            diff = ["ファイル内容"]
        detail.append((str(rel), *counts, "差あり" if diff else "一致", " / ".join(diff)))
        if diff:
            errors.append((str(rel), " / ".join(diff)))

    for key in stages:
        s, t = totals[key, 0], totals[key, 1]
        timing.append(("全条件", key, s, t, s/t if t else ""))
        print(key, f"{s:.3f} 秒 → {t:.3f} 秒", f"{s/t:.2f} 倍" if t else "")
    save(output, "結果照合.csv", ["相対パス", "比較元の経路数", "比較先の経路数", "判定", "差のある項目"], detail)
    save(output, "時間比較.csv", ["対象", "工程", "比較元 [s]", "比較先 [s]", "時間比（元／先）"], timing)
    save(output, "相違一覧.csv", ["相対パス", "相違"], errors)
    print(f"結果 {len(detail)} ファイル、相違 {len(errors)} 項目")
    return len(errors)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name, help_text in (("reference", "比較元の結果フォルダ"), ("candidate", "比較先の結果フォルダ"),
                            ("output", "照合結果の出力フォルダ")):
        parser.add_argument(name, type=Path, help=help_text)
    args = parser.parse_args()
    raise SystemExit(int(bool(compare(args.reference, args.candidate, args.output))))
