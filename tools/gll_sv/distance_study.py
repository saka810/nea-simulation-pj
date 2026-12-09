"""1 構成を、計算距離だけ変えて何通りか書き出す（距離の決め方を検討するため）。

使い方:
    tools\\gll_sv\\.venv\\Scripts\\python tools\\gll_sv\\distance_study.py <音源データのフォルダ> <構成名>
        [--distances 10 15 20 30 50 100] [--input-signal "AES2 Band-Pass (Pink Noise)"]
出力: <音源データ>\\GLL書き出し_距離比較\\<構成名>\\<距離>m\\（export_all.py と同じ CSV 一式。指向性.csv は作らない）
比べる図は distance_compare.py（geosim 本体の .venv で動かす）。
"""
import argparse
import json
import re
import traceback

import export_all
import gllrun as g
import w32


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("data", type=__import__("pathlib").Path)
    p.add_argument("config", help="xglc のファイル名（拡張子なし）")
    p.add_argument("--distances", type=float, nargs="+", default=[10, 15, 20, 30, 50, 100])
    p.add_argument("--input-signal", choices=g.INPUT_SIGNALS, default="AES2 Band-Pass (Pink Noise)")
    a = p.parse_args()
    xglc = a.data / "xglc" / f"{a.config}.xglc"
    system = re.search(r'"Used System", "([^"]+)"', xglc.read_text(encoding="latin-1")).group(1)
    out = a.data / "GLL書き出し_距離比較" / a.config
    out.mkdir(parents=True, exist_ok=True)
    log = []
    with w32.operating(f"GLLViewer：{a.config} を開きます"):
        g.close_calculation_dialog(); g.dismiss_messages()
        g.open_gll(a.data / "GLL" / f"{system}.gll")
        g.open_configuration(xglc)
    for n, d in enumerate(a.distances, 1):
        label = f"{d:g}m"
        try:
            with w32.operating(f"GLLViewer：{a.config} を距離 {d:g} m で計算・書き出し中（{n}/{len(a.distances)}）"):
                g.close_calculation_dialog(); g.dismiss_messages()
                shown, sec = g.calculate(d, a.input_signal)
                tables = g.polar_tables()
                sens = g.sensitivity_table()
            (out / label).mkdir(exist_ok=True)
            export_all.write_tables(out / label, tables, sens)
            log.append({"距離": d, "画面の距離欄": shown, "計算秒": sec, "結果": "OK"})
        except Exception as e:
            traceback.print_exc(); g.dismiss_messages()
            log.append({"距離": d, "結果": f"失敗: {e}"})
        print(log[-1], flush=True)
        (out / "書き出しログ.json").write_text(json.dumps(log, ensure_ascii=False, indent=1), encoding="utf-8")


if __name__ == "__main__":
    main()
