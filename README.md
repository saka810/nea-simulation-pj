# NEA GeoSim（ネアシム）

日本環境アメニティ株式会社（NEA）が開発する幾何音響シミュレーションソフト。
正式名は **NEA GeoSim**、愛称は **ネアシム**。開発協力：関西大学 豊田政弘先生。
幾何音響シミュレーション（音線法 ＋ 虚音源バックトレース）の **Fortran → Python 移植**。

- **使い方（操作手順書）** … [docs/使い方マニュアル.md](docs/使い方マニュアル.md)（PDF 版 `docs/pdf/使い方マニュアル.pdf`）
- 各モジュールの役割・Fortran との対応・実装状況 … [PROGRAM_STRUCTURE.md](PROGRAM_STRUCTURE.md)
- 作業一覧 … [TODO.md](TODO.md)
- 数式とフローの解説 … [docs/技術説明書.md](docs/技術説明書.md)
- **要判断**：鏡像の式の `abs()` 問題 … [docs/議論_鏡像の式のabs問題.md](docs/議論_鏡像の式のabs問題.md)
- 出力・可視化の方針 … [docs/出力・可視化方針.md](docs/出力・可視化方針.md)
- CAD 側の作図ルール … [docs/DXFデータの作り方.md](docs/DXFデータの作り方.md)

## フォルダ構成

    geosim/                 Python 移植版のパッケージ（本体。45 ファイル）
    tests/test_geosim.py    数値検証。pytest 不要、素の Python で走る
    docs/                   数式・フロー・CAD の作図ルールの解説（PDF 版は docs/pdf/）
    data/                   吸音率テーブルのサンプル
    Claude履歴/             セッション履歴（端末をまたいで作業を引き継ぐため）
    参考文献/               論文・書籍（PDF 本体はローカルのみ）
    fortran/                移植元の Fortran 3 ファイル（**Git 管理外**）

`geosim/` の中身は**パイプラインの順**に読むのが早い。

| 段階 | モジュール | 元コード |
|---|---|---|
| 土台 | `mesh.py`（面 1 枚）/ `mesh_method.py`（交差判定）/ `sound_ray.py`（音線）/ `receiver_sphere.py`（受音判定） | `backtrace.f90` 各所 |
| ① DXF 読込 | `read_dxffile.py` | 132〜283 行 |
| ②③ 音線生成・追跡 | `loop_reflectionmesh.py`（＋`ray_recorder.py` が可視化用の軌跡を別チャンネルで記録） | 318〜326 / 524〜717 行 |
| ④ 重複経路の削除 | `loop_deleteredundancy.py` | 721〜841 行 |
| ⑤ バックトレース | `loop_noredundancy.py` | 876〜1134 行 |
| ⑥ インパルス応答 | `impulse.py` | `make_ipls_freq_monaural_fortran.f90` |
| ⑦ 残響時間・音響指標 | `reverberation.py` | `ipls2rt_fortran.f90` |
| ⑦ 音圧レベル・STI | `sound_level.py`（$L_p$ と STI。パルス列から直接出す） | — |
| 材料・大気 | `absorption.py`（吸音率の種類の変換）/ `condition_table.py`（**条件表 xlsx**。レイヤー → 材料番号）/ `atmosphere.py`（音速・空気吸収） | — |
| 通し実行 | `procedure.py`（1 点ぶん）/ `run_project.py`（プロジェクト単位・複数受音点・条件の一括） | — |
| 再計算を速く | `path_cache.py`（**経路の幾何を保存して使い回す**。吸音だけ変えた再計算） | — |
| 出力 | `plots.py`（図）/ `table.py`（表の並べ方の共通ルール）/ `project.py`（保存・読込）/ `summary.py`（全測定点のまとめ表）/ `workbook.py`（**結果一式の Excel**） | — |
| 絞り込み | `ray_filter.py`（注目したい音線を残す。近く・方向・1 本） | — |
| 画面 | `app.py`（入口）/ `setup_window.py`（条件入力）/ `progress_window.py`（進捗）/ `face_editor.py`（面の確認：法線・吸音材）/ `view_rays.py`（音線・音粒子）/ `view_images.py`（**虚音源**）/ `view_directions.py`（音線の飛び方）/ `view_model_gui.py`・`view_model.py`（モデルビューア） | — |

各モジュールの詳細は [PROGRAM_STRUCTURE.md](PROGRAM_STRUCTURE.md)。

## 資料を PDF で読む

`docs/` の Markdown は **PDF 版が `docs/pdf/` に入っている**（そのまま開ける）。
書き直したら作り直す：

```
.venv\Scripts\python docs\build_pdf.py            # docs/*.md を全部
.venv\Scripts\python docs\build_pdf.py 技術説明書.md   # 1 つだけ
```

**追加のライブラリは要らない。**数式は matplotlib の mathtext で画像に焼き、
PDF 化は Edge か Chrome のヘッドレス印刷（`--print-to-pdf`）を使う。
mermaid の図はブラウザだけでは描けないので、PDF では元のテキストが枠付きで出る
（図として見たいときは GitHub 上の Markdown を見る）。

## 環境構築

**Python 3.10.11**（チーム方針。[.python-version](.python-version) を参照）。

端末によっては `python` が 3.10 以外を指すので、**インタプリタを明示して** venv を作る。

```powershell
# Windows PowerShell
py -3.10 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -r requirements.txt
```

```bash
# Git Bash など
py -3.10 -m venv .venv
source .venv/Scripts/activate
python -m pip install --upgrade pip
pip install -r requirements.txt
```

確認:

```powershell
python --version            # -> Python 3.10.11
python -c "import numpy, scipy, matplotlib, pyvista, openpyxl; print('ok')"
```

端末間で完全に同じ組み合わせにしたい場合は `requirements-lock.txt` を使う
（間接依存まで固定した、動作確認済みの一式）。

`.venv/` は Git 管理外。端末ごとに作り直す。

### 依存ライブラリ

| ライブラリ | 用途 |
|---|---|
| numpy | 幾何計算・配列演算（パッケージ全体の土台） |
| scipy | 帯域フィルタ・信号処理（E-6） |
| matplotlib | 2D グラフ（インパルス応答・音響指標・モード分布） |
| pyvista（+ vtk） | 3D 表示（`geosim/view_model_gui.py`） |
| openpyxl | Excel の読み書き（条件表 `condition_table.py` / 結果一式 `workbook.py`） |
| imageio / imageio-ffmpeg | 音粒子の動画を **MP4** で書き出す（`view_rays.py`）。★2026-08-24 追加。無くても止まらない（GIF に落ちる） |

## 実行

`geosim/` は `from mesh import Mesh` のような**ベア名インポート**なので、
`geosim` を作業ディレクトリにして直接実行する（C-2 で見直し予定）。

### ダブルクリックで開く（いちばん簡単）

リポジトリ直下の **`シミュレーション起動.bat`** をダブルクリックする。
`.venv` の Python で `geosim/app.py` を開くところまでやってくれるので、
PowerShell を開く必要はない。

- **プロジェクトフォルダをこの .bat の上にドラッグ＆ドロップ**すると、
  そのプロジェクトを開いた状態で始まる（`python app.py "<フォルダ>"` と同じ）
- **黒い画面（実行ログ）は閉じないこと**。計算の進み具合と警告がここに出る
- ★**直下に置いたまま使う**（自分の場所を基準に `.venv` と `geosim` を探すので、
  デスクトップなどへコピーすると動かない。ショートカットを作るのは可）
- `.venv` が無ければ作り方を表示して止まる（端末ごとに作り直すもの）

### GUI から使う（おすすめ）

```powershell
cd geosim
python app.py                            条件入力から始める
python app.py "C:\...\プロジェクト"        そのプロジェクトを開いて始める
python app.py "C:\...\プロジェクト" --run  入力ウィンドウを出さずにすぐ計算
```

流れは **条件入力 → 面の確認 → 計算 → 可視化**。

1. **条件入力**（`setup_window.py`）… モデル DXF・吸音率 CSV・保存先フォルダ・
   音線数・受音球の半径・温度湿度などを入力する。
   既存フォルダを選べば前回の条件を読み込む
2. **面の確認**（`face_editor.py`、「面を確認…（法線・吸音材）」ボタン）…
   **法線**は 緑=内向き（OK）／赤=外向き（要反転）／灰=判定できない で色分け。
   **吸音材**は `m` で切り替えて材料ごとの色で表示する。
   `r` で枠選択して面を選び（**同一平面の三角形はまとめて 1 枚として選ばれる**）、
   `i` で法線を反転、左パネルの材料をクリックで吸音材を貼る。`s` で保存。
   レイヤで吸音材を分けられないモデル（1 つの 3DSOLID で出来ているなど）は、
   ここで面ごとに貼る
3. **計算**（「計算する ▶」）… 結果 CSV と図 PNG がプロジェクトフォルダに保存される
4. **可視化**（`view_rays.py`）… 音線と音粒子を `Tab` で切り替えて見る
5. **可聴化**（「可聴化…」または `python geosim/auralize.py <フォルダ>`）…
   インパルス応答をドライソース（`ドライソース/` の wav。★Git には入っていないので、
   端末ごとに `ドライソース/README.md` の手順で OneDrive からコピーする。★**自分の音源はこのフォルダに置くか
   画面へ落とせば一覧に並ぶ**）かマイク入力に畳み込んで聴く。
   ブラウザの窓で開き、**再生を止めずに**条件・受音点・響きの ON/OFF を切り替えられる。
   波形をドラッグで範囲選択 → ループ、クリックでその位置から再生。
   条件どうしの**音量の比は保つ**（吸音を増やすと静かになるのがそのまま聞こえる）

プロジェクトフォルダの中身:

```
project.json          条件（次に開いたときそのまま復元される）
normals.json          法線の反転指定
materials.json        面ごとの吸音材の割り当て（レイヤで分けられないモデル用）
条件表.xlsx           レイヤー名 → 材料番号（★CAD を触らずに材料を変える入力）
                      シート「吸音率」＝材料一覧／その他のシート＝条件 1 つ
逆二乗.csv/png        ★別ルート：`python geosim/inverse_square.py <フォルダ>`
                      測線（rec1/rec2/…）ごとに理想の 1/r² からのずれを出す
                      （半無響室・無響室の確認用。ふだんの出力には入れない）
視点.json             画角（見る向き）★条件を変えても同じ向きで見比べるため
                      画面左の「画角を保存」「画角を読込」で出し入れする
                      名前を付けて何本でも入る（保存・読込とも名前を聞く窓が出る）
結果/                 ← 受音点に依らないものは直下
  研修室_条件A_結果一式.xlsx          ★体裁用（全部入り・グラフ付き）
  研修室_条件A_まとめ_残響時間.csv    全受音点 ＋ 平均 ＋ 理論値
  研修室_条件A_まとめ_明瞭度.csv      全受音点 ＋ 平均
  研修室_条件A_まとめ_音圧レベル.csv  帯域別 Lp と自由音場（逆二乗）との差
  研修室_条件A_まとめ_STI.csv         STI と帯域別 MTI
  研修室_条件A_吸音率と理論値.csv     材料別の吸音率 → 平均吸音率 → 残響時間理論値
  研修室_条件A_raylog.npz             可視化用の音線軌跡
  rec1/ rec2/ …       受音点ごとに pulses / ir / rt / decay / clarity / spl / sti の CSV
図/
  rec1/ rec2/ …       受音点ごとの PNG
  画面/               画面から手で撮った画像・動画（計算し直しても消えない）
```

**CSV と Excel は役割が違う。** CSV はプログラムが読む（描き直し・まとめ表・他ソフト）、
Excel は人が読む（報告書・打ち合わせ）。Excel はまとめ表の CSV を並べ直したもので、
グラフが付いている。会社の雛形に流し込むこともできる:

```powershell
.\.venv\Scripts\python geosim\workbook.py "<プロジェクト>" --template 雛形.xlsx
```

**吸音材を変えるときは CAD を触らない。** 条件入力の**「条件表を作成」**を押すと、
DXF のレイヤを並べた `条件表.xlsx` ができる。

```
シート「吸音率」   番号・材料名・吸音率・種類（★PJ 固有の吸音データをここに置ける）
                   1000 材料ぶんの枠。種類はドロップダウンで選ぶ
シート「現状」     番号 / 区分 / レイヤー名 / 材料番号 / 安全率 / 材料名（参考）
                   / 面数 / 面積_m2      30 レイヤぶんの枠
```

**書き換えるのは「材料番号」と「安全率」の列だけ**（材料名は VLOOKUP で自動表示。
名前を打つと全角・半角のミスタイプが起きるため）。**条件シートに吸音率は載せない**
（ミスリードを避けるため。吸音率は「吸音率」シートにだけ置く）。

**安全率**は「吸音率を見過ぎないように間引く」ための係数（例 0.8）。
未入力なら掛けない。カタログ値に掛けてから垂直入射へ変換する。

表示は**吸音率・安全率が小数 2 桁、面積が小数 1 桁**。作った表の体裁
（列幅・書式・足した列）は**計算しても壊れない**（その場で直すだけ）。

**複数条件は一括で回せる。** シートを複製して名前を変え（シート名が条件名）、
条件入力の「全条件を一括 ▶▶」を押す（CLI なら
`python geosim\run_project.py "<プロジェクト>" --conditions`）。

- **結果ファイル名は「DXF のファイル名 ＋ 条件表のシート名」**になるので混ざらない
- **2 件目以降は速い。**経路（反射面の並びと入射角）は吸音に依らないので、
  1 件目で保存した `結果/recN/<室>_経路.npz` を使い回してエネルギーだけ計算し直す
- 最後に**条件を横に並べた比較表**（`<室>_まとめ_条件比較.csv`）と、
  Excel の「条件比較」シートができる

**ファイル名の頭には「対象室＋条件名」（プロジェクト名）が付く。**
報告書やメールでフォルダの外へ出したときに、どの室・どの条件のものか
分かるようにするため。図（PNG）にも同じ頭が付く。

**インパルス応答の図は最大値で正規化してある。** 絶対振幅の校正が未了なので、
そのままの値には意味が無いため（TODO E-11）。

### コマンドラインから使う

```powershell
cd geosim

# プロジェクトの条件で計算する（GUI を使わずに回す）
python run_project.py "C:\...\プロジェクト"

# 面の確認だけ開く（法線・吸音材）
python face_editor.py "C:\...\プロジェクト"

# モデルの幾何だけを確認する（容積・総表面積・レイヤ別面積。音源や受音点は不要）
python read_dxffile.py ..\test.dxf

# モデルビューア（ネイティブウィンドウ / PyVista）
python view_model_gui.py ..\test.dxf --absorption ..\absorption.csv

# モデルビューア（HTML + WebGL を書き出してブラウザで開く。依存ライブラリ不要）
python view_model.py ..\test.dxf --absorption ..\absorption.csv

# 虚音源（虚音源と受音点を結ぶ線。反射回数の開始・終了で絞る。計算はやり直さない）
.\.venv\Scripts\python geosim\view_images.py <プロジェクトフォルダ>
.\.venv\Scripts\python geosim\view_images.py <フォルダ> --start 2 --end 2   # 2 回目反射のみ
# 資料用に図だけ書き出す（--receiver は 1 始まり、--fit は all / room）
.\.venv\Scripts\python geosim\view_images.py <フォルダ> --start 1 --end 1 --fit room --screenshot 1次反射.png

# 音線と音粒子（既定は両方。Tab で切り替え。閉じずに見比べられる）
python view_rays.py ..\test.dxf ..\結果\test_raylog.npz --received-only --max-reflection 3 --color time

# 片方だけにする
python view_rays.py ..\test.dxf ..\結果\test_raylog.npz --mode particles
python view_rays.py ..\test.dxf ..\結果\test_raylog.npz --mode particles --movie 広がり.gif

# 壁の透過をレイヤごとに指定（実行中は左の縦スライダと Tab / m でも変えられる）
python view_rays.py ..\test.dxf ..\結果\test_raylog.npz --layer-opacity "1=0.6,2=0.05"

# シミュレーション本体（DXF → パルス列 → インパルス応答 → 残響時間）
python procedure.py ..\test.dxf --absorption ..\absorption.csv --absorption-kind normal ^
       --out ..\結果 --rays 20000 --nref 8 --bands 8 --temperature 20 --humidity 40
```

主なオプション

| オプション | 意味 |
|---|---|
| `--absorption-kind normal\|random` | 吸音率が**垂直入射**か**残響室法**か。★取り違え注意 |
| `--assignment 条件A.json` | レイヤ→材料の対応。**CAD を編集せずに材料を差し替える** |
| `--bands 8\|6` | 周波数バンド数（8 = 63〜8kHz / 6 = 125〜4kHz） |
| `--temperature` / `--humidity` / `--pressure` | 大気条件。**音速と空気吸収が連動する** |
| `--nref` | 最大反射回数。残響時間を出すには 35 dB 減衰するまで必要 |
| `--orient-normals auto` | **閉じていれば内向きに揃え、開いた形状なら CAD のまま**（おすすめ） |
| `--orient-normals inward` | 法線を面ごとに室内側へ揃える。CAD で法線を意識せずに描いたモデル用 |
| `--two-sided` | 面の裏からの入射も当てる。`inward` が使えない場合の代替 |
| `--radius` | 受音球の半径 [m]。**経路を見つけるための網**で、小さすぎると残響時間が短く出る（下記） |
| `--volume` | 統計残響式に使う室容積 [m³]。閉じていないモデルで統計式と比べたいとき |

**受音球の半径について**（2026-08-14 に実データで判明）

受音球はエネルギーを集める器ではなく**経路を見つけるための網**（エネルギーはバックトレースが
厳密に出し、成り立たない経路は却下する）。ある経路が見つかる確率はおよそ `N·r²/(4d²)`
（N=音線数, r=半径, d=経路長）で、`d = ct` だから**遅い時刻ほど取りこぼす**。
その結果、後期のエネルギーが不足して**残響時間が短く出る**。

目安は `t_max = r√N / (2c) > 求めたい減衰時間`。372 m³ の室・音線 20 万本では
既定の 0.15 m だと 0.098 秒ぶんしか拾えず、T30 が 3〜4 割短く出た。
**半径を変えて値が動かないことを確認してから数値を使うこと**（この例では r ≥ 1.0 m で収束）。

`--out` に以下が書き出される。

| ファイル | 内容 |
|---|---|
| `*_raylog.npz` | 可視化用の音線軌跡 |
| `*_pulses.csv` | パルス列（反射回数・到来時刻・到来方向・バンド別エネルギー） |
| `*_ir.csv` | インパルス応答 |
| `*_rt.csv` | 残響指標 **EDT / T20 / T30**（オクターブバンド別）と曲率 |
| `*_吸音率と理論値.csv` | 材料別の吸音率 → **平均吸音率** → **残響時間理論値**（Sabine / Eyring / Eyring-Knudsen）。閉じた室のみ |
| `*_decay.csv` | 減衰曲線 |
| `*_spl.csv` | **帯域別の音圧レベル**（合計・A 特性・直接音・反射音）。PWL 未入力なら相対値 |
| `*_sti.csv` | **STI**（音声伝送指数・IEC 60268-16）と帯域別 MTI・変調伝達関数 |

（`app.py` / `run_project.py` から回した場合は、プロジェクトフォルダの
`結果/recN/` に受音点ごとの CSV、`結果/` 直下に受音点に依らないものが入り、
あわせて `図/recN/` に PNG が出る。名前の頭にはプロジェクト名が付く）

### 音線追跡の高速化（Numba。既定）

通常の受音点が複数ある計算では、追跡を Numba 版（`geosim/numba_trace.py`）で行う。
`pip install -r requirements.txt` で入る `numba` があれば自動で使い、追加の操作は要らない。
結果は従来の追跡とビット単位で同じ（`tests\test_geosim.py` の試験 [96]）。
初回だけ変換に数秒かかり、2 回目以降は保存した変換結果（`geosim/__pycache__`）を使う。
Numba が無い環境では、その旨を表示して従来の追跡で計算する（結果は同じで、時間がかかる）。
PyInstaller の EXE（onedir）でも追加の指定なしで動く。確かめ方は `tools/numba_exe_check.py` の冒頭を参照
（EXE は llvmlite のぶん約 115 MB 大きくなり、変換結果は `%LOCALAPPDATA%\numba\Cache\` に保存される）。
単一受音点、受音点格子、開口、反射上限・音線数を決める試し追跡、音線エコーグラムは従来どおり。

従来の追跡に戻して比べたいときは、環境変数 `GEOSIM_NUMBA_TRACE` を `0` にする。
どちらで追跡したかは計算情報 CSV の「本追跡の実装」に残る。

```powershell
$env:GEOSIM_NUMBA_TRACE = '0'
try {
    .venv\Scripts\python.exe geosim\run_project.py "C:\...\プロジェクト" --no-figures
} finally {
    Remove-Item Env:GEOSIM_NUMBA_TRACE
}
```

### C++ で複数受音点の共有追跡を行う（任意）

既定は上の Numba 版。C++ 版は `GEOSIM_CPP_TRACE=1` を明示したときだけ使う。C++ 版は、通常の受音点が複数あり、保存経路を使わずに追跡する場合に選べる。
単一受音点、受音点格子、開口、散乱を含む別計算の音線エコーグラムは従来どおり。
Windows では 64 ビット版の g++（C++17）を用意し、リポジトリ直下で実行する。

```powershell
.venv\Scripts\python.exe tools\build_cpp_trace.py
.venv\Scripts\python.exe tests\test_cpp_trace.py
$env:GEOSIM_CPP_TRACE = '1'
try {
    .venv\Scripts\python.exe geosim\run_project.py "C:\...\プロジェクト" --no-figures
} finally {
    Remove-Item Env:GEOSIM_CPP_TRACE
}
```

ビルド先は `build/geosim_trace.dll`。ソースを更新したら実行中のアプリを閉じて再ビルドする。
PyInstaller で追跡機能を同梱するときは、対象の spec の `Analysis` に
`binaries=[(str(ROOT / "build" / "geosim_trace.dll"), ".")]` を指定する。
DLL は配布先でのコンパイル不要。吸音楔計算の EXE には使わない。
経路の照合と再利用は両実装で共通。計算情報 CSV の「本追跡の実装」と「追跡の実行回数」を確認する。
比較では同じ入力を別の空のプロジェクトフォルダに複製して、それぞれ初回から実行する。
結果フォルダを共用すると出力が上書きされる。

```powershell
.venv\Scripts\python.exe tools\compare_trace.py "C:\...\Python版\結果" "C:\...\C++版\結果" "C:\...\照合"
```

照合対象は npz の配列、CSV・WAV の内容、計算情報の主要条件と工程別時間。
時間差は許容し、経路や結果の相違があれば終了コード 1 と相違一覧を返す。Excel は対象外。

## 検証

```powershell
.\.venv\Scripts\python tests\test_geosim.py
```

**881 項目**（2026-09-09 時点）。解析的に答えが分かる問題（直方体の虚音源距離、
減衰率が既知の応答など）で数式レベルの正しさを確かめる。
**数式に関わるコードを変更したら必ず走らせること。**

高速化した処理は**必ず参照実装との一致を見る**方針にしてある。参照実装は消さないこと。

| 高速化したもの | 参照実装 | 何で一致を見るか |
|---|---|---|
| 交差判定（配列演算・同一平面パッチ） | `mesh_method.collision_distance` ほか | 距離・交点がビット単位で一致 |
| バックトレース（経路の束） | `loop_noredundancy.backtrace_path` | 到来時刻・エネルギー |
| インパルス応答の合成（時間領域 → FFT） | `impulse.transfer_function`（**査読論文 式(2)**） | 干渉の谷の位置・振幅・位相（11.3 kHz まで 0.00001 dB / 0.00002°） |
| 経路の使い回し | 経路を保存せず計算し直した場合 | エネルギー（1e-15） |

## 動作確認用の DXF

| ファイル | 内容 |
|---|---|
| `test.dxf` | 2×3×1 m の直方体（mm 単位、音源・受音点入り、法線内向き） |
| `test2.dxf` | 閉じたポリラインで描いた平面 9 角形 ＋ 立ち上げた壁の 2 面（開いた形状） |
| `docs/例題/五角形の部屋.dxf` | **使い方マニュアルの例題**。五角形平面 3×4 m ×天井高 2.7 m（26.73 m³）。レイヤ 4 種・音源 1 点・受音点 3 点 |

## Git 管理外のもの

`fortran/`（移植元）、`absorption.csv`、`参考文献/**/*.pdf`、`.venv/`、`*_view.html`。
このリポジトリは public のため、著作物と大きな生成物は置いていない。
