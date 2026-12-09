# GLLViewer・SoundVision の画面操作（引き継ぎ）

スピーカーの指向性データ（GLL）と SoundVision（SV）のプロジェクトから、geosim の `音源.xlsx` に入れる
**指向性の表**と**位置・向き**を取り出すための、画面を自動で操作する道具と、そのときに分かったことをまとめる。
2026-12-09 に 1 台の PC で作った。別の PC で同じ作業を続けるための引き継ぎ書。

★公開リポジトリなので、**物件名・客先名・機材構成・物件のデータ（書き出した表を含む）はここに入れない**。
データは物件フォルダ（OneDrive）に置き、スクリプトにはフォルダを引数で渡す。

## 1. 別の PC での準備

1. **同じ 2 つのソフトを入れる**
   - EASE GLLViewer（無償版。既定の場所 `C:\Program Files (x86)\AFMG\EASE GLLViewer\EASE GLLViewer.exe`）
   - L-Acoustics Soundvision 2026.4（既定の場所 `C:\Program Files\L-Acoustics\Soundvision 2026.4\Soundvision.exe`）
   - 場所が違うときは環境変数 `GLLVIEWER_EXE`・`SOUNDVISION_EXE` で指定する。
2. **画面操作用の Python 環境を作る**（geosim 本体の `.venv` とは分ける。pywinauto を本体に入れないため）
   ```powershell
   py -3.10 -m venv tools\gll_sv\.venv
   tools\gll_sv\.venv\Scripts\python -m pip install -r tools\gll_sv\requirements.txt
   ```
   図を作る `distance_compare.py` と、指向性 CSV への変換（`geosim/polar_to_directivity.py`）は本体の `.venv` で動く。
3. **物件フォルダの音源データ**を手元に同期しておく。中身の前提：
   - `GLL\*.gll` … 機種ごとの GLL。ファイル名は xglc の `"Used System"` と同じ名前（例 `機種名.gll`）
   - `xglc\*.xglc` … 構成（アレイの台数・連結角）。1 アレイ＝1 ファイル
   - `*.xmlp` … SV のプロジェクト
4. **画面**：作ったときは 1920×1080・表示倍率 100%。SV は座標でクリックするので、倍率や解像度が違うと
   下の座標はそのままでは合わない（`sv.py shot` で撮って読み直す）。

## 2. 道具

| ファイル | 役割 |
|---|---|
| `overlay.py` | 操作の前後に画面上部へ出す帯（3 秒のカウントダウン → 操作中 → 終了）。フォーカスを奪わず、クリックは素通し |
| `w32.py` | GLLViewer の操作の部品（メニュー、ファイル画面、表のコピー）と、帯で囲む `operating()` |
| `gllrun.py` | GLL を開く・構成を開く・バルーン計算（分解能・距離・入力信号・空気吸収）・ポーラー表と感度表を取る |
| `export_all.py` | 全構成を書き出して `指向性.csv` まで作る（中身が同じ xglc は 1 回だけ） |
| `distance_study.py` | 1 構成を距離だけ変えて書き出す（距離の検討用） |
| `distance_compare.py` | 上の結果を重ねた図と数値表（本体の `.venv` で動かす） |
| `sv.py` | SoundVision の操作（前面確認 → 座標クリック → 画面写真） |

例（リポジトリ直下で）：
```powershell
tools\gll_sv\.venv\Scripts\python tools\gll_sv\export_all.py "<音源データのフォルダ>" --distance 30 --input-signal "AES2 Band-Pass (Pink Noise)"
tools\gll_sv\.venv\Scripts\python tools\gll_sv\distance_study.py "<音源データのフォルダ>" "<構成名>"
.venv\Scripts\python tools\gll_sv\distance_compare.py "<音源データのフォルダ>" "<構成名>"
tools\gll_sv\.venv\Scripts\python tools\gll_sv\sv.py open "<プロジェクト.xmlp>"
```
1 構成の書き出しは 2 分半ほど（計算は 7〜11 秒、残りは 8 帯域の表のコピー）。20 構成で 50 分。

## 3. GLLViewer で分かったこと

- **書き出せるのはポーラー（水平・垂直）と感度の表だけ**。3D のバルーン、Balloon Mapping、Horizontal Map は
  「This type of graph cannot be exported」で書き出せない（無償版）。そこで 2 断面から球を補間する
  （`geosim/polar_to_directivity.py`。垂直の全周を使う）。
- 表は **File → Send Table To → Clipboard** で取る。各ポーラーは自分の最大を 0 dB にした値なので、0°（正面）で 0 dB に揃え直す。
  角度は 5° ごと 0〜355°。垂直は 90°＝上、270°＝下。
- 近道キー：Ctrl+Shift+P＝Polars、Ctrl+Shift+S＝Sensitivity、Ctrl+Shift+H＝Horizontal Map、F5＝Balloon 計算。
- **操作の作り**（pywinauto）：
  - WinForms の MenuStrip は UIA で項目を探して `click_input()`。UIA の Invoke はモーダル画面で固まる。win32 の `menu_select` は効かない。
  - 子メニュー（Send Table To の先など）は部品として見えないので、キー（↓・→・Enter）でたどる。
  - ファイル画面（#32770）は win32 の Edit（`control_id=1148`, `class_name="Edit"`）にパスを入れて Enter。
  - 全部品の一覧取得（`descendants()` を UIA で）は固まることがある。トップレベルの窓だけを見る。
- **計算設定の画面（Calculate → Balloon の Calculation Parameters）**
  - Resolution：Low (10°)／Intermediate (5°)／High。5° を使う（geosim の指向性の格子も 5°）
  - Distance [m]：入力できる選択欄。既定 100
  - Air Properties：Enable Air Attenuation は**外す**（空気吸収は geosim が距離に応じて掛ける。二重にしない）
  - Input Signal：AES2 Broadband／**AES2 Band-Pass**／IEC 60268-1／EIA-426B／IEC 60268-16／Custom
- 構成ファイルの最上位の `"Angle"` を変えてもポーラーの表は変わらなかった（向きは geosim 側の `音源.xlsx` で与える）。

### 設定の決め方（2026-12-09 の検討）

- 説明を受けた内容（代理店の担当者。操作説明の録画より）：距離は**音源長の 2〜3 倍**（例として 10 m・15 m）。10・15・20 m などを試し、
  形が安定するところを選ぶとよい。空気吸収は切る。「100 m にするとまん丸になる」。
- **入力信号は帯域ごとのポーラーに効かない**：AES2 Band-Pass と既定とで、100 m の表が 1 行も違わなかった。揃えるなら AES2 Band-Pass。
- **距離**：メインのラインアレイを 10・15・20・30・50・100 m で比べた（`distance_study.py`）。
  垂直の形は距離とともに少しずつ変わり、はっきり落ち着く距離はなかった。100 m との差（垂直・前方 ±60° の平均）は
  10 m で 2.6〜4.4 dB、30 m で 0.9〜2.3 dB、50 m で 0.4〜1.6 dB。近いほど下向きに広がる。
  - 理由：GLL の基準点（指向性の中心）は**最上段の箱とバンパーの間**。近い距離では下の段の箱との視差が出る。
  - geosim は基準点から 1/r² で減らすので、**計算した距離の客席がいちばん合う**。客席の代表的な距離で決める。
  - **未決**：全構成を 30 m（メイン客席の中ほど）で書き出し直すか、100 m のままにするか。
    構成ごとに投射距離が違う（フロントフィルなどは近い）ので、SV の位置が分かったら構成ごとに見直すのが本来の形。

## 4. SoundVision で分かったこと

- JUCE で作られていて、**部品を名前で指定できない**。座標でクリックし、画面写真で確かめながら進める。
  `sv.py` は毎回、前面が SV（本体か SV の画面）であることを確かめ、違えば押さずに止める。
- `Soundvision.exe <プロジェクト.xmlp>` でプロジェクトを開ける（40 秒ほど）。**xmlp は暗号化されていて中身を直接読めない**。
- 1920×1080・最大化で見たツールバーの位置（画面の実ピクセル）：

  | x, y | 中身 |
  |---|---|
  | 44, 37 | 開く（ファイル画面が出る。Esc で閉じる） |
  | 66, 37 | 開くの ▼ ＝最近開いたファイル |
  | 85, 37 / 103, 37 | 保存 / 保存の ▼（**押さない**。▼ の中身は未確認） |
  | 527, 37 | レイアウトの切り替え。押すと右下に **LOUDSPEAKER DATA**（音源の一覧）が出る |
  | 630, 37 / 648, 37 | About Soundvision / Data collection（どちらも Esc で閉じる） |

- **LOUDSPEAKER DATA**：Sources の木（グループ）を開いて音源を選ぶと、Position 欄に dX・dY・dZ [m]、dSite・dAzimuth [°]、
  Global settings に Gain・Delay が出る。説明では、レイアウトを「System + Menu」にするとこの欄が出る。座標の原点は**会場の中心**。
- **これからやること**：全台の位置・向き（・利得・遅延）を取り出して `音源.xlsx` と DXF の src 点に入れる。
  1 台ずつ選んで読む方法のほか、EASE 用の書き出しや帳票（Report）でまとめて取れないかを確かめる（未確認）。
  ラインアレイの位置は**最上段の箱とバンパーの間**（GLL の基準点と同じ）。

## 5. 注意

- **ほかのセッション（別の Claude など）が同じ画面を操作しているときは操作しない**。互いのクリックがぶつかる
  （SV の画面を閉じた直後に別アプリが前面に来て、そこを誤って押したことがある）。
- 操作の前に必ず帯を出す（`w32.operating()`）。利用者が帯を見て手を離す・止める合図にする。
- **SV のプロジェクトは保存しない**。GLLViewer の構成ファイルも書き換えない（Angle を試すときは写しを作る）。
- テストの待ち合わせなどで、出力ファイルを sleep のループで見張る作りにしない（前に 42 分残ったことがある）。
- 書き出したデータ・画面写真（`_shots/`）は Git に入れない。

## 6. geosim 側のつながり

- `export_all.py` が作る `指向性.csv` を、`音源.xlsx` の「指向性ファイル」列から参照する（絶対パス可）。
- 向きは `音源.xlsx` の方位角・仰角（+X 正面・+Z 上）。GLL の基準軸＝最上段の箱の向き。
- 音線の出発時のエネルギーが GLL のポーラーと断面上で一致すること（差の中央値 0.03 dB 以下）を、箱のモデルで確かめた。
