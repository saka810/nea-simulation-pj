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
| `sv.py` | SoundVision の操作（前面確認 → 座標クリック → 画面写真）。`front` で前に出して撮る |
| `sv_report.py` | SV の帳票（REPORT の PDF を文字にしたもの）から全音源の位置・向き・利得・遅延の表を作る |
| `sv_rooms_walk.py` | SV の 3D ROOM DATA の木を 1 行ずつたどり、客席の面の座標表を撮る |
| `sv_rooms_read.py`・`sv_ocr.ps1` | 撮った表を読む（数字は Windows 標準の OCR、マイナスは画素で判定） |
| `throw_distance.py` | 音源と客席から構成ごとの代表の投射距離と最適距離を出す（本体の `.venv`） |
| `fill_source_xlsx.py` | `音源.xlsx` に SV の向き・利得・遅延・位置を入れ、指向性ファイルを向け直す（本体の `.venv`） |

例（リポジトリ直下で）：
```powershell
tools\gll_sv\.venv\Scripts\python tools\gll_sv\export_all.py "<音源データのフォルダ>" --distance 30 --input-signal "AES2 Band-Pass (Pink Noise)"
tools\gll_sv\.venv\Scripts\python tools\gll_sv\export_all.py "<音源データのフォルダ>" --out "<…\GLL書き出し_最適距離>" --distance-csv "<構成ごとの投射距離.csv>" --input-signal "AES2 Band-Pass (Pink Noise)"
tools\gll_sv\.venv\Scripts\python tools\gll_sv\distance_study.py "<音源データのフォルダ>" "<構成名>"
.venv\Scripts\python tools\gll_sv\distance_compare.py "<音源データのフォルダ>" "<構成名>"
tools\gll_sv\.venv\Scripts\python tools\gll_sv\sv.py open "<プロジェクト.xmlp>"
```
1 構成の書き出しは約 3 分 50 秒（起動し直し・計算・8 帯域の表のコピー）。20 構成で 1 時間 15 分。
- ★**構成ごとに GLLViewer を起動し直す**（`gllrun.restart_with`）。32 ビットなので長く使うと OutOfMemoryException で止まり、後ろが連鎖して全滅した。
- 表が空（0 行）で返ることがたまにある（40 件中 6 件。帯域はばらばら）ので、その構成は自動で 1 回やり直す。
- `--only` で一部だけやり直すと、`書き出しログ.json` は前回のログに差し替えで書き足す（上書きしない）。
- 書き出しの間は SV を最小化しておく。前に出ていた SV の小窓にクリックが当たり、SV のサインインと Windows ファイアウォールの許可確認が出たことがある（確認は押さずに利用者へ）。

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
  - **決め方（2026-12-09 夜）**：SV の音源と客席の面から構成ごとに投射距離を出し（`throw_distance.py`）、
    **最適距離版**と **30 m 一律版**の 2 通りを書き出した（`GLL書き出し_最適距離`・`GLL書き出し_30m`）。
    - 代表の投射距離＝客席を 0.5 m 間隔の点に分け、各点へ届くエネルギー（GLL の指向性 2 kHz ÷ 距離²）で重み付けした距離の中央値
      （届くエネルギーの半分がこれより近くに落ちる距離）。指向性だけで重み付けすると、遠くの広いスタンドに引っぱられて
      近くを受け持つフィルの距離が長く出すぎた（フロントフィルが 43 m になった）。
    - 最適距離＝max(代表の投射距離, 音源長の 2.5 倍)。同じ中身の構成（複数台）は各台の中央値。
    - 構成ごとの値は物件フォルダの `SV確認\構成ごとの投射距離.csv`（公開リポジトリには書かない）。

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
  ★この dX… は**動かす量**の入力欄で、いつも 0（絶対位置ではない）。
- **全音源の位置・向きは帳票で取る**：ツールバーの帳票ボタン（1024×768 で 458, 37）→ REPORT 画面の Save → PDF。
  音源ごとに Position (X; Y; Z)、Site、Azimuth、Top site／Bottom site、箱ごとの角度、Gain・Delay（グループの Gain も）が載る。
  `pdftotext -layout` で文字にして `sv_report.py` で表にする。
  - ★保存先のパスに**日本語があると PDF 作成エラー**になる。英字だけのフォルダに保存してから物件フォルダへ移す。
  - ★仰角は **Top site**（最上段の箱の角度）を使う。全体の `Site` は吊り具の角度で、小型機（A10・A15）では違った（15° と 0° など）。
  - 方位角は −90°＝−X、0°＝+Y（上から見て時計回りが負）。geosim の方位角（+X から反時計回り）は `90 − SV の方位角`。
- **客席の形は 3D ROOM DATA から読む**：部屋データの保存（.xmls）も暗号化されていて読めない。面を選ぶと右に頂点の
  Name/X/Y/Z(auto) の表と「Audience listening level」（聴取高さ。既定 1.2 m）が出るので、これを 1 面ずつ撮って読む。
  - 1024×768 では表の Y・Z が切れるので、欄の □ で浮いた小窓にし、題名を上へ引いて下の縁を引き伸ばす。
  - 木は ↓ で次の面、グループは → で開く。`Home` で先頭へ。面のセルをクリックして Ctrl+A すると**セルの編集**に入るので Esc で抜ける（値を変えない）。
  - 「Audience Stage」などは同じ形の写し（配置違い）。`sv_rooms_read.py` が同じ形の面を 1 つにまとめる。
- **ラインアレイの位置**：帳票の Position は最上段の箱の上端付近（GLL の基準点＝最上段の箱とバンパーの間とほぼ同じ）。
- **リモートで入っているとき**：切断すると画面が描かれず操作できない。`tscon <セッション番号> /dest:console`（管理者）で
  本体の画面へ戻してから切る。モニターが見えていないと画面が **1024×768** になるので、座標は撮り直して測る。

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
