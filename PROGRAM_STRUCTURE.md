# NEA GeoSim（ネアシム）— プログラム構成まとめ

幾何音響シミュレーション（音線法 + 虚音源バックトレース）の Fortran → Python 移植プロジェクト。

2026-11-13：正式名を NEA GeoSim、愛称をネアシムに統一。設定・進捗・3D・HTMLビューア・可聴化・結果比較・起動コンソールの表示名を更新。内部パッケージ名は `geosim` のまま。
元コードは `fortran/` の 3 ファイル（`backtrace.f90` / `make_ipls_freq_monaural_fortran.f90` / `ipls2rt_fortran.f90`）。
最終更新: 2026-08-23（HBN240018）。**コードに手を入れたらこの文書も合わせて更新する。**

## 実行環境

**Python 3.10.11**（チーム方針）。依存は `requirements.txt`
（numpy / scipy / matplotlib / pyvista / **openpyxl**）。
構築手順は [README.md](README.md#環境構築) にある。2026-08-14 までは numpy すら
インストール前提にしない方針だったが、GUI 表示のためにこの日 venv を切って導入した。

## 処理パイプライン全体像

```
入力: 音源位置・受音点・DXF形状・受音球半径・反射回数・音線数・吸音率リスト

procedure.process()
 ├─ 1. read_dxffile.read_model()      … DXF → Meshオブジェクトのリスト
 ├─ 2. sound_ray.soundray_generator() … 球面上に均等な音線ベクトル群を生成
 ├─ 3. loop_reflectionmesh.loop()     … 鏡面追跡を共有し、反射面 ID 履歴と受音距離・球内通過距離を記録
 │    └─ 音線法の枝: ray_method      … 全ヒットから到来方向・エコーグラム・STI・その他の指標・インパルス応答
 │
 │  以下の 4〜8 は虚像法の枝
 ├─ 4. loop_deleteredundancy.delete() … 反射履歴の重複経路を削除（元コード 721行〜）
 ├─ 5. loop_noredundancy.loop()       … 虚音源法バックトレース。到来時刻・到来方向・
 │                                       バンド別エネルギーのパルス列（元コード 876行〜）
 ├─ 6. impulse.impulse_response_from_pulses()     … パルス列 → バンド合成でインパルス応答CSV
 │                                       （元コード make_ipls_freq_monaural_fortran.f90）
 ├─ 7. reverberation.reverberation_time() … 減衰曲線と残響指標 EDT / T20 / T30
 │                                       （元コード ipls2rt_fortran.f90）
 ├─ 7b. reverberation.statistical_reverberation() … 統計残響式の理論値
 │                                       （Sabine / Eyring / Eyring-Knudsen）
 └─ 8. sound_level.band_levels() / speech_transmission_index()
                                      … 帯域別の音圧レベルと STI（元コードにない追加）

2026-08-14 に 5〜7 を実装して全段つながった。8 は 2026-08-21 に追加。
```

**受音点が複数あるときの回し方**（`run_project.run()`。2026-08-21）

```
受音点に依らないもの（1 回だけ）              受音点ごと（点の数だけ）
 ├─ 1. DXF 読み込み                          ├─ 4. 重複経路の削除
 ├─ 2. 音線生成                              ├─ 5. バックトレース
 ├─ 3. 音線追跡（受音球を全点ぶん置く）      ├─ 6. インパルス応答
 └─ 7b. 統計残響式（1 点目の結果を配る）      ├─ 7. 残響指標
                                              └─ 8. 音圧レベル・STI
```

★**受音点に依らない計算を受音点ごとに回さない**（2026-08-21 ユーザー指摘）。
結果の置き場もそれに合わせてあり、受音点に依らないものは `結果/` 直下、
受音点ごとのものは `結果/recN/`。

★**経路の幾何（反射面の並びと入射角）は吸音に依らないので保存して使い回す**
（`path_cache.py`。F-9）。吸音材を変えても自動音線数などが同じなら、5 の**エネルギー計算だけ**で済み、
1〜4 を丸ごと省ける。指紋（頂点・法線・パッチの分け方・音源・受音点・音線数・
反射回数・受音球）を突き合わせ、食い違えば理由を告げてやり直す。

設定 `calc_method` は `image`（既定）、`ray`、`both`。虚像法は 3 を経路候補の抽出に使い、
5 で受音点まで結べる経路を確定する。音線法は 3 の受音球内の全ヒットから強さを求める。
`direct_only` では両方式が反射面ゼロのパルス列を共有し、帯域別音圧レベルと STI を求める。
音線法の可聴化は `ray_ir_method` で選ぶ。`envelope`（既定）の `ray_method.reconstruct()` は直接音と帯域ごとに分離できる反射を端数時刻のパルスにする。近接した反射と密な反射は雑音に回し、`_match_envelope()` が励振のある窓でパルスとの合計エネルギーを補正する。単独の直接音だけの窓に雑音の窓が続く場合はパルスの振幅も補正する。密な残響が末尾まで続く場合は、最後の 100 ms を二つの窓で補正する。`comsol` は符号付き二乗和から平方根で戻す参照実装。
`both` は音源ごとに追跡を 1 回共有する。統計残響式（7b）は両方式とも共通。

## ファイル一覧

| ファイル | 役割 | 対応する元コード | 状態 |
|---|---|---|---|
| `procedure.py` | 全体フローのオーケストレーション（受音点 1 点ぶん） | backtrace.f90 全体 | **実装済**（2026-08-14 に 1〜7 が全部つながった） |
| `mesh.py` | 三角形メッシュのデータクラス | vwpt/surf/vwnm/absper 配列群 | 実装済（2026-08-12 に vertexes の形状を修正） |
| `mesh_method.py` | 音線と面の交差判定の幾何計算 | 376〜447 行ほか | 実装済（2026-08-12 に転記ミス修正・動作確認済） |
| `sound_ray.py` | 音線の生成・正規化・反射・エネルギー減衰 | 318〜326, 493〜503, 1091〜1110 行 | 実装済（2026-08-12 に転記ミス修正・動作確認済） |
| `receiver_sphere.py` | 受音球の通過判定 | 649〜663 行 | 実装済（2026-08-12 に転記ミス修正・動作確認済） |
| `read_dxffile.py` | DXF ファイルの読み込み | 132〜283 行 | **実装済**（2026-08-12。実 DXF で動作確認済） |
| `loop_reflectionmesh.py` | 音線追跡、受音距離・弦長、反射上限と計算時間の試し追跡 | 524〜717 行 | 並列の受音履歴・距離・弦長・音線番号を直列と同じ順に復元する |
| `ray_method.py` | 音線法の受音エネルギー（散乱の帯域補正を含む）と到来方向、到来時刻からの STI、その他の指標と波形、CSV・WAV・Excel | （移植元なし） | 実装済 |
| `path_cache.py` | 虚像法の経路幾何と音線の全受音履歴を指紋付きで保存 | （移植元なし） | 吸音率の値に依存せず再利用する |
| `ray_count.py` | 計算方法別の推奨音線数と警告、試し追跡から反射回数上限を決定 | （移植元の方法を拡張） | 虚像法は品質 3 段階、音線法の自動は指標用、両方は大きいほう |
| `parallel.py` | コア数の解決、実行中のプロセスプール管理 | （移植元なし・新規） | Windows の spawn 方式。交差判定用の形状を初期化時に渡し、吸音率を共有する |
| `ray_recorder.py` | 可視化用の音線軌跡レコーダ | （移植元なし・新規） | 実装済（2026-08-12 新設） |
| `view_model.py` | モデルの 3D ビューア（HTML + WebGL を書き出す） | （移植元なし・新規） | 実装済（2026-08-14 新設） |
| `view_model_gui.py` | モデルの 3D ビューア（PyVista のネイティブウィンドウ） | （移植元なし・新規） | 実装済（2026-08-14 新設・描画確認済） |
| `view_rays.py` | 音線・音粒子の可視化（G-1 / G-2） | （移植元なし・新規） | **実装済**（2026-08-14 新設） |
| `view_images.py` | **虚音源の可視化**（G-31）。パルス列から復元するので計算しない | （移植元なし・新規） | **実装済**（2026-08-24 新設） |
| `source_placement.py` | **面の上に置いた音源**（半球放射・載っている面の 1 次反射なし） | （移植元なし・新規） | **実装済**（2026-08-24 新設） |
| `absorption_curve.py` | 細かい周波数の吸音率を**オクターブバンドに直す**（対数補間＋帯域平均） | （移植元なし・新規） | **実装済**（2026-08-24 新設） |
| `report_inverse_square.py` | **逆二乗の検討報告書**（Markdown ＋ PDF。サンプルの体裁に合わせる） | （移植元なし・新規） | **実装済**（2026-08-26 新設） |
| `view_field.py` | **音圧分布を 3D 画面のタブで見る**（`mode_shape.py` の CSV を面に貼る） | （移植元なし・新規） | **実装済**（2026-08-26 新設） |
| `open_edges.py` | **開いた辺（自由端 / T字接合）を確かめる**。表・図・3D に重ねる線 | （移植元なし・新規） | **実装済**（2026-08-28 新設） |
| `dxf_faces.py` | **ACIS（REGION / 3DSOLID）の DXF を面の DXF に直す**。accoreconsole で EXPLODE し、輪郭を組み直す。★出力は **CP932** で読む（日本語の画層名が壊れていた）／★**穴のある面はキーホール法で穴を開けたまま三角形に割る**（2026-09-09）／★**元の図面の `POINT`（音源・受音点）を引き継ぐ**（2026-09-11） | （移植元なし・新規） | **実装済**（2026-08-28 新設。B-22） |
| `source_attributes.py` | 音源.xlsx の作成・照合、条件別 CSV、放射方向の指向性補間、音線記録用の重み | Python 版独自 | H-3・F-7c・H-4 暫定形式 |
| `source_mix.py` | **音源が複数のときの結果の見方**（虚像法・鏡面音線法の平均／重ね合わせ 2 通り）。音源別結果を共用 | （移植元なし・新規） | **実装済**（試験 [50]・[84]・[88]） |
| `point_order.py` | **測定点（音源・受音点）の並び**（`測定点順.json`）。`結果/recN/` の N を CAD のラベルに合わせる | （移植元なし・新規） | **実装済**（2026-09-15 新設） |
| `section.py` | **断面の決め方**（`断面.json`）。軸に平行な面と、平面図の測線を含む鉛直面 | （移植元なし・新規） | **実装済**（2026-08-27 新設） |
| `mode_shape.py` | **音圧分布（モード形状）**を断面で塗る。直方体は虚音源を式で並べる。★**反射回数で絞れる**（`--reflections`。2026-10-10、G-42） | （移植元なし・新規） | **実装済**（2026-08-26 新設） |
| `frequency_response.py` | **伝達関数（周波数特性）と固有周波数**。干渉が見える形で出す。★**反射回数で絞れる**（`--reflections 1:3`。絞り込みの部品 `parse_reflections` / `select` はここに置き、`mode_shape`・`path_contribution` も使う。2026-10-10、G-42） | （移植元なし・新規） | **実装済**（2026-08-26 新設） |
| `path_contribution.py` | **その周波数で効いている壁・方向**（レイヤ／面／壁の組／到来方向／反射回数ごとの複素和）。物差しは「その壁で反射が起きないとしたときの変化 dB」。★`pulses.csv` と `経路.npz` を突き合わせる（計算はやり直さない） | （移植元なし・新規） | **実装済**（2026-10-10 新設。G-43） |
| `inverse_square.py` | **逆二乗則からのずれ**（測線ごと。別ルートの出力） | （移植元なし・新規） | **実装済**（2026-08-24 新設） |
| `dialog_dirs.py` | **ファイルダイアログの初期フォルダ**（用途ごとに最後のフォルダ・プロジェクトを開いたら覚え直す・最後のプロジェクトは `%LOCALAPPDATA%
ea-simulation-pj\last_dirs.json`）。`Desktop\Claude\python\meas_project\common\dialog_dirs.py` の写し | （移植元なし・新規） | **実装済**（2026-09-30 新設） |
| `result_viewer.py` ＋ `result_viewer.html` | **結果を見比べる**。窓（1/2/4/6）を並べ、窓ごとに条件・受音点・足し方（位相考慮／エネルギー和）・帯域・軸を選ぶ。ホールド・RTany の区間を帯域ごとに設定。★計算はやり直さない | （移植元なし・新規） | **実装済**（2026-09-30 新設） |
| `energy_sum.py` | パルス列を**エネルギー和**で読む（減衰曲線・EDT/T20/T30/RTany・C50/C80/D50/Ts・エネルギー時間曲線）。案件フォルダの `エネルギー和の読み取り.py` と同じやり方 | （移植元なし・新規） | **実装済**（2026-09-30 新設） |
| `auralize.py` ＋ `auralize.html` | **可聴化**。インパルス応答をドライソース（またはマイク入力）に**リアルタイムで**畳み込んで聴く。画面はブラウザ、音は Web Audio の `ConvolverNode`。★計算はやり直さない | （移植元なし・新規） | **実装済**（2026-09-26 新設） |
| `view_camera.py` | **画角（見る向き）のセーブ・ロード**。条件を変えても同じ向きで見比べるため | （移植元なし・新規） | **実装済**（2026-08-24 新設） |
| `atmosphere.py` | 温度・湿度・気圧 → 音速・空気吸収 | c0 定数 / mair 近似式 | **実装済**（2026-08-14 新設。ISO 9613-1） |
| `absorption.py` | 吸音材ライブラリと吸音率の種類の変換 | absper 配列 | **実装済**（2026-08-14 新設。Paris の式・GUI 対応） |
| `loop_deleteredundancy.py` | 重複経路の削除 | 721〜841 行 | 実装済（2026-08-12 に整理・動作確認済） |
| `loop_noredundancy.py` | バックトレースループ（虚音源法） | 876〜1134 行 | **実装済**（2026-08-14 全面書き直し・解析解と一致） |
| `reverberation.py` | 残響時間・減衰曲線 | ipls2rt_fortran.f90 | **実装済**（2026-08-14 新設・既知の減衰と一致） |
| `impulse.py` | インパルス応答の合成・CSV 出力 | make_ipls_freq_monaural_fortran.f90 | **実装済**（2026-08-14 全面書き直し・scipy 化） |
| `project.py` | プロジェクト（条件・法線指定・結果）の保存と読み込み | （移植元なし・新規） | **実装済**（2026-08-15 新設） |
| `table.py` | 表の並べ方の共通ルール（**周波数は横**）と CSV の読み書き。区分付き表では 3 列目を `section_values[区分][項目]`、帯域値を `sections[区分][項目]` で読む。 | （移植元なし・新規） | **実装済**（G-41d） |
| `sound_level.py` | 帯域別の音圧レベル（絶対値・逆二乗の物差し）と **STI** | （移植元なし・新規） | **実装済**（2026-08-21 新設。IEC 60268-16） |
| `condition_table.py` | 条件表（レイヤー名 → 材料番号 ＋ 吸音率シートの xlsx） | （移植元なし・新規） | **実装済**（2026-08-21 新設） |
| `path_cache.py` | 経路の幾何を保存して**吸音材だけ変えた再計算**に使う（F-9） | （移植元なし・新規） | **実装済**（2026-08-21 新設） |
| `workbook.py` | 結果一式の Excel 出力（グラフ付き・雛形対応） | （移植元なし・新規） | **実装済**（2026-08-21 新設。openpyxl） |
| `summary.py` | 受音点をまたいだまとめ表 | （移植元なし・新規） | **実装済**（2026-08-21 新設） |
| `ray_filter.py` | 注目したい音線の絞り込み（近く・方向・1 本） | （移植元なし・新規） | **実装済**（2026-08-19 新設） |
| `plots.py` | 結果を PNG にする（G-3 / G-4） | （移植元なし・新規） | **実装済**（2026-08-15 新設） |
| `setup_window.py` | 計算条件の入力ウィンドウ（tkinter） | （移植元なし・新規） | **実装済**（2026-08-15 新設） |
| `face_editor.py` | 面の確認・修正ウィンドウ（法線・吸音材。G-8 / G-9） | （移植元なし・新規） | **実装済**（2026-08-15 新設、2026-08-19 に `normal_editor.py` から改名して吸音材を追加） |
| `face_builder.py` | 面の編集ウィンドウ（点をクリックして面を張る・面を消す。下絵・作業面つき。別名の DXF に保存） | （移植元なし・新規） | **実装済**（2026-12-14 新設。試験 [93]） |
| `snap_tools.py` | 作図の吸着（端点・中点・交点・直角・延長・軸）と作業面。画面に触らない幾何の部品 | （移植元なし・新規） | **実装済**（2026-12-14 新設。試験 [94]） |
| `run_project.py` | プロジェクトの条件で計算を実行。CLI の通常計算と条件一括計算では `cli_progress()` が段階名と割合を標準出力に表示する。 | （移植元なし・新規） | **実装済**（G-20） |
| `app.py` | 入口（条件入力 → 法線確認 → 計算 → 可視化） | （移植元なし・新規） | **実装済**（2026-08-15 新設） |
| `progress_window.py` | 計算中の進捗ウィンドウ（別スレッド＋ログ表示） | （移植元なし・新規） | **実装済**（2026-08-15 新設） |
| `view_directions.py` | 音線がどの向きへ飛ぶかのプレビュー（室形状と無関係） | （移植元なし・新規） | **実装済**（2026-08-15 新設） |
| `__init__.py` | パッケージ化 | — | 空 |

備考: 各モジュールは `from mesh import Mesh` のような**ベア名インポート**なので、
現状は `geosim/` ディレクトリを cwd にした直接実行のみ想定（パッケージとして import するなら相対インポート化が必要）。

---

## 変数の命名対応（Fortran → Python）

| Fortran | Python | 意味 |
|---|---|---|
| `vray(3)` | `sound_ray` | 音線ベクトル（反射後も同名。必ずしも音源発ではない） |
| `vini(3)` | `soundray_comesfrom` | 音線の基点（未反射なら音源位置） |
| `node(3)` | `node` | 音線と面の交点 |
| `vwnm(j,:)` | `mesh[j].normal` | 面 j の単位法線 |
| `vwpt(surf(j,2..4),:)` | `mesh[j].vertexes` | 面 j の頂点座標 3 点 |
| `absper(id,1..6)` | `mesh[j].absorption_coefficient` | 吸音率（周波数バンド別） |
| `tractmp(0:nref+1)` | `reflectionmeshid_history` | 一時反射履歴（先頭は -1） |
| `traceff(count, 0:nref)` | `reflectionmeshid_history_2dim` | 受音した経路の反射履歴（2次元） |
| `tracred` | `reflection_history`（delete() の戻り値） | 重複除去後の反射履歴 |
| `isrc(0:nref, 3)` | `imaginary_sourcepoint` | 虚音源座標リスト（0 番目は音源） |
| `disttmp = 1.0d50` | `min_distance = np.inf` | 最寄り壁距離の初期値 |
| `enertmp(6)` | `soundray_energy` | 音線エネルギー（バンド別） |
| `rtime` | `reflection_timing` | 受音時刻（距離 / 音速） |

---

## 各ファイルの詳細

### procedure.py

全体フローの記述。エントリポイント。**1〜7 が全部つながっている**（2026-08-14）。

```python
process(soundsource_point, receiver_point, dxf_filename, sphere_radius, nref, soundray_number,
        absorption_csv=None, unit=None, orient_normals="cad",
        raylog_filename=None, raylog_max_rays=2000, sound_velocity=340.0,
        pulse_filename=None, impulse_filename=None,
        sampling_frequency=44100.0, max_time=1.0, compensate_filter_delay=False,
        reverberation_filename=None, decay_filename=None)
    -> {"model", "pulses", "impulse", "reverberation"}
```

| 引数 | 型 | 意味 |
|---|---|---|
| `soundsource_point` | (3,) \| None | 音源座標 [m]。None なら DXF の src レイヤから |
| `receiver_point` | (3,) \| None | 受音点座標 [m]。None なら DXF の rec レイヤから |
| `dxf_filename` | str | 形状 DXF ファイルパス |
| `sphere_radius` | float | 受音球半径 [m] |
| `nref` | int | 最大反射回数 |
| `soundray_number` | int | 音線数 |
| `sound_velocity` | float | 音速 [m/s]。既定 340（元コード c0）。**軌跡・バックトレース・空気吸収で共用** |
| `*_filename` | str \| None | 各段の出力先。None なら**その段の計算自体を行わない** |

- オクターブバンドは `impulse.OCTAVE_BAND_FREQUENCIES` = **125/250/500/1k/2k/4k の 6 バンド**。
  以前は 63〜8000 Hz の 8 バンドを定義していたが、吸音率もバックトレースも 6 バンドなので
  不整合だった。6 バンドである根拠は make_ipls の 6→32 展開表（94〜125 行）。
- `nref` に達した経路があると警告を出す（後部残響が切れている＝残響時間が信用できない合図）。
- `main()` があり、コマンドラインから通し実行できる。

```
cd geosim
python procedure.py ..\test.dxf --absorption ..\absorption.csv --out ..\結果 ^
       --rays 20000 --nref 8 --compensate-delay
```

### atmosphere.py

温度・湿度・気圧から**音速と空気吸収**を求める。移植元のない**新規モジュール**（2026-08-14）。

```python
Atmosphere(temperature=20.0, humidity=40.0, pressure=101.325)   # ★気圧は kPa
    .sound_velocity                 # [m/s]
    .density                        # [kg/m³]
    .absorption_coefficient(f)      # [1/m]（E = E0 exp(-m d) の m）
    .absorption_db_per_metre(f)     # [dB/m]
    .replace(temperature=25.0)      # 一部だけ変えた新しい Atmosphere（GUI 用）
```

★★**気圧の単位は kPa**（Pa ではない）。Pa（101325）を渡すと密度が 1000 倍になり、
音圧レベルの `10log10(ρc/400)` が **+30 dB** ずれる。それまでどこも例外を出さず
**黙って通っていた**ので、`_check_pressure` が 20〜120 kPa の範囲で見張るようにした
（Pa と分かるときは換算値を添える。2026-09-05）。

★空気吸収は **ISO 9613-1 と数値まで一致する**ことを確認済み
（規格式を独立に書き起こして 20℃50% / 20℃70% / 15℃60% × 8 バンドを比較、
すべて比 1.0000。2026-09-05）。

元コードは音速を `c0 = 340.0` の定数、空気吸収を `1.81e-8 * f^1.57` のべき乗近似で
固定していた。どちらも温度・湿度から計算する形にした。

**音速**は湿り空気の状態方程式 `c = sqrt(γRT/M)` から。
水蒸気（18.0 g/mol）は乾燥空気（28.96 g/mol）より軽いので、湿度が上がると
平均モル質量が下がって音速は**速くなる**。温度の効果のほうが大きく、20℃ 付近で 1℃ ≒ 0.6 m/s。

| 条件 | 音速 | 検証 |
|---|---|---|
| 0℃ / 0% | 331.39 m/s | 標準値 331.3〜331.5 ✓ |
| 20℃ / 0% | 343.31 m/s | 標準値 343.2 ✓ |
| **20℃ / 40%（基準）** | **343.81 m/s** | |
| 14℃ / 40% | 340.12 m/s | **元コードの 340.0 はおよそ 14℃ 相当** |

**空気吸収**は **ISO 9613-1**。古典吸収＋回転緩和（第 1 項）と、
酸素・窒素の**振動緩和**（第 2・3 項）の和で、後者は湿度に強く依存する。

| 20℃ 70%RH | 1 kHz | 4 kHz |
|---|---|---|
| 本実装 | 4.98 dB/km | 23.1 dB/km |
| ISO 9613-1 の代表値 | 約 4.8 | 約 26 |

元コードの近似は 1k〜8k Hz では ISO と ±20% 程度で合うが、**低音側は 1/3 程度しかない**。

`legacy_absorption_coefficient()` に元の近似式を比較用に残してある。

### absorption.py

吸音材のデータと、**吸音率の種類の変換**。移植元のない**新規モジュール**（2026-08-14）。

```python
# 吸音率の種類の変換（Paris の式）
statistical_absorption(z)              # z → 残響室法吸音率（数値積分）
statistical_absorption_closed_form(z)  # 同上（解析解。検算用）
impedance_from_statistical(alpha_s)    # 残響室法 → z（二分法。上限で丸める）
random_to_normal(alpha_s)              # 残響室法 → 垂直入射  ★実務で使う向き
normal_to_random(alpha_n)              # 垂直入射 → 残響室法

# 材料
Material(name, coefficients, kind='normal'|'random', note='')
MaterialLibrary.from_csv(path, kind=None) / .add() / .update() / .remove()
                .to_csv() / .to_json() / .absorption_table(assignment, band_number)
LayerAssignment({レイヤ名: 材料名}) / .assign() / .save() / .load()
```

**① 吸音率の種類を取り違えない**

| 種類 | 測り方 | 特徴 |
|---|---|---|
| 垂直入射吸音率 α_n | 音響管 | 正面から当てた場合。1 を超えない |
| 残響室法吸音率 α_s | 残響室 | **1 を超えることがある**（試料端部の回折等） |

反射計算（書籍 式2.64）が要求するのは**垂直入射**。残響室法の値をそのまま入れると
`sqrt(1 - α)` が NaN になる。Paris の式

$$\alpha_s = 2\int_0^{\pi/2}\alpha(\theta)\sin\theta\cos\theta\,d\theta
          = \frac{8}{z^2}\Big[(1+z) - 2\ln(1+z) - \frac{1}{1+z}\Big]$$

を逆に解いて変換する。**α_s は z について単調ではなく**、z ≈ 1.567 で最大値 **0.951** を取り、
両側で 0 に近づく。したがって 1 つの α_s に z は 2 つあるので、建築材料が乗る
**z ≥ z_max の枝**を選ぶ。0.951 を超える値は上限に丸めて警告する。

#### ★★剛な面（α_s = 0）は NaN にしない（2026-09-16。ユーザー指摘で修正）

`α_s = 0` は **z = ∞**（完全に剛）に対応する。式をそのまま書くと

    α_n = 4z/(1+z)²  →  4·∞/∞² = NaN

になり、**剛な面を 1 つ指定しただけで結果が黙って全部 NaN になった**
（警告も出ないので気づけない）。`frequency_response.py` は
「まずは剛な面としてモード分布を確認する」使い方を想定しているので実害があった。

**極限を入れて直した**（`absorption.py`）。どれも数学的な極限そのもの。

| 関数 | z = 0 | z = ∞ | 意味 |
|---|---|---|---|
| `normal_absorption` | 0 | **0** | どちらも全反射（吸音しない） |
| `statistical_absorption_closed_form` | 0 | **0** | 同上 |
| `reflection_coefficient` | −1 | **+1** | 剛なら同位相で全反射 |

★あわせて **`random_to_normal` に見張りを置いた**。結果に NaN/inf が混じったら
**理由を告げて止める**（黙って計算へ流さない）。同じ種類の不具合が再発しても
「動いているつもりで結果が壊れている」状態にはならない。

検算：`α_s = 0 → α_n = 0 → |R|² = 1`（全反射）。拡散入射で平均し直すと
ちょうど 0 に戻る。床天井だけ吸音・壁は完全に剛の箱で通し計算が回り、
T30 は理論の **3.35 倍**（壁を 0.01 にした近似の 3.29 倍と整合）。

| 残響室法 α_s | z | 垂直入射 α_n |
|---|---|---|
| **0（剛）** | **∞** | **0** |
| 0.20 | 32.6 | 0.116 |
| 0.50 | 9.66 | **0.340** |
| 0.80 | 3.88 | 0.652 |

**残響室法の値をそのまま垂直入射として使うと吸音を大幅に過大評価する**（0.50 → 0.34）。

**② 材料を CAD から切り離す（`LayerAssignment`）**

CAD のレイヤ名で材料を判別するが、条件を変えるたびに CAD を編集するのは大変。
そこで「レイヤ → 材料名」の対応を**外に持つ**。GUI からはこの対応表と
`MaterialLibrary` を編集すればよく、DXF は触らない。JSON で保存できるので条件を使い分けられる。

**③ Excel に無い材料を後から足せる（`MaterialLibrary.add()`）**

**バンド数**は可変。既定 8（63〜8k Hz）、6（125〜4k Hz）も可。
表と計算でバンド数が違う場合は端の値を複製／切り詰めして合わせ、注意を表示する。

### mesh.py

```python
class Mesh:
    def __init__(self, vertex_1, vertex_2, vertex_3, normal, material, absorption_coefficient)
```

| 属性 | 型（想定） | 意味 |
|---|---|---|
| `vertexes` | ndarray (3,3) | 頂点 3 点の座標。~~`np.array(([v1],[v2],[v3]))` で (3,1,3)~~ → 2026-08-12 に `np.array([v1,v2,v3])` に修正し (3,3) に |
| `normal` | ndarray (3,) | 単位法線ベクトル（CAD になければ別途計算予定） |
| `material` | str | 吸音材の名前 |
| `absorption_coefficient` | ndarray | バンド別吸音率 |

設計メモ（コード内コメントより）: 三角形メッシュに限定。データのみ保持しメソッドは `mesh_method.py` に分離する方針。

### mesh_method.py

音線と三角形面の交差判定。すべて純関数。

```python
collision_distance(sound_ray, soundray_comesfrom, normal, vertexes) -> (collision: bool, distance: float)
```
面との衝突判定と基点から交点までの距離を返す。内部で `parameter_t` → `node_renew` → `collision_detection` を順に呼ぶ。
法線との内積が負（面に向かう）かつ t > 0（前方）の場合のみ判定。

```python
collision_detection(node, vertexes) -> bool
```
交点が三角形の内側かを、基準頂点を変えた 2 回の `innerproduct_from3vertexes` の符号で判定
（両方 0 以下なら内側）。2026-08-12 に `< 0` → `<= 0` へ修正し元コード 625 行と一致させた。

```python
innerproduct_from3vertexes(node, vertex_origin, vertex_1, vertex_2) -> float
```
基準頂点から面を張る 2 辺ベクトルと交点ベクトルの外積 2 つを作り、その内積を返す（内外判定の素材）。
※2026-08-12 に作業配列の形状を `np.zeros((3, 2))` → `np.zeros((2, 3))` に修正（旧形状では代入時に ValueError）。
なお 2 回目の呼び出しは元コードと外積の引数順が入れ替わっているが、内積は可換なので結果は同値。

```python
parameter_d(normal, vertex) -> float          # 平面方程式 ax+by+cz+d=0 の d = -normal・vertex
parameter_t(sound_ray, soundray_comesfrom, normal, vertexes) -> float
                                              # 直線と平面の交点パラメータ t（元コード 384行）
node_renew(sound_ray, soundray_comesfrom, t) -> ndarray (3,)
                                              # 交点 node = 基点 + t * 音線（元コード 388行）
```

#### FaceArrays ― 交差判定のベクトル化（F-1 高速化、2026-08-14）

```python
faces = mm.FaceArrays(mesh)
hit_id, distance, node = faces.nearest_hit(origins, directions)   # (A,3) の束を一度に
```

scalar 版（`collision_distance` など）は「音線 1 本 × 面 1 枚」を 1 回ずつ扱う。
元コードの二重ループをそのまま写したもので読みやすいが、
音線 n 本 × 反射 k 回 × 面 m 枚ぶん Python のループが回るので実用速度に届かない。

`FaceArrays` は面をまとめて配列にしておき、**音線の束 × 全面**を一度の配列演算で処理する。

| 前もって持つもの | 内容 |
|---|---|
| `normal` (M,3) / `d` (M,) | 平面の方程式 n·x + d = 0 |
| `v0` / `v1` | 三角形内部判定の基準点 |
| `edge_from_v0_a/b`, `edge_from_v1_a/b` | 内部判定に使う辺ベクトル |

実装の要点:

- `denominator < 0`（表側から向かっている）と `t > 0` で候補を絞ったあと、
  **`np.nonzero` で (音線, 面) の組を 1 次元に潰してから**内部判定する。
  (A, M, 3) の配列を作らないのでメモリが小さい
- 最寄り面の選択は `np.lexsort((距離, 音線))` + 先頭抽出。
  lexsort は安定なので、距離が同じなら面インデックスの小さいほうが残る。
  scalar 版が `distance_j < min_distance`（狭義）で先勝ちにしているのと**同じ結果**
- (音線 × 面) の要素数が大きくなりすぎないよう音線側を自動で分割する

**scalar 版とビット単位で一致する**ことをテストで確認している（面 ID・距離・受音判定）。
scalar 版は**消していない**。読みやすい参照実装として、また一致確認の基準として残してある。

#### 両面判定 `two_sided`（2026-08-14）

```python
faces = mm.FaceArrays(mesh, two_sided=True)
hit_id, distance, node = faces.nearest_hit(origins, directions, ignore=last_face)
```

既定（`False`）は**法線の側から来た音線しか当たらない**（元コードと同じ）。
法線が逆を向いた面はすり抜けるので、モデルの誤りが結果に出て気づける。

`True` にすると裏からの入射も当てる。反射ベクトル `v - 2(v·n)n` も
エネルギー減衰の `cosθ = |v·n|` も**法線の向きに依らない**ので、
当たり判定だけ両面にすれば法線がまちまちな板モデルがそのまま計算できる。

⚠ **`ignore` が必須**。反射直後の基点は面の上に乗っているので、丸め誤差で `t` が
ごくわずかな正になり、**同じ面にもう一度当たる**（self-intersection）。片面判定では
反射後の音線が裏側を向くので自動的に捨てられており、両面にした瞬間に表に出る。
直前に当たった面を `ignore` に渡して外す。直線は同じ平面と 2 回は交わらないので取りこぼしは無い。
`JR\研修室.dxf` では、これを入れる前は音線 2000 本中 1952 本が室外へ逃げ、入れたら 3 本になった。

⚠ **音線追跡（`loop_reflectionmesh`）とバックトレース（`loop_noredundancy`）で
`two_sided` を必ず揃えること。** 食い違うと、追跡側が通した経路を
バックトレース側が全部却下する。`procedure.process(two_sided=...)` が両方へ渡す。

※ 法線を直せるなら `read_dxffile` の `orient_normals='inward'` のほうが望ましい
（ビューアの裏面（赤）表示も正しくなる）。両者は同じ結果になることを確認済み
（`JR\研修室.dxf` でパルス列 2298 本・バンド別エネルギー合計まで一致）。

### sound_ray.py

音源・虚音源・音線ベクトル操作。すべて純関数。

```python
soundray_generator(ray_number: int) -> ndarray (ray_number, 3)
```
Fibonacci スパイラルで球面上に均等分布する単位音線ベクトル群を生成（元コード 318〜326 行）。
※2026-08-12 に `np.zeros(ray_number, 3)` → `np.zeros((ray_number, 3))`、`sound_rays(i, 2)` → `sound_rays[i, 2]`（2 か所）を修正。
※添字は 0 始まりで、Fortran（1 始まり、最終音線が z>1 で NaN 化）と 1 本ずれるが数学的には Python 側が正しい形。
検証: nray=1000 で NaN なし・全ベクトルのノルム 1.0・重心が原点。
※2026-10-21 に**配列でまとめて作る形**にした（1,000 万本を超えるとループでは遅い。
1,277 万本で 0.7 秒）。以前の版との差は cos/sin の丸めで最大 3e-16。

### ray_count.py（2026-10-21 新設）

**虚像法の自動音線数を品質ごとに決める**（豊田氏の修正版 backtrace_rev.f90 の改善 3 を拡張）。
`N = ceil(4k(c·t)²/r²)`（Vorländer 1989 式(9)）。期待値は `k = N r²/(4(ct)²)`。
- `plan(project)` → `Plan`（`rays` 使う本数 / `hits` 応答の長さの時刻での期待値 /
  `one_hit_time` 期待値 1 本の時刻 / `doubtful` 1 本を切ったか / `warning()` / `rows()`）
- `rays_quality` は標準（既定、−35 dB で 3 本）・速い（同 1.5 本）・厳密（応答の末尾で 3 本）。
  `run_project._ray_plan_for` が既存の Eyring–Knudsen 式から最長帯域を選び、`ray_count.plan` が基準を決める。
  −35 dB の時刻が応答長を超えるか理論値を出せない場合は厳密とし、切替理由を残す。
  `rays_mode: auto` で品質キーがない設定は標準になる。
  ★**本数を渡して作ったプロジェクト・`rays_mode` の無い昔の project.json は `manual`**
  （`Project.__init__`）。新しいプロジェクトの既定は `auto`
- `run_project._freeze_ray_count()` が実行の頭で `project.rays` に焼き付ける
  （`save()` のあとなので設定ファイルには残さない）。適用基準・時刻・推奨本数と手動指定時の精度の注意は
  実行ログ・`計算情報.csv`（`write_run_info`）・設定画面（`SetupWindow._update_ray_note`）に出る。
  設定画面の「基準」または CLI の `--rays-quality` で選べる。
- ★追跡は**伝搬距離 `音速 × 応答の長さ` で打ち切る**（`loop_reflectionmesh.loop(max_length=…, stats=…)`。
  `procedure.process(limit_length=True)` と共有追跡の両方）。応答の中の経路は打ち切らないときと
  同じ（テスト [67]）。`report_stats` が「応答の長さに届く前に反射回数の上限で止まった音線」を数える
- ★★**反射回数の上限も応答の長さから決める**（2026-10-30。修正版 10-23 版の改善 7）。
  `nref_mode`（`auto` / `manual`）と `nref_margin`（既定 1.25）。`auto` なら
  `run_project._freeze_reflection_limit()` が実行の頭で、全部の音源から `NREF_SAMPLE`（10 万）本を
  伝搬距離 `音速 × 応答の長さ` まで制限なしで追い（`loop_reflectionmesh.sample_reflections`）、
  `reflection_limit(最大反射回数, 余裕)` を `project.nref` に焼き付ける。面の上の音源は本番と同じく半球。
  試し追跡は**幾何・音源・応答の長さが同じなら使い回す**（`_REFLECTION_SAMPLES`。条件をまたいで 1 回）。
  ★**`nref_mode` の無い昔の project.json と、`nref` を渡したプロジェクトは `manual`**（`rays_mode` と同じ約束）。
  きっかけは JR 研修室：120 回だと 1.5 s 前後で 500 万本のほぼ全部が上限で止まっていた。
  自動にすると 972 回（試し追跡の最大 777 回 × 1.25、平均 449 回。試し追跡 約 4 分）。テスト [68]
  - 修正版の改善 8（音線を組に分けてメモリを抑える）は入れていない。geosim の追跡は
    もともと `ray_chunk`（2 万本）ずつで、反射履歴の配列は塊の大きさ × (nref+1) で済むため
    （nref 972 でも 1 塊 約 160 MB）。受音した経路のリストは全部持つので、数千万本では要注意

```python
normalized_soundray(sound_ray) -> ndarray (3,)          # L2ノルムで正規化（関数名は normalized の綴りミス）
reflection_generator(sound_ray, normal) -> ndarray (3,) # 鏡面反射ベクトル r = v - 2(v・n)n → 正規化
soundraycomesfrom_renew(node) -> ndarray (3,)           # 基点を交点に置換（恒等関数）
soundray_renew(imaginarysound_point, soundray_comesfrom) -> ndarray (3,)
                                                        # 虚音源 - 基点 で反射音線を再構成（元コード 1101行）
energy_decay(sound_ray, normal, absorption, initial_energy) -> float
```
`sound_ray.reflection_energy(cosine, alpha, model="impedance")` が単体・束・幾何再計算の共通式。
束だけは従来の乗算順 (E×R)×R を保つ。未対応の方式は例外で知らせる。
`energy_decay` は斜入射を考慮した反射エネルギー減衰（元コード 1091〜1094 行）。
反射係数 R = |((1+√(1-α))cosθ − (1−√(1-α))) / ((1+√(1-α))cosθ + (1−√(1-α)))| として R² × 累積エネルギー を返す。

**元の数式の妥当性（2026-08-12 検証済み）**: これは局所反応性（locally reacting）壁面の斜入射圧力反射率で、導出は
法線入射吸音率 α₀ → |R₀| = √(1−α₀) → 規格化音響インピーダンス（実数と仮定）z = (1+|R₀|)/(1−|R₀|)
→ R(θ) = (z·cosθ − 1)/(z·cosθ + 1) の分母分子に (1−|R₀|) を掛けたもの。**式として正しい**。
θ→90° で |R|→1（掠め入射は吸音されない）、θ=0 で残存エネルギー = 1−α₀ となり整合。

※2026-08-12 修正: 式中の `(1−√(1-α))` が 2 か所とも `(1+√(1-α))` になっていた。
　旧実装は分母分子の共通因子 (1+√(1-α)) が約分され R = (cosθ−1)/(cosθ+1) となり、
　**吸音率に一切依存せず・垂直入射で常に R=0（＝どんな材料でも完全吸音）** という致命的な挙動だった。
※`abs(...)**2 * enertmp` の「2 乗の後に自身を掛けている＝3 乗では？」というコード内の疑問は誤読。
　2 乗するのは圧力反射率 R、最後に掛けるのは累積エネルギー `enertmp` で別物。3 乗ではない。
※想定は垂直入射（法線入射）吸音率。残響室法吸音率は 1 を超えることがあり √(1−α) が NaN になるため、
　使う場合は Paris の式を逆解きして α₀ / z を求める前処理が必要。
検証: α₀ = 0.0/0.2/0.5/0.9 で垂直入射の残存エネルギーが厳密に 1−α₀。掠め入射(89.9°)で 0.96。6 バンド一括計算も動作。

### receiver_sphere.py

```python
inside_sphere(sphere_radius, sound_ray, soundray_comesfrom, receiver_point,
              min_distance, method="segment") -> bool
inside_sphere_batch(...) -> ndarray(bool)
```
音線（線分）が受音球を通過したかの判定（元コード 649〜663 行）。

★**判定は「基点から最寄り壁までの線分と球の交差」**（`method='segment'`。2026-09-05）。
垂線の足を `[0, 最寄り壁までの距離]` に押し込んでから、その点と受音点の距離を半径と比べる。

それ以前は 3 条件（①垂線距離 ≤ 球半径、②射影距離 ≤ 最寄り壁、③射影距離 ≥ 0）だった。
**これは線分と球の交差と同値ではない**：垂線の足が線分の外にあっても、
線分の端が球の中に入っていることがある（壁まで 1.0 m・球の中心 1.1 m・半径 0.2 m なら
線分は 0.9〜1.0 m で球の中にいるのに ③ で落ちていた）。
起きるのは**受音点が壁から受音半径以内にあるとき**。判定は必ず**増える**方向にしか動かない
（`test.dxf` で受音点を天井から 0.08 m に置くと 1590 → 1661 本）。
`method='foot'` で元コードのやり方を再現できる（**参照実装**）。
※2026-08-12 修正: ②の比較に垂線距離を使っていたのを射影距離（`inner_product`）に変更（元コード 663 行 `distd .le. disttmp`）。
　旧実装では壁の向こう側にある受音球でも受音と誤判定しうる状態だった。
検証: 壁より手前の受音点 → True、壁の向こうの受音点 → False（旧実装は True）、後方の受音点 → False。

### read_dxffile.py

**2026-08-12 に本実装**（それまではスタブ）。作図ルールは `docs/DXFデータの作り方.md` に別途記載。

```python
read_model(file_name, unit=None, absorption_table=None, default_absorption=None,
           orient_normals="auto", band_number=6,
           source_layers=("src","source","音源"),
           receiver_layers=("rec","receiver","受音点"), verbose=True) -> DxfModel
read(file_name, ...) -> list[Mesh]          # mesh だけ返す簡易版（procedure.py から使う）
read_absorption_csv(file_name, band_number=6) -> dict[str, ndarray]
face_normal(v1, v2, v3) -> ndarray | None   # 外積→正規化。縮退面なら None
signed_volume(triangles) -> float           # 閉形状の法線の向き判定に使う
open_edge_count(triangles, tol=1e-9) -> int # 開いた辺の本数。0 なら閉じている
winding_is_consistent(triangles) -> bool    # 巻き順の一貫性
mesh_shells(triangles) -> list[list[int]]   # 辺の共有で連結成分に分割
analyse_shells(triangles) -> list[dict]     # シェルごとの 閉/開・体積・法線の向き・外殻か
triangulate_polygon(points) -> (tris, info) # 多角形→三角形。凹み対応・ねじれ検出・耳刈り法
quad_warp(points) -> float                  # 四角形のねじれ量（平面からのずれ÷代表辺長）
quad_warp_distance(points) -> float         # 四角形のねじれ量の実寸 [m]
polygon_area(points, normal) -> float       # 多角形の面積（分割の妥当性チェックに使う）
```

`DxfModel` の属性: `mesh` / `source_points` / `receiver_points` / `unit_scale` /
`unit_source` / `layer_counts` / `skipped` / `extents` / `is_closed` / `open_edges` /
`volume` / `shells` / `winding_consistent` / `polygon_notes` / `face_sources`、
および `summary()`。

**パーサは自前**（`ezdxf` などの外部依存なし）。ASCII DXF は「グループコード / 値」が
1 行ずつ交互に並ぶだけなので、2 行ずつ読んで `(code, value)` のタプル列にすれば済む。
エンコーディングは UTF-8 → CP932 → latin-1 の順に試す（日本語レイヤ名対応）。

読むエンティティ:

| エンティティ | 条件 | 扱い |
|---|---|---|
| `POLYLINE` | `70` に 64（ポリフェイスメッシュ） | 後続の `VERTEX` を集め `SEQEND` で終了 |
| └ `VERTEX` | `70 = 192` | 頂点座標（`10`/`20`/`30`） |
| └ `VERTEX` | `70 = 128`（64 が立っていない） | 面レコード。`71`〜`74` が頂点番号（1 始まり、符号は辺の可視性なので `abs()`） |
| `POLYLINE` | `70` に 1（閉じている）でポリフェイスメッシュでない | **閉じたポリライン＝面の輪郭**とみなして三角形分割（`test2.dxf` がこの形式。頂点数の制限なし） |
| `3DFACE` | — | `10`〜`13` 系の 3〜4 頂点。4 点目が 3 点目と同じなら三角形 |
| `LWPOLYLINE` | `70` に 1（閉じている） | 面の輪郭とみなす。頂点は `10`/`20` の繰り返し、高さは `38`。**押し出し方向（`210`〜`230`）が Z 以外は未対応**（読み飛ばして報告） |
| `POINT` | レイヤが `src` 系 | 音源座標 |
| `POINT` | レイヤが `rec` 系 | 受音点座標 |

面がどのエンティティ由来かは `DxfModel.face_sources`（Counter）に記録し `summary()` で報告。
読み飛ばした非対応エンティティも**種類別に Counter で数える**（原因が分かるように）。

**多角形 → 三角形の分割**（`triangulate_polygon()`）。CAD 側で三角形に割る必要はない。

- **三角形**: そのまま通す
- **四角形**: `_diagonal_is_inside()` で**内側を通る対角線を選ぶ**
  （他の 2 頂点が対角線の両側に分かれるか。素朴な扇状分割は凹んだ四角形で多角形の外に
  三角形を作ってしまう）。片方が対角線上（符号 0）の退化ケースも内側扱いにする
  （面積ゼロの三角形は後段で捨てられる）
- **ねじれた四角形**: `quad_warp()`（相対）と `quad_warp_distance()`（実寸 [m]）で
  平面からのずれを測り、`WARP_TOLERANCE` を超えたら警告。
  どの対角線で切るかで形が変わるため CAD 側で直してもらうが、**実寸を mm で示して
  影響の目安（1mm 未満なら無視できる／20mm 超は作図ミスの可能性）まで報告する**。
  作図方法は `docs/DXFデータの作り方.md` 1b 節（UCS + PLINE / 押し出し / 三角形）
- **5 角形以上**: `_ear_clip()` で耳刈り法。「耳」＝凸な頂点で、その両隣を結んだ三角形に
  他の頂点が入らないもの。これを 1 つずつ切り落とすので**凹んだ多角形でも正しく分割できる**。
  閉じたポリラインで面を描くと 5 角形以上が普通に来る（`test2.dxf` は 9 角形）
- **分割の妥当性チェック**: `polygon_area()`（靴ひも公式に相当）と三角形の合計面積を
  `_area_mismatch()` で照合する。自己交差した多角形などで破綻すると誤差が出るので検出できる
- 縮退面（`|n| < 1e-12`）は `face_normal()` が None を返すので捨てて件数を記録

結果は `DxfModel.polygon_notes`（ねじれた四角形の枚数・最大ねじれ量・対角線変更の枚数・
耳刈り法の枚数・最大面積誤差・分割失敗の枚数）に入る。

**単位換算**: ヘッダ `$INSUNITS` のコード（4=mm, 6=m など、`INSUNITS_TO_METER` に 18 種）から
m へ換算する。`unit='mm'` / `unit=0.001` のような明示指定が優先される
（`$INSUNITS=0` の unitless 対策）。

**法線の向き**: 面は片側だけ反射する（`v·n < 0` のときのみ衝突と判定）。したがって
**法線は「音が通る空気側」を向く**のが作図ルール（室の外殻は内向き、室内の物体は外向き、
両面反射させたいものは厚みを持たせる）。**この正解を持っているのは CAD モデル自身**なので、
既定は `'cad'`（そのまま使う）。
また面の片側性により**閉じた室でなくても計算できる**（一面反射の検証など）。

| 値 | 挙動 |
|---|---|
| `'cad'`（既定） | CAD の巻き順をそのまま使う |
| `'flip'` | 全反転。**元コード 276行 `ynnmrev='y'` に相当** |
| `'shells'` | シェル単位で空気側へ揃える（外殻は内向き、内側は外向き）。巻き順が一貫していなければ補正を中止 |
| `'inward'` | **面ごとにレイの偶奇で室内側へ揃える**（2026-08-14 追加。下記） |

⚠ かつてあった `'auto'` / `'toward'` / `'away'` / `'outward'` は**廃止**（`ValueError`）。
法線を音源方向や重心方向へ面ごとに向ける方式は、**凸凹の壁や宙に浮いた家具で破綻する**ため。

**`'inward'`（`orient_inward()`）** は 2026-08-14 に、実務の CAD データ（`JR\研修室.dxf`）で
**床は上向き・天井も上向き・壁はバラバラ**という状態に遭遇して追加した。
CAD で面を 1 枚ずつ描くと法線は巻き順と押し出し方向で決まるので、意識しないとこうなる。
`'shells'` は面のつながり（巻き順の一貫性）を要求するため、こういう「板の寄せ集め」には効かない。

判定は**レイの偶奇**による。閉じた面に囲まれた領域の内側から外へレイを飛ばすと境界を
必ず**奇数回**横切る。そこで面の重心を法線側へわずかに浮かせた点から飛ばし、
交差回数が奇数なら「法線側が室内」＝そのまま、偶数なら反転する。
辺や頂点をかすめたときの数え間違いを避けるため、方向を 9 本ばらまいて**多数決**を取る
（固定シードなので同じモデルなら毎回同じ結果）。交差判定は Möller–Trumbore で、
**平面の法線を使わないので CAD の巻き順に左右されない**。
判定が割れた面があれば `summary()` の「法線の向き」に本数が出る。

**OCS（オブジェクト座標系）**: LWPOLYLINE のような平面図形は、頂点を**その図形が乗る平面上の
2 次元座標**で持っている。押し出し方向（グループコード 210/220/230）が Z なら OCS = WCS だが、
**鉛直な壁は押し出し方向が水平**になるため変換が要る。`ocs_axes()` / `ocs_to_wcs()` が
DXF 仕様の **Arbitrary Axis Algorithm** で変換する（軸の取り方は仕様で決まっていて任意性はない）。
2026-08-14 まで未対応で、該当する面をまるごと読み飛ばしていた（`JR\研修室.dxf` で壁 19 枚が消えていた）。

**診断関数**（GUI から法線を調整するための土台。TODO G-8）:

| 関数 | 内容 |
|---|---|
| `open_edge_count()` | 開いた辺（三角形 1 枚にしか属さない辺）の本数。0 なら閉じている |
| `winding_is_consistent()` | 同じ有向辺が 2 回現れないかで巻き順の一貫性を判定 |
| `mesh_shells()` | 辺の共有で連結成分（シェル）に分割 |
| `analyse_shells()` | シェルごとに 閉/開・体積・法線の向き（inward/outward）・外殻かどうかを返す |
| `signed_volume()` | 閉じたシェルの法線の向き判定に使う（V>0 で外向き） |

結果は `DxfModel.shells` / `.winding_consistent` / `.is_closed` / `.open_edges` / `.volume`
に入り、`summary()` がシェルごとに「OK」「★要確認（outward が空気側）」まで表示する。

**吸音率**: レイヤ名を材料の識別子として `absorption_table`（dict または CSV パス）と突き合わせる。
引く順序は **① レイヤ名と完全一致 → ② レイヤ名の先頭の数字を材料 ID とみなす**
（`layer_number()`。`01__研修室_床` → ID `1`。先頭のゼロは落とす）。
②は実務の作図で「**レイヤ名の先頭 2 桁 ＝ 吸音率表の ID**」という運用があったため 2026-08-14 に追加。
どのレイヤがどの材料になったかは `DxfModel.layer_materials` に入り、`summary()` の
`レイヤ→材料` 行に出る（`AbsorptionTable.names` を持たせてあるので**ID で引いても材料名が言える**）。
未登録のレイヤは既定値（0.1）を使い、レイヤ名を列挙して警告する。
`read_absorption_csv()` は 2 形式を自動判別する。

| 形式 | 列 | 備考 |
|---|---|---|
| (A) 元コード付属 `absorption.csv` | `ID, 材料名, a1〜a6` | **ID と材料名の両方をキーに登録**するのでレイヤ名がどちらでも引ける。CP932 なので UTF-8 → CP932 → latin-1 の順にデコードを試す |
| (B) `data/absorption_sample.csv` | `材料名, a1〜a6` | 2 列目が数値かどうかで (A) と判別 |

`if __name__ == "__main__":` でリポジトリ直下の `test.dxf` を読むテストが走る。

### view_model.py

読み込んだモデルを 3D 表示するビューア。移植元のない**新規モジュール**。

```python
view(dxf_path, out_path=None, absorption=None, unit=None,
     orient_normals="cad", open_browser=True) -> (out_path, DxfModel)
export_html(model, out_path, title="", subtitle="") -> out_path
build_payload(model, normal_ratio=0.06) -> dict     # HTML に埋め込む JSON
```

コマンドラインからも使える。

```
cd geosim
python view_model.py ..\test2.dxf --absorption ..\absorption.csv
```

**自己完結した HTML（WebGL）を書き出してブラウザで開く方式**。作った当初この環境に
matplotlib / pyvista が入っておらず（`tkinter` のみ）、`pip install` を前提にしたく
なかったため。**2026-08-14 に依存ライブラリを入れた後も残してある**。理由は、
①相手に環境構築を求めずにモデルを共有できる、②将来 GUI を Web ベースにするなら
そのまま土台になる、から。ネイティブウィンドウ版は `view_model_gui.py`（後述）。

★★**三角形の辺は描かない。計算で使う同一平面パッチの外周だけを描く**（2026-09-24
ユーザー指摘「計算上三角形要素で見てないのであれば，三角形要素の表示はやめてほしい。
計算をこのモデルで行っていると勘違いしてしまいます」）。パッチの割り方は
**本計算と同じ `mesh_method.coplanar_patches`**（同一平面＋連結＋同じ材料＋同じ向き）。
法線の矢印もパッチごとに 1 本（根元はいちばん大きい三角形の重心。パッチの重心は
L 字・ドーナツで面の外に出る）。レイヤ欄の数と概要も**面（パッチ）の数**にして、
三角形の枚数・形の行は出さない。塗りは WebGL の都合で三角形のまま（見た目には出ない）。
テスト [61]。

★**`view_model_gui` / `face_editor` も同じ扱い**（2026-09-24 ユーザー指摘
「GUI の結果画面も三角形の表示になってないか確認して」）。辺は 2026-08-24 に
消してあったが、**法線の矢印が三角形ごとに立っていた**ので分割が見えていた。
`build_plotter` は `calculation_patches()`（＝`coplanar_patches`）で割り、外周
（`patch_outline_segments(labels=…)`）と矢印（`patch_normal_arrows`）を
パッチ単位で描く。以前の外周は `coplanar_groups`（1°/1 mm・向きを区別しない）で、
計算（0.1°/0.1 mm・向き別）と区切りが食い違いえた。`face_editor` は選択の単位＝
面グループごとに 1 本（`_arrow_faces`。グループ内で向き・色が違えば別に立てる）。
根元は共通の `mesh_method.anchor_faces`。三角形ごとの `normal_arrows` は参照実装として残す。

★**キャンバスには `min-width:0; min-height:0` が要る**（2026-09-24。不具合報告 ㉓）。
キャンバスはフレックスの子で、描くたびに `canvas.width = clientWidth × devicePixelRatio`
と**実寸を書き換える**。フレックスの子の既定の最小幅（`min-width:auto`）は
中身の大きさ＝キャンバスの実寸になるので、**ウィンドウを狭めても縮めず**、
右の操作パネル（幅 300 px）を画面の外へ押し出していた
（広い画面で開いてから狭い画面へ移す・ウィンドウを縮めると起きる。
表示倍率が 100% を超えると実寸が CSS の幅より大きくなるので確実に起きる）。

表示するもの:

| 要素 | 表現 |
|---|---|
| 三角形要素 | 面 + **辺を描く**ので分割が見える |
| 法線 | 重心から伸びる矢印（矢じり付き。長さはモデル対角の 6%） |
| **法線の向き** | **裏側（法線と反対から見ている側）を赤で塗る**。音線が通り抜ける側が一目で分かる |
| レイヤ | 色分け + 表示/非表示の切り替え |
| 音源・受音点 | 赤 / 青の点 |
| 読み込み結果 | `DxfModel.summary()` をパネルに表示 |

操作: ドラッグで回転、ホイールで拡大縮小、右ドラッグ（または Shift+ドラッグ）で平行移動、
視点プリセット（等角 / 上 / 正面 / 側面）。

実装上の要点:

- 表裏の判定は `gl_FrontFacing`（頂点の巻き順）ではなく**保持している法線と視線の内積**で行う。
  読み込み側は巻き順を変えずに法線だけ反転することがあるため
- **不透明度をレイヤごとに変えられる**（2026-08-14 追加、`add_opacity_control`）。
  左の縦スライダで設定、`Tab` で対象を切替（すべて ↔ 各レイヤ）、`m` でモデル表示 ON/OFF。
  起動時に決めるなら `--opacity`（全体）と `--layer-opacity "1=0.6,2=0.05"`（レイヤ別）。
  「壁だけ薄くして中の様子を見る」「床は残す」といった見方をするため。
  ※ 左上のチェックボックスは**表示のオンオフ**で、不透明度とは別物。
  ※ pyvista の `add_slider_widget` は**生成時にコールバックを 1 回呼ぶ**ので、
    そのまま作るとレイヤ別に指定した値が全部スライダの初期値で上書きされる。
    `ready` フラグでその 1 回を無視している。
- レイヤの表示切り替えは、**頂点をレイヤ順に並べて描画範囲を飛ばす**方式。
  シェーダで uniform 配列を動的インデックスする実装は GLSL ES の移植性に不安があるため避けた
- 「裏向きの面を描かない」（`cbCull`。2026-12-11）：法線が視点と逆を向く面をシェーダで捨てる。
  法線が室内向きの閉じたモデルなら、外から見た手前の壁が消えて中のレイヤを確かめられる。既定は切（表裏の色分けを見るのが本来の用途のため）
- 通り芯と初期状態（2026-12-11）：`export_html(axis_lines=, defaults=)`／`view_model.py --axis-lines 通り芯.json --hide-normals --cull-back`。
- レイヤの色の指定（2026-12-11）：`export_html(layer_colors=)`／`view_model.py --layer-colors 色.json`（`{"レイヤ名": "#RRGGBB"}`。無いレイヤは従来どおり順に配る）。
  通り芯は `{"x": {名前: 座標}, "y": {...}}`（m）で渡し、線は手前の面に隠さず、名前は画面に重ねた文字で出す（「通り芯」のチェックで切り替え）。
  渡さなければ従来どおり（既定の見た目は変えていない）。
- 出力 HTML（`*_view.html`）は `view_model.py` で再生成できるので `.gitignore` で除外

### view_model_gui.py

同じモデルを **PyVista（VTK）のネイティブウィンドウ**で表示するビューア。
移植元のない**新規モジュール**（2026-08-14）。

```python
view(dxf_path, absorption=None, unit=None, orient_normals="cad",
     screenshot=None, show_normals=True) -> DxfModel
build_plotter(model, title=..., off_screen=False, show_normals=True,
              normal_ratio=0.06, window_size=(1280, 860)) -> pv.Plotter
triangles_to_polydata(triangles) -> pv.PolyData
normal_arrows(poly, length) -> pv.PolyData
japanese_font() -> str | None
```

```
cd geosim
python view_model_gui.py ..\test.dxf --absorption ..\absorption.csv
python view_model_gui.py ..\test.dxf --screenshot shot.png   # ウィンドウを開かず画像だけ
```

表示内容は HTML 版と同じ（三角形要素・法線矢印・裏面を赤・レイヤ色分けと表示切り替え・
音源/受音点・`summary()`）。色は `view_model.LAYER_PALETTE` を import して共有しているので
2 つのビューアで見え方が揃う。

操作: ドラッグで回転、ホイールで拡大縮小、中ドラッグで平行移動、
`z`/`x`/`c`/`v` で上/正面/横/等角、`n` で法線矢印、`w`/`s` でワイヤフレーム/面（VTK 既定）、
`r` で視点リセット、`q` で終了。

実装上の要点:

- **巻き順を `t.normal` に合わせ直してから PolyData を作る**（`triangles_to_polydata`）。
  `read_dxffile` の `orient_normals='flip'` / `'shells'` は**法線だけを反転**して頂点順序を
  触らないため、そのまま渡すと VTK の表裏判定がモデルの法線と食い違う。揃えておけば
  VTK の `backface_params` に裏面を赤で塗らせるだけで「法線の向きの確認」が成立する
  （HTML 版が法線と視線の内積で自前判定しているのと目的は同じ、手段が違う）
- VTK の既定フォントは日本語を持たないので、`japanese_font()` で Windows 標準の
  日本語フォント（meiryo.ttc など）を探して `add_text(font_file=...)` に渡す。
  これをしないとレイヤ名（＝吸音材名）が豆腐になる
- チェックボックスウィジェットは interactor が要るので **`off_screen=True` では追加しない**
- `--screenshot` は off-screen レンダリング。**表示を自動で検証できる**ようにするためのもの
  （実際 `test.dxf` は法線内向きなので外から見ると全面が赤くなる、で確認した）

**どちらのビューアを使うか**

| | view_model.py（HTML） | view_model_gui.py（PyVista） |
|---|---|---|
| 依存 | なし | pyvista + vtk |
| 共有 | HTML を渡すだけ | 相手にも環境構築が要る |
| Python から操作 | しにくい | しやすい（Plotter を触れる） |
| 発展先 | Web ベース GUI | 音線・音粒子の重ね描き（G-1/G-2）、デスクトップ GUI（G-7） |

### view_rays.py

音線と音粒子の可視化（出力① G-1 / 出力② G-2）。移植元のない**新規モジュール**（2026-08-14）。
`ray_recorder.RayRecorder` が保存した npz を読み、`view_model_gui` のモデル表示に重ねる。
新しい記録は抽出方式（全記録・無作為抽出）を表示し、旧形式は保存された間隔を表示する。

```python
RayLog(npz_path)                       # 軌跡データの読み込みと前処理
    .selection(received_only, max_rays)         # 描く音線を選ぶ
    .line_polydata(index, colour, max_reflection)   # ① 折れ線
    .positions_at(time, index)                  # ② 任意時刻の粒子位置（一括）
    .energy_at(time, index, band)
add_rays(plotter, raylog, ...)         # ① 音線を描く
ParticleAnimation / animate(...)       # ② アニメーション
save_movie(raylog, model, "out.gif")   # ② GIF に書き出す
view(dxf, raylog, mode="rays"|"particles", ...)
```

```
cd geosim
python view_rays.py ..\test.dxf ..\結果\test_raylog.npz --received-only --max-reflection 3
python view_rays.py ..\test.dxf ..\結果\test_raylog.npz --mode particles
python view_rays.py ..\test.dxf ..\結果\test_raylog.npz --mode particles --movie 広がり.gif
```

**① 音線（`--mode rays`）**

反射経路を折れ線で描く。点ごとにスカラーを持たせるので、1 本の線の中で色が変わる。
`--color` で `energy`（バンド平均の dB）/ `time` / `reflection` / `ray` を選ぶ。
★`time` は**反転した配色**（`plasma_r`。0 s に近いほど黄色。2026-09-24 ユーザー要望・不具合報告 ㉔）。
初期反射を読む画面なので早い音を明るくし、`energy` の「強いほど黄色」と向きをそろえた。
虚音源（`view_images.COLOUR_CMAP`）の `time` も同じ向き（`cividis_r`）。
受音した経路は太い黄色で重ね描きする（`--received-only` のときは全部が受音経路なので出さない）。

> **`--max-reflection` は「その回数までで折れ線を打ち切る」動作**。
> 「その回数以下の音線だけ残す」ではない。閉じた室では全音線が上限まで反射するので、
> 絞り込みでは何も残らない。初期反射だけを見たいときに使う。

> **`--max-rays` の既定は 80**。多すぎると線が重なって何も読めなくなる。
> 画面では固定シードで並べ替えた候補から表示本数ぶんを選ぶ。本数を増やすと表示済みの音線が残る。

**② 音粒子（`--mode particles`）**

離散化時間ごとに粒子が飛ぶ様子を見る。色はエネルギー [dB]。
`スペース` 再生/停止、`←` `→` コマ送り、`Home` 先頭、下のスライダで時刻指定。

実装上の要点:

- **再生は VTK のタイマーではなく自前のループで回す**（`run_animation`）。
  最初は `Plotter.add_timer_event()` を使ったが**発火しなかった**
  （20 回 × 50 ms なら 1 秒で終わるはずが 60 秒経っても 0 回）。
  VTK の `CreateRepeatingTimer` は interactor の初期化後でないと効かないが、
  pyvista の API は `show()` より前に呼ぶ形になっているためと思われる。
  症状は「コマ送りは効くのに再生されない」。
  `show(interactive_update=True)` で非ブロッキング表示にして
  こちらから `update()` を呼ぶ方式に変えたら確実に動いた（45 コマ 1.5 秒）
- **任意時刻の粒子位置を全音線ぶんまとめて計算する**（`positions_at`）。
  可変長の軌跡を「行ごとに揃えた 2 次元配列（末尾を +inf で埋める）」に直しておくと、
  `(距離 <= d) の個数 - 1` で区間の添字が求まり、音線ごとの `searchsorted` が要らない。
  `RayTrajectory.position_at()` を毎フレーム本数分呼ぶより速く、結果は一致する（テスト済み）
- **点群は 1 つの actor にまとめる**。音線ごとに actor を作ると本数分の描画呼び出しになる
- 粒子数はフレームごとに変わるので、`points` だけでなく**頂点セル（`verts`）も作り直す**。
  座標だけ差し替えると古いセル（最初の 1 点）しか描かれない
- 動画は追加の依存を増やさず、コマを画像として集めて **Pillow で GIF** にする
  （Pillow は matplotlib の依存で既に入っている）
- カラーバーとスライダの見出しは VTK の既定フォントで描かれるため**日本語が出せない**。
  ここだけ英字にしてある（本文側は日本語フォントを指定している）

### loop_reflectionmesh.py

```python
loop(soundsource_point, receiver_point, soundray_list, nref, mesh, sphere_radius,
     recorder=None) -> list[list[int]]   # 受音した経路ごとの反射面ID履歴（先頭要素は -1）
```
音線追跡の本体（元コード 524〜717 行）。3 重ループ構造:

```
for 音線 i:                       # 元コード 527行 do i = 1, nray
    履歴初期化（先頭に番兵 -1）
    for 反射回数 k in range(nref+1):   # 元コード 545行 do k = 0, nref（k=0 が直接音の区間）
        音線を正規化
        collision / min_distance を初期化   ← 面ループの「外」
        for 面 j:                 # 元コード 576行 do j = 1, sfcount
            collision_distance() で衝突判定 → 最寄り面 mesh_nearestid を更新
        受音球判定 inside_sphere()
        if 受音: 履歴のコピーを 2 次元リストへ保存      # ★壁ID追記より前
        if 衝突なし: break
        履歴に壁 ID を追記                             # ★無条件
        交点を算出 → 基点を移動 → 反射ベクトルを生成
```

**2026-08-12 に traceff の扱いを確定し、全面的に書き直した**（詳細は `docs/技術説明書.md` 5.8 節）。

修正点:

| # | 修正前 | 修正後 |
|---|---|---|
| A-1 | 2 次元リストへの append が反射ループ毎周・同一リスト参照 | 受音時のみ `list()` でコピーして append |
| A-2 | `if inside:` の中でのみ壁 ID を追記 | `if collision:` で**無条件に**追記（受音とは独立） |
| A-3 | 面ループ内で `soundray_comesfrom` を上書き | 面ループは判定のみ。交点算出は最寄り面確定後に 1 回 |
| A-4 | `collision` を面ループ**内**で初期化（最後の面の結果しか残らない） | 面ループの**外**で初期化 |
| A-5 | 不要な `from numpy.ma.core import count` | 削除 |
| A-7 | `for k in range(nref)` | `range(nref + 1)`（元コード `do k = 0, nref` は nref+1 周） |
| A-8 | — | 可視化用の `recorder` フックを追加 |

⚠ 戻り値の各履歴の**先頭要素は番兵 `-1`** で面 ID ではない（元コード `tractmp(0) = -1`）。
反射回数 = `len(history) - 1`。下流で `mesh[history[k]]` とすると `-1` が最後の面を指すので注意
（TODO A-9 で扱いを再検討予定）。

### ray_recorder.py

可視化用の音線軌跡レコーダ。移植元のない**新規モジュール**（`docs/出力・可視化方針.md` 参照）。

```python
class RayRecorder(total_rays, max_rays=2000, sound_velocity=343.0,
                  band_number=6, record_energy=True)
class RayTrajectory   # 音線 1 本分の軌跡
```

`loop()` に `recorder=` で渡すと、間引いた音線について
**節点座標・累積距離・反射面 ID・バンド別エネルギー・受音イベント・終了理由**を記録する。
本線（受音経路の反射面 ID 列）とは別チャンネルで、`recorder=None` なら一切動かない。

- 受音しなかった音線も記録する（音の広がりを見るのが目的のため）
- 上限 `max_rays` を超えるときは、固定シードで上限本数を重複なく無作為抽出する。追跡では記録対象を配列で一括判定する。
- NPZ の `selection` に抽出方式を保存する。無作為抽出時の `stride` は互換用の概算値。
- `traj.times(c)` で到達時刻、`traj.position_at(t, c)` で任意時刻の音粒子位置（線形補間）
- `recorder.save_npz(path)` で保存（可変長なので連結＋オフセット方式）

### loop_deleteredundancy.py

```python
delete(reflectionhistory_redundancy: list[list[int]]) -> list[list[int]]
```
反射履歴の重複経路削除（元コード 721〜841 行）。

**2026-08-12 に元コードの意図を確定**（それまで「何をしているか分からない」とコメントされていた）:

- `traceffn(i)`（721〜741 行）は、固定長配列 `traceff` の各行を先頭から走査して最初の 0 の位置を探し、
  **その経路の有効反射回数（＝行の実質的な長さ）**を求めている。
  Python のリストは可変長なので `len()` がそのまま相当し、この処理自体が不要。
- その後の「反射回数でソート → 切替点探索 → 同一反射回数内で総当たり比較」は、
  **「反射回数が違えば絶対に重複しない」ことを使って比較対象を絞る高速化**。
  Python では tuple 化してハッシュで一括除去すれば同じ結果が O(n) で得られる。

実装は `list → tuple → dict.fromkeys → list`。**`set` ではなく `dict.fromkeys` を使うのは
入力順を保って結果を決定的にするため**（`set` だと実行のたびに順序が変わり、
結果の突き合わせやデバッグがしづらい）。毎回数百行を吐いていたデバッグ print も削除した。

### loop_noredundancy.py

虚音源法バックトレース（元コード 876〜1134 行）。**2026-08-14 に全面書き直し**。

```python
loop(soundsource_point, receiver_point, reflectionmeshid_history, mesh,
     sound_velocity=340.0, band_number=None, filename=None, verbose=True) -> PulseList
backtrace_path(soundsource_point, receiver_point, wall_ids, mesh,
               band_number, sound_velocity) -> dict | None
image_sources(soundsource_point, wall_ids, mesh) -> ndarray (n+1, 3)
```

処理:

```
for 非重複経路 i:
    反射履歴に沿って虚音源列 isrc(k) を鏡像で順次生成      # 元コード 900〜926行
    受音点から最終虚音源へ向けて逆向きに追跡:              # 元コード 948行 do k = ktmp, 0, -1
        各段で最寄り面を探索し、履歴の面と一致するか検証   # 違えば却下
        一致すれば energy_decay() でバンド別エネルギーを減衰、基点と音線を更新
        k=0 で遮蔽チェック（音源より手前に壁があれば却下）
    通れば「反射回数, 到来時刻, 到来方向, バンド別エネルギー」を記録
```

**`PulseList`**（元コード 1080 行の 11 列出力に対応）

| 属性 | 形状 | 元コード | 内容 |
|---|---|---|---|
| `reflection_count` | (n,) | ktmp | 反射回数 |
| `time` | (n,) | rtime | 到来時刻 [s] |
| `distance` | (n,) | — | 経路長 [m] |
| `direction` | (n,3) | -vtgt | 到来方向の**単位ベクトル**（受音点→虚音源） |
| `energy` | (n,6) | enertmp | バンド別エネルギー |

元コードの `-vtgt` は正規化されておらず長さが経路長そのものなので、「方向」と「距離」が
1 列に混ざっていた。分けておくと**出力⑤（伝搬方向の可視化）にそのまま使える**。
`direction * distance` が元コードの `-vtgt` に一致する。

**元コードとの相違点：鏡像の式に abs() を使わない**

元コード 911 行は面までの距離に `abs()` を掛けている。

```
temp = |n・p + d| / |n|          →  isrc(k) = isrc(k-1) - 2 * temp * n
```

鏡像の正しい式は符号付きで `p - 2 (n・p + d)/|n|^2 * n`。両者が一致するのは
p が面の**表側**（n・p + d > 0）にあるときだけで、裏側の虚音源に abs() を使うと
面を跨がずに**遠ざかる方向へ動いてしまう**。凸な部屋なら実害は出にくいが、
凹んだ形状や法線を反転させたモデルでは崩れるので、符号付きで実装した。

**検証**（2026-08-14、test.dxf = 2×3×1 m 直方体）

| 項目 | 結果 |
|---|---|
| 直接音の距離 | 解析解と**誤差 0.000e+00** |
| 1 次反射 6 本（6 面ぶんちょうど） | 全て解析解と**誤差 0.000e+00** |
| 2 次反射 18 本 | 全て虚音源の解析距離と一致 |
| 到来方向 | 受音点→音源の単位ベクトルと一致 |
| エネルギー | 入射角と吸音率から手計算した \|R(θ)\|² と**誤差 0.000e+00** |

### impulse.py

パルス列 → インパルス応答の合成（元コード make_ipls_freq_monaural_fortran.f90 全体）。
**2026-08-14 に全面書き直し**。

```python
impulse_response_from_pulses(filename, pulses, sound_velocity=340.0, sampling_frequency=44100.0,
                 max_time=1.0, compensate_filter_delay=False, verbose=True) -> (t, ir)
impulse_response(time, energy6, ...) -> (t, ir)      # ファイル出力なし
```

| 関数 | 対応元コード | 処理 |
|---|---|---|
| `third_octave_bands()` | 46 行 | 1/3 オクターブ 32 バンドの**厳密**中心周波数（呼び値 16 Hz〜20 kHz ＝ 15.849〜19 953 Hz。2026-09-16 にベース 10 へ） |
| `airdamping_coefficient(mf)` | 47 行 | 空気吸収係数 `mair = 1.81e-8 * mf^1.57`（20℃・湿度 40%） |
| `expand_6_to_32(energy6)` | 94〜125 行 | **6 オクターブバンド → 32 バンドの展開表** |
| `apply_air_absorption(...)` | 127 行 | `E * exp(-mair * c0 * t)` |
| `transfer_function(...)` | 136〜143 行 | `Σ √E · e^(−j2πf·t) / (t·c0)` の重ね合わせ |
| `bandpass_edges(mf, fmax)` | 152〜154 行 | 各バンドの遮断周波数 `mf * 2^(±1/6)` |
| `filter_bandpass(numtaps, wmin, wmax)` | fir1_bandpass | ハミング窓付き FIR バンドパス |
| `extend_to_negative(hfp, nn)` | 173〜180 行 | 伝達関数を負の周波数へエルミート拡張 |
| `write_impulse_response(...)` | 232〜235 行 | 時間ベクトルを付けて CSV 出力 |

**周波数バンドは可変。既定 8 バンド（63〜8k Hz）**

63 Hz と 8 kHz を対象外にする運用もあるので 6 バンド（125〜4k Hz）でも動く。
オクターブ → 1/3 オクターブの割り当ては `band_mapping()` が
**対数軸で中心周波数が最も近いもの**を選ぶ規則で行う。
元コードは 6 バンド用の対応表を手書きしていた（94〜125 行）が、この規則は
**その表を完全に再現する**（テストで確認済み）。

**直したもの（E-3 / E-4 / E-7）**

| 箇所 | 旧実装 | 正 |
|---|---|---|
| ハミング窓 | `0.54 * 0.46 * cos(...)` | `0.54 + 0.46 * cos(...)` |
| 伝達関数の重ね合わせ | `transfer = transfer * ...`（積） | `+=`（和）。積だと初期値 0 に掛かり全部 0 になる |
| 空気吸収係数 | `(15.625*2)^(i/3)` かつスカラー代入 | `15.625 * 2^(i/3)` の配列 |
| 空気吸収の時刻 | `reflection_timing[i]`（i はバンド添字） | 全パルスの時刻ベクトル |
| バンド端 | `(mf*2)^(-1/6)`、指数に fmax が混入 | `mf * G^(∓1/6) / fmax`（G = 10^(3/10)。`absorption.band_edges`） |
| 負周波数の添字 | `transfer[j, nn-i+1]` | 0 始まりでは `hfp[nn - i]` |
| フィルタのタップ添字 | `n_shift = i - 1.0 - m`（1 始まり前提） | `k - m` |
| 逆 FFT | 呼ばずに合算していた | `np.fft.ifft` してから実部を合算 |
| `df` | `transfer_function` に渡っておらず未定義参照 | 引数で受け取る |

**信号処理は scipy に任せる（2026-08-14 の方針）**

元コードは Fortran で使えるライブラリが限られていたため FFT もフィルタも自作していた。
Python には scipy があるので、そこは既存ライブラリに任せる。

| 処理 | 元コード | 本実装 |
|---|---|---|
| FFT | 自作 Cooley-Tukey | `scipy.fft` の `rfft` / `irfft`（実数信号用） |
| バンドパス FIR | 自作 `fir1_bandpass` | `scipy.signal.firwin(..., scale=False)` |
| 負の周波数への拡張 | 手動でエルミート対称に詰める | **不要**（`irfft` が前提として持っている） |
| 畳み込み | 巡回畳み込み（長さ nn） | ゼロ詰めして**線形畳み込み** |
| フィルタ長 | nn = 131072（遅れ 1.49 秒） | 既定 8192（遅れ 93 ms、出力からは除去済み） |

`scale=False` が要点。scipy は既定で通過域ゲインを 1 に正規化するが、それをすると
**バンドを足し合わせたときに平坦にならない**。元コードの `fir1_bandpass` は正規化していない。
両者が**相対誤差 1e-16 で一致する**ことをテストで確認している
（元コードの移植版は `_fir1_bandpass_fortran()` に比較用として残してある）。

**結果として、元コードにあった 1.49 秒の遅れは無くなった。**
出力されるインパルス応答は 0 秒が音の始まりで、長さは `max_time` そのもの。

**検証**（2026-08-14）

| 項目 | 結果 |
|---|---|
| `filter_bandpass` vs `scipy.signal.firwin` | 相対誤差 1e-16 |
| 32 バンドの総和（40 Hz〜15 kHz） | 振幅 1.0000（過不足なく全帯域を覆う） |
| 6→32 展開表 | 各オクターブ中心で期待どおり |
| 単一パルスのピーク位置 | 期待位置と**ずれ 0 サンプル** |
| 遅れ補正後のピーク時刻 | 10.0000 ms（入力どおり） |
| 距離減衰 | `1/(t·c0)` と誤差 1e-12 未満 |

### reverberation.py

インパルス応答 → 減衰曲線・残響時間（元コード ipls2rt_fortran.f90）。
移植元はあるが Python 側は**新規モジュール**（2026-08-14）。

```python
reverberation_time(time, ir, rt_filename=None, decay_filename=None,
                   frequencies=None, measures=None, method="butter",
                   band_width="1/1", fit="least_squares") -> dict
decay_curves(...) -> dict          # 保存なし
decay_measures(...) -> dict        # EDT / T20 / T30 をまとめて
curvature_percent(decay_db, dt, fit=...) -> float   # ISO 3382 の C
octave_bandpass(signal, centre_frequency, sampling_frequency, ...) -> ndarray
schroeder_integral(x) -> ndarray
```

**★減衰曲線の読み取りは ISO 3382 の最小二乗回帰**（2026-09-05）。
評価区間の全サンプルへ直線を当て、傾き a から `T = -60/a` を求める。

`fit='crossing'` を渡すと、**開始 dB と終了 dB を横切る 2 点の時刻差**という
元コード（`ipls2rt_fortran.f90` 134 行）のやり方になる。**参照実装として残してある**
（このリポジトリの流儀。元 Fortran との一致確認に使う）。ISO 準拠の数字には使わないこと。

| 減衰の形 | 回帰と 2 点法の差 |
|---|---|
| まっすぐ（合成した指数減衰） | 1 % 未満。**それ以前の数字が的外れだった訳ではない** |
| 曲がっている（`test.dxf` の 125 Hz） | **35.7 %**（0.135 s → 0.184 s） |

回帰にした実利は**適合の良し悪しが数値で出る**こと。
`ξ = 1000(1-r²)`（ISO 3382-2 の非線形性）が指標ごとに手に入る。

**`decay_measures()` が EDT / T20 / T30 を一度に返す**（2026-08-14）。
60 dB 減を厳密に見ることは実務でほとんど無く、減衰の直線部分を測って外挿するため。

| 指標 | 評価区間 | 性質 |
|---|---|---|
| **EDT** | 0 〜 -10 dB | 初期減衰時間。**聴感上の響きの短さに近い**。初期反射の密度を反映する |
| **T20** | -5 〜 -25 dB | 暗騒音が高い実測でも取りやすい |
| **T30** | -5 〜 -35 dB | 最も一般的（ISO 3382 の標準） |

減衰曲線は 1 回だけ作って評価区間を変えて読み取るので、`decay_curves` を 3 回呼ぶより速い。
戻り値の dict は `frequencies` / `time` / `decay` (nf, n) [dB] /
`measures` {名前: (nf,)} / `nonlinearity` {名前: (nf,)} ξ /
`fit` {名前: [適合の情報]} / `curvature` (nf,) [%] / `floor_db` (nf,) / `fit_method`。
`measures` 引数に `{名前: (開始dB, 終了dB)}` を渡せば評価区間を変えられる。

**★曲率は ISO 3382 の C = (T30/T20 - 1)×100**（2026-09-05 に修正）。
それ以前は「評価区間を半分にした値との食い違い」（-5〜-20 dB）を曲率と呼んでいたが、
これは ISO の C ではなく、実測で**偽警報**を出していた
（`test.dxf` の 2 kHz で ISO の C が +0.4 % なのに -11.8 % と出た）。
★C は**残響時間をどの区間で読んだかに依らない**（減衰曲線そのものの性質）ので、
`db_max` / `db_min` を変えても T20・T30 の区間で測る。

**★ISO 3382 の余裕**：評価区間の下端よりさらに 10 dB 下（T30 なら -45 dB）まで
減衰が見えていることを求める。実測では暗騒音の話だが、シミュレーションでは
**反射回数の打ち切り**と**インパルス応答長の打ち切り**が同じ役目の床を作る。
届いていないバンドは端末に知らせ、`decay_floor_db` として CSV にも残す。

★★**`decay_floor_db` は「崖の手前」を返す**（2026-09-20。不具合報告 ⑰。
ユーザー指摘「シミュレーションだとしても −100 もいくかな？」）。
それ以前は**曲線の最小値**だった。実測なら暗騒音が床を作るのでそれでよいが、
**シミュレーションには暗騒音が無い**ので、シュレーダー積分は応答の終端で
ゼロに向かい、**float64 の精度限界（−350 dB 前後）まで落ちるだけ**になる。
実案件（階段教室・63 Hz）では **−80 dB までは 3.5 秒かけて素直に落ちるのに、
そこから 1 秒足らずで −300 dB まで垂直に落ちていた**（最後のパルスの到来が 4.11 s）。

いまは**傾きが急変する点**を探す（`_decay_floor_db`）。

- 基準は「0 → `FLOOR_REFERENCE_DB`（−20 dB）まで落ちるのに要した平均の傾き」。
  その `FLOOR_SLOPE_FACTOR`（5）倍を超えた**最初の**点を崖の入口とする
- ★**「最後に緩やかだった点」を探してはいけない。**崖の先は数値の底で
  **平らになる**（傾き 0）ので、後ろから探すと底を拾ってしまう
- ★**基準の深さより手前は見ない**（立ち上がりの急降下を崖と取り違えないため）
- ★**崖が無ければ従来どおり最小値**（解析的な直線の減衰では意味が変わらない）
- ★★**副産物**：上の「ISO 3382 の余裕」の見張りはこの値を使うので、
  **最小値のままでは一度も出なかった**（−347 dB は常に −45 dB より下）

CSV（`rt.csv`）の行は `EDT_s` / `T20_s` / `T30_s` / `EDT_xi` / `T20_xi` / `T30_xi` /
`curvature_percent` / `decay_floor_db`。**区分付きの表にはしていない**——
`summary.py` が行の名前で拾う形なので、行を足すだけならまとめ表に手を入れずに済む。

**元コードとの相違点：巡回畳み込みの自作 FIR → Butterworth（scipy）** ★重要

元コードは FFT の掛け算だけで済ませているので**巡回畳み込み**になる。
バンドパスは左右対称な直線位相 FIR なので入力の立ち上がりより**前の時刻**から応答が始まり
（プリリンギング）、巡回畳み込みではそれが**バッファ末尾に回り込む**。
しかもタップ数 = nn なので回り込みはバッファの半分に及ぶ。
結果、減衰曲線の後半がまるごとプリリンギングで埋まり、Schroeder 積分に -20 dB 程度の
**床**ができて -35 dB まで落ちなくなる。

減衰率が既知の合成インパルス応答（指数減衰させた白色雑音）で確かめた結果:

| 方式 | T60 = 0.3 s | 0.5 s | 1.0 s |
|---|---|---|---|
| 巡回畳み込み（元コード, タップ数 = nn） | 算出不可 or 5.89 s | 算出不可 or 5.85 s | 5.77 s |
| 線形畳み込み FIR 4096（`method='fir'`） | 0.29〜0.34 s | 0.48〜0.52 s | 0.98〜1.02 s |
| **Butterworth 6 次（既定）** | **0.29〜0.33 s** | **0.47〜0.51 s** | **0.98〜1.02 s** |

既定は **`scipy.signal.butter` + `sosfilt`**。**IEC 61260**（オクターブフィルタの規格。
ISO 3382 の残響測定が前提にしている）は Butterworth 系なので実務に沿ううえ、
因果 IIR なので回り込みが構造的に起きず、計算量も桁違いに少ない。
FIR で処理したい場合は `method='fir'` を指定できる（精度は同等）。

誤差は**中央値 1.0〜1.9 %**。125 Hz で減衰が短いときだけ 10〜14 % 程度になるが、
これは帯域幅×減衰時間（BT 積）が小さいことによる手法の限界で ISO 3382 でも既知。

**統計残響式（2026-08-14 追加）**

```python
statistical_reverberation(mesh, volume, frequencies=None, atmosphere=None,
                          convert_to_random=True, include_air_absorption=True) -> dict
statistical_reverberation_from_model(model, **kwargs) -> dict | None
surface_summary(mesh, convert_to_random=True) -> dict
triangle_areas(mesh) -> ndarray
```

音線を飛ばさず、**室容積と各面の面積・吸音率だけ**から残響時間を出す。
共通の形は `T = 24 ln(10) V / (c A)`（係数は c=343 のとき 0.161）で、
等価吸音面積 A の作り方が 3 通りある。

| 式 | A | 向いている場面 |
|---|---|---|
| Sabine | `S·ᾱ` | 吸音率が小さいとき（〜0.2） |
| Eyring | `-S·ln(1-ᾱ)` | 吸音率が大きいとき |
| Eyring-Knudsen | `-S·ln(1-ᾱ) + 4mV` | Eyring に**空気吸収**を足したもの |

- ★**名前**：アイリングの式は `-S ln(1-ᾱ)` までで、**空気吸収 `4mV` を足した形は
  ヌードセンの寄与**（ユーザー指摘 2026-08-17。それまで空気吸収込みなのに
  `Eyring` と表示していた）。**2 つを別の列にしてある**ので、
  差がそのまま空気吸収の効きになる。表示名は `STATISTICAL_LABELS`
- ★**Sabine と Eyring には空気吸収を入れない。** 素の古典的な形にしておかないと、
  Eyring → Eyring-Knudsen の差が「空気吸収ぶん」にならない
- ★**Millington は落とした**（2026-08-17 ユーザー判断）。ミリントン・セッテの式は
  面ごとに対数を取るので **α→1 の面が 1 枚でもあると T→0** になり（開口が 1 つで
  残響ゼロ）、実務では使われない。研修室では中高域で Eyring-Knudsen の約半分に出ていた
- **閉じた室が前提**。`statistical_reverberation_from_model()` は
  `model.is_closed` を見て、開いていれば None を返して警告する
- **`Mesh` が持つ垂直入射吸音率を Paris の式で乱入射に変換してから使う**
  （`convert_to_random=True` が既定）。変換しないと残響時間が長く出る
- 空気吸収の項 `4mV` も `atmosphere` から入れる
- `procedure.py` は計算結果の T30 と並べて表示する

test.dxf での突き合わせ（音線 20000 本 / 反射 120 回）:

| 周波数 | T30（計算） | Sabine | Eyring | T30/Eyring |
|---|---|---|---|---|
| 63 Hz | 0.088 | 0.205 | 0.182 | 0.48 |
| 125 Hz | 0.150 | 0.191 | 0.168 | 0.89 |
| 500 Hz | 0.122 | 0.128 | 0.105 | 1.17 |
| 2000 Hz | 0.104 | 0.106 | 0.083 | 1.26 |
| 8000 Hz | 0.081 | 0.100 | 0.079 | 1.03 |

125 Hz 以上は 0.89〜1.26 で概ね合う。63 Hz が外れるのは帯域幅×減衰時間が
小さすぎる（BT ≒ 4）ためで、手法の限界。

**曲率（curvature）**

評価区間を半分にした推定値との食い違いを % で返す（ISO 3382 の C）。
0 に近ければ減衰が直線。**10 % を超えたら結果を疑う**。
`nref` が足りずに後部残響が途中で切れているときの検知に使える。
`procedure.py` 側でも「nref に達した経路がある」場合に警告を出している。

---

## Fortran 側との対応・未移植の機能

| 元コードの機能 | Python 側の状況 |
|---|---|
| 吸音率 CSV（absorption.csv）読み込み | 実装済（`read_absorption_csv()`。サンプル `data/absorption_sample.csv`） |
| DXF 形状読み込み・法線計算 | 実装済（`read_dxffile.py`。単位換算・法線向き自動判定・音源受音点の読み込みは元コードにない追加機能） |
| 有効経路カウント用の事前ループ（backtrace.f90 330〜515 行） | 不要（Python はリストの動的伸長で代替） |
| 音線追跡ループ | **実装済**（`loop_reflectionmesh.py`。音源も受音点も複数取れる） |
| クイックソート + 重複削除 | set 方式で代替済み（`loop_deleteredundancy.py`） |
| バックトレース + 受音リスト出力 | **実装済**（`loop_noredundancy.py`。解析解と一致。経路の束で回す版が本番、1 本ずつの版は参照実装） |
| インパルス応答合成（make_ipls_...f90） | **実装済**（`impulse.py`。scipy 化。時間領域 → FFT が既定で、式(2.67) をそのまま解く版は参照実装） |
| 残響時間算出（ipls2rt_fortran.f90） | **実装済**（`reverberation.py`。EDT / T20 / T30。帯域分割は Butterworth（IEC 61260）に変えた） |
| OpenMP 並列化 | Python 版は NumPy のベクトル化と複数プロセスで並列処理する。ワーカーの BLAS・OpenMP は 1 スレッドに制限する（`docs/高速化の説明.md`） |

**元コードから意図的に変えたところ**（変更前に `docs/` の該当節を読むこと）

| どこ | 何を変えたか | なぜ |
|---|---|---|
| `loop_noredundancy.image_sources` | 鏡像の距離に `abs()` を使わず符号付きにした | **判断待ち**。`docs/議論_鏡像の式のabs問題.md` |
| `reverberation` | 巡回畳み込みの自作 FIR → Butterworth（IEC 61260） | 元のやり方だと回り込みで減衰曲線に床ができ T30 が測れない |
| `impulse` | 信号処理を scipy に（`rfft`/`irfft`/`firwin`） | フィルタ長を実用的にした。**元コードにあった 1.49 秒の遅れは無い** |
| `atmosphere` | 音速と空気吸収を温度・湿度・気圧から計算（ISO 9613-1） | 定数・近似式では条件を変えられない |
| 交差判定 | **同一平面パッチ**単位・配列演算 | 速度 2.3〜3.0 倍＋**受音経路が 2.2 倍**（`docs/技術説明書.md` 5.4.1 節） |
| 容積 | 巻き順ではなく**法線**から（発散定理） | 巻き順が一貫しないモデルでも正しい（同 3.4 節） |
| 吸音材の指定 | レイヤ名そのものではなく**条件表（xlsx）**から | CAD を触らずに材料を差し替えるため（同 9.5.0 節） |

---

## GUI とプロジェクト（2026-08-15 新設）

**1 つのウィンドウで完結する GUI が最終形**だが、どんな情報が要るかがまだ固まっていないので、
いまは「必要なウィンドウをそのつど開く」形にしてある。
各ウィンドウは独立して呼べるので、統合するときは `app.py` を差し替えれば済む。

```
app.py  ──┬─→ setup_window.py   条件入力（tkinter。依存を増やさないため）
          ├─→ face_editor.py    面の確認・修正（法線と吸音材。PyVista）
          ├─→ face_builder.py   面の編集（面を張る・消す → 別名の DXF。PyVista）
          ├─→ run_project.py ──→ procedure.process()
          │                      └→ 結果 CSV ＋ plots.py で図 PNG
          └─→ view_rays.py      可視化（音線 ↔ 音粒子を Tab で切替）
```

### project.py ― プロジェクトの保存と読み込み

一度作った条件と結果を、あとから開き直せるようにするためのもの。
条件を JSON、結果を CSV、図を PNG で**プロジェクトフォルダに全部置く**。
CSV にしてあるのは Excel でそのまま開けるようにするため。

```
プロジェクトフォルダ/
  project.json          条件（DXF・吸音率・音線数・受音球・温度湿度…）
  normals.json          法線の反転指定（face_editor.py が書く）
  materials.json        面ごとの吸音材の割り当て（同上。レイヤで分けられないモデル用）
  条件表.xlsx           レイヤー名 → 材料番号（**CAD を触らずに材料を変える入力**）
                        シート「吸音率」＝材料一覧 ／ その他のシート＝条件 1 つ
                        （**シート名が条件名**になり結果ファイル名に入る）
  視点.json             画角（見る向き）と左パネルの数値・タブ（`view_camera.py`）
                        **条件を変えても同じ向きで見比べる**ための入力。
                        画面左の「画角を保存」「画角を読込」で出し入れする。
                        **名前を付けて何本でも**入る（`views`。昔の形も読める）
  結果/                 ← **受音点に依らないもの**は直下
    研修室_条件A_まとめ_残響時間.csv   全受音点 ＋ 平均 ＋ 理論値（summary.py）
    研修室_条件A_まとめ_明瞭度.csv     全受音点 ＋ 平均
    研修室_条件A_吸音率と理論値.csv    材料別の吸音率 → 平均吸音率 → 室の諸元 → 理論値
    研修室_条件A_raylog.npz            音線軌跡（可視化用）
    研修室_条件A_まとめ_音圧レベル.csv  帯域別 Lp（合計・A 特性・直接音・反射音）
    研修室_まとめ_条件比較.csv          **条件を横に並べた比較**（一括計算のとき）
    研修室_条件A_まとめ_STI.csv         STI と帯域別 MTI
    研修室_条件A_結果一式.xlsx          体裁用（グラフ付き。`workbook.py`）
    研修室_測定点.csv                   音源・受音点の座標と正面方位（**条件にも依らない**）
    研修室_条件A_計算情報.csv           使った PC と所要時間（GUI から回したとき）
    研修室_条件A_計算ログ.txt           計算中の画面のログ（同上）
    rec1/  研修室_条件A_{pulses,ir,rt,decay,clarity,spl,sti}.csv  ← **受音点ごと**
           研修室_経路.npz             経路の幾何（**条件をまたいで使い回す**。F-9）
    rec2/ …
  図/
    rec1/  研修室_条件A_{impulse_response,decay,reverberation,clarity,
                         absorption,pulses,direction,modes,mode_buildup}.png
    rec2/ …
    研修室_points.png                   測定点の配置（平面＋立面 2 方向。**条件に依らない**）
    画面/  画面から手で撮った画像・動画（`clear_results` で消えない）
```

★★**受音点に依らない結果は「1 点目の掃除」だけが消す**（2026-08-23 に直した）。
`clear_results()` は受音点ごとに呼ばれるので、`結果/` 直下まで毎回消していると
**1 点目が書いた『吸音率と理論値.csv』が 2 点目の掃除で消える**
（統計残響式は受音点に依らないので 2 点目以降は書き直されない）。

★**受音点ごとのものは `結果/recN/`、受音点に依らないものは `結果/` 直下**
（2026-08-21 にこの形へ。それまでは 1 点目だけ `結果/` 直下、2 点目以降が
`rec2/結果/` という不揃いな置き方だった）。

★**ファイル名の頭に「対象室＋条件名」を付ける**（2026-08-21 ユーザー要望）。
プロジェクト名（`name`。既定はフォルダ名）を `Project.prefixed()` が付ける。
結果は報告書やメールでフォルダの外へ出るので、`rt.csv` のままだと
どの室・どの条件か分からなくなる。**図（PNG）にも同じ頭を付ける。**

| メソッド | 役割 |
|---|---|
| `result_path(key)` | **書き出し先**。頭を付けた今の名前 |
| `result_candidates(key)` | 読める名前を探す順に返す（今の名前 → 頭なし → 昔の名前） |
| `existing_result_path(key)` | **読む先**。上のうち実在するもの。無ければ今の名前 |
| `figure_path(name)` | 図のパス（頭を付ける） |

`clear_results()` は `result_candidates()` を全部消す。**昔の名前のファイルが
残っていると今回の結果と並んでしまう**ため。

★★**図（PNG）は「いまの条件のもの」だけ消す**（`owns_figure`。2026-09-18。
不具合報告 ⑭）。それまでは図フォルダの PNG を**名前も見ずに全部消していた**ので、
条件ごとの CSV は残るのに**図だけ最後に回した条件のものしか残らなかった**
（一括実行では途中の条件の図が全滅する。実案件の階段教室で、条件を 1 つ
回すたびに前の条件の図が 110 枚消えた）。

ファイル名の頭を付けるようにした 2026-08-21 の時点で「古い条件のファイルが
混ざる」問題は**名前で解決している**ので、まとめて消す必要はもう無い。

| ファイル名（条件1 を回すとき） | どうするか |
|---|---|
| `階段教室_条件1_decay.png` | **消す**（いまの条件） |
| `階段教室_条件0_decay.png` | **残す**（別の条件） |
| `階段教室_points.png` | **残す**（条件に依らない図。毎回書き直される） |
| `decay.png` | **消す**（頭を付ける前の図） |

★`file_prefix` が空（対象室名も条件名も無い）のときは**従来どおり全部消す**。
判定は結果 CSV 側（`name_candidates`）と同じ「対象室名＋条件名」の考え方。
テストは `test_project()`（実案件と同じ 121 枚を並べて、条件1 の掃除で
11 枚だけが消えることを確認している）。

#### 『吸音率と理論値.csv』（`write_room_csv` / `read_room_csv`）

元は `rt_statistical.csv`（統計残響式）と `surface.csv`（材料別の面積・吸音率）に
分かれていたが、**どちらも受音点に依らない室の性質**で、見るときは
「材料の吸音率 → 平均吸音率 → 理論値」と続けて追うので 1 枚にした
（2026-08-21 ユーザー要望。並び順もユーザー指定）。

```
区分,項目,面積_m2,63,125,…
材料別の吸音率,コンクリート,120.5,0.02,…     ← 材料ごとの α（乱入射に変換したあと）
材料別の吸音率,吸音板,45.0,0.15,…
平均吸音率,平均吸音率,340.2,0.153,…         ← ᾱ = Σ Sᵢαᵢ / S（面積で重み付け）
平均吸音率,等価吸音面積_m2,,52.1,…          ← A = S・ᾱ
平均吸音率,空気吸収_4mV_m2,,0.0,…
室の諸元,容積_m3,3490.4,                    ← ★周波数に依らない（3 列目だけ）
室の諸元,総表面積_m2,3031.9,
室の諸元,平均自由行程_4V/S_m,4.60,
残響時間理論値,sabine_s,,1.91,…
残響時間理論値,eyring_s,,…
残響時間理論値,eyring_knudsen_s,,…
```

★★**「室の諸元」は 2026-09-18 に足した**（ユーザー要望「容積も行を足しておいて」）。
統計残響式は容積で決まる（`T = 0.161 V / A`）のに、**容積が結果のどこにも
残っていなかった**ので、理論値を後から検算できなかった
（実案件で諸元を別に作るはめになった）。**理論値の直前**に置いて、
表を上から ᾱ → A → V → T と読めるようにしてある。
値は `statistical` が最初から持っているもので、計算は増えない。

検算（テスト）：表の `容積_m3` と `等価吸音面積_m2` から `0.161 V / A` を出すと
`sabine_s` に一致する。★定数は丸めた 0.161 ではなく**音速から出る 24ln10/c**
（20℃ で 0.1607）なので 0.2% ほどずれる。

**周波数は横**（`table.py` の共通ルール）。1 行の意味が区分ごとに変わるので
`write_frequency_table` は使わず、1 列目に区分を立てて書く。
等価吸音面積を並べているのは、理論値が `T = 24 ln10 · V /(c·A)` の A から
出ていることを表の中で追えるようにするため。

読むのは `read_room_csv()`。**1 枚にまとめる前の 2 ファイルも読める**
（`_load_legacy_room`。作り直す前のプロジェクトを開き直せるように）。

- DXF と吸音率 CSV は**プロジェクトフォルダからの相対パスで持つ**
  （フォルダごと別の端末へ移してもそのまま開ける）。外にあるものは絶対パスのまま
- `DEFAULTS` に無いキーは保存されない。**新しい計算条件を足したらここにも足すこと**
- `normals.json` / `materials.json` は**書いたときの DXF と面数を控えてある**。
  食い違ったら使わずに知らせる（黙って間違った面を反転・差し替えしないため）
- `materials.json` は「**材料名 → 面番号の配列**」で持つ。逆向きより短く、
  人が開いたときに「どの材料をどこに貼ったか」が読み取れる

### 同一平面パッチ単位の交差判定（F-4。2026-08-19）

**三角形に割るのは「ねじれのない面」を保証するためであって、判定の都合ではない**
（ユーザー指摘）。同一平面に並んだ三角形は、まとめて 1 枚の多角形として判定してよい。

`mesh_method.PatchArrays` を新設し、`collision_arrays()` が既定でこれを返すようにした。
`FaceArrays` は残してある（一致確認の基準）。

#### パッチの作り方（`coplanar_patches`）

同一平面・辺で連結（`read_dxffile.coplanar_groups`）に加えて、
**同じ材料**・**同じ法線の向き**でも割る。材料で割らないと吸音率が引けなくなる
（視聴覚室では扉・窓が壁の帯と同じ平面で接しており、同一平面だけでまとめると
18 パッチで材料が混ざった）。

★**同一平面のしきい値は編集画面より厳しくする**（`PATCH_ANGLE_DEGREES` = 0.1°、
`PATCH_DISTANCE` = 0.1 mm）。編集画面用の 1°／1 mm は「壁 1 枚」を選びやすくするための
値で、判定に使うと**形が変わる**。実測（階段教室）：1°／1 mm だと代表面の平面から
最大 3.5 mm ずれた三角形まで同じパッチに入り、交点距離が 3.15 mm 動いた。
0.1°／0.1 mm ならずれは 0.7 µm で、パッチ数は 68 → 70 とほとんど変わらない。

#### 判定の中身

平面との交点を 1 回求め、**外周多角形の内側かを交差数の偶奇で数える**。
外周は輪に並べ替えず**辺の集まりのまま**扱うので、穴の開いた面もそのまま正しい。
`hit_id` は **三角形のインデックス**（そのパッチの代表面）を返すので、下流は
パッチを知らなくてよい。代表面を返してよいのは、パッチの中では法線も材料も同じだから。

★音線追跡とバックトレースで**必ず同じ入れ物**を使うこと。反射面の番号を突き合わせる
ので、片方だけパッチにすると経路が全部却下される。

#### 効果 ― 速度だけでなく、**取りこぼしていた経路が戻る**

| モデル | 三角形 → パッチ | 判定の速度 |
|---|---|---|
| ModelTest | 68 → 16 | 223 → 75 ms（3.0 倍） |
| 階段教室 | 272 → 70 | 546 → 213 ms（2.6 倍） |
| 視聴覚室 | 292 → 114 | 709 → 303 ms（2.3 倍） |

いずれも三角形版と**距離・交点がビット単位で一致**する。

通しで回すと、速度以上に効いたのは**受音できる経路が増えたこと**。

    視聴覚室 / 音線 30,000 本 / 最大反射 40 回
      三角形  62.4 秒  経路 14633 本 → 受音  314 本  エネルギー 193.94
      パッチ  31.2 秒  経路 14234 本 → 受音  703 本  エネルギー 253.59

バックトレースは「記録した反射面の並びを再現できるか」で経路を検証する。
三角形単位だと、**同じ壁の隣の三角形に当たっただけで却下**されていた。
鏡像は平面で決まるのでこれは取りこぼしで、パッチ単位にすると正しく通る。
経路が 2.2 倍になり、後期の経路が薄いという問題（T30 の曲率）にも効くはず。
候補経路がわずかに減る（14633 → 14234）のは、重複削除がパッチ単位で効くため。

★★**照合はパッチではなく平面で行う**（2026-10-21。豊田氏の修正版 `backtrace_rev.f90`
の改善 2。`fortran/backtrace_rev/`）。パッチは吸音率を引くために**レイヤでも割る**ので、
同じ平面の別レイヤ（壁の下部と上部、同じ高さに浮いた反射板どうし）に当たっただけの
正しい経路を、パッチ単位の照合はまだ捨てていた。

- `PatchArrays.plane_of_face` … 面ごとの平面の番号（平面の代表三角形）。
  **法線の向きが揃っていて、全頂点が相手の平面から 0.1 mm 以内**なら同じ平面
  （角度ではなく頂点の距離で見るので、離れたパッチどうしでも形が狂わない）。
  `FaceArrays`（三角形単位の参照実装）は三角形そのまま
- `backtrace_batch` / `backtrace_path` … 照合は `plane_of_face` で、
  **吸音率・入射角は実際に当たったパッチ**で引き、`wall_ids` もそれを残す
  （経路キャッシュの `energy_from_geometry` がそのまま正しい材料を引く）
- `loop()` … 先に `plane_histories()` で**履歴を平面の番号に直して重複を除く**
  （しないと同じ虚音源を 2 回数えてエネルギーが倍になる）
- `path_cache.CACHE_VERSION = 2`。版 1 の経路は欠けているので使わず作り直す
- 実測：hall1.dxf（音線 100 万本・反射 100 回）で可視な虚音源 61,667 → 73,817（1.20 倍。
  修正版の Fortran は 70,554）。虚音源の位置の重複 0。JR の 3 室は表面積の
  53〜63% が分かれた平面の上（研修室 パッチ 48 → 平面 22、視聴覚室 133 → 41、階段教室 223 → 112）
- テスト [66]

### 三角形分割の質 ― 耳の選び方（2026-08-19）

**枚数は減らせない。** n 角形は必ず n-2 枚になり、これは単純多角形の三角形分割の
理論的な最小値。変えられるのは**形**だけ。

以前の `_ear_clip()` は「最初に見つかった耳」を切っていた。走査が毎回同じ側から
始まるので**扇状に分割**され、細長い三角形（スリバー）が並ぶ。
ユーザー指摘「1 面なのに細い三角形要素で 10 分割以上されて無駄に感じる」がこれ。

`triangle_min_angle()` を新設し、**候補の耳のうち最小角がいちばん大きいものを切る**
ようにした。四角形の対角線も、両方使えるときは形の良いほうを選ぶ。

| 形 | 扇状（旧） | 質で選ぶ（新） |
|---|---|---|
| 10:1 の細長い 12 角形 | 最小角 1.53° | **14.76°** |
| 階段教室 272 枚 | 中央値 9.2° / 1°未満 24 枚 | **中央値 11.6° / 1°未満 16 枚** |

**細長さは実利。** レイと三角形の交差判定は、面が潰れているほど浮動小数の丸めに
左右されやすい。形が良くなれば当たり外れが安定する。

★**残るスリバーはモデル側の形状。** 視聴覚室の反射板は 1 枚が
**14.375 × 0.024 m（縦横比 610:1）**で、これを三角形 2 枚に割れば必ず 0.09° になる。
分割の工夫では直せない（25 mm 厚の板をそう描いてあるため）。
どこまでがモデルの性質かは `DxfModel.triangle_quality`（最小角の中央値・最小・
1°未満と 5°未満の枚数）を見て判断する。

### T 字接合は問題になるか（2026-08-19）

壁を高さの帯や開口で分割したモデル、こちらの変換でスラブ分割した面などでは、
辺が 1 対 1 で合わず `open_edge_count()` が 0 にならない（T 字接合）。
**実測では問題にならなかった。**

- **本当の隙間は 0 本。** 「開いた辺」1 本ずつについて、同じ直線上の他の開いた辺で
  覆われているかを調べたところ、階段教室 16 本・視聴覚室 70 本すべてが覆われていた。
  面は連続していて、辺の分け方だけが違う
- **容積が AutoCAD の `MASSPROP` と一致する。** 隙間があれば発散定理が破れて値がずれる
  ので、これが watertight であることの裏付けになる（階段教室 3557.3 m³、ModelTest 770.33 m³）
- レイが抜けるのは「T 字の頂点をちょうど通る」場合だけで、幅ゼロ＝測度ゼロ

**効くのは別の 2 点。** どちらも対処済み。

1. `is_closed` が False になるので、以前は容積が出せなかった → 法線から出すようにした
2. `orient_normals='shells'` が使えない（巻き順の一貫性を要求する）
   → 既定の `'auto'`（面ごとにレイの偶奇で判定）は巻き順に依存しないので影響なし

### 総表面積と容積 ― 法線から出す（2026-08-19）

「音源・受音点を入れる前に、容積と総表面積だけ知りたい」という用途のために、
`read_model()` が読んだ時点で両方を持つようにした。**幾何だけで済む**ので
プロジェクトを作る前に使える。

    cd geosim
    python read_dxffile.py "C:\...\室.dxf"

出るもの：面数 / レイヤ別の枚数 / **総表面積** / **レイヤ別の面積** /
**容積と平均自由行程** / シェル内訳 / 作図チェック。

#### なぜ巻き順ではなく法線から出すのか

`signed_volume()` は `V = (1/6)Σ x1·(x2×x3)` で頂点の**巻き順**から体積を出す。
これは巻き順が一貫した閉曲面でしか成り立たない。ところが実際のモデルでは崩れる。

- **リージョン（ACIS）から輪郭をつないで作ったモデル**は面ごとの巻き順がまちまち
- **壁を高さの帯や開口で分割**すると辺が 1 対 1 で合わず（T 字接合）、
  `open_edge_count()` が 0 にならないので `signed_volume()` を使う条件を満たさない

実例（視聴覚室モデル）：反射板 1 枚（14.375 × 0.91 × 0.025 m）の体積が
**巻き順だと 0.1090 m³、正解は 0.3270 m³**。室全体の容積も `None` になっていた。

そこで `volume_from_normals(triangles, normals)` を新設した。
発散定理 `V = (1/3)∮ r·n dA` を**法線**で評価する。利点は 2 つ。

1. **巻き順に依存しない。** 法線が空気側を向いていれば値が合う。T 字接合でもよい
2. **家具・反射板の体積が自動で引かれる。** 宙に浮いた物体の法線は物体の外
   ＝空気側を向くので、その寄与が逆符号で入り、外殻の分から差し引かれる

★**面に穴が開いていると誤る。** 見分けるのが `uncovered_open_edges()` で、
「開いた辺」を 2 種類に分ける。

| 種類 | 例 | 面としては | 容積 |
|---|---|---|---|
| **T 字接合** | 壁を高さの帯で分割した継ぎ目。長い辺 1 本 対 短い辺 3 本 | 閉じている | **使える** |
| **本当の自由端** | 宙に浮いた片面の板の外周、面の抜け | 開いている | **目安** |

判定は「同じ直線上の他の開いた辺に覆われているか」。実測：階段教室 16 本・
視聴覚室 70 本の開いた辺はすべて覆われていた（＝T 字接合）。
研修室（板の寄せ集めモデル）は 136 本のうち 14 本・計 32.6 m が自由端で、
`volume_note` と `check_model` が「容積は目安」と知らせる。

そのうえで `read_model()` は
`encloses_point()` で囲まれているか確かめてから採用し、駄目なら `volume` を
`None` にして理由を `volume_note` に入れる。巻き順から出した値と 1% 以上
食い違ったときも `volume_note` で知らせる（**法線のほうを採用する**）。

シェルごとの体積も読み込み後に法線から出し直す（`analyse_shells` が返すのは
巻き順から出した値で、崩れていると合わないため。巻き順の値は `volume_winding` に残る）。

検算：視聴覚室モデルで **総表面積 1094.829 m² / 容積 1152.269 m³**。
「床面積 256.776 × 高さ 4.5 − 反射板 3.224」= 1152.268 m³ と一致した。
ModelTest では 770.328 m³ で、AutoCAD の `MASSPROP`（770.33 m³）と一致。

### face_builder.py ― 面の編集（頂点から面を張る・面を消す。2026-12-14）

モデルの小さな手直し（面 1 枚を足す・消す）を、CAD に戻らず画面でやるためのもの。
`face_editor.py` とは**別の画面**（向こうは面番号が変わらない前提で `normals.json` /
`materials.json` を持つ。こちらは面を足し引きするので番号が変わる）。

| 部品 | 役割 |
|---|---|
| `FaceSet` | 面（三角形・レイヤ）の集まりと足し引き。**画面を持たない**（試験 [93] はここを見る） |
| `FaceSet.add_polygon()` | 外周の点から面を張る。3 点未満・同じ点・一直線・平面からのずれ（1 mm 超）・交差・二重張りは**理由を付けて断る**。向きは 1 つ目の音源の側 |
| `FaceSet.covered()` | その点がいまある面の上か（二重張りの検出。三角形の一致では対角線の違いを見逃す） |
| `FaceSet.remove()` / `flip()` / `undo()` | 消す・向きを反転・元に戻す |
| `FaceSet.edge_report()` | 開いた辺を自由端（赤）と T 字接合（橙）に分ける |
| `FaceSet.save()` | **新しい DXF**（3DFACE ＋ 元の POINT）に書く。すでにあるファイルには書かない |
| `FaceBuilder` | PyVista の画面。クリックで頂点を拾う（画面上でいちばん近い頂点）、枠で面を選ぶ |
| `next_save_path()` | `元の名前_編集_01.dxf` …（元と同じフォルダの連番） |

**下絵・作業面・吸着**（同日追加）：`--underlay` で元の 3D データ（`.npz`＝配列 `triangles` (N,3,3) m／`.dxf`／`.stl` など。`load_underlay()`）を
薄く出し、その上に面を描く。クリックは作業面（`snap_tools.Plane`）との交点に落ち、`snap_tools.resolve()` が
端点 → 交点 → 中点 → 直角 → 延長 → 軸の順に吸着を決める（`FaceBuilder.resolve()` が候補を集める）。
**張り替え**（2026-12-15）：`FaceSet.add_polygon()` は、外周と同じ平面にあって中に収まるいまの面（`under_polygon()`）を消してから張る（履歴は `replace` の 1 件。消したレイヤ名は `last_replaced`）。向きは下にあった面に合わせる。はみ出す同じ向きの面があれば張らない。背中合わせの面（表と裏）は `covered(facing=)` で二重と見なさず、両方が中に入るときは張らない（`replaceable`＝表示中の面で絞る）。`vertices()` は丸めない座標を返し、張る点は 2 µm 以内のいまの頂点に揃える。
**平面にそろえて張る**（2026-12-15）：点が平面から 1 mm 超ずれていたら、最小二乗の平面へ各点を落とし、その頂点を使ういまの面の頂点も同じ位置へ動かしてから 1 枚で張る（`last_bend`＝動かした最大の距離、`last_moved`＝一緒に動いた三角形の数。履歴は `moved` で包み、取り消し 1 回で頂点も戻る）。上限は外周の差し渡しの 5 %・0.5 m（`BEND_RATIO`・`BEND_LIMIT`）。動かすと裏返る・つぶれる面があれば張らず、動かしかけた頂点を戻す。
**手前を隠す**（2026-12-15。`t`、切る位置は `[`・`]` か欄）：視線に垂直で注視点を通る切断面（`snap_tools.front_cut()`）を面・輪郭・下絵・自由端などの mapper に付け、描く直前（レンダラの `StartEvent`）に視点へ合わせる。クリックの当たり（`vtkCellPicker` は mapper の切断面に従う）と吸着の候補（`FaceBuilder._seen()`＝`snap_tools.behind_cut()`）からも外す。
まだ無い DXF の名前を渡すと、何もない所から描き始める（`--unit` と `--underlay` が要る）。

**頂点の引き寄せ・下の面を寄せて張り替える**（2026-12-17。範囲は左の欄「引き寄せる範囲」、既定 `PULL_LIMIT` = 0.3 m、0 でなし）：
`FaceSet.add_polygon(..., pull=範囲, pull_faces=表示中の面)`。①拾った点がいまの頂点でなければ、範囲でいちばん近い頂点をその点へ動かす（`pull_targets()`。画面は拾った時点で緑の線）。
②平面にそろえる（従来どおり）。③新しい面の平面から範囲以内で向きがほぼ同じ面を「同じ面」とみなし、その頂点を新しい面の角へ（遠ければ辺の上へ）寄せてから張り替える（`_absorb()`。つぶれた細い面は消す）。
結果は `last_pulled`・`last_absorbed`（角へ・辺へ・残した数）・`last_creased`（頂点が動いて折れ目が入ったほかの面グループの数）。取り消しは 1 回。範囲 0 で、そろえの幅の中に張り替えから漏れる面があれば張らない（二重に張らない）。

**見る方向**（2026-12-17。`g` で順に、左の欄にボタン 7 つ）：`direction_scores()`（重心を「箱の中心 0 〜 壁 1」に直した 6 方向への寄り具合）と `direction_mask()`
（いちばん寄っている方向との差が `DIRECTION_MARGIN` = 0.3 以内なら出す＝四隅は両方に出る）。面と下絵の両方を絞り、`_visible_faces()` に入れてあるので当たり・吸着・張り替え・引き寄せからも外れる。
箱はいまの面の範囲。呼び名は `--north +X` で東西南北（`direction_names()`）、開いたときの方向は `--direction 東`。下絵は方向を変えるたびに差し替え、当たり判定の探索の木も付け直す。

起動：`python face_builder.py <DXF またはプロジェクトフォルダ> [--unit mm] [--layer-colors 色.json] [--underlay 下絵] [--north +X] [--direction 東] [--points]`（`geosim/` を cwd に）。

**下絵を室内側だけに絞る**（`underlay_filter.py`。2026-12-17。画面なし）：`python underlay_filter.py 下絵.npz モデル.dxf --unit mm -o 出力.npz`。
`interior_viewpoints()`＝解析用モデルの内側（`inside_mask()`：真上への線が面を奇数回くぐる）に格子（既定 3 m）で視点を置き、面から 1 m 以内は外す。
`visible_mask()`＝下絵の三角形ごとに重心と「重心と各頂点の中ほど」の 4 点から、近い順に 12 個の視点へ線を引き、ほかの下絵にさえぎられない線が 1 本でもあれば残す（VTK の `vtkStaticCellLocator`）。
出力は `face_builder.py --underlay` にそのまま渡せる。すでにあるファイルには書かない。試験 [95]。
色は確認用の HTML と同じ決め方（`layer_colour_map`）。音源・受音点は `--points` を付けたときだけ描く。
★元の DXF・`project.json` は書き換えない。★単位が図面から分からない（`$INSUNITS` なし）ときは
`--unit` かプロジェクトフォルダの指定が要る（推量の単位を新しい DXF に書かないため）。
詳細は `設計メモ.md`「面の編集（face_builder）」。

### face_editor.py ― 面の確認・修正（法線と吸音材。G-8 / G-9）

★**レイヤは一括で表示・非表示できる**（2026-09-09。ユーザー要望
「レイヤー全選択全解除ほしい」。不具合報告 WIN240377 の ⑦）。
実案件の階段教室は**画層が 22 種**あり、1 つずつでは手数が多すぎた。

- 左パネルの「レイヤを全表示」「レイヤを全非表示」「この番号のレイヤだけ表示」
- ★★**数字キーは 1〜9 まで**（VTK のキーイベントは 1 文字なので増やせない）。
  **10 個目以降は「レイヤ番号」の欄**（スピンボックス）＋
  「この番号のレイヤを選択に足す」で指す
- ★**コールバックを呼ぶだけではチェックの四角が変わらない**
  （VTK のチェックボックスは自分で状態を持つ）。`_set_layer_visible` が
  `SetState` も併せて呼ぶ

読み込み時の自動補正（`orient_normals='auto'`）やレイヤ→吸音材の対応に任せきりにせず、
**人が見て確認し、必要なら直せる**ようにするためのもの。
2026-08-19 に `normal_editor.py` から改名し、吸音材の割り当てを足した。

| 保存先 | 中身 | 渡し先 |
|---|---|---|
| `normals.json` | 法線を反転する面 | `read_model(flip_faces=...)` |
| `materials.json` | 面ごとの吸音材 | `read_model(face_materials=...)` |

#### 面グループ（同一平面パッチ）― この画面の要

3DSOLID を STL 経由で取り込むと、**設計者が描いた 1 枚の壁が三角形に割られる**。
そこで `read_dxffile.coplanar_groups()` で**同一平面かつ辺で連結した三角形をまとめ**、
それを選択・操作の単位にする。実例：ModelTest は三角形 68 枚 → **16 グループ**
（床・天井・壁 14 枚）で、元のソリッドが持っていた面と一致した。

まとめる条件は「辺を共有」かつ「法線が 1° 以内・平面からのずれが 1 mm 以内」。
法線の比較に**絶対値**を使うのは、**グループ分けを法線の向きから独立させる**ため
（向きは `flip_faces` で変わるが、グループは幾何の性質なので変わってはいけない）。
`y` で三角形単位にも切り替えられる。

#### 選ぶ → 適用する（二段階）

以前は枠で囲んだ瞬間に反転していたため、**何を選んだのか分からなかった**（ユーザー指摘）。
いまは選択が残り、明るい橙で塗られ、**外周が線で描かれる**（中の三角形の辺まで引くと
網目になって形が読めないので、1 回しか現れない辺だけを残す）。
左パネルに「1 グループ / 16 面 / 256.8 m²」のように枚数と面積が出る。

一括選択：`k` 同じ向きの面（床・天井・壁の一括）/ `l` 同じ吸音材の面 /
`j` 全選択 / `h` 選択反転 / 数字キーでレイヤ / `0` 解除。

適用：`i` 選択の法線を反転（選択が空なら全部）/ 左パネルの材料をクリックで吸音材を貼る。

| 色（法線モード） | 意味 |
|---|---|
| 緑 | 法線が室内（空気側）を向いている |
| 赤 | 法線が室外を向いている。**反転が要る** |
| 灰 | 判定できない（開いた形状など）。CAD の指定を尊重する |
| 橙 | いま選択している面（判定・材料の色より優先） |

`m` で表示を **法線の判定 → 吸音材（材料ごとの色）→ 容積の拾い方** と切り替える。

#### 「容積の拾い方」モード（2026-08-19）

**どの面を拾って、どの領域を容積として数えたか**を目で確かめるためのもの。

| 色 | 意味 |
|---|---|
| 青 | 外殻。**この面が囲む中身が容積になる** |
| 橙 | 内側の閉じた物体（家具・反射板）。**その体積は容積から引かれる** |
| 灰 | 内側の開いた板。体積には寄与しない |
| **赤い線** | **開いた辺**。穴なのか T 字接合なのかがここで分かる |

開いた辺を線で重ねるのが要点。視聴覚室モデルの「開いた辺 70 本」は、
赤い線が**壁の帯の継ぎ目と床際に沿って走る**ので、穴ではなく面の割り方が
違うだけの T 字接合だと一目で判断できた（`open_edge_segments()`）。
左パネルには総表面積・容積・シェルの内訳も出る。

面の色は cmap ではなく **RGB を直接持たせている**（モードで色の意味が変わるので、
cmap を差し替えるより配列を書き換えるほうが単純で確実）。

状態は `flipped`（**CAD の巻き順から反転する面のインデックス集合**）と
`assigned`（**{面インデックス: 材料名}**）の 2 つだけ。どちらも `read_model` に
そのまま渡せる形にしてある。自動判定の結果も `flipped` に畳み込んで保存するので、
**保存したものを読めば再現できる**。適用の順序は **自動判定 → 手動指定**。

面ごとに吸音材を割り当てると `Mesh.material` が材料名になるので、
**『吸音率と理論値.csv』が材料別の面積・吸音率の表になる**（レイヤ別ではなく）。
DXF の実際のレイヤ名は `DxfModel.face_layers` に別に持っている
（画面のレイヤ表示が材料名に化けないように）。

★キーを足すときは `view_model_gui.VTK_RESERVED_KEYS` を見ること。
`e` `q` `w` `s` `r` `f` `p` `u` `3` は VTK が使っている。
枠選択は VTK のラバーバンドで、**`r` で ON/OFF する**（撮影が `g` なのはこのため）。

### plots.py ― 結果を図にする（G-3 / G-4）

`図/` に PNG で書き出す。画面には出さず Agg バックエンドを使う
（GUI のイベントループと取り合わないため）。

**インパルス応答は最大値で正規化して保存する。**
絶対振幅の校正が未了なので、そのまま出しても値に意味が無いため（E-11）。

バンド別のエネルギー時間曲線は **5 ms の移動平均で包絡線にしてから**重ねる。
生のままだと反射音の干渉で激しく暴れて読めない。

`pulses.png` の下段は**経路数の時間分布**。拡散音場なら時刻の 2 乗で増えるはずなので、
減っていく形なら後期の経路を取りこぼしている（受音球が小さすぎる）と分かる。

### plots.pulse_spectrum() / plots.mode_buildup() ― 経路差から見たモード（G-6b）

パルス列を**位相込みで足す**。`H(f) = Σ a_n exp(-i 2π f t_n)`。
到来時刻の差がそのまま経路差なので、`exp` の中身は経路差ぶんの位相。

**`a_n = 1`（減衰なし）のとき `|H(f)|` は「その周波数で同位相に重なった経路の
本数」そのもの**になる。1 本なら 1、2 本重なれば 2。テストで確かめてある。

経路差 Δ の音は Δ が波長の整数倍のとき強め合うので `f = m·c/Δ`。
直方体の x 方向の往復は Δ = 2Lx となり `f = m·c/(2Lx)`、これは軸モード
`f = (c/2)(m/Lx)` に一致する。`room_modes()` の式そのもの。

重みを 3 通りにして比べる。**パルスのエネルギーには面の吸音しか入っていない**
（距離減衰 `1/(ct)` と空気吸収は `impulse.transfer_function` /
`apply_air_absorption` で掛ける約束）ので、この分離ができる。

| 重み | 意味 |
|---|---|
| `1` | 減衰なし。**室形状だけ**で決まる。吸音材を貼っても変わらない |
| `1/d` | 完全反射（距離減衰のみ） |
| `√E/d` | 設計の吸音あり |

後ろ 2 本の差が**吸音の効果**で、`mode_buildup.png` の下段で塗ってある。

**速さ**：素直に書くと「パルス本数 × 周波数点数」の行列積になるが、到来時刻を
細かい格子に投げ込んで（`np.bincount`）から FFT すれば O(n log n)。
要はインパルス応答を作るのと同じ手順。格子は既定 8 kHz（0.125 ms = 4.3 cm）で、
200 Hz での位相誤差は最大 4.5°。

**周波数の刻み**：FFT の刻みは応答長で決まる（3 秒なら 0.333 Hz）。細かすぎて線が
ぎざぎざするので、`frequency_step`（既定 **1 Hz**）でまとめ直す（`rebin_spectrum`）。
**間引くのではなく二乗平均する**。減衰なしの①は櫛の歯が鋭く、幅は応答長でしか
決まらないので、点を飛ばすと山を跨いで見落とす。二乗平均なら取りこぼさず、
**ランダム位相の目安 √N が帯域幅に依らず保たれる**ので基準線を引き直さずに済む。

**図を読むときの注意**
- 位相がばらばらなら和はランダムウォークで √N 程度にしかならない。
  図に √N の線を引いてあり、**超えている山だけが本当に強め合っている周波数**
- 0 Hz は全経路が同位相になるので左端に巨大な山が立つ。
  **いちばん低い固有周波数から下は描かない**
- 吸音率はオクターブバンドしか無いので、各周波数点には最も近いバンドの値を当てる
  （`_band_of`）。6 バンドだと 88 Hz 以下は全部 125 Hz の値になる
- パルス列は受音球が拾えた経路の**標本**。本数の絶対値は音線数と受音球半径で変わる

### run_project.redraw() ― 計算し直さずに図だけ作り直す

**音線追跡（重い部分）はやり直さない。** プロジェクトフォルダに残っている
`pulses.csv` と `ir.csv` を読み、そこから先だけを計算して `図/` を作り直す。
研修室（パルス 3901 本）で数秒、図 9 枚。

    cd geosim
    python run_project.py "C:\Users\...\JR" --redraw

図の描き方を直したあとに**過去のプロジェクトへ反映する**ための道。
GUI の「前回の結果を見る」も内部でこれを呼ぶ（以前は文字の要約だけで、
図は古い見た目のまま残っていた）。

**パルス列とインパルス応答はそのまま使う**（再合成しない）ので、前回の計算結果と
食い違わない。残響指標・明瞭度・統計残響式は**本番と同じ関数**で計算し直すため、
CSV の読み方をここに別途書かずに済む（実測で保存済み CSV と 1e-12 s 以内で一致）。
**結果 CSV は書き換えない**（テストで確認している）。

### table.py ― 表の並べ方の共通ルール（2026-08-17）

**周波数は「横」に並べる。** グラフにしたときの横軸が周波数なので、表もそれに揃える。
縦だと Excel でグラフを作るたびに行と列を選び直す手間が要る（ユーザー判断）。

    ○ 項目,125,250,500,1000,2000,4000
      EDT_s,0.945,0.571,0.459,0.295,0.267,0.284

    × frequency_hz,EDT_s,T20_s
      125,0.945,0.633

| ファイル | 1 行の意味 | 周波数の位置 |
|---|---|---|
| `rt.csv` / `clarity.csv` / `まとめ_*.csv` | 指標 | **列**（`write_frequency_table`） |
| `decay.csv` | 時刻 | 列（`decay_125Hz_db` …） |
| `吸音率と理論値.csv` | 材料／指標（1 列目が区分） | 列（`project.write_room_csv`） |
| `pulses.csv` | 経路 | 列（`energy_125Hz` …） |
| `ir.csv` | 時刻 | 周波数の軸を持たない |

- 1 行が指標なら `table.write_frequency_table()`。1 列目が `項目`、以降が周波数
- 1 行が周波数以外なら列名を `table.band_column()` で作る。
  **番号（`energy_1`）にしない**。バンド数 6 と 8 で意味が変わって読み違えるため
- 読むのは `table.read_frequency_table()`。**古い縦向きの CSV もそのまま読める**
  （向きを変える前に作ったプロジェクトを開いても壊れないように）
- Excel でそのまま開けるよう **BOM 付き UTF-8**。NaN は空欄で書く
- **画面に出す表も同じ向き**にしてある（`procedure` / `app` / `reverberation`）

**新しい出力を書くときもこの向きにすること。**
どうしても縦にしたい事情が出たら、勝手に決めずにユーザーに確認する。

### キーの割り当て ― VTK の予約キーを避ける（2026-08-17）

**`e` と `q` は VTK の終了キー。** ここに機能を割り当てると、その機能と一緒に
**終了処理（ExitEvent）まで走る**。

数値入力を `e` に割り当てていたため、**値を入れて OK を押した瞬間に
3D ウィンドウが閉じ、条件入力の画面に戻っていた**（ユーザー報告）。
`run_animation` が `ExitEvent` を見てループを抜けるので、
例外も出ずきれいに閉じてしまい、ログにも痕跡が残らなかった。

数値入力は **`t`** に変えた（`view_model_gui.VALUE_INPUT_KEY`）。

実測した予約キー（`InvokeEvent('CharEvent')` で再現できる）:

| キー | VTK の既定動作 |
|---|---|
| `e` / `q` | **終了（ExitEvent）** |
| `w` / `s` | ワイヤフレーム / 面 |
| `r` | 視点リセット |
| `f` | 注視点へ寄る |
| `p` | ピック（面の選択） |
| `u` | ユーザーイベント |
| `3` | ステレオ表示 |

一覧は `view_model_gui.VTK_RESERVED_KEYS`。`enable_value_input()` は
予約キーを渡されたら警告を出す。**テストでも押さえてある**（新しいキーを足すときは
`tests/test_geosim.py` の [22] にも足すこと）。

※ `face_editor` が `s`（保存して閉じる）を使っているのは承知のうえ。枠選択は VTK の `r`。
  `p` はピックそのもの、`s` は押しても面表示に戻るだけで実害がない。

### 絞り込みはスライダで指定する（G-16b、2026-08-19）

**指摘**：「スライダーの方では無く、モデル上で `p` を押して、という操作が難しい。
どの方向へ、というのも平面方向と縦方向のスライダーを用意するなどで
指定出来た方がやり易い」。

そのとおりに変えた。**クリックは任意**になり、スライダとキーだけで使える。

| 決めるもの | どう決めるか |
|---|---|
| 種類 | `k`（なし → 近くを通る → この方向に飛ぶ → 1 本だけ） |
| 基準点 | `j`（**受音点** → 音源 → 拾った点）。**既定は受音点** |
| 方向 | **「方位角 [°]」「仰角 [°]」スライダ** |
| 範囲 | 「近さ [m]」「方向の半角 [°]」スライダ |

- **方向の約束は `project.head_azimuth` と同じ**。方位角 0° = +X で反時計回り、
  仰角は 0° が水平・+90° が真上（`ray_filter.direction_from_angles`）。
  バラバラだと混乱するので揃えた
- **方向は音源から伸びる黄色い矢印で描く**。スライダを動かすと向きが変わるので、
  何を指定しているかが見える
- 方向の初期値は**音源から受音点を見る向き**（いちばん見たい向きのはず）
- `p` で点を拾ったときは、方向モードなら**スライダの値もその向きに合わせる**
  （`angles_from_direction`。拾う操作とスライダで状態が食い違わないように）
- そのために `ControlPanel.slider` の control に `show` を持たせた
  （外から値を入れ直したとき、**つまみだけ動いて数字が古いまま**にならないように）

#### パネルは「別画面」として背景を変える（2026-08-21）

> モデル表示部と左側で、背景を変えておいて欲しい。あくまでも別画面扱いで、
> 左側は設定画面とわかるような感じの背景色にして

| | 背景 | 見え方 |
|---|---|---|
| 左（設定・操作） | `PANEL_BG = #0d1220` 平ら | 濃紺の面。UI の側だと分かる |
| 右（モデル） | `#1c2027` → `#2e3540` のグラデーション | 上が明るい、絵の側 |

境目に細い線（`PANEL_EDGE`）を入れ、パネルの見出しも色を変える
（`screen_title()`。「設定・操作（左）／モデル（右）」の副題つき）。

★★**`plotter.set_background()` は既定で全レンダラに掛かる**
（`all_renderers=True`）。片方だけ変えるには `all_renderers=False` が要る。
これを忘れると後の呼び出しでパネル側が上書きされ、
**色を変えたつもりで何も変わらない**（実際に 1 回それで気づかず進めた。
画面を撮って画素の色を測って初めて分かった）。

#### パネルに入りきらない問題（2026-08-19 → 2026-08-21 に解決）

スライダが 9 本になり、レイヤ 8 つのモデルで**下が 458 px はみ出した**（操作説明ごと消える）。
2026-08-19 は「載せる内容を削る」で 268 px まで減らしたが、実案件
（研修室：レイヤ 9 種 ＋ 材料 19 種）では **1280×860 で 450 px、1920×1080 でも
230 px あふれた**（ユーザー指摘 2026-08-21）。削り切れないので**送れるようにした**。

**① ページ送り（`enable_scroll()`）**

`relayout()` が `self.scroll` のぶん下へずらして積み直す。PageUp / PageDown で
1 ページ（見えている高さの 8 割）ずつ送る。下端に固定した案内（`_hint`）に
送れることと位置（%）を出す。**案内は積まないので送られない。**

★2026-08-19 に取り下げた原因は「**置き直しを飛ばした**」こと。古い位置に
ウィジェットが残って文字に重なっていた。いまは**必ず全部を置き直し、
範囲外は `show(False)` で隠す**。文字はレンダラのビューポートで切られるが、
**スライダはウィンドウ全体の座標で描かれるので隠さないと 3D の上に残る**
（`PanelItem.show`）。

**② 操作の一覧を別ウィンドウ（`help_window()` / F1）**

パネルに全部書くと縦を食うので、要点だけ残して**全部は F1 の別ウィンドウ**で読む
（`enable_value_input` と同じく tkinter の窓。読むだけなので modal でよい）。
これで面の確認画面は 1282 → 1218 px になった。

**③ それでも入りきらないときはコンソールにも出す**（`hidden_height()` で判定）。
パネルの高さ＝ウィンドウの高さなので、縦に広げれば入る。

### 終了処理で落ちないようにする（2026-08-19）

**症状**：5 分ほど操作したあと、アプリの終了時に segfault（exit 139）。
`[app] 閉じました` の**あと**なので、計算結果と図は無事。
GL のエラー（`Could not set shader program` 多数、`Error binding ndCoords to VAO`）が
**すべて終了時刻に固まっている**＝ OpenGL の文脈が消えたあとに VTK が描こうとした形。

**再現できていない**（対話ループ・スライダ連打・絞り込みの切り替えを 3 通り試して全部正常終了）。
GL ドライバの状態にも依るらしい。以下は「落ちる余地を減らす」処置で、根治の確認は取れていない。

1. `run_animation` は**ウィンドウが無くなったら 1 コマも描かずに抜ける**
   （`_closed` が遅れることがあるので `plotter.iren` まで見る）
2. `view_model_gui.release_window()` … 閉じる前に**こちらが握っている actor の参照を外す**。
   VTK の GL 資源は文脈が生きているうちに解放する必要があるが、
   Python の後片付けは順序が決まっていない
3. `app.py` は終了直前に `pv.close_all()`（`finally` で必ず通す）

**また落ちたときの手がかり**：× で閉じたか `q` で閉じたか / 最大化したか /
数値入力（`t`）を使ったか。

### ray_filter.py ― 注目したい音線だけを残す（G-16、2026-08-19）

**きっかけ**：「この経路をもっと見たい」「この辺りの粒子をもっと見たい」
「この方向に飛ぶ音線・粒子に注目したい」（ユーザー要望）。
音線を 60 本描いても室内では線が重なって追えず、増やすともっと読めない。
**数を減らす方向ではなく、見たいものだけを残す方向**で絞る。

3 つとも「表示する音線の添字を絞る」話なので、既存の作りにそのまま乗った。

| 種類 | 関数 | 何が残るか |
|---|---|---|
| 近くを通る | `near_point()` | 折れ線が基準点から半径以内を通った音線 |
| この方向に飛ぶ | `in_direction()` | **音源から出たときの向き**が基準の向きに近い音線（円錐） |
| 1 本だけ | `nearest_ray()` | 基準点にいちばん近い 1 本（反射面の並びも出す） |

おまけで `through_face()`（この面で反射した経路）も引ける。

操作は共通で **`p` で 3D 上の点を拾う**（VTK 標準のピックキー）。壁でも音線でもよい。
`k` で種類を切り替え、`0` で解除。範囲は左パネルの「近さ [m]」「方向の半角 [°]」。
拾った点には**黄色い球**を置く（どこを拾ったか見えないと操作できない）。

- `ray_filter.py` … **画面に触らない純粋な計算**。テストは GL 不要
- `view_rays.RayFocus` … その結果を `RayDisplay.set_pool()` と
  `ParticleAnimation.set_focus()` に渡し直すだけ

★**方向は「出射方向」で見る**（`RayLog.directions`）。途中の向きで見ると反射のたびに
  向きが変わり、どの音線も条件に引っかかって絞り込みにならない。

★**「近くを通る」は描いている反射回数までで測る**（`max_reflection`）。
  50 回も反射を追うとどの音線も室内を回って基準点の近くを通ってしまう。
  研修室・半径 0.5 m で **2000 本中 741 本**が該当した。反射 4 回までなら **67 本**。

★**距離は線分まで測る**（節点までではない）。節点だけで見ると、長い区間の途中を
  通っている音線を拾い落とす。

★**粒子はトポロジを変えずに隠す**。`_shown` を書き換えてエネルギーを NaN にし
  `nan_opacity=0` で消す（フレームごとにジオメトリを組み直さないための既存の約束に従う）。

★**スライダの本数（wanted）と実際に描いた本数（count）を分ける。**
  分けないと、絞り込みで候補が 8 本に減ったあと**緩めても 8 本のまま戻らない**
  （実際にそうなった）。

### 画面の保存とウィンドウのタイトル（G-12、2026-08-17）

**`g` でいまの画面をそのまま画像に、`b`（音粒子のとき）で動画に**する。
角度も、絞った本数も、不透明度も、見えているままが残る。

置き場は **`図/画面/`**。`図/` の直下ではなく子フォルダにしてあるのは、
`clear_results()` が `図/` の PNG を消すため。同じ場所に置くと**計算し直すたびに
手で撮った画像が巻き添えで消える**（テストで確認している）。
★2026-09-18 に消す相手を「いまの条件の図だけ」に絞った（不具合報告 ⑭）が、
**手で撮った画像は対象室＋条件名の頭が付いていないので巻き添えのままになる**。
子フォルダに分けておく必要は変わらない。
ファイルは `法線_01.png` `音線_01.png` `音粒子_0123ms_01.png` のような連番で、
**撮るたびに増える**（上書きしない）。音粒子は止めた時刻を名前に入れる。

動画は GIF。追加の依存を増やさないため（Pillow は matplotlib の依存で既に入っている。
mp4 には ffmpeg が要る）。そのぶん幅 720 px・128 色に落とし、コマ数は 400 で頭打ちにして
等間隔に間引く（離散化時間を 0.2 ms にすると 3 秒で 15000 コマになる）。

`save_movie()`（off-screen で作り直す既存の関数）とは**別物**。
こちらは画面に出ているウィンドウをそのまま録る。

#### ウィンドウのタイトル

**タイトルバーには製品名 NEA GeoSim と画面の種類を出す。物件名は入れない**（画面の区別は2026-08-17、製品名追加は2026-11-13）。
知りたいのは「法線の確認なのか、音線の可視化なのか」だけで、物件名は
画面の中の見出しに出ている。題は `WINDOW_TITLES` に集めてあり、
画面が増えたら 1 行足すだけで済む。

| `screen` | タイトル | 化けたときの英字 |
|---|---|---|
| `normals` | NEA GeoSim — 法線の確認 | `NEA GeoSim - normals` |
| `rays` | NEA GeoSim — 音線・音粒子 | `NEA GeoSim - rays and particles` |
| `directions` | NEA GeoSim — 音線の飛び方 | `NEA GeoSim - ray directions` |
| `model` | NEA GeoSim — モデルビューア | `NEA GeoSim - model viewer` |

`make_plotter(title, ..., screen=...)` の `title` は**画面の中の見出し**
（物件名を含んでよい。フォント指定で描くので化けない）、
`screen` が**タイトルバー**を決める。分けてあるのはこのため。

#### タイトルが化ける件

VTK が Windows に作るウィンドウは **ANSI ウィンドウ**で、日本語のタイトルが
**文字によって**化ける。`研修室 — 法線の確認` が `研修室 ?E法線?E確?E` になった
（研・修・室・法・線・確は通るのに —・の・認 が化ける）。手は一通り試して全滅:

| やったこと | 結果 |
|---|---|
| `SetWindowTextW`（ワイド文字版） | **かえって全部 `?`** |
| `SendMessageW` で `WM_SETTEXT` | 同上 |
| `SetWindowTextA` に CP932 のバイト列 | やはり全部 `?` |

そこで `set_window_title()` は**設定したあと読み戻して検証**し、
一致しなければ `NEA GeoSim - normals [JR]` のような英字の題に差し替える。
化けた文字列を出しておくよりましという判断。**画面の中の見出しは日本語のまま**
（フォントを指定して描いているので化けない）。

踏んだ落とし穴が 2 つある。

★**タイトルの設定を描画イベントの中でやってはいけない。** 最初はそうしていたが、
  `SetWindowName` は `WM_SETTEXT` を同期で送るため描画中にウィンドウプロシージャが
  再入し、**OpenGL のコンテキストごと落ちた**（segfault、以後そのマシンの新しい
  プロセスで `wglChoosePixelFormatARB` に失敗する状態になった）。
  いまは `finish_window()` を **`show()` の直前**に呼ぶ形にしてある。

★**決めた題は `plotter.title` にも書き戻す。** pyvista の `show()` は
  そのつど `self.title` をウィンドウ名に**貼り直す**ので、書き戻さないと
  差し替えた題が日本語（＝化ける方）に戻る。実際に音線の画面だけ戻っていた。

### sound_level.py ― 音圧レベルと STI（依頼 2026-08-21）

**どちらも「受音点で実際に受け取るエネルギー」から出る**ので同じモジュールに置いた。

パルス列（`loop_noredundancy.PulseList`）のエネルギーには**反射の吸音だけ**が
入っていて、距離減衰と空気吸収はインパルス応答を合成する段階で掛けている。
そのままでは「受音点でどれだけ受け取るか」が分からないので、ここで 1 か所にまとめる。

```
received_energy()   E_i = A_i · exp(-m·d_i) / (4π d_i²)
band_levels()       Lp = Lw + 10log10(Σ E_i) + 10log10(ρc/400)
modulation_transfer()  m(F) = |Σ E_i e^{-j2πF t_i}| / Σ E_i
speech_transmission_index()  m(F) → 実効SNR → TI → MTI → STI
```

★**逆二乗則が実装の物差しになる。**反射面が無ければパルスは直接音 1 本だけで
`Σ E_i = 1/(4πd²)` なので `Lp = Lw − 20log10 d − 11` に厳密に一致する
（教科書の「−11」は `10log10 4π = 10.99` の丸め）。
`freefield_level()` がその理論値を返し、`spl.csv` と `spl.png` に
**自由音場との差**を必ず並べる。無響室のモデルなら差はゼロ、
反射があればそのぶん上に外れ、外れ量が室の効きになる。

音源パワーレベル PWL が未入力なら **Lw = 0 dB（＝1 pW）として相対値**で出す。
帯域ごとの相対関係と距離依存性はそのまま読めるので逆二乗の確認には足りる。
`result['relative']` にどちらで計算したかが入り、出力にも書く。

STI は IEC 60268-16。**インパルス応答を帯域分割して積分するのではなく、
パルス列から直接 m(F) を出す**（フィルタの遅れや裾の影響を受けない。
幾何音響では普通この形）。背景騒音と聴覚マスキングは
**PWL と騒音レベルの両方がそろっているときだけ**効かせる（絶対値が要るため）。
6 バンド（125〜4k）計算では 8 kHz が無いので**重みを外して正規化し直し警告する**。
鏡面音線法は `sti_from_modulation_sum()` に到来ごとの変調成分の複素和とエネルギー総和を渡す。
暗騒音・聴覚マスキング、実効 SNR、重み付けの処理は両方式で共用する（試験 [89]）。

**複素和（位相を含む足し方）** `coherent_band_levels()` / `coherent_levels()`

    p(f) = Σ √(A_n e^{-m d_n}/4π)/d_n · e^{-j2πf d_n/c}
    Lp   = Lw + 10log10( <|p(f)|²> ) + 10log10(ρc/400)      < > はバンド内の周波数平均

★**音源パワーレベルは帯域ごとに持つ**（2026-09-05 に修正）。それまで
`np.mean(source_power_db)` で**1 つの数に潰していた**ので、PWL に傾きがあると
帯域別のレベルが丸ごと狂った（`[80, 100] dB` を入れると両方 79.1 dB になり、
エネルギー和の `[69.1, 89.1] dB` に対して ±10 dB ずれた）。
配列にするのは `band_levels()` と同じ `_power_levels()`。

★**`level_method='coherent'` のときは総合値・A 特性・内訳まで同じ足し方で出し直す**
（`coherent_levels()` が `band_levels()` と同じ鍵の dict を返す）。
それ以前は `procedure` が `levels` だけ差し替えていたので、
**1 つの結果の中でエネルギー和と複素和が混ざっていた**。
総合値（帯域合成）はバンドごとの `|p|²` を足す（バンドは重ならない周波数を
見ているので、ここは位相を持たせずに足すのが正しい）。

★`spl.csv` の**音源距離は独立した行**（`音源距離_m`）。2026-09-05 より前は
「音源パワーレベル_dB」の行の 3 列目に距離が入っていて、項目の名前と値が食い違っていた。
`summary.py` は**昔の置き場も見る**ので、以前のプロジェクトも読める。

数式は `docs/技術説明書.md` 9.8・9.9 節。検算（解析解との一致）は
`tests/test_geosim.py` [31][32]。

### path_cache.py ― 経路の使い回し（F-9。依頼 2026-08-21）

**音線法単独の散乱（2026-12-23、試験 [97]）**　通常受音点の `ray` で `散乱係数.csv` に非ゼロ値を設定すると、単一受音点も含め `numba_trace.Scattering` を共有する。元コード 697〜706 行の反射方向を選ぶ位置で入射側の余弦分布を抽選。`ray_method.Source.received` と `ray_recorder` は同じ抽選結果を使い帯域ごとに補正する。保存経路は `path_cache.fingerprint` で帯域・各面の散乱係数・種を照合する。独立追跡の `ray_echogram` は別系統。以下の従来追跡との一致は散乱なしの場合。

**共有追跡の Numba 実装（2026-12-21。既定）**　通常の複数受音点では `run_project._trace_once` が `numba_trace.loop` を呼ぶ（選び方は `_shared_trace_backend`。`GEOSIM_NUMBA_TRACE=0` で従来、`GEOSIM_CPP_TRACE=1` で C++）。元コード 545～717 行の反射回数ループ・壁面ループ・受音判定を、パッチの外接箱の階層で候補を絞ったうえで Numba で機械語にして回す。対応：`path` = `tractmp`、`walls` = `traceff`、`dist` = 修正版の `plen`、`p_face` = `face_of_patch`（履歴に書く代表面番号）、`p_idx` = 元のパッチ番号（同距離の決着）。戻り値は `loop_reflectionmesh.loop` と同じ形で、結果はビット単位で一致（`tests/test_geosim.py` の [96]）。`loop_reflectionmesh.loop` は参照実装として残す。時間の見積もり用の試し追跡は `numba_trace.timed_sample`、`run_timing._efficiency` は実装ごとに並列効率を分ける。Numba が無ければ `available()` が理由を告げて従来の追跡に戻る。

**共有追跡の C++ 実装（2026-12-21）**　通常の複数受音点で `GEOSIM_CPP_TRACE=1` を指定すると `run_project._trace_once` が `cpp_trace.py` から `path.cpp` の `trace_v1` を呼ぶ。元コード 545～717 行の衝突探索を外接箱の階層で絞る。番号は元のパッチの代表面へ戻し、再利用用の受音情報と反射面列を共通形式で渡す。表示用軌跡は Python で記録。`run_timing.py` は追跡実装を区別する。ビルドは `tools/build_cpp_trace.py`、小型モデルの照合は `tests/test_cpp_trace.py`、実案件の結果・時間比較は `tools/compare_trace.py`。

複数受音点でも、虚像法への切り替え時に `run_project._paths_ready` が各点の虚像経路、全受音履歴の順に照合する。全点で再開可能なら `procedure.process` は虚像経路のない点だけバックトレースする。どちらも使えない点がある音源は共有追跡を行う。`run_timing.StageTimes` は追跡とバックトレースの再利用・実行回数を区別する（2026-12-21、試験 [92]）。

> 音線ループからバックトレースまでは、とくに吸音の違いは関係なく、最後の虚像法による
> 計算の時にようやく吸音の効果が反映されるのかなと思っています。つまり、わざわざ
> 最初から計算し直さなくても、最後の部分だけデータを残しておけば、データの流用および、
> 再計算時に、そこから再開できませんか？

そのとおり。正確には吸音が効くのは**バックトレースのエネルギー計算だけ**。

| 段階 | 吸音に依存するか |
|---|---|
| ① 音線追跡 | **しない**（受音しても打ち切らない。反射は鏡面反射だけ） |
| ② 重複削除 | しない |
| ③ バックトレース・経路の検証 | **しない**（虚音源が成立するかは純粋に幾何） |
| ③' バックトレース・エネルギー | **する**（各反射で `|R(θ,α)|²` を掛ける） |

だから経路ごとに

- **反射面の並び**（`walls` (P,K)、-1 詰め）
- **各反射の入射角の余弦**（`cos_theta` (P,K)）
- 到来時刻・距離・到来方向（これも幾何）

を `結果/recN/<室>_経路.npz` に残しておけば、吸音材を変えた再計算は

    E = Π_k |R(cosθ_k, α_{面_k})|²        （`loop_noredundancy.energy_from_geometry`）

という**配列の掛け算だけ**で済む。実測（テスト室）で丸め誤差 1e-15 で一致する。

★**1 つだけ落とし穴がある。**交差判定は同一平面パッチ単位で、パッチは
「同一平面＋辺で連結＋**同じ材料**＋同じ法線」でまとめている。つまり
**材料の割り当て方を変えるとパッチの切れ目が動き、見つかる経路も変わる**。

- 材料の**値**（吸音率）を変えるだけ → パッチは同じ。**使い回せる**
- 材料の**分け方**が変わる（隣り合う同一平面の面が同じ材料になる／別になる）
  → パッチが変わる。**使い回せない**

そこで保存時に**指紋**（三角形の頂点と法線・パッチの分け方・音源・受音点・
音線数・最大反射回数・受音球・両面判定）を残し、読むときに突き合わせる。
食い違ったら理由を告げて①からやり直す。**吸音率の値は指紋に入れない。**

`clear_results()` はこの npz を消さない（`pj.KEEP_ON_CLEAR`）。
作り直すのに音線追跡が丸ごと要るうえ、古いかどうかは指紋で分かるため。

### 条件を切り替える／一括で回す（依頼 2026-08-21）

> 条件入力画面で、どの条件で計算するかファイル選択できる、という認識ですか？
> 同一フォルダ内に、複数条件のファイルを入れる予定です。
> おそらく、DXF のファイル名は物件名や部屋名、条件表のファイル名は条件名にすると
> 思うので、それらを保存する結果ファイルなどの名前に使ってください。
> また、複数条件やる場合、一括で回せると嬉しいです。

**ファイル名がそのまま名前になる。**

    結果ファイル名の頭 ＝ 対象室名 ＋ 条件名
                        ↑              ↑
                        DXF のファイル名  材料条件表のファイル名

| | 決め方 | 実装 |
|---|---|---|
| 対象室名 | 条件入力の「対象室名」欄。**空欄なら DXF のファイル名** | `Project.room_label` |
| 条件名 | **条件表のシート名**。優先は ①明示したシート → ②条件表のファイル名（既定名は除く） → ③**先頭シート名** | `Project.condition_label` |

    研修室.dxf ＋ 条件表.xlsx のシート「吸音追加案」 → 研修室_吸音追加案_rt.csv

★★**シートを選ばなくても条件名が付く**（2026-09-06 ユーザー判断。
不具合報告 WIN240377 の ②）。`condition_table.sheet_of()` は指定が無ければ
**条件表の先頭シート**を使うので、**材料は実際にそのシートのものが使われている**。
名前を空にすると「どの条件で計算したか」が結果に残らない。
しかも `inverse_square` / `frequency_response` / `report_inverse_square` は
シートを数え上げて条件名を立てるため、**1 つの `結果/` の中で
`室_まとめ_….csv` と `室_現状_逆二乗.csv` が混在していた**。

- ★★**実行の頭で `run_project._freeze_condition_name()` が焼き付ける**。
  条件表は計算の**途中**で作られる（`_update_condition_table` は面の情報が要るので
  `process` のあと）ので、焼き付けないと**同じ 1 回の実行の中で名前が変わる**
  （`室_吸音率と理論値.csv` と `室_現状_まとめ_….csv` が混在した。実際に踏んだ）
- ★**条件表がまだ無いときは `ct.FIRST_SHEET`（`現状`）を先取りする**。
  しないと「1 回目は名前なし・2 回目から名前あり」になり、
  **描き直し（`--redraw`）やまとめ表の作り直しで名前が変わる**
- ★**`project.json` には書き戻さない**（`save()` のあとに立てる）。
  利用者が選んでいないシート名を設定として残さないため
- `Project._fallback_sheet()` は**その Project の間は答えを凍結する**
  （途中で条件表ができても名前が動かないように）
- まとめ表と Excel は `RESULT_FILES` に無く `clear_results()` の対象外なので、
  書いたあとに **`Project.drop_old_names()`** で昔の名前を消す
  （残ると結果フォルダに並んでどちらが最新か分からなくなる）
- ★**計算済みの結果を読むときは必ず `name_candidates()` を通す**。
  `inverse_square.read_levels()` だけ `prefixed()` で 1 通りしか組んでおらず、
  **「先に計算してください」で止まっていた**（2026-09-06 に修正）

条件表は条件入力ウィンドウの「条件表（xlsx）」で選び、条件は
「条件（シート）」のコンボボックスで選ぶ。用意が無ければ「条件表を作成」で作る。

**一括計算**は「全条件を一括 ▶▶」ボタン、または

    python run_project.py <フォルダ> --conditions              … フォルダの条件表を全部
    python run_project.py <フォルダ> --conditions 現状.csv 案A.csv

`run_conditions()` が条件を順に回す。**1 件目で音線追跡まで済ませ、
2 件目以降は経路を使い回してエネルギーだけ計算し直す**（上記 F-9）。
最後に**条件を横に並べた比較表**（`<室>_まとめ_条件比較.csv`）を作り、
条件ごとの Excel に「条件比較」シートを入れる。

`ray` と `both` では `summary.write_ray_condition_summary()` が音源別・合成別の棚から音線法の指標 CSV を読み、全受音点を平均して `<室>_まとめ_条件比較_音線法.csv` と同名の Excel を作る。条件名は計算の冒頭に確定したものを引き継ぐ。必須の結果が欠ける条件は棚・受音点・不足した項目を知らせて飛ばす。

★**条件に依らないファイルは条件名を付けない**（`pj.ROOM_SCOPED_RESULTS`）。
経路の npz（使い回すため）と音線軌跡（形は吸音に依らないため）の 2 つ。

### condition_table.py ― 条件表（依頼 2026-08-21）

★★**「作成」（`create()`）はプロジェクトフォルダ直下に固定**（2026-09-09。
ユーザー要望「条件表の作成は、選択したプロジェクトフォルダ内にしてほしい」。
不具合報告 ⑥）。それまでは `Project.condition_path`（＝画面の「条件表（xlsx）」の欄）
を対象にしていたので、**欄に前の案件の表が残っていると、新しいプロジェクトには
何も作られず、その別案件の表が `update()` で書き換えられていた**。
`update()` は材料番号と安全率は守るが**面数・面積・参考の式は書き直す**ので、
気づかないまま他案件の入力ファイルが変わる（実害あり）。

- ★「参照…」で選んだ既存の表を使うのは**読むとき**の話。「作成」は別の操作
- 計算のときは欄で選んだ表をそのまま更新するのが正しいので、
  `update(file_name=…)` で対象を切り替えられるようにし、**既定は変えていない**

「レイヤー名 → **材料番号**」の対応と吸音率を **1 つの Excel** で持つ。

```
プロジェクトフォルダ/条件表.xlsx

  シート「吸音率」      ← PJ で使う材料の一覧。**1000 材料ぶんの枠**
    番号,材料名,63,125,…,8000,種類,備考
     1 ,スチールドア,0.15,0.29,…,残響室法,
    （番号は `=ROW()-1`。**行の位置がそのまま材料番号**。種類はドロップダウン）

  シート「現状」        ← **条件 1 つ ＝ シート 1 枚。シート名が条件名**。30 行の枠
    番号,区分,レイヤー名,材料番号,安全率,材料名（参考）,面数,面数（パッチ）,面積_m2
     1 ,レイヤ,01__研修室_壁_扉,1,,=IFERROR(VLOOKUP($D2,吸音率!$A$2:$B$1001,2,FALSE),""),2,1,3.3

  シート「吸音追加案」  ← シートを複製して番号を書き換えるだけ
```

#### 枠の数と表示（ユーザー指定 2026-08-21）

| | 数 | 定数 |
|---|---|---|
| 吸音率の材料 | **1000** | `MATERIAL_SLOTS` |
| 条件シートのレイヤ | **30**（式も 30 行ぶん） | `LAYER_SLOTS` |

吸音率・安全率は**小数 2 桁**、面積は**小数 1 桁**、面数は整数で表示する
（`ALPHA_FORMAT` / `AREA_FORMAT` / `COUNT_FORMAT`）。

#### ★★「面数」と「面数（パッチ）」は別物（2026-09-16。不具合報告 ⑬）

モデルを作った人から「面数がやけに多い」と指摘された。数え方が違うだけだった。

| 列 | 中身 | 出どころ | 階段教室 |
|---|---|---|---:|
| `面数` | **三角形に割ったあとの枚数**。n 角形は必ず n−2 枚になるので**必ず増える** | `model.layer_counts` | 779 |
| `面数（パッチ）` | **計算が 1 枚として扱う数**（同一平面パッチ）。モデル作成者が数える面数に近い | `condition_table.layer_patch_counts()` | 223 |
| （参考）他ソフトの面数 | — | — | 241 |

- ★**数え方は本番と同じ呼び方**にする（`mesh_method.coplanar_patches()` に
  **材料も渡す**）。ここだけ別の数え方にすると、表の値が計算の実体とずれる
- ★**同じパッチが 2 つのレイヤにまたがることがある**（同一平面で隣り合い、
  材料も同じとき）。そのときは両方に数えるので、**合計は室全体のパッチ数より
  多くなりうる**。レイヤごとに並べる表なので、これが素直な数え方
- ★**どちらも参考列**。読むときは見ない（入力は「材料番号」と「安全率」だけ）
- ★**数えられなければ列を空のままにする**（0 と書くと「面が無い」と誤読される）。
  理由は黙って捨てずに出す
- 半数の画層はパッチ数が**ぴたり一致**した（反射板 42・床_階段 24・天井ボード 8）。
  こちらが少ない側は**まとめた分**（`PHP_後壁` は 6 面 → 1 枚 23.84 m²）で、
  まとめるのが正しい（三角形単位だと「同じ壁の隣の三角形に当たった」だけで
  バックトレースが経路を却下する）

#### ★安全率（例 0.8 掛け）

「吸音率を見過ぎないように間引く」ための係数。**未入力なら掛けない。**
★**カタログ値（吸音率シートの値）に掛けてから垂直入射へ変換する**
（`absorption_table()`）。順番が逆だと意味が変わる。
実測（研修室・全レイヤ 0.8）：平均 α 1 kHz が 0.539 → 0.443、
理論 T30 が 0.198 → 0.261 s（安全側に動く）。

★★**掛けた表は `procedure.process(absorption_table=…)` で本計算へ渡す**
（2026-09-20。不具合報告 ⑱）。それ以前は `procedure` が `material_library` から
**自前に組み立て直していた**ので、`run_project._absorption_table_for()` で掛けた
安全率が**本計算に届いていなかった**（`_model_for()` が作るモデルは
**経路キャッシュの指紋づくりと作図チェックにしか使われない**）。
実案件で条件を複製して安全率を入れて回したところ、パルス列のエネルギーも
吸音率と理論値も平均吸音率も**1 ビットも変わらなかった**。警告も出ない。
**吸音を見過ぎる＝危険側**に外れるので実害がある。

- ★`procedure` は**出来あいの表を渡されたら組み立て直さない**。
  これで指紋づくり・作図チェックと本計算が**同じ表**を見る
- ★**材料一覧が無いのに安全率が書いてあるときは警告する**（黙って捨てない）
- ★`read_dxffile` は `Mesh.material` に**レイヤ名**を入れる（材料名ではない）ので、
  **安全率の有無でパッチの切れ目は動かない**＝経路キャッシュは無効にならない

#### ★更新は「その場で直す」

既存の xlsx は**書き直さない**。利用者が作った体裁（列幅・書式・番号の式・
列の並び・増やした列）を壊さないため、**見出しの文字から列を探し**、
面数・面積・参考の式だけを書き換える（`_update_book` / `_columns_of`）。
足りない列（安全率・材料名・**面数（パッチ）**）は**空いている列に足す**
（間に挿し込むと既にある `VLOOKUP($D2,…)` の参照がずれるため）。
★置き場は**見出しが埋まっている間は右へ送り、最初の空き列**（`_ensure_columns`）。
離れた場所にある利用者の列を飛び越しはしないが、**空いている列にしか書かない**
ので、前からある表に足しても中身は壊れない。
★これがあるので、**前からあるプロジェクトの条件表も次の計算で列が増える**
（作り直さなくてよい）。

#### ★入力は「材料番号」と「安全率」だけ（ユーザー指摘）

> 材料名だと、全角・半角とかのミスタイプを誘発する可能性が高いので。

そこで**番号を入力する列**を作り、材料名は隣に**参考として出す**。
参考の列は `VLOOKUP` で吸音率シートを引くので、Excel 上で番号を入れれば
その場で名前が出る。**読み込むときは番号の列しか見ない**（名前の列は人向け）。
番号は数値として書く（Excel で並べ替えられるように）。

#### ★吸音率は条件シートに載せない（ユーザー指摘）

> 条件表に吸音率のデータを載せるのは、ミスリードを誘発するのでやめて欲しいです。

条件シートには α を一切書かない。吸音率は「吸音率」シートにだけ置く。
そのぶん**PJ 固有の吸音データをこの 1 ファイルに閉じ込められる**
（`library_from_book()` が材料一覧として読むので `absorption.csv` は無くてもよい。
`run_project._library_for()` が「吸音率シート → 吸音率 CSV」の順で探す）。

#### 作る・選ぶ

| したいこと | やり方 |
|---|---|
| DXF のレイヤから新しく作る | 設定画面の**「条件表を作成」**（`create()`）。`python condition_table.py <フォルダ>` でも |
| 用意したものを使う | 設定画面の「条件表（xlsx）」で**ファイルを選ぶ**（`参照…`） |
| 条件を選ぶ | 設定画面の**「条件（シート）」**のコンボボックス |
| 条件を増やす | Excel でシートを複製して名前を変え、番号を書き換える |
| 全条件を回す | 「全条件を一括 ▶▶」／`--conditions`（**シートごとに 1 条件**） |

#### 更新の約束（★ここを崩さないこと）

**利用者が書いた「材料番号」は絶対に上書きしない。**
`update()` は既存の全シートを読み、番号はそのまま残して面数・面積と参考の式だけ
書き直す。新しいレイヤの行だけを足し、モデルから消えたレイヤは区分を
`（モデルに無し）` にして残す（消すと前の設定が分からなくなる）。

#### 区分（いまある値と、将来ありうる値）

| 区分 | 意味 | 入力か記録か |
|---|---|---|
| `レイヤ` | DXF のレイヤに材料番号を割り当てる | **入力** |
| `面ごとの指定` | `face_editor` で面を選んで貼った材料 | 記録 |
| `（モデルに無し）` | 前は書いてあったが、いまのモデルに無いレイヤ | 記録 |

**将来ありうるもの**（まだ実装していない。2026-08-21 にユーザーから
「区分は必要ですか？」と聞かれたので、可能性を書き残しておく）:

- `追加吸音` … 客席・人・什器のように**形を作らず面積だけで足したい吸音**
  （等価吸音面積 A [m²] を直接足す。実務でよく使う）
- `グループ` … 複数のレイヤをまとめて 1 つの材料にする行

★区分が要らないと決めたら、`面ごとの指定` と `（モデルに無し）` を別シートに
移してから列を落とす。**記録の置き場が無くなるので急に消さない。**

#### 昔の形も読める

`材料条件表.csv`（2026-08-21 の日中の形。3 列目が材料名）もそのまま読める。
ただし**既定名の CSV は xlsx があれば条件に数えない**
（移行後に同じ内容が 2 条件として並ぶのを防ぐ）。
名前を付けた CSV（`別案.csv` など）は条件として扱う。

### workbook.py ― 結果一式の Excel（依頼 2026-08-21）

> CSV の方が、逐次読み込む際に都合が良いですか？ .xlsx でまとめた方が、
> グラフを作ってもらうのも、テンプレに当てこむだけ、というのが出来るかなと。
> ソフトで読み込む用のデータと、体裁を整える用のファイルを分けても良いかも。

**分ける**のが答え。CSV はそのまま残し、その上に Excel を 1 枚かぶせる。

| | CSV | Excel |
|---|---|---|
| 誰が読むか | プログラム（`--redraw`・まとめ表・他ソフト） | 人（報告書・打ち合わせ） |
| 良いところ | 1 行ずつ読める・差分が見える・文字コードだけで開ける | 1 枚で全部見える・**グラフ付き**・体裁を作れる |

`結果/<室>_結果一式.xlsx` に 7 シート（概要・残響時間・明瞭度・音圧レベル・STI・
吸音率と理論値・材料条件表）。まとめ表の CSV を読んで並べ直すだけなので
**計算はやり直さない**。グラフは openpyxl のネイティブ図（Excel で編集できる）。

`--template 雛形.xlsx` を渡すと**雛形を開いて同じ名前のシートに値だけ書く**。
雛形側のグラフ・書式・ロゴは残る。**書き出す位置は必ず A1 から**にしてあるので
雛形のセル参照がずれない。雛形に無いシートは作るが、**雛形のシートは消さない**。

openpyxl が無い環境では Excel だけ作れずに済む（CSV は書ける）ようにしてある。

### setup_window.py ― 条件入力（tkinter）

**tkinter（標準ライブラリ）で書いている。依存を増やさないため。**
3D 表示が要るところは PyVista 側の別ウィンドウに任せる。

`ask()` が `(Project, 'run'|'normals'|None)` を返すだけなので、
将来 PySide6 などに載せ替えるときもこの契約を守れば `app.py` は変えずに済む。

**「対象室・条件名」欄がそのまま結果ファイル名の頭になる**
（2026-08-21。空欄ならフォルダ名）。容積の「モデルから見積もる」は
容積と**総表面積・平均自由行程 4V/S** も出す（参考値。ユーザー要望）。

### reverberation.clarity_measures() ― 明瞭度系の指標（G-4）

残響指標が「どれだけ長く響くか」を見るのに対し、こちらは
「**初期の音が後から来る音に対してどれだけ強いか**」を見る。会議室・教室で効く。

| 指標 | 定義 | 用途 |
|---|---|---|
| C50 | `10 log10( ∫₀^50ms p² / ∫_50ms^∞ p² )` [dB] | 音声 |
| C80 | 同上、境目 80 ms [dB] | 音楽 |
| D50 | `∫₀^50ms p² / ∫₀^∞ p²` [0〜1] | 音声（C50 の言い換え） |
| Ts | `∫ t·p² / ∫ p²` [s] | 重心時刻。小さいほど明瞭 |

**時刻の起点は直接音の到来時刻**にする。音源から受音点までの伝搬時間ぶん、
インパルス応答の先頭には無音があり、そこを含めると 50 ms の窓がずれるため。

★**起点は「ピークより 20 dB 低いレベルを最初に超える点」**（ISO 3382-1。
`_onset_index`。2026-09-05 に変更）。それ以前は各バンドで**エネルギーが最大になる時刻**
（`argmax`）を直接音としていたが、2 つの問題があった。

1. 強い初期反射が直接音より大きいと、起点がその反射まで飛ぶ
2. **帯域フィルタを通すと直接音のパルスが時間的に広がる**ので、低域では `argmax` が
   真の立ち上がりより**あと**に来る

`test.dxf` の実測で、起点は 63 Hz が 18.6 ms → 3.4 ms、125 Hz が 44.1 ms → 1.4 ms へ動き、
**C50 が 63 Hz で 17.1 dB、125 Hz で 9.0 dB 下がった**（それまで過大に出ていた）。
500 Hz 以上は 0.4〜1.1 dB の差にとどまる。

### 音源が複数あるとき ― 1 点ずつ回して、見方を選ぶ（⑨。2026-09-15）

**きっかけ**：不具合報告 ⑨。`run_project._source_of()` が `model.source_points[0]` を
返し、`procedure.process()` の引数が単数だったため、**音源を 2 点描いても
2 点目が黙って捨てられていた**。警告も出ないので、実案件（階段教室）では
3 回・延べ 4 時間ぶんの計算がすべて S1 だけの結果になっていた。

ユーザー指示（2026-09-15）:

> 複数音源の場合は、音源 1 つずつ計算して。その後、S1 の場合の結果を見るのか、
> S2 の結果を見るのか、S1 と S2 の結果の平均を見るのか、S1 と S2 の
> インパルス応答を重ね合わせてそこから結果を出すのか、重ね合わせる場合
> 時間遅れを考慮するのか、結果の見方は選択できるようにして欲しい。

#### 置き場

    結果/                      ← 音源にも受音点にも依らない（吸音率と理論値・測定点・開いた辺）
      src1/                    ← 音源 1（音線軌跡はここ。音源に依るので）
        rec1/ rec2/ …          ← 受音点ごと（中身は従来と同じ）
        <室>_<条件>_まとめ_*.csv ＋ 結果一式.xlsx
      src2/ …
      合成_平均/                ← 見方（`source_mix.py` が作る）
      合成_重ね合わせ/
      合成_重ね合わせ_時間差なし/

★**音源が 1 点だけのときは `srcM` の段を作らない**（`結果/rec1/` のまま）。
点が 1 つしかないのに深くすると、それまでのプロジェクトと置き方が変わる。

| 結果 | 受音点に依る | 音源に依る | 置き場 |
|---|---|---|---|
| `pulses` / `ir` / `rt` / `decay` / `clarity` / `spl` / `sti` / `paths` | ○ | ○ | `結果/srcM/recN/` |
| `raylog`（音線軌跡） | — | ○ | `結果/srcM/` |
| `room`（吸音率と理論値）/ `points`（測定点）/ `open_edges` | — | — | `結果/` 直下 |

`pj.SOURCE_SHARED_RESULTS` が 3 つ目の区分。`Project.result_dir(shared=, source_shared=)`
が振り分ける。まとめ表と Excel も棚ごとに作る（`summary.results_root()`）。

#### 3 つの「見方」の違い（★ここが判断の分かれ目）

| 見方 | 何を表すか | 干渉 | 作り方 |
|---|---|---|---|
| **平均**（`合成_平均`） | 音源位置ごとに測って平均する **ISO 3382 の作法** | 起きない | 音源ごとの指標を平均（音圧レベルだけ**エネルギー平均**） |
| **重ね合わせ**（時間差あり） | **2 台を同時に鳴らした**ときの音（PA など） | 起きる | 電気遅延を適用した音源別の波形を加算 |
| **重ね合わせ_時間差なし** | 伝搬距離の違いによる到達時刻のずれを消した形 | 起きる | 音源ごとに応答を作り、**波形をずらして**足す |

★**平均のとり方は行ごとに決める**（`_average_rows(tables, energy=_energy_columns(...))`）。
`spl.csv` は区分付きの表で dB でない行（`音源距離_m`）も混じるため、
**項目名が `_dB` で終わる行だけ**をエネルギー平均にする。

★★2026-09-18 に**行ごとに指定できる形へ直した**（不具合報告 ⑮）。
それまでは表を丸ごと 2 通り（算術・エネルギー）平均してから dB の行だけ
差し替えていたので、**見出しの行（`63, 125, …, 8000`）まで数値として平均**していた。
エネルギー平均では `10^(8000/10)` がオーバーフローして見出しが `inf` になり、
音源が複数のプロジェクトでは**毎回 `RuntimeWarning` が出ていた**
（差し替えで捨てられるので出力は正しかったが、本物の異常が埋もれる）。
実データ 220 表で**直す前と 1 文字も変わらない**ことを確認済み。

★★**時刻をずらしたパルス列をまとめて合成してはいけない。**
`impulse.impulse_response` は**到来時刻から伝搬距離を出す**
（`振幅 = √E /(t·c)`）ので、時刻を 0 に寄せると距離 0 になって発散する
（2026-09-15 に実際に踏んだ。残響時間の表が全部空になった）。
音源ごとに**正しい時刻のまま**合成してから、時間差なしなら最初の到来を揃え、`impulse.delay_waveform` で電気遅延を掛けて足す
（`source_mix.aligned_impulse`）。
★**音圧レベル・STI はパルス列から出すが、`sound_level` は距離を別引数で受ける**ので、
時刻だけずらしたパルス列を渡してよい。

検算（テスト [50]）:
・同じパルス列を 2 つ重ねると音圧レベルが **+3.010 dB**（エネルギー和）
・`test.dxf` 改（音源 2 点）で、平均 6.868 dB / 重ね合わせ 9.879 dB
  ＝ 平均 + 3.01 dB（音源が 2 つなので合う）

音源.xlsx の利得は共通 PWL に対する音源別の相対値。`procedure.process` は `PulseList.emission_direction`（経路キャッシュ版3以降）から帯域別の放射重みを求める。`RayRecorder` と `reweight_log` も同じ重みを初期方向に適用する。

★**`project.json` に音源を書き戻さない**（`_run_sources` は `save_settings=False`）。
書き戻すと `source` が 1 点に固定され、次回から 1 点目しか回らない
（2026-09-06 に一括実行で踏んだのと同じ落とし穴）。

設定は `source_combination`（設定画面の「音源が複数のとき」）。
虚像法の見方だけ後から足すときは `python source_mix.py <プロジェクト>`。
音線法の見方は本計算中の音源別エコーグラム、直接音の区間・エネルギー、
電気遅延適用済みの波形を使う。重ね合わせはエネルギーを遅延して足し、
残響時間・減衰曲線・明瞭度・音圧レベルを計算する。波形は音源別の振幅和。
STI は音源ごとの変調成分の複素和に電気遅延の位相を掛けて足し、時間差なしでは初到来の時刻をそろえる。
平均は音圧レベルをエネルギー平均し、残響時間・明瞭度・STI を算術平均する。
受音点別の `sti_音線法.csv` は虚像法と同じ横並びの帯域で、`音線法_結果.xlsx` の STI シートにも収める。
どちらも同じ `合成_…/recN/` に音線法の名前付き CSV と Excel を書く。
`calc_method = both` では虚像法の結果と共存し、計算情報に音源数・出力件数・秒数を記録する。

#### ★★棚（`source_tag` / `source_index`）は持ち回らないと落ちる

`source_tag` と `source_index` は**保存する条件ではない**ので
`pj.DEFAULTS` に入っていない。そのため

    sub = pj.Project(project.folder,
                     **{k: getattr(project, k) for k in pj.DEFAULTS})

で作り直すと**棚が落ちて `結果/recN/` を見にいく**。受音点ごとに `Project` を
組み直す箇所では `source_tag` / `source_index` も一緒に渡すこと
（`source_mix.tagged()` を通すのが確実）。

2026-09-16 に実案件（階段教室・音源 2 点）で 2 件踏んだ（不具合報告 ⑪ ⑫）。

| どこ | 症状 |
|---|---|
| `project.has_results()` | 棚を見ておらず、計算済みでも「結果がありません」。**条件入力の「前回の結果を見る」が押せない**（「計算結果あり」の表示も出ない） |
| `view_images.load_sets()` | 棚が落ちてパルス列が見つからず、**虚音源のタブが出ない** |

`has_results()` は**棚を指している `project` はその棚だけ**を見る
（指定を無視して他の棚で True を返さない）。棚を指していなければ
`結果/` 直下 → `結果/src1/` → … の順に見る。

#### 同型の直し（2026-09-16。上と同じ日に片付けた）

報告書が「未検証」として挙げていた 2 か所に加え、**同じ形が 3 か所**あった。
どれも受音点ごとに `Project` を組み直すところ。

| どこ | 直し方 |
|---|---|
| `inverse_square.read_levels()` | `sx.tagged()` で棚を引き継ぐ |
| `summary.write_condition_summary()` | 同上 |
| `frequency_response._reverberation_time()` | `_on_shelf()` に集約 |
| `frequency_response`（受音点ごとのパルス列） | 同上 |
| `frequency_response.write_csv()` | 同上 |

★**棚を引き継ぐだけでは足りない**。`inverse_square` / `frequency_response` /
`report_inverse_square` は `Project.load()` から始まるので、**そもそも棚を
選んでいなかった**（`結果/` 直下を見て「先に計算してください」で止まる）。
`main()` で **`sx.default_shelf()`** を通し、1 番目の音源を開いてそう言うようにした
（`app.py` と同じ作法）。

★**組み直すときは `source_mix.tagged()` を通す**のが確実。
`pj.DEFAULTS` から写す形を新しく書かないこと。

まだ残っているもの（音源が 2 点以上のときに効く）:

- `run_project.run_conditions()` の Excel 作り直し（:422）は棚を選ばない。
  条件の一括実行を 2 音源で回したときに出る
- `mode_shape` は結果を読まず計算し直すので、この形ではない

---

### ★★周波数バンドは「呼び値」と「厳密値」を分ける（2026-09-16）

ユーザー指示「厳密な中心周波数のほうに合わせてほしい」による。
根拠は**手元にある規格の原本**（`06_参考文献/02_規格・法律/`）で確認した。

| | 出どころ |
|---|---|
| **IEC 61260-1:2014 / JIS C 1513-1:2020** | オクターブバンド及び 1/N オクターブバンドフィルタ — 仕様 |
| **ISO 9613-1:1993** | 大気吸収（表 1 は**厳密中心周波数**で計算されている。注5） |

#### 使い分け

| | 何に使うか | 値 |
|---|---|---|
| **呼び中心周波数**（3.6） | **表・図・ファイル名・列見出し** | 63 / 125 / …、160 / 315 / 630 |
| **厳密中心周波数**（5.4.1 式(2)） | **計算に使う周波数**（空気吸収・帯域分割） | `f_m = f_r·G^(x/b)` |

- 基準周波数 `f_r` は**ちょうど 1000 Hz**（5.3）
- オクターブ周波数比 `G = 10^(3/10) = 1.995 26`（5.2.1 式(1)）＝**ベース 10**
- 変換は `absorption.exact_midband()`。★**厳密値を入れ直しても動かない**
  （いちばん近い格子点に丸めるだけ）ので、二重に掛けても安全
- 1/1 の開始周波数指定と中央寄せの汎用帯域は `OCTAVE_NOMINAL` の呼び値を順に使う。
  開始周波数が最寄りの呼び値から 1/6 オクターブ以上離れる場合はエラーにする。

#### 帯域端（5.6.1 式(4)(5)）

    f1 = f_m·G^(-1/(2b))      f2 = f_m·G^(+1/(2b))

置き場は **`absorption.band_edges()` ただ 1 か所**。フィルタ（`impulse` /
`reverberation`）も吸音率の帯域平均（`absorption_curve`）もここを通す。
★**幅が食い違うと「その帯域の値」の意味がずれる**ので、別々に書かないこと。

| | 規格（ベース10） | 以前（ベース2） | 差 |
|---|---|---|---|
| オクターブ `f2/f_m` | **1.412 538** | √2 = 1.414 214 | 0.12% |
| 1/3 `f2/f_m` | **1.122 018** | 2^(1/6) = 1.122 462 | 0.04% |
| 1/3 `f1/f_m` | **0.891 251** | 2^(-1/6) = 0.890 899 | 0.04% |

★1/3 の 0.891 25 / 1.122 02 は**規格 表 F.1 の不連続点の値そのもの**。

#### 効き方

- **空気吸収が ISO 9613-1 表 1 と一致するようになった**。呼び値 8 kHz を
  そのまま渡すと 130.0 dB/km、厳密値 7943.3 Hz なら **128.0 dB/km**（規格どおり）
- **室内音響指標への影響はごく小さい**。既知の指数減衰を入れた検算で
  T30 の誤差が 0.1〜0.3 ポイント動くだけだった（**数字を直す変更ではなく、
  規格に沿って説明できるようにする変更**）
- ★**呼び値は変えていない**ので、CSV の列名・図・報告書の数字はそのまま

---

### point_order.py ― 測定点の並び（2026-09-15）

`read_dxffile` は DXF に**出てきた順**に番号を振るので、`結果/rec1/` の 1 が
CAD のラベル（R1）と一致するとは限らない。実案件（階段教室）で
**`rec1` が R4** になっていた。

> 基本は作成順で良いですが、GUI 上で修正できるようにできないかな？（2026-09-15）

`プロジェクトフォルダ/測定点順.json` に**並び（DXF の何番目か）だけ**を持つ。
★**入力**なので対象室名・条件名の頭は付けない（`視点.json` `断面.json` と同じ）。
★**座標は持たない**。`normals.json` と同じく**点の数を控えて、合わなければ使わない**
（番号が抜けている・重複している並びも使わない）。黙って取り違えるほうが危ない。

当てるのは**モデルを読んだ直後に 1 回だけ**（`run_project._ordered()` /
`face_editor.load_model_for()`）。ここを通ったあとは、どのモジュールから見ても
「1 番目の受音点」は利用者が決めた 1 番目になる。レイヤ名（測線）も一緒に動く。

画面は設定画面の**「測定点の並び…」**（上へ・下へ・CAD の順に戻す）。
端末からは `python point_order.py <プロジェクト> --edit`、
`--reset` で `測定点順.json` を消して作成順に戻す。
★**次の計算から効く**（計算済みの `結果/recN/` は並べ替えない）。

#### ★★DXF を作り直すと並びが変わる（2026-09-20。不具合報告 ⑯）

実案件で**画層名を 1 つ変えただけ**の DXF に差し替えたら、三角形は 779 枚とも
頂点の並び順まで完全に同じなのに `POINT` の出てくる順が変わり、
**src1 が S2 に、rec3 が R5 に**なっていた。黙って番号が振り直されるので
結果を見るまで気づけず、**経路キャッシュの指紋も合わなくなる**
（実案件で 50 分回してから気づいて中止。最後まで行けば 2.5 時間）。

三方から手当てした。

1. **前回と突き合わせて知らせる**（`point_order.check_against_previous()`）。
   前回の `結果/<室>_測定点.csv` と座標を突き合わせ、**集合は同じで順番だけ違う**
   ときに、何がどう入れ替わったかと戻し方を出す。
   `run_project._ordered()` が**モデルを読んだ直後に 1 回だけ**呼ぶ
   - ★**位置そのものが変わっているときは何も言わない**（動かしたなら当然）
   - ★**`測定点順.json` は書き換えない**（知らせるだけ）。直すのは利用者の判断
   - ★返す並びは**必ず DXF に出てきた順の番号**。すでに `測定点順.json` が
     あるときは**合成して**返す（当たっている分は挙げない）
   - 戻すのは `python point_order.py <プロジェクト> --match-previous`
2. **経路キャッシュの理由に対処法を添える**（`path_cache.compare(points=…)`）。
   保存した位置が**いまの別の測定点**と一致するなら
   「★保存した位置はいまの音源の 2 番目です。順番が入れ替わっているだけかも」と出す
3. **変換の出口で並びを決め打ちにする**（`dxf_faces.sort_points()`）。
   `POINT` を**画層 → 座標**の順に並べ直すので、元の図面の `ENTITIES` の並びに
   依らず**何度変換しても同じ番号**になる。並べ直したことは実行ログに出す

---

### RTany ― 減衰曲線をどこで読むかを設計者が決める（2026-09-15）

**きっかけ**：階段教室の減衰が**二段階**（前半が速く減り、後半が遅く残る）で、
曲率 C が 125〜4k Hz で 10% を超えていた。T30 を 1 本の直線で読むこと自体に無理がある。

ユーザー指示（2026-09-15）:

> 減衰曲線の読み方を任意に読めるようにしています。RTany がそれです。
> 読み方を人それぞれが判断する方法を置いておけば良いです。
> そのうえで、自動的な数値（RT20 や 30 など）は置いておいてください。

`reverberation.measures_with_any(start_db, end_db)` が `DECAY_MEASURES`
（EDT / T20 / T30）に **RTany** を足した組を返す。**置き換えではない**——
自動の数字と見比べられないと、どこを読むべきかの判断ができないため。

| 設定 | 既定 | 意味 |
|---|---|---|
| `rt_any_start_db` | -5 | RTany の開始 [dB]。空なら RTany を出さない |
| `rt_any_end_db` | -35 | RTany の終了 [dB]。前半だけ読むなら -15 など |
| `decay_fit` | `least_squares` | ISO 3382 の回帰／`crossing`（2 点法） |

★既定を **T30 と同じ区間**にしてあるのは、「まだ何も決めていない」ことが
数字を見れば分かるようにするため（T30 と同じ値が出る）。

★**どの区間で読んだかを `rt.csv` に残す**（`RTany_start_db` / `RTany_end_db` の行）。
利用者が決める値なので、表だけ見て分からないと後から読み返せない。
非線形性 ξ も他の指標と同じように出るので、**その区間が読めるかどうかも数値で残る**
（短い区間を取ると ξ は大きくなる。読んでよいかの判断材料）。

図（`plots.reverberation`）では **RTany だけ破線**（自動の 3 本と区別する）。
まとめ表（`summary.REVERBERATION_ROWS`）にも並ぶ。

測定側の `sti_measurement` プロジェクトが同じ考え方の `RTany` を持っている
（そちらは 2 点法。こちらは既定が ISO 3382 の回帰で、`decay_fit` で切り替えられる）。

---

### LayerControls ― レイヤの一括操作を画面で共用する（2026-09-15）

2026-09-06（不具合報告 ⑦「レイヤー全選択全解除ほしい」）で**面の確認画面にだけ**
入れていたため、**結果の画面（音線・音粒子・虚音源・音圧分布）に無かった**
（2026-09-15 ユーザー指摘）。実案件の階段教室は画層が 22 種あるので、
結果画面で「床だけ見る」に 21 回のクリックが要る状態だった。

`view_model_gui.LayerControls` に 1 つだけ置き、

- `face_editor`（面の確認）
- `view_model_gui.build_plotter`（結果・虚音源・音圧分布が共用）

の**両方が同じ部品を使う**。同じものを 2 つ持つと片方だけ直る状態が続くため。

    controls = LayerControls(panel, names, notice=…, on_pick=…)
    for name in names:
        controls.add(panel.checkbox(name, True, callback), callback)

★**ボタンはチェックボックスより先に作る**（パネルは作った順に積むので、
後にするとレイヤの数だけ下に押し下げられ、ページを送らないと見えない）。
★**`SetState` も呼ぶ**（コールバックだけではチェックの四角が変わらない）。
★**数字キーは 1〜9 まで**なので、10 個目以降は「レイヤ番号」の欄で指す。

`face_editor.layer_boxes` は共通部品への**窓**（property）にしてある。
昔からの呼び名で書かれた側（数字キーの処理・試験）をそのまま動かすため。

---

### read_dxffile.check_model() ― 作図ミスの自動チェック（B-10）

計算に入る前に「そもそもモデルとして成立しているか」を機械的に確かめる。
黙って変な結果を出すより、先に指摘して直してもらうほうが早いため。
`procedure.process()` が計算前に必ず呼ぶ。

面が読めているか／音源・受音点の有無と室内にあるか／吸音率が引けないレイヤ／
重なった面／開いた辺／巻き順／ねじれ／極端に小さい面／読み飛ばした種別を見て、
`{'level': 'error'|'warning'|'info', 'message': str}` のリストを返す。

### ★★モデル（DXF）は 1 回だけ読んで使い回す（2026-09-20。高速化の提案 ①）

実案件（階段教室・779 三角形）は `read_model` 1 回に **1.74 秒**かかるのに、
**1 条件を回すのに 17 回**読んでいた（音源 × 受音点ごとに 1 回ずつなど）。
F-6「音線追跡は受音点をまたいで 1 回で済ませる」と同じ考えが、
モデルの読み込みにもそのまま当てはまる。

**重い工程はすべて材料に依らない。**

| 工程 | 吸音率の値に依るか | 材料の分け方に依るか |
|---|---|---|
| DXF の解析・三角形分割・法線・同一平面グループ | × | × |
| 容積・表面積・開いた辺・レイヤ別面積 | × | × |
| `Mesh.absorption_coefficient` | **○** | ○ |
| `Mesh.material` | × | ○ |

`read_dxffile.apply_absorption(model, table)` が**吸音率だけ貼り直す**。

- ★**`Mesh.material` は触らない。**そこにはレイヤ名（面ごとの指定があれば
  その材料名）が入っていて、**吸音率の値では変わらない**。
  だから**パッチの切れ目も動かない**＝経路キャッシュは無効にならない
- ★**バンド数はいま貼ってある吸音率の長さから決める**
  （既定 8 で決め打ちすると 6 バンドで回しているときに列がずれる）
- ★**`layer_materials` は作り直す**（『吸音率と理論値.csv』の材料別の集計がここから決まる）

使い回してよいかの鍵は `run_project._geometry_key()`。

    DXF のパスと更新時刻・大きさ／単位／法線の扱い／バンド数／
    normals.json ／ materials.json ／ 測定点順.json

★**吸音率の値は鍵に入れない**（F-9 の `path_cache` と同じ約束）ので、
**条件をまたいでも使い回せる**（材料を変えた 2 条件目は読み込み 0 回）。

- ★**並べ替えてから控える**（`po.apply` はその場で入れ替えるので、
  控えたあとにもう一度当てると二重に並べ替わる）
- ★`procedure.process(model=…)` に渡す。**このプロシージャはモデルを書き換えない**
  （読むだけ）ので、受音点をまたいで同じものを渡してよい
- ★`_face_count()`（面数の照合）には**別の控え**が要る。
  `_geometry_key` がここを呼ぶので `_model_for` の控えを使うと堂々巡りになる
- 切りたいときは `run_project.REUSE_MODEL = False`、捨てるときは `clear_model_cache()`

実測（実案件の DXF・音源 2 点 × 受音点 5 点）:

| | read_model | 読み込み | 全体 |
|---|---:|---:|---:|
| 使い回しなし | 17 回 | 41.4 s | 47.0 s |
| 使い回しあり | **1 回** | **2.4 s** | **7.9 s** |

★**結果は 1 バイトも変わらない**（`結果/` 以下の CSV を全ファイル突き合わせ）。

### ★条件の一括実行は音源ごとの棚も回す（2026-09-20）

不具合報告 ⑪ ⑫ と同型で、最後に 1 か所だけ残っていたもの
（2026-09-16 の申し送り「`run_conditions()` の Excel 作り直しは棚を選ばない」）。

音源が 2 点以上あると結果は `結果/srcM/recN/` に入るのに、
**条件の比較表（`summary.write_condition_summary`）と条件ごとの Excel** だけ
`結果/` 直下を見ていたので、「条件ごとの結果がまだありません」で終わっていた。

`project.source_folders()`（`src1` `src2` `合成_平均`…）を回し、
**棚ごとに比較表と Excel を作る**。音源が 1 点なら棚は空なので従来どおり 1 回。
組み直しは `source_mix.tagged()` に通す（`pj.DEFAULTS` に `source_tag` は
入らないので、素直に組み直すと棚が落ちる）。

### ★変換の三角形分割も「いちばん形の良い耳」を切る（2026-09-20）

`read_dxffile._ear_clip` は前から「最小角がいちばん大きい耳」を切っていたが、
**`dxf_faces.ear_clip_2d` は「最初の耳」を切っていた**ので、
変換した DXF にだけスリバーが並んでいた（実案件で最小角 1° 未満が 113 枚）。

★**枚数は変わらない**（n 角形は n-2 枚が理論的な最小）。変わるのは**形**だけ。
実測（`床_1F` に近い外周 13 点＋穴 4 点のドーナツ）:

| | 三角形 | 面積 | 最小角の中央値 | いちばん悪いもの |
|---|---:|---:|---:|---:|
| 最初の耳（従来） | 17 枚 | 430.00 m² | 18.43° | 5.82° |
| **いちばん形の良い耳** | 17 枚 | 430.00 m² | **23.96°** | **14.47°** |

あわせて**面積の無い三角形を書き出さない**ようにした（`DEGENERATE_AREA = 1e-9`）。
キーホール法は**橋の両端を 2 度使う**ので橋の根元にできる。落としても面積が
無いので形は変わらず（面積の照合にも影響しない）、残すと法線が決まらない
（`read_dxffile.face_normal` が None を返し `skipped["縮退面"]` に落ちる）。

★**スリバーそのものは落とさない。**実案件の 113 枚は**面積が 32.2 m²**
（全体の 1%）あるので、消すと本当に穴が開く。


### ★★受音点ごとの子は `project.json` を書かない（2026-09-20。不具合報告 ⑲ ⑳）

`_run_one` に来る `project` は**受音点ごとの子**（`_sub_project`）で、親と同じ
`project.json` を指している。以前はその最後で

- **使った音源を `project.source` に書き戻して保存** → 次の実行で `_sources()` が
  それを DXF より優先し、**CAD で音源を動かしても古い位置のまま回った**（⑲）
- **子の `head_azimuth`（数値）で保存** → 親の**リストが 1 点ぶんに潰れた**（⑳）

設定は親の `run()` が頭で 1 回だけ保存する。`_run_one` と `_run_source` から
`write_back` / `save_settings` の引数を外した（受け渡す先が無くなったため）。
`run_conditions` の音源の書き戻しも外した。

★**過去の実行で書かれた値は残り続ける**ので、`run()` の頭で
`_warn_stale_points()` が `project.json` の音源・受音点を DXF の点と突き合わせ、
どれとも一致しなければ知らせる（勝手に消さない。同じ食い違いは 1 回だけ）。

### ★★吸音率の各段を結果に載せる（2026-09-20。不具合報告 ㉑）

『吸音率と理論値.csv』の「材料別の吸音率」は**統計式が使う乱入射の値**で、
既定の `impedance` では `reverberation.surface_summary` が**モデルの垂直入射値を Paris の式で戻したもの**。
残響室法のカタログ値を上限（約 0.9512）で丸め、Paris 換算した垂直入射値に安全率を掛ける。
垂直入射材には直接掛ける。統計式は音線と同じ面条件を表すため、この最終値を乱入射へ戻して使う。

H-2 では `condition_table.reflection_model` が選択シートの方式を読み、`run_project` と `procedure.process` が追跡・統計式・結果表に渡す。
`random` の `sound_ray.reflection_energy` は角度に依らず $1-α$。統計式の戻し換算を省く。
`loop_noredundancy` の単経路・束・保存幾何からの再計算、`path_cache.reuse` と `ray_recorder` が同じ方式を使う。
条件別の軌跡ファイルは節点エネルギーを含む。室の結果表の追跡用の見出しも「垂直入射」「乱入射・追跡用」を切り替える。

各段の区分は次のとおり。

| 区分 | 中身 | 出どころ |
|---|---|---|
| 材料別の吸音率（カタログ値） | 吸音率シートの値。項目名に種類 | `condition_table.absorption_stages` |
| 安全率 | 掛けたレイヤだけ。値は 3 列目 | 同上 |
| 材料別の吸音率（垂直入射） | ★**音線追跡が実際に使った値** | `procedure` がモデルの面から取る |
| 上限に丸めた帯域 | 丸めた帯域だけに丸める前の値 | `absorption_stages` |

`read_room_csv` は「材料別の吸音率」しか見ないので既存の読み手は壊れない。

### ★★作図チェックの「作図ミス」は自由端だけで判定する（2026-09-20。不具合報告 ㉒）

`check_model` は開いた辺の**総数**（`open_edges` / `is_closed`）で「作図ミスです」と
判定していたので、**T字接合しか無い閉じた室でも出ていた**。自由端だけで判定し、
T字接合は情報として数だけ出すようにした。

★★**`model.free_edges` は開いていれば必ず数える**ようにした。以前は
**容積を出すとき（囲まれているとき）だけ**数えていたので、開いたモデルでは
既定値の `[]` のまま＝「数えていない」の意味になっていた。判定をそのまま寄せると
**開いたモデルに「面は閉じています」と言ってしまう**（test2.dxf：床＋壁 2 面で
`open_edges.py` は自由端 11 本と数えるのに `free_edges` は 0 だった）。
いまは `open_edges.collect` と同じ数になる。

### result_viewer.py ― 結果を見比べる（2026-09-30 ユーザー要望）

> 結果の図たちを GUI 上でも見たい。条件で比較できるようにしたい。
> 減衰曲線をエネルギー和や位相の切り替え、同時表示ができるように。デフォルトで 4 つ窓。
> ウィンドウ毎に条件やエネルギーか位相かを選択できるように。結果の図は png をそのまま
> 持ってくるのはやめて、今まで結果フォルダの図に出していたような描画を各ウィンドウで選べるように。
> 縦軸横軸を任意に設定・ホールド機能・RTany を任意に（sti_measurement を参考に）。白系。

`python result_viewer.py <プロジェクト>`（設定画面の「結果を見比べる…」からも開く）。
作りは可聴化と同じ（Python は `結果/` を読んで渡す小さなサーバ・127.0.0.1 だけ。画面は
`result_viewer.html` を Edge のアプリ窓で開く。**追加のライブラリなし**。描画は canvas）。
画面は `frontend-design` で作った（白い記録紙。**橙＝位相考慮／青＝エネルギー和**、
条件・受音点を重ねたら色＝その組・実線／破線＝足し方）。

- **窓の中身**：減衰曲線／残響時間（EDT・T20・T30・RTany・理論値）／差（位相考慮 − エネルギー和）／
  明瞭度（C50・C80・D50・Ts）／音圧レベル（位相考慮＝`spl.csv` の複素和、エネルギー和＝同じ表の
  音圧レベル。内訳・A 特性はエネルギー和だけ）／STI（MTI。足し方に依らない）／
  インパルス応答（位相考慮＝`ir.csv` の波形、エネルギー和＝パルス列。振幅／二乗 dB）／
  エネルギー時間曲線（どちらも 5 ms 移動平均）／到来方向（真上から・正面が上）／吸音率
- **窓ごと**に条件（複数）・受音点（複数。周波数特性は「平均」も）・音源の棚・足し方・帯域・
  指標・軸（自動／範囲・縦軸の対数）を持つ。**ホールド**は今の線を灰色で残す（帯域をまたいでも残る）
- **RTany** は帯域ごとに開始・終了 dB を決める（sti_measurement の `analysis_tab` と同じ考え）。
  既定は `project.json` の `rt_any_start_db` / `rt_any_end_db`。★**画面の中だけの読み方**で、
  結果ファイルは書き換えない。並びと一緒に `見比べ.json` に残せる
  - ★**条件ごとにも決められる**（2026-09-30 ユーザー要望）。左の欄の「対象」で条件を選んで変えると
    その条件だけの区間になる（「● 個別」の印）。個別が無い条件は「全条件（共通）」で読む。
    `見比べ.json` の `rtany` は `{"*": {帯域: [開始, 終了]}, "<条件>": {…}}`（昔の帯域だけの形は共通として読む）。
    減衰曲線の凡例に `RTany(-5〜-25)` と区間を出す
- ★**インパルス応答（位相考慮）は帯域を通したあとの最大で正規化**（2026-09-30 ユーザー指摘。
  以前は広帯域の最大で割っていたので、帯域を選ぶと最大が 1 にならなかった）
- ★条件・受音点を重ねる色は**赤・青・緑・紫・橙…**（同日ユーザー指摘「黒・緑だと見にくい」）
- ★★**位相考慮の減衰曲線は `ir.csv` から本体と同じ手順で作り直す**（`reverberation.decay_curves`。
  帯域幅・`decay_fit` も合わせる）。`decay.csv` は 1 ms に間引いてあるので、そこで読むと
  RTany（−5〜−25 dB）が本体の T20 と 0.5% ほど食い違った。いまは**本体の rt.csv と一致**する
  （テスト [63]。`ir.csv` が無いときだけ `decay.csv` を使う）
- ★エネルギー和（`energy_sum.py`）は案件フォルダの `エネルギー和の読み取り.py` と同じやり方で、
  研修室の条件0-1 で**表の値と一致**（差 0.00005 以下＝丸めだけ）。**既存の結果ファイルは変えない**
- 受音点の平均は `summary.py` と同じ（**音圧レベルはエネルギー平均**、ほかは算術平均）
- 置き場：窓の並び → `<プロジェクト>/見比べ.json`（入力なので頭を付けない）、
  画像 → `図/見比べ/`（**上書きしない**。同名なら `_2`）
- ★`table.read_sectioned_table` の `values`（3 列目）は項目名で引くので、**同じ名前が後の区分に
  出てくると上書きされる**（`吸音率と理論値.csv` の「垂直入射」区分は面積が空欄なので、
  材料の面積が空になる）。見比べる画面は吸音率の面積をファイルから直に読んでいる。
  `project.read_room_csv` も同じ影響を受ける（別件で要確認）

音線法の音源別・合成は条件名に「（音線法）」を付けて並べる。エコーグラムから減衰と RTany を求め、保存済みの指標と合成波形を使用時に読む。
到来方向には `pulses_音線法.csv` の帯域別受音エネルギーをそのまま使い、進行方向を反転して虚像法と同じ方位に表示する。反射では受音球に入った区間の向きを追跡とともに保存する。個別と 2 通りの重ね合わせを比較できる。

### auralize.py ― 可聴化（2026-09-26 ユーザー要望）

> 計算したインパルス応答をドライソースに畳み込みをして，可聴化したい。
> 再生を続けながらも，畳み込む ON/OFF の切り替えや条件の切り替えが即座に効くように。
> 可能であれば，マイク入力を畳み込んでスピーカ等へ出力できる機能も。
> 元音源の波形を表示し，選択した場所から再生，選択した範囲をループ再生など。

`python auralize.py <プロジェクト>`（設定画面の「可聴化…」からも開く）。
音線法の音源別・重ね合わせの波形も既存の一覧で選べる。共通利得を虚像法・音線法に適用する。

**作り**：Python は `結果/` を読んで渡すだけの小さなサーバ（標準ライブラリの
`http.server`。**127.0.0.1 だけで待ち受ける**）。★同じ PC の別のサイトからの要求は
`local_request()` が `Host`・`Origin`・`Sec-Fetch-Site` を見て 403 で弾く（2026-11-02。
見比べ画面も同じ関数を使う。テスト [69]）。画面は `auralize.html` を
Edge / Chrome の**アプリ窓**（`--app=`）で開く。**追加のライブラリは入れていない**。
リアルタイムの畳み込み（分割 FFT）・マイク入力・出力先の切り替え・波形の描画が
ブラウザ（Web Audio）にそろっているため。

| 決めごと | 中身 | 理由 |
|---|---|---|
| ★★**開いたときは並べるだけ** | 中身は使うときに読む。T20/T30/EDT は画面に出ている分の `rt.csv`、応答は温める分だけ。読んだ応答は 48 本まで覚える | 実案件（階段教室）は応答 **1,040 本 × 7.4 MB ＝ 7.7 GB**、しかも OneDrive の共有フォルダで**クラウドにしか無い**。1 本 1 秒弱で落ちてくる |
| ★★**音量の比を保つ** | **並びの先頭の応答（最初の条件・src1・rec1）**を基準にした**共通の 1 つの係数**（`Catalog._gain`）だけを掛ける。カードの「音量」はその基準に対する dB。ブラウザ側も `disableNormalization: true` | 応答は `振幅 = √E/(t·c)` で絶対値を持つ。条件ごとに正規化すると「吸音を増やすと静かになる」「遠い受音点は小さい」が聞こえなくなる |
| ★**周波数の変換はサーバで** | ブラウザの出力周波数（多くは 48 kHz）へ `resample_poly`。★**`fs_in/fs_out` を掛ける** | `ConvolverNode` は再生と同じ周波数の応答しか受けない。畳み込みは「サンプルの和」なので、掛けないと 44.1→48 kHz で +0.74 dB 大きく出る（テスト [62]） |
| ★★**切り替えは「温めておいた畳み込み」の音量を渡すだけ** | 選んでいる受音点・音源位置の条件を最大 12 本、**入力を聴かせたまま**音量 0 で走らせておき、40 ms で渡す | 新しく作った畳み込みは過去の入力を知らないので、切り替えた瞬間に**響きの尾が途切れる**。温めておけば履歴を持ったまま替わる |
| 響きの ON/OFF | 元の音と響きを 40 ms でクロスフェード。畳み込みは止めない | 同上（ON に戻した瞬間から尾がある） |
| 聴き方 | 既定は**モノラル**（L+R）。ステレオのままも選べる | 応答は 1 ch（無指向の受音点）。点音源として聴くのが素直 |
| ★**ハウリング対策**（スピーカで鳴らすとき。2026-09-26） | マイクの欄で個別に ON/OFF。①**周波数シフト**（既定 +5 Hz。AudioWorklet でヒルベルト FIR 511 タップ＝5.3 ms の遅れ → `y = x·cos φ − H[x]·sin φ`。**マイクを畳み込んでいるときだけ**出力の手前に挟む）②**ゲート**（包絡がしきい値を下回って 0.25 s 待ってから 0.15 s で閉じる。入力の大きさとランプを出す）③**エコーキャンセル**（`getUserMedia` の `echoCancellation`。切り替えるとマイクをつなぎ直す）。雑音抑圧・自動音量はいつも切る | 実測（オフライン描画）：シフトの逆側の成分は 300 Hz で −79 dB・1 kHz で −107 dB。★**100 Hz では −17 dB**（FIR の長さの限界。長くすると遅れが増えるので 5 ms に留めた）。★**奇数番目のタップを回すと全部 0**（M = 255 が奇数なので係数があるのは偶数番目。最初これで踏んだ） |
| ★**マイクのまま一時停止** | 再生ボタン／Space で「停止 ⇄ 再開」。マイクはつないだまま、畳み込みへ送る音量だけ 0 にする。入力の波形とゲートの表示は動き続ける | 設定を確かめる間に止めたい（ユーザー要望） |
| 振り切れ防止 | 出力の直前にリミッタ（`DynamicsCompressor`、-1 dBFS・20:1）。外せる | マイク入力や響きの長い条件で耳を守る |
| 画面が閉じたら止まる | 画面が 5 秒ごとに `/api/ping`、閉じるときに `/api/bye`。★途絶えてから **150 秒**で止まる | 窓を最小化するとブラウザは定期処理を 1 分に 1 回まで間引くので、短くすると聴いている最中に止まる |

**置き場の読み方**：`結果/[srcM/]recN/<室>_<条件>_ir.csv`。条件は**ファイル名から室名の頭を外した残り**、
音源位置と受音点はフォルダ名。★**棚（`srcM` / `合成_…`）と `recN` 以外のフォルダには降りない**（`旧_単一音源S1のみ_260915` のような控えを拾わない）。条件は**数を数として**並べる（条件2 → 条件10）。カードの T20 / T30 / EDT は同じ場所の `rt.csv` の中音域（500・1k Hz）の平均、
小さな減衰曲線は全帯域のシュレーダー積分（応答を読んだらブラウザで描く）。

**波形の緑青の帯（室の響きの包絡）**は、元の音の列ごとの二乗平均を応答の二乗（エネルギー）で畳み込んだ
**見積もり**（位相を捨てた無相関の近似）。元の音はピークで描いているので、元の音の波高率を掛けて同じ物差しにしている。
拡大しすぎる（応答が 8000 列を超える）と重いので描かない。

**ドライソース**：★音声本体は Git 管理外（public のため）。一覧とコピー手順は `ドライソース/README.md`。リポジトリ直下の `ドライソース/`（共通）と、プロジェクト直下の `ドライソース/`（その案件だけ）を探す。
★**置けば並ぶ**：一覧は `/api/sources` のたびにフォルダを見直す（控えなし）ので、画面の「一覧を更新」だけで足りる（結果は読み直さない）。**サブフォルダも見る**（名前は `坂吉/声`）。
★**画面へ落とした音は共通の `ドライソース/` に保存**（`save_dry`。上書きしない：同じ中身ならそのまま、違えば `名前_2.wav`）。保存できなかったときだけ、その画面の間だけの「持ち込み」にする。
読み出し・保存とも `realpath` で**置き場の外へ出ない**ことを確かめる（テスト [62]）。

**まだ確かめていないこと**：マイク入力は Claude のプレビュー画面ではマイクが塞がれているので、実機（Edge）で要確認。


### 定在波を反射回数で絞る／効いている壁・方向を出す（2026-10-10。TODO G-42・G-43）

2026-10-02 ユーザー要望（急ぎではない、として TODO に入っていたもの）。

> 1〜3 回反射くらいだけでどうかを確認した方が良いかなと思っています。
> 〇Hz の定在波がどの方向からあるいはどの壁由来の伝搬経路が影響しているかを確認できると、
> その壁を吸音すれば良い、とかがわかるかなと思っています。

**G-42（反射回数で絞る）**：`frequency_response.py` と `mode_shape.py` に `--reflections 下限:上限`。
- 部品は `frequency_response` に置く：`parse_reflections`（`1:3` `:3` `2:` `2`）／`reflection_mask`／
  `select`（**新しい** PulseList を返す。元は触らない）／`reflection_label`／`reflection_suffix`
- ★**ファイル名に `_反射1-3回` を付ける**（絞っていない結果を上書きしない）。
  `mode_shape` は `# section:` 行の断面の名前にも（反射 1〜3 回）を添える（`view_field` の並びで見分けるため）
- `mode_shape` の `box` は虚音源の反射回数（`box_images(reflections=…)`）、`rays` は経路の反射回数（`pressure_at`）で選ぶ。
  ★絞ったときは「尾が十分に落ちていません」を言わない（わざと尾を落としているので）

**G-43（効いている壁・方向）**：`path_contribution.py`（新設）。
- ★`pulses.csv` には通った壁が無いので **`経路.npz` と突き合わせる**（`attach_geometry`）。
  反射回数・経路長（1e-6 m）・到来方向（1e-6）で並べて 1 対 1 に照合し、**1 本でも合わなければ止める**。
  npz の指紋 `geometry` といまのモデル（`run_project._model_for`）の頂点・法線を比べ、違えば止める（`check_geometry`）
- `walls` は**代表の三角形の番号**（`PatchArrays.face_of_patch`）なので、`collision_arrays(mesh).patch_of_face` でパッチに直す（`Surfaces`）。
  レイヤは `model.face_layers`（DXF の画層名）。面の呼び名は「レイヤ（法線 +Y・y=0.00 m）」、壁の組では短く `レイヤ[y=0.00]`
- 物差し（`measures`）：除いたときの変化 `20log10|H−H_g|/|H|`（その壁を R=0 にした計算と一致。テスト [65]）、
  大きさ `|H_g|/|H|`、同位相の割合 `Re(H_g·conj H)/|H|²`（重なりのない分け方では足すと 1）
- 分け方（`groups`）：レイヤ・面（重なりあり）／壁の組・到来方向・反射回数（重なりなし）
- 周波数を省略すると（絞った）伝達関数の山を `pick_peaks` で拾う（分解能より近い山は 1 つにする）
- 出力：`結果/[srcM/]recN/<室>_<条件>_寄与[_反射…].csv`（★周波数は列名に入れる：`除いたときの変化_57.0Hz_dB`）、
  `図/<室>_<条件>_寄与_recN_<f>Hz[_反射…].png`（2×2：レイヤ・面／壁の組・到来方向）
- まだ無いもの：効いている面を 3D で色塗り（面の確認画面の仕組みが使える）、GUI からの呼び出し

## H-5　計算時間・直接音・受音点格子

| モジュール | 役割 |
|---|---|
| `run_timing.py` | 計算前に対象モデルで測った追跡時間を換算し、前回実測があれば追跡以降の時間も見積もる。概算、使用コア数、7 工程の実測を計算情報 CSV に残す。 |
| `receiver_grid.py` | `Section` の面内格子、断面の壁までの距離、閉じた形状の内外判定。水平格子を読み、座標付き帯域別音圧表と平面図を書く。 |
| `run_project.py`・`procedure.py` | 実行時の格子を音源間で共有する。直接音のみは試し追跡・本追跡・経路キャッシュを省き、反射面ゼロの経路で遮蔽を判定する（元 backtrace.f90 1066〜1072 行）。 |
| `project.py`・`setup_window.py` | 直接音のみの設定、格子ファイルの作成・編集、音源別の格子結果名。 |
| `ray_method.py`・`source_mix.py` | 格子点ごとに音線法の指標とエコーグラムを計算し、波形の合成と出力を省く。 |
| `grid_distribution.py`・`grid_view.py` | 帯域別の受音エネルギーを全音源分合算し、分布・表・目標 PWL・表示用 JSON を「音線法」付きで出力する。 |
| `source_mix.py`・`summary.py`・`app.py` | 直接音のみの合成・まとめ、今回の計算情報を使った Excel の概要と一括実行の記録。 |

## H-6 開口の流出と戻り

- `opening_flux.py` が開口.jsonを検証し、DXF の元レイヤで透明面を選ぶ。パッチの外周・穴から面内格子を作り、各到来を `sound_level.received_energy` で換算して、開口・時間窓・帯域別の収支表にする。
- `run_project.py`・`procedure.py` が音源ごとに通常点と開口点の追跡を共有する。閉じ判定・容積・統計残響は元のモデル、交差・反射回数の試し追跡・経路指紋は透明面を除いたメッシュを使う。`mesh_method.py` は全ての面が開口のとき自由空間として交差を返す。
- 開口点は `loop_noredundancy.py` の交差用配列を共有し、到来したパルス列だけを流束集計に渡す。保存した経路・軌跡には元の面番号との対応を持たせ、壁別寄与・軌跡表示で使用する。
- `ray` と `both` では、透明化した追跡から通常点のヒットを音線法へ、開口点の反射履歴を従来のバックトレースへ渡す。開口収支は同一追跡条件の `image` と一致する。

## 吸音楔の垂直入射反射係数（単独計算）

| モジュール | 役割 |
|---|---|
| `wedge_absorber.py` | 流れ抵抗と楔断面から周波数別の複素反射係数を求める。中点段近似、横断面の有限要素初期値と式(9)の根の精密化（初期値は要素倍率 4→8→16 の順。根が重なるか隣のモードの初期値側へ飛んだらやり直す。12-04）、非共役モード射影、剛壁からの散乱行列の縦続を担当する。1 モードと断面平均も選べる。形状図は上から入射する等倍断面で、上に幅、左に直列の奥行き寸法と全奥行きを置く。 |
| `wedge_project.py` | Qt 非依存の条件・共通周波数・帳票設定、版番号付きプロジェクト JSON、旧画面の条件 JSON 読み込み、入力の mm → m 換算、複数条件の計算。条件の識別子で結果と帳票ページを対応付ける。楔（各条件）・条件比較・逆二乗の選択を保存し、古い JSON の逆二乗はオンで読み込む。 |
| `wedge_report.py` | Qt 非依存の matplotlib 帳票。A4 縦の条件別詳細、A4 横の比較（1 ページ最大 10 条件）、ヘッダー・フッターの変数、黒のフッター、PDF・PNG・Excel・横並び CSV。条件比較の Excel・CSV は選択ページと指標を出力する。 |
| `wedge_gui.py` | PySide6＋matplotlib の「条件」「計算・比較」「逆二乗」「体裁・出力」。プレビューに拡大・縮小、ページ全体、幅に合わせる、倍率表示とスクロールがある。形状図は入力変更の 300 ms 後に描き、計算は QThread で実行する。入力が変わった結果の出力は無効にする。PNG の同名出力で今回より後ろのページが残る場合は削除を確認する。起動は直下の `吸音楔計算.bat`。 |
| `wedge_room.py` | 面ごとの楔先端寸法と音源・測線・虚音源格子から、複素和・エネルギー和の帯域偏差を計算する。床上音源では重なる像の対を低い方の次数で判定する。反射面（既定の楔先端・楔中央・躯体面・任意）に虚音源格子と位相を合わせる。室温の音速で先端の反射率に exp(+2jkd) を掛け、測線は先端間に保つ。 |
| `wedge_room_draw.py` | 反射面を破線で示す市松の平面・断面、自前の透視投影、帯域別偏差グラフの描画を画面と帳票で共用する。縦軸は測線・帯域別の最大偏差絶対値から対称範囲を決め、横軸は測定範囲に揃える。許容線は成立範囲まで描く。テーパ長 0 は平板として描く。 |
| `wedge_room_page.py` | ③ 逆二乗の入力・図・結果を表示。反射面が任意のときだけ距離を入力できる。選んだ測線の帯域別グラフをスクロールできる。QThread で計算し、計算に使う設定が変わると結果と出力を無効にする。最大偏差表は方向×帯域で、幅に合わせて後続の帯域を次の段に送り、未到達の測線は注記に示す。 |
| `wedge_room_report.py` | A4 縦の計算条件（CSV・Excel と共通の反射面と面別距離を含む）・横並びの平面／断面・最大偏差表と、方向ごとに A4 横 8 帯域のグラフ。未到達の測線は縦帳票の注記に示す。CSV と Excel には距離別偏差・最大偏差・許容・実評価範囲・点数・到達状況・詳しい計算条件を残す。 |
| `wedge_entry.py` | 起動口（EXE の入口・bat の起動先）。PySide6 と `wedge_theme` だけを先に読み、「吸音楔計算 起動中...」の起動画面（音響管分析 `app_entry.py` と同じ 480×200・藍の地、最低 700 ms）を出してから `wedge_gui` を読む。タスクバーの識別名（AppUserModelID）は python.exe から起動したときだけ付ける。 |
| `wedge_help.py` | 入力項目ごとの「気をつけること」と標準値の補足（説明の置き場は**ここ 1 か所**）。標準値そのものは `wedge_project` の既定値から取る。画面の「?」・入力の手引き・変更の印と、取説の表（`tools/make_wedge_manual.py` が `docs/吸音楔計算_取説.md` の `<!-- 表:… -->` に差し込む）が読む。 |
| `tools/build_wedge_exe.py`・`tools/wedge_gui.spec` | EXE 化（PyInstaller、`dist/吸音楔計算_v1_0/WedgeAbsorber.exe`）。はじめに.txt・変更点.txt（`tools/wedge_exe/`）・取説 PDF・見本.json を同梱し、できた EXE で `wedge_gui.self_test()`（環境変数 `WEDGE_SELF_TEST`）を走らせて計算と全形式の出力を確かめる。`--deploy` で OneDrive（環境変数から。E ドライブ）の `00_Python\EXE_計算・選定` に写す（同じ版があれば止める）。版は `wedge_gui.APP_VERSION`。アイコンは `geosim/wedge_icon.ico`（3 山の楔。`wedge_entry.app_icon()` が窓・起動画面、spec の `icon=` が EXE。EXE のタスクバーだけ既定のアイコンのまま＝未解決、設計メモ）。配布先は OneDrive と Z の `12設計[計算ｼｰﾄ]音響関連\吸音楔計算6版`（Z は手で差し替え。消さずに上書き）。 |
| `wedge_theme.py`・`wedge_shell.py` | TubeAnalyzer から転記した配色・書体・ボタンの役割と、左の手順欄・本題・固定操作欄。 |

試験 [74] は計算 API の数値検証に加え、プロジェクトの往復と旧版 JSON、5 種類の周波数設定、A4 縦横の描画と 4 形式の出力、画面での別スレッド計算と古い結果の出力防止を確認する。
| `table.py` | 楔の単独実行は `write_frequency_table` の `frequency_fmt` で小数 Hz の列見出しを保存する。既存表の既定は整数 Hz。 |

`plot_wedge_shape()` は入力した楔の側面図を寸法入り（mm）で PNG に描く（入力の確かめ用。計算と同じ `_taper_fraction` で形を作り、段近似も重ねる）。`from_legacy_dimensions()` は旧 EXE の TL（切断前）・CL を残存テーパ長に直す。

`geosim/` での例は `python wedge_absorber.py 5300 1.8 0.3 0 0.4 20 40 80 --output 楔.csv`（`楔_形状.png` も書く。`--no-figure` で省略、`--legacy` でテーパ長を旧 EXE の TL として読む、`--cut-length`・`--ry-ratio`・`--reference-plane`、体積弾性率は `--thermal relaxation` と `--relaxation-frequency`。旧 EXE に合わせるなら `--ry-ratio 1.2 --thermal relaxation --relaxation-frequency 1000`）。`wedge_reflection(thermal=)` は `isothermal`（既定）か `relaxation`。f_T を省くと `relaxation_frequency_from_flow()` で流れ抵抗から見積もる。画面向けに `draw_wedge_shape(ax, …)`（`plot_wedge_shape` の描画本体。`show_notes=False` で注記枠を省く）、`shape_notes()`（注記の文面）、`band_reflection()`（1/3・1/1 オクターブ帯域の |R|² 平均。帯域端は `absorption.band_edges()`）、`cutoff_frequency()`（1/96 oct 刻みで初めて |R|<0.1）、`frequency_grid()`、`cut_length_from_width()`（カット面の幅→切り落とし長）を持つ。引数は流れ抵抗、残存テーパ長、ベース長、背後空気層長、ベース全幅、周波数の順。試験 [74] は解析解、短い楔での転送行列、段数・モード数依存、論文図、CSV を確認する。

## H-7 音線による帯域別エコーグラム

`run_project._run_source` は鏡面計算終了後、要求された音源ごとに `ray_echogram.trace` を一度呼ぶ。全受音点を同じ線分で判定する。開口には既存の透過メッシュを使用する。`mesh_method.collision_arrays(patch_keys=…)` で材料と面レイヤを組にしてパッチを作る。`ray_echogram.write` は受音点別の二つの CSV と Excel、`run_timing.StageTimes` は追加本数と所要時間を担当する。試験 [75] は受音密度、方向分布、エネルギー保存、残響時間、入力と出力を検証する。

## 評価後の計算経路と回帰試験（2026-12-03）

- `absorption.Material` は登録時に非有限値を拒否する。`resample` は CSV・条件表の見出しを材料別の `frequencies`（Hz、旧表は `None`）に保持して計算の呼び値で列を選ぶ。1/3 計算の不足帯域は材料名と周波数を示して停止する。同じ照合を新規条件表、DXF 用 CSV 読込、結果のカタログ値にも使う。
- `source_mix.write_superposed` は合成到来時刻と反射回数を `sound_level` に渡す。剛面の接線入射は `sound_ray.reflection_energy` で全反射として扱う。
- `ray_echogram.trace` は最近点から受音中心への両面遮蔽を検査する。`measures` は帯域ごとの初到来から逆積分曲線を評価する。
- `path_cache` 版4は、追跡距離と放射法線（全球なら空配列）を記録する。`procedure.process` と全受音点の再利用判定で同じ指紋を用いる。
- `run_project.run` は真偽設定の型を検査し、今回作った音源・合成フォルダを返す。`run_conditions` は各棚の条件比較 CSV と Excel を作り、CLI の経路再利用指定を各実行へ渡す。音線法の比較 CSV パスは `ray_comparisons` で返す。
- `tests/test_geosim.py` の `test_review_regressions` で評価12件を検証。全1389項目。

### 客席分布（SoundVision 比較）

| ファイル | 役割 |
|---|---|
| `receiver_grid.py` | 水平・多角形・DXF の同一平面パッチから面内格子、耳位置、所属面と座標軸を作る |
| `run_project.py` / `project.py` | 客席レイヤの透明化、音源ごとの計算と合算出力、条件別結果名 |
| `grid_distribution.py` | 保存前のパルスから方式別に合算し、従来名の帯域列、OA・指定範囲の Z/A 合計の CSV・Excel・図、目標 PWL と表示データを作成 |
| `grid_view.py` / `view_model.py` / `view_model_gui.py` | 結果スナップショットからモデルと面タイルを復元し、HTML / PyVista で音源・方式・帯域・範囲を選択。段階色は 2D 図と共通の境界・ラベル・色を使用 |
| `polar_to_directivity.py` | 直交二断面の相対 dB 表を `source_attributes.Directivity` 用の完全角度格子に変換。全周垂直表は上下の背面も補間し、±90° 表は従来の後方推定を使う。真後ろは水平値を採用し、断面間の差が 1 dB 超なら帯域と差を表示 |

## GLLViewer・SoundVision の画面操作（2026-12-09）

`tools/gll_sv/` に置く（geosim 本体ではない。pywinauto を使うので別の `.venv`）。GLLViewer からポーラー・感度の表を書き出して `polar_to_directivity.py` で `指向性.csv` を作る `export_all.py`、距離の検討用の `distance_study.py`・`distance_compare.py`、SoundVision を座標クリックで操作する `sv.py`。操作の前に `overlay.py` の帯を出す。手順・分かったこと・未決事項は同フォルダの `README.md`。
