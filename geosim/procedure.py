"""パイプライン全体の通し実行。**DXF を読んで残響時間まで一気に出す。**

`geosim` の各モジュールを順に呼ぶだけの層で、計算そのものは各モジュールにある。
GUI（`app.py` → `run_project.py`）もコマンドラインもここを通る。

    ① DXF 読込          read_dxffile.read_model()      元 backtrace.f90 132〜283 行
    ② 音線生成          sound_ray.soundray_generator() 元 318〜326 行
    ③ 音線追跡          loop_reflectionmesh.loop()     元 524〜717 行
    ④ 重複経路の削除    loop_deleteredundancy.loop()   元 721〜841 行
    ⑤ バックトレース    loop_noredundancy.loop()       元 876〜1134 行
    ⑥ インパルス応答    impulse.impulse_response_from_pulses()     元 make_ipls_freq_monaural_fortran.f90
    ⑦ 残響時間          reverberation.reverberation_time()  元 ipls2rt_fortran.f90

統計残響式（Sabine / Eyring / Eyring-Knudsen）は音線を飛ばす前に出せるので、
②より前に計算して結果と並べて表示する。**どちらが正しいという話ではなく**、
食い違いが大きいときに設定を疑う手がかりにする。

出力先を渡さない引数（`*_filename=None`）はその段階を飛ばす。
"""


import os
from time import perf_counter
from run_timing import StageTimes

import numpy as np
import read_dxffile as rd
import sound_ray as sr
import loop_reflectionmesh as lr
import loop_deleteredundancy as ld
import loop_noredundancy as ln
import impulse as ir
import reverberation as rv
import absorption as ab
from atmosphere import Atmosphere
from ray_recorder import RayRecorder, reweight_log


###
###全体の流れをここに記述
###
### 目的
### 音源位置、受音点、室形状、音線法に使う受音球の半径、反射回数、音線の数
### を元に（def process()内の順に記載）
### パルス列、または、インパルス応答（wavファイル）を保存する
def process(soundsource_point, receiver_point, dxf_filename, sphere_radius, nref, soundray_number,
            absorption_csv=None, absorption_kind=None, layer_assignment=None,
            band_number=rd.DEFAULT_BAND_NUMBER, band_width="1/1",
            band_start=None, material_library=None, absorption_table=None,
            model=None, absorption_stages=None,
            unit=None, orient_normals="cad", two_sided=False, volume=None,
            atmosphere=None, raylog_filename=None, raylog_max_rays=2000,
            pulse_filename=None, impulse_filename=None,
            sampling_frequency=ir.SAMPLING_FREQUENCY, max_time=ir.MAX_TIME,
            # ★伝搬距離が「音速 × 応答の長さ」を超えた音線は追跡をやめる（2026-10-21。
            #   豊田氏の修正版の改善 3）。応答の外の経路は使わないので計算を省くだけ
            limit_length=True,
            reverberation_filename=None, decay_filename=None,
            # ★**RTany**（評価区間を利用者が決める残響時間。2026-09-15 ユーザー指示）。
            #   両方 None なら従来どおり EDT / T20 / T30 だけ
            rt_any_start_db=None, rt_any_end_db=None,
            # 減衰曲線の読み方（`least_squares` = ISO 3382 の回帰／`crossing` = 2 点法）
            decay_fit=None,
            room_filename=None, statistical=True,
            clarity=True, clarity_filename=None,
            source_power_db=None, noise_level_db=None,
            level_filename=None, sti_filename=None,
            paths_filename=None, reuse_paths=True, statistical_result=None,
            impulse_method="fast",
            flip_faces=None, face_materials=None, traced_history=None,
            level_method="both", source_placement=None, source_on_surface=True,
            source_surface_tolerance=0.0, source_direction=None,
            closed_expected=None,
            progress=None, reflection_model="impedance", previous_raylog=None, emitter=None,
            direct_only=False, timing=None, openings=None, opening_faces=None,
            calc_method="image", traced_hits=None, ray_paths_filename=None,
            ray_bin_ms=5.0, ray_context=None, statistical_estimate=None,
            ray_ir_method="envelope", ray_ir_seed=None, ray_waveform=True):
    """
    閉じた室でも、一面だけの壁のような**開いた形状**でも計算できる
    （当たる壁がなくなった音線はそこで打ち切られる）。

    source_on_surface / source_surface_tolerance / source_direction
        ★**面の上に置いた音源**の設定（2026-08-24 ユーザー要望）。
        `source_on_surface=False` なら従来どおり全球に放射する。
        `source_surface_tolerance` は「面の上とみなす距離 [m]」、
        `source_direction` は放射方向（`自動` / `+Z` など）。
        調べた結果は下の `source_placement` に入る（外から渡すこともできる）

    source_placement : source_placement.Placement | None
        ★**面の上に置いた音源**の扱い（2026-08-24）。`detect()` の戻り値を渡すと、
        音源を面の上に置き直し（`Placement.point`）、**半球に放射**する。
        渡さなければ従来どおり全球。`run_project` が作って渡す

    soundsource_point / receiver_point : (3,) | None
        None を渡すと DXF の src / rec レイヤの POINT から取る。
        CAD 側で音源・受音点まで作図しておけば、ここでの指定は不要。
    absorption_csv : str | None
        吸音率テーブルの CSV パス（1列目=レイヤ名または ID、以降=バンド別吸音率）。
        None ならレイヤ全部が既定値になり警告が出る。data/absorption_sample.csv を参照。
    absorption_kind : 'normal' | 'random' | None
        CSV の吸音率が**垂直入射**か**残響室法（乱入射）**か。
        impedance の残響室法材と random の垂直入射材は Paris の式で方式に合わせる。
        None ならファイル冒頭の `# kind:` 宣言を見る。それも無ければ垂直入射として扱い警告する。
        ★取り違えると吸音を大きく誤るので、出典を確認して明示すること。
    layer_assignment : absorption.LayerAssignment | dict | None
        CAD のレイヤ名 → 材料名の対応。**CAD を編集せずに材料を差し替えるための仕組み。**
        None なら「レイヤ名 = 材料名」とみなす。
    band_number : int
        周波数バンド数。既定 8（63〜8k Hz）。63 と 8k を外すなら 6（125〜4k Hz）。
    material_library : absorption.MaterialLibrary | None
        材料一覧を直接渡す場合（GUI から編集したものなど）。
        指定すると absorption_csv より優先される。
    model : read_dxffile.DxfModel | None
        ★**読み込み済みのモデル**（2026-09-20。高速化の提案 ①）。渡すと DXF を
        読み直さず、**吸音率だけ貼り直して**使う（`rd.apply_absorption`）。
        実案件（階段教室）は 1 回読むのに 1.74 秒かかり、1 条件で 17 回読んでいた。
        ★**このプロシージャはモデルを書き換えない**（読むだけ）ので、
        受音点をまたいで同じものを渡してよい
    absorption_stages : dict | None
        ★吸音率の各段（カタログ値・安全率・上限の丸め）。『吸音率と理論値.csv』に
        書くためだけに使う（計算には効かない）。`run_project` が
        `condition_table.absorption_stages()` で作って渡す（不具合報告 ㉑）
    absorption_table : dict | None
        ★**出来あいの吸音率テーブル**（{レイヤ名またはキー: 選択した方式の計算用吸音率}）。
        渡すと `material_library` から組み立て直さずにそのまま使う。
        `run_project` は条件表の**安全率**を掛けた表をここに渡す
        （2026-09-20。不具合報告 ⑱。渡さないと安全率が効かない）
    atmosphere : atmosphere.Atmosphere | None
        温度・湿度・気圧。**音速と空気吸収の両方がここから決まる。**
        None なら基準状態（20℃ / 湿度 40% / 101.325 kPa → 音速 343.8 m/s）。
        元コードの 340.0 m/s を再現したい場合は Atmosphere(temperature=14.0)。
    unit : None | str | float
        None なら DXF ヘッダの $INSUNITS から自動判定。'mm' / 'm' などで明示指定も可。
    orient_normals : str
        法線の向きの扱い。既定 'cad' は CAD の巻き順をそのまま使う
        （法線が空気側を向くようにモデルを作るのは CAD 側の責任）。
        'flip' で全反転、'shells' でシェル単位の自動補正。
        **'inward' は面ごとにレイの偶奇で室内側へ揃える**。面のつながりを要求しないので、
        床・壁・天井を 1 枚ずつ描いた「板の寄せ集め」モデルはこれで直る。
        詳細は read_dxffile.read_model() を参照。
    two_sided : bool
        面の**裏からの入射も当てる**か（既定 False）。
        既定では法線の側から来た音線しか当たらないので、法線が逆を向いた壁はすり抜ける。
        CAD で床・壁・天井を 1 枚ずつ描いた「板の寄せ集め」モデルは巻き順や押し出し方向で
        法線がまちまちになりがちで、そのままだと壁が抜けて音線が室外へ逃げる。
        そういうモデルは True にする。詳細は mesh_method.FaceArrays。
    volume : float | None
        統計残響式に使う室容積 [m³]。None なら DXF が閉じている場合に自動算出する。
        **閉じていないモデル（板の寄せ集めなど）では自動算出できない**ので、
        統計式と比べたければここで与える（例: 床面積 × 天井高）。
    raylog_filename : str | None
        可視化用の音線軌跡を npz で保存するパス。None なら記録しない。
        出力①音線の可視化・②音粒子の可視化（動画）に使う。docs/出力・可視化方針.md 参照。
    raylog_max_rays : int
        記録する音線の本数の上限。総数がこれを超えたら等間隔に間引く。
    pulse_filename : str | None
        バックトレースが出すパルス列（到来時刻・到来方向・バンド別エネルギー）の
        CSV 出力先。None なら書かない。出力⑤伝搬方向の素材になる。
    impulse_filename : str | None
        インパルス応答の CSV 出力先。None ならインパルス応答の合成自体を行わない
        （音線追跡だけ見たいときは None にすると速い）。
    sampling_frequency / max_time : float
        インパルス応答のサンプリング周波数と長さ（元コード fs / tmax）。
    reverberation_filename / decay_filename : str | None
        残響指標（EDT / T20 / T30）・減衰曲線の CSV 出力先。
        どちらかを指定すると算出する（インパルス応答の合成が前提）。
    statistical : bool
        Sabine / Eyring / Eyring-Knudsen の統計残響式でも残響時間を出すか（既定 True）。
        **室が閉じている場合のみ**（容積が決まらないと計算できない）。
        音線を飛ばさず面積と吸音率だけから出るので、シミュレーション結果の物差しになる。
    room_filename : str | None
        **室の吸音と残響時間理論値**をまとめた CSV の出力先
        （材料別の吸音率 → 平均吸音率 → 残響時間理論値。`project.write_room_csv`）。
        以前は `rt_statistical.csv` と `surface.csv` に分かれていたが、
        どちらも受音点に依らない室の性質なので 1 枚にした（2026-08-21）。
    clarity : bool
        明瞭度系の指標（C50 / C80 / D50 / Ts）も出すか（既定 True）。
        残響時間が「どれだけ長く響くか」なのに対し、こちらは
        「初期の音が後から来る音に対してどれだけ強いか」を見る。会議室・教室で効く。
    clarity_filename : str | None
        明瞭度の指標の CSV 出力先。
    source_power_db : float | list | None
        点音源のパワーレベル PWL [dB]（数値なら全帯域同じ、リストなら帯域ごと）。
        **音圧レベルの絶対値に要る。None なら Lw = 0 dB として相対値で出す**
        （帯域ごとの相対関係と距離依存性はそのまま読めるので逆二乗の確認には足りる）。
    noise_level_db : float | list | None
        背景騒音の音圧レベル [dB]。STI の SNR に使う。
        **PWL と両方そろっていないと使えない**（絶対値が要る）。
    level_filename / sti_filename : str | None
        帯域別の音圧レベル／STI の CSV 出力先（`sound_level.py`）。
    paths_filename : str | None
        **経路の幾何**（反射面の並びと入射角）を保存する npz のパス（`path_cache.py`）。
        経路は吸音に依らないので、**吸音材だけ変えた再計算はここから再開できる**（F-9）。
    reuse_paths : bool
        `paths_filename` に使える経路があれば**音線追跡とバックトレースを省く**か
        （既定 True）。指紋（モデル形状・パッチの分け方・音源・受音点・音線数・
        反射回数・受音球）が合わないときは自動でやり直すので、
        黙って古い経路を使うことはない。
    flip_faces : iterable[int] | None
        法線を反転する面インデックス（`face_editor.py` で目で見て直したぶん）。
        自動判定のあとに重ねて適用される。
    face_materials : dict[int, str] | None
        **面ごとの吸音材の割り当て** {面インデックス: 材料名}（同じく `face_editor.py`）。
        レイヤで吸音材を分けられないモデル（1 つの 3DSOLID で出来ていて
        面ごとのレイヤが無いなど）で使う。指定した面はレイヤより優先される。
    traced_history : list[list[int]] | None
        **すでに済ませた音線追跡の結果**（この受音点ぶんの反射面 ID 履歴）。
        渡すと音線の生成と追跡を飛ばす。受音点が複数あるとき、追跡は受音点に
        依らないので `run_project` が 1 回だけ回して各受音点に配る（F-6）。
    progress : callable(段階名: str, 割合: float|None) | None
        **進み具合の通知先**（GUI の進捗表示用）。割合は 0〜1、分からない段階は None。
        重い段階（音線追跡・バックトレース）は途中でも何度か呼ばれる。
        渡さなければ何もしないので、本線の計算には影響しない。

    戻り値:
        dict … 'model' / 'pulses' / 'impulse' / 'reverberation' / 'statistical'
               / 'clarity' / 'level'（音圧レベル）/ 'sti'
               （計算しなかったものは None）
    """
    timing = timing or StageTimes()
    from project import validate_calc_method, validate_ray_ir_method
    validate_calc_method(calc_method)
    validate_ray_ir_method(ray_ir_method)
    if not direct_only and nref == 0:
        print("[procedure] 警告: nref=0 は直接音のみで計算します。direct_only を指定してください")
        direct_only = True
    if direct_only:
        print("[procedure] 残響時間・明瞭度は直接音のみのため出さない")
        statistical_result = None
        statistical = clarity = reuse_paths = False
        reverberation_filename = decay_filename = paths_filename = None
    use_ray = calc_method != "image"
    save_hits = ray_paths_filename is not None
    if use_ray and ray_context is None:
        ray_context = {}
    if use_ray and opening_faces is not None:
        raise ValueError("開口点の流出・戻りを集計するパルス列にはバックトレースが必要です")
    pool = timing.pool if not direct_only else None
    def report(stage, fraction=None):
        if progress is not None:
            progress(stage, fraction)

    # オクターブバンドの中心周波数。既定は 8 バンド（63〜8k Hz）。
    # ★帯域の**幅**（オクターブ / 1/3 オクターブ）と**下端**で決める（2026-08-26）
    from source_attributes import SourceAttributes
    emitter = emitter or SourceAttributes("src1")
    frequencies = ab.frequency_bands(band_number, band_width, band_start)
    ray_weight = emitter.ray_weight(frequencies)

    if reflection_model not in ("impedance", "random"):
        raise ValueError(f"未対応の反射方式 {reflection_model!r}")
    if atmosphere is None:
        atmosphere = Atmosphere()
    sound_velocity = atmosphere.sound_velocity
    print(f"[procedure] {atmosphere.summary()}")

    # 吸音率テーブルを作る。
    # ・選んだ反射方式と測定法が異なるときは Paris の式でそろえる
    # ・レイヤ → 材料の対応は layer_assignment で差し替えられる（CAD を触らずに済む）
    #
    # ★★**出来あいの表を渡されたらそれを使う**（2026-09-20。不具合報告 ⑱）。
    #   それまでは呼ばれるたびに `material_library` から**自前に**組み立てていたので、
    #   `run_project` が条件表の**安全率**を掛けて作った表（`_absorption_table_for`）が
    #   本計算に届かず、**安全率がまったく効いていなかった**（警告も出ない）。
    #   同じ 1 回の実行の中でモデルが 2 通りの吸音率で読まれる状態でもあった。
    if material_library is None and absorption_csv is not None:
        material_library = ab.MaterialLibrary.from_file(absorption_csv,
                                                        kind=absorption_kind)
    if material_library is not None:
        print(f"[procedure] {material_library.summary()}")
    if absorption_table is None and material_library is not None:
        absorption_table = material_library.absorption_table(layer_assignment,
                                                             band_number=band_number, model=reflection_model,
                                                             frequencies=frequencies, band_width=band_width)

    if isinstance(absorption_table, str):
        absorption_table = rd.read_absorption_csv(absorption_table, band_number, band_width, frequencies)

    if reflection_model == "random" and absorption_table is not None:
        # 外部から出来あいの表を渡す入口にも同じ上限を適用する。
        absorption_table = {key: ab.limit_random(np.broadcast_to(value, frequencies.shape),
                                                  key, frequencies)
                            for key, value in absorption_table.items()}

    # 室形状・吸音率・音源・受音点をまとめて DXF から読む
    # 元コード132〜283行目に対応
    #
    # ★★**読み込み済みのモデルを渡されたら読み直さない**（2026-09-20。
    #   高速化の提案 ①）。重い工程（DXF の解析・三角形分割・法線・同一平面
    #   グループ・容積・表面積）は**材料に依らない**ので、吸音率だけ貼り直す。
    #   実案件では 1 回 1.74 秒 × 17 回 ＝ 30 秒がここに消えていた
    if model is None:
        report("モデルを読み込み中")
        model = timing.call("DXF読込", rd.read_model, dxf_filename, unit=unit,
                              absorption_table=absorption_table,
                              orient_normals=orient_normals,
                              band_number=band_number,
                              flip_faces=flip_faces, face_materials=face_materials)
    elif opening_faces is None:
        report("モデルを使い回し中（吸音率だけ貼り直します）")
        rd.apply_absorption(model, absorption_table, band_number=band_number)
    mesh = model.mesh if openings is None else openings.mesh(model)
    if not model.mesh:
        raise ValueError("メッシュが空です")

    # 作図ミスの洗い出し（TODO B-10）。計算に入る前に指摘するほうが早い
    # ★「閉じた室を想定しているか」は利用者にしか決められない（2026-08-28）
    if opening_faces is None:
        issues = rd.check_model(model, absorption_table=absorption_table,
                                closed_expected=closed_expected)
        if any(i["level"] == "error" for i in issues):
            print("[procedure] ★ エラーがあります。結果は当てになりません")

    if soundsource_point is None:
        if not model.source_points:
            raise ValueError("音源が指定されておらず、DXF に src レイヤの POINT もありません")
        soundsource_point = model.source_points[0]
    if receiver_point is None:
        if not model.receiver_points:
            raise ValueError("受音点が指定されておらず、DXF に rec レイヤの POINT もありません")
        receiver_point = model.receiver_points[0]

    # ★**面の上に置いた音源**かどうかをここで決める（2026-08-24）。
    #   呼び出し口が複数あるので、モデルを読んだ直後の 1 か所で判断する
    if source_placement is None:
        import source_placement as spl
        source_placement = spl.detect(
            np.asarray(soundsource_point, dtype=float), mesh,
            tolerance=source_surface_tolerance, direction=source_direction,
            enabled=source_on_surface)
        if source_placement.on_surface:
            print(f"[procedure] 音源の置かれ方: {source_placement.describe()}")
    if source_placement is not None and source_placement.on_surface:
        # ★**ここで置き直す**（経路の指紋を取る前に）。あとで置き直すと、
        #   面とみなす距離や放射方向を変えても指紋が同じままになり、
        #   古い経路を使い回してしまう
        soundsource_point = source_placement.point

    # 統計残響式（Sabine / Eyring / Eyring-Knudsen）。音線を飛ばす前に出せる。
    # 面積と吸音率だけから決まるので、あとの計算結果と突き合わせる物差しになる
    report("統計残響式")
    # ★**受音点に依らない**ので、複数受音点のときは 1 回だけ計算して配る
    #   （`run_project` が 2 点目以降に渡してくる。2026-08-21 ユーザー指摘
    #     「受音点ごとに統計残響時間の表示等がある。不必要なループでは？」）
    if statistical_result is not None:
        statistical = False
    if statistical:
        if statistical_estimate is not None:
            # 自動音線数を決めるために求めた理論値を、初回の室の出力にも使う。
            statistical_result = statistical_estimate
        elif volume is not None:
            print(f"[統計残響] 容積は指定値 {volume:.2f} m3 を使います"
                  f"（DXF からの自動算出はしません）")
            statistical_result = timing.call("指標", rv.statistical_reverberation,
                model.mesh, volume, frequencies=frequencies, atmosphere=atmosphere,
                convert_to_random=reflection_model == "impedance")
        else:
            statistical_result = timing.call("指標", rv.statistical_reverberation_from_model,
                model, frequencies=frequencies, atmosphere=atmosphere,
                convert_to_random=reflection_model == "impedance")
        if statistical_result is not None and room_filename is not None:
            # **1 枚にまとめて書く**（材料別の吸音率 → 平均吸音率 → 理論値）。
            # 以前は rt_statistical.csv と surface.csv に分けていた
            import project as pj
            # ★★**音線追跡が実際に使った垂直入射吸音率**も残す（不具合報告 ㉑）。
            #   モデルの面から取るので、計算そのものの値と食い違わない
            normal = {}
            for face in model.mesh:
                normal.setdefault(face.material,
                                  np.asarray(face.absorption_coefficient, dtype=float))
            pj.write_room_csv(room_filename, statistical_result, frequencies,
                              normal=normal, stages=absorption_stages, model=reflection_model)
            print(f"[統計残響] 材料別の吸音率・平均吸音率・理論値: {room_filename}")

    # ★吸音材だけ変えた計算は、保存した経路から再開できる（F-9）。
    #   経路（反射面の並びと入射角）は吸音に依らないので、
    #   ここでエネルギーを当て直すだけで①〜③を丸ごと省ける
    import mesh_method as mm
    import path_cache as pc

    reused = None
    mark = None
    faces_for_mark = None
    scattering = ray_context.get("scattering") if use_ray else None
    if paths_filename is not None or ray_paths_filename is not None or reuse_paths or use_ray:
        if scattering is not None:
            faces_for_mark = ray_context["faces"]
        elif pool is not None:
            faces_for_mark = pool.faces
        elif use_ray and "faces" in ray_context:
            faces_for_mark = ray_context["faces"]
        else:
            faces_for_mark = mm.collision_arrays(mesh, two_sided=two_sided)
            if use_ray:
                ray_context["faces"] = faces_for_mark
        mark = pc.fingerprint(mesh, faces_for_mark, soundsource_point,
                              receiver_point, soundray_number, nref,
                              sphere_radius, two_sided,
                              sound_velocity * max_time if limit_length else None, source_placement,
                              scattering=scattering)
    saved_hits = None
    if reuse_paths and traced_history is None:
        if use_ray and save_hits:
            saved_hits = pc.load_ray_hits(ray_paths_filename, mark, legacy=paths_filename)
        if calc_method != "ray" and paths_filename and (not use_ray or saved_hits is not None):
            reused = pc.reuse(paths_filename, mesh, mark, len(frequencies),
                              sound_velocity, model=reflection_model)
        if save_hits and not use_ray and reused is None:
            saved_hits = pc.load_ray_hits(ray_paths_filename, mark, verbose=False, require_direction=False)

    if saved_hits is not None and raylog_filename:
        folder = os.path.dirname(raylog_filename)
        saved_log = os.path.join(folder, saved_hits[2]) if saved_hits[2] else None
        if saved_log and os.path.isfile(saved_log):
            reweight_log(saved_log, raylog_filename, mesh, reflection_model, sound_velocity, ray_weight,
                         scattering=scattering)
    elif reused is not None and raylog_filename:
        # 経路と同じ追跡で記録した軌跡を選ぶ。従来の経路には名前が無いので旧名も探す。
        source = (os.path.join(os.path.dirname(raylog_filename), reused.raylog_name)
                  if reused.raylog_name else previous_raylog or raylog_filename)
        if os.path.isfile(source):
            reweight_log(source, raylog_filename, mesh, reflection_model, sound_velocity, ray_weight)
        else:
            print(f"[経路] 記録元の音線軌跡が見つからないため追跡します: {source}")
            reused = None

    def ray_directions():
        if use_ray and ray_context is not None and "directions" in ray_context:
            return ray_context["directions"]
        directions = timing.call("音線生成", sr.soundray_generator, soundray_number)
        if source_placement.on_surface:
            import source_placement as spl
            directions = spl.hemisphere(directions, source_placement.normal)
        if use_ray and ray_context is not None:
            ray_context["directions"] = directions
        return directions

    reflection_history = traced_history
    hits = traced_hits
    if direct_only:
        reflection_history = [[]]  # 反射面のない経路だけを遮蔽判定へ渡す
    elif saved_hits is not None:
        timing.cache_hits += 1
        report("保存した受音履歴から再開")
        reflection_history, hits, _ = saved_hits
    elif reused is not None:
        timing.cache_hits += 1
        report("保存した経路から再開")
        pulses = reused
        recorder = None
    elif traced_history is None:
        if scattering is not None:
            raise RuntimeError("散乱経路の読込に失敗しました。経路再利用を外して再実行してください")
        # 音線ベクトルを作成
        report("音線を生成中")
        soundray_list = ray_directions()

        # 可視化用の軌跡レコーダ（本線の計算には影響しない副チャンネル）
        recorder = None
        if raylog_filename is not None:
            recorder = RayRecorder(total_rays=soundray_number, max_rays=raylog_max_rays,
                                   sound_velocity=sound_velocity,
                                   band_number=len(frequencies), model=reflection_model,
                                   emission_weight=ray_weight)

        # 音線ループで反射面のIDを履歴として記録します
        # 元コード524行目に対応
        report("音線追跡", 0.0)
        trace_stats = {}
        traced = timing.call("追跡", lr.loop, soundsource_point, receiver_point, soundray_list,
                                     nref, mesh, sphere_radius, recorder=recorder,
                                     two_sided=two_sided,
                                     progress=lambda f: report("音線追跡", f),
                                     max_length=(sound_velocity * max_time
                                                 if limit_length else None),
                                     stats=trace_stats,
                                     workers=pool.workers if pool else 1, pool=pool,
                                     receive_hits=use_ray or save_hits, arrival_directions=use_ray)
        if use_ray or save_hits:
            reflection_history, hits = traced
        else:
            reflection_history = traced
        lr.report_stats(trace_stats, nref, limit_length)

        if recorder is not None:
            print("音線軌跡:", recorder.summary())
            recorder.save_npz(raylog_filename, original_faces=openings.retained if openings else None)
    else:
        # ★受音点が複数あるとき、追跡は**呼び出し側で 1 回だけ**済ませてある
        #   （追跡は受音点に依らない。`loop_reflectionmesh.loop` の受音判定を参照）
        report("音線追跡（済み・受音点間で共有）", 1.0)
        reflection_history = traced_history

    ray_result = None
    if hits is not None and save_hits and saved_hits is None:
        pc.save_ray_hits(ray_paths_filename, reflection_history, hits, mark, raylog_filename)
    if use_ray:
        import ray_method

        if hits is None and not direct_only:
            raise ValueError("音線法に必要な受音距離・球内通過距離がありません")
        report("音線法のエコーグラム・指標・インパルス応答")
        if "source" not in ray_context:
            ray_context["source"] = ray_method.Source(
                mesh, faces_for_mark, source_placement, emitter, soundray_number,
                frequencies, band_width, atmosphere, reflection_model, sampling_frequency,
                directions=ray_directions() if emitter.pattern is not None and not direct_only else None,
                ray_ir_method=ray_ir_method, direct_only=direct_only, waveform=ray_waveform,
                scattering=scattering)
    if use_ray and not direct_only:
        ray_result = timing.call(
            "音線法後段", ray_method.calculate, ray_context["source"], receiver_point,
            reflection_history, hits, sphere_radius, max_time, ray_bin_ms, source_power_db,
            rv.measures_with_any(rt_any_start_db, rt_any_end_db), decay_fit or rv.DEFAULT_DECAY_FIT,
            noise_level_db=noise_level_db, seed=ray_ir_seed)

    if ray_result is not None and calc_method == "ray":
        pulses = None
    elif reused is not None:
        timing.image_cache_hits += 1
        pulses = reused
    else:
        # 重複経路の削除
        # 元コード721行目に対応
        if not direct_only:
            report("重複経路の削除")
            reflection_history = timing.call("重複削除", ld.delete, reflection_history)

        # 非重複経路　バックトレース（虚音源法）
        # 元コード876行目に対応。
        # 吸音率は Mesh が面ごとに持っているので、ここで別途渡す必要はない。
        report("直接音の遮蔽判定" if direct_only else "バックトレース")
        pulses = timing.call("バックトレース", ln.loop, soundsource_point, receiver_point, reflection_history, mesh,
                         sound_velocity=sound_velocity, band_number=len(frequencies),
                         filename=None, two_sided=two_sided, model=reflection_model,
                         faces=opening_faces, workers=pool.workers if pool else 1, pool=pool,
                         progress=lambda f: report("バックトレース", f))

        # ★経路の幾何を保存する。**吸音材だけ変えた次の計算はここから再開できる**（F-9）
        if paths_filename is not None and len(pulses):
            pc.save(paths_filename, pulses, mark, raylog=raylog_filename,
                    original_faces=openings.retained if openings else None)

    # ★★**面の上に置いた音源は半球ぶんのパワーを出す**（2026-08-24）。
    #   パルスの大きさは虚音源の理屈（1/(4πd²)）で解いているので、音線の本数や
    #   立体角には依らない。つまり折り返しただけでは「W を 4π に出した音」のまま。
    #   床置きの音源は **W を 2π に出す**ので、指向係数 Q = 4π/Ω = 2 を掛ける
    #   （＝ +3 dB）。載っている面の 1 次反射を落としたぶんがこれで戻る
    #   （床の上の音源は「直接音とその鏡像」が重なって 2 倍になる、という形）。
    #   ★剛な取り付け面を仮定している（ISO 3744/3745 の半自由音場と同じ扱い）
    surface_q = 1.0
    if pulses is not None and source_placement is not None and source_placement.on_surface:
        surface_q = 4.0 * np.pi / source_placement.solid_angle
        if emitter.pattern is None:
            print(f"[procedure] 面上音源の指向係数 Q = {surface_q:.1f} を掛けます")
    if pulses is not None and len(pulses):
        pulses.energy *= emitter.energy_weight(pulses.emission_direction, frequencies, surface_q)
    if use_ray and direct_only:
        ray_result = timing.call(
            "音線法後段", ray_method.calculate, ray_context["source"], receiver_point,
            reflection_history, None, sphere_radius, max_time, ray_bin_ms, source_power_db,
            None, decay_fit or rv.DEFAULT_DECAY_FIT, noise_level_db=noise_level_db,
            seed=ray_ir_seed, direct_pulses=pulses)
    if calc_method == "ray":
        timing.pairs += 1
        return {"reflection_model": reflection_model, "model": model, "pulses": None,
                "impulse": ray_result["impulse"], "reverberation": ray_result["reverberation"],
                "statistical": statistical_result, "clarity": ray_result["clarity"],
                "level": ray_result["level"], "sti": ray_result["sti"], "ray_method": ray_result,
                "frequencies": frequencies, "atmosphere": atmosphere,
                "soundsource_point": source_placement.original,
                "receiver_point": np.asarray(receiver_point, dtype=float)}
    if pulse_filename is not None:
        pulses.save_csv(pulse_filename)

    # 後部残響が nref で切れていないかの確認。
    # 残響時間は「エネルギーが 35 dB 減衰するまで」を見るので、
    # そこに達する前に反射回数の上限で打ち切られていると過小評価になる。
    #
    # ただし「nref に達した経路がある」だけでは警告にならない。そこまで反射した音は
    # たいてい十分弱まっているからである。そこで**受音点に届くエネルギー**
    # （バンド別エネルギー / 距離^2。インパルス応答の振幅の 2 乗に比例する量）で見て、
    # 打ち切り時点の音がまだ大きいときだけ警告する。
    if len(pulses) and not direct_only:
        top = int(pulses.reflection_count.max())
        received = pulses.energy.max(axis=1) / pulses.distance ** 2
        at_limit = received[pulses.reflection_count == top].max()
        drop_db = 10.0 * np.log10(at_limit / received.max())
        if top >= nref and drop_db > -35.0:
            print(f"[procedure] 警告: 最大反射回数 nref={nref} で打ち切られた音が"
                  f"まだ {drop_db:.1f} dB までしか減衰していません。"
                  f"後部残響が途中で切れているので残響時間は過小評価になります。"
                  f"（35 dB 以上減衰するまで nref を増やしてください。"
                  f"吸音率が小さい部屋ほど大きな nref が要ります）")
        elif top >= nref:
            print(f"[procedure] 最大反射回数 nref={nref} に達した経路がありますが、"
                  f"その時点で {drop_db:.1f} dB まで減衰しているので残響時間には影響しません")

    # 離散的なパルス列を、バンドパスフィルタを通して自然なインパルス応答に変換する
    # 元コード make_ipls_freq_monaural_fortran.f90 に対応
    impulse = None
    if impulse_filename is not None:
        if len(pulses) == 0:
            print("[procedure] 受音した経路が無いのでインパルス応答は作れません")
        else:
            report("インパルス応答の合成")
            impulse = timing.call("インパルス応答", ir.impulse_response_from_pulses,
                impulse_filename, pulses, octave_frequencies=frequencies,
                atmosphere=atmosphere, band_width=band_width,
                sampling_frequency=sampling_frequency,
                max_time=max_time, method=impulse_method, delay_s=emitter.delay_ms / 1000)

    # 残響時間の算出。元コード ipls2rt_fortran.f90 に対応
    metric_start = perf_counter()
    reverberation = None
    if reverberation_filename is not None or decay_filename is not None:
        if impulse is None:
            print("[procedure] インパルス応答が無いので残響時間は算出できません"
                  "（impulse_filename を指定してください）")
        else:
            report("残響時間の算出")
            reverberation = rv.reverberation_time(
                impulse[0], impulse[1], rt_filename=reverberation_filename,
                decay_filename=decay_filename, frequencies=frequencies,
                band_width=band_width,
                # ★RTany を足す（指定が無ければ EDT / T20 / T30 のまま）
                measures=rv.measures_with_any(rt_any_start_db, rt_any_end_db),
                fit=decay_fit or rv.DEFAULT_DECAY_FIT)

    # 明瞭度系の指標（C50 / C80 / D50 / Ts）。残響時間とは見ている中身が違う。
    # 「どれだけ長く響くか」ではなく「初期の音が後から来る音に対してどれだけ強いか」
    clarity_result = None
    if clarity and impulse is not None:
        report("明瞭度の指標")
        clarity_result = rv.clarity_measures(impulse[0], impulse[1],
                                            frequencies=frequencies,
                                            band_width=band_width)
        if clarity_filename is not None:
            rv.write_clarity_measures(clarity_filename, clarity_result)
            print(f"[procedure] 明瞭度の指標を書き出しました: {clarity_filename}")

    # 音圧レベル（帯域別）と STI。**インパルス応答ではなくパルス列から出す。**
    # どちらも「受音点で受け取るエネルギー」から決まるので、
    # 帯域フィルタを通した波形を積分するより素直で速い（`sound_level.py` 参照）
    level_result, sti_result = None, None
    if len(pulses) and opening_faces is None:
        import sound_level as sl
        report("音圧レベルと STI")
        source_distance = float(np.linalg.norm(
            np.asarray(receiver_point, dtype=float)
            - np.asarray(soundsource_point, dtype=float)))
        level_result = sl.band_levels(
            pulses.time, pulses.energy, pulses.distance, atmosphere, frequencies,
            source_power_db=source_power_db, source_distance=source_distance)
        # ★**位相ごと重ねた値**も出す（`level_method`）。
        #   `both` なら表に区分「複素和」の行が増える
        if str(level_method).lower() in ("coherent", "both"):
            coherent = sl.coherent_levels(
                pulses.time, pulses.energy, pulses.distance, atmosphere,
                frequencies, band_width=band_width,
                source_power_db=source_power_db)
            level_result["coherent"] = coherent["levels"]
            if str(level_method).lower() == "coherent":
                # ★複素和だけを見たいときは、**総合値・A 特性・内訳まで
                #   同じ足し方で出し直す**（2026-09-05）。以前は `levels` だけ
                #   差し替えていたので、1 つの結果の中で足し方が混ざっていた
                for key in ("levels", "direct", "reflected", "early", "late",
                            "a_weighted", "overall", "overall_a"):
                    level_result[key] = coherent[key]
                level_result["excess"] = (level_result["levels"]
                                          - level_result["freefield"])
            level_result["level_method"] = str(level_method).lower()
        if level_filename is not None:
            sl.write_levels(level_filename, level_result)
            print(f"[procedure] 音圧レベルを書き出しました: {level_filename}")
        # ★STI は**オクターブバンド（125〜8k Hz）が前提**の指標（IEC 60268-16）。
        #   1/3 オクターブで回しているときは出さずに知らせる（2026-08-26）
        if ab.is_third_octave(band_width):
            print("[procedure] STI は 1/3 オクターブでは出しません"
                  "（IEC 60268-16 はオクターブ 125〜8k Hz が前提）。"
                  "STI が要るときは帯域幅を 1/1 にしてください")
            sti_filename = None
        if not ab.is_third_octave(band_width):
            sti_result = sl.speech_transmission_index(
                pulses.time, pulses.energy, pulses.distance, atmosphere,
                frequencies, source_power_db=source_power_db,
                noise_level_db=noise_level_db)
        if sti_filename is not None and sti_result is not None:
            sl.write_sti(sti_filename, sti_result)
            print(f"[procedure] STI を書き出しました: {sti_filename}")

    # 統計残響式との突き合わせ。**どちらが正しいという話ではない**。
    # 統計式は拡散音場を前提にした平均像、シミュレーションは特定の受音点での実際の減衰。
    # 大きく食い違うときは、音場が拡散していないか設定に問題があるかの手がかりになる
    if statistical_result is not None and reverberation is not None:
        # **周波数は横**（table.py の共通ルール）
        measured = reverberation["measures"]["T30"]
        knudsen = statistical_result["eyring_knudsen"]
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(knudsen > 0, measured / knudsen, np.nan)
        rows = [("T30(計算)", measured)]
        rows += [(label, statistical_result[key])
                 for key, label in rv.STATISTICAL_LABELS.items()]
        rows += [("比 T30/E-K", ratio)]
        print("[procedure] " + " " * 14
              + "".join(f"{f:>10.0f}" for f in frequencies))
        for name, values in rows:
            print(f"[procedure] {name:>14}"
                  + "".join("       ---" if np.isnan(v) else f"{v:10.3f}"
                            for v in values))

    timing.record("指標", metric_start)
    timing.pairs += 1
    return {"reflection_model": reflection_model, "model": model, "pulses": pulses, "impulse": impulse,
            "ray_method": ray_result,
            "reverberation": reverberation, "statistical": statistical_result,
            "clarity": clarity_result, "level": level_result, "sti": sti_result,
            "frequencies": frequencies,
            "atmosphere": atmosphere,
            # ★**CAD に描かれた位置**を返す（面の上に置き直した位置ではない）。
            #   `run_project` はこれを project.json に書き戻すので、
            #   置き直したぶん（1 mm）が設定に混ざると回すたびに動いてしまう
            "soundsource_point": (source_placement.original
                                  if source_placement is not None
                                  else np.asarray(soundsource_point, dtype=float)),
            "receiver_point": np.asarray(receiver_point, dtype=float)}


def main():
    """コマンドラインから通し実行する。

        cd geosim
        python procedure.py ..\\test.dxf --absorption ..\\absorption.csv --out ..\\結果
    """
    import argparse
    import os

    p = argparse.ArgumentParser(description="幾何音響シミュレーションの通し実行")
    p.add_argument("dxf", help="室形状の DXF ファイル")
    p.add_argument("--absorption", help="吸音率 CSV")
    p.add_argument("--absorption-kind", choices=["normal", "random"],
                   help="吸音率が垂直入射(normal)か残響室法(random)か。"
                        "省略時はファイルの # kind: 宣言を見る")
    p.add_argument("--assignment", help="レイヤ→材料の対応 JSON（CAD を触らずに差し替える）")
    p.add_argument("--bands", type=int, default=8, choices=[6, 8],
                   help="周波数バンド数（8=63〜8kHz / 6=125〜4kHz）")
    p.add_argument("--out", default=".", help="出力先フォルダ（既定: カレント）")
    p.add_argument("--rays", type=int, default=20000, help="音線の本数")
    p.add_argument("--direct-only", action="store_true", help="直接音のみを計算")
    p.add_argument("--nref", type=int, default=8, help="最大反射回数")
    p.add_argument("--radius", type=float, default=0.15, help="受音球の半径 [m]")
    p.add_argument("--temperature", type=float, default=None, help="気温 [℃]（既定 20）")
    p.add_argument("--humidity", type=float, default=None, help="相対湿度 [%%]（既定 40）")
    p.add_argument("--pressure", type=float, default=None, help="気圧 [kPa]（既定 101.325）")
    p.add_argument("--max-time", type=float, default=ir.MAX_TIME,
                   help="インパルス応答の長さ [s]")
    p.add_argument("--unit", help="'mm' / 'm' など。省略すると $INSUNITS から自動判定")
    p.add_argument("--orient-normals", default="cad",
                   choices=["cad", "flip", "shells", "inward"],
                   help="法線の扱い。cad=そのまま / flip=全反転 / shells=シェル単位 / "
                        "inward=面ごとにレイの偶奇で室内側へ揃える"
                        "（CAD で法線を意識せずに描いたモデル用）")
    p.add_argument("--two-sided", action="store_true",
                   help="面の裏からの入射も当てる。CAD の法線がまちまちな"
                        "「板の寄せ集め」モデル用（既定は表からのみ）")
    p.add_argument("--volume", type=float, default=None,
                   help="統計残響式に使う室容積 [m3]。"
                        "閉じていないモデルで統計式と比べたいときに指定する")
    p.add_argument("--source", type=float, nargs=3, metavar=("X", "Y", "Z"),
                   help="音源座標 [m]。省略すると DXF の src レイヤから取る")
    p.add_argument("--receiver", type=float, nargs=3, metavar=("X", "Y", "Z"),
                   help="受音点座標 [m]。省略すると DXF の rec レイヤから取る")
    p.add_argument("--no-impulse", action="store_true",
                   help="インパルス応答・残響時間を計算しない（音線追跡だけ見たいとき）")
    p.add_argument("--source-power", type=float, default=None,
                   help="点音源のパワーレベル PWL [dB]。"
                        "省略すると音圧レベルは相対値（Lw=0 dB）で出る")
    p.add_argument("--no-statistical", action="store_true",
                   help="Sabine / Eyring-Knudsen の統計残響式を計算しない")
    a = p.parse_args()

    os.makedirs(a.out, exist_ok=True)
    base = os.path.splitext(os.path.basename(a.dxf))[0]

    def out(suffix):
        return os.path.join(a.out, f"{base}_{suffix}")

    air_kwargs = {k: v for k, v in (("temperature", a.temperature),
                                    ("humidity", a.humidity),
                                    ("pressure", a.pressure)) if v is not None}
    assignment = (ab.LayerAssignment.load(a.assignment) if a.assignment else None)

    process(soundsource_point=a.source, receiver_point=a.receiver,
            dxf_filename=a.dxf, sphere_radius=a.radius, nref=a.nref,
            direct_only=a.direct_only, soundray_number=a.rays, absorption_csv=a.absorption,
            absorption_kind=a.absorption_kind, layer_assignment=assignment,
            band_number=a.bands, unit=a.unit, orient_normals=a.orient_normals,
            two_sided=a.two_sided, volume=a.volume,
            atmosphere=Atmosphere(**air_kwargs),
            raylog_filename=out("raylog.npz"),
            pulse_filename=out("pulses.csv"),
            impulse_filename=None if a.no_impulse else out("ir.csv"),
            max_time=a.max_time,
            reverberation_filename=None if a.no_impulse else out("rt.csv"),
            decay_filename=None if a.no_impulse else out("decay.csv"),
            statistical=not a.no_statistical,
            room_filename=None if a.no_statistical else out("吸音率と理論値.csv"),
            source_power_db=a.source_power,
            level_filename=None if a.no_impulse else out("spl.csv"),
            sti_filename=None if a.no_impulse else out("sti.csv"))


if __name__ == "__main__":
    main()
