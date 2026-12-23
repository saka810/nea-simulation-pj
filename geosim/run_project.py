"""プロジェクトの設定で計算を回し、結果と図をプロジェクトフォルダに保存する。

`project.Project` の条件をそのまま `procedure.process()` に渡すだけの薄い層。
GUI（`app.py`）とコマンドラインの両方からここを呼ぶので、
**「どこに何を書くか」の決め方が 1 か所に集まる**ようにしてある。

    cd geosim
    python run_project.py "C:\\Users\\...\\JR"
"""

import os
import re
from contextlib import ExitStack
from time import perf_counter
import receiver_grid
import opening_flux
from run_timing import StageTimes, estimate, saved_info
from copy import copy

import numpy as np

import condition_table as ct
import plots
import parallel
import procedure
import project as pj

# 計算に使った PC と所要時間を残すファイル（結果一式の「概要」に並ぶ）
RUN_INFO_FILE = "計算情報.csv"
from atmosphere import Atmosphere


def _freeze_condition_name(project, verbose=True):
    """**この実行で使う条件名を、計算を始める前に確定させる。**

    ★条件シートを選ばずに計算しても、材料は条件表の**先頭シート**のものが使われる
      （`condition_table.sheet_of`）。名前が実態と食い違わないよう、
      `Project.condition_label` はそのシート名へフォールバックする
      （2026-09-06 ユーザー判断・不具合報告 WIN240377 の ②）。

    ★★**ここで `condition_sheet` に焼き付けるのが肝**。条件表は計算の**途中**で
      作られる（`_update_condition_table` は面の情報が要るので `process` のあと）。
      焼き付けないと、同じ 1 回の実行の中で
      「表ができる前に書いた `室_吸音率と理論値.csv`」と
      「表ができた後に書いた `室_現状_まとめ_….csv`」が**混在する**（実際に踏んだ）。

    ★**`project.json` には書き戻さない**（`save()` のあとに立てる）。
      書き戻すと、利用者が選んでいないシート名が設定として残ってしまう。
      受音点ごとの子プロジェクトへは `DEFAULTS` 経由でそのまま伝わる。
    """
    import condition_table as ct

    if project.condition_sheet:
        return
    if _stem_is_named(project):
        return              # 条件表のファイル名が条件名（従来どおり）
    sheet = project._fallback_sheet()
    if not sheet:
        # ★条件表がまだ無い＝**この実行の中で作られる**
        #   （`_update_condition_table` → `ct.update`。面の情報が要るので後半）。
        #   そのとき付く名前（`ct.FIRST_SHEET`）を**先取りする**。
        #   先取りしないと「1 回目は名前なし・2 回目から名前あり」になり、
        #   描き直し（`--redraw`）やまとめ表の作り直しで名前が変わってしまう。
        #   作られるシートは**そのとき実際に使った材料**を記録したものなので、
        #   1 回目にこの名前を付けても実態と食い違わない
        if not ct.is_book(project.condition_path):
            return
        sheet = ct.FIRST_SHEET
    project.condition_sheet = sheet
    if verbose:
        print(f"[run] 条件シートの指定が無いので『{sheet}』として扱います"
              f"（結果ファイル名にもこの名前が付きます）")


_STALE_WARNED = set()


def _warn_stale_points(project, verbose=True):
    """`project.json` の音源・受音点が **DXF と食い違っていたら知らせる**。→ 食い違いの一覧

    ★★2026-09-20（不具合報告 ⑲）。以前は計算のたびに**使った音源を
    `project.json` へ書き戻していた**ので、一度でも計算した室にはその値が残っている。
    `_sources()` は `project.json` を DXF より優先するので、**CAD で音源を動かしても
    古い位置のまま回る**（実案件で 100 万本・40 分が無駄になった。警告も出なかった）。

    書き戻しはもうしないが、**過去の実行で書かれた値は残り続ける**ので、ここで見張る。
    ★**勝手に消さない**（利用者がわざと指定している場合がある）。知らせるだけ。
    ★同じ食い違いは 1 回だけ言う（条件の一括実行で条件の数だけ出ないように）。
    """
    found = []
    wanted = [("音源", "source", "source_points"),
              ("受音点", "receiver", "receiver_points")]
    if all(getattr(project, key, None) is None for _l, key, _a in wanted):
        return found
    try:
        model = _model_for(project, verbose=False)
    except Exception:
        return found            # 読めなければ本計算の側で理由が出る
    for label, key, attr in wanted:
        given = getattr(project, key, None)
        points = list(getattr(model, attr, None) or [])
        if given is None or not points:
            continue
        given = np.asarray(given, dtype=float).reshape(-1)[:3]
        if any(np.allclose(given, np.asarray(q, dtype=float), atol=1.0e-6)
               for q in points):
            continue
        found.append((label, key, given, points))
        mark = (os.path.abspath(project.dxf_path or ""), key,
                tuple(np.round(given, 6)))
        if verbose and mark not in _STALE_WARNED:
            _STALE_WARNED.add(mark)
            shown = " / ".join(str(np.round(np.asarray(q, dtype=float), 3).tolist())
                               for q in points[:4])
            print(f"[run] ★★project.json の{label}が DXF と違います"
                  f"（project.json: {np.round(given, 3).tolist()} ／ DXF: {shown}"
                  f"{' …' if len(points) > 4 else ''}）")
            print(f"[run]   ★いまは **project.json の{label}**で計算します。"
                  f"DXF を更新したのなら、project.json の \"{key}\" を null に"
                  f"戻してください（null なら DXF から取ります）")
    return found


def _stem_is_named(project):
    """条件表のファイル名そのものが条件名になっているか（`条件A.xlsx` など）。"""
    stem = os.path.splitext(os.path.basename(project.condition_path or ""))[0]
    return bool(stem) and stem not in pj.DEFAULT_CONDITION_STEMS


def _ray_plan_for(project, model, *, has_opening=False):
    """本計算と設定画面で同じ吸音率・大気条件から音線数を決める。"""
    import ray_count as rc

    air = Atmosphere(temperature=project.temperature, humidity=project.humidity,
                     pressure=project.pressure)
    volume = project.volume
    if volume is None and model is not None and model.volume is not None:
        volume = abs(model.volume)
    statistics, reason = None, ""
    if project.rays_mode == rc.AUTO and project.calc_method != "ray" and project.rays_quality != "strict":
        if model is None:
            reason = "モデルがありません"
        elif has_opening or _closed_expected(project) is False or model.free_edges:
            reason = "モデルが開いています"
        elif volume is None or not np.isfinite(volume) or volume <= 0:
            reason = model.volume_note or "正の室容積がありません"
        elif not model.mesh:
            reason = "吸音面がありません"
        elif any(face.material not in model.layer_materials for face in model.mesh):
            # DXF 読込時の代用値 0.1 から本数を減らさない。
            reason = "吸音率が未設定の面があります"
        else:
            import absorption as ab
            import reverberation as rv

            frequencies = ab.frequency_bands(project.band_number, project.band_width, project.band_start)
            statistics = rv.statistical_reverberation(
                model.mesh, volume, frequencies=frequencies, atmosphere=air,
                convert_to_random=ct.reflection_model(project) == "impedance", verbose=False)
    return rc.plan(project, air.sound_velocity, volume, statistical=statistics,
                   unavailable_reason=reason), statistics


def _freeze_ray_count(project, model, verbose=True, *, has_opening=False):
    """**この実行で使う音線の本数を、計算を始める前に確定させる**（2026-10-21）。

    `rays_mode` が `auto` なら方式別の推奨から本数を決め（`ray_count.plan`）、
    `project.rays` に焼き付ける。`manual` なら指定の本数のまま。
    ★手動指定で、応答の長さの時刻で届く本数の期待値が 1 本を切れば
      「**精度が怪しい**」と知らせる（2026-10-21 ユーザー指示）。

    ★`save()` のあとに呼ぶ（自動で決めた本数を設定として残さない）。
      子プロジェクト（受音点・音源ごと）には `DEFAULTS` 経由でそのまま伝わる。
    """
    import ray_count as rc

    plan, project._ray_statistics = _ray_plan_for(project, model, has_opening=has_opening)
    project.rays = plan.rays
    if (basis := plan.basis_summary()):
        print(f"[run] {basis}")
        if project.rays_hits not in (None, rc.DEFAULT_HITS):
            print("[run] 自動音線数は rays_quality の基準を使います。旧設定の rays_hits は手動指定時の推奨表示に使います")
    if verbose:
        print(f"[run] {plan.summary()}")
        warning = plan.warning()
        if warning:
            print(f"[run] {warning}")
    return plan


# 試し追跡の結果の控え。★幾何・音源・応答の長さが同じなら条件をまたいで使い回す
# （吸音率に依らない。`_model_for` の控えと同じ考え）
_REFLECTION_SAMPLES = {}


def _freeze_reflection_limit(project, verbose=True, progress=None):
    """**この実行で使う反射回数の上限を、計算を始める前に確定させる**（2026-10-30。
    豊田氏の修正版 backtrace_rev.f90 10-23 版の改善 7）。

    `nref_mode` が `auto` なら、全部の音源から `ray_count.NREF_SAMPLE` 本を
    伝搬距離が「音速 × 応答の長さ」に達するまで制限なしで追い
    （`loop_reflectionmesh.sample_reflections`）、最大反射回数 × `nref_margin` を
    `project.nref` に焼き付ける。`manual` なら指定の回数のまま。
    ★`_freeze_ray_count` と同じく `save()` のあとに呼ぶ（決めた値を設定として残さない）。
    ★面の上に置いた音源は本番と同じく半球に折り返し、面の上へ置き直してから追う。
    """
    import loop_reflectionmesh as lr
    import ray_count as rc
    import sound_ray as sr

    mode = getattr(project, "nref_mode", rc.NREF_MANUAL) or rc.NREF_MANUAL
    if mode not in rc.NREF_MODES:
        raise ValueError(f"反射回数の決め方が分かりません: {mode!r}"
                         f"（{' / '.join(rc.NREF_MODES)}）")
    if mode == rc.NREF_MANUAL:
        if verbose:
            print(f"[run] 最大反射回数 {project.nref} 回（指定）")
        return None
    margin = float(getattr(project, "nref_margin", None) or rc.DEFAULT_NREF_MARGIN)
    velocity = Atmosphere(temperature=project.temperature, humidity=project.humidity,
                          pressure=project.pressure).sound_velocity
    max_length = velocity * float(project.max_time)
    model = _model_for(project, verbose=False)
    points, directions = [], []
    for source in _sources(project, model):
        rays = sr.soundray_generator(rc.NREF_SAMPLE)
        placement = placement_for(project, model, source, verbose=False)
        if placement.on_surface:
            import source_placement as spl
            rays = spl.hemisphere(rays, placement.normal)
            source = placement.point
        points.append(np.asarray(source, dtype=float))
        directions.append(rays)
    if not points:
        raise ValueError("音源が無いので反射回数の上限を決められません")
    key = (_geometry_key(project), tuple(getattr(project, "_opening_layers", ())),
           repr([p.round(9).tolist() for p in points]),
           round(max_length, 9), float(project.radius), bool(project.two_sided))
    sample = _REFLECTION_SAMPLES.get(key)
    if sample is None:
        if verbose:
            print(f"[run] 反射回数の上限を決める試し追跡（{rc.NREF_SAMPLE:,} 本 × "
                  f"音源 {len(points)} 点、応答の長さ {project.max_time:g} s まで）")
        if progress:
            progress("最大反射回数を決める試し追跡", 0.0)
        sample = {"max": 0, "mean": 0.0, "escaped": 0, "capped": 0}
        timing = getattr(project, "_timing", None)
        pool = timing.pool if timing is not None else None
        mesh = _tracing_mesh(project, model)
        for index, (point, rays) in enumerate(zip(points, directions)):
            def notify(fraction):
                progress("最大反射回数を決める試し追跡", (index + fraction) / len(points))

            got = lr.sample_reflections(point, rays, mesh, max_length,
                                        sphere_radius=project.radius,
                                        cap=rc.NREF_CAP, two_sided=project.two_sided,
                                        workers=pool.workers if pool else 1, pool=pool,
                                        progress=notify if progress else None)
            sample["max"] = max(sample["max"], got["max"])
            sample["mean"] = max(sample["mean"], got["mean"])
            sample["escaped"] += got["escaped"]
            sample["capped"] += got["capped"]
        _REFLECTION_SAMPLES[key] = sample
    project.nref = rc.reflection_limit(sample["max"], margin)
    if verbose:
        print(f"[run] 最大反射回数 {project.nref} 回（自動：試し追跡の最大 {sample['max']} 回 × "
              f"余裕 {margin:g}。平均 {sample['mean']:.1f} 回）")
        if sample["capped"]:
            print(f"[run] ★試し追跡で {sample['capped']:,} 本が {rc.NREF_CAP:,} 回に達しました"
                  f"（音線が閉じ込められている可能性）")
        if sample["escaped"]:
            print(f"[run] ★試し追跡で室外へ抜けた音線が {sample['escaped']:,} 本あります"
                  f"（形状データのすき間の可能性）")
    return sample


def run(project, verbose=True, make_figures=True, progress=None,
        reuse_paths=True, save_settings=True):
    """プロジェクトの条件で計算し、結果 CSV と図を書き出す。

    受音点が複数あるときは、**音線追跡を 1 回で済ませて**受音判定だけ点ごとに行う
    （F-6。追跡は受音点に依らない）。結果は受音点ごとに `結果/recN/`・`図/recN/`、
    受音点に依らないもの（室の吸音と理論値・音線軌跡）は `結果/` 直下へ書く。
    ファイル名の頭には対象室＋条件名（`project.name`）が付く。

    ★**音源が複数あるときは 1 点ずつ回す**（2026-09-15。不具合報告 ⑨）。
    結果は `結果/src1/recN/` `結果/src2/recN/` …に分かれ、そのあと
    `source_mix` が見方（平均・重ね合わせ）を作る。
    **音源が 1 点だけなら置き場は従来どおり**（`結果/recN/`）。
    """
    with ExitStack() as resources:
        return _run(project, verbose, make_figures, progress, reuse_paths, save_settings, resources)


def _run(project, verbose, make_figures, progress, reuse_paths, save_settings, resources):
    pj.validate_calc_method(project.calc_method)
    pj.validate_ray_ir_method(project.ray_ir_method)
    pj.validate_rays_quality(project.rays_quality)
    cores = parallel.logical_cores()
    workers = parallel.resolve(project.cpu_mode, project.cpu_count, cores)
    # ★音源・受音点の形を**保存や計算の前に**確かめる（2 点以上を書いた設定を
    #   黙って潰さない。`save_settings=False` でもここで止まる）
    for key in ("source", "receiver"):
        pj.single_point(getattr(project, key), key)
    project.ensure_dirs()
    grid_enabled = receiver_grid.enabled(project)
    opening_spec = opening_flux.read(project)
    if project.calc_method != "image" and (
            not np.isfinite(project.ray_echogram_bin_ms) or project.ray_echogram_bin_ms <= 0):
        raise ValueError("音線法のエコーグラムの時間刻みは正の値にしてください")
    if verbose:
        print(f"[run] 計算方法 {pj.CALC_METHODS[project.calc_method]}")
    scatter_file = os.path.isfile(project.path("散乱係数.csv"))
    if scatter_file and project.calc_method != "ray":
        print("[散乱] 虚像法・両方の共有追跡は鏡面反射です。散乱を使うには音線法単独を選んでください")
    for name, default in pj.DEFAULTS.items():
        value = getattr(project, name)
        if type(default) is bool and type(value) is not bool:
            raise ValueError(f"{name} は true または false で指定してください（指定値 {value!r}）")
    if save_settings:
        # 実行した条件を必ず残す（あとで再現できるように）。格子・開口・音線エコーグラムでも残す
        # （格子・開口の点は複製と `_openings` に持つだけなので、受音点は書き換わらない）。
        # ★★ここを条件付きにしない（2026-12-02〜03 に 3 回、機能追加のたびに保存を止める取り違えがあった）
        project.save()
    if grid_enabled and verbose:
        print(f"[run] 警告: {receiver_grid.FILENAME} があるので受音点は格子を使います。"
              "通常の受音点は今回は計算しません"
              f"（やめるときは {receiver_grid.FILENAME} に \"enabled\": false）")
    _freeze_condition_name(project, verbose=verbose)
    project = copy(project)
    timing = project._timing = StageTimes()
    project._workbooks = []
    project._receiver_counts = {}
    project._keep_ray_hits = not grid_enabled and opening_spec is None
    if grid_enabled:
        project.receiver = None  # この実行の受音点は格子。元の設定は親が保持する。
        if project.calc_method != "image":
            reuse_paths = False  # 格子の受音履歴は保存せず、実行中に共有する。
    _warn_stale_points(project, verbose=verbose)
    if project.nref_mode == "manual" and project.nref == 0 and not project.direct_only:
        print("[run] 警告: nref=0 は直接音のみで計算します。direct_only を指定してください")
        project.direct_only = True
    if project.direct_only and project.ray_echogram:
        print("[run] 直接音のみのため、反射を評価する音線エコーグラムは出力しません")
    project._keep_ray_hits &= not project.direct_only
    dxf = project.dxf_path
    if not dxf or not os.path.exists(dxf):
        raise FileNotFoundError(f"DXF が見つかりません: {project.dxf!r}")
    model = _model_for(project)
    if not project.direct_only:
        project._ray_plan = _freeze_ray_count(project, model, verbose=verbose,
                                              has_opening=opening_spec is not None)
    if opening_spec is not None:
        model = _model_for(project)
        project._openings = opening_flux.prepare(model, opening_spec, _assignment_for(project))
        project._opening_layers = opening_spec[0]
        sources = _sources(project, model)
        if not sources:
            raise ValueError("開口の流出方向を決めるため音源を指定してください")
        for source in sources:
            for patch in project._openings.patches:
                patch.outward(source)
    if grid_enabled:
        import json
        with open(project.path(receiver_grid.FILENAME), encoding="utf-8-sig") as stream:
            grid_spec = json.load(stream)
        seat_layer = grid_spec.get("layer")
        if seat_layer is not None:
            model = _model_for(project)
            if seat_layer not in model.face_layers:
                raise ValueError(f"DXF に客席面レイヤ {seat_layer!r} がありません")
            if opening_spec and seat_layer in opening_spec[0]:
                raise ValueError("客席面と開口に同じレイヤは指定できません")
            if opening_spec is None:
                project._openings = opening_flux.Openings([], [], range(len(model.mesh)))
            project._openings.retained = [i for i in project._openings.retained
                                          if model.face_layers[i] != seat_layer]
            project._opening_layers = [*getattr(project, "_opening_layers", []), seat_layer]
    project._ray_scatter = None
    if (project.ray_echogram or (scatter_file and project.calc_method == "ray")) and not project.direct_only:
        import absorption as ab
        import ray_echogram as echo
        frequencies = ab.frequency_bands(project.band_number, project.band_width, project.band_start)
        project._scattering = echo.scattering_table(project.folder, set(_model_for(project).face_layers),
                                                     frequencies)
        if project.calc_method == "ray" and project._scattering:
            import numba_trace as nt
            project._ray_scatter = nt.Scattering.prepare(
                model.face_layers, project._scattering, frequencies, project.ray_echogram_seed)
            if project._ray_scatter is not None:
                if not project._keep_ray_hits or _shared_trace_backend(project) != "Numba":
                    raise ValueError("散乱係数の指定には通常受音点の Numba 音線法が必要です"
                                     "（格子・開口・C++・従来の追跡は非対応）")
                print(f"[音線法] ランバート散乱を適用。乱数の種 {project.ray_echogram_seed}")
                if project.nref_mode == "auto":
                    print("[散乱] 自動反射上限は鏡面試行に基づきます。上限到達本数も確認してください")
    if project.ray_echogram and not project.direct_only:
        echo.validate(project.rays if project.ray_echogram_rays is None else project.ray_echogram_rays,
                      project.ray_echogram_seed, project.radius, project.max_time, project.ray_echogram_bin_ms)
    timing.cpu_label = parallel.CPU_LABELS[project.cpu_mode]
    sources = _sources(project, model)
    if not sources:
        raise ValueError("音源を指定するか DXF に src 点を置いてください")
    if project.direct_only:
        timing.cpu_label += "、直接音のみは直列"
    elif workers > 1:
        try:
            timing.pool = resources.enter_context(
                parallel.RunPool(workers, _tracing_mesh(project, model), project.two_sided))
        except parallel.ParallelError as error:
            print(f"[run] 警告: 1 コアで計算します（{error}）")
            timing.cpu_label += "、プール作成に失敗したため直列"
        else:
            timing.workers = workers
    print(f"[run] 使うコア数 {timing.workers} / {cores}（{timing.cpu_label}）")
    # ★★**音源が複数あれば 1 点ずつ回す**（2026-09-15 ユーザー要望。不具合報告 ⑨）。
    #   それまでは `model.source_points[0]` を黙って使い、2 点目以降を捨てていた。
    #   結果は `結果/srcM/recN/` に分かれ、そのあと `source_mix` が合成を作る
    # 実行用の複製だけに方式を固定する。次の実行ではシートを読み直す。
    project._reflection_model = ct.reflection_model(project)
    import source_attributes as sa
    if grid_enabled:
        project._grid_planes = receiver_grid.prepare(project, model, sources, grid_spec)
        project._grid = np.concatenate([p.points for p in project._grid_planes])
        message = f"受音点格子 {len(project._grid)} 点 × 音源 {len(sources)} 点"
        if opening_spec is not None:
            extra = sum(len(patch.points) for patch in project._openings.patches)
            message += f"（開口点は各音源に {extra} 点追加）"
        print("[run] " + message)
        if progress:
            progress(message, None)
    _estimate_run(project, model, sources, progress)
    if not project.direct_only:
        _freeze_reflection_limit(project, verbose=verbose, progress=progress)
    timing.preparation = perf_counter() - timing.start
    from grid_distribution import clear_previous
    clear_previous(project)
    names = [f"src{k + 1}" for k in range(len(sources))]
    project._source_attributes = sa.read_attributes(project.folder, names)
    if len(sources) > 1:
        result = _run_sources(project, sources, verbose=verbose, make_figures=make_figures,
                              progress=progress, reuse_paths=reuse_paths)
    else:
        project._emitter = project._source_attributes.get("src1")
        result = _run_source(project, verbose=verbose, make_figures=make_figures,
                             progress=progress, reuse_paths=reuse_paths)
        result["shelves"] = [None]
        sa.write_snapshot(project.result_path("source_attributes"), project._source_attributes)
    if grid_enabled:
        from grid_distribution import write as write_distribution
        if project.calc_method != "ray":
            write_distribution(project, result, project._grid_planes, grid_spec, make_figures)
        if project.calc_method != "image":
            print("[格子・音線法] 帯域別の受音エネルギーを合算して分布を出します（波形の合成は省略）")
            started = perf_counter()
            write_distribution(project, result, project._grid_planes, grid_spec, make_figures, ray=True)
            grid_ray_seconds = perf_counter() - started
    elapsed = perf_counter() - timing.start
    rows = timing.rows(project, len(sources), elapsed)
    if project._ray_scatter is not None:
        rows.extend([("音線法の散乱", "ランバート"), ("散乱の乱数の種", project.ray_echogram_seed),
                     ("散乱係数の帯域 [Hz]", " / ".join(map(str, project._ray_scatter.frequencies)))])
        rows.extend(("散乱係数 " + layer, " / ".join(map(str, values)))
                    for layer, values in project._scattering.items())
    if grid_enabled and project.calc_method != "image":
        rows.extend([("音線法の格子点数", len(project._grid)),
                     ("音線法の格子分布出力 [s]", grid_ray_seconds),
                     ("音線法の格子波形", "省略")])
    if opening_spec is not None:
        rows.append(("音源あたりの開口点数", sum(len(p.points) for p in project._openings.patches)))
        rows.append(("開口点の計算・集計 [s]", timing.opening_seconds))
    rows.extend((tag + " 受音点数", count) for tag, count in project._receiver_counts.items())
    rows.extend([("実測合計 [s]", elapsed), ("本計算の音線数", 0 if project.direct_only else project.rays)])
    write_run_info(project, elapsed, verbose=verbose, reflection_model=project._reflection_model,
                   timing_rows=rows)
    # 概要には今回の計算情報を載せる。全音源が終わってから一度ずつ作る。
    import workbook as wb
    for shelf in project._workbooks:
        try:
            wb.write(shelf, verbose=verbose)
        except Exception as error:
            print(f"[run] 結果一式（Excel）を作れませんでした: {error}")
    return result


def _cpp_shared_trace(project):
    """任意の高速化は通常の複数受音点だけ。格子と開口は従来の経路を使う。"""
    return (os.environ.get("GEOSIM_CPP_TRACE") == "1"
            and getattr(project, "_keep_ray_hits", False))


def _shared_trace_backend(project):
    """共有追跡（通常の複数受音点）に使う実装の名前。"Python"／"Numba"／"C++"。

    ★2026-12-21 ユーザー判断「Python をベースに Numba で高速化」。Numba が入っていれば
    Numba 版（`numba_trace.py`）を使う。結果は従来とビット単位で同じ（試験 [96]）。
    - `GEOSIM_CPP_TRACE=1` を明示したときだけ C++ 版（任意。DLL のビルドが要る）
    - `GEOSIM_NUMBA_TRACE=0` で従来の追跡に戻せる（照合・切り分け用）
    - Numba を読み込めなければ、理由を告げて従来の追跡を使う（黙って遅くしない）
    格子と開口は従来の経路を使う（C++ 版と同じ範囲）。
    """
    if not getattr(project, "_keep_ray_hits", False):
        return "Python"
    if _cpp_shared_trace(project):
        return "C++"
    if os.environ.get("GEOSIM_NUMBA_TRACE") == "0":
        return "Python"
    import numba_trace
    return "Numba" if numba_trace.available() else "Python"


def _estimate_run(project, model, sources, progress):
    """結果の消去や本計算の前に、対象モデルで追跡時間を測る。"""
    receivers = _receivers(project)
    openings = getattr(project, "_openings", None)
    if openings is not None:
        receivers.extend(point for patch in openings.patches for point in patch.points)
    count = len(receivers)
    if count > 1 and _cpp_shared_trace(project):
        # Python の試し追跡時間を C++ の予測として出さない。
        message = "[C++] 共有追跡の概算を省略します。実測値を計算情報に記録します"
        print(message)
        if progress:
            progress(message, None)
        return
    sample = None
    timing = project._timing
    # ★本追跡と同じ実装で試す（従来の追跡で測ると Numba の時間を数十倍長く見積もる）
    scatter = getattr(project, "_ray_scatter", None)
    backend = _shared_trace_backend(project) if count > 1 or scatter is not None else "Python"
    if not project.direct_only:
        import loop_reflectionmesh as lr
        import mesh_method as mm
        import ray_count as rc
        import sound_ray as sr
        import source_placement as spl

        if progress:
            progress("計算時間の見積もり用に試し追跡しています", None)
        placement = placement_for(project, model, sources[0], verbose=False)
        directions = sr.soundray_generator(min(project.rays, 2048))
        if placement.on_surface:
            directions = spl.hemisphere(directions, placement.normal)
        air = Atmosphere(temperature=project.temperature, humidity=project.humidity,
                         pressure=project.pressure)
        faces = (timing.pool.faces if timing.pool else
                 mm.collision_arrays(_tracing_mesh(project, model), project.two_sided))
        # 自動の 10 万本の試し追跡を待たず、設定した応答の長さで先に概算を出す。
        nref = rc.NREF_CAP if project.nref_mode == rc.NREF_AUTO else project.nref
        if backend == "Numba":
            import numba_trace as nt
            if scatter is not None:
                faces = scatter.faces(model.mesh, project.two_sided)
            sample = nt.timed_sample(placement.point, receivers, directions, nref,
                                     _tracing_mesh(project, model), faces,
                                     project.radius, air.sound_velocity * project.max_time,
                                     scattering=scatter)
        else:
            sample = lr.timed_sample(placement.point, receivers, directions, nref, faces,
                                     project.radius, air.sound_velocity * project.max_time)
    forecast = timing.estimate = estimate(
        project, len(sources), max(1, count) * len(sources), RUN_INFO_FILE,
        sample=sample, workers=timing.workers, receivers=count, backend=backend)
    print(forecast.message)
    if progress:
        progress(forecast.message, None)


def _sources(project, model=None):
    """計算する音源の一覧。`project.source` の指定が最優先、無ければ DXF から。

    ★**全部返す**のが肝（不具合報告 ⑨）。`_source_of()` は 1 点しか返さないので、
    音源が 2 点あっても 2 点目が黙って捨てられていた。
    """
    if project.source is not None:
        return [np.asarray(project.source, dtype=float)]
    if model is None:
        # ★**使い回すモデルから取る**（2026-09-20。高速化の提案 ①）。
        #   点が欲しいだけでも DXF を丸ごと読むので、1 回 1.74 秒かかっていた
        model = _model_for(project, verbose=False)
    return [np.asarray(p, dtype=float)
            for p in (getattr(model, "source_points", None) or [])]


def _ordered(project, model, verbose=True):
    """**測定点の並び**（`測定点順.json`）を当てる（2026-09-15 ユーザー要望）。

    ★DXF に出てきた順のままだと `結果/recN/` の N が CAD のラベルとずれる
    （実案件で `rec1` が R4 になっていた）。読んだ直後に 1 回だけ通す。
    """
    import point_order as po

    try:
        model = po.apply(project, model, verbose=verbose)
    except Exception as error:      # 並びが当たらなくても計算は続けられる
        print(f"[run] 測定点の並びを当てられませんでした: "
              f"{type(error).__name__}: {error}")
        return model
    # ★★**前回の計算と並びが変わっていたら知らせる**（2026-09-20。不具合報告 ⑯）。
    #   DXF を作り直すと `POINT` の出てくる順が変わりうるので、黙って
    #   `結果/src1/` `結果/rec1/` の中身が別の点にすり替わる。
    #   ここで気づけば 50 分の無駄打ち（経路の使い回しも効かなくなる）を防げる
    try:
        po.check_against_previous(project, model, applied=True, verbose=verbose)
    except Exception as error:      # 突き合わせに失敗しても計算は続けられる
        print(f"[run] 前回の測定点と突き合わせられませんでした: "
              f"{type(error).__name__}: {error}")
    return model


def _run_sources(project, sources, verbose=True, make_figures=True,
                 progress=None, reuse_paths=True):
    """**音源を 1 点ずつ**回し、そのあと合成（`source_mix`）を作る。

    ★**`project.json` に音源を書き戻さない**（`save_settings=False`）。
    書き戻すと `source` が 1 点に固定され、**次回から 1 点目しか回らなくなる**
    （2026-09-06 に一括実行で踏んだのと同じ落とし穴）。

    ★測定点の一覧（`結果/<室>_測定点.csv`）は**全部の音源を 1 枚に**並べたいので、
    音源ごとの `_run_source` では書かず、ここで最後に 1 回だけ書く。
    """
    import source_mix as sx

    if verbose:
        print(f"[run] ★音源が {len(sources)} 点あります。"
              f"**1 点ずつ**計算して `結果/src1` `結果/src2` … に分けます"
              f"（ISO 3382 は音源位置ごとに測る）")
    results = []
    for order, point in enumerate(sources):
        sub = _sub_source(project, order, point)
        sub._statistical = results[0].get("statistical") if results else None
        if verbose:
            print("")
            print(f"[run] ══ 音源 {order + 1}/{len(sources)} "
                  f"{np.round(point, 3).tolist()} → 結果/{sub.source_folder}/")
        results.append(_run_source(
            sub, verbose=verbose, make_figures=make_figures,
            reuse_paths=reuse_paths, write_points=False,
            progress=_prefixed(progress, f"音源{order + 1}/{len(sources)} ")))

    _write_points(project, model=results[0].get("model"), sources=sources,
                  verbose=verbose)
    import source_attributes as sa
    sa.write_snapshot(project.result_path("source_attributes"), project._source_attributes)
    mixed_dirs = []
    try:
        mixed_dirs = sx.write_all(project, verbose=verbose, source_results=results)
    except Exception as error:      # 合成が作れなくても音源ごとの結果は残る
        print(f"[run] 合成（音源のまとめ方）を作れませんでした: "
              f"{type(error).__name__}: {error}")
    shelves = [f"src{i + 1}" for i in range(len(sources))]
    shelves.extend(dict.fromkeys(os.path.basename(os.path.dirname(path)) for path in mixed_dirs))
    return {**results[0], "sources": sources, "source_results": results, "shelves": shelves}


def _sub_source(project, order, point):
    """音源 `order` 番目（0 始まり）を扱う `Project`。結果は `結果/srcM/` へ。"""
    sub = pj.Project(project.folder,
                     **{k: getattr(project, k) for k in pj.DEFAULTS})
    sub._timing = getattr(project, "_timing", None)
    sub._grid = getattr(project, "_grid", None)
    sub._openings = getattr(project, "_openings", None)
    sub._workbooks = getattr(project, "_workbooks", None)
    sub._receiver_counts = getattr(project, "_receiver_counts", None)
    sub._reflection_model = getattr(project, "_reflection_model", None)
    sub._ray_statistics = getattr(project, "_ray_statistics", None)
    sub._scattering = getattr(project, "_scattering", None)
    sub._ray_scatter = getattr(project, "_ray_scatter", None)
    sub._keep_ray_hits = getattr(project, "_keep_ray_hits", False)
    sub.source = np.asarray(point, dtype=float).tolist()
    sub._emitter = getattr(project, "_source_attributes", {}).get(f"src{order + 1}")
    sub.source_index = order + 1
    return sub


def _run_source(project, verbose=True, make_figures=True, progress=None,
                reuse_paths=True, write_points=True):
    result = _run_source_receivers(project, verbose, make_figures, progress, reuse_paths, write_points)
    pairs = result.get("results", [result])
    if project.ray_echogram and not project.direct_only and pairs:
        import ray_echogram as echo

        started = perf_counter()
        if project._timing.workers > 1:
            print("[音線エコーグラム] 乱数とエネルギーの加算順を保つため 1 コアで計算します")
        if progress:
            progress("音線エコーグラムを計算中", None)
        model = result["model"]
        frequencies = result["frequencies"]
        openings = getattr(project, "_openings", None)
        layers = (model.face_layers if openings is None else
                  [model.face_layers[i] for i in openings.retained])
        count = project.rays if project.ray_echogram_rays is None else project.ray_echogram_rays
        fluence, hits, effective, reference = echo.trace(
            _tracing_mesh(project, model), layers, project._scattering, project._placement,
            [item["receiver_point"] for item in pairs], frequencies, result["atmosphere"],
            project._emitter, count=count, radius=project.radius, max_time=project.max_time,
            bin_ms=project.ray_echogram_bin_ms, seed=project.ray_echogram_seed,
            reflection_model=project._reflection_model, two_sided=project.two_sided)
        for k, item in enumerate(pairs):
            measures = ((item["reverberation"] or {}).get("measures", {})
                        if project.calc_method != "ray" else {})
            echo.write(_sub_project(project, k), frequencies, fluence[k], hits[k],
                       effective[k], reference, measures)
        project._timing.echogram_rays += count
        project._timing.echogram_seconds += perf_counter() - started
    return result


def _run_source_receivers(project, verbose, make_figures, progress, reuse_paths, write_points):
    """**音源 1 点ぶん**の計算（受音点は全部）。従来の `run()` の中身。"""
    receivers = _receivers(project)
    if project.calc_method != "image":
        project._ray_context = {}
        if getattr(project, "_ray_scatter", None) is not None:
            project._ray_context.update(scattering=project._ray_scatter,
                                        faces=project._ray_scatter.faces(_model_for(project).mesh,
                                                                         project.two_sided))
    openings = getattr(project, "_openings", None)
    if openings is not None:
        project.ensure_dirs()
        if not receivers:
            project.clear_results(verbose=verbose)
        if openings.patches and project.calc_method != "image":
            print("[開口] 透明化したモデルの追跡を音線法と開口点で共有し、収支は従来のバックトレースで集計します")
    if getattr(project, "_receiver_counts", None) is not None:
        count = len(receivers) if openings is not None else max(1, len(receivers))
        project._receiver_counts[project.source_folder or "src1"] = count
    model = _model_for(project)
    source = _source_of(project, model)
    if source is not None:
        project._placement = placement_for(project, model, source, verbose=verbose)
    old_map = os.path.join(project.figure_dir(shared=True, source_shared=False),
                           project.prefixed("格子音圧分布.png"))
    if os.path.isfile(old_map):
        os.remove(old_map)
    has_opening_points = openings is not None and bool(openings.patches)
    if not has_opening_points and len(receivers) <= 1 and getattr(project, "_ray_scatter", None) is None:
        # 1 点でも `結果/rec1/` に入れる（点数によって置き場が変わらないように）
        result = _run_one(_sub_project(project, 0),
                          receivers[0] if receivers else None,
                          verbose=verbose, make_figures=make_figures,
                          head_azimuth=project.head_azimuth_for(0),
                          statistical_result=getattr(project, "_statistical", None),
                          reuse_paths=reuse_paths, progress=progress)
        if write_points:
            _write_points(project, receivers, result.get("model"), verbose=verbose)
        _write_summaries(project, verbose=verbose)
        return result

    # ★保存した経路が全受音点ぶんそろっていれば、音線追跡そのものを省く（F-9）。
    #   虚像経路がまだ無い点は、保存した全受音履歴からバックトレースする。
    if not has_opening_points and (project.direct_only or
                             (reuse_paths and _paths_ready(project, receivers, verbose=verbose))):
        results, shared_statistical = [], getattr(project, "_statistical", None)
        for k, point in enumerate(receivers):
            sub = _sub_project(project, k)
            if verbose:
                print("")
                print(f"[run] ── 受音点 {k + 1}/{len(receivers)}"
                      + ("（直接音のみ）" if project.direct_only else "（保存した経路から再開）"))
            results.append(_run_one(sub, point, verbose=verbose,
                                    make_figures=make_figures,
                                    head_azimuth=project.head_azimuth_for(k),
                                    reuse_paths=reuse_paths,
                                    statistical_result=shared_statistical,
                                    progress=_prefixed(progress,
                                                       f"受音点{k + 1}/{len(receivers)} ")))
            # 統計残響式は受音点に依らないので 1 点目の結果を配る（無駄なループを消す）
            shared_statistical = (shared_statistical
                                  or results[-1].get("statistical"))
        if write_points:
            _write_points(project, receivers, results[0].get("model"),
                          verbose=verbose)
        _write_summaries(project, verbose=verbose)
        return {"receivers": receivers, "results": results, **results[0]}

    # ★音線追跡は**受音点に依らない**ので 1 回だけ回し、受音点ごとに配る（F-6）。
    #   受音しても音線は打ち切られないため、受音球をいくつ置いても追跡は同じ。
    #   受音点ごとに追い直していたときは、その回数だけ全部やり直していた
    trace_points = list(receivers)
    if openings is not None:
        for patch in openings.patches:
            trace_points.extend(patch.points)
    traced, hit_data, recorder = None, None, None
    if not project.direct_only:
        if verbose:
            print(f"[run] 受音判定 {len(trace_points)} 点ぶんの音線追跡を1回で行います")
        traced, recorder = _trace_once(project, trace_points, verbose=verbose, progress=progress)
        if traced is not None and (project.calc_method != "image" or
                                   getattr(project, "_keep_ray_hits", False)):
            traced, hit_data = traced

    results, shared_statistical = [], getattr(project, "_statistical", None)
    for k, point in enumerate(receivers):
        sub = _sub_project(project, k)
        if verbose:
            print(f"\n[run] ── 受音点 {k + 1}/{len(receivers)} "
                  f"{np.round(point, 3).tolist()} → {sub.folder}")
        # ★親（k=0）の project.json には受音点を書き戻さない。
        #   書き戻すと `receiver` が 1 点に固定され、**次回から 1 点目しか回らなくなる**
        # ★project.json は 1 つだけなので受音点は書き戻さない。
        #   書き戻すと `receiver` が 1 点に固定され、次回から 1 点しか回らなくなる
        results.append(_run_one(sub, point, verbose=verbose,
                                make_figures=make_figures,
                                head_azimuth=project.head_azimuth_for(k),
                                traced_history=None if traced is None else traced[k],
                                traced_hits=None if hit_data is None else hit_data[k],
                                reuse_paths=False,
                                statistical_result=shared_statistical,
                                progress=_prefixed(progress,
                                                   f"受音点{k + 1}/{len(receivers)} ")))
        shared_statistical = shared_statistical or results[-1].get("statistical")
    if recorder is not None:
        # 軌跡は受音点に依らないので `結果/` 直下に 1 つだけ置く。
        # `clear_results` のあとに置かないと消される
        recorder.save_npz(project.result_path("raylog"), original_faces=openings.retained if openings else None)
    if openings is not None and openings.patches:
        started = perf_counter()
        opening_statistics = _opening_results(project, model, source, traced, len(receivers), progress)
        project._timing.opening_seconds += perf_counter() - started
    if write_points:
        _write_points(project, receivers, model, verbose=verbose)
    _write_summaries(project, verbose=verbose)
    if not results:
        return {"model": model, "receivers": [], "results": [], "statistical": opening_statistics,
                "reflection_model": project._reflection_model}
    return {"receivers": receivers, "results": results, **results[0]}


def _tracing_mesh(project, model):
    openings = getattr(project, "_openings", None)
    return model.mesh if openings is None else openings.mesh(model)


def _opening_results(project, model, source, traced, offset, progress):
    import absorption as ab
    import mesh_method as mm
    import read_dxffile as rd

    openings = project._openings
    air = Atmosphere(temperature=project.temperature, humidity=project.humidity, pressure=project.pressure)
    frequencies = ab.frequency_bands(project.band_number, project.band_width, project.band_start)
    table = _absorption_table_for(project, calculation=True)
    rd.apply_absorption(model, table, band_number=project.band_number, verbose=False)
    if not offset:
        rd.check_model(model, absorption_table=table, closed_expected=_closed_expected(project))
    faces = mm.collision_arrays(openings.mesh(model), two_sided=project.two_sided)
    count = sum(len(patch.points) for patch in openings.patches)
    statistics = getattr(project, "_statistical", None)

    def calculate(index, point):
        nonlocal statistics
        first = offset == 0 and index == 0
        if progress:
            progress(f"開口点 {index + 1}/{count}", index / count)
        result = procedure.process(
            source, point, project.dxf_path, project.radius, project.nref, project.rays,
            model=model, openings=openings, opening_faces=faces, calc_method="image",
            band_number=project.band_number, band_start=project.band_start, band_width=project.band_width,
            reflection_model=project._reflection_model, absorption_table=table, atmosphere=air,
            two_sided=project.two_sided, source_placement=project._placement, emitter=project._emitter,
            traced_history=None if traced is None else traced[offset + index],
            direct_only=project.direct_only, impulse_method=project.impulse_method, max_time=project.max_time,
            statistical=first and project.statistical, statistical_result=statistics, volume=project.volume,
            statistical_estimate=getattr(project, "_ray_statistics", None),
            room_filename=project.result_path("room") if first else None,
            clarity=False, reuse_paths=False, timing=project._timing)
        if first:
            statistics = result["statistical"]
            _update_condition_table(project, model)
        return result["pulses"]

    opening_flux.write(project, openings, source, calculate, frequencies, air)
    return statistics


def _paths_ready(project, receivers, verbose=True):
    """保存した経路が**全受音点ぶん**使えるかを、計算に入る前に確かめる。

    ★ここで確かめてから音線追跡を省く。1 点でも使えなければ
    従来どおり「1 回の追跡を全受音点で共有」する（F-6）ほうが速いので、
    虚像法では、点ごとに虚像経路と全受音履歴のどちらで再開してもよい。

    指紋（モデルの形・法線・パッチの分け方・音源・受音点・音線数・
    最大反射回数・受音球）が全部合ったときだけ True。
    """
    import mesh_method as mm
    import path_cache as pc

    try:
        backtrace_points = 0
        model = _model_for(project)
        source = _source_of(project, model)
        if source is None:
            return False
        mesh = _tracing_mesh(project, model)
        scatter = getattr(project, "_ray_scatter", None)
        faces = (project._ray_context["faces"] if scatter is not None
                 else mm.collision_arrays(mesh, two_sided=project.two_sided))
        # ★**面の上に置いた音源は置き直した位置で指紋を取る**（2026-08-24）。
        #   `procedure` 側は置き直してから指紋を取るので、ここで合わせないと
        #   「経路が無い」と判断してしまい、条件を変えるたびに追跡し直しになる
        placement = placement_for(project, model, source, verbose=False)
        if placement.on_surface:
            source = placement.point
        air = Atmosphere(temperature=project.temperature, humidity=project.humidity,
                         pressure=project.pressure)
        for index, point in enumerate(receivers):
            sub = _sub_project(project, index)
            mark = pc.fingerprint(mesh, faces, source, point, project.rays,
                                  project.nref, project.radius, project.two_sided,
                                  air.sound_velocity * project.max_time, placement, scattering=scatter)
            if project.calc_method != "image":
                if pc.load_ray_hits(sub.existing_result_path("ray_paths"), mark,
                                    legacy=sub.paths_cache(), verbose=verbose, check_only=True) is None:
                    return False
                continue
            # ★測定点を全部渡す。位置が合わないとき「並びが入れ替わっただけ」
            #   かどうかを見て対処法を添えてもらう（2026-09-20。不具合報告 ⑯）
            known = {"source": list(model.source_points or []),
                     "receiver": list(model.receiver_points or [])}
            if pc.load(sub.paths_cache(), mark, verbose=False,
                       points=known) is None:
                # procedure.process と同じ優先順。虚像法では最後の入射方向は不要。
                if getattr(sub, "_keep_ray_hits", False) and pc.load_ray_hits(
                        sub.existing_result_path("ray_paths"), mark, verbose=verbose,
                        check_only=True, require_direction=False) is not None:
                    backtrace_points += 1
                    continue
                if verbose:
                    # 理由は `pc.compare` が出す。もう一度呼んで表示させる
                    pc.load(sub.paths_cache(), mark, verbose=True, points=known)
                    print(f"[run] 受音点 {index + 1} の経路が不足するため共有追跡します")
                return False
    except Exception as error:      # 判定に失敗したら安全側（追跡からやり直す）
        print(f"[run] 経路の使い回しを判定できませんでした: "
              f"{type(error).__name__}: {error}")
        return False
    if verbose:
        print(f"[run] 保存した経路で音線追跡を省きます（{len(receivers)} 点）")
        if backtrace_points:
            print(f"[run] うち {backtrace_points} 点は受音履歴からバックトレースします")
    return True


# ★★**読んだモデルを使い回す**（2026-09-20。高速化の提案 ①）。
#   実案件（階段教室・779 三角形）は 1 回読むのに **1.74 秒**かかるのに、
#   1 条件を回すのに **17 回**読んでいた（音源 × 受音点ごとに 1 回ずつなど）。
#   F-6「音線追跡は受音点をまたいで 1 回」と同じ考えをモデルの読み込みにも当てる。
#   ★**幾何だけ使い回し、吸音率は毎回貼り直す**ので、条件（材料）を変えても正しい。
_MODEL_CACHE = []          # [(鍵, model), …]。直近のものだけ持つ
MODEL_CACHE_SIZE = 2       # 条件を行き来しても効くよう 2 つ
REUSE_MODEL = True         # 切りたいときは False（参照実装との突き合わせ用）


def clear_model_cache():
    """使い回しているモデルを捨てる（DXF を差し替えたときなど）。"""
    _MODEL_CACHE.clear()
    _FACE_COUNT_CACHE.clear()


def _geometry_key(project):
    """**幾何が同じか**を見分ける鍵。★吸音率の値は入れない（F-9 と同じ約束）。

    幾何を決めるのは DXF そのもの（中身が変われば更新時刻と大きさが変わる）と、
    読み方（単位・法線の扱い・バンド数）と、手で直した分
    （`normals.json` / `materials.json`）と、測定点の並び（`測定点順.json`）。
    """
    import point_order as po

    dxf = os.path.abspath(project.dxf_path or "")
    try:
        status = os.stat(dxf)
        stamp = (status.st_mtime_ns, status.st_size)
    except OSError:
        stamp = None
    flipped, _note = project.load_flipped_faces()
    return (dxf, stamp, project.unit, project.orient_normals,
            project.band_number,
            repr(sorted(flipped)),
            repr(sorted((_face_materials_for(project) or {}).items())),
            repr(po.load(project, verbose=False)))


def _model_for(project, verbose=False):
    """プロジェクトの設定で DXF を読む（吸音率・法線・面ごとの材料まで反映）。

    ★**幾何が同じなら読み直さない**（`_geometry_key`）。吸音率は毎回貼り直す。
    """
    import read_dxffile as rd

    table = _absorption_table_for(project, verbose=verbose)
    key = _geometry_key(project) if REUSE_MODEL else None
    if key is not None:
        for saved_key, saved_model in _MODEL_CACHE:
            if saved_key == key:
                # ★幾何は同じ。**吸音率だけ貼り直す**（材料が変わっていても正しい）
                return rd.apply_absorption(saved_model, table,
                                           band_number=project.band_number,
                                           verbose=verbose)
    started = perf_counter()
    model = rd.read_model(project.dxf_path, unit=project.unit,
                          absorption_table=table,
                          orient_normals=project.orient_normals,
                          band_number=project.band_number,
                          flip_faces=_flip_faces_for(project),
                          face_materials=_face_materials_for(project),
                          verbose=verbose)
    # ★**並べ替えてから**控える（`po.apply` はその場で入れ替えるので、
    #   控えたあとにもう一度当てると二重に並べ替わる）
    if getattr(project, "_timing", None):
        project._timing.record("DXF読込", started)
    model = _ordered(project, model, verbose=verbose)
    if key is not None:
        _MODEL_CACHE.append((key, model))
        del _MODEL_CACHE[:-MODEL_CACHE_SIZE]
    return model


def _source_of(project, model):
    if project.source is not None:
        return np.asarray(project.source, dtype=float)
    if model.source_points:
        return np.asarray(model.source_points[0], dtype=float)
    return None


def run_conditions(project, conditions=None, verbose=True, make_figures=True,
                   progress=None, reuse_paths=True):
    """**複数の条件（材料条件表）をまとめて回す**（依頼 2026-08-21）。

    > 複数条件やる場合、一括で回せると嬉しいです。

    経路（反射面の並びと入射角）は吸音に依らない。自動音線数などの追跡条件が
    同じなら、2 つ目以降は経路を使い回してエネルギーを掛け直す（F-9）。
    実測（研修室・受音点 5 点）で 1 条件目 10 分 → 2 条件目以降 数十秒。

    引数:
        conditions : 条件のリスト。`(条件表のパス, シート名)` の組か、
                     パスだけ（その中の条件シートに展開する）。
                     None ならプロジェクトフォルダの条件を全部
                     （`condition_table.discover`。**xlsx はシートごとに 1 条件**）

    結果は条件ごとに別のファイル名で並ぶ（頭が「対象室名_条件名」になる）。
    最後に**条件を横に並べた比較表**を作る（`summary.write_condition_summary`）。
    """
    import condition_table as ct
    import summary as sm

    if conditions is None:
        conditions = ct.discover(project.folder, verbose=verbose)
    if not conditions:
        if verbose:
            print(f"[run] 条件表が見つかりません。1 条件として回します")
        return {"conditions": [], "results": [run(project, verbose=verbose,
                                                  make_figures=make_figures,
                                                  progress=progress, reuse_paths=reuse_paths)]}

    results, done, ray_conditions = [], [], []
    expanded = []
    for item in conditions:
        if isinstance(item, str):
            path = project.path(item)
            sheets = ct.sheets(path)
            if not sheets:
                raise ValueError(f"条件表に計算できるシートがありません: {path}")
            expanded.extend((path, sheet) for sheet in sheets)
        else:
            expanded.append(item)
    for i, (file_name, sheet) in enumerate(expanded):
        sub = pj.Project(project.folder,
                         **{k: getattr(project, k) for k in pj.DEFAULTS})
        sub.condition_csv = file_name
        sub.condition_sheet = sheet or ""
        if verbose:
            print("")
            print("=" * 70)
            print(f"[run] 条件 {i + 1}/{len(expanded)}: "
                  f"{ct.label_of(file_name, sheet)} → 結果の頭 "
                  f"{sub.file_prefix!r}")
            print("=" * 70)
        stage = _prefixed(progress, f"条件{i + 1}/{len(expanded)} ")
        # ★★**条件ごとの複製から `project.json` を書かせない**
        #   （2026-09-06 不具合報告 WIN240377 の ③）。
        #   `sub` は `folder` が同じなので、`run()` の中の `save()` が
        #   **その条件の設定で project.json を上書きし、最後の条件が残っていた**。
        #   次に単発で回すと、選んでいたつもりの条件と違うものが使われる。
        #   設定はループのあとに**利用者が選んでいた条件のまま**1 回だけ書く
        results.append(run(sub, verbose=verbose, make_figures=make_figures,
                           progress=stage, save_settings=False, reuse_paths=reuse_paths))
        done.append((file_name, sheet))
        if project.calc_method != "image":
            # run() が確定した条件シートを使い、比較時に既定シートを引き直さない。
            ray_conditions.append((sub, results[-1]["shelves"]))

    # 設定を 1 回だけ残す。★条件は**呼ばれたときのまま**（一括で回した最後の条件に
    #   すり替えない）。
    # ★★**音源は書き戻さない**（2026-09-20。不具合報告 ⑲）。書き戻すと次の実行で
    #   `_sources()` がそれを DXF より優先し、CAD で音源を動かしても効かなくなる
    project.save()

    # 条件を横に並べた比較表。**全条件が終わってから**でないと作れない。
    # ★★**音源ごとの棚も回す**（2026-09-20）。音源が 2 点以上あると結果は
    #   `結果/srcM/recN/` に入るのに、ここは棚を選んでいなかったので
    #   `結果/` 直下のまとめ表を探して「結果がまだありません」で終わっていた
    #   （不具合報告 ⑪ ⑫ と同型の、最後に残っていた 1 か所）。
    #   合成の棚（`合成_平均` など）も同じように比較したいので一緒に回す
    import source_mix as sx

    models = {tuple(condition): result["reflection_model"] for condition, result in zip(done, results)}
    shelves = {}
    for condition, result in zip(done, results):
        for tag in result["shelves"]:
            shelves.setdefault(tag, []).append(condition)
    ray_comparisons = {}
    if ray_conditions:
        for tag in shelves:
            base = sx.tagged(project, tag=tag) if tag else project
            try:
                ray_comparisons[tag] = sm.write_ray_condition_summary(base, ray_conditions, verbose=verbose)
            except (ValueError, OSError) as error:
                ray_comparisons[tag] = None
                print(f"[run] 音線法の条件比較表を作れませんでした（{tag or '単一音源'}）: {error}")
        if project.calc_method == "ray":
            comparison = next((path for path in ray_comparisons.values() if path), None)
            return {"conditions": done, "results": results, "comparison": comparison,
                    "comparisons": ray_comparisons, "ray_comparisons": ray_comparisons}
    comparisons = {}
    for tag in shelves:
        base = sx.tagged(project, tag=tag) if tag else project
        try:
            comparisons[tag] = sm.write_condition_summary(base, shelves[tag], verbose=verbose,
                                                          models=models)
        except Exception as error:
            comparisons[tag] = None
            print(f"[run] 条件の比較表を作れませんでした"
                  f"{f'（{tag}）' if tag else ''}: "
                  f"{type(error).__name__}: {error}")

    # 比較表ができたので、条件ごとの Excel を作り直して比較シートを入れる
    # （条件ごとの Excel は計算の途中で書いているので、まだ比較表が無かった）
    made = 0
    try:
        import workbook as wb
        for tag in shelves:
            if comparisons.get(tag) is None:
                continue
            for file_name, sheet in shelves[tag]:
                # ★**棚を引き継ぐ**（`pj.DEFAULTS` に `source_tag` は入らないので、
                #   素直に組み直すと棚が落ちて `結果/` 直下を見てしまう）
                sub = sx.tagged(project, tag=tag)
                sub.condition_csv = file_name
                sub.condition_sheet = sheet or ""
                wb.write(sub, verbose=False)
                made += 1
        if verbose and made:
            print(f"[run] 条件ごとの Excel に比較シートを入れました（{made} 件"
                  f"{f' / 棚 {len(shelves)} 個' if list(shelves) != [None] else ''}）")
    except Exception as error:
        print(f"[run] 結果一式（Excel）を作れませんでした: "
              f"{type(error).__name__}: {error}")
    # ★戻り値は従来どおり**1 つ**（棚を選んでいないときのもの）にしておく。
    #   呼び出し側（画面・テスト）がパスを 1 つ期待しているため
    comparison = comparisons.get(None) or next(
        (v for v in comparisons.values() if v), None)
    outcome = {"conditions": done, "results": results, "comparison": comparison,
               "comparisons": comparisons}
    if ray_conditions:
        outcome["ray_comparisons"] = ray_comparisons
    return outcome


def log_path(project):
    """計算中のログを残すテキストのパス（`結果/<室>_計算ログ.txt`）。

    画面のログは閉じると消えてしまうので、あとから追えるように残す
    （2026-08-21 ユーザー要望）。条件ごとに分けたいので条件名も付く。
    """
    return os.path.join(project.path(pj.RESULT_DIR),
                        project.prefixed("計算ログ.txt"))


def machine_info():
    """計算に使った PC の情報（2026-08-21 ユーザー要望）。

    ★**標準ライブラリだけで取れるもの**にしてある（依存を増やさないため）。
    メモリと CPU 名は Windows なら `wmic` / 環境変数から拾えるので試し、
    取れなければその項目だけ空にする。
    """
    import platform

    info = {
        "PC 名": platform.node(),
        "OS": f"{platform.system()} {platform.release()}（{platform.version()}）",
        "CPU": platform.processor() or os.environ.get("PROCESSOR_IDENTIFIER", ""),
        "論理コア数": os.cpu_count(),
        "Python": platform.python_version(),
    }
    try:
        import numpy as np
        info["numpy"] = np.__version__
    except Exception:
        pass
    # 物理メモリ。Windows は GlobalMemoryStatusEx、それ以外は os.sysconf
    try:
        if os.name == "nt":
            import ctypes

            class Status(ctypes.Structure):
                _fields_ = [("dwLength", ctypes.c_ulong),
                            ("dwMemoryLoad", ctypes.c_ulong),
                            ("ullTotalPhys", ctypes.c_ulonglong),
                            ("ullAvailPhys", ctypes.c_ulonglong),
                            ("ullTotalPageFile", ctypes.c_ulonglong),
                            ("ullAvailPageFile", ctypes.c_ulonglong),
                            ("ullTotalVirtual", ctypes.c_ulonglong),
                            ("ullAvailVirtual", ctypes.c_ulonglong),
                            ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]

            status = Status()
            status.dwLength = ctypes.sizeof(Status)
            ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(status))
            info["メモリ [GB]"] = round(status.ullTotalPhys / 1024 ** 3, 1)
        else:
            info["メモリ [GB]"] = round(
                os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
                / 1024 ** 3, 1)
    except Exception:
        pass
    return info


def write_run_info(project, elapsed=None, conditions=None, verbose=True, reflection_model=None,
                   condition_models=(), timing_rows=()):
    """**使った PC と計算にかかった時間**を残す（`結果/<室>_計算情報.csv`）。

    結果一式（Excel）の「概要」シートにそのまま並ぶ（2026-08-21 ユーザー要望）。
    「同じ条件で誰の PC で何分かかったか」を後から見られるようにするためのもの。
    """
    import csv
    import time

    rows = [("項目", "値"), ("計算日時", time.strftime("%Y-%m-%d %H:%M:%S"))]
    if condition_models:
        rows.extend((f"{label} の吸音率の与え方", model) for label, model in condition_models)
    else:
        rows.append((ct.MODEL_HEADER, reflection_model or ct.reflection_model(project)))
    if elapsed is not None:
        rows.append(("計算にかかった時間 [s]", round(float(elapsed), 1)))
        rows.append(("計算にかかった時間", _clock(elapsed)))
    if conditions:
        rows.append(("回した条件の数", conditions))
    # ★音線数の決め方と見込み（期待値・見落とし・精度の注意）も残す（2026-10-21）
    try:
        if not project.direct_only:
            plan = getattr(project, "_ray_plan", None)
            if plan is None:
                model = _model_for(project) if project.dxf_path and os.path.isfile(project.dxf_path) else None
                plan, _ = _ray_plan_for(project, model, has_opening=opening_flux.read(project) is not None)
            rows += plan.rows()
    except Exception as error:      # 見込みが出せなくても本数だけは残す
        print(f"[run] 音線数の見込みを出せませんでした: {type(error).__name__}: {error}")
        rows.append(("音線数", project.rays))
    rows.append(("計算方法", pj.CALC_METHODS[project.calc_method]))
    nref_auto = getattr(project, "nref_mode", "manual") == "auto"
    rows += [("最大反射回数", 0 if project.direct_only else project.nref),
             ("最大反射回数の決め方",
              f"自動（試し追跡の最大 × 余裕 {getattr(project, 'nref_margin', 1.25):g}）"
              if nref_auto and not project.direct_only else
              ("直接音のみ" if project.direct_only else "指定")),
             ("受音球の半径 [m]", project.radius),
             ("応答の長さ [s]", project.max_time),
             ("周波数バンド", project.band_number)]
    rows += list(timing_rows)
    rows += list(machine_info().items())

    path = os.path.join(project.path(pj.RESULT_DIR),
                        f"{project.room_label}_一括計算情報.csv" if condition_models
                        else project.prefixed(RUN_INFO_FILE))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        csv.writer(f).writerows(rows)
    if verbose:
        print(f"[run] 計算情報（PC と所要時間）: {path}")
    return path


def _clock(seconds):
    seconds = int(max(0.0, float(seconds)))
    hours, rest = divmod(seconds, 3600)
    minutes, second = divmod(rest, 60)
    return (f"{hours}:{minutes:02d}:{second:02d}" if hours
            else f"{minutes}:{second:02d}")


def _closed_expected(project):
    """★**閉じた室を想定しているか**（2026-08-28 ユーザー要望）。

    > そもそも閉じてる必要のないモデルもあるので、閉じたモデルを想定する場合に限ります。

    `自動` は None（決めつけず、どちらの可能性も伝える）。
    """
    value = str(getattr(project, "closed_model", pj.CLOSED_AUTO) or "").strip()
    if value == pj.CLOSED_YES:
        return True
    if value == pj.CLOSED_NO:
        return False
    return None


def _receiver_groups(project, receivers):
    """受音点のレイヤ名（測線）。取れなければ空。"""
    try:
        points, names = _receivers(project, groups=True)
    except Exception:
        return []
    if len(points) != len(receivers):
        return []
    return names


def _write_points(project, receivers=None, model=None, verbose=True, sources=None):
    """**測定点の一覧（CSV）と配置図（平面＋立面 2 方向）**を書く。

    ★どれがどの点でどちらを向いているか、あとから分かるように
    （2026-08-23 ユーザー要望）。**受音点に依らない**ので `結果/` `図/` 直下、
    吸音材にも依らないので条件名は付けない（`ROOM_SCOPED_RESULTS`）。
    名前は `結果/recN/` に合わせて `rec1`… とする（表とフォルダが対応する）。
    """
    try:
        if receivers is None:
            receivers = _receivers(project)
        # ★音源は**全部**並べる（2026-09-15。不具合報告 ⑨）。
        #   呼び出し側が音源ごとに回しているときは、その一覧をそのまま渡してもらう
        if sources is None:
            sources = _sources(project, model)
        sources = [np.asarray(p, dtype=float) for p in sources]
        azimuths = [project.head_azimuth_for(k) for k in range(len(receivers))]

        shared = _sub_project(project, None) if False else project
        path = pj.Project(project.folder, **project.values()).result_path("points") \
            if False else None
        # `receiver_index` を外した状態で書く（`結果/` 直下・条件名なし）
        keep = project.receiver_index
        project.receiver_index = None
        try:
            written = [pj.write_points_csv(project.result_path("points"),
                                           sources, receivers, azimuths,
                                           groups=_receiver_groups(project,
                                                                   receivers))]
            if verbose:
                print(f"[run] 測定点の一覧: {written[0]}")
            try:
                import plots as pl
                figure = project.figure_path("points.png", shared=True)
                pl.measurement_points(model, figure, sources=sources,
                                      receivers=receivers, azimuths=azimuths)
                written.append(figure)
                if verbose:
                    print(f"[run] 測定点の配置図（平面＋立面 2 方向）: {figure}")
            except Exception as error:      # 図が作れなくても表は残す
                print(f"[run] 測定点の配置図を作れませんでした: "
                      f"{type(error).__name__}: {error}")
            return written
        finally:
            project.receiver_index = keep
    except Exception as error:              # 本体の結果は残す
        print(f"[run] 測定点の一覧を作れませんでした: "
              f"{type(error).__name__}: {error}")
        return []


def _write_summaries(project, verbose=True):
    """受音点をまたいだまとめ表を作る（`結果/まとめ_*.csv`）。

    全測定点を 1 つのファイルで見たいという要望（2026-08-21）。
    残響時間には理論値（統計残響式）も同じ表に入れる。
    まとめだけ作り直したいときは `python summary.py <プロジェクト>`。
    """
    if project.calc_method == "ray":
        return
    try:
        import summary as sm
        sm.write_all(project, verbose=verbose)
    except Exception as error:      # まとめが作れなくても本体の結果は残す
        print(f"[run] まとめ表を作れませんでした: {type(error).__name__}: {error}")
    if getattr(project, "_workbooks", None) is not None:
        project._workbooks.append(project)
        return
    # 体裁を整える用の Excel（CSV とは役割を分ける。`workbook.py` 冒頭参照）
    try:
        import workbook as wb
        wb.write(project, verbose=verbose)
    except Exception as error:      # Excel が作れなくても CSV は残る
        print(f"[run] 結果一式（Excel）を作れませんでした: "
              f"{type(error).__name__}: {error}")


def _trace_once(project, receivers, verbose=True, progress=None):
    """**全受音点ぶんの音線追跡を 1 回で**行い、受音点ごとの反射面 ID 履歴を返す。

    追跡そのものは受音点に依らない（受音しても音線は打ち切られない）。
    受音球だけ受音点の数だけ置いて判定すればよいので、ここで 1 回に畳む。
    可視化用の軌跡は 1 本ぶんしか作らないため、**「どれかの受音点に届いた」**が
    受音の印になる（受音点ごとの色分けが要るようになったら作り直す）。

    読み込みに失敗するなど何かあれば None を返し、呼び出し側は
    従来どおり受音点ごとに追跡する（安全側）。
    """
    import loop_reflectionmesh as lr
    import read_dxffile as rd
    import sound_ray as sr
    from ray_recorder import RayRecorder
    import absorption as ab

    try:
        # ★使い回すモデルから取る（高速化の提案 ①。中身は `_model_for` と同じ）
        model = _model_for(project, verbose=False)
        source = (project.source if project.source is not None
                  else (model.source_points[0] if model.source_points else None))
        if source is None:
            return None
        timing = getattr(project, "_timing", None) or StageTimes()
        rays = timing.call("音線生成", sr.soundray_generator, project.rays)
        # ★面の上に置いた音源なら半球に折り返し、音源も面の上へ置き直す
        placement = placement_for(project, model, source, verbose=verbose)
        if placement.on_surface:
            import source_placement as spl
            rays = spl.hemisphere(rays, placement.normal)
            source = placement.point
        if project.calc_method != "image":
            project._ray_context["directions"] = rays
        emitter = getattr(project, "_emitter", None)
        frequencies = ab.frequency_bands(project.band_number, project.band_width, project.band_start)
        recorder = RayRecorder(total_rays=project.rays,
                               emission_weight=emitter.ray_weight(frequencies) if emitter else None,
                               model=ct.reflection_model(project),
                               max_rays=project.raylog_max_rays,
                               sound_velocity=Atmosphere(
                                   temperature=project.temperature,
                                   humidity=project.humidity,
                                   pressure=project.pressure).sound_velocity,
                               band_number=project.band_number)
        if verbose:
            print("[run] 音線追跡（全受音点ぶんを 1 回で）")
        velocity = Atmosphere(temperature=project.temperature,
                              humidity=project.humidity,
                              pressure=project.pressure).sound_velocity
        # ★伝搬距離が「音速 × 応答の長さ」を超えた音線は追跡をやめる（2026-10-21。
        #   修正版の改善 3）。`procedure.process(limit_length=True)` と揃える
        trace_stats = {}
        trace = lr.loop
        trace_options = {}
        backend = _shared_trace_backend(project)
        if backend == "C++":
            from cpp_trace import RAY_CHUNK, loop as trace
        elif backend == "Numba":
            from numba_trace import RAY_CHUNK, loop as trace
            if getattr(project, "_ray_scatter", None) is not None:
                trace_options["scattering"] = project._ray_scatter
        if backend != "Python":
            timing.trace_backend = backend
            timing.trace_threads = min(timing.workers, (len(rays) + RAY_CHUNK - 1) // RAY_CHUNK)
        histories = timing.call("追跡", trace, np.asarray(source, dtype=float),
                            np.asarray(receivers, dtype=float), rays,
                            project.nref, _tracing_mesh(project, model), project.radius,
                            recorder=recorder, two_sided=project.two_sided,
                            progress=(lambda f: progress("音線追跡（共有）", f))
                            if progress else None,
                            max_length=velocity * project.max_time, stats=trace_stats,
                            workers=timing.workers, pool=timing.pool,
                            receive_hits=(project.calc_method != "image" or
                                          getattr(project, "_keep_ray_hits", False)),
                            arrival_directions=project.calc_method != "image",
                            **trace_options)
        lr.report_stats(trace_stats, project.nref)
        print("音線軌跡:", recorder.summary())
        # ★軌跡の保存は**呼び出し側が `_run_one` のあとで**行う。
        #   `_run_one` の頭で `clear_results()` が走るので、先に置くと消される
        return histories, recorder
    except parallel.ParallelError:
        raise
    except Exception as error:      # 何かあっても従来どおり受音点ごとに追跡できる
        if project.calc_method != "image" or _cpp_shared_trace(project):
            raise
        print(f"[run] 音線追跡の共有に失敗したので受音点ごとに追跡します: "
              f"{type(error).__name__}: {error}")
        return None, None


def placement_for(project, model, source, verbose=True):
    """音源の置かれ方（面の上か）を調べる。→ `source_placement.Placement`

    ★2026-08-24 ユーザー要望。設定は `project.json` の
    `source_on_surface` / `source_surface_tolerance` / `source_direction`。
    """
    if getattr(project, "_placement", None) is not None:
        return project._placement
    import source_placement as spl

    place = spl.detect(np.asarray(source, dtype=float), _tracing_mesh(project, model),
                       tolerance=getattr(project, "source_surface_tolerance",
                                         spl.DEFAULT_TOLERANCE),
                       direction=getattr(project, "source_direction", None),
                       enabled=bool(getattr(project, "source_on_surface", True)))
    if verbose:
        print(f"[run] 音源の置かれ方: {place.describe()}")
    return place


def _prefixed(progress, prefix):
    """受音点が複数あるとき、どの受音点の処理かを段階名に添える。"""
    if progress is None:
        return None
    return lambda stage, fraction=None: progress(prefix + stage, fraction)


def _receivers(project, groups=False):
    """計算する受音点の一覧。project.receiver の指定が最優先、無ければ DXF から。

    `groups=True` なら **(点, レイヤ名)** の 2 つを返す（受音点を方向別に
    レイヤ分けしたモデル用。2026-08-24）。
    ★**音源と重なる点は外す**（そこでは音圧が発散する）。半無響室のモデルは
      測線の起点（＝音源の位置）が受音点のレイヤに入っていた。
    """
    grid = getattr(project, "_grid", None)
    if grid is not None:
        return (list(grid), ["格子"] * len(grid)) if groups else list(grid)
    if project.receiver is not None:
        points = [np.asarray(project.receiver, dtype=float)]
        names = [""]
    else:
        # ★使い回すモデルから取る（高速化の提案 ①。`_sources` と同じ）
        probe = _model_for(project, verbose=False)
        points = [np.asarray(p, dtype=float) for p in probe.receiver_points]
        names = list(getattr(probe, "receiver_layer_names", []) or
                     ["" for _ in points])
        source = project.source
        if source is None and probe.source_points:
            source = probe.source_points[0]
        if source is not None:
            source = np.asarray(source, dtype=float)
            keep = [k for k, p in enumerate(points)
                    if float(np.linalg.norm(p - source)) > 1.0e-6]
            if len(keep) != len(points):
                print(f"[run] 音源と重なる受音点を "
                      f"{len(points) - len(keep)} 点はずしました"
                      f"（その位置では音圧が発散します）")
            points = [points[k] for k in keep]
            names = [names[k] for k in keep] if names else names
    return (points, names) if groups else points


def _sub_project(project, index):
    """受音点 `index` 番目（0 始まり）を扱う `Project` を返す。

    ★**フォルダは分けない。**`receiver_index` を立てるだけで、結果は
    `結果/recN/`・図は `図/recN/` に入る（`Project.result_dir` が振り分ける）。
    以前は 2 点目以降だけ `rec2/` という別フォルダを作っていたので、
    1 点目だけ `結果/` 直下という不揃いな置き方になっていた（2026-08-21 に直した）。

    顔の向きだけは受音点ごとに違うので、その点のぶんを取り出して入れ直す
    （`head_azimuth` は数値でもリストでもよい。`Project.head_azimuth_for` を参照）。
    """
    sub = pj.Project(project.folder,
                     **{k: getattr(project, k) for k in pj.DEFAULTS})
    sub._timing = getattr(project, "_timing", None)
    sub._grid = getattr(project, "_grid", None)
    sub._workbooks = getattr(project, "_workbooks", None)
    sub._receiver_counts = getattr(project, "_receiver_counts", None)
    sub._reflection_model = getattr(project, "_reflection_model", None)
    sub._ray_statistics = getattr(project, "_ray_statistics", None)
    sub._emitter = getattr(project, "_emitter", None)
    sub._openings = getattr(project, "_openings", None)
    sub._placement = getattr(project, "_placement", None)
    sub._ray_context = getattr(project, "_ray_context", None)
    sub._keep_ray_hits = getattr(project, "_keep_ray_hits", False)
    sub.head_azimuth = project.head_azimuth_for(index)
    sub.receiver_index = index + 1
    # ★音源の棚（`結果/srcM/`）は引き継ぐ（不具合報告 ⑨）。
    #   引き継がないと、音源ごとに回しているのに結果が 1 か所へ重なって書かれる
    sub.source_index = project.source_index
    sub.source_tag = project.source_tag
    # ★**名前は変えない。**`name` は結果ファイル名の頭に付く（対象室＋条件名）ので、
    #   受音点ごとに変えるとファイル名が受音点ごとに違ってしまう。
    #   何点目かは `receiver_index` が持っていて `Project.summary()` が表示する
    return sub


def _run_one(project, receiver, verbose=True, make_figures=True,
             head_azimuth=None, traced_history=None, traced_hits=None,
             reuse_paths=True, statistical_result=None, progress=None):
    project.ensure_dirs()
    # 前回の結果を消してから回す。条件を変えたときに古いファイルが残っていると、
    # 今回の条件の値だと思って読んでしまう。
    # ★経路を使い回すときは音線軌跡も作り直さないので消さない（`keep`）
    project.clear_results(verbose=verbose,
                          keep=("raylog",) if reuse_paths and not project.direct_only else ())
    dxf = project.dxf_path

    # 法線・吸音材の手動指定。面数が合わないときは project 側が警告して空を返す
    flip_faces = _flip_faces_for(project)
    face_materials = _face_materials_for(project)

    if verbose:
        print(f"[run] {project.summary()}")

    results = procedure.process(
        source_placement=getattr(project, "_placement", None),
        direct_only=project.direct_only, timing=getattr(project, "_timing", None),
        soundsource_point=project.source,
        receiver_point=receiver,
        dxf_filename=dxf,
        sphere_radius=project.radius,
        nref=project.nref,
        soundray_number=project.rays,
        absorption_csv=project.absorption_path,
        absorption_kind=project.absorption_kind,
        reflection_model=ct.reflection_model(project),
        material_library=_library_for(project),
        layer_assignment=_assignment_for(project),
        # ★★**条件表の安全率まで効かせた表をここで渡す**（2026-09-20。不具合報告 ⑱）。
        #   渡さないと `procedure` が material_library から組み立て直すので、
        #   **安全率が掛からないまま計算される**（危険側・警告なし）
        absorption_table=_absorption_table_for(project, verbose=verbose, calculation=True),
        # ★★**読み込み済みのモデルを渡す**（2026-09-20。高速化の提案 ①）。
        #   渡さないと受音点ごと・音源ごとに DXF を読み直す（実案件で 1 回 1.74 秒）
        model=_model_for(project, verbose=False),
        openings=getattr(project, "_openings", None),
        # ★吸音率の各段（カタログ値・安全率・丸め）を結果に残す（不具合報告 ㉑）
        absorption_stages=_absorption_stages_for(project),
        band_number=project.band_number,
        # ★帯域の幅（1/1 か 1/3）と下端（2026-08-26）
        band_width=getattr(project, "band_width", "1/1"),
        band_start=getattr(project, "band_start", None),
        unit=project.unit,
        orient_normals=project.orient_normals,
        two_sided=project.two_sided,
        volume=project.volume,
        # ★面の上に置いた音源（半無響室の床置きなど。2026-08-24）
        level_method=getattr(project, "level_method", "both"),
        source_on_surface=getattr(project, "source_on_surface", True),
        source_surface_tolerance=getattr(project, "source_surface_tolerance", 0.0),
        source_direction=getattr(project, "source_direction", None),
        # 閉じた室を想定しているか（作図チェックの言い方が変わる）
        closed_expected=_closed_expected(project),
        flip_faces=flip_faces,
        face_materials=face_materials,
        traced_history=traced_history,
        traced_hits=traced_hits,
        calc_method=project.calc_method,
        ray_context=getattr(project, "_ray_context", None),
        ray_paths_filename=project.existing_result_path("ray_paths")
        if getattr(project, "_keep_ray_hits", False) else None,
        ray_bin_ms=project.ray_echogram_bin_ms,
        ray_ir_method=project.ray_ir_method,
        ray_waveform=getattr(project, "_grid", None) is None,
        ray_ir_seed=(0, project.source_index or 1, project.receiver_index or 1),
        atmosphere=Atmosphere(temperature=project.temperature,
                              humidity=project.humidity,
                              pressure=project.pressure),
        raylog_filename=project.result_path("raylog") if project.receiver_index in (None, 1) else None,
        emitter=getattr(project, "_emitter", None),
        previous_raylog=project.existing_result_path("raylog"),
        raylog_max_rays=project.raylog_max_rays,
        pulse_filename=project.result_path("pulses"),
        impulse_filename=project.result_path("ir"),
        max_time=project.max_time,
        reverberation_filename=project.result_path("rt"),
        decay_filename=project.result_path("decay"),
        # ★RTany（減衰曲線をどこで読むか。2026-09-15 ユーザー指示）
        rt_any_start_db=getattr(project, "rt_any_start_db", None),
        rt_any_end_db=getattr(project, "rt_any_end_db", None),
        decay_fit=getattr(project, "decay_fit", None),
        room_filename=project.result_path("room"),
        clarity_filename=project.clarity_path(),
        level_filename=project.result_path("spl"),
        sti_filename=project.result_path("sti"),
        paths_filename=project.paths_cache(),
        reuse_paths=reuse_paths,
        # 統計残響式は受音点に依らない。2 点目以降は 1 点目の結果を使う
        statistical_result=statistical_result,
        statistical_estimate=getattr(project, "_ray_statistics", None),
        source_power_db=project.source_power_db,
        noise_level_db=project.noise_level_db,
        statistical=project.statistical,
        # ★合成のやり方（`fast` / `exact`）。波動解と突き合わせるときは exact
        impulse_method=getattr(project, "impulse_method", "fast"),
        progress=progress,
    )
    ray_result = results.get("ray_method")
    if ray_result is not None:
        import ray_method

        timing = getattr(project, "_timing", None) or StageTimes()
        timing.call("音線法出力", ray_method.write, project, ray_result, results["frequencies"])

    # 実際に使った条件を材料条件表に書き戻す（受音点ごとに繰り返さない）
    if project.receiver_index in (None, 1) and results.get("model") is not None:
        _update_condition_table(project, results["model"], verbose=verbose)

    if make_figures:
        if progress is not None:
            progress("図を書き出し中", None)
        written = (plots.save_all(project, results, verbose=verbose)
                   if project.calc_method != "ray" else [])
        if ray_result is not None:
            written += plots.save_all(project, {**ray_result, "frequencies": results["frequencies"]},
                                      verbose=verbose, prefix="音線法_")
        if verbose:
            print(f"[run] 図を {len(written)} 枚書き出しました → {project.figure_dir()}")

    # ★顔の向きは**結果に持たせる**（受音点ごとに違うため）
    results["head_azimuth"] = (project.head_azimuth_for(0)
                               if head_azimuth is None else float(head_azimuth))
    # ★★**`project.json` には何も書かない**（2026-09-20。不具合報告 ⑲ ⑳）。
    #   ここに来る `project` は**受音点ごとの子**（`_sub_project`）で、
    #   親と同じ `project.json` を指している。以前はここで
    #     ・使った音源を `project.source` に書き戻して保存していた → 次の実行で
    #       `_sources()` がそれを DXF より優先し、**CAD で音源を動かしても
    #       古い位置のまま回り続けた**（実案件で 100 万本・40 分が無駄になった）
    #     ・子の `head_azimuth`（その点の**数値**）で保存していた → 親の
    #       **リストが最後の 1 点の値に潰れた**
    #   設定は親の `run()` が頭で 1 回だけ保存している。使った位置は
    #   `結果/<室>_測定点.csv` に残るので、記録としてはそれで足りる
    return results


def redraw(project, verbose=True):
    """**計算し直さずに**、保存済みの結果から図を一式描き直す。

    受音点が複数あれば**全点ぶん**描き直す（`結果/recN/` を順に見る）。
    顔の向きを直したあと伝搬方向の図だけ作り直したいときの入口。

    音線追跡（重い）はやり直さない。プロジェクトフォルダに残っている
    `pulses.csv` と `ir.csv` を読み、そこから先だけを計算して `図/` を作り直す。
    研修室（パルス 3901 本）で数秒。

    使いどころ：
    - 図の描き方を直したあと、**過去のプロジェクトに新しい図を反映する**
    - 図だけ消してしまった／新しい図（`mode_buildup.png` など）を後から足す

    ★パルス列とインパルス応答は**そのまま使う**（再合成しない）ので、
      前回の計算結果と食い違うことはない。残響指標・明瞭度・統計残響式は
      本番と同じ関数で計算し直すため、CSV の読み方を別に書かずに済む。
    """
    # ★音源が複数あるときは**棚ごと**に描き直す（2026-09-15。不具合報告 ⑨）。
    #   `結果/src1/` `結果/src2/` …と合成の棚を順に見る。合成の「平均」には
    #   パルス列が無いので、描き直せない棚は知らせて飛ばす
    if project.receiver_index is None:
        mode = saved_info(project).get("計算モード")
        if mode:
            project = copy(project)
            project.direct_only = mode == "直接音のみ"
    if not project.source_folder and project.receiver_index is None:
        shelves = project.source_folders()
        if shelves:
            written = []
            for tag in shelves:
                shelf = pj.Project(project.folder,
                                   **{k: getattr(project, k) for k in pj.DEFAULTS})
                shelf.source_tag = tag
                if verbose:
                    print(f"[run] ── 描き直し: 結果/{tag}/")
                try:
                    written.extend(redraw(shelf, verbose=verbose))
                except (ValueError, FileNotFoundError) as error:
                    import source_mix as sx
                    if tag == sx.FOLDERS[sx.MIX_AVERAGE]:
                        # ★「平均」は**指標だけ**の棚（波形が無いので図は作れない）
                        print(f"[run] 結果/{tag}/ は指標だけの棚なので図は作りません"
                              f"（音源ごとの結果を平均したもの）")
                    else:
                        print(f"[run] 結果/{tag}/ は描き直せません: {error}")
            return written

    # 受音点が複数あるときは 1 点ずつ描き直す（`receiver_index` を立てて再帰）
    if project.receiver_index is None:
        import summary as sm
        folders = [name for name, _ in sm.receiver_folders(project)
                   if name.startswith("rec")]
        root = sm.results_root(project)     # 音源が複数なら `結果/srcM/`
        indexes = [int(name[3:]) for name in folders
                   if os.path.isdir(os.path.join(root, name))]
        if indexes:
            written = []
            for k in indexes:
                sub = _sub_project(project, k - 1)
                written.extend(redraw(sub, verbose=verbose))
            _write_summaries(project, verbose=verbose)
            return written

    import read_dxffile as rd
    import reverberation as rv
    import absorption as ab
    import loop_noredundancy as ln

    ray_figures = []
    if project.calc_method != "image":
        import energy_sum

        path = project.existing_result_path("ray_method_pulses")
        if os.path.isfile(path):
            arrivals = energy_sum.read_pulses(path)
            arrivals["received"] = arrivals["energy"]
            ray_figures = plots.save_all(project, {"arrivals": arrivals,
                                                   "frequencies": arrivals["frequencies"]},
                                         verbose=verbose, prefix="音線法_")
        elif project.calc_method == "ray":
            raise FileNotFoundError(f"{path} がありません。入射方向を保存するには音線法を再計算してください")
        if project.calc_method == "ray":
            return ray_figures

    saved = pj.load_results(project)
    if saved["pulses"] is None:
        raise FileNotFoundError(
            f"{project.result_path('pulses')} がありません。先に計算してください")

    atmosphere = Atmosphere(temperature=project.temperature,
                            humidity=project.humidity,
                            pressure=project.pressure)
    frequencies = ab.frequency_bands(project.band_number,
                                     getattr(project, "band_width", "1/1"),
                                     getattr(project, "band_start", None))

    # ---- パルス列を PulseList に戻す ----
    rows = np.atleast_1d(saved["pulses"])
    names = [n for n in rows.dtype.names if n.startswith("energy_")]
    pulses = ln.PulseList(len(names), atmosphere.sound_velocity)
    pulses.reflection_count = rows["reflection_count"].astype(int)
    pulses.time = rows["time_s"].astype(float)
    pulses.distance = rows["distance_m"].astype(float)
    pulses.direction = np.column_stack([rows["dir_x"], rows["dir_y"], rows["dir_z"]])
    pulses.energy = np.column_stack([rows[n] for n in names])
    if verbose:
        print(f"[redraw] {pulses.summary()}")

    # ---- モデル（外形寸法・容積・レイヤ別面積に要る）----
    # 吸音率の作り方は procedure.process() と同じ手順に揃える
    # （残響室法なら Paris の式で垂直入射へ、レイヤ対応は assignment で差し替え）
    absorption_table = _absorption_table_for(project)
    model = rd.read_model(project.dxf_path, band_number=project.band_number,
                          absorption_table=absorption_table, unit=project.unit,
                          orient_normals=project.orient_normals,
                          flip_faces=_flip_faces_for(project),
                          face_materials=_face_materials_for(project), verbose=False)
    if not len(model.mesh):
        # ★面 0 枚のまま進むと分かりにくい例外になる（2026-08-21）
        raise ValueError(
            f"{os.path.basename(project.dxf_path or '')} から面が 1 枚も"
            f"読めませんでした（REGION と 3DSOLID は読めません）。"
            f"モデルの指定を確かめてください")

    results = {"model": model, "pulses": pulses, "frequencies": frequencies,
               "atmosphere": atmosphere, "impulse": None,
               "reverberation": None, "clarity": None, "statistical": None,
               "level": None, "sti": None}

    # ---- 音圧レベルと STI（パルス列から出るので描き直しでも作れる）----
    if len(pulses):
        import sound_level as sl
        source = (np.asarray(project.source, dtype=float)
                  if project.source is not None else None)
        receiver = (np.asarray(project.receiver, dtype=float)
                    if project.receiver is not None else None)
        distance = (float(np.linalg.norm(receiver - source))
                    if source is not None and receiver is not None else None)
        results["level"] = sl.band_levels(
            pulses.time, pulses.energy, pulses.distance, atmosphere, frequencies,
            source_power_db=project.source_power_db, source_distance=distance,
            verbose=False)
        results["sti"] = sl.speech_transmission_index(
            pulses.time, pulses.energy, pulses.distance, atmosphere, frequencies,
            source_power_db=project.source_power_db,
            noise_level_db=project.noise_level_db, verbose=False)
        # ★**すでにある CSV は書き換えない**（描き直しは図だけのはずなので）。
        #   ただし**無いものは作る**。あとから足した指標（音圧レベル・STI）を
        #   過去に計算したプロジェクトへ反映するには、これが唯一の道になる
        for key, write in (("spl", sl.write_levels), ("sti", sl.write_sti)):
            target = project.result_path(key)
            if not os.path.exists(project.existing_result_path(key)):
                write(target, results["level" if key == "spl" else "sti"])
                if verbose:
                    print(f"[redraw] 無かったので作りました: {target}")

    direct_only = project.direct_only or (project.nref_mode == "manual" and project.nref == 0)
    # ---- インパルス応答から先を計算し直す ----
    impulse = saved["ir"]
    if impulse is not None:
        rows = np.atleast_1d(impulse)
        results["impulse"] = (rows["time_s"].astype(float), rows["ir"].astype(float))
        if not direct_only:
            results["reverberation"] = rv.reverberation_time(
                results["impulse"][0], results["impulse"][1], frequencies=frequencies,
                # ★描き直しでも読み方を合わせる（図と CSV が食い違わないように）
                measures=rv.measures_with_any(
                    getattr(project, "rt_any_start_db", None),
                    getattr(project, "rt_any_end_db", None)),
                fit=getattr(project, "decay_fit", None) or rv.DEFAULT_DECAY_FIT)
            results["clarity"] = rv.clarity_measures(
                results["impulse"][0], results["impulse"][1], frequencies=frequencies)

    # ---- 統計残響式（材料別の面積・吸音率の図に要る）----
    if project.statistical and not direct_only:
        volume = project.volume
        if volume is not None:
            results["statistical"] = rv.statistical_reverberation(
                model.mesh, volume, frequencies=frequencies, atmosphere=atmosphere,
                convert_to_random=ct.reflection_model(project) == "impedance")
        else:
            results["statistical"] = rv.statistical_reverberation_from_model(
                model, frequencies=frequencies, atmosphere=atmosphere,
                convert_to_random=ct.reflection_model(project) == "impedance")

    written = plots.save_all(project, results, verbose=verbose) + ray_figures
    if verbose:
        print(f"[redraw] 図を {len(written)} 枚書き出しました "
              f"→ {project.figure_dir()}")
    return written


def _assignment_for(project):
    """レイヤ → 材料番号の対応。**条件表が最優先**（依頼 2026-08-21）。

    CAD のレイヤ名を書き換えずに材料を差し替えられるようにするための仕組み。
    表が無ければ従来どおり `project.assignment`（project.json）を使う。
    受音点ごとの子フォルダには置かないので、法線と同じ探し方をする。
    """
    import condition_table as ct
    owner = _owner_of(project, lambda p: ct.exists(p) or None) or project
    return ct.assignment_for(owner, verbose=False)


def _library_for(project, verbose=False):
    """材料の一覧。**条件表の「吸音率」シートが最優先**（依頼 2026-08-21）。

    PJ 固有の吸音データを条件表 1 ファイルに閉じ込められるようにするため。
    シートが無ければ従来どおり吸音率 CSV（`absorption_csv`）を読む。
    """
    import absorption as ab
    import condition_table as ct

    library = ct.library_from_book(ct.path(project), kind=project.absorption_kind,
                                  verbose=verbose)
    if library is not None:
        return library
    if project.absorption_path:
        # ★xlsx（「吸音率」シート）も CSV も選べる（2026-08-21 ユーザー要望）
        return ab.MaterialLibrary.from_file(project.absorption_path,
                                            kind=project.absorption_kind,
                                            verbose=verbose)
    return None


def _absorption_table_for(project, verbose=False, *, calculation=False):
    """`read_dxffile.read_model(absorption_table=...)` に渡す辞書。無ければ None。

    ★条件表の**安全率**（例 0.8 掛け）もここで効かせる。
    各方式の計算用吸音率に安全率を掛ける（`condition_table.absorption_table`）。

    ★★**この表を本計算にも渡すこと**（`procedure.process(absorption_table=…)`）。
    2026-09-20 より前は `procedure` が material_library から組み立て直していたので、
    ここで掛けた安全率が計算に届いていなかった（不具合報告 ⑱）。
    """
    import condition_table as ct

    library = _library_for(project, verbose=verbose)
    if library is None:
        # ★安全率が書いてあるのに材料一覧が無いなら**黙って捨てない**。
        #   吸音率を見過ぎる（危険側）方向に外れるので必ず知らせる
        factors = ct.factors_for(project, verbose=False)
        if factors:
            print(f"[run] ★安全率が {len(factors)} レイヤに書かれていますが、"
                  f"材料一覧（条件表の「吸音率」シート／吸音率表）が読めないので"
                  f"**効きません**。材料一覧を用意してください")
        return None
    import absorption as ab
    frequencies = ab.frequency_bands(project.band_number, project.band_width, project.band_start)
    timing = getattr(project, "_timing", None)
    warn_unknown = not getattr(timing, "material_band_notice", False)
    table = ct.absorption_table(library, _assignment_for(project),
                                factors=ct.factors_for(project, verbose=verbose),
                                band_number=project.band_number, warn=verbose or calculation,
                                model=ct.reflection_model(project), frequencies=frequencies,
                                band_width=project.band_width, warn_unknown=warn_unknown)
    if (timing and (verbose or calculation) and ab.is_third_octave(project.band_width)
            and any(m.frequencies is None for m in library.materials.values())):
        timing.material_band_notice = True
    return table


def _absorption_stages_for(project):
    """吸音率の各段（カタログ値 → 方式に応じた吸音率 → 安全率）。作れなければ None（不具合報告 ㉑）。

    ★**書き出し専用**（計算には効かない）。失敗しても計算は止めない。
    """
    import absorption as ab
    import condition_table as ct

    try:
        library = _library_for(project, verbose=False)
        if library is None:
            return None
        model = _model_for(project, verbose=False)
        layers = sorted({face.material for face in model.mesh})
        return ct.absorption_stages(library, _assignment_for(project),
                                    factors=ct.factors_for(project, verbose=False),
                                    band_number=project.band_number,
                                    layers=layers, model=ct.reflection_model(project),
                                    band_width=project.band_width, frequencies=ab.frequency_bands(
                                        project.band_number, project.band_width, project.band_start))
    except Exception as error:
        print(f"[run] 吸音率の各段を作れませんでした（結果に載せません）: "
              f"{type(error).__name__}: {error}")
        return None


def _update_condition_table(project, model, verbose=True):
    """材料条件表を作る／更新する（面数・面積・吸音率の参考列を書き直す）。

    ★**利用者が書いた「材料名」は上書きしない**（`condition_table.update`）。
    計算のたびに更新するので、**そのとき実際に使った条件が表に残る**。
    """
    try:
        import condition_table as ct
        return ct.update(project, model, _library_for(project),
                         _assignment_for(project), verbose=verbose)
    except Exception as error:     # 表が作れなくても計算結果は残す
        print(f"[run] 材料条件表を更新できませんでした: "
              f"{type(error).__name__}: {error}")
        return None


def _flip_faces_for(project):
    """法線の手動指定を読む。面数の照合のために DXF を軽く 1 回読む。

    受音点ごとの子フォルダには normals.json を置かないので、
    **親フォルダのものを探しに行く**（法線はモデルの性質で、受音点には依らない）。
    """
    owner = _owner_of(project, lambda p: p.load_flipped_faces()[1])
    if owner is None:
        return None
    return owner.flipped_faces_for(_face_count(owner)) or None


def _face_materials_for(project):
    """面ごとの吸音材の割り当てを読む。`_flip_faces_for` と同じ探し方をする
    （どちらもモデルの性質で、受音点には依らない）。"""
    owner = _owner_of(project, lambda p: p.load_face_materials()[1])
    if owner is None:
        return None
    return owner.face_materials_for(_face_count(owner)) or None


def _owner_of(project, load):
    """その指定を持っているプロジェクトを返す。自分に無ければ親フォルダを見る。"""
    if load(project):
        return project
    parent = pj.Project.load(os.path.dirname(project.folder))
    return parent if load(parent) else None


_FACE_COUNT_CACHE = {}


def _face_count(project):
    """面数の照合用に DXF を軽く 1 回読む。

    ★**控えておく**（2026-09-20。高速化の提案 ①）。`normals.json` や
    `materials.json` があると、この照合のためだけに DXF を丸ごと読んでいた。
    ★`_model_for` の控えは使えない（`_geometry_key` がここを呼ぶので堂々巡りになる）
    ので、面数だけの小さな控えを別に持つ。
    """
    import read_dxffile as rd

    dxf = os.path.abspath(project.dxf_path or "")
    try:
        status = os.stat(dxf)
        stamp = (status.st_mtime_ns, status.st_size)
    except OSError:
        stamp = None
    key = (dxf, stamp, project.unit, project.band_number)
    if REUSE_MODEL and key in _FACE_COUNT_CACHE:
        return _FACE_COUNT_CACHE[key]
    started = perf_counter()
    probe = rd.read_model(project.dxf_path, unit=project.unit,
                          band_number=project.band_number, verbose=False)
    if getattr(project, "_timing", None):
        project._timing.record("DXF読込", started)
    _FACE_COUNT_CACHE[key] = len(probe.mesh)
    return _FACE_COUNT_CACHE[key]


def cli_progress():
    """CLI の計算ごとに、段階の切替と 5% 区間の変化を標準出力へ表示する。"""
    previous = None

    def report(stage, fraction=None):
        nonlocal previous
        # 開口点の通し番号だけが変わる通知も同じ段階として間引く。
        name = re.sub(r"開口点 \d+/\d+$", "開口点", stage)
        percent = None if fraction is None else int(fraction * 100)
        current = (name, None if percent is None else percent // 5)
        if current != previous:
            suffix = "" if percent is None else f" {percent}%"
            print(f"[進捗] {stage}{suffix}", flush=True)
            previous = current

    return report


def main():
    import argparse

    p = argparse.ArgumentParser(description="プロジェクトの条件で計算を回す")
    p.add_argument("folder", help="プロジェクトフォルダ（project.json があるところ）")
    p.add_argument("--no-figures", action="store_true", help="図を書き出さない")
    p.add_argument("--redraw", action="store_true",
                   help="計算し直さず、保存済みの結果から図だけ作り直す")
    p.add_argument("--conditions", nargs="*", default=None, metavar="CSV",
                   help="材料条件表を指定して**一括で回す**。"
                        "ファイル名を並べるか、値なしでフォルダ内の条件表を全部")
    p.add_argument("--no-reuse", action="store_true",
                   help="保存した経路を使わず、音線追跡からやり直す")
    p.add_argument("--cpu-mode", choices=tuple(parallel.CPU_LABELS),
                   help="使うコア数の決め方（既定: 全コアの半分）")
    p.add_argument("--cpu-count", type=int, help="使うコア数を整数で指定する")
    p.add_argument("--calc-method", choices=tuple(pj.CALC_METHODS),
                   help="計算方法（image: 虚像法、ray: 音線法、both: 両方）")
    p.add_argument("--rays-quality", choices=tuple(pj.RAYS_QUALITIES),
                   help="虚像法の自動音線数の基準（standard: 標準、fast: 速い、strict: 厳密）")
    a = p.parse_args()

    project = pj.Project.load(a.folder)
    if a.calc_method is not None:
        project.calc_method = a.calc_method
    if a.rays_quality is not None:
        project.rays_quality = a.rays_quality
    if a.cpu_count is not None:
        project.cpu_count = a.cpu_count
        project.cpu_mode = "manual"
    if a.cpu_mode is not None:
        project.cpu_mode = a.cpu_mode
    if not project.dxf:
        raise SystemExit(f"{a.folder} に project.json が無いか、DXF が設定されていません。"
                         f"先に app.py で条件を入力してください")
    if a.redraw:
        redraw(project)
        return
    if a.conditions is not None:
        run_conditions(project, a.conditions or None, reuse_paths=not a.no_reuse,
                       make_figures=not a.no_figures, progress=cli_progress())
        return
    run(project, make_figures=not a.no_figures, reuse_paths=not a.no_reuse,
        progress=cli_progress())


if __name__ == "__main__":
    main()
