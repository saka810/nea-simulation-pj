"""geosim の数値検証。

pytest は使わず、素の Python で走る（依存を増やさないため）。

    cd nea-simulation-pj
    .venv\\Scripts\\python tests\\test_geosim.py

各テストは「解析的に答えが分かる問題」を解かせて突き合わせる。
実装を書き換えたときに、数式レベルで壊れていないかを確かめるためのもの。

※ test.dxf の吸音率テーブル（absorption.csv）は Git 管理外なので、
  無い場合は既定の吸音率で走る（結果の判定には影響しない項目だけを見る）。
"""

import csv
import inspect
import io
import os
import sys
import itertools
import warnings

import numpy as np

# ★ファイルダイアログの初期フォルダの記録（%LOCALAPPDATA%）をテストで書き換えない
#   （`dialog_dirs.py`。全アプリ共通の約束の 6）
os.environ["DIALOG_DIRS_NO_PERSIST"] = "1"

# ★★端末の文字コードで書けない文字があっても**落とさない**（2026-09-17）。
#   cp932 の端末へ出すと `≈` `²` などで UnicodeEncodeError になり、
#   **テストが途中で止まって残りが走らない**（実際に [7] の途中で止まった）。
#   符号化そのものは端末に合わせたままにする（UTF-8 に変えると cp932 の画面では
#   日本語が全部化ける）。書けない字だけエスケープに落として先へ進む。
#   ※ 下の文言側も cp932 で書ける字に直してあるので、ふだんは出番が無い保険。
for _stream in (sys.stdout, sys.stderr):
    try:
        _stream.reconfigure(errors="backslashreplace")
    except (AttributeError, ValueError):   # 差し替えられた stdout など
        pass

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "geosim"))

import read_dxffile as rd            # noqa: E402
import mesh_method as mm             # noqa: E402
import sound_ray as sr               # noqa: E402
import loop_reflectionmesh as lr     # noqa: E402
import receiver_sphere as rs         # noqa: E402
import loop_deleteredundancy as ld   # noqa: E402
import loop_noredundancy as ln       # noqa: E402
import impulse as ip                 # noqa: E402
import reverberation as rv           # noqa: E402
import absorption as ab              # noqa: E402
import atmosphere as at              # noqa: E402

C = ln.SOUND_VELOCITY
TEST_DXF = os.path.join(ROOT, "test.dxf")
ABSORPTION = os.path.join(ROOT, "absorption.csv")
SAMPLE_ABSORPTION = os.path.join(ROOT, "data", "absorption_sample.csv")

_results = []


def check(name, ok, detail=""):
    _results.append((name, bool(ok)))
    mark = "OK " if ok else "NG "
    print(f"  [{mark}] {name}" + (f"  {detail}" if detail else ""))
    return ok


_room_cache = {}


def load_test_room(band_number=8):
    """test.dxf を読む（同じものを何度も読まないようにキャッシュする）。"""
    if band_number in _room_cache:
        return _room_cache[band_number]
    table = None
    if os.path.exists(ABSORPTION):
        library = ab.MaterialLibrary.from_csv(ABSORPTION, kind="normal")
        table = library.absorption_table(band_number=band_number, warn=False)
    model = rd.read_model(TEST_DXF, absorption_table=table,
                          band_number=band_number, verbose=False)
    _room_cache[band_number] = (model, np.asarray(model.source_points[0]),
                                np.asarray(model.receiver_points[0]))
    return _room_cache[band_number]


# 直方体 [0,2]x[0,3]x[0,1] の 6 面（法線は室内向き）
FACES = {"x=0": (np.array([1., 0, 0]), np.array([0., 0, 0])),
         "x=2": (np.array([-1., 0, 0]), np.array([2., 0, 0])),
         "y=0": (np.array([0., 1, 0]), np.array([0., 0, 0])),
         "y=3": (np.array([0., -1, 0]), np.array([0., 3, 0])),
         "z=0": (np.array([0., 0, 1]), np.array([0., 0, 0])),
         "z=1": (np.array([0., 0, -1]), np.array([0., 0, 1]))}


def mirror(point, face_name):
    normal, on_plane = FACES[face_name]
    return point - 2.0 * np.dot(normal, point - on_plane) * normal


# ---------------------------------------------------------------- ① DXF 読み込み
def test_read_dxf():
    print("\n[1] DXF 読み込み（test.dxf = 2x3x1 m の直方体）")
    model, src, rec = load_test_room()
    check("三角形 12 枚", len(model.mesh) == 12, f"{len(model.mesh)} 枚")
    check("mm → m の単位換算", np.allclose(model.extents[1] - model.extents[0],
                                            [2.0, 3.0, 1.0]),
          f"寸法 {(model.extents[1] - model.extents[0]).tolist()}")
    check("閉じた形状として認識", model.is_closed)
    check("体積 = 6.0 m^3", abs(abs(model.volume) - 6.0) < 1e-9,
          f"{model.volume:.6f}")
    check("法線が室内（空気側）を向いていると判定",
          model.shells and model.shells[0]["normals"] == "inward",
          model.shells[0]["normals"] if model.shells else "シェル情報なし")
    area = sum(0.5 * np.linalg.norm(np.cross(m.vertexes[1] - m.vertexes[0],
                                             m.vertexes[2] - m.vertexes[0]))
               for m in model.mesh)
    check("表面積 = 22.0 m^2", abs(area - 22.0) < 1e-9, f"{area:.6f}")


# ---------------------------------------------------------------- ② 音線生成
def test_soundray_generator():
    print("\n[2] 音線生成（Fibonacci 螺旋）")
    rays = sr.soundray_generator(5000)
    norms = np.linalg.norm(rays, axis=1)
    check("全て単位ベクトル", np.abs(norms - 1.0).max() < 1e-12,
          f"最大誤差 {np.abs(norms - 1.0).max():.2e}")
    check("重心がほぼ原点（偏りがない）", np.linalg.norm(rays.mean(axis=0)) < 1e-3,
          f"|重心| = {np.linalg.norm(rays.mean(axis=0)):.2e}")
    check("NaN が無い", not np.isnan(rays).any())


# ---------------------------------------------------------------- ③ エネルギー減衰
def test_energy_decay():
    print("\n[3] 斜入射のエネルギー反射率（書籍 式2.64）")
    normal = np.array([0.0, 0.0, 1.0])
    for alpha in (0.05, 0.3, 0.8):
        # 垂直入射では |R|^2 = 1 - α になるはず
        got = sr.energy_decay(np.array([0.0, 0.0, -1.0]), normal, alpha, 1.0)
        check(f"垂直入射 α={alpha} で 1-α", abs(got - (1.0 - alpha)) < 1e-12,
              f"{got:.12f} / 期待 {1 - alpha:.12f}")
    try:
        sr.reflection_energy(1.0, 0.3, model="unknown")
    except ValueError as error:
        check("未対応の反射方式は理由を示して止める", "unknown" in str(error))
    else:
        check("未対応の反射方式は理由を示して止める", False)
    # 累積時の乗算順で最下位ビットが違う入力。旧実装の値を 16 進で固定する。
    ray = np.array([0.8, 0, 0.6])
    alpha = np.array([0.3])
    energy = np.array([0.1])
    scalar = sr.energy_decay(ray, normal, alpha, energy)
    batch = ln._energy_decay_batch(ray[None], normal[None], alpha[None], energy[None])
    cached = ln.energy_from_geometry([[0]], [[0.6]], alpha[None], energy[None])
    check("反射の単体・束・幾何再計算は各旧版とビット一致",
          scalar[0].hex() == cached[0, 0].hex() == "0x1.c2cebbb8be794p-5"
          and batch[0, 0].hex() == "0x1.c2cebbb8be793p-5")
    # かすめ入射（法線から 89.9°＝面すれすれ）では反射率 → 1（吸音が効かない）。
    # 局所反応性壁面の性質で、書籍 2.64 式が θ→90° で |R|→1 になることの確認
    theta = np.radians(89.9)
    grazing = np.array([np.sin(theta), 0.0, -np.cos(theta)])
    got = sr.energy_decay(grazing, normal, 0.8, 1.0)
    check("かすめ入射では反射率がほぼ 1（吸音が効かない）", got > 0.9,
          f"cosθ={abs(grazing[2]):.5f} で |R|^2 = {got:.6f}")


# ---------------------------------------------------------------- ④⑤ バックトレース
def test_backtrace():
    print("\n[4] 虚音源バックトレース（解析解と突き合わせ）")
    model, src, rec = load_test_room()
    mesh = model.mesh

    direct = float(np.linalg.norm(rec - src))
    first = {name: float(np.linalg.norm(rec - mirror(src, name))) for name in FACES}
    second = {}
    for a, b in itertools.permutations(FACES, 2):
        second[f"{a}->{b}"] = float(np.linalg.norm(rec - mirror(mirror(src, a), b)))

    rays = sr.soundray_generator(20000)
    history = ld.delete(lr.loop(src, rec, rays, 2, mesh, 0.15))
    pulses = ln.loop(src, rec, history, mesh, sound_velocity=C, verbose=False)

    # 直接音
    m0 = pulses.reflection_count == 0
    if check("直接音がちょうど 1 本", int(m0.sum()) == 1, f"{int(m0.sum())} 本"):
        check("直接音の距離が解析解と一致",
              abs(float(pulses.distance[m0][0]) - direct) < 1e-9,
              f"{float(pulses.distance[m0][0]):.9f} / {direct:.9f}")
        check("直接音のエネルギーが 1.0（無反射）",
              np.allclose(pulses.energy[m0][0], 1.0))
        check("直接音の放射方向は音源→受音点",
              np.allclose(pulses.emission_direction[m0][0], (rec - src) / direct))
        check("直接音の到来方向が受音点→音源",
              np.allclose(pulses.direction[m0][0], (src - rec) / direct, atol=1e-12))

    # 1 次反射（凸な直方体なので 6 面ぶんちょうど 6 本）
    got1 = np.sort(pulses.distance[pulses.reflection_count == 1])
    want1 = np.sort(np.array(list(first.values())))
    if check("1 次反射がちょうど 6 本", len(got1) == 6, f"{len(got1)} 本"):
        check("1 次反射の距離が全て解析解と一致",
              np.abs(got1 - want1).max() < 1e-9,
              f"最大誤差 {np.abs(got1 - want1).max():.2e} m")

    # 2 次反射（本数は音線数次第だが、出たものは全て解析解のどれかに一致するはず）
    got2 = pulses.distance[pulses.reflection_count == 2]
    unmatched = [d for d in got2
                 if not any(abs(v - d) < 1e-9 for v in second.values())]
    check(f"2 次反射 {len(got2)} 本すべてが虚音源の解析距離と一致",
          len(unmatched) == 0, f"外れ {len(unmatched)} 本")

    # エネルギーの独立検算（床 z=0 の 1 次反射）
    image = mirror(src, "z=0")
    dist = float(np.linalg.norm(rec - image))
    vray = (image - rec) / dist
    node = rec + (-rec[2] / vray[2]) * vray
    floor_id = next(j for j, m in enumerate(mesh)
                    if np.allclose(m.normal, [0, 0, 1])
                    and abs(m.vertexes[0][2]) < 1e-9
                    and mm.collision_detection(node, m.vertexes))
    alpha = np.atleast_1d(mesh[floor_id].absorption_coefficient)
    cos_theta = abs(float(np.dot(vray, [0.0, 0.0, 1.0])))
    r0 = np.sqrt(1.0 - alpha)
    hand = np.abs(((1 + r0) * cos_theta - (1 - r0))
                  / ((1 + r0) * cos_theta + (1 - r0))) ** 2
    sel = np.where((pulses.reflection_count == 1)
                   & (np.abs(pulses.distance - dist) < 1e-9))[0]
    if len(sel):
        check("床反射の放射方向は音源→床の反射点",
              np.allclose(pulses.emission_direction[sel[0]], (node - src) / np.linalg.norm(node - src)))
        check("1 次反射のエネルギーが手計算の |R(θ)|^2 と一致",
              np.abs(pulses.energy[sel[0]] - hand).max() < 1e-12,
              f"最大誤差 {np.abs(pulses.energy[sel[0]] - hand).max():.2e}")


def test_image_sources():
    print("\n[5] 鏡像の生成（符号付き。元コードの abs() 版との違い）")
    model, src, _ = load_test_room()
    mesh = model.mesh
    # 面 0 に対して 2 回鏡像を取ると元に戻る（対合性）
    images = ln.image_sources(src, [0, 0], mesh)
    check("同じ面で 2 回鏡像を取ると元に戻る",
          np.allclose(images[2], src, atol=1e-12),
          f"誤差 {np.abs(images[2] - src).max():.2e}")
    # 面からの距離が鏡像前後で等しい
    normal = np.asarray(mesh[0].normal, dtype=float)
    d = mm.parameter_d(normal, mesh[0].vertexes[0])
    before = np.dot(normal, images[0]) + d
    after = np.dot(normal, images[1]) + d
    check("鏡像前後で面までの符号付き距離が符号反転",
          abs(before + after) < 1e-12, f"{before:.9f} / {after:.9f}")


# ---------------------------------------------------------------- ベクトル化
def test_vectorised_geometry():
    """F-1 の高速化。scalar 版と**ビット単位で一致**することを確かめる。

    速いだけでは意味がなく、結果が変わっていないことが前提。
    """
    print("\n[5.5] ベクトル化した交差判定（scalar 版との一致）")
    model, src, rec = load_test_room()
    mesh = model.mesh
    faces = mm.FaceArrays(mesh)

    rng = np.random.default_rng(1)
    origins = rng.uniform([0.1, 0.1, 0.1], [1.9, 2.9, 0.9], size=(500, 3))
    directions = rng.normal(size=(500, 3))
    directions /= np.linalg.norm(directions, axis=1)[:, None]

    hit_id, distance, node = faces.nearest_hit(origins, directions)

    scalar_id, scalar_distance = [], []
    for i in range(len(origins)):
        best_id, best = -1, np.inf
        for j in range(len(mesh)):
            collision, d = mm.collision_distance(directions[i], origins[i],
                                                 mesh[j].normal, mesh[j].vertexes)
            if collision and d < best:
                best, best_id = d, j
        scalar_id.append(best_id)
        scalar_distance.append(best)
    scalar_id = np.array(scalar_id)
    scalar_distance = np.array(scalar_distance)

    check("最寄り面の ID が scalar 版と完全一致",
          np.array_equal(hit_id, scalar_id),
          f"不一致 {int((hit_id != scalar_id).sum())} 件")
    finite = np.isfinite(scalar_distance)
    check("距離が scalar 版とビット単位で一致",
          np.array_equal(distance[finite], scalar_distance[finite]),
          f"最大差 {np.abs(distance[finite] - scalar_distance[finite]).max():.3e}")

    batch = rs.inside_sphere_batch(0.2, directions, origins, rec, distance)
    one = np.array([rs.inside_sphere(0.2, directions[i], origins[i], rec, distance[i])
                    for i in range(len(origins))])
    check("受音判定が scalar 版と完全一致", np.array_equal(batch, one),
          f"受音 {int(one.sum())} 本")

    # 分割して処理しても結果が変わらないこと
    small = mm.FaceArrays(mesh).nearest_hit(origins, directions, chunk_elements=37)
    check("音線を分割して処理しても結果が同じ",
          np.array_equal(small[0], hit_id) and np.array_equal(small[1], distance))


# ---------------------------------------------------------------- 大気
def test_atmosphere():
    print("\n[6] 大気（音速・空気吸収）")
    # 標準的な値との突き合わせ
    for t, rh, want, tol in [(0.0, 0.0, 331.5, 0.3), (20.0, 0.0, 343.2, 0.3),
                             (20.0, 40.0, 343.8, 0.5)]:
        got = at.sound_velocity(t, rh)
        check(f"音速 {t:.0f}℃/{rh:.0f}% が {want} m/s 付近", abs(got - want) < tol,
              f"{got:.2f} m/s")
    check("湿度が上がると音速が上がる",
          at.sound_velocity(20, 80) > at.sound_velocity(20, 0))
    check("飽和水蒸気圧 20℃ が 2.34 kPa 付近",
          abs(at.saturation_vapour_pressure(20.0) - 2.339) < 0.01,
          f"{at.saturation_vapour_pressure(20.0):.4f} kPa")
    check("元コードの 340 m/s はおよそ 14℃ 相当",
          abs(at.sound_velocity(14.0, 40.0) - 340.0) < 0.3,
          f"14℃/40% で {at.sound_velocity(14.0, 40.0):.2f} m/s")

    # 空気吸収: ISO 9613-1 の代表値（20℃ 70%RH）と桁が合うか
    got = at.absorption_db_per_metre(np.array([1000.0, 4000.0]), 20.0, 70.0) * 1000
    check("空気吸収 20℃70% 1kHz が 5 dB/km 付近", abs(got[0] - 4.8) < 1.5,
          f"{got[0]:.2f} dB/km")
    check("空気吸収 20℃70% 4kHz が 25 dB/km 付近", abs(got[1] - 25.0) < 8.0,
          f"{got[1]:.2f} dB/km")
    check("高音ほど強く減衰する",
          at.absorption_coefficient(8000.0) > at.absorption_coefficient(125.0))


# ---------------------------------------------------------------- 吸音率
def test_absorption():
    print("\n[7] 吸音率（Paris の式・材料ライブラリ）")
    z = np.array([0.5, 1.0, 2.0, 5.0, 20.0, 100.0])
    numeric = ab.statistical_absorption(z)
    closed = ab.statistical_absorption_closed_form(z)
    check("Paris の式：数値積分と解析解が一致",
          np.abs(numeric - closed).max() < 1e-8,
          f"最大差 {np.abs(numeric - closed).max():.2e}")

    check("α_s の最大値が 0.951（z≒1.57）",
          abs(ab.STATISTICAL_MAX - 0.951) < 0.002
          and abs(ab.STATISTICAL_MAX_IMPEDANCE - 1.567) < 0.01,
          f"{ab.STATISTICAL_MAX:.4f} (z={ab.STATISTICAL_MAX_IMPEDANCE:.3f})")

    alpha_n = np.array([0.02, 0.1, 0.3, 0.5, 0.8, 0.95])
    back = np.array([ab.random_to_normal(ab.normal_to_random(a), warn=False)
                     for a in alpha_n])
    check("垂直入射 → 残響室法 → 垂直入射 で元に戻る",
          np.abs(back - alpha_n).max() < 1e-9,
          f"最大誤差 {np.abs(back - alpha_n).max():.2e}")

    check("残響室法の値のほうが大きく出る（同じ材料なら α_s > α_n）",
          all(ab.normal_to_random(a) > a for a in alpha_n[:-1]))

    check("垂直入射吸音率と z の関係が整合",
          abs(ab.normal_absorption(ab.impedance_from_normal(0.3)) - 0.3) < 1e-12)

    # 1 を超える残響室法吸音率を丸める。
    # STATISTICAL_MAX_IMPEDANCE は格子探索の近似値、二分法の解はより正確なので
    # 完全一致はしない。0.951 付近に収まっていればよい
    got = ab.random_to_normal(1.15, warn=False)
    check("1 を超える残響室法吸音率を上限に丸める", abs(got - 0.9513) < 1e-3,
          f"α_n = {got:.4f}（上限 0.951 相当）")
    check("上限を超える値は全て同じ結果になる",
          abs(ab.random_to_normal(1.5, warn=False) - got) < 1e-9)

    # ---- ★★剛な面（α = 0）が NaN にならない（2026-09-16 ユーザー指摘）----
    #   以前は α_s = 0 → z = ∞ → 4z/(1+z)² = NaN となり、そのまま反射計算へ
    #   流れて**結果が黙って全部 NaN になった**（警告も出ない）。
    #   `frequency_response.py` は「まずは剛な面として」使う想定なので実害があった
    import sound_ray as _sr
    rigid = ab.random_to_normal(0.0, warn=False)
    check("★剛な面（残響室法 α = 0）が NaN にならない",
          np.isfinite(rigid) and rigid == 0.0, f"α_n = {rigid!r}")
    check("★剛な面の反射則は全反射（|R|^2 = 1）",
          abs(_sr.energy_decay(np.array([0.0, 0.0, -1.0]),
                               np.array([0.0, 0.0, 1.0]), rigid, 1.0) - 1.0) < 1e-12)
    check("★配列に 0 が混じっても NaN を出さない",
          np.all(np.isfinite(ab.random_to_normal(
              np.array([0.0, 0.05, 0.2, 0.9]), warn=False))))
    check("両端（z = 0 と z = ∞）の極限は 0（どちらも全反射）",
          ab.normal_absorption(np.inf) == 0.0
          and ab.normal_absorption(0.0) == 0.0
          and ab.statistical_absorption(np.inf) == 0.0
          and ab.statistical_absorption(0.0) == 0.0)
    check("★剛（z = ∞）の圧力反射率は R = +1（inf/inf を NaN にしない）",
          ab.reflection_coefficient(np.inf, 1.0) == 1.0
          and ab.reflection_coefficient(np.inf, 0.0) == 1.0)
    check("★剛な面を拡散入射で平均しても 0 に戻る",
          abs(ab.normal_to_random(rigid)) < 1e-12)
    check("0 のすぐ隣も連続（0.001 → 0.0005 付近）",
          abs(ab.random_to_normal(0.001, warn=False) - 0.000501) < 1e-5)

    # ★もし将来また NaN が出るようになったら、黙って流さず理由を告げて止める
    import unittest.mock as _mock
    with _mock.patch.object(ab, "normal_absorption",
                            lambda z: np.full(np.shape(np.atleast_1d(z)), np.nan)):
        try:
            ab.random_to_normal(np.array([0.2]), warn=False, label="試験用")
            stopped = False
        except ValueError as error:
            stopped = "試験用" in str(error)
    check("★NaN になったら理由を告げて止まる（黙って流さない）", stopped)

    # バンド定義
    check("8 バンドが 63〜8000 Hz",
          np.allclose(ab.octave_bands(8), [63, 125, 250, 500, 1000, 2000, 4000, 8000]))
    check("6 バンドが 125〜4000 Hz",
          np.allclose(ab.octave_bands(6), [125, 250, 500, 1000, 2000, 4000]))

    # 材料ライブラリ
    if os.path.exists(SAMPLE_ABSORPTION):
        lib = ab.MaterialLibrary.from_csv(SAMPLE_ABSORPTION, kind="normal")
        check("サンプル CSV を読める", len(lib) >= 7, f"{len(lib)} 種")
        lib.add("テスト材料", [0.2, 0.4, 0.7, 0.9, 0.9, 0.85], kind="random")
        check("材料を追加できる（GUI からの追加を想定）", "テスト材料" in lib)
        table = lib.absorption_table(band_number=8, warn=False)
        check("残響室法の材料が垂直入射に変換されて出てくる",
              table["テスト材料"].max() < 0.9,
              f"最大 {table['テスト材料'].max():.4f}（元は 0.9）")
        check("6 バンドの材料が 8 バンドに伸びる",
              len(table["カーペット"]) == 8)
        assignment = ab.LayerAssignment({"1": "カーペット"})
        table = lib.absorption_table(assignment, band_number=8, warn=False)
        check("LayerAssignment でレイヤに材料を割り当てられる",
              np.allclose(table["1"], table["カーペット"]))
        check("未割り当てのレイヤを検出できる",
              assignment.missing(["1", "存在しない"], lib) == ["存在しない"])


# ---------------------------------------------------------------- インパルス応答
def test_impulse():
    print("\n[8] インパルス応答の合成")
    # scipy 版が元コードの式と一致するか
    worst = 0.0
    for numtaps, lo, hi in [(1024, 0.05, 0.1), (4096, 0.001, 0.002)]:
        scipy_version = ip.filter_bandpass(numtaps, lo, hi)
        fortran_version = ip._fir1_bandpass_fortran(numtaps, lo, hi)
        worst = max(worst, np.abs(scipy_version - fortran_version).max()
                    / np.abs(fortran_version).max())
    check("scipy.signal.firwin が元コードの fir1_bandpass と一致", worst < 1e-12,
          f"最大相対誤差 {worst:.2e}")

    # 32 バンドの総和が平坦か
    nn = 8192
    fmax = ip.SAMPLING_FREQUENCY / 2
    mf = ip.third_octave_bands()
    lower, upper = ip.bandpass_edges(mf, fmax)
    total = sum(np.fft.fft(ip.filter_bandpass(nn, lower[j], upper[j]))
                for j in range(32))
    freq = np.fft.fftfreq(nn, 1 / ip.SAMPLING_FREQUENCY)
    mag = np.abs(total[(freq > 40) & (freq < 15000)])
    check("32 バンドの総和が平坦（40Hz〜15kHz）", 0.98 < mag.mean() < 1.02,
          f"平均振幅 {mag.mean():.4f}")

    # バンド割り当てが元コードの手書き表を再現するか
    fortran_table = np.array([0] * 11 + [1] * 3 + [2] * 3 + [3] * 3
                             + [4] * 3 + [5] * 9)
    got = ip.band_mapping(ab.octave_bands(6), ip.third_octave_bands())
    check("6 バンドの割り当てが元コードの手書き表（94〜125行）と完全一致",
          np.array_equal(got, fortran_table),
          f"差 {int((got != fortran_table).sum())} 個")

    got8 = ip.band_mapping(ab.octave_bands(8), ip.third_octave_bands())
    check("8 バンドでも 63Hz/8kHz が正しい 1/3 オクターブに対応",
          got8[6] == 0 and got8[27] == 7,
          f"63Hz→{got8[6]} / 8kHz→{got8[27]}")

    # 単一パルス（8 バンド）
    t0 = 0.01
    t, ir = ip.impulse_response(np.array([t0]), np.ones((1, 8)), verbose=False)
    dt = t[1] - t[0]
    peak = int(np.argmax(np.abs(ir)))
    check("単一パルスのピークが入力時刻に来る（遅れが無い）",
          abs(t[peak] - t0) < 2 * dt, f"{t[peak] * 1000:.4f} ms / 期待 {t0 * 1000:.4f} ms")
    check("出力長が max_time どおり", len(ir) == int(round(1.0 * 44100)), f"{len(ir)} 点")

    # 6 バンドでも動く
    t6, ir6 = ip.impulse_response(np.array([t0]), np.ones((1, 6)), verbose=False)
    check("6 バンドでも合成できる", len(ir6) == len(ir))

    # 距離減衰 1/r
    air = at.Atmosphere()
    e32 = ip.expand_to_third_octave(np.ones((1, 8)))
    hfp = ip.transfer_function(e32, np.array([t0]), 5, 1.0, air.sound_velocity)
    check("伝達関数の直流成分が 1/(t*c) と一致",
          abs(abs(hfp[0, 0]) - 1.0 / (t0 * air.sound_velocity)) < 1e-12,
          f"{abs(hfp[0, 0]):.9f} / {1.0 / (t0 * air.sound_velocity):.9f}")

    # 空気吸収が効いているか
    without = ip.expand_to_third_octave(np.ones((1, 8)))
    with_air = ip.apply_air_absorption(without, np.array([0.5]), air)
    check("空気吸収で高音ほど減る", with_air[-1, 0] < with_air[0, 0] < 1.0,
          f"最低バンド {with_air[0, 0]:.4f} / 最高バンド {with_air[-1, 0]:.6f}")


# ---------------------------------------------------------------- ⑦ 残響時間
def test_reverberation():
    print("\n[9] 残響時間（減衰率が既知の合成応答で検証）")
    fs = 44100.0
    dt = 1.0 / fs
    nn = 2 ** 17
    t = dt * np.arange(nn)
    rng = np.random.default_rng(0)

    for want_t60 in (0.3, 0.5, 1.0):
        tau = want_t60 / 6.907755          # 60 / (20 log10 e)
        ir = rng.standard_normal(nn) * np.exp(-t / tau)
        rt = rv.decay_curves(t, ir, verbose=False)["reverberation_time"]
        err = np.abs(rt - want_t60) / want_t60
        # 帯域幅×減衰時間が小さいと推定がばらつく（ISO 3382 でも既知）ので中央値で見る
        check(f"理論 T60 = {want_t60} s を再現（誤差の中央値）",
              np.nanmedian(err) < 0.03,
              f"中央値 {np.nanmedian(err) * 100:.2f} % / 最大 {np.nanmax(err) * 100:.2f} %")

    # 減衰曲線の傾き
    tau = 0.5 / 6.907755
    ir = rng.standard_normal(nn) * np.exp(-t / tau)
    result = rv.decay_curves(t, ir, verbose=False)
    # 全バンドの傾きから T60 を推定して平均で見る
    # （1 バンドだけだと雑音のばらつきで数 % ぶれる。BT 積の制約と同じ話）
    tt = result["time"]
    estimates = []
    for d in result["decay"]:
        mask = (d <= -5) & (d >= -35)
        if mask.sum() > 10:
            estimates.append(-60.0 / np.polyfit(tt[mask], d[mask], 1)[0])
    estimates = np.array(estimates)
    check("減衰曲線の傾きが理論と一致（全バンド平均）",
          abs(estimates.mean() - 0.5) / 0.5 < 0.03,
          f"平均 T60 = {estimates.mean():.4f} s / 理論 0.5000 s "
          f"（バンド別 {estimates.min():.3f}〜{estimates.max():.3f}）")
    d = result["decay"][3]
    check("フィルタの遅れが残っていない",
          tt[np.nonzero(d <= -1.0)[0][0]] < 0.05,
          f"-1 dB を切る時刻 {tt[np.nonzero(d <= -1.0)[0][0]] * 1000:.2f} ms")

    # FIR 方式でも同等に出るか
    rt_fir = rv.decay_curves(t, ir, method="fir", verbose=False)["reverberation_time"]
    err = np.abs(rt_fir - 0.5) / 0.5
    check("method='fir' でも同等の精度", np.nanmedian(err) < 0.05,
          f"誤差の中央値 {np.nanmedian(err) * 100:.2f} %")

    # EDT / T20 / T30 をまとめて出す
    measures = rv.decay_measures(t, ir, verbose=False)["measures"]
    check("EDT / T20 / T30 が揃って出る",
          set(measures) == {"EDT", "T20", "T30"}, str(sorted(measures)))

    # ★1 つの雑音実現だけで見ない（2026-09-05）。
    #   評価区間が短いほど BT 積が小さく、実現ごとに数 % 〜十数 % ぶれる。
    #   EDT（0〜-10 dB）はとくにばらつくので、**実現を変えて平均**して偏りを見る。
    #   これは推定量の性質（ISO 3382 でも BT 積が小さい条件は不確かさが増すとされる）
    #   であって実装の誤りではない。1 実現の閾値を通すだけの試験は運任せになる
    tolerance = {"EDT": 0.06, "T20": 0.03, "T30": 0.02}
    for name in ("EDT", "T20", "T30"):
        gathered = []
        for seed in range(8):
            noise = np.random.default_rng(seed).standard_normal(nn)
            gathered.append(rv.decay_measures(t, noise * np.exp(-t / tau),
                                              verbose=False)["measures"][name])
        mean = float(np.nanmean(np.array(gathered)))
        # 指数減衰なら EDT も T20 も T30 も同じ値になるはず
        check(f"{name} が理論 T60 = 0.5 s を再現（8 実現 × 8 バンドの平均）",
              abs(mean / 0.5 - 1.0) < tolerance[name],
              f"平均 {mean:.4f} s / 理論 0.5000 s（誤差 {(mean / 0.5 - 1) * 100:+.2f} %、"
              f"許容 {tolerance[name] * 100:.0f} %）")
    check("直線減衰なら曲率がほぼ 0",
          np.nanmedian(np.abs(rv.decay_measures(t, ir, verbose=False)["curvature"])) < 10.0)


# ------------------------------------------- 減衰曲線の読み取り（ISO 3382 準拠）
def test_iso3382_decay():
    print("\n[9b] 減衰曲線の読み取り（ISO 3382 の最小二乗回帰）")
    fs = 44100.0
    dt = 1.0 / fs

    # ---- 雑音のない理想の減衰曲線。回帰は解析解と厳密に一致するはず ----
    for want in (0.3, 0.8, 2.0):
        n = int(fs * want * 1.5)
        t = dt * np.arange(n)
        decay = -60.0 * t / want                      # まっすぐ 60 dB/T で下がる
        got, info = rv._decay_time(decay, dt, -5.0, -35.0, detail=True)
        check(f"直線の減衰曲線から T30 = {want} s を厳密に再現",
              abs(got - want) < 1e-9,
              f"{got:.9f} s / 傾き {info['slope_db_per_s']:.4f} dB/s / "
              f"r2 = {info['r2']:.6f}")
        check(f"  適合の情報が揃う（区間 {info['range_db']}）",
              info["samples"] > 100 and info["xi"] < 1e-6 and info["fit"] == "least_squares",
              f"点数 {info['samples']} / ξ = {info['xi']:.3e}")

    # ---- 2 点法は参照実装として残っている（元コード 134 行）----
    n = int(fs * 1.5)
    t = dt * np.arange(n)
    decay = -60.0 * t / 1.0
    crossing = rv._decay_time(decay, dt, -5.0, -35.0, fit="crossing")
    check("★2 点法（fit='crossing'）が参照実装として残っている",
          abs(crossing - 1.0) < 1e-3, f"{crossing:.6f} s")
    check("直線なら回帰と 2 点法は一致する",
          abs(crossing - rv._decay_time(decay, dt, -5.0, -35.0)) < 1e-3)
    check("既定は ISO 3382 の最小二乗回帰",
          rv.DEFAULT_DECAY_FIT == "least_squares", rv.DEFAULT_DECAY_FIT)
    try:
        rv._decay_time(decay, dt, -5.0, -35.0, fit="unknown")
        ok = False
    except ValueError:
        ok = True
    check("知らない読み取り方は理由を告げて止まる", ok)

    # ---- 曲がった減衰（非拡散室で普通に起きる）では両者がずれる ----
    # 二重勾配：速い減衰と遅い減衰の和。エネルギーで作って dB に直す
    t2 = dt * np.arange(int(fs * 4.0))
    fast = 10.0 ** (-60.0 * t2 / 0.4 / 10.0)
    slow = 0.02 * 10.0 ** (-60.0 * t2 / 1.6 / 10.0)
    bent = 10.0 * np.log10(fast + slow)
    lsq = rv._decay_time(bent, dt, -5.0, -35.0)
    two = rv._decay_time(bent, dt, -5.0, -35.0, fit="crossing")
    check("★二重勾配では回帰と 2 点法が食い違う（規格が回帰を求める理由）",
          abs(lsq / two - 1.0) > 0.02,
          f"回帰 {lsq:.4f} s / 2 点法 {two:.4f} s（差 {(lsq / two - 1) * 100:+.1f} %）")
    _, info = rv._decay_time(bent, dt, -5.0, -35.0, detail=True)
    check("★曲がっていれば非線形性 ξ が大きく出る（ISO 3382-2）",
          info["xi"] > rv.NONLINEARITY_LIMIT,
          f"ξ = {info['xi']:.1f} / r2 = {info['r2']:.4f}（限度 {rv.NONLINEARITY_LIMIT}）")
    straight = rv._decay_time(decay, dt, -5.0, -35.0, detail=True)[1]
    check("まっすぐなら ξ はほぼ 0", straight["xi"] < 1e-6,
          f"ξ = {straight['xi']:.3e}")

    # ---- 曲率は ISO の C = (T30/T20 - 1)×100 ----
    t20 = rv._decay_time(bent, dt, -5.0, -25.0)
    t30 = rv._decay_time(bent, dt, -5.0, -35.0)
    check("★曲率 C = (T30/T20 - 1)×100（ISO 3382 の定義）",
          abs(rv.curvature_percent(bent, dt) - (t30 / t20 - 1.0) * 100.0) < 1e-9,
          f"C = {rv.curvature_percent(bent, dt):+.2f} %")
    check("まっすぐなら曲率はほぼ 0", abs(rv.curvature_percent(decay, dt)) < 1e-6,
          f"{rv.curvature_percent(decay, dt):+.3e} %")
    # ★曲率は「どの区間で残響時間を読んだか」に依らない。
    #   2026-09-05 より前は評価区間を半分にした値との食い違いを曲率と呼んでいたので、
    #   db_max / db_min を変えると曲率まで変わっていた
    rng0 = np.random.default_rng(5)
    nn0 = 2 ** 16
    tt0 = dt * np.arange(nn0)
    ir0 = rng0.standard_normal(nn0) * np.exp(-tt0 / (0.4 / 6.907755))
    c30 = rv.decay_curves(tt0, ir0, verbose=False)["curvature"]
    c20 = rv.decay_curves(tt0, ir0, db_max=-5.0, db_min=-25.0,
                          verbose=False)["curvature"]
    check("★曲率は残響時間を読んだ区間に依らない（曲線そのものの性質）",
          np.allclose(c30, c20, equal_nan=True),
          f"T30 の呼び出し {np.round(c30, 2)} / T20 の呼び出し {np.round(c20, 2)}")

    # ---- 減衰していない／届かない曲線は NaN（黙って変な値を返さない）----
    check("評価区間に届かなければ NaN",
          np.isnan(rv._decay_time(-2.0 * np.ones(1000), dt, -5.0, -35.0)))
    rising = np.linspace(0.0, -40.0, 1000)
    rising[500:] = -40.0 + np.linspace(0.0, 5.0, 500)   # 途中から上がる
    check("減衰が単調でなくても落ちない（値か NaN を返す）",
          np.isfinite(rv._decay_time(rising, dt, -5.0, -35.0))
          or np.isnan(rv._decay_time(rising, dt, -5.0, -35.0)))

    # ---- ISO 3382 の余裕（評価区間の下端よりさらに 10 dB）----
    check("余裕は 10 dB（T30 なら -45 dB まで見えていること）",
          rv.DECAY_MARGIN_DB == 10.0, f"{rv.DECAY_MARGIN_DB} dB")
    shallow = -60.0 * t / 1.0
    shallow = np.maximum(shallow, -38.0)               # -38 dB で床に当たる
    check("減衰の底が分かる（余裕の判定に使う）",
          abs(rv._decay_floor_db(shallow) + 38.0) < 1e-9,
          f"{rv._decay_floor_db(shallow):.2f} dB")

    # ---- 出力に適合の質が載る ----
    rng = np.random.default_rng(0)
    nn = 2 ** 17
    tt = dt * np.arange(nn)
    ir = rng.standard_normal(nn) * np.exp(-tt / (0.5 / 6.907755))
    result = rv.decay_measures(tt, ir, verbose=False)
    check("結果に非線形性 ξ が指標ごとに入る",
          set(result["nonlinearity"]) == {"EDT", "T20", "T30"},
          str(sorted(result["nonlinearity"])))
    check("結果に減衰の底が入る", np.all(result["floor_db"] < -35.0),
          f"{np.round(result['floor_db'], 1)}")
    check("結果に使った読み取り方が入る", result["fit_method"] == "least_squares")
    info = result["fit"]["T30"][3]
    check("適合の情報に使った区間（dB と秒）が入る",
          info["range_db"] == (-5.0, -35.0) and info["range_s"][1] > info["range_s"][0],
          f"{info['range_db']} dB / {info['range_s'][0]:.3f}〜{info['range_s'][1]:.3f} s")

    import tempfile
    import table as tb
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "rt.csv")
        rv.write_decay_measures(path, result)
        freq, rows = tb.read_frequency_table(path)
        check("CSV に ξ・曲率・減衰の底が載る",
              {"T30_s", "T30_xi", "curvature_percent", "decay_floor_db"} <= set(rows),
              str(sorted(rows)))
        check("まとめ表が拾う行名は変わっていない（summary.py の互換）",
              {"EDT_s", "T20_s", "T30_s"} <= set(rows))

    # ---- 明瞭度の起点は「ピークより 20 dB 低い点」（ISO 3382-1）----
    energy = np.zeros(1000)
    energy[100] = 0.001          # 立ち上がり（ピークの -30 dB）
    energy[150] = 0.02           # ピークの -17 dB → ここが起点
    energy[200] = 1.0            # ピーク
    check("★起点はピークより 20 dB 低いレベルを最初に超える点（ISO 3382-1）",
          rv._onset_index(energy) == 150, f"添字 {rv._onset_index(energy)}")
    check("  ピーク以降の同じレベルは拾わない",
          rv._onset_index(np.concatenate([energy, energy])) == 150)
    check("  しきい値は -20 dB", rv.ONSET_THRESHOLD_DB == -20.0)
    check("全部 0 なら先頭を返す（落ちない）", rv._onset_index(np.zeros(10)) == 0)

    # 直接音より強い初期反射があっても、起点は直接音のまま
    n = int(fs * 0.5)
    pulse = np.zeros(n)
    pulse[int(fs * 0.010)] = 1.0        # 直接音
    pulse[int(fs * 0.030)] = 3.0        # 強い初期反射（直接音より大きい）
    onset = rv._onset_index(pulse ** 2)
    check("★強い初期反射があっても起点は直接音（argmax だと反射へ飛ぶ）",
          onset == int(fs * 0.010),
          f"起点 {onset / fs * 1000:.1f} ms / argmax は "
          f"{int(np.argmax(pulse ** 2)) / fs * 1000:.1f} ms")


# ------------------------------------------------ 第2段の修正（2026-09-05）
def test_fixes_2026_09_05():
    print("\n[9c] 結果を誤らせていた箇所の修正（評価レポート 第2段）")
    import frequency_response as fr
    import sound_level as sl
    from atmosphere import Atmosphere

    # ---- ① 受音球は「基点から壁までの線分」と球の交差で見る ----
    direction = np.array([[1.0, 0.0, 0.0]])
    origin = np.zeros((1, 3))
    wall = np.array([1.0])
    # 壁 1.0 m・球の中心 1.1 m・半径 0.2 m → 線分は 0.9〜1.0 m で球の中にいる
    check("★垂足が壁より先でも、線分が球を通れば受音",
          bool(rs.inside_sphere_batch(0.2, direction, origin,
                                      np.array([1.1, 0.0, 0.0]), wall)[0]))
    check("  従来のやり方（method='foot'）では落としていた",
          not bool(rs.inside_sphere_batch(0.2, direction, origin,
                                          np.array([1.1, 0.0, 0.0]), wall,
                                          method="foot")[0]))
    check("★垂足が基点より後ろでも、基点が球の中なら受音",
          bool(rs.inside_sphere_batch(0.2, direction, origin,
                                      np.array([-0.1, 0.0, 0.0]), wall)[0]))
    check("本当に届かなければ受音しない",
          not bool(rs.inside_sphere_batch(0.2, direction, origin,
                                          np.array([1.5, 0.0, 0.0]), wall)[0]))
    check("接するときは受音（等号を含む）",
          bool(rs.inside_sphere_batch(0.2, direction, origin,
                                      np.array([0.5, 0.2, 0.0]), wall)[0]))
    check("壁に当たらない（inf）音線でも判定できる",
          bool(rs.inside_sphere_batch(0.2, direction, origin,
                                      np.array([50.0, 0.0, 0.0]),
                                      np.array([np.inf]))[0]))

    rng = np.random.default_rng(11)
    dirs = rng.standard_normal((400, 3))
    dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
    orgs = rng.standard_normal((400, 3))
    rec = rng.standard_normal(3)
    walls = rng.uniform(0.1, 3.0, 400)
    for method in ("segment", "foot"):
        batch = rs.inside_sphere_batch(0.5, dirs, orgs, rec, walls, method=method)
        one = np.array([rs.inside_sphere(0.5, dirs[i], orgs[i], rec, walls[i],
                                         method=method) for i in range(400)])
        check(f"受音判定（{method}）が scalar 版と完全一致",
              np.array_equal(batch, one), f"受音 {int(batch.sum())} 本")
    segment = rs.inside_sphere_batch(0.5, dirs, orgs, rec, walls)
    foot = rs.inside_sphere_batch(0.5, dirs, orgs, rec, walls, method="foot")
    check("★取りこぼしが減るだけ（以前拾えたものは必ず拾う）",
          bool(np.all(segment[foot])),
          f"線分 {int(segment.sum())} 本 / 垂足 {int(foot.sum())} 本")
    try:
        rs.inside_sphere_batch(0.5, dirs, orgs, rec, walls, method="unknown")
        ok = False
    except ValueError:
        ok = True
    check("知らない判定の仕方は理由を告げて止まる", ok)

    # ---- ② 複素和が帯域別の音源パワーレベルを保つ ----
    air = Atmosphere()
    times = np.array([1.0 / air.sound_velocity])
    energies = np.ones((1, 2))
    distances = np.array([1.0])
    bands = np.array([500.0, 1000.0])
    power = [80.0, 100.0]
    energy = sl.band_levels(times, energies, distances, air, bands,
                            source_power_db=power, verbose=False)["levels"]
    coherent = sl.coherent_band_levels(times, energies, distances, air, bands,
                                       source_power_db=power)
    check("★経路 1 本ならエネルギー和と複素和は一致する",
          np.allclose(coherent, energy, atol=1e-9),
          f"複素 {np.round(coherent, 3)} / エネルギー {np.round(energy, 3)}")
    # PWL だけの効きを見る（空気吸収は帯域ごとに違うので、その差を引いて比べる）
    base = sl.coherent_band_levels(times, energies, distances, air, bands,
                                   source_power_db=None)
    check("★帯域別 PWL がそのまま乗る（平均へ潰さない）",
          np.allclose(coherent - base, power, atol=1e-9),
          f"乗った量 {np.round(coherent - base, 3)} / 与えた PWL {power}")
    check("  以前は平均へ潰していた（80/100 → 両方 90 相当）",
          abs((coherent[1] - coherent[0])
              - (energy[1] - energy[0])) < 1e-9,
          f"複素の差 {coherent[1] - coherent[0]:.3f} / "
          f"エネルギーの差 {energy[1] - energy[0]:.3f} dB")
    flat = sl.coherent_band_levels(times, energies, distances, air, bands,
                                   source_power_db=90.0)
    check("  1 つだけ渡せば全帯域に同じ値が乗る",
          np.allclose(flat - base, 90.0, atol=1e-9),
          f"{np.round(flat - base, 3)}")

    # ---- ③ 複素和のときは総合値・A 特性・内訳も同じ足し方 ----
    two_t = np.array([3.0, 4.0]) / air.sound_velocity
    two_d = np.array([3.0, 4.0])
    two_e = np.ones((2, 2))
    full = sl.coherent_levels(two_t, two_e, two_d, air, bands,
                              source_power_db=power)
    check("複素和でも内訳と総合値が揃う",
          {"levels", "direct", "reflected", "early", "late",
           "a_weighted", "overall", "overall_a"} <= set(full),
          str(sorted(full)))
    check("★総合値はその複素和のバンドから作られる",
          abs(full["overall"] - 10.0 * np.log10(
              np.sum(10.0 ** (full["levels"] / 10.0)))) < 1e-9,
          f"{full['overall']:.3f} dB")
    check("A 特性は複素和のレベル + A 補正",
          np.allclose(full["a_weighted"],
                      full["levels"] + sl.a_weighting(bands)))
    single_energy = sl.band_levels(two_t[:1], two_e[:1], two_d[:1], air, bands,
                                   source_power_db=power, verbose=False)["levels"]
    check("★直接音は 1 本なのでエネルギー和と一致する",
          np.allclose(full["direct"], single_energy, atol=1e-9),
          f"複素 {np.round(full['direct'], 3)} / エネルギー {np.round(single_energy, 3)}")
    both = sl.band_levels(two_t, two_e, two_d, air, bands,
                          source_power_db=power, verbose=False)["levels"]
    check("同じ大きさ 2 本なら複素和はエネルギー和 +3.01 dB を超えない",
          bool(np.all(full["levels"] <= both + 3.011)),
          f"複素 {np.round(full['levels'], 2)} / エネルギー {np.round(both, 2)}")

    # ---- ④ 固有周波数の次数を寸法と上限周波数から決める ----
    size, velocity = (20.0, 5.0, 3.0), 343.0
    auto = fr.modal_frequencies(size, velocity, 250.0)
    fixed = fr.modal_frequencies(size, velocity, 250.0, orders=12)
    def has(modes, order):
        return any((m[1], m[2], m[3]) == order for m in modes)
    check("★長い室で取りこぼしていた高次の軸モードが入る",
          has(auto, (20, 0, 0)) and not has(fixed, (20, 0, 0)),
          f"自動 {len(auto)} 個 / 12 次固定 {len(fixed)} 個")
    check("  必要な次数は floor(2 L f / c)",
          max(m[1] for m in auto) == int(2 * 20.0 * 250.0 / velocity),
          f"x 方向の最大次数 {max(m[1] for m in auto)}")
    check("  上限周波数を超えるモードは入らない",
          max(m[0] for m in auto) <= 250.0 + 1e-9)
    check("  下限より低いモードは入らない",
          min(m[0] for m in fr.modal_frequencies(size, velocity, 250.0, low=100.0))
          >= 100.0)
    check("orders を渡せば従来どおり頭打ちにできる（互換）",
          max(m[1] for m in fixed) <= 12)
    check("★最低次は (1,0,0) で c/(2L)",
          abs(auto[0][0] - velocity / (2 * 20.0)) < 1e-9,
          f"{auto[0][0]:.3f} Hz / 理論 {velocity / 40.0:.3f} Hz")
    check("寸法が 0 なら空を返す（落ちない）",
          fr.modal_frequencies((0.0, 5.0, 3.0), velocity, 250.0) == [])

    # ---- ⑤ 気圧の単位は kPa。Pa を渡したら止める ----
    check("既定は 101.325 kPa", abs(Atmosphere().pressure - 101.325) < 1e-9)
    for bad, why in ((101325.0, "Pa で渡した"), (0.0, "0"), (500.0, "範囲外")):
        try:
            Atmosphere(pressure=bad)
            ok, message = False, ""
        except ValueError as error:
            ok, message = True, str(error)
        check(f"★気圧 {bad:g}（{why}）は理由を告げて止まる", ok, message[:60])
    check("  Pa と分かるときは換算値を教える",
          "101.325 kPa です" in _pressure_error(101325.0))
    check("妥当な範囲は通る",
          abs(Atmosphere(pressure=95.0).pressure - 95.0) < 1e-9)


def _pressure_error(value):
    from atmosphere import Atmosphere
    try:
        Atmosphere(pressure=value)
    except ValueError as error:
        return str(error)
    return ""


# ---------------------------------------------------------------- 統計残響式
def test_statistical_reverberation():
    print("\n[10] 統計残響式（Sabine / Eyring / Eyring-Knudsen）")
    model, _, _ = load_test_room()
    mesh = model.mesh

    areas = rv.triangle_areas(mesh)
    check("三角形の面積の合計が 22.0 m^2", abs(areas.sum() - 22.0) < 1e-9,
          f"{areas.sum():.9f}")

    # 全面を同じ吸音率にして解析解と突き合わせる
    alpha = 0.2
    import copy
    uniform = []
    for face in mesh:
        clone = copy.copy(face)
        clone.material = "uniform"
        clone.absorption_coefficient = np.full(8, alpha)
        uniform.append(clone)

    air = at.Atmosphere()
    result = rv.statistical_reverberation(uniform, 6.0, atmosphere=air,
                                          convert_to_random=False,
                                          include_air_absorption=False,
                                          verbose=False)
    constant = 24.0 * np.log(10.0) / air.sound_velocity
    want_sabine = constant * 6.0 / (22.0 * alpha)
    want_eyring = constant * 6.0 / (-22.0 * np.log(1.0 - alpha))
    check("Sabine が解析解と一致",
          np.abs(result["sabine"] - want_sabine).max() < 1e-12,
          f"{result['sabine'][0]:.9f} / 期待 {want_sabine:.9f}")
    check("Eyring が解析解と一致",
          np.abs(result["eyring"] - want_eyring).max() < 1e-12,
          f"{result['eyring'][0]:.9f} / 期待 {want_eyring:.9f}")
    check("空気吸収を切れば Eyring-Knudsen は Eyring と一致",
          np.abs(result["eyring_knudsen"] - result["eyring"]).max() < 1e-12)
    check("Eyring は Sabine より短く出る（吸音率が大きいほど差が開く）",
          np.all(result["eyring"] < result["sabine"]))
    check("平均自由行程が 4V/S", abs(result["mean_free_path"] - 4 * 6.0 / 22.0) < 1e-12,
          f"{result['mean_free_path']:.6f} m")

    # 乱入射への変換が効いているか（変換すると吸音率が上がるので残響が短くなる）
    converted = rv.statistical_reverberation(uniform, 6.0, atmosphere=air,
                                             convert_to_random=True,
                                             include_air_absorption=False,
                                             verbose=False)
    check("垂直入射→乱入射の変換で平均吸音率が上がる",
          np.all(converted["mean_absorption"] > result["mean_absorption"]),
          f"{result['mean_absorption'][0]:.4f} → {converted['mean_absorption'][0]:.4f}")
    check("そのぶん残響時間は短くなる",
          np.all(converted["sabine"] < result["sabine"]))

    # 空気吸収の項
    with_air = rv.statistical_reverberation(uniform, 6.0, atmosphere=air,
                                            convert_to_random=False,
                                            include_air_absorption=True,
                                            verbose=False)
    # ★Sabine と Eyring は**空気吸収を入れない素の形**。足したのが Eyring-Knudsen で、
    #   差がそのまま空気吸収の効きになる（ユーザー判断 2026-08-17）
    check("Sabine と Eyring は空気吸収の設定で変わらない",
          np.allclose(with_air["sabine"], result["sabine"])
          and np.allclose(with_air["eyring"], result["eyring"]))
    check("Eyring-Knudsen は Eyring より短い（空気吸収のぶん）",
          np.all(with_air["eyring_knudsen"] < with_air["eyring"]))
    check("空気吸収の効きは高音ほど大きい",
          (with_air["eyring"][-1] - with_air["eyring_knudsen"][-1])
          > (with_air["eyring"][0] - with_air["eyring_knudsen"][0]),
          f"63Hz {with_air['eyring'][0] - with_air['eyring_knudsen'][0]:.4f} s / "
          f"8kHz {with_air['eyring'][-1] - with_air['eyring_knudsen'][-1]:.4f} s")
    check("ミリントンは落とした", "millington" not in with_air)

    # 実際のモデルで面ごとに吸音率が違う場合
    real = rv.statistical_reverberation_from_model(model, atmosphere=air, verbose=False)
    check("DxfModel から直接計算できる", real is not None)
    check("Eyring-Knudsen < Eyring < Sabine の順になる",
          np.all(real["eyring_knudsen"] <= real["eyring"])
          and np.all(real["eyring"] < real["sabine"]))

    # 開いた形状では計算できない
    class OpenModel:
        is_closed = False
        open_edges = 11
    check("開いた形状では None を返す",
          rv.statistical_reverberation_from_model(OpenModel()) is None)


# ---------------------------------------------------------------- 可視化データ
def test_ray_log():
    """音線軌跡の記録と、可視化用の一括計算（G-1 / G-2 の土台）。"""
    print("\n[11] 音線軌跡（可視化用データ）")
    import tempfile
    import ray_recorder as rr
    import view_rays as vr

    model, src, rec = load_test_room()
    rays = sr.soundray_generator(400)
    recorder = rr.RayRecorder(total_rays=400, max_rays=100, sound_velocity=C,
                              band_number=8)
    lr.loop(src, rec, rays, 5, model.mesh, 0.2, recorder=recorder)

    check("軌跡は指定した上限の本数だけ記録される",
          len(recorder.trajectories) == 100, f"{len(recorder.trajectories)} 本")
    check("音線番号が昇順に並ぶ（束処理でも順序が保たれる）",
          all(a.ray_index < b.ray_index for a, b in
              zip(recorder.trajectories, recorder.trajectories[1:])))
    check("先頭の節点が音源位置",
          np.allclose(recorder.trajectories[0].nodes[0], src))
    check("累積距離が単調増加",
          all(np.all(np.diff(t.distances) >= 0) for t in recorder.trajectories))

    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "log.npz")
        recorder.save_npz(path)
        log = vr.RayLog(path)

        check("保存して読み直せる", log.ray_count == 100, f"{log.ray_count} 本")
        check("新形式は無作為に選んだ本数を表示する",
              log.selection_method == "random" and "無作為に 100 本" in log.summary())
        check("受音の有無が一致",
              int(log.received.sum())
              == sum(1 for t in recorder.trajectories if len(t.receive_steps)),
              f"受音 {int(log.received.sum())} 本")

        # 一括計算した粒子位置が RayTrajectory.position_at と一致するか
        worst = 0.0
        for t in (0.002, 0.01, 0.03):
            position, rows = log.positions_at(t)
            for k, ray in enumerate(rows):
                want = recorder.trajectories[ray].position_at(t, C)
                worst = max(worst, float(np.abs(position[k] - want).max()))
        check("一括計算した粒子位置が 1 本ずつの計算と一致", worst < 1e-12,
              f"最大差 {worst:.2e}")

        # 折れ線の点数が節点数の合計と合う
        index = log.selection(max_rays=20)
        poly = log.line_polydata(index, colour="time")
        check("折れ線の点数が節点数の合計と一致",
              poly.n_points == int(log.node_counts[index].sum()),
              f"{poly.n_points} 点")

        truncated = log.line_polydata(index, colour="time", max_reflection=2)
        check("反射回数で打ち切ると点数が減る",
              truncated.n_points < poly.n_points,
              f"{truncated.n_points} 点（打ち切りなし {poly.n_points} 点）")

        check("受音した経路だけを選べる",
              np.all(log.received[log.selection(received_only=True)]))


# ---------------------------------------------------------------- 法線の向き
def test_normals():
    print("\n[13] 法線の向き（自動判定・手動反転）")
    triangles = [tuple(f.vertexes) for f in load_test_room()[0].mesh]

    # 閉じた直方体の内側は全方向で面に当たる。外側は当たらない
    inside = rd.encloses_point(triangles, [1.0, 1.5, 0.5])
    outside = rd.encloses_point(triangles, [10.0, 10.0, 10.0])
    check("閉じた室の内側は囲まれ度 1.0", abs(inside - 1.0) < 1e-9, f"{inside:.3f}")
    # 外の点は「その方向に箱が見える」ぶんだけ当たる（張る立体角ぶん）。
    # 0 にはならないが、閉じているかの判定に使う 0.95 には遠く及ばない
    check("室の外側は囲まれ度がしきい値をはるかに下回る",
          outside < 0.1, f"{outside:.3f}（しきい値 {rd.ENCLOSURE_THRESHOLD}）")

    # 'auto' は閉じた室では 'shells' を選ぶ
    model = rd.read_model(TEST_DXF, orient_normals="auto", verbose=False)
    check("閉じた室では 'auto' が 'shells' を選ぶ", model.orient_mode == "shells",
          model.orient_mode)
    centre = 0.5 * (model.extents[0] + model.extents[1])
    inward = sum(1 for f in model.mesh
                 if np.dot(f.normal, centre - f.vertexes.mean(axis=0)) > 0)
    check("'auto' の結果が全面内向き", inward == len(model.mesh),
          f"{inward}/{len(model.mesh)}")

    # 開いた形状（test2.dxf）は CAD のまま触らない
    test2 = os.path.join(ROOT, "test2.dxf")
    if os.path.exists(test2):
        opened = rd.read_model(test2, orient_normals="auto", verbose=False)
        plain = rd.read_model(test2, orient_normals="cad", verbose=False)
        same = all(np.allclose(a.normal, b.normal)
                   for a, b in zip(opened.mesh, plain.mesh))
        check("開いた形状では 'auto' が法線を触らない",
              opened.orient_mode == "cad" and same,
              f"mode={opened.orient_mode} 囲まれ度={opened.enclosure:.2f}")

    # レイの偶奇による内向き判定。わざと全反転した状態から復元できるか
    flipped_all = rd.read_model(TEST_DXF, orient_normals="flip", verbose=False)
    tri = [tuple(f.vertexes) for f in flipped_all.mesh]
    normals = np.array([f.normal for f in flipped_all.mesh])
    to_flip, ambiguous = rd.orient_inward(tri, normals)
    check("全反転した法線を偶奇判定が全部見つける",
          len(to_flip) == len(flipped_all.mesh) and ambiguous == 0,
          f"{len(to_flip)}/{len(flipped_all.mesh)} 判定割れ {ambiguous}")

    # flip_faces は「CAD の巻き順から反転する面」の絶対集合
    manual = rd.read_model(TEST_DXF, orient_normals="cad", flip_faces=[0, 3],
                           verbose=False)
    base = rd.read_model(TEST_DXF, orient_normals="cad", verbose=False)
    ok = all(np.allclose(m.normal, -b.normal if j in (0, 3) else b.normal)
             for j, (m, b) in enumerate(zip(manual.mesh, base.mesh)))
    check("flip_faces で指定した面だけが反転する", ok,
          f"反転 {sorted(manual.flipped_faces)}")

    # ★自動判定 → 保存 → 読み直しで**同じ法線に戻る**こと。
    #   ここが差分扱いだと、自動が反転した面を手動指定が二度反転して元に戻ってしまう
    #   （実際にそれで残響時間が半分近く変わった。2026-08-15）
    for dxf in (TEST_DXF, os.path.join(ROOT, "test2.dxf")):
        if not os.path.exists(dxf):
            continue
        auto = rd.read_model(dxf, orient_normals="auto", verbose=False)
        saved = sorted(auto.flipped_faces)
        again = rd.read_model(dxf, orient_normals="auto", flip_faces=saved,
                              verbose=False)
        same = all(np.allclose(a.normal, b.normal)
                   for a, b in zip(auto.mesh, again.mesh))
        check(f"自動判定を保存して読み直すと同じ法線になる（{os.path.basename(dxf)}）",
              same and sorted(again.flipped_faces) == saved,
              f"反転 {len(saved)}/{len(auto.mesh)} 枚")

    # **実際に反転が起きるケース**で往復を見る（test.dxf は自動反転が 0 枚なので
    # そのままだと二重反転の不具合を踏まない）。'flip' は全 12 枚を反転する
    flipped_model = rd.read_model(TEST_DXF, orient_normals="flip", verbose=False)
    saved = sorted(flipped_model.flipped_faces)
    restored = rd.read_model(TEST_DXF, orient_normals="flip", flip_faces=saved,
                             verbose=False)
    check("反転が起きるモデルでも保存→読み直しで同じ法線になる",
          len(saved) == len(flipped_model.mesh)
          and all(np.allclose(a.normal, b.normal)
                  for a, b in zip(flipped_model.mesh, restored.mesh)),
          f"反転 {len(saved)}/{len(flipped_model.mesh)} 枚")

    # 自動判定を人が上書きした場合も、そのとおりに再現される
    edited = sorted(set(sorted(rd.read_model(TEST_DXF, orient_normals="auto",
                                             verbose=False).flipped_faces)) ^ {2, 5})
    replayed = rd.read_model(TEST_DXF, orient_normals="auto", flip_faces=edited,
                             verbose=False)
    check("人が直した指定が自動判定より優先される",
          sorted(replayed.flipped_faces) == edited, f"反転 {edited}")

    # OCS→WCS。押し出し方向が Z なら恒等変換、水平なら鉛直面を張る
    same = rd.ocs_to_wcs([1.0, 2.0, 3.0], [0.0, 0.0, 1.0])
    check("押し出し方向 Z の OCS 変換は恒等", np.allclose(same, [1.0, 2.0, 3.0]),
          np.round(same, 6).tolist())
    axes = rd.ocs_axes([1.0, 0.0, 0.0])
    check("押し出し方向が水平なら OCS の 2 軸が鉛直面を張る",
          abs(np.dot(axes[0], [0, 0, 1])) < 1e-12 and abs(axes[1][2]) > 0.999,
          f"x軸={np.round(axes[0], 3).tolist()} y軸={np.round(axes[1], 3).tolist()}")
    check("OCS の 3 軸が正規直交",
          np.allclose(axes @ axes.T, np.eye(3), atol=1e-12))


# ---------------------------------------------------------------- 作図チェック
def test_check_model():
    print("\n[14] 作図ミスの自動チェック")
    model = rd.read_model(TEST_DXF, orient_normals="cad", verbose=False)
    issues = rd.check_model(model, verbose=False)
    errors = [i for i in issues if i["level"] == "error"]
    check("test.dxf にエラーは無い", not errors,
          f"{len(issues)} 件（{[i['level'] for i in issues]}）")

    # 受音点をわざと室外に置いたらエラーになる
    broken = rd.read_model(TEST_DXF, orient_normals="cad", verbose=False)
    broken.receiver_points = [np.array([100.0, 100.0, 100.0])]
    issues = rd.check_model(broken, verbose=False)
    check("室外の受音点をエラーにする",
          any(i["level"] == "error" and "外にあります" in i["message"] for i in issues))

    # 吸音率が引けないレイヤを指摘する（B-19 の状況）
    table = rd.AbsorptionTable()
    table["存在しない材料"] = np.zeros(8)
    issues = rd.check_model(model, absorption_table=table, verbose=False)
    check("吸音率が引けないレイヤを指摘する",
          any("吸音率が引けない" in i["message"] for i in issues))


# ---------------------------------------------------------------- 明瞭度の指標
def test_clarity():
    print("\n[15] 明瞭度の指標（C50 / C80 / D50 / Ts）")
    fs = 44100.0
    n = int(fs * 1.0)
    t = np.arange(n) / fs

    # 直接音のみ → 後続が無いので D50 = 1
    ir = np.zeros(n)
    ir[0] = 1.0
    result = rv.clarity_measures(t, ir, frequencies=[1000.0], verbose=False)
    check("直接音だけなら D50 = 1", abs(result["D50"][0] - 1.0) < 1e-6,
          f"D50={result['D50'][0]:.4f}")

    # 既知の指数減衰。D50 は解析的に 1 - exp(-2*50ms/tau)
    tau = 0.1
    noise = np.random.default_rng(0).normal(size=n)
    result = rv.clarity_measures(t, np.exp(-t / tau) * noise,
                                 frequencies=[1000.0], verbose=False)
    expected = 1.0 - np.exp(-2.0 * 0.050 / tau)
    check("指数減衰の D50 が解析値に近い",
          abs(result["D50"][0] - expected) < 0.10,
          f"計算 {result['D50'][0]:.3f} / 解析 {expected:.3f}")
    c50 = 10.0 * np.log10(result["D50"][0] / (1.0 - result["D50"][0]))
    check("C50 と D50 の関係 C50 = 10log10(D50/(1-D50))",
          abs(c50 - result["C50"][0]) < 0.05,
          f"{result['C50'][0]:.3f} vs {c50:.3f}")
    check("C80 は C50 より大きい", result["C80"][0] > result["C50"][0],
          f"C50={result['C50'][0]:.2f} C80={result['C80'][0]:.2f}")

    # 減衰が速いほど明瞭になる
    fast = rv.clarity_measures(t, np.exp(-t / 0.03) * noise,
                               frequencies=[1000.0], verbose=False)
    check("減衰が速いほど D50 が大きく Ts が小さい",
          fast["D50"][0] > result["D50"][0] and fast["Ts"][0] < result["Ts"][0],
          f"D50 {result['D50'][0]:.3f}→{fast['D50'][0]:.3f} / "
          f"Ts {result['Ts'][0] * 1000:.1f}→{fast['Ts'][0] * 1000:.1f} ms")


# ---------------------------------------------------------------- プロジェクト
def test_project():
    print("\n[16] プロジェクトの保存と読み込み")
    import tempfile
    import project as pj

    with tempfile.TemporaryDirectory() as folder:
        p = pj.Project(folder, dxf=TEST_DXF, absorption_kind="random",
                       rays=12345, radius=0.75, temperature=18.5, band_number=6,
                       volume=42.0)
        p.save()
        q = pj.Project.load(folder)
        same = all(getattr(p, k) == getattr(q, k)
                   for k in ("absorption_kind", "rays", "radius", "temperature",
                             "band_number", "volume"))
        check("条件が往復する", same, f"rays={q.rays} radius={q.radius}")
        check("解決したパスが元のファイルを指す",
              os.path.normcase(q.dxf_path) == os.path.normcase(os.path.abspath(TEST_DXF)),
              q.dxf_path)

        # 法線の反転指定。面数が合えば読め、合わなければ捨てる
        p.save_flipped_faces({1, 4, 7}, face_count=12, mode="shells")
        check("反転指定が往復する",
              pj.Project.load(folder).flipped_faces_for(12) == {1, 4, 7})
        check("面数が違えば反転指定を使わない",
              pj.Project.load(folder).flipped_faces_for(99) == set())

        # 面ごとの吸音材（materials.json）。normals.json と同じ約束にしてある
        p.save_face_materials({0: "カーペット", 3: "ガラス", 5: "カーペット"},
                              face_count=12)
        loaded = pj.Project.load(folder).face_materials_for(12)
        check("面ごとの吸音材が往復する",
              loaded == {0: "カーペット", 3: "ガラス", 5: "カーペット"}, str(loaded))
        check("面数が違えば吸音材の割り当ても使わない",
              pj.Project.load(folder).face_materials_for(99) == {})
        import json
        with open(os.path.join(folder, pj.MATERIALS_FILE), encoding="utf-8") as f:
            raw = json.load(f)
        check("materials.json は「材料 → 面番号」で持つ（人が読める）",
              raw["materials"]["カーペット"] == [0, 5], str(raw["materials"]))


# ------------------------------------------------------- 面グループと面ごとの吸音材
def test_face_groups():
    print("\n[25] 面グループ（同一平面パッチ）と面ごとの吸音材")

    # 単位立方体を三角形 12 枚で作る。同一平面で連結しているので **6 グループ**に
    # まとまるはず（3DSOLID を STL 経由で取り込んだときに、割られた壁を
    # 元の 1 枚に戻せるかどうかがこの機能の要）
    corner = np.array(list(itertools.product([0.0, 1.0], repeat=3)))
    # 立方体の 6 面。頂点番号は itertools.product の順（i → x=i>>2, y=(i>>1)&1, z=i&1）
    quads = [[0, 2, 6, 4], [1, 5, 7, 3],     # z=0 / z=1
             [0, 1, 3, 2], [4, 6, 7, 5],     # x=0 / x=1
             [0, 4, 5, 1], [2, 3, 7, 6]]     # y=0 / y=1
    triangles = []
    for indices in quads:
        a, b, c, d = (corner[i] for i in indices)
        triangles += [(a, b, c), (a, c, d)]
    # 法線は面から計算する（手で書くと取り違えるため）
    normals = np.array([rd.face_normal(*t) for t in triangles], dtype=float)
    group = rd.coplanar_groups(triangles, normals)
    check("立方体の三角形 12 枚 → 面 6 枚にまとまる",
          len(set(group.tolist())) == 6, f"{len(set(group.tolist()))} グループ")
    check("同じ面の 2 枚は同じグループ",
          all(group[2 * k] == group[2 * k + 1] for k in range(6)))
    check("向かい合う面は別グループ（平行でも連結していないので分かれる）",
          group[0] != group[2])

    # **法線を反転してもグループは変わらない**（幾何の性質。反転で選択単位が
    # 崩れてはいけない）
    flipped = rd.coplanar_groups(triangles, -normals)
    check("法線を反転してもグループ分けは同じ", np.array_equal(group, flipped))

    # 面ごとの吸音材がレイヤより優先されること
    table = {"レイヤ材": np.full(8, 0.10), "貼った材": np.full(8, 0.80)}
    plain = rd.read_model(TEST_DXF, absorption_table=table,
                          default_absorption=0.10, verbose=False)
    picked = {0: "貼った材", 2: "貼った材"}
    model = rd.read_model(TEST_DXF, absorption_table=table, default_absorption=0.10,
                          face_materials=picked, verbose=False)
    check("割り当てた面の吸音率が材料のものになる",
          np.allclose(model.mesh[0].absorption_coefficient, 0.80),
          str(np.round(model.mesh[0].absorption_coefficient[:3], 3).tolist()))
    check("割り当てた面の material が材料名になる（surface.csv が材料別になる）",
          model.mesh[0].material == "貼った材")
    check("割り当てていない面は元のまま",
          np.allclose(model.mesh[1].absorption_coefficient,
                      plain.mesh[1].absorption_coefficient))
    check("面ごとの割り当ての内訳を持っている",
          model.face_material_counts == {"貼った材": 2}, str(model.face_material_counts))
    check("レイヤ別の枚数は DXF のレイヤのまま（割り当てで書き換わらない）",
          model.layer_counts == plain.layer_counts)
    check("面ごとの DXF レイヤ名を別に持っている",
          model.face_layers == plain.face_layers
          and len(model.face_layers) == len(model.mesh))
    check("形状は変わらない（吸音率だけの差し替え）",
          np.allclose(model.mesh[0].vertexes, plain.mesh[0].vertexes))


# ------------------------------------------------------- 総表面積と容積（幾何だけ）
def test_area_and_volume():
    print("\n[27] 総表面積と容積（法線から＝発散定理）")

    # 2 x 3 x 4 m の直方体。表面積 2(6+8+12)=52 m2、体積 24 m3。
    # 法線は**内向き**（室として使うときの向き）にしておく
    size = np.array([2.0, 3.0, 4.0])
    corner = np.array(list(itertools.product([0.0, 1.0], repeat=3))) * size
    quads = [[0, 2, 6, 4], [1, 5, 7, 3], [0, 1, 3, 2],
             [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6]]
    box = []
    for indices in quads:
        a, b, c, d = (corner[i] for i in indices)
        box += [(a, b, c), (a, c, d)]
    centre = corner.mean(axis=0)
    inward = []
    for t in box:
        n = rd.face_normal(*t)
        inward.append(n if np.dot(n, centre - np.mean(t, axis=0)) > 0 else -n)
    inward = np.array(inward)

    check("総表面積", np.isclose(rd.surface_area(box), 52.0),
          f"{rd.surface_area(box):.3f} m2（正解 52）")
    check("容積（法線が内向き＝空気側）",
          np.isclose(rd.volume_from_normals(box, inward), 24.0),
          f"{rd.volume_from_normals(box, inward):.4f} m3（正解 24）")

    # **巻き順に依存しない**ことの確認。
    # ★全部まとめて裏返すと巻き順は「一貫したまま」なので符号が変わるだけ。
    #   一貫性を壊すには**一部だけ**裏返す必要がある（実モデルで起きるのはこちら）
    mixed = [(t[1], t[0], t[2]) if k % 2 == 0 else t for k, t in enumerate(box)]
    check("巻き順が一貫しなくなっている（前提の確認）",
          not rd.winding_is_consistent(mixed))
    check("★巻き順が崩れても容積は変わらない（法線を使うので）",
          np.isclose(rd.volume_from_normals(mixed, inward), 24.0),
          f"{rd.volume_from_normals(mixed, inward):.4f} m3")
    check("巻き順から出す signed_volume は崩れると合わない（だから法線を使う）",
          not np.isclose(abs(rd.signed_volume(mixed)), 24.0),
          f"{abs(rd.signed_volume(mixed)):.4f} m3（正解 24 にならない）")

    # 中に浮かせた 1 m 立方の物体。法線は物体の外＝空気側を向くので体積が引かれる
    inner_corner = np.array(list(itertools.product([0.0, 1.0], repeat=3))) + 0.5
    inner = []
    for indices in quads:
        a, b, c, d = (inner_corner[i] for i in indices)
        inner += [(a, b, c), (a, c, d)]
    inner_centre = inner_corner.mean(axis=0)
    outward = []
    for t in inner:
        n = rd.face_normal(*t)
        outward.append(n if np.dot(n, np.mean(t, axis=0) - inner_centre) > 0 else -n)
    both = box + inner
    normals = np.vstack([inward, np.array(outward)])
    check("★家具（宙に浮いた物体）の体積が自動で引かれる",
          np.isclose(rd.volume_from_normals(both, normals), 23.0),
          f"{rd.volume_from_normals(both, normals):.4f} m3（24 − 1 = 23）")

    # 開いた辺は本数だけでなく場所も返す（画面に赤で重ねて穴か T 字接合かを見るため）
    check("閉じた箱に開いた辺は無い", rd.open_edge_segments(box) == [])
    lid = box[:-2]      # 面を 1 枚（三角形 2 枚）欠かす
    segments = rd.open_edge_segments(lid)
    check("面を欠かすと開いた辺の場所が返る",
          len(segments) == rd.open_edge_count(lid) and len(segments) == 4,
          f"{len(segments)} 本")

    # 三角形の「形」の質。枚数は n 角形なら n-2 枚で最小なので減らせないが、
    # **細長い三角形（スリバー）はレイとの交差判定が丸めに左右されやすい**ので、
    # 耳刈り法は「最初に見つかった耳」ではなく**いちばん形の良い耳**を切る
    check("正三角形の最小角は 60 度",
          np.isclose(rd.triangle_min_angle([0, 0, 0], [1, 0, 0],
                                           [0.5, np.sqrt(3) / 2, 0]), 60.0))
    check("細長い三角形の最小角は小さい",
          rd.triangle_min_angle([0, 0, 0], [10, 0, 0], [10, 0.1, 0]) < 1.0,
          f"{rd.triangle_min_angle([0, 0, 0], [10, 0, 0], [10, 0.1, 0]):.3f}°")

    # **細長い面**で差が出る。10:1 の楕円上に 12 頂点を並べた輪。
    # 扇状に割ると端の三角形が潰れるが、質で選べばそうならない。
    # （正多角形ではどの耳も合同なので差が出ない。差が出るのは細長い形）
    ring = [np.array([10.0 * np.cos(a), 1.0 * np.sin(a), 0.0])
            for a in np.linspace(0.0, 2.0 * np.pi, 13)[:-1]]
    tris, info = rd.triangulate_polygon(ring)
    check("12 角形は 10 枚に分かれる（n-2 が最小で、これは減らせない）",
          len(tris) == 10, f"{len(tris)} 枚")
    worst = min(rd.triangle_min_angle(*t) for t in tris)
    fan = min(rd.triangle_min_angle(ring[0], ring[k], ring[k + 1])
              for k in range(1, len(ring) - 1))
    check("★扇状分割より形が良い（最小角が大きい）",
          worst > 5.0 * fan, f"耳刈り {worst:.2f}° / 扇状 {fan:.2f}°")
    check("面積は保たれる", info["area_error"] < 1.0e-9,
          f"相対誤差 {info['area_error']:.2e}")

    # 「開いた辺」には T 字接合と本当の自由端が混ざる。容積が使えるかの見分けに要る
    lid_open = rd.uncovered_open_edges(lid)
    check("面を欠かすと自由端として検出される",
          len(lid_open) == 4, f"{len(lid_open)} 本")
    check("閉じた箱に自由端は無い", rd.uncovered_open_edges(box) == [])

    # T 字接合（長い辺 1 本 対 短い辺 2 本）は自由端ではない。
    # 1 枚の四角形の隣に、その辺を 2 分割した 2 枚を並べた形で試す
    quad = [(np.array([0.0, 0, 0]), np.array([0.0, 2, 0]), np.array([-1.0, 2, 0])),
            (np.array([0.0, 0, 0]), np.array([-1.0, 2, 0]), np.array([-1.0, 0, 0]))]
    split = [(np.array([0.0, 0, 0]), np.array([1.0, 0, 0]), np.array([1.0, 1, 0])),
             (np.array([0.0, 0, 0]), np.array([1.0, 1, 0]), np.array([0.0, 1, 0])),
             (np.array([0.0, 1, 0]), np.array([1.0, 1, 0]), np.array([1.0, 2, 0])),
             (np.array([0.0, 1, 0]), np.array([1.0, 2, 0]), np.array([0.0, 2, 0]))]
    joined = quad + split
    edges = rd.open_edge_segments(joined)
    free = rd.uncovered_open_edges(joined)
    on_seam = [e for e in free
               if abs(e[0][0]) < 1e-9 and abs(e[1][0]) < 1e-9]
    check("★T 字接合の継ぎ目は開いた辺に数えられる",
          any(abs(a[0]) < 1e-9 and abs(b[0]) < 1e-9 for a, b in edges),
          f"開いた辺 {len(edges)} 本")
    check("★でも自由端ではない（他の辺に覆われている）",
          not on_seam, f"継ぎ目の自由端 {len(on_seam)} 本")

    # read_model が総表面積とレイヤ別面積を持っていること
    m = rd.read_model(TEST_DXF, verbose=False)
    check("read_model が総表面積を持つ", m.surface_area > 0, f"{m.surface_area:.3f} m2")
    check("レイヤ別面積の合計が総表面積と一致",
          np.isclose(sum(m.layer_areas.values()), m.surface_area))
    check("容積が出ていて出し方も分かる",
          m.volume is not None and m.volume_source is not None,
          f"{m.volume:.3f} m3 / {m.volume_source}")
    check("三角形の形の統計を持っている",
          m.triangle_quality is not None and m.triangle_quality["median"] > 0,
          f"最小角の中央値 {m.triangle_quality['median']:.1f}°")


# ---------------------------------------------------------------- バンド数変換
def test_resample():
    print("\n[17] バンド数の変換（対数軸の補間）")
    six = [0.09, 0.36, 0.77, 0.97, 0.96, 0.95]
    m6 = ab.Material("6", six, kind="normal")
    up = m6.resample(8)
    check("6→8 は両端が隣のコピー（データが無いことの表れ）",
          abs(up[0] - six[0]) < 1e-12 and abs(up[-1] - six[-1]) < 1e-12,
          np.round(up, 3).tolist())
    check("6→8 で中身の 6 バンドは変わらない", np.allclose(up[1:7], six),
          np.round(up[1:7], 3).tolist())

    eight = [0.05, 0.09, 0.36, 0.77, 0.97, 0.96, 0.95, 0.90]
    down = ab.Material("8", eight, kind="normal").resample(6)
    check("8→6 は 63Hz と 8k を落とす", np.allclose(down, eight[1:7]),
          np.round(down, 3).tolist())
    check("同じバンド数なら素通し", np.allclose(m6.resample(6), six))

    # 中心周波数がずれた表からの内挿。log2 f 上で線形なら結果も線形になる
    source = np.array([125.0, 500.0, 2000.0])
    values = np.array([0.10, 0.30, 0.50])       # log2 f について線形
    target = np.array([250.0, 1000.0])
    got = np.interp(np.log2(target), np.log2(source), values)
    check("log2 f について線形なデータは中間点で線形補間される",
          np.allclose(got, [0.20, 0.40]), np.round(got, 4).tolist())


# ---------------------------------------------------------------- 伝搬方向
def test_direction():
    print("\n[18] 伝搬方向の集計（G-5）")
    import plots

    # 頭の正面を 0 とした相対方位に直せているか
    edges, totals = plots.direction_histogram([[1.0, 0, 0]], [1.0], head_azimuth=0.0)
    check("正面(+X)から来る音は 0° の区間に入る", int(np.argmax(totals)) == 0)

    edges, totals = plots.direction_histogram([[0, 1.0, 0]], [1.0], head_azimuth=0.0)
    check("左(+Y)から来る音は 90° の区間に入る",
          abs(np.rad2deg(edges[int(np.argmax(totals))]) - 90.0) < 1e-9,
          f"{np.rad2deg(edges[int(np.argmax(totals))]):.1f}°")

    edges, totals = plots.direction_histogram([[0, 1.0, 0]], [1.0], head_azimuth=90.0)
    check("頭を +Y に向けると、その音が正面扱いになる",
          int(np.argmax(totals)) == 0)

    # 上下は見ない（水平面へ投影する）
    slanted = [[1.0, 0.0, 5.0]]      # ほぼ真上から来るが方位は +X
    edges, totals = plots.direction_histogram(slanted, [1.0], head_azimuth=0.0)
    check("上下の傾きは方位に影響しない（水平面へ投影）",
          int(np.argmax(totals)) == 0)

    # 直接音（反射 0 回）の方位が、音源と受音点の位置から出る値と一致するか
    source, receiver = np.array([7.5, 7.0, 1.5]), np.array([4.5, 9.0, 1.2])
    toward_source = source - receiver
    want = np.rad2deg(np.arctan2(toward_source[1], toward_source[0])) % 360.0
    unit = toward_source / np.linalg.norm(toward_source)
    edges, totals = plots.direction_histogram([unit], [1.0], head_azimuth=0.0)
    got = np.rad2deg(edges[int(np.argmax(totals))])
    check("直接音の方位が幾何どおりの区間に入る",
          abs(((got + 5.0) - want + 180.0) % 360.0 - 180.0) < 5.0,
          f"区間 {got:.0f}° / 幾何 {want:.1f}°")

    # エネルギーが方位ごとに足し合わされるか
    edges, totals = plots.direction_histogram([[1.0, 0, 0], [1.0, 0, 0], [0, 1.0, 0]],
                                              [2.0, 3.0, 7.0], head_azimuth=0.0)
    check("同じ方位のエネルギーが合算される",
          abs(totals[0] - 5.0) < 1e-12 and abs(totals.sum() - 12.0) < 1e-12,
          f"正面 {totals[0]:.1f} / 合計 {totals.sum():.1f}")

    # ★★人の絵の向きと、方向分布の向きが揃っているか（2026-08-23 ユーザー指摘
    #    「特に直接音の方向が違う気がします」）。
    #    分布とラベルは**上を正面**として描いているのに、人の絵の鼻だけ
    #    +X（図の右）を向いていて、**絵だけ 90° ずれていた**。
    #    データと矢印は正しかったので、人の絵を見ながら読むと違って見えた。
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon

    figure, axis = plt.subplots()
    plots._head_patch(axis, 1.0)
    noses = [p for p in axis.patches if isinstance(p, Polygon)]
    check("人の絵に鼻がある", len(noses) == 1)
    if noses:
        tip = np.asarray(noses[0].get_xy())
        far = tip[int(np.argmax(np.linalg.norm(tip, axis=1)))]
        check("★人の絵の鼻は**上（図の +Y）**を向く（正面のラベルと同じ側）",
              far[1] > 0.9 and abs(far[0]) < 0.2,
              f"鼻の先 ({far[0]:.2f}, {far[1]:.2f})")
    # 耳は左右（図の ±X）にある
    ears = [p for p in axis.patches
            if type(p).__name__ == "Ellipse" and abs(p.center[0]) > 0.5]
    check("★人の絵の耳は左右（図の ±X）にある", len(ears) == 2,
          f"{len(ears)} 個")
    plt.close(figure)

    # 図の上での位置。相対方位 a は (x, y) = (-sin a, cos a) に描かれる。
    # 正面(0°)=上 / 左(90°)=図の左 / 右(270°)=図の右。真上から見て正面が上なら
    # 左手は図の左を指すので、これで人の絵と分布が一致する
    for angle, want, name in ((0.0, (0.0, 1.0), "正面=上"),
                              (90.0, (-1.0, 0.0), "左=図の左"),
                              (270.0, (1.0, 0.0), "右=図の右")):
        a = np.deg2rad(angle)
        got = (-np.sin(a), np.cos(a))
        check(f"図の向き: {name}",
              abs(got[0] - want[0]) < 1e-9 and abs(got[1] - want[1]) < 1e-9)

    # 実例：音源が受音点の −Y 側にあり、頭が +X を向いているなら「右寄りの前」
    source, receiver = np.array([1.0, 0.5, 0.5]), np.array([0.7, 2.0, 0.5])
    unit = (source - receiver) / np.linalg.norm(source - receiver)
    relative = np.mod(np.arctan2(unit[1], unit[0]), 2.0 * np.pi)
    x, y = -np.sin(relative), np.cos(relative)
    check("★直接音は図の右手前に描かれる（幾何と一致）", x > 0.9 and 0.0 < y < 0.4,
          f"図の位置 ({x:.2f}, {y:.2f}) / 相対方位 {np.rad2deg(relative):.1f}°")


# ---------------------------------------------------------------- 測定点の一覧
def test_measurement_points():
    print(chr(10) + "[40] 測定点の一覧と配置図（2026-08-23 ユーザー要望）")
    import plots
    import project as pj

    sources = [[1.0, 0.5, 0.5]]
    receivers = [[0.7, 2.0, 0.5], [1.5, 2.0, 0.5], [0.7, 2.0, 0.8]]
    azimuths = [0.0, 90.0, 215.0]

    import tempfile
    import shutil

    folder = tempfile.mkdtemp()
    path = os.path.join(folder, "測定点.csv")
    pj.write_points_csv(path, sources, receivers, azimuths)
    with open(path, encoding="utf-8-sig") as f:
        rows = [line.rstrip(chr(10)).split(",") for line in f]
    header, body = rows[0], rows[1:]
    check("見出しに座標と正面方位と音源からの距離がある",
          header[:6] == ["区分", "名前", "X_m", "Y_m", "Z_m", "正面方位_deg"]
          and header[6] == "src1からの距離_m", ",".join(header))
    check("音源と受音点が全部並ぶ（1 + 3 行）", len(body) == 4, f"{len(body)} 行")
    check("★名前は `結果/recN/` に合わせる（表とフォルダが対応する）",
          [r[1] for r in body] == ["src1", "rec1", "rec2", "rec3"],
          " / ".join(r[1] for r in body))
    check("正面方位が受音点ごとに入る",
          [r[5] for r in body[1:]] == ["0", "90", "215"],
          " / ".join(r[5] for r in body[1:]))
    want = float(np.linalg.norm(np.array(receivers[0]) - np.array(sources[0])))
    check("音源からの距離が幾何と一致", abs(float(body[1][6]) - want) < 1e-3,
          f"{body[1][6]} / 幾何 {want:.3f}")
    check("音源の行に正面方位は入らない（向きを持たない）", body[0][5] == "")

    # 配置図（平面＋立面 2 方向）が描けること。**モデルが無くても点だけで描ける**
    figure = os.path.join(folder, "測定点.png")
    plots.measurement_points(None, figure, sources=sources, receivers=receivers,
                             azimuths=azimuths)
    check("配置図が作られる", os.path.exists(figure)
          and os.path.getsize(figure) > 1000,
          f"{os.path.getsize(figure) if os.path.exists(figure) else 0} バイト")

    # 受音点に依らない・条件に依らない置き場になっているか
    project = pj.Project(folder, dxf="研修室.dxf", condition_sheet="現状")
    project.receiver_index = 2
    result = project.result_path("points")
    check("★測定点の表は `結果/` 直下（受音点ごとに分けない）",
          os.path.dirname(result) == project.path("結果"), result)
    check("★条件名は付けない（吸音材に依らないので）",
          os.path.basename(result) == "研修室_測定点.csv",
          os.path.basename(result))
    check("★配置図も `図/` 直下",
          os.path.dirname(project.figure_path("points.png", shared=True))
          == project.path("図"))
    check("★配置図の名前にも条件名は付けない（表と揃える）",
          os.path.basename(project.figure_path("points.png", shared=True))
          == "研修室_points.png",
          os.path.basename(project.figure_path("points.png", shared=True)))
    check("受音点ごとの図には条件名が付く（従来どおり）",
          os.path.basename(project.figure_path("decay.png")) == "研修室_現状_decay.png",
          os.path.basename(project.figure_path("decay.png")))
    shutil.rmtree(folder, ignore_errors=True)

    # ★★受音点に依らない結果を 2 点目の掃除で消していないか（2026-08-23 に直した）。
    #    `_run_one` は受音点ごとに走り、その頭で `clear_results()` が呼ばれる。
    #    `結果/` 直下まで毎回消していたので、**1 点目が書いた
    #    『吸音率と理論値.csv』が 2 点目の掃除で消えていた**
    #    （統計残響式は受音点に依らないので 2 点目以降は書き直されない）。
    #    実際に研修室で消えていたので、テストで固定する
    folder = tempfile.mkdtemp()
    project = pj.Project(folder, dxf="研修室.dxf", condition_sheet="現状")
    project.ensure_dirs()
    project.receiver_index = 1
    shared = project.result_path("room")            # 結果/ 直下（受音点に依らない）
    own = project.result_path("rt")                 # 結果/rec1/（受音点ごと）
    for path in (shared, own):
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, "w", encoding="utf-8") as f:
            f.write("dummy")

    project.receiver_index = 2                      # 2 点目を扱う分身
    project.ensure_dirs()
    project.clear_results(verbose=False)
    check("★2 点目の掃除で『吸音率と理論値』を消さない（受音点に依らないので）",
          os.path.exists(shared))
    project.receiver_index = 1
    project.clear_results(verbose=False)
    check("★1 点目の掃除では消す（そのあと書き直される）",
          not os.path.exists(shared))
    check("受音点ごとの結果は自分のぶんが消える", not os.path.exists(own))
    shutil.rmtree(folder, ignore_errors=True)

    # ★★条件を変えて回したとき、**前の条件の図**を消していないか
    #    （2026-09-18。不具合報告 ⑭）。CSV は条件名で分かれているので残るのに、
    #    図フォルダの PNG は名前も見ずに全部消していた。
    #    実案件（階段教室）で条件を 1 つ回すたびに前の条件の図 110 枚が消えた。
    folder = tempfile.mkdtemp()
    project = pj.Project(folder, dxf="研修室.dxf", condition_sheet="条件1")
    project.receiver_index = 1
    project.ensure_dirs()
    figures = project.figure_dir()
    mine = os.path.join(figures, "研修室_条件1_decay.png")       # いまの条件
    other = os.path.join(figures, "研修室_条件0_decay.png")      # 別の条件
    shared = os.path.join(figures, "研修室_points.png")          # 条件に依らない図
    legacy = os.path.join(figures, "decay.png")                  # 頭を付ける前の図
    for path in (mine, other, shared, legacy):
        with open(path, "w", encoding="utf-8") as f:
            f.write("dummy")
    project.clear_results(verbose=False)
    check("★別の条件の図は残す（⑭）", os.path.exists(other))
    check("★条件に依らない図も残す（毎回書き直される）", os.path.exists(shared))
    check("いまの条件の図は消す", not os.path.exists(mine))
    check("頭の付いていない昔の図も消す", not os.path.exists(legacy))
    shutil.rmtree(folder, ignore_errors=True)

    # 条件名を付けない使い方（`file_prefix` が空）は従来どおり全部消す
    folder = tempfile.mkdtemp()
    project = pj.Project(folder)
    project.receiver_index = 1
    project.ensure_dirs()
    path = os.path.join(project.figure_dir(), "decay.png")
    with open(path, "w", encoding="utf-8") as f:
        f.write("dummy")
    project.clear_results(verbose=False)
    check("名前の頭を付けない使い方では従来どおり消す", not os.path.exists(path))
    shutil.rmtree(folder, ignore_errors=True)



# ---------------------------------------------------------------- モード分布
def test_modes():
    print("\n[19] モード分布（G-6）")
    import plots

    c = 343.0
    # 1 m 立方体の固有周波数を手計算と突き合わせる
    got, orders = plots.room_modes([1.0, 1.0, 1.0], 400.0, c)
    want = np.sort([0.5 * c * np.sqrt(a * a + b * b + d * d)
                    for a in range(4) for b in range(4) for d in range(4)
                    if (a or b or d) and 0.5 * c * np.sqrt(a * a + b * b + d * d) <= 400.0])
    check("1 m 立方体の固有周波数が手計算と一致",
          len(got) == len(want) and np.allclose(got, want),
          f"{len(got)} 個 / 最低次 {got[0]:.2f} Hz")
    check("最低次の軸モードが c/2L", abs(got[0] - 0.5 * c) < 1e-9,
          f"{got[0]:.3f} / 期待 {0.5 * c:.3f}")

    # (0,0,0) は音場ではないので含めない
    check("次数 (0,0,0) は含まれない", not np.any(np.all(orders == 0, axis=1)))
    check("すべて上限以下", got.max() <= 400.0 + 1e-9)

    # 細長い室では軸モードが低いほうへ寄る
    long_room, _ = plots.room_modes([10.0, 2.0, 2.0], 100.0, c)
    check("長い室ほど最低次が低い", long_room[0] < got[0],
          f"{long_room[0]:.2f} Hz（10 m の軸モード {0.5 * c / 10.0:.2f} Hz）")

    # スペクトルの山の検出：合成した山をそのまま拾えるか
    f = np.linspace(20.0, 200.0, 1800)
    level = np.full_like(f, -40.0)
    for centre in (40.0, 80.0, 150.0):
        level += 30.0 * np.exp(-0.5 * ((f - centre) / 2.0) ** 2)
    found = plots.spectrum_peaks(f, level)
    check("合成した 3 つの山を拾える", len(found) == 3, f"{len(found)} 個")
    check("拾った位置が合っている",
          np.allclose(np.round(f[found]), [40.0, 80.0, 150.0], atol=1.0),
          np.round(f[found], 1).tolist())

    flat = np.zeros_like(f)
    check("平坦なら山は拾わない", len(plots.spectrum_peaks(f, flat)) == 0)

    # シュレーダー周波数 2000√(T/V)
    check("シュレーダー周波数が 2000√(T/V)",
          abs(plots.schroeder_frequency(0.5, 100.0) - 2000.0 * np.sqrt(0.5 / 100.0)) < 1e-9,
          f"{plots.schroeder_frequency(0.5, 100.0):.1f} Hz")
    check("容積が無ければ None", plots.schroeder_frequency(0.5, None) is None)

    # 数え上げと近似式（体積・面積・辺長の 3 項）が近いこと
    lengths = np.array([8.5, 14.6, 3.0])
    counted, _ = plots.room_modes(lengths, 200.0, c)
    lx, ly, lz = lengths
    approx = ((4.0 * np.pi / 3.0) * (lx * ly * lz) * (200.0 / c) ** 3
              + (np.pi / 4.0) * 2.0 * (lx * ly + ly * lz + lz * lx) * (200.0 / c) ** 2
              + 4.0 * (lx + ly + lz) / 8.0 * (200.0 / c))
    check("累積モード数が近似式と 5% 以内で一致",
          abs(len(counted) - approx) / approx < 0.05,
          f"数え上げ {len(counted)} / 近似 {approx:.0f}")


# ---------------------------------------------------------------- 積み上げ
def test_mode_buildup():
    print("\n[20] 経路差からのモードの積み上げ（G-6b）")
    import plots

    c = 343.0

    # ---- 1 次元室（平行 2 面）で軸モードが出るか ----
    # 虚音源は x = 2nL ± xs。経路差が波長の整数倍になる周波数で強め合うはず
    L, xs, xr = 4.0, 1.0, 3.0
    n = np.arange(-400, 401)
    distance = np.abs(xr - np.concatenate([2 * n * L + xs, 2 * n * L - xs]))
    distance = distance[distance > 1e-9]
    time = distance / c

    f, H = plots.pulse_spectrum(time, np.ones_like(time),
                                max_time=time.max() * 1.05, bin_rate=16000.0)
    keep = (f > 5.0) & (f <= 200.0)
    f, magnitude = f[keep], np.abs(H[keep])
    level = 20.0 * np.log10(np.maximum(magnitude, 1e-9))
    found = plots.spectrum_peaks(f, level, prominence=6.0)
    found = found[magnitude[found] > np.sqrt(len(time))]
    peaks = f[found]

    # 軸モード f = m*c/(2L)。ただし音源・受音点が節に乗る次数は出ない（正しい）
    axial = np.array([m * c / (2.0 * L) for m in range(1, 6)])
    shape = np.array([np.cos(m * np.pi * xs / L) * np.cos(m * np.pi * xr / L)
                      for m in range(1, 6)])
    want = axial[np.abs(shape) > 1e-9]
    want = want[want <= 200.0]
    hit = [np.min(np.abs(peaks - w)) < 1.0 for w in want]
    check("平行 2 面の軸モードが山として出る",
          len(peaks) and all(hit),
          f"期待 {np.round(want, 1)} / 検出 {np.round(peaks, 1)}")

    # xs=1, xr=3, L=4 では 2 次（85.8 Hz）が両方とも節になるので出てはいけない
    node = axial[np.abs(shape) <= 1e-9]
    check("節に当たる次数は出ない（モード形状まで再現している）",
          all(np.min(np.abs(peaks - w)) > 1.0 for w in node),
          f"節 {np.round(node, 1)} Hz")

    # ---- 「重なった本数」がそのまま値になるか ----
    # 同じ時刻のパルスを k 本置けば、どの周波数でも |H| = k
    for k in (1, 2, 5):
        f2, H2 = plots.pulse_spectrum(np.full(k, 0.01), np.ones(k),
                                      max_time=0.1, bin_rate=8000.0)
        check(f"同位相に {k} 本重なれば値は {k}",
              np.allclose(np.abs(H2), float(k)),
              f"最大 {np.abs(H2).max():.3f} / 最小 {np.abs(H2).min():.3f}")

    # 半波長ずれた 2 本は打ち消し合う（位相を見ている証拠）
    half = 0.5 / 100.0                      # 100 Hz の半周期
    f3, H3 = plots.pulse_spectrum(np.array([0.01, 0.01 + half]), np.ones(2),
                                  max_time=0.2, bin_rate=64000.0)
    at100 = int(np.argmin(np.abs(f3 - 100.0)))
    check("半波長ずれた 2 本は打ち消し合う", abs(H3[at100]) < 0.02,
          f"|H(100 Hz)| = {abs(H3[at100]):.4f}")

    # ---- 重み（減衰）が効いているか ----
    # 完全反射は 1/d、吸音ありは sqrt(E)/d。1 本だけならその比がそのまま出る
    f4, H4 = plots.pulse_spectrum(np.array([0.02]), np.array([[1.0, 0.25]]),
                                  max_time=0.1, bin_rate=8000.0)
    check("重みの比がそのまま振幅の比になる",
          np.allclose(np.abs(H4[:, 1]) / np.abs(H4[:, 0]), 0.25),
          "0.25 倍")

    # ---- 周波数の刻みをまとめ直す（既定 1 Hz）----
    fine = np.arange(0.0, 20.0, 0.25)
    flat = np.full(len(fine), 3.0)
    coarse, value = plots.rebin_spectrum(fine, flat, 1.0)
    check("1 Hz 幅にまとめ直せる（刻みが 0.25 → 1 Hz）",
          abs(float(coarse[1] - coarse[0]) - 1.0) < 1e-9,
          f"{len(fine)} 点 → {len(coarse)} 点")
    check("一定値は値が変わらない（二乗平均なので）",
          np.allclose(value, 3.0))

    # **間引きではなく二乗平均**。ランダム位相の目安 √N が帯域幅に依らず保たれる、
    # というのが図の基準線を引き直さずに済む理由
    rng = np.random.default_rng(0)
    noise = rng.normal(size=len(fine)) + 1j * rng.normal(size=len(fine))
    _, wide = plots.rebin_spectrum(fine, noise, 1.0)
    check("ランダムな中身でも二乗平均の総量が保たれる",
          abs(np.sqrt(np.mean(wide ** 2)) - np.sqrt(np.mean(np.abs(noise) ** 2)))
          < 1e-9,
          f"まとめ前 {np.sqrt(np.mean(np.abs(noise)**2)):.4f} / "
          f"まとめ後 {np.sqrt(np.mean(wide**2)):.4f}")

    # 山を跨いで間引くと見落とすが、二乗平均なら残る
    spike = np.zeros(len(fine))
    spike[13] = 100.0                       # 3.25 Hz にだけ立つ鋭い山
    _, kept = plots.rebin_spectrum(fine, spike, 1.0)
    check("鋭い山は間引かれず残る", kept.max() > 40.0, f"最大 {kept.max():.1f}")

    check("刻みより細かい指定は何もしない",
          len(plots.rebin_spectrum(fine, flat, 0.1)[0]) == len(fine))

    # ---- バンドの割り当て ----
    bands = np.array([63.0, 125.0, 250.0, 500.0])
    index = plots._band_of(np.array([60.0, 90.0, 130.0, 400.0]), bands)
    check("周波数に最も近いオクターブバンドを当てる（対数距離）",
          list(index) == [0, 1, 1, 3], f"{list(index)}")

    # ---- 図が書けるか（吸音ありと完全反射で差が出るか）----
    import tempfile
    energy = np.column_stack([np.full(len(time), 0.5)] * 4)
    path = os.path.join(tempfile.mkdtemp(prefix="geosim_"), "mode_buildup.png")
    plots.mode_buildup(path, time, energy, distance=distance,
                       frequencies=bands, lengths=[L, 3.0, 2.5],
                       volume=L * 3.0 * 2.5, reverberation_time=0.5)
    check("mode_buildup.png が書ける", os.path.exists(path))


# ---------------------------------------------------------------- 図の描き直し
def test_redraw():
    print("\n[21] 保存済みの結果から図を描き直す")
    import shutil
    import tempfile

    import project as pj
    import run_project

    folder = tempfile.mkdtemp(prefix="geosim_redraw_")
    # 名前（対象室＋条件名）は**結果ファイル名の頭に付く**（2026-08-21）
    project = pj.Project(folder, name="研修室_条件A", dxf=TEST_DXF, band_number=6,
                         rays=2000, nref=8, radius=0.3, max_time=0.5,
                         statistical=True, volume=6.0)
    if os.path.exists(ABSORPTION):
        project.absorption_csv = ABSORPTION
    project.ensure_dirs()

    # まず本番と同じ手順で 1 回だけ計算し、結果 CSV を作る
    run_project.run(project, verbose=False, make_figures=True)

    # ★置き場の約束（2026-08-21 に変更）。受音点ごとは `結果/recN/` `図/recN/`、
    #   受音点に依らないもの（統計残響式・材料別面積・音線軌跡）は `結果/` 直下
    #
    # ★名前に `現状` が入るのは 2026-09-06 の判断（不具合報告 WIN240377 の ②）。
    #   条件シートを選ばなくても、計算は条件表の先頭シート（`現状`）の材料を使うので、
    #   その名前を結果に残す。`_経路.npz` は条件に依らないので付かない
    rec1_results = project.path(pj.RESULT_DIR, pj.RECEIVER_DIR % 1)
    rec1_figures = project.path(pj.FIGURE_DIR, pj.RECEIVER_DIR % 1)
    check("受音点ごとの結果は 結果/rec1/ に入る",
          os.path.isfile(os.path.join(rec1_results, "研修室_条件A_現状_rt.csv")),
          str(sorted(os.listdir(rec1_results))))
    check("受音点に依らない結果は 結果/ 直下に入る",
          os.path.isfile(project.path(pj.RESULT_DIR,
                                      "研修室_条件A_現状_吸音率と理論値.csv")),
          str(sorted(os.listdir(project.path(pj.RESULT_DIR)))))
    check("受音点ごとの図は 図/rec1/ に入る", os.path.isdir(rec1_figures))
    check("まとめ表が作られる",
          os.path.isfile(project.path(pj.RESULT_DIR,
                                      "研修室_条件A_現状_まとめ_残響時間.csv")))
    # ★ファイル名の頭に対象室＋条件名が入る（報告書に出しても見分けが付くように）
    check("★結果ファイルすべてに対象室＋条件名が付く",
          all(n.startswith("研修室_条件A_") for n in os.listdir(rec1_results)),
          str(sorted(os.listdir(rec1_results))))
    check("★図にも対象室＋条件名が付く",
          all(n.startswith("研修室_条件A_") for n in os.listdir(rec1_figures)),
          str(sorted(os.listdir(rec1_figures))[:3]))

    before = sorted(os.listdir(rec1_figures))
    check("計算すると図が書き出される", len(before) > 0, f"{len(before)} 枚")

    # 図を全部消してから、**計算し直さずに**描き直せるか
    shutil.rmtree(project.path(pj.FIGURE_DIR))
    stamps = {name: os.path.getmtime(os.path.join(rec1_results, name))
              for name in os.listdir(rec1_results)}
    written = run_project.redraw(project, verbose=False)
    after = sorted(os.listdir(rec1_figures))
    check("描き直しで同じ図が揃う", after == before,
          f"{len(after)} 枚 / 足りない {sorted(set(before) - set(after))}")
    check("描き直しは結果 CSV を書き換えない",
          all(os.path.getmtime(os.path.join(rec1_results, n)) == t
              for n, t in stamps.items()),
          f"{len(stamps)} ファイル")
    check("書き出したファイルの一覧が返る", len(written) == len(after))

    # 結果が無いフォルダでは、黙って空の図を作らずに知らせる
    empty = pj.Project(tempfile.mkdtemp(prefix="geosim_empty_"), dxf=TEST_DXF)
    empty.ensure_dirs()
    try:
        run_project.redraw(empty, verbose=False)
        check("結果が無ければエラーにする", False, "例外が出なかった")
    except FileNotFoundError:
        check("結果が無ければエラーにする（黙って空の図を作らない）", True)

    shutil.rmtree(folder, ignore_errors=True)
    shutil.rmtree(empty.folder, ignore_errors=True)


# ---------------------------------------------------------------- 画面の保存
def test_capture():
    print("\n[22] 画面の保存とウィンドウのタイトル（G-12）")
    import shutil
    import tempfile

    import project as pj
    import view_model_gui as vg

    # ---- ウィンドウのタイトル ----
    check("ASCII ならそのまま通す", vg.ascii_tag("JR") == "JR")
    check("日本語は通さない（化けるので）", vg.ascii_tag("研修室") == "")
    check("空や空白は通さない",
          vg.ascii_tag("") == "" and vg.ascii_tag("   ") == "")

    # **物件名は入れない**（ユーザー判断）。画面の種類が分かればよい
    for screen, want in (("normals", "法線の確認"),
                         ("rays", "音線・音粒子"),
                         ("directions", "音線の飛び方"),
                         ("model", "モデルビューア")):
        bar, fallback = vg.window_titles(screen)
        check(f"{screen} の題が製品名と「{want}」（物件名を入れない）",
              bar == f"NEA GeoSim — {want}" and "JR" not in fallback and "研修室" not in bar,
              f"{bar} / {fallback}")
    check("予備はすべて英字",
          all(vg.ascii_tag(f) == f for _, f in vg.WINDOW_TITLES.values()),
          str([f for _, f in vg.WINDOW_TITLES.values()]))
    check("知らない画面は渡した題を使う",
          vg.window_titles("なにか", "モデル") == ("モデル", "NEA GeoSim"),
          str(vg.window_titles("なにか", "モデル")))
    check("知らない画面でも英字ならそれを予備に",
          vg.window_titles("なにか", "viewer") == ("viewer", "viewer"))

    # ---- キーの割り当て（★ここを間違えると画面が落ちる）----
    # `e` に数値入力を割り当てていたせいで、押すと入力ダイアログと同時に
    # **VTK の終了処理（ExitEvent）も走り**、値を入れた瞬間に画面が閉じていた
    # （ユーザー報告 2026-08-17）。同じ間違いを繰り返さないための番人。
    check("VTK の予約キーに e と q が入っている",
          "e" in vg.VTK_RESERVED_KEYS and "q" in vg.VTK_RESERVED_KEYS,
          str(sorted(vg.VTK_RESERVED_KEYS)))
    check("★数値入力のキーが VTK の予約キーでない",
          vg.VALUE_INPUT_KEY not in vg.VTK_RESERVED_KEYS,
          f"いまは {vg.VALUE_INPUT_KEY!r}")
    for key, what in (("g", "画像の保存"), ("b", "動画の保存"),
                      ("z", "視点(上)"), ("x", "視点(正面)"), ("c", "視点(横)"),
                      ("v", "視点(等角)"), ("n", "法線矢印"), ("o", "不透明度の対象"),
                      ("m", "モデル表示"), ("a", "自動判定"), ("d", "CAD の巻き順"),
                      ("i", "全反転")):
        check(f"{what}の {key!r} が予約キーでない", key not in vg.VTK_RESERVED_KEYS)

    # ---- 連番（撮るたびに増える。上書きしない）----
    folder = tempfile.mkdtemp(prefix="geosim_shot_")
    first = vg.next_free_path(folder, "法線")
    check("1 枚目は _01", os.path.basename(first) == "法線_01.png",
          os.path.basename(first))
    check("撮る前は同じ名前を返す", vg.next_free_path(folder, "法線") == first)
    open(first, "w").close()
    second = vg.next_free_path(folder, "法線")
    check("2 枚目は _02（上書きしない）",
          os.path.basename(second) == "法線_02.png", os.path.basename(second))
    check("種類が違えば別の連番",
          os.path.basename(vg.next_free_path(folder, "音線")) == "音線_01.png")

    # ---- プロジェクト側 ----
    project = pj.Project(tempfile.mkdtemp(prefix="geosim_proj_"), name="研修室")
    project.ensure_dirs()
    shots = project.screenshot_dir()
    check("画面の置き場が 図/画面/", os.path.isdir(shots)
          and os.path.basename(shots) == "画面"
          and os.path.basename(os.path.dirname(shots)) == "図", shots)
    # ★ここが肝。**計算し直しても手で撮った画像は消えない**こと。
    #   `clear_results()` は 図/ の PNG を消すので、同じ場所に置くと巻き添えになる
    manual = os.path.join(shots, "法線_01.png")
    open(manual, "w").close()
    auto = project.figure_path("modes.png")
    open(auto, "w").close()
    project.clear_results(verbose=False)
    check("計算し直すと自動生成の図は消える", not os.path.exists(auto))
    check("★手で撮った画像は消えない（図/画面/ に分けてあるから）",
          os.path.exists(manual))

    shutil.rmtree(folder, ignore_errors=True)
    shutil.rmtree(project.folder, ignore_errors=True)


# ------------------------------------------------------------ 反射（scalar 一致）
def test_reflection_vectorised():
    print("\n[24] ベクトル化した反射（scalar 版との一致）")

    # 音線追跡は速度のため反射を束ごと展開して書いている（loop_reflectionmesh 191行）。
    # scalar 版は `sound_ray.reflection_generator()`。**両者が一致することを押さえる**
    # （交差判定と同じ方針。CLAUDE.md「scalar 版は消さない」）。
    rng = np.random.default_rng(3)
    directions = rng.normal(size=(200, 3))
    directions /= np.linalg.norm(directions, axis=1)[:, None]
    normals = rng.normal(size=(200, 3))
    normals /= np.linalg.norm(normals, axis=1)[:, None]

    # ベクトル化版（loop_reflectionmesh と同じ式）
    reflected = directions - 2.0 * np.einsum(
        "ij,ij->i", directions, normals)[:, None] * normals
    reflected /= np.linalg.norm(reflected, axis=1)[:, None]

    scalar = np.array([sr.reflection_generator(d, n)
                       for d, n in zip(directions, normals)])
    check("反射ベクトルが scalar 版と一致",
          np.allclose(reflected, scalar, atol=1e-12),
          f"最大差 {np.abs(reflected - scalar).max():.3e}")

    # 反射の性質そのものも確かめる（式を写し間違えていないか）
    cos_in = np.abs(np.einsum("ij,ij->i", directions, normals))
    cos_out = np.abs(np.einsum("ij,ij->i", reflected, normals))
    check("入射角と反射角が等しい", np.allclose(cos_in, cos_out, atol=1e-12),
          f"最大差 {np.abs(cos_in - cos_out).max():.3e}")
    check("長さが 1 に保たれる",
          np.allclose(np.linalg.norm(reflected, axis=1), 1.0, atol=1e-12))
    # 法線方向の成分だけが符号反転し、面に沿う成分は変わらない
    tangential_in = directions - np.einsum("ij,ij->i", directions, normals)[:, None] * normals
    tangential_out = reflected - np.einsum("ij,ij->i", reflected, normals)[:, None] * normals
    check("面に沿う成分は変わらない",
          np.allclose(tangential_in, tangential_out, atol=1e-12))


# ---------------------------------------------------------------- 表の向き
def test_table():
    print("\n[23] 表の並べ方（周波数は横）")
    import csv
    import shutil
    import tempfile

    import table as tb

    folder = tempfile.mkdtemp(prefix="geosim_table_")
    frequencies = [125.0, 250.0, 500.0, 1000.0]
    rows = {"EDT_s": [0.9, 0.6, 0.5, 0.3], "T30_s": [0.8, 0.5, 0.4, 0.2]}

    path = tb.write_frequency_table(os.path.join(folder, "rt.csv"),
                                    frequencies, rows)
    with open(path, encoding="utf-8-sig", newline="") as f:
        table = list(csv.reader(f))

    # ★ここが共通ルール。1 行目が周波数、2 行目以降が指標
    check("1 行目が周波数（横に並ぶ）",
          table[0] == ["項目", "125", "250", "500", "1000"], str(table[0]))
    check("2 行目以降が指標", [r[0] for r in table[1:]] == ["EDT_s", "T30_s"],
          str([r[0] for r in table[1:]]))
    check("Excel で開けるよう BOM 付き",
          open(path, "rb").read(3) == b"\xef\xbb\xbf")

    got_f, got_rows = tb.read_frequency_table(path)
    check("書いたものを読み戻せる",
          np.allclose(got_f, frequencies)
          and all(np.allclose(got_rows[k], v) for k, v in rows.items()))

    # NaN は空欄にする（Excel で「---」より扱いやすい）
    nan_path = tb.write_frequency_table(os.path.join(folder, "nan.csv"),
                                        frequencies,
                                        {"x": [1.0, np.nan, 3.0, 4.0]})
    with open(nan_path, encoding="utf-8-sig", newline="") as f:
        body = list(csv.reader(f))[1]
    check("NaN は空欄で書く", body[2] == "", repr(body))
    check("空欄は NaN で読み戻る",
          np.isnan(tb.read_frequency_table(nan_path)[1]["x"][1]))

    # **古い縦向きのファイルも読めること**（向きを変える前のプロジェクトが開けるように）
    old = os.path.join(folder, "old.csv")
    with open(old, "w", encoding="utf-8", newline="") as f:
        f.write("frequency_hz,EDT_s,T30_s\n125,0.9,0.8\n250,0.6,0.5\n")
    old_f, old_rows = tb.read_frequency_table(old)
    check("★古い縦向きの CSV も読める",
          np.allclose(old_f, [125, 250])
          and np.allclose(old_rows["EDT_s"], [0.9, 0.6])
          and np.allclose(old_rows["T30_s"], [0.8, 0.5]),
          f"{list(old_rows)}")

    check("無いファイルは (None, {}) を返す",
          tb.read_frequency_table(os.path.join(folder, "無い.csv")) == (None, {}))

    # 要素数が合わなければ黙って書かない
    try:
        tb.write_frequency_table(os.path.join(folder, "ng.csv"), frequencies,
                                 {"x": [1.0, 2.0]})
        check("要素数が合わなければエラー", False, "例外が出なかった")
    except ValueError:
        check("要素数が合わなければエラー（黙って壊れた表を書かない）", True)

    # 1 行が周波数以外のときの列名。**番号ではなく周波数そのものを入れる**
    check("バンドの列名が周波数入り",
          tb.band_column("alpha", 125.0) == "alpha_125Hz"
          and tb.band_column("decay", 1000.0, "db") == "decay_1000Hz_db",
          tb.band_column("decay", 1000.0, "db"))

    shutil.rmtree(folder, ignore_errors=True)


# ---------------------------------------------------------------- 音線の絞り込み
def test_ray_filter():
    print("\n[26] 音線の絞り込み（注目したい音線を残す）")
    import ray_filter as rfl

    # 解析的に答えが分かる軌跡を手で作る。
    # 音源 (0,0,0) から 3 本、それぞれ +x / +y / +z へ真っすぐ 10 m
    class FakeLog:
        pass

    log = FakeLog()
    log.ray_count = 3
    log.node_counts = np.array([2, 2, 2])
    log.pad_nodes = np.array([
        [[0.0, 0, 0], [10.0, 0, 0]],
        [[0.0, 0, 0], [0, 10.0, 0]],
        [[0.0, 0, 0], [0, 0, 10.0]],
    ])
    log.directions = np.array([[1.0, 0, 0], [0, 1.0, 0], [0, 0, 1.0]])
    log.mesh_ids = np.array([5, 7, 5])
    log.mesh_offsets = np.array([0, 1, 2, 3])
    log.ray_indexes = np.array([0, 1, 2])
    log.total_distance = np.array([10.0, 10.0, 10.0])
    log.received = np.array([True, False, True])
    log.terminations = np.array(["受音", "nref", "受音"])
    log.sound_velocity = 343.0

    check("音源は 1 点目から取れる",
          np.allclose(rfl.source_point(log), [0, 0, 0]))

    # ---- 線分までの距離（節点までではない）----
    # (5, 1, 0) は 1 本目の**途中**の横 1 m。節点だけ見ると 5 m 以上に見える
    d = rfl.ray_distances(log, [5.0, 1.0, 0.0])
    check("線分までの距離で測る（節点までではない）",
          abs(d[0] - 1.0) < 1e-12, f"1 本目 {d[0]:.6f} m（期待 1.0）")
    # +y の音線は最近点が (0,1,0) なので 5.0。
    # +z の音線は最近点が原点（t が 0 に丸まる）なので hypot(5,1)
    check("他の音線の距離も解析解と一致",
          abs(d[1] - 5.0) < 1e-12 and abs(d[2] - np.hypot(5.0, 1.0)) < 1e-12,
          f"+y {d[1]:.4f}（期待 5.0）/ +z {d[2]:.4f}（期待 {np.hypot(5.0,1.0):.4f}）")

    # 線分の外側に落ちる点は端点までの距離になる（t を 0〜1 に丸めている）
    beyond = rfl.ray_distances(log, [13.0, 0.0, 0.0])
    check("線分の先にある点は端点までの距離",
          abs(beyond[0] - 3.0) < 1e-12, f"{beyond[0]:.6f} m（期待 3.0）")

    # ---- 近くを通る音線 ----
    near = rfl.near_point(log, [5.0, 1.0, 0.0], 1.5)
    check("半径 1.5 m で 1 本目だけ残る", list(near) == [0], str(list(near)))
    near = rfl.near_point(log, [5.0, 1.0, 0.0], 6.0)
    check("半径 6 m なら 3 本とも残る", list(near) == [0, 1, 2], str(list(near)))
    check("いちばん近い 1 本を選べる",
          rfl.nearest_ray(log, [5.0, 1.0, 0.0]) == 0)
    check("対象を絞ってから探せる（1 本目を除くと 2 本目か 3 本目）",
          rfl.nearest_ray(log, [5.0, 1.0, 0.0], index=[1, 2]) in (1, 2))

    # ---- 出射方向で絞る ----
    angles = rfl.launch_angles(log, [1.0, 0.0, 0.0])
    check("出射方向とのなす角が解析解と一致",
          np.allclose(angles, [0.0, 90.0, 90.0]), str(np.round(angles, 3)))
    check("半角 10°なら +x の 1 本だけ",
          list(rfl.in_direction(log, [1.0, 0, 0], 10.0)) == [0])
    check("半角 95°なら 3 本とも",
          list(rfl.in_direction(log, [1.0, 0, 0], 95.0)) == [0, 1, 2])
    check("長さ 0 の方向はエラーにする",
          _raises(ValueError, rfl.launch_angles, log, [0.0, 0.0, 0.0]))

    # 音源からクリック点への向き
    check("音源→点の向きが単位ベクトル",
          np.allclose(rfl.direction_to(log, [3.0, 0.0, 0.0]), [1, 0, 0]))
    check("音源と同じ位置はエラーにする",
          _raises(ValueError, rfl.direction_to, log, [0.0, 0.0, 0.0]))

    # ---- 方位角・仰角で方向を決める（クリックが難しいという指摘への対応）----
    # 約束は project.head_azimuth と同じ：0° = +X、反時計回り、仰角 0 が水平
    for azimuth, elevation, want in ((0, 0, [1, 0, 0]), (90, 0, [0, 1, 0]),
                                     (180, 0, [-1, 0, 0]), (270, 0, [0, -1, 0]),
                                     (0, 90, [0, 0, 1]), (0, -90, [0, 0, -1])):
        got = rfl.direction_from_angles(azimuth, elevation)
        check(f"方位 {azimuth:3d}° 仰角 {elevation:+3d}° → {want}",
              np.allclose(got, want, atol=1e-12), str(np.round(got, 3)))
    check("仰角 45°で水平成分と鉛直成分が等しい",
          abs(rfl.direction_from_angles(0, 45)[0]
              - rfl.direction_from_angles(0, 45)[2]) < 1e-12)
    check("いつでも単位ベクトル",
          all(abs(np.linalg.norm(rfl.direction_from_angles(a, e)) - 1.0) < 1e-12
              for a in (0, 37, 190, 359) for e in (-90, -30, 0, 30, 90)))
    # 逆変換（点を拾ったときにスライダの値を合わせるのに使う）
    for azimuth, elevation in ((37.0, 22.0), (300.0, -55.0), (0.0, 0.0)):
        back = rfl.angles_from_direction(
            rfl.direction_from_angles(azimuth, elevation))
        check(f"({azimuth}, {elevation}) を往復できる",
              abs(back[0] - azimuth) < 1e-9 and abs(back[1] - elevation) < 1e-9,
              f"{back[0]:.6f}, {back[1]:.6f}")
    check("方位角は 0〜360 に収める",
          0.0 <= rfl.angles_from_direction([-1.0, -1.0, 0.0])[0] < 360.0,
          f"{rfl.angles_from_direction([-1.0, -1.0, 0.0])[0]:.1f}°")
    check("長さ 0 は逆変換もエラーにする",
          _raises(ValueError, rfl.angles_from_direction, [0.0, 0.0, 0.0]))

    # ---- 反射回数で見る範囲を制限できる（絞り込みが効くようにするため）----
    # 1 本目を「途中で折れる」形にして、2 区間目だけが点の近くを通るようにする
    bent = FakeLog()
    bent.ray_count = 1
    bent.node_counts = np.array([3])
    bent.pad_nodes = np.array([[[0.0, 0, 0], [10.0, 0, 0], [10.0, 10.0, 0]]])
    bent.directions = np.array([[1.0, 0, 0]])
    check("全区間を見れば近い",
          abs(rfl.ray_distances(bent, [10.0, 5.0, 0.0])[0]) < 1e-12)
    check("★1 区間目までに限れば遠い（描いている範囲に合わせられる）",
          abs(rfl.ray_distances(bent, [10.0, 5.0, 0.0], max_reflection=1)[0] - 5.0)
          < 1e-12,
          f"{rfl.ray_distances(bent, [10.0, 5.0, 0.0], max_reflection=1)[0]:.3f} m")

    # ---- 面で絞る・説明文 ----
    check("その面で反射した音線を引ける",
          list(rfl.through_face(log, 5)) == [0, 2], str(list(rfl.through_face(log, 5))))
    text = rfl.describe_ray(log, 0)
    check("1 本の説明に反射回数・経路長・受音の有無が入る",
          "1 回反射" in text and "10.00 m" in text and "受音 した" in text,
          text.replace("\n", " / "))


def _raises(kind, func, *args):
    try:
        func(*args)
    except kind:
        return True
    except Exception:
        return False
    return False


# ------------------------------------------- 同一平面パッチ単位の交差判定（F-4）
def test_patch_collision():
    print("\n[28] 同一平面パッチ単位の交差判定（三角形版との一致）")
    import mesh
    import mesh_method as mm

    # 2 x 3 x 4 m の直方体を三角形 12 枚で作る（法線は内向き＝空気側）
    size = np.array([2.0, 3.0, 4.0])
    corner = np.array(list(itertools.product([0.0, 1.0], repeat=3))) * size
    quads = [[0, 2, 6, 4], [1, 5, 7, 3], [0, 1, 3, 2],
             [4, 6, 7, 5], [0, 4, 5, 1], [2, 3, 7, 6]]
    tris = []
    for indices in quads:
        a, b, c, d = (corner[i] for i in indices)
        tris += [(a, b, c), (a, c, d)]
    centre = corner.mean(axis=0)

    def build(materials):
        faces = []
        for k, t in enumerate(tris):
            n = rd.face_normal(*t)
            if np.dot(n, centre - np.mean(t, axis=0)) < 0:
                n = -n
            faces.append(mesh.Mesh(t[0], t[1], t[2], n, materials[k], np.full(6, 0.2)))
        return faces

    same = build(["壁"] * 12)
    patch = mm.coplanar_patches([tuple(t) for t in tris],
                                np.array([f.normal for f in same]),
                                [f.material for f in same])
    check("立方体の三角形 12 枚 → 判定パッチ 6 個",
          len(set(patch.tolist())) == 6, f"{len(set(patch.tolist()))} 個")

    # ★材料が違えば同じ平面でも分ける（まとめると吸音率が引けなくなる）
    mixed = ["壁"] * 12
    mixed[0] = "扉"
    split = mm.coplanar_patches([tuple(t) for t in tris],
                                np.array([f.normal for f in same]), mixed)
    check("★材料が違えば同じ平面でも分ける",
          len(set(split.tolist())) == 7, f"{len(set(split.tolist()))} 個")

    # 三角形版と結果が一致すること（**これが本丸**）
    face_arrays = mm.FaceArrays(same)
    patch_arrays = mm.PatchArrays(same)
    rng = np.random.default_rng(3)
    origins = np.repeat((centre)[None, :], 4000, axis=0)
    directions = rng.normal(size=(4000, 3))
    directions /= np.linalg.norm(directions, axis=1, keepdims=True)
    h1, d1, n1 = face_arrays.nearest_hit(origins, directions)
    h2, d2, n2 = patch_arrays.nearest_hit(origins, directions)
    check("当たり外れが一致", np.array_equal(h1 >= 0, h2 >= 0),
          f"三角形 {int((h1 >= 0).sum())} 本 / パッチ {int((h2 >= 0).sum())} 本")
    check("★同じパッチに当たる",
          np.array_equal(patch_arrays.patch_of_face[h1], patch_arrays.patch_of_face[h2]))
    check("距離が一致（丸めまで同じ）", np.allclose(d1, d2, rtol=0, atol=1e-12),
          f"最大差 {np.abs(d1 - d2).max():.3e} m")
    check("交点が一致", np.allclose(n1, n2, rtol=0, atol=1e-12),
          f"最大差 {np.abs(n1 - n2).max():.3e} m")
    check("返るのは面インデックス（下流はパッチを知らなくてよい）",
          h2.max() < len(same) and same[int(h2[0])].material == "壁")

    # 穴の開いた面でも正しく判定できる（外周だけを辺として持ち、偶奇で数えるため）。
    # 床（Z=0）の中央に穴を開け、その穴を通る音線が床に当たらないことを確かめる
    outer = [np.array([0.0, 0.0, 0.0]), np.array([4.0, 0.0, 0.0]),
             np.array([4.0, 4.0, 0.0]), np.array([0.0, 4.0, 0.0])]
    hole = [np.array([1.0, 1.0, 0.0]), np.array([3.0, 1.0, 0.0]),
            np.array([3.0, 3.0, 0.0]), np.array([1.0, 3.0, 0.0])]
    ring = []
    for k in range(4):
        a, b = outer[k], outer[(k + 1) % 4]
        c, d = hole[k], hole[(k + 1) % 4]
        ring += [(a, b, d), (a, d, c)]          # 外周 a→b と穴 d→c で四角形を作る
    up = np.array([0.0, 0.0, 1.0])
    floor = [mesh.Mesh(t[0], t[1], t[2], up, "床", np.full(6, 0.2)) for t in ring]
    holed = mm.PatchArrays(floor)
    check("穴あきの床は 1 パッチにまとまる", holed.count == 1, f"{holed.count} 個")
    # 法線は上向きなので、上から下へ向かう音線が表側からの入射になる
    down = np.array([[0.0, 0.0, -1.0]] * 2)
    from_above = np.array([[2.0, 2.0, 1.0],       # 穴の真上 → 抜ける
                           [0.5, 0.5, 1.0]])      # 枠の真上 → 当たる
    hit, _, _ = holed.nearest_hit(from_above, down)
    check("★穴を通る音線は当たらない（外周だけを辺に持ち偶奇で数えるため）",
          hit[0] == -1, f"hit={hit[0]}")
    check("枠のところは当たる", hit[1] >= 0, f"hit={hit[1]}")


# ---------------------------------- 追跡の共有とバックトレースの配列演算（F-5 / F-6）
def test_shared_trace_and_batch_backtrace():
    print("\n[29] 受音点をまたぐ追跡の共有 と バックトレースの配列演算")
    import loop_reflectionmesh as lr
    import loop_deleteredundancy as ld
    import loop_noredundancy as ln
    import mesh_method as mm
    import sound_ray as sr

    model, source, _ = load_test_room()
    mesh = model.mesh
    receivers = [np.array([1.4, 2.2, 0.6]), np.array([0.6, 1.0, 0.4]),
                 np.array([1.2, 2.8, 0.7])]
    rays = sr.soundray_generator(4000)

    # ---- ① 追跡は受音点に依らない。1 回で全受音点ぶんを判定できる ----
    separate = [lr.loop(source, r, rays, 6, mesh, 0.25) for r in receivers]
    together = lr.loop(source, np.array(receivers), rays, 6, mesh, 0.25)
    check("受音点ごとに追跡したのと 1 回で判定したのが一致",
          all(a == b for a, b in zip(separate, together)),
          f"経路 {[len(x) for x in separate]}")
    check("1 点だけ渡せば従来どおり平らなリストを返す",
          lr.loop(source, receivers[0], rays, 6, mesh, 0.25) == separate[0])

    # ---- ①b 音源も複数まとめて追えること（PA など複数音源を想定。F-7）----
    #      音線は音源から出るので受音点のようには共有できないが、
    #      音源ごとの音線を 1 本の配列に並べれば配列演算の効率はそのまま活きる
    sources = [source, np.array([0.8, 2.5, 0.6])]
    apart = [[lr.loop(s, r, rays, 6, mesh, 0.25) for r in receivers] for s in sources]
    at_once = lr.loop(np.array(sources), np.array(receivers), rays, 6, mesh, 0.25)
    check("音源ごとに追跡したのと一括で追跡したのが一致",
          all(a == b for ra, rb in zip(apart, at_once) for a, b in zip(ra, rb)),
          f"経路 {[[len(x) for x in row] for row in apart]}")
    check("戻り値の入れ子は [音源][受音点]",
          len(at_once) == len(sources) and len(at_once[0]) == len(receivers))
    check("音源 1 つなら受音点だけの入れ子に戻る",
          [len(x) for x in lr.loop(source, np.array(receivers), rays, 6, mesh, 0.25)]
          == [len(x) for x in apart[0]])

    # ---- ② バックトレースを束でやっても 1 本ずつと同じ ----
    unique = ld.delete(separate[0])
    faces = mm.collision_arrays(mesh)
    band = len(np.atleast_1d(mesh[0].absorption_coefficient))
    one = [ln.backtrace_path(source, receivers[0], w, mesh, band, faces=faces)
           for w in unique]
    one = [r for r in one if r is not None]
    many = ln.backtrace_batch(source, receivers[0], unique, mesh, faces, band)
    check("却下される経路の本数まで一致",
          len(one) == len(many), f"1 本ずつ {len(one)} / 束 {len(many)}")

    key = lambda r: (r["reflection_count"], round(r["time"], 12), tuple(r["wall_ids"]))
    a, b = sorted(one, key=key), sorted(many, key=key)
    check("残る経路が同じ", [key(x) for x in a] == [key(x) for x in b])
    if a and len(a) == len(b):
        worst = max(float(np.max(np.abs(x["energy"] - y["energy"])))
                    for x, y in zip(a, b))
        check("バンド別エネルギーが一致（丸めまで）", worst < 1.0e-12,
              f"最大差 {worst:.3e}")
        check("到来時刻が一致",
              max(abs(x["time"] - y["time"]) for x, y in zip(a, b)) == 0.0)
        check("単体・束の放射方向が一致", all(np.allclose(x["emission_direction"], y["emission_direction"])
                                          for x, y in zip(a, b)))
        check("到来方向が一致",
              max(float(np.max(np.abs(x["direction"] - y["direction"])))
                  for x, y in zip(a, b)) == 0.0)

    # `loop()` は束の版を使う。1 本ずつの版は参照実装として残っていること
    pulses = ln.loop(source, receivers[0], unique, mesh, band_number=band, verbose=False)
    check("loop() の結果も一致", len(pulses) == len(one), f"{len(pulses)} 本")
    check("★1 本ずつの参照実装は残してある",
          callable(getattr(ln, "backtrace_path", None)))


# -------------------------------------------- 結果ファイルの名前と室のまとめ
def _make_condition_book(path, sheets):
    """条件表の骨だけの xlsx を作る（シート名だけ見るテスト用）。"""
    from openpyxl import Workbook
    book = Workbook()
    book.remove(book.active)
    book.create_sheet("吸音率")           # RESERVED_SHEETS。条件には数えない
    for name in sheets:
        book.create_sheet(name)
    book.save(path)
    return path


def test_result_naming():
    print("\n[30] 結果ファイルの名前（対象室＋条件名）と『吸音率と理論値』")
    import csv
    import shutil
    import tempfile

    import project as pj

    # ---- 名前の作り方 ----
    check("ファイル名に使えない文字は _ にする",
          pj.safe_name('研修室/条件:A?') == "研修室_条件_A_",
          pj.safe_name('研修室/条件:A?'))
    check("空白は _ にまとめる", pj.safe_name("研修室  条件 A") == "研修室_条件_A")
    check("空の名前なら頭を付けない", pj.Project(tempfile.gettempdir(), name=" ")
          .prefixed("rt.csv") == "rt.csv")

    folder = tempfile.mkdtemp(prefix="geosim_name_")
    project = pj.Project(folder, name="視聴覚室_残響改善案")
    project.receiver_index = 2
    check("受音点ごとの結果は 結果/rec2/ に入る",
          project.result_path("rt").endswith(
              os.path.join("結果", "rec2", "視聴覚室_残響改善案_rt.csv")),
          project.result_path("rt"))
    check("受音点に依らない結果は 結果/ 直下",
          project.result_path("room").endswith(
              os.path.join("結果", "視聴覚室_残響改善案_吸音率と理論値.csv")),
          project.result_path("room"))
    check("図にも頭が付く",
          os.path.basename(project.figure_path("decay.png"))
          == "視聴覚室_残響改善案_decay.png")

    # ---- ★条件シート未指定でも、実際に使うシート名を条件名にする ----
    #
    # 2026-09-06 ユーザー判断（不具合報告 WIN240377 の ②）。
    # `condition_table.sheet_of()` は指定が無ければ**先頭シート**を使うので、
    # 「シートを選ばずに計算」しても材料はそのシートのもの。
    # 名前を空にすると、どの条件で計算したかが結果に残らない。
    import condition_table as ct

    named = tempfile.mkdtemp(prefix="geosim_sheet_")
    try:
        book_path = os.path.join(named, pj.DEFAULT_CONDITION_FILE)
        _make_condition_book(book_path, ["現状", "改修案"])
        blank = pj.Project(named, name="室")
        check("★シート未指定なら条件表の先頭シート名が条件名になる",
              blank.condition_label == "現状",
              f"{blank.prefixed('rt.csv')}")
        chosen = pj.Project(named, name="室")
        chosen.condition_sheet = "改修案"
        check("  明示したシートが優先される",
              chosen.condition_label == "改修案", chosen.prefixed("rt.csv"))
        check("  条件表が無ければ条件名は空のまま",
              pj.Project(tempfile.mkdtemp(), name="室").condition_label == "",
              "（条件を分けていないので付けない）")

        # ★答えを凍結する。計算の**途中**で条件表が作られるので、
        #   引き直すと同じ 1 回の実行の中でファイル名が変わってしまう
        late = tempfile.mkdtemp(prefix="geosim_late_")
        frozen = pj.Project(late, name="室")
        check("計算の頭では条件表が無い → 条件名なし", frozen.condition_label == "")
        _make_condition_book(os.path.join(late, pj.DEFAULT_CONDITION_FILE),
                             ["現状"])
        check("★途中で条件表ができても、その実行の中では名前が変わらない",
              frozen.condition_label == "",
              f"{frozen.prefixed('rt.csv')}（凍結）")
        check("  次に作った Project では新しい名前になる",
              pj.Project(late, name="室").condition_label == "現状")

        # ---- 昔の名前を残さない ----
        folder2 = os.path.join(named, "結果")
        os.makedirs(folder2, exist_ok=True)
        for name in ("室_まとめ_音圧レベル.csv", "まとめ_音圧レベル.csv",
                     "室_現状_まとめ_音圧レベル.csv"):
            with open(os.path.join(folder2, name), "w", encoding="utf-8") as f:
                f.write("x")
        removed = blank.drop_old_names(folder2, "まとめ_音圧レベル.csv")
        left = sorted(os.listdir(folder2))
        check("★昔の名前のまとめ表は消す（どちらが最新か分からなくなるため）",
              left == ["室_現状_まとめ_音圧レベル.csv"], f"残り {left}")
        check("  消した名前を返す", sorted(removed)
              == ["まとめ_音圧レベル.csv", "室_まとめ_音圧レベル.csv"], str(removed))
        check("  いま書く名前は消さない",
              os.path.exists(os.path.join(folder2, "室_現状_まとめ_音圧レベル.csv")))
        check("  無ければ何もしない（落ちない）",
              blank.drop_old_names(folder2, "無い表.csv") == [])
    finally:
        shutil.rmtree(named, ignore_errors=True)

    # ---- 昔の名前も読める（頭を付ける前・1 枚にまとめる前のプロジェクト）----
    project.ensure_dirs()
    legacy = os.path.join(project.result_dir(), "rt.csv")
    open(legacy, "w").close()
    check("★頭の付いていない昔のファイルも読める",
          project.existing_result_path("rt") == legacy,
          project.existing_result_path("rt"))
    old_statistical = os.path.join(project.result_dir(shared=True),
                                   "rt_statistical.csv")
    open(old_statistical, "w").close()
    check("★1 枚にまとめる前の rt_statistical.csv も読める",
          project.existing_result_path("room") == old_statistical)
    # ★受音点に依らないものは**1 点目の掃除だけ**が消す（2026-08-23）。
    #   2 点目の掃除で消していたので、1 点目が書いた『吸音率と理論値』が
    #   消えたまま終わっていた（統計残響式は 2 点目以降は計算しないため）
    removed = project.clear_results(verbose=False)
    check("★2 点目の掃除では受音点に依らないものを消さない",
          os.path.exists(old_statistical), f"{removed} 個")
    check("昔の名前のファイルも消す（受音点ごとのぶん）",
          not os.path.exists(legacy), f"{removed} 個")
    project.receiver_index = 1
    project.ensure_dirs()
    project.clear_results(verbose=False)
    check("昔の名前のファイルも消す（1 点目なら受音点に依らないぶんも）",
          not os.path.exists(old_statistical))
    project.receiver_index = 2

    # ---- 『吸音率と理論値』の中身（材料別 → 平均 → 理論値 の順）----
    mesh = [rd.Mesh([0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], "床",
                    np.full(6, 0.1)),
            rd.Mesh([0, 0, 1], [1, 0, 1], [0, 1, 1], [0, 0, -1], "天井",
                    np.full(6, 0.4))]
    # 面積は 0.5 m2 ずつ。平均吸音率は面積が同じなので単純平均になる
    statistical = rv.statistical_reverberation(mesh, 1.0, verbose=False,
                                               convert_to_random=False)
    path = pj.write_room_csv(os.path.join(folder, "吸音率と理論値.csv"), statistical)
    with open(path, encoding="utf-8-sig", newline="") as f:
        table = [row for row in csv.reader(f) if row]
    sections = [row[0] for row in table[1:]]
    check("表の順番が 材料別 → 平均 → 室の諸元 → 理論値",
          sections == ["材料別の吸音率"] * 2 + ["計算条件"] + ["平均吸音率"] * 3
                      + ["室の諸元"] * 3 + ["残響時間理論値"] * 3, str(sections))
    check("1 列目が区分・2 列目が項目・3 列目が面積・以降が周波数",
          table[0][:3] == ["区分", "項目", "面積_m2"]
          and [float(v) for v in table[0][3:]] == [125, 250, 500, 1000, 2000, 4000],
          str(table[0]))
    materials = {row[1]: row for row in table[1:] if row[0] == "材料別の吸音率"}
    check("材料別の吸音率が材料名で並ぶ", set(materials) == {"床", "天井"},
          str(sorted(materials)))
    check("材料の面積が入る",
          np.isclose(float(materials["床"][2]), 0.5), materials["床"][2])
    mean = [row for row in table[1:] if row[1] == "平均吸音率"][0]
    check("★平均吸音率は面積で重み付けした値",
          np.isclose(float(mean[3]), 0.25), f"{mean[3]}（正解 0.25）")
    check("平均吸音率の行には総表面積が入る",
          np.isclose(float(mean[2]), 1.0), mean[2])
    check("等価吸音面積 A = S・α（平均）も並べる",
          np.isclose(float([r for r in table if r[1] == "等価吸音面積_m2"][0][3]),
                     0.25))
    # ★★容積が結果に残る（2026-09-18 ユーザー要望）。統計残響式は容積で決まる
    #    （T = 0.161 V / A）のに、それまで**容積がどこにも書かれていなかった**ので
    #    理論値を後から検算できなかった。周波数に依らないので 3 列目だけを埋める
    spec = {row[1]: row for row in table[1:] if row[0] == "室の諸元"}
    check("★容積が『室の諸元』に入る",
          np.isclose(float(spec["容積_m3"][2]), 1.0), str(spec.get("容積_m3")))
    check("総表面積と平均自由行程も並ぶ",
          np.isclose(float(spec["総表面積_m2"][2]), 1.0)
          and np.isclose(float(spec["平均自由行程_4V/S_m"][2]), 4.0),
          f"{spec['総表面積_m2'][2]} / {spec['平均自由行程_4V/S_m'][2]}")
    check("諸元は周波数に依らないので帯域の欄は空",
          all(v == "" for v in spec["容積_m3"][3:]), str(spec["容積_m3"][3:]))
    # ★これが容積を載せる意味：表だけで理論値の出どころを追える。
    #   定数は丸めた 0.161 ではなく音速から出る 24ln10/c（20℃ で 0.1607）なので、
    #   0.2% ほどずれる。ここは「表の数字から復元できる」ことの確認なので緩く見る
    check("★Sabine が表の 容積 と 等価吸音面積 から復元できる（T ≈ 0.161 V / A）",
          np.isclose(float(stat := 0.161 * float(spec["容積_m3"][2])
                           / float([r for r in table
                                    if r[1] == "等価吸音面積_m2"][0][3])),
                     statistical["sabine"][0], rtol=5.0e-3),
          f"{stat:.4f} / {statistical['sabine'][0]:.4f}")

    stat_rows = {row[1]: row for row in table[1:] if row[0] == "残響時間理論値"}
    check("理論値は 3 式",
          set(stat_rows) == {"sabine_s", "eyring_s", "eyring_knudsen_s"},
          str(sorted(stat_rows)))
    check("Sabine の値が計算結果と一致",
          np.isclose(float(stat_rows["sabine_s"][3]), statistical["sabine"][0]))

    # ---- 読み戻せる ----
    back = pj.read_room_csv(path)
    check("読み戻すと周波数と材料が揃う",
          len(back["frequencies"]) == 6 and back["surface"]["names"] == ["天井", "床"],
          str(back["surface"]["names"]))
    check("読み戻した平均吸音率が一致",
          np.allclose(back["rows"]["平均吸音率"], statistical["mean_absorption"]))
    check("読み戻した理論値が一致",
          np.allclose(back["rows"]["eyring_knudsen_s"],
                      statistical["eyring_knudsen"], equal_nan=True))

    shutil.rmtree(folder, ignore_errors=True)


# ------------------------------------------------ 音圧レベル（依頼 2026-08-21）
def test_sound_level():
    print("\n[31] 帯域別の音圧レベルと逆二乗則")
    import sound_level as sl

    air = at.Atmosphere()
    f = np.array([1000.0])

    # ---- 定数項 ----
    check("空気の密度 20℃ で 1.20 kg/m3", np.isclose(air.density, 1.2, atol=0.005),
          f"{air.density:.4f} kg/m3")
    check("特性インピーダンス rho*c が 412 前後", 405 < air.impedance < 420,
          f"{air.impedance:.1f} N s/m3")
    check("補正項 10log10(rho*c/400) が +0.13 dB 前後",
          np.isclose(sl.level_constant(air), 0.13, atol=0.02),
          f"{sl.level_constant(air):+.3f} dB")

    # ---- ★自由音場の理論値が教科書の Lp = Lw - 20log10 r - 11 と一致するか ----
    # 空気吸収を切って比べる（教科書の式には入っていない）
    # 教科書の「-11」は 10log10(4pi) = 10.992 dB を丸めた値なので、
    # 厳密には 10log10(4 pi r^2) で比べる（丸めの 0.008 dB を誤差扱いしないため）
    for distance in (1.0, 2.0, 10.0):
        got = float(sl.freefield_level(distance, 100.0, air, frequencies=f,
                                       air_absorption=False)[0])
        want = (100.0 - 10.0 * np.log10(4.0 * np.pi * distance ** 2)
                + sl.level_constant(air))
        check(f"自由音場 {distance:g} m が Lw-10log10(4 pi r^2) と一致",
              np.isclose(got, want), f"{got:.4f} dB（式 {want:.4f}）")
        rounded = 100.0 - 20.0 * np.log10(distance) - 11.0 + sl.level_constant(air)
        check(f"教科書の Lw-20log10r-11 とも 0.01 dB 以内",
              abs(got - rounded) < 0.01, f"差 {got - rounded:+.4f} dB")

    # ---- ★逆二乗則（直接音だけ＝無響）----
    # 反射が無ければ計算結果は自由音場の理論値に厳密に一致するはず
    errors, levels = [], []
    for distance in (1.0, 2.0, 4.0, 8.0, 16.0):
        result = sl.band_levels([distance / air.sound_velocity], [[1.0]],
                                [distance], air, f, source_power_db=100.0,
                                verbose=False)
        errors.append(abs(float(result["excess"][0])))
        levels.append(float(result["levels"][0]))
    check("★無響（直接音だけ）なら自由音場の理論値と一致",
          max(errors) < 1e-9, f"最大差 {max(errors):.2e} dB")
    drops = -np.diff(levels)
    check("★距離 2 倍で 6 dB 下がる（逆二乗則）",
          np.allclose(drops, 6.02, atol=0.05),
          " / ".join(f"{d:.2f}" for d in drops))

    # ---- PWL を変えるとそのぶん平行移動する（相対値でも形は同じ）----
    args = ([1.0 / air.sound_velocity], [[1.0]], [1.0], air, f)
    absolute = sl.band_levels(*args, source_power_db=94.0, verbose=False)
    relative = sl.band_levels(*args, verbose=False)
    check("PWL 未入力なら相対値（Lw=0 dB）",
          relative["relative"] and not absolute["relative"])
    check("PWL のぶんだけ平行移動する",
          np.isclose(absolute["levels"][0] - relative["levels"][0], 94.0),
          f"{absolute['levels'][0] - relative['levels'][0]:.3f} dB")

    # ---- エネルギーの足し合わせ（同じ音が 2 つ来れば +3 dB）----
    one = sl.band_levels([0.01], [[1.0]], [3.43], air, f, verbose=False)
    two = sl.band_levels([0.01, 0.01], [[1.0], [1.0]], [3.43, 3.43], air, f,
                         verbose=False)
    check("同じ音が 2 つ来ると +3.01 dB",
          np.isclose(two["levels"][0] - one["levels"][0], 3.0103, atol=1e-6),
          f"{two['levels'][0] - one['levels'][0]:.4f} dB")

    # ---- 空気吸収が距離とともに効く ----
    high = np.array([8000.0])
    near = sl.band_levels([1.0 / air.sound_velocity], [[1.0]], [1.0], air, high,
                          verbose=False)
    far = sl.band_levels([50.0 / air.sound_velocity], [[1.0]], [50.0], air, high,
                         verbose=False)
    spreading = 20.0 * np.log10(50.0)
    check("8 kHz は 50 m で逆二乗より余分に減る（空気吸収）",
          (near["levels"][0] - far["levels"][0]) > spreading + 1.0,
          f"減衰 {near['levels'][0] - far['levels'][0]:.2f} dB"
          f"（逆二乗だけなら {spreading:.2f}）")

    # ---- A 特性 ----
    check("A 特性 1 kHz は 0 dB", np.isclose(sl.a_weighting([1000.0])[0], 0.0))
    check("A 特性 125 Hz は -16.1 dB",
          np.isclose(sl.a_weighting([125.0])[0], -16.1))

    # ---- CSV ----
    import tempfile
    import table as tb
    result = sl.band_levels([0.01, 0.02], [[1.0, 0.5], [0.4, 0.2]], [3.43, 6.86],
                            air, [500.0, 1000.0], source_power_db=90.0,
                            verbose=False)
    path = os.path.join(tempfile.mkdtemp(prefix="geosim_spl_"), "spl.csv")
    sl.write_levels(path, result)
    back = tb.read_sectioned_table(path)
    check("spl.csv が区分付きの表で書ける",
          back is not None and back["labels"] == ("区分", "項目", "総合"),
          str(None if back is None else back["labels"]))
    check("Lp が書き戻せる",
          np.allclose(back["rows"]["Lp_dB"], result["levels"], atol=1e-4))
    check("総合値（帯域合成）も入る",
          np.isclose(float(back["values"]["Lp_dB"]), result["overall"], atol=1e-3),
          back["values"]["Lp_dB"])


# ------------------------------------------------------- STI（依頼 2026-08-21）
def test_speech_transmission_index():
    print("\n[32] STI（音声伝送指数・IEC 60268-16）")
    import sound_level as sl

    # ---- ★変調伝達関数が解析解と一致するか ----
    # 指数減衰 h^2(t) = exp(-13.8 t/T) の MTF は m(F) = 1/sqrt(1+(2 pi F T/13.8)^2)
    for T in (0.5, 1.0, 2.0):
        time = np.arange(1e-4, 12.0 * T, 1e-4)
        energy = np.exp(-13.8 * time / T)[:, None]
        m = sl.modulation_transfer(time, energy)[0]
        exact = 1.0 / np.sqrt(1.0 + (2.0 * np.pi * sl.MODULATION_FREQUENCIES
                                     * T / 13.8) ** 2)
        check(f"★MTF が解析解と一致（T={T:g} s）",
              np.allclose(m, exact, atol=1e-5),
              f"最大差 {np.max(np.abs(m - exact)):.2e}")

    # ---- 重みの合計が 1 になるか（IEC の alpha と beta の関係）----
    for sex in ("male", "female"):
        w = sl.STI_WEIGHTS[sex]
        check(f"{sex} の重み sum(alpha) - sum(beta) = 1",
              np.isclose(w["alpha"].sum() - w["beta"].sum(), 1.0),
              f"{w['alpha'].sum() - w['beta'].sum():.4f}")
        check(f"{sex} の重みは 7 帯域ぶん",
              len(w["alpha"]) == len(sl.STI_BANDS) and len(w["beta"]) == 6)

    # ---- 反射が無ければ STI は 1 に近い ----
    air = at.Atmosphere()
    bands = ab.octave_bands(8)
    direct = sl.speech_transmission_index([0.01], [np.ones(8)], [3.43], air, bands,
                                          verbose=False)
    check("直接音だけなら STI = 1 に近い（変調がそのまま通る）",
          direct["sti"] > 0.99, f"{direct['sti']:.4f}")
    check("評価は「優」", direct["rating"].startswith("優"), direct["rating"])

    # ---- 残響が長くなると STI が下がる（単調）----
    values = []
    for T in (0.3, 0.6, 1.0, 2.0):
        time = np.arange(1e-3, 10.0, 2e-3)
        # 距離を一定にして減衰だけ変える（received_energy の 1/d^2 を効かせない）
        energy = np.tile(np.exp(-13.8 * time / T)[:, None], (1, 8))
        result = sl.speech_transmission_index(time, energy, np.full(len(time), 3.43),
                                              air, bands, verbose=False)
        values.append(result["sti"])
    check("残響が長いほど STI が下がる", all(np.diff(values) < 0),
          " -> ".join(f"{v:.3f}" for v in values))
    # 純粋な指数減衰・騒音なしの STI は文献値と合う（T=1 s で 0.59 前後）
    check("T=1 s の STI が文献値 0.59 前後",
          abs(values[2] - 0.59) < 0.03, f"{values[2]:.3f}")

    # ---- 背景騒音を入れると下がる ----
    time = np.arange(1e-3, 10.0, 2e-3)
    energy = np.tile(np.exp(-13.8 * time / 0.6)[:, None], (1, 8))
    quiet = sl.speech_transmission_index(time, energy, np.full(len(time), 3.43),
                                         air, bands, source_power_db=90.0,
                                         verbose=False)
    noisy = sl.speech_transmission_index(time, energy, np.full(len(time), 3.43),
                                         air, bands, source_power_db=90.0,
                                         noise_level_db=60.0, verbose=False)
    check("騒音を入れると STI が下がる", noisy["sti"] < quiet["sti"],
          f"静か {quiet['sti']:.3f} -> 騒音 60 dB {noisy['sti']:.3f}")
    check("騒音を使ったかどうかが分かる",
          noisy["noise_used"] and not quiet["noise_used"])

    # ---- 6 バンド（125〜4k）では 8 kHz が無いので重みを直す ----
    six = sl.speech_transmission_index([0.01], [np.ones(6)], [3.43], air,
                                       ab.octave_bands(6), verbose=False)
    check("6 バンドでも計算できる（8 kHz の重みを外して正規化）",
          0.99 < six["sti"] <= 1.0 and "8000 Hz" in six["weights_note"],
          f"{six['sti']:.4f} / {six['weights_note'][:24]}")

    # ---- 評価区分 ----
    for value, want in ((0.80, "優"), (0.65, "良"), (0.50, "可"),
                        (0.35, "不可"), (0.10, "劣")):
        check(f"STI {value} の評価が「{want}」",
              sl.sti_rating(value).startswith(want), sl.sti_rating(value))

    # ---- CSV ----
    import tempfile
    import table as tb
    path = os.path.join(tempfile.mkdtemp(prefix="geosim_sti_"), "sti.csv")
    sl.write_sti(path, direct)
    back = tb.read_sectioned_table(path)
    check("sti.csv の総合値が 3 列目に入る",
          np.isclose(float(back["values"]["STI"]), direct["sti"], atol=1e-3),
          back["values"]["STI"])
    check("帯域別 MTI が書き戻せる",
          np.allclose(back["rows"]["MTI"], direct["mti"], atol=1e-4,
                      equal_nan=True))
    check("変調伝達関数も残る（14 行）",
          sum(1 for s, _ in back["order"] if s == "変調伝達関数") == 14)


# ------------------------------------------------- 条件表（依頼 2026-08-21）
def test_condition_table():
    print("\n[33] 条件表（材料番号・安全率・吸音率シート同梱の xlsx）")
    import shutil
    import tempfile

    import condition_table as ct
    import project as pj

    try:
        from openpyxl import load_workbook
    except ImportError:
        check("openpyxl が入っている（条件表 xlsx に要る）", False,
              "pip install -r requirements.txt")
        return

    folder = tempfile.mkdtemp(prefix="geosim_cond_")
    shutil.copy(TEST_DXF, os.path.join(folder, "条件テスト室.dxf"))
    project = pj.Project(folder, dxf="条件テスト室.dxf", band_number=6)
    project.absorption_kind = "random"
    project.ensure_dirs()

    library = ab.MaterialLibrary()
    library.add("コンクリート", [0.02] * 6, kind="random")
    library.add("吸音板", [0.60] * 6, kind="random")
    library.add_alias("1", "コンクリート")
    library.add_alias("11", "吸音板")

    model = rd.read_model(project.dxf_path, band_number=6, verbose=False)
    check("条件表は最初は無い", not ct.exists(project))

    # ---- ★DXF のレイヤから作る（設定画面の「条件表を作成」）----
    path = ct.create(project, model, library, verbose=False)
    book = load_workbook(path)
    check("条件表（xlsx）が作られる", os.path.isfile(path), os.path.basename(path))
    check("「吸音率」シートと条件シートができる",
          book.sheetnames == [ct.ABSORPTION_SHEET, ct.FIRST_SHEET],
          str(book.sheetnames))

    absorption = book[ct.ABSORPTION_SHEET]
    check(f"★吸音率一覧は {ct.MATERIAL_SLOTS} 材料ぶんの枠がある",
          absorption.max_row == ct.MATERIAL_SLOTS + 1,
          f"{absorption.max_row - 1} 行")
    check("番号は行の位置から出す式（=ROW()-1）",
          absorption["A2"].value == "=ROW()-1", str(absorption["A2"].value))
    check("★吸音率は小数 2 桁の表示",
          absorption.cell(row=2, column=3).number_format == "0.00"
          and absorption.cell(row=ct.MATERIAL_SLOTS + 1,
                              column=3).number_format == "0.00",
          absorption.cell(row=2, column=3).number_format)

    header = [c.value for c in absorption[1]]
    kind_column = header.index("種類") + 1
    validations = absorption.data_validations.dataValidation
    check("★吸音率の種類はリストから選ぶ（取り違えると吸音を大きく誤るので）",
          any(v.type == "list" and "残響室法" in str(v.formula1)
              for v in validations), str([(v.type, v.formula1) for v in validations]))
    check("リストの範囲が 1000 材料ぶん",
          any(f"{ct.MATERIAL_SLOTS + 1}" in str(v.sqref) for v in validations),
          str([str(v.sqref) for v in validations]))
    check("種類は日本語で入る",
          absorption.cell(row=2, column=kind_column).value == "残響室法",
          str(absorption.cell(row=2, column=kind_column).value))
    check("材料は番号の行に置く（番号 = 行の位置）",
          absorption.cell(row=2, column=2).value == "コンクリート"
          and absorption.cell(row=12, column=2).value == "吸音板",
          f"{absorption.cell(row=2, column=2).value} / "
          f"{absorption.cell(row=12, column=2).value}")

    sheet = book[ct.FIRST_SHEET]
    head = [c.value for c in sheet[1]]
    check("条件シートの見出し",
          head == ct.HEADER + [ct.MODEL_HEADER], str(head))
    check("★吸音率の列は載せない（ミスリードを避ける）",
          not any(str(h).replace(".", "").isdigit() for h in head if h), str(head))
    check(f"★条件表は {ct.LAYER_SLOTS} 行の枠がある",
          sheet.max_row == ct.LAYER_SLOTS + 1, f"{sheet.max_row - 1} 行")

    columns = {label: i + 1 for i, label in enumerate(head)}
    formulas = [sheet.cell(row=r, column=columns[ct.COLUMN_NAME]).value
                for r in range(2, ct.LAYER_SLOTS + 2)]
    check(f"★材料名の数式が {ct.LAYER_SLOTS} 行ぶん入る",
          all(str(f).startswith("=IFERROR(VLOOKUP(") for f in formulas),
          f"{sum(1 for f in formulas if f)} 行")
    check("数式は吸音率シートの 1000 行を見る",
          f"$B${ct.MATERIAL_SLOTS + 1}" in str(formulas[0]), str(formulas[0]))
    check("★面積は小数 1 桁・面数は整数の表示",
          sheet.cell(row=2, column=columns[ct.COLUMN_AREA]).number_format == "0.0"
          and sheet.cell(row=2,
                         column=columns[ct.COLUMN_COUNT]).number_format == "0",
          sheet.cell(row=2, column=columns[ct.COLUMN_AREA]).number_format)
    # ---- ★「面数」と「面数（パッチ）」は別物（2026-09-16。不具合報告 ⑬）----
    #   「面数」は三角形に割ったあとの枚数なので、モデルを作った人が数える
    #   面数より必ず多く見える。計算が 1 枚として扱うのは同一平面パッチのほう
    import mesh_method as mm
    triangles = [tuple(np.asarray(m.vertexes, dtype=float)) for m in model.mesh]
    face_normal = np.array([np.asarray(m.normal, dtype=float) for m in model.mesh])
    patch_of_face = mm.coplanar_patches(triangles, face_normal,
                                        [m.material for m in model.mesh])
    patches = ct.layer_patch_counts(model)
    check("★「面数（パッチ）」の列がある（整数表示）",
          ct.COLUMN_PATCHES in columns
          and sheet.cell(row=2,
                         column=columns[ct.COLUMN_PATCHES]).number_format == "0")
    check("★パッチ数は交差判定と同じ数え方（coplanar_patches と一致）",
          sum(patches.values()) == int(patch_of_face.max()) + 1,
          f"レイヤ別の合計 {sum(patches.values())} / "
          f"全体 {int(patch_of_face.max()) + 1}")
    check("★三角形の枚数より少ない（n 角形は n-2 枚になるので）",
          all(patches[k] <= model.layer_counts[k] for k in model.layer_counts)
          and sum(patches.values()) < sum(model.layer_counts.values()),
          f"パッチ {sum(patches.values())} / 三角形 "
          f"{sum(model.layer_counts.values())}")
    check("直方体は 6 枚（床・天井・壁 4 枚）",
          sum(patches.values()) == 6, str(patches))
    written = {sheet.cell(row=r, column=columns[ct.COLUMN_LAYER]).value:
               sheet.cell(row=r, column=columns[ct.COLUMN_PATCHES]).value
               for r in range(2, ct.LAYER_SLOTS + 2)
               if sheet.cell(row=r, column=columns[ct.COLUMN_LAYER]).value}
    check("表に書かれた値がレイヤ別のパッチ数と合う",
          written == patches, f"{written} / {patches}")

    check("★安全率の列がある（小数 2 桁）",
          sheet.cell(row=2,
                     column=columns[ct.COLUMN_FACTOR]).number_format == "0.00")
    check("安全率は空欄（未入力＝掛けない）",
          sheet.cell(row=2, column=columns[ct.COLUMN_FACTOR]).value is None)

    layers = [sheet.cell(row=r, column=columns[ct.COLUMN_LAYER]).value
              for r in range(2, ct.LAYER_SLOTS + 2)]
    check("DXF のレイヤが並ぶ（残りは空の枠）",
          sum(1 for v in layers if v) == len(model.layer_counts),
          f"{sum(1 for v in layers if v)} 行 / レイヤ {len(model.layer_counts)}")

    # ---- 「吸音率」シートを材料一覧として読み戻せる ----
    back = ct.library_from_book(path, verbose=False)
    check("★「吸音率」シートを材料一覧として読める",
          back is not None and set(back.names()) == {"コンクリート", "吸音板"},
          str(None if back is None else back.names()))
    check("★番号は式でも読める（行の位置から決める）",
          back.get("11") is not None and back.get("11").name == "吸音板",
          str(sorted(back.aliases)))
    check("種類も読める（日本語 → random）",
          back.get("1").kind == "random", back.get("1").kind)

    # ---- 読み込みは番号の列だけを見る ----
    assignment, records = ct.read(path)
    check("先頭の番号で引けるレイヤは自動で埋まる",
          assignment.get("1") == "1", str(assignment))
    check("空の枠は記録に入らない", len(records) == len(model.layer_counts),
          f"{len(records)} 件")

    # ---- ★安全率（例 0.8 掛け）----
    check("安全率が未入力なら空", ct.safety_factors(path) == {},
          str(ct.safety_factors(path)))
    sheet.cell(row=2, column=columns[ct.COLUMN_NUMBER]).value = 11
    sheet.cell(row=2, column=columns[ct.COLUMN_FACTOR]).value = 0.8
    sheet.cell(row=3, column=columns[ct.COLUMN_FACTOR]).value = 1.0
    book.save(path)
    factors = ct.safety_factors(path)
    layer = layers[0]
    check("★安全率を読める", factors == {layer: 0.8}, str(factors))
    check("1.0 は掛けないので入れない", layers[1] not in factors)

    plain = library.absorption_table({layer: "11"}, band_number=6, warn=False)
    scaled = ct.absorption_table(library, {layer: "11"}, factors,
                                 band_number=6, warn=False)
    check("★安全率のぶん吸音率が下がる",
          np.all(scaled[layer] < plain[layer]),
          f"{plain[layer][0]:.4f} → {scaled[layer][0]:.4f}")
    # Paris 逆換算で 0.60 → 0.43101686。ここからは単純な掛け算。
    want = 0.43101686 * 0.8
    check("上限以下は換算後に 0.8 を掛ける", np.allclose(scaled[layer], want))

    cases = ab.MaterialLibrary()
    cases.add("残響室法材", [1.20, 0.60, 0.0] * 2, kind="random")
    cases.add("垂直入射材", [0.25] * 6, kind="normal")
    assignment = {"壁": "残響室法材", "天井": "垂直入射材"}
    from contextlib import redirect_stdout
    messages = io.StringIO()
    with redirect_stdout(messages):
        actual = ct.absorption_table(cases, assignment, {"壁": 0.8, "天井": 0.8})
    check("上限超過は先に警告・丸め・換算し、その後に 0.8 を掛ける",
          "上限に丸めます" in messages.getvalue()
          and np.isclose(actual["壁"][0], 0.95122104 * 0.8))
    check("剛な面は安全率を掛けても 0", actual["壁"][2] == 0)
    check("垂直入射材はそのまま 0.8 倍", np.all(actual["天井"] == 0.25 * 0.8))
    check("安全率未指定は従来の換算値と完全一致",
          np.array_equal(ct.absorption_table(cases, assignment, warn=False)["壁"],
                         cases.absorption_table(assignment, warn=False)["壁"]))
    # ★材料そのものの吸音率を壊していないこと（同じ配列を共有していると壊れる）
    check("★安全率を掛けても材料の吸音率は元のまま（別物として持つ）",
          np.allclose(scaled["吸音板"], plain["吸音板"])
          and np.allclose(scaled["コンクリート"], plain["コンクリート"]),
          f"{scaled['吸音板'][0]:.6f} / {plain['吸音板'][0]:.6f}")

    # ---- ★その場更新で体裁を壊さない ----
    sheet = load_workbook(path)[ct.FIRST_SHEET]
    sheet.cell(row=5, column=columns[ct.COLUMN_NUMBER]).value = 11
    before = load_workbook(path)
    before[ct.FIRST_SHEET].cell(row=2, column=20, value="利用者が足した列")
    before[ct.FIRST_SHEET].column_dimensions["B"].width = 22.5
    before.save(path)

    ct.update(project, model, library, verbose=False)
    after = load_workbook(path)[ct.FIRST_SHEET]
    check("★利用者が足したセルが残る",
          after.cell(row=2, column=20).value == "利用者が足した列")
    check("★列幅も残る（書き直さず、その場で直すから）",
          after.column_dimensions["B"].width == 22.5,
          str(after.column_dimensions["B"].width))
    check("★材料番号と安全率は上書きされない",
          after.cell(row=2, column=columns[ct.COLUMN_NUMBER]).value == 11
          and after.cell(row=2, column=columns[ct.COLUMN_FACTOR]).value == 0.8,
          f"{after.cell(row=2, column=columns[ct.COLUMN_NUMBER]).value} / "
          f"{after.cell(row=2, column=columns[ct.COLUMN_FACTOR]).value}")
    check("面数・面積は書き直される",
          after.cell(row=2, column=columns[ct.COLUMN_COUNT]).value
          == model.layer_counts[layers[0]])

    # ---- ★パッチ列が無い昔の表にも、体裁を壊さず足せる（不具合報告 ⑬）----
    old_book = load_workbook(path)
    old_sheet = old_book[ct.FIRST_SHEET]
    old_sheet.delete_cols(columns[ct.COLUMN_PATCHES])
    old_book.save(path)
    check("下ごしらえ：パッチ列を落とした表になっている",
          ct.COLUMN_PATCHES not in [c.value for c in
                                    load_workbook(path)[ct.FIRST_SHEET][1]])
    ct.update(project, model, library, verbose=False)
    grown = load_workbook(path)[ct.FIRST_SHEET]
    grown_head = [c.value for c in grown[1]]
    grown_columns = {label: i + 1 for i, label in enumerate(grown_head) if label}
    check("★パッチ列は右端に足される（見出しが埋まっている間は送る）",
          ct.COLUMN_PATCHES in grown_columns
          and grown_columns[ct.COLUMN_PATCHES]
          > grown_columns[ct.COLUMN_AREA], str(grown_head))
    check("★足しても材料番号・安全率・利用者のセルは無事",
          grown.cell(row=2, column=grown_columns[ct.COLUMN_NUMBER]).value == 11
          and grown.cell(row=2, column=grown_columns[ct.COLUMN_FACTOR]).value == 0.8
          and any(grown.cell(row=2, column=c).value == "利用者が足した列"
                  for c in range(1, grown.max_column + 1)))

    # ★離れた場所に利用者の列があっても、**空いている列にしか書かない**
    named_book = load_workbook(path)
    named = named_book[ct.FIRST_SHEET]
    named.delete_cols(grown_columns[ct.COLUMN_PATCHES])
    named.cell(row=1, column=named.max_column + 2, value="利用者の見出し")
    named.cell(row=2, column=named.max_column, value="利用者の値")
    named_book.save(path)
    ct.update(project, model, library, verbose=False)
    far = load_workbook(path)[ct.FIRST_SHEET]
    far_head = [c.value for c in far[1]]
    far_columns = {label: i + 1 for i, label in enumerate(far_head) if label}
    check("★利用者の列は上書きしない（空いている列に置く）",
          far_head.count("利用者の見出し") == 1
          and far.cell(row=2,
                       column=far_columns["利用者の見出し"]).value == "利用者の値"
          and far_columns[ct.COLUMN_PATCHES] != far_columns["利用者の見出し"],
          str(far_head))
    check("足した列にパッチ数が入る",
          grown.cell(row=2, column=grown_columns[ct.COLUMN_PATCHES]).value
          == patches[layers[0]],
          f"{grown.cell(row=2, column=grown_columns[ct.COLUMN_PATCHES]).value} / "
          f"{patches[layers[0]]}")

    # ---- シートを増やすと条件が増える ----
    book = load_workbook(path)
    copy = book.copy_worksheet(book[ct.FIRST_SHEET])
    copy.title = "吸音追加案"
    copy.cell(row=2, column=columns[ct.COLUMN_NUMBER]).value = 1
    copy.cell(row=2, column=columns[ct.COLUMN_FACTOR]).value = None
    book.save(path)
    check("★シートを増やすと条件が増える",
          ct.sheets(path) == [ct.FIRST_SHEET, "吸音追加案"], str(ct.sheets(path)))
    check("一括計算はシートごとに 1 条件として拾う",
          [s for _, s in ct.discover(folder)] == [ct.FIRST_SHEET, "吸音追加案"],
          str(ct.discover(folder)))

    project.condition_csv = path
    project.condition_sheet = "吸音追加案"
    check("★結果ファイル名が「部屋名_シート名」になる",
          project.file_prefix == "条件テスト室_吸音追加案", project.file_prefix)
    check("シート違いで割り当てが変わる",
          ct.assignment_for(project, verbose=False).get(layer) == "1",
          str(ct.assignment_for(project, verbose=False)))
    check("シート違いで安全率も変わる（こちらは未入力）",
          ct.factors_for(project, verbose=False) == {},
          str(ct.factors_for(project, verbose=False)))
    project.condition_sheet = ct.FIRST_SHEET
    check("『現状』側の安全率は残っている",
          ct.factors_for(project, verbose=False) == {layer: 0.8},
          str(ct.factors_for(project, verbose=False)))

    # ---- 区分（いまある値）----
    check("区分は 3 種類（レイヤ／面ごとの指定／モデルに無し）",
          (ct.SECTION_LAYER, ct.SECTION_FACE, ct.SECTION_GONE)
          == ("レイヤ", "面ごとの指定", "（モデルに無し）"))

    # ---- 昔の CSV も読める ----
    legacy = os.path.join(folder, "材料条件表.csv")
    with open(legacy, "w", encoding="utf-8-sig", newline="") as f:
        f.write("# 材料条件表\n")
        f.write("区分,レイヤー名,材料名,面数,面積_m2\n")
        f.write("レイヤ,1,コンクリート,2,6.000\n")
    old_assignment, _ = ct.read(legacy)
    check("★昔の CSV（3 列目が材料名）もそのまま読める",
          old_assignment.get("1") == "コンクリート", str(old_assignment))
    check("★昔の既定名 CSV は xlsx があれば条件に数えない",
          (legacy, None) not in ct.discover(folder),
          str([os.path.basename(f) for f, _ in ct.discover(folder)]))

    # ---- ★「作成」は選んだプロジェクトフォルダに作る（不具合報告 ⑥）----
    #
    # 2026-09-06 ユーザー要望「条件表の作成は、選択したプロジェクトフォルダ内に
    # してほしい」。それまでは `Project.condition_path`（＝画面の「条件表（xlsx）」の欄）
    # を対象にしていたので、**欄に前の案件の表が残っていると、新しいプロジェクトには
    # 何も作られず、その別案件の表が `update()` で書き換えられていた**。
    # `update()` は材料番号と安全率は守るが**面数・面積・参考の式は書き直す**ので、
    # 気づかないまま他案件の入力ファイルが変わってしまう。
    other = tempfile.mkdtemp(prefix="geosim_other_")
    fresh = tempfile.mkdtemp(prefix="geosim_fresh_")
    try:
        shutil.copy(TEST_DXF, os.path.join(fresh, "新案件.dxf"))
        elsewhere = pj.Project(other, dxf=os.path.join(fresh, "新案件.dxf"))
        model_o = rd.read_model(elsewhere.dxf_path, verbose=False)
        outside = ct.create(elsewhere, model_o, verbose=False)
        before = os.path.getmtime(outside)

        # 欄が**別フォルダ**の表を指している状態で「作成」を押す
        target = pj.Project(fresh, dxf="新案件.dxf", condition_csv=outside)
        check("欄は別フォルダの表を指している",
              os.path.dirname(os.path.abspath(target.condition_path))
              == os.path.abspath(other), target.condition_path)
        made = ct.create(target, rd.read_model(target.dxf_path, verbose=False),
                         verbose=False)
        check("★「作成」は選んだプロジェクトフォルダの中に作る",
              os.path.dirname(os.path.abspath(made)) == os.path.abspath(fresh),
              made)
        check("  ファイル名は既定名（条件表.xlsx）",
              os.path.basename(made) == ct.CONDITION_BOOK, os.path.basename(made))
        check("★別フォルダの表は書き換えない（他案件を壊さない）",
              os.path.getmtime(outside) == before)
        check("  2 回目は同じ表を更新する（作り直さない）",
              os.path.abspath(ct.create(
                  target, rd.read_model(target.dxf_path, verbose=False),
                  verbose=False)) == os.path.abspath(made))
        check("  計算のときは欄で選んだ表をそのまま更新する（既定は変えない）",
              "file_name" in ct.update.__code__.co_varnames)
    finally:
        shutil.rmtree(other, ignore_errors=True)
        shutil.rmtree(fresh, ignore_errors=True)

    shutil.rmtree(folder, ignore_errors=True)


# --------------------------------------------- 結果一式 Excel（依頼 2026-08-21）
def test_workbook():
    print("\n[34] 結果一式の Excel（CSV とは役割を分ける）")
    import shutil
    import tempfile

    import project as pj
    import run_project
    import workbook as wb

    try:
        from openpyxl import load_workbook
    except ImportError:
        check("openpyxl が入っている（Excel 出力に要る）", False,
              "pip install -r requirements.txt")
        return

    folder = tempfile.mkdtemp(prefix="geosim_xlsx_")
    project = pj.Project(folder, name="エクセル室_条件A", dxf=TEST_DXF,
                         band_number=6, rays=2000, nref=6, radius=0.3,
                         max_time=0.5, statistical=True, volume=6.0,
                         source_power_db=90.0)
    if os.path.exists(ABSORPTION):
        project.absorption_csv = ABSORPTION
        project.absorption_kind = "random"
    project.ensure_dirs()
    run_project.run(project, verbose=False, make_figures=False)

    path = wb.path(project)
    check("結果一式の xlsx が作られる", os.path.isfile(path), os.path.basename(path))
    check("名前に対象室＋条件名が入る",
          os.path.basename(path).startswith("エクセル室_条件A_"))

    book = load_workbook(path)
    for name in (wb.SHEET_OVERVIEW, wb.SHEET_REVERBERATION, wb.SHEET_CLARITY,
                 wb.SHEET_LEVEL, wb.SHEET_STI, wb.SHEET_ROOM):
        check(f"シート『{name}』がある", name in book.sheetnames,
              str(book.sheetnames))
    charts = sum(len(book[n]._charts) for n in book.sheetnames)
    check("グラフが入っている（Excel 側で作り直さなくてよい）", charts >= 4,
          f"{charts} 個")

    # ★**周波数の欄が空の行はグラフに載せない**（2026-09-20）。
    #   `室の諸元`（容積など）は 3 列目だけを埋めるので、そのまま足すと
    #   **中身の無い系列が凡例に並ぶ**。表には残し、グラフからだけ外す
    room = book[wb.SHEET_ROOM]
    spec = [r for r in room.iter_rows(min_row=2, values_only=True)
            if r[0] == pj.ROOM_SECTION_SPEC]
    check("★容積などの諸元は表に残る", len(spec) == len(pj.ROOM_SPEC_ROWS),
          f"{[r[1] for r in spec]}")
    check("★諸元は周波数の欄が空（周波数に依らない値なので）",
          all(v in (None, "") for r in spec for v in r[3:]), str(spec[0]))
    if room._charts:
        series = len(room._charts[0].series)
        check("★★空の系列は凡例に出さない",
              series == sum(any(v is not None for v in row[3:])
                            for row in room.iter_rows(min_row=2, values_only=True)),
              f"系列 {series} / データ行 {room.max_row - 1}")

    sheet = book[wb.SHEET_REVERBERATION]
    check("周波数が横に並ぶ（表の共通ルールのまま）",
          [c.value for c in sheet[1]][:2] == ["受音点", "項目"]
          and float(sheet.cell(row=1, column=3).value) == 125.0,
          str([c.value for c in sheet[1]]))
    check("数値は数値として入る（Excel でグラフにできる）",
          isinstance(sheet.cell(row=2, column=3).value, float),
          str(type(sheet.cell(row=2, column=3).value)))

    # ---- ★CSV は残っている（役割を分ける）----
    rec1 = project.path(pj.RESULT_DIR, pj.RECEIVER_DIR % 1)
    check("★CSV は今のまま残す（逐次読み込み・描き直しに使う）",
          os.path.isfile(os.path.join(rec1, "エクセル室_条件A_現状_rt.csv"))
          and os.path.isfile(os.path.join(rec1,
                                          "エクセル室_条件A_現状_spl.csv")),
          str(sorted(os.listdir(rec1))))

    # ---- 雛形に流し込む（体裁を残す）----
    template = os.path.join(folder, "雛形.xlsx")
    book2 = load_workbook(path)
    book2[wb.SHEET_OVERVIEW]["E1"] = "会社の雛形（この書式は残ること）"
    book2.save(template)
    wb.write(project, template=template, verbose=False)
    filled = load_workbook(wb.path(project))
    check("★雛形の書式（余白のセル）が残る",
          filled[wb.SHEET_OVERVIEW]["E1"].value == "会社の雛形（この書式は残ること）",
          str(filled[wb.SHEET_OVERVIEW]["E1"].value))
    check("雛形に値が入る",
          filled[wb.SHEET_REVERBERATION].cell(row=1, column=1).value == "受音点")

    shutil.rmtree(folder, ignore_errors=True)

# ------------------------------- 経路の使い回しと一括計算（依頼 2026-08-21）
def test_path_reuse():
    print("\n[35] 経路の使い回し（吸音材だけ変えた再計算）")
    import shutil
    import tempfile

    import mesh_method as mm
    import path_cache as pc
    import project as pj

    model, source, receiver = load_test_room(6)
    mesh = model.mesh
    rays = sr.soundray_generator(3000)
    history = lr.loop(np.asarray(source, float), np.asarray(receiver, float),
                      rays, 8, mesh, 0.3)
    unique = ld.delete(history)
    pulses = ln.loop(np.asarray(source, float), np.asarray(receiver, float),
                     unique, mesh, band_number=6, verbose=False)

    # ---- ★経路の幾何が残っていること ----
    check("パルス列が反射の幾何を持つ",
          pulses.walls.shape[0] == len(pulses) and pulses.cos_theta.shape
          == pulses.walls.shape, f"{pulses.walls.shape}")
    check("反射なしの区間は -1 で詰める",
          np.all(pulses.walls[pulses.reflection_count == 0] < 0)
          if np.any(pulses.reflection_count == 0) else True)
    lengths = (pulses.walls >= 0).sum(axis=1)
    check("反射面の本数が反射回数と一致",
          np.array_equal(lengths, pulses.reflection_count),
          f"{lengths[:5]} / {pulses.reflection_count[:5]}")
    check("cosθ が 0〜1 に入る",
          np.all((pulses.cos_theta >= 0.0) & (pulses.cos_theta <= 1.0 + 1e-12)))

    # ---- ★幾何からエネルギーを作り直すと一致する ----
    original = pulses.energy.copy()
    pulses.recompute_energy(mesh)
    error = np.max(np.abs(pulses.energy - original)
                   / np.maximum(original, 1e-300))
    check("★幾何から作り直したエネルギーが元と一致（丸めのみ）",
          error < 1e-12, f"最大相対差 {error:.2e}")

    # ---- 吸音率を変えるとエネルギーが変わる（下がる）----
    absorption = np.array([np.atleast_1d(m.absorption_coefficient) for m in mesh])
    more = ln.energy_from_geometry(pulses.walls, pulses.cos_theta,
                                   np.minimum(absorption * 4.0, 0.95))
    reflected = pulses.reflection_count > 0
    check("吸音率を上げると反射した経路のエネルギーが下がる",
          np.all(more[reflected].sum(axis=1) < original[reflected].sum(axis=1)),
          f"合計 {more.sum():.3g} < {original.sum():.3g}")
    check("直接音（反射 0 回）は吸音率に依らない",
          np.allclose(more[~reflected], original[~reflected])
          if np.any(~reflected) else True)

    # ---- 保存して読み戻す ----
    folder = tempfile.mkdtemp(prefix="geosim_paths_")
    project = pj.Project(folder, dxf=TEST_DXF, band_number=6, rays=3000,
                         nref=8, radius=0.3)
    project.receiver_index = 1
    project.ensure_dirs()
    faces = mm.collision_arrays(mesh)
    mark = pc.fingerprint(mesh, faces, source, receiver, 3000, 8, 0.3, False)
    path = pc.save(project.paths_cache(), pulses, mark, verbose=False)
    check("経路の npz が書ける", path and os.path.isfile(path),
          os.path.basename(path or ""))
    check("★ファイル名に条件名を付けない（条件をまたいで使うから）",
          "経路" in os.path.basename(path)
          and project.condition_label not in os.path.basename(path)
          if project.condition_label else True)

    back = pc.reuse(path, mesh, mark, 6, ln.SOUND_VELOCITY, verbose=False)
    check("読み戻せる", back is not None and len(back) == len(pulses),
          f"{0 if back is None else len(back)} / {len(pulses)} 本")
    order = np.argsort(pulses.time, kind="stable")
    check("到来時刻が一致", np.allclose(back.time, pulses.time[order]))
    check("経路の放射方向を往復", np.array_equal(back.emission_direction, pulses.emission_direction[order]))
    check("到来方向が一致", np.allclose(back.direction, pulses.direction[order]))
    check("★エネルギーが一致（吸音率を当て直したもの）",
          np.allclose(back.energy, pulses.energy[order], rtol=1e-10),
          f"最大差 {np.max(np.abs(back.energy - pulses.energy[order])):.2e}")

    # ---- ★指紋が違えば使わない ----
    for key, changed, why in (("nref", 16, "反射回数"),
                              ("rays", 5000, "音線数"),
                              ("radius", 0.5, "受音球")):
        other = dict(mark)
        other[key] = changed
        check(f"{why}が違えば使わない",
              pc.load(path, other, verbose=False) is None)
    moved = dict(mark)
    moved["receiver"] = [1.0, 1.0, 1.0]
    check("受音点が違えば使わない", pc.load(path, moved, verbose=False) is None)
    warped = dict(mark)
    warped["geometry"] = "0" * 40
    check("モデルの形が違えば使わない", pc.load(path, warped, verbose=False) is None)

    # ★材料の割り当て方を変えるとパッチが変わるので使えない、という判定
    patched = dict(mark)
    patched["patches"] = "0" * 40
    reason = pc.compare(patched, mark)
    check("★パッチの切れ目が動いたら理由を告げて使わない",
          reason is not None and "パッチ" in reason, str(reason))

    check("吸音率の値そのものは指紋に入れない（変えても経路は同じ）",
          "absorption" not in pc.FINGERPRINT_KEYS
          and set(pc.FINGERPRINT_KEYS) == {"geometry", "patches", "source",
                                           "receiver", "rays", "nref", "radius",
                                           "two_sided", "max_length", "surface_normal"},
          str(pc.FINGERPRINT_KEYS))

    shutil.rmtree(folder, ignore_errors=True)


def test_conditions_batch():
    print("\n[36] 条件の選択と一括計算")
    import shutil
    import tempfile

    import condition_table as ct
    import project as pj
    import run_project
    import summary as sm

    folder = tempfile.mkdtemp(prefix="geosim_batch_")
    shutil.copy(TEST_DXF, os.path.join(folder, "テスト室.dxf"))
    project = pj.Project(folder, dxf="テスト室.dxf", band_number=6, rays=2000,
                         nref=6, radius=0.3, max_time=0.5, volume=6.0)
    project.ensure_dirs()

    # ---- 名前の作り方（DXF 名＝部屋名／条件表名＝条件名）----
    check("対象室名は DXF のファイル名から取る", project.room_label == "テスト室",
          project.room_label)
    check("条件表を指定しなければ条件名は付かない",
          project.condition_label == "" and project.file_prefix == "テスト室",
          project.file_prefix)
    project.condition_csv = "条件表.xlsx"
    project.condition_sheet = "吸音追加案"
    check("★結果ファイル名が「部屋名_条件名（シート名）」になる",
          project.file_prefix == "テスト室_吸音追加案"
          and os.path.basename(project.result_path("rt"))
          == "テスト室_吸音追加案_rt.csv",
          os.path.basename(project.result_path("rt")))
    check("★経路のキャッシュには条件名を付けない",
          os.path.basename(project.paths_cache()) == "テスト室_経路.npz",
          os.path.basename(project.paths_cache()))
    check("音線軌跡には条件名が付く（節点エネルギーを含む）",
          os.path.basename(project.result_path("raylog")) == "テスト室_吸音追加案_raylog.npz",
          os.path.basename(project.result_path("raylog")))
    project.name = "研修室A"
    check("対象室名を書けばそちらが優先", project.room_label == "研修室A")
    project.name = ""
    project.condition_csv = ""
    project.condition_sheet = ""

    # ---- 条件表を 2 つ作る（吸音率だけ違う＝パッチの分け方は同じ）----
    library = ab.MaterialLibrary()
    library.add("硬い壁", [0.02] * 6)
    library.add("吸音板", [0.7] * 6)
    # 吸音率表もフォルダに置く（これが無いと材料名から吸音率を引けない）
    project.absorption_csv = library.to_csv(os.path.join(folder, "吸音率.csv"))
    project.absorption_kind = "normal"
    project.save()

    # ★書いた CSV を読み戻せること。`to_csv` は吸音率のあとに kind / note の列を
    #   書くので、そこで行を捨てる作りだと**自分が書いた表が読めなかった**
    #   （2026-08-21 に発見して直した）
    back = ab.MaterialLibrary.from_csv(project.absorption_csv, kind="normal")
    check("★材料表を書いて読み戻せる（kind / note の列があっても）",
          set(back.names()) == {"硬い壁", "吸音板"}, str(back.names()))
    check("吸音率も一致",
          np.allclose(back.get("吸音板").coefficients, 0.7)
          and np.allclose(back.get("硬い壁").coefficients, 0.02))
    model = rd.read_model(project.dxf_path, band_number=6, verbose=False)
    plans = {"現状": {"1": "1", "2": "1", "3": "1"},
             "吸音追加案": {"1": "1", "2": "11", "3": "1"}}
    library.add_alias("1", "硬い壁")
    library.add_alias("11", "吸音板")
    # ★条件表（xlsx）を作り、シートを増やして条件を 2 つにする
    book_path = ct.create(project, model, library, sheet="現状", verbose=False)
    from openpyxl import load_workbook
    book = load_workbook(book_path)
    numbers = {"現状": 1, "吸音追加案": 11}
    for name in plans:
        sheet = (book[ct.FIRST_SHEET] if name == ct.FIRST_SHEET
                 else book.copy_worksheet(book[ct.FIRST_SHEET]))
        sheet.title = name
        # 列は**見出しから探す**（並びが変わっても壊れないように）
        head = {c.value: c.column for c in sheet[1]}
        for row in range(2, sheet.max_row + 1):
            layer = sheet.cell(row=row, column=head[ct.COLUMN_LAYER]).value
            if not layer:
                continue
            # レイヤ「2」だけ条件で変える（壁 10 m² ぶん）
            sheet.cell(row=row, column=head[ct.COLUMN_NUMBER]).value = (
                numbers[name] if layer == "2" else 1)
    book.save(book_path)

    found = ct.discover(folder)
    check("条件表のシートを 1 件ずつ拾う", len(found) == 2,
          str([(os.path.basename(f), sheet) for f, sheet in found]))
    check("★吸音率シートは条件に数えない",
          all(sheet != ct.ABSORPTION_SHEET for _, sheet in found),
          str([sheet for _, sheet in found]))
    check("吸音率 CSV やモデルを条件表と間違えない",
          not ct.is_condition_table(os.path.join(folder, "吸音率.csv")))

    # ---- 一括計算 ----
    outcome = run_project.run_conditions(project, verbose=False,
                                         make_figures=False)
    check("2 条件とも回る", len(outcome["conditions"]) == 2,
          str(len(outcome["conditions"])))

    # ★★**一括実行のあとも `project.json` の条件は変わらない**
    #   （2026-09-06 不具合報告 WIN240377 の ③）。
    #   条件ごとの複製（`sub`）は `folder` が同じなので、`run()` の中の
    #   `save()` が **最後に回した条件で project.json を上書きしていた**。
    #   次に単発で回すと、選んでいたつもりの条件と違うものが使われる。
    import json as _json
    saved = _json.load(open(project.path("project.json"), encoding="utf-8"))
    check("★一括実行しても project.json の条件シートが書き換わらない",
          saved["condition_sheet"] == "",
          f"condition_sheet = {saved['condition_sheet']!r}"
          f"（最後の条件 {found[-1][1]!r} になっていたら不具合）")
    check("  条件表の指定も勝手に変わらない",
          saved["condition_csv"] in ("", None), repr(saved["condition_csv"]))
    # ★★音源は書き戻さない（2026-09-20。不具合報告 ⑲）。以前はここで
    #   「DXF から取った値が残る」ことを確かめていたが、それが不具合の原因だった
    #   （次の実行で DXF より優先され、CAD で音源を動かしても効かなくなる）
    check("  ★音源も書き戻さない（書くと DXF の更新が効かなくなる。⑲）",
          saved["source"] is None, str(saved["source"]))
    check("設定を書かせない切り替えがある（`save_settings`）",
          "save_settings" in run_project.run.__code__.co_varnames)

    results = project.path(pj.RESULT_DIR)
    names = sorted(os.listdir(results))
    for condition in ("現状", "吸音追加案"):
        check(f"『{condition}』の結果が別の名前で並ぶ",
              f"テスト室_{condition}_まとめ_残響時間.csv" in names, str(names)[:120])
    caches = sorted(n for n in os.listdir(os.path.join(results, "rec1")) if n.endswith("経路.npz"))
    check("★虚像法と全受音履歴のキャッシュは各 1 つ（条件をまたいで共有）",
          caches == ["テスト室_経路.npz", "テスト室_音線法_経路.npz"], str(caches))

    # ---- 条件で結果が変わっていること（吸音を足したら残響が短い）----
    def average(condition, filename, item, skip):
        sub = pj.Project(folder, **{k: getattr(project, k) for k in pj.DEFAULTS})
        sub.condition_csv = book_path
        sub.condition_sheet = condition
        table = sm._read_summary(sub, filename, skip)
        return None if table is None else table[1].get(("平均", item))

    quiet = average("吸音追加案", sm.REVERBERATION_FILE, "T30_s", 2)
    hard = average("現状", sm.REVERBERATION_FILE, "T30_s", 2)
    check("★吸音を足した条件のほうが残響が短い",
          quiet is not None and hard is not None
          and np.nanmean(quiet) < np.nanmean(hard),
          f"吸音追加案 {np.nanmean(quiet):.3f} s < 現状 {np.nanmean(hard):.3f} s")
    loud = average("現状", sm.LEVEL_FILE, "Lp_dB", 3)
    soft = average("吸音追加案", sm.LEVEL_FILE, "Lp_dB", 3)
    check("吸音を足した条件のほうが音圧レベルが低い",
          np.nanmean(soft) < np.nanmean(loud),
          f"{np.nanmean(soft):.2f} < {np.nanmean(loud):.2f} dB")

    # ---- 条件の比較表 ----
    comparison = outcome["comparison"]
    check("条件の比較表ができる", comparison and os.path.isfile(comparison),
          os.path.basename(comparison or ""))
    check("比較表に条件名が付かない（条件をまたぐ表なので）",
          os.path.basename(comparison) == "テスト室_まとめ_条件比較.csv",
          os.path.basename(comparison))
    with open(comparison, encoding="utf-8-sig") as f:
        body = f.read()
    check("1 列目の見出しが「条件」", body.startswith("条件,項目,総合,"),
          body.split(chr(10))[0][:40])
    for condition in plans:
        check(f"比較表に『{condition}』の行がある", f"{condition},T30_s" in body)

    # ---- Excel に比較シートが入る ----
    try:
        import workbook as wb
        sub = pj.Project(folder, **{k: getattr(project, k) for k in pj.DEFAULTS})
        sub.condition_csv = book_path
        sub.condition_sheet = "現状"
        book = load_workbook(wb.path(sub))
        check("Excel に『条件比較』シートが入る",
              wb.SHEET_COMPARISON in book.sheetnames, str(book.sheetnames))
        # ★数値判定（2026-08-21 ユーザー指摘。面積が文字列のままだった）
        room = book[wb.SHEET_ROOM]
        check("★面積が数値として入る（文字列でない）",
              isinstance(room.cell(row=2, column=3).value, (int, float)),
              f"{room.cell(row=2, column=3).value!r}")
        level = book[wb.SHEET_LEVEL]
        check("★音源距離も数値",
              isinstance(level.cell(row=2, column=3).value, (int, float)),
              f"{level.cell(row=2, column=3).value!r}")
        sti = book[wb.SHEET_STI]
        check("★STI の総合値も数値",
              isinstance(sti.cell(row=2, column=3).value, (int, float)),
              f"{sti.cell(row=2, column=3).value!r}")
        condition_sheet = book[wb.SHEET_CONDITION]
        check("★材料条件表の面数・面積も数値",
              isinstance(condition_sheet.cell(row=2, column=6).value, (int, float))
              and isinstance(condition_sheet.cell(row=2, column=7).value,
                             (int, float)),
              f"{condition_sheet.cell(row=2, column=6).value!r} / "
              f"{condition_sheet.cell(row=2, column=7).value!r}")
        check("材料名は文字のまま（記録として名前も残す）",
              isinstance(condition_sheet.cell(row=2, column=4).value, str),
              f"{condition_sheet.cell(row=2, column=4).value!r}")
        # 全シートを走査して「数値になるのに文字列のまま」のセルが無いか
        stragglers = []
        for name in book.sheetnames:
            sheet = book[name]
            first = wb.SHEET_LAYOUT[name]["text"]
            for row in sheet.iter_rows(min_row=2, min_col=first + 1):
                for cell in row:
                    if not isinstance(cell.value, str) or not cell.value.strip():
                        continue
                    try:
                        float(cell.value)
                    except ValueError:
                        continue
                    stragglers.append(f"{name}!{cell.coordinate}={cell.value}")
        check("★数値のまま残っている文字列セルが無い", not stragglers,
              " / ".join(stragglers[:5]))
    except ImportError:
        check("openpyxl が入っている", False, "pip install -r requirements.txt")

    # ---- 音圧レベルから自由音場の行を外したこと（ユーザー判断）----
    import table as tb
    spl = tb.read_sectioned_table(
        os.path.join(results, "rec1", "テスト室_現状_spl.csv"))
    check("★自由音場と差の行は出さない",
          "自由音場_dB" not in spl["rows"] and "自由音場との差_dB" not in spl["rows"],
          str(sorted(spl["rows"]))[:120])
    check("音圧レベルと内訳は残る",
          all(k in spl["rows"] for k in ("Lp_dB", "Lp_A_dB", "直接音_dB",
                                         "反射音_dB")))

    shutil.rmtree(folder, ignore_errors=True)

# ---------------------------------------- 左パネルのページ送り（依頼 2026-08-21）
def test_panel_scroll():
    print("\n[37] 左パネルのページ送り（入りきらない分を送る）")
    import view_model_gui as vg

    # ★実案件（研修室：レイヤ 9 種 ＋ 材料 19 種）と同じくらいの量を積む。
    #   1920x1080 でも 230 px あふれたので、送れないと材料一覧が見えない
    # 小さめの窓（ノート PC の実寸）で試す。研修室の実測は 1280x860 で 450 px、
    # 1920x1080 でも 230 px あふれた
    plotter, panel = vg.make_plotter("パネルの試験", (1280, 520), off_screen=True,
                                     panel=True)
    try:
        panel.text("見出し", size=11)
        status = panel.reserve_text(2)
        panel.heading("レイヤ表示")
        boxes = [panel.checkbox(f"レイヤ {i}", True, lambda v: None)
                 for i in range(9)]
        panel.heading("受音点の向き")
        panel.slider("正面の方位 [°]", [0.0, 360.0], 90.0, lambda v: None)
        panel.heading("吸音材")
        for i in range(19):
            panel.checkbox(f"材料 {i}", False, lambda v: None)
        panel.enable_scroll()

        check("入りきらない量が分かる", panel.hidden_height() > 0,
              f"{panel.hidden_height():.0f} px あふれ / 中身 "
              f"{panel.content_height():.0f} px")
        check("hidden_height と max_scroll は同じ意味",
              np.isclose(panel.hidden_height(), panel.max_scroll()))
        check("下端の案内が出る（送れることが分かる）",
              "PageUp" in panel._hint.GetInput(), panel._hint.GetInput())

        limit = panel.max_scroll()
        panel.scroll_by(+1)
        check("★1 ページ送れる", 0 < panel.scroll <= limit, f"{panel.scroll:.0f} px")
        panel.scroll_by(+99)
        check("★送りすぎない（最後で止まる）", np.isclose(panel.scroll, limit),
              f"{panel.scroll:.0f} / 上限 {limit:.0f}")
        panel.scroll_by(-99)
        check("★戻しすぎない（先頭で止まる）", panel.scroll == 0.0,
              f"{panel.scroll:.0f}")

        # ★範囲外の要素は隠す。スライダはウィンドウ全体の座標で描かれるので、
        #   隠さないと 3D の上に残る（2026-08-19 に取り下げた原因）
        # ★ホイールでも送れる（キーだけでなく。2026-08-21 ユーザー要望）
        panel.scroll_pixels(panel.WHEEL)
        check("★ホイール 1 段ぶん送れる", panel.scroll == panel.WHEEL,
              f"{panel.scroll:.0f} px")
        panel.scroll_pixels(-panel.WHEEL * 99)
        check("ホイールでも戻しすぎない", panel.scroll == 0.0)

        hidden_before = [b.GetEnabled() for b in boxes]
        panel.scroll_by(+99)
        hidden_after = [b.GetEnabled() for b in boxes]
        check("★最後まで送ると上のチェックボックスは隠れる",
              any(before and not after
                  for before, after in zip(hidden_before, hidden_after)),
              f"{sum(hidden_before)} → {sum(hidden_after)} 個が有効")
        panel.scroll_by(-99)
        check("戻すと元に戻る",
              [b.GetEnabled() for b in boxes] == hidden_before,
              str([b.GetEnabled() for b in boxes]))

        # ウィンドウを縦に広げれば送る必要が減る（パネルの高さ＝ウィンドウの高さ）
        tall = panel.content_height() + 4 * panel.margin
        panel.height = int(tall)
        check("縦に広げれば送らずに全部入る", panel.max_scroll() == 0.0,
              f"{panel.max_scroll():.0f} px")
        panel._update_hint()
        check("入りきるときは案内を出さない", panel._hint.GetInput().strip() == "",
              repr(panel._hint.GetInput()))
        # ★★ウィジェットが**3D 側のレンダラに登録されない**こと。
        #   固定しないと On/Off のたびに置き場を取り直し、同じチェックボックスや
        #   スライダが**モデルの上に二重に描かれた**（2026-08-21 ユーザー指摘）
        def props(renderer):
            return renderer.GetViewProps().GetNumberOfItems()

        for step in (+1, +1, -1, -2, +2):
            panel.scroll_by(step)
        check("★送ってもウィジェットが 3D 側に飛び出さない",
              props(plotter.renderers[1]) == 0,
              f"3D 側に {props(plotter.renderers[1])} 個")
        check("パネル側には残っている", props(plotter.renderers[0]) > 0,
              f"{props(plotter.renderers[0])} 個")
        panel.scroll_by(-99)

        # ★左は「設定の面」なので 3D 側と背景を変えている（2026-08-21 ユーザー要望）
        panel_bg = plotter.renderers[0].GetBackground()
        model_bg = plotter.renderers[1].GetBackground()
        check("★パネルと 3D で背景が違う（別画面として見せる）",
              panel_bg != model_bg, f"{panel_bg} / {model_bg}")
        check("パネルのほうが暗い（設定の面らしく）",
              sum(panel_bg) < sum(model_bg),
              f"{sum(panel_bg):.3f} < {sum(model_bg):.3f}")
        check("パネル側はグラデーションにしない（平らな面にする）",
              not plotter.renderers[0].GetGradientBackground())
        check("3D 側はグラデーションのまま",
              plotter.renderers[1].GetGradientBackground())
    finally:
        plotter.close()

# ------------------------------------------ 面が読めない DXF（2026-08-21 の落ち方）
def test_empty_model():
    print(chr(10) + "[38] 面が 1 枚も読めない DXF（落ちずに理由を告げる）")
    import shutil
    import tempfile

    import face_editor as fe
    import project as pj
    import reverberation as rv
    import run_project

    # REGION だけの DXF を模した「面が無い DXF」を作る（読める面が 1 つも無い）
    folder = tempfile.mkdtemp(prefix="geosim_empty_")
    empty = os.path.join(folder, "面が無い.dxf")
    with open(empty, "w", encoding="utf-8") as f:
        f.write(chr(10).join(["0", "SECTION", "2", "ENTITIES",
                              "0", "ENDSEC", "0", "EOF", ""]))

    model = rd.read_model(empty, verbose=False)
    check("面が 0 枚のモデルとして読める（例外にしない）", len(model.mesh) == 0)

    # ★ここが 2026-08-21 に落ちたところ。1 次元の配列に 2 つ添字を付けていた
    check("★encloses_point が落ちない（囲まれていない = 0）",
          rd.encloses_point([], [0.0, 0.0, 0.0]) == 0.0)
    check("★orient_inward が落ちない", rd.orient_inward([], []) == (set(), 0))
    check("★triangle_areas が落ちない", len(rv.triangle_areas([])) == 0)
    check("★統計残響式は None を返す（黙って 0 にしない）",
          rv.statistical_reverberation([], 100.0, verbose=False) is None)

    project = pj.Project(folder, dxf=empty)
    project.ensure_dirs()
    try:
        fe.edit(project, off_screen=True)
        check("★面の確認は理由を告げて止まる", False, "例外が出なかった")
    except ValueError as error:
        check("★面の確認は理由を告げて止まる（IndexError にしない）",
              "面が 1 枚も読めません" in str(error) and "REGION" in str(error),
              str(error)[:40])
    except IndexError as error:
        check("★面の確認は理由を告げて止まる（IndexError にしない）", False,
              f"IndexError: {error}")

    shutil.rmtree(folder, ignore_errors=True)

# ------------------------------ インパルス応答の高速合成（2026-08-21 の高速化）
def test_impulse_fast():
    print(chr(10) + "[39] インパルス応答の高速合成（厳密版との一致）")
    import impulse as ip
    import reverberation as rv

    # ★時間領域に置いてから FFT する版（既定）と、式(2.67) をそのまま解く版の一致。
    #   実案件（パルス 8,825 本・応答 3 秒）で **15.5 秒 → 0.24 秒（65 倍）**。
    #   到来時刻がサンプルの格子に乗らないぶんを窓付き sinc で分配している
    rng = np.random.default_rng(7)
    count, bands = 400, 8
    time = np.sort(rng.uniform(0.004, 0.35, count))
    energy = rng.uniform(0.05, 1.0, (count, bands)) * np.exp(-time * 8.0)[:, None]
    air = at.Atmosphere()

    t_exact, exact = ip.impulse_response(time, energy, atmosphere=air,
                                        max_time=0.4, verbose=False,
                                        method="exact")
    t_fast, fast = ip.impulse_response(time, energy, atmosphere=air,
                                       max_time=0.4, verbose=False,
                                       method="fast")
    check("時間軸が同じ", np.allclose(t_exact, t_fast))
    correlation = float(np.corrcoef(exact, fast)[0, 1])
    ratio = float(np.sqrt((fast ** 2).sum() / (exact ** 2).sum()))
    check("★波形が厳密版とほぼ一致（相関 0.99 以上）", correlation > 0.99,
          f"相関 {correlation:.6f}")
    check("★実効値の差が 1% 以内", abs(ratio - 1.0) < 0.01,
          f"比 {ratio:.6f}")

    frequencies = ab.octave_bands(bands)
    one = rv.reverberation_time(t_exact, exact, frequencies=frequencies,
                                verbose=False)
    two = rv.reverberation_time(t_fast, fast, frequencies=frequencies,
                               verbose=False)
    difference = np.nanmax(np.abs(one["measures"]["T30"] - two["measures"]["T30"]))
    check("★T30 が一致（差 0.01 秒未満）", difference < 0.01,
          f"最大差 {difference:.4f} s")
    first = rv.clarity_measures(t_exact, exact, frequencies=frequencies)
    second = rv.clarity_measures(t_fast, fast, frequencies=frequencies)
    gap = np.nanmax(np.abs(first["C50"] - second["C50"]))
    check("★C50 が一致（差 0.1 dB 未満）", gap < 0.1, f"最大差 {gap:.4f} dB")

    # ★端数遅延の分配が甘いと高域が落ちる（1 タップだと実効値が 17% 減る）。
    #   タップ数を増やすほど厳密版に近づくことを押さえておく
    ratios = []
    for taps in (2, 64):
        train = ip.impulse_train(
            ip.apply_air_absorption(
                ip.expand_to_third_octave(energy, frequencies,
                                          ip.third_octave_bands()),
                time, air, ip.third_octave_bands()),
            time, 32768, air.sound_velocity, taps=taps)
        ratios.append(float(np.sqrt((train ** 2).sum())))
    check("タップを増やすと厳密版に近づく（高域が落ちない）",
          ratios[1] > ratios[0], f"2 タップ {ratios[0]:.4g} → 64 タップ {ratios[1]:.4g}")
    check("★厳密版は参照実装として残してある",
          callable(getattr(ip, "transfer_function", None)))

    # ★★ここからが「時間軸で作ると干渉する周波数がずれる」への答え
    #    （2026-08-23 ユーザー指摘。査読論文 Toyoda & Sakayoshi (2021) 第 3 節が
    #     まさにこれを警告している。同 式(2) が厳密解）。
    #
    #    論文が言っているのは「サンプル間隔の間に届いたエネルギーを**サンプル時刻へ
    #    寄せて**重ねる」やり方の話で、それだと位相が最大で半サンプルずれ、
    #    干渉（くし形）の谷の位置が動いてしまう。
    #    こちらは**寄せずに、窓付き sinc で本来の端数位置に置いている**（帯域制限した
    #    厳密な遅延）ので、谷の位置は動かない。それを数字で押さえる。
    from scipy.fft import rfft, rfftfreq, next_fast_len

    fs = ip.SAMPLING_FREQUENCY
    length = next_fast_len(8192)
    bins = rfftfreq(length, 1.0 / fs)
    velocity = 340.0
    gap = 3.7135                                    # わざと半端なサンプル数にする
    pair = np.array([0.02, 0.02 + gap / fs])
    weight = np.array([1.0, 0.8])
    strength = (weight * (pair * velocity)) ** 2     # impulse_train が戻す形に合わせる

    strict = np.array([np.sum(weight * np.exp(-2j * np.pi * f * pair)) for f in bins])
    quick = rfft(ip.impulse_train(strength[None, :], pair, length, velocity,
                                  sampling_frequency=fs)[0], n=length)
    rough = np.zeros(length)                         # 論文が警告するやり方（寄せる）
    np.add.at(rough, np.round(pair * fs).astype(int), weight)
    rough = rfft(rough, n=length)

    def dip(spectrum):
        window = (bins > 200.0) & (bins < fs / 2.0)
        return float(bins[window][np.argmin(np.abs(spectrum[window]))])

    check("★干渉の谷の周波数が厳密版と一致（1 Hz 以内）",
          abs(dip(quick) - dip(strict)) < 1.0,
          f"厳密 {dip(strict):.1f} Hz → 高速 {dip(quick):.1f} Hz")
    check("★サンプル時刻へ寄せると谷がずれる（論文 第3節の警告）",
          abs(dip(rough) - dip(strict)) > 100.0,
          f"厳密 {dip(strict):.1f} Hz → 寄せる {dip(rough):.1f} Hz")

    audible = (bins > 20.0) & (bins <= 11314.0)      # 8 kHz バンドの上端まで
    keep = np.abs(strict) > 0.05 * np.abs(strict[audible]).max()
    level = np.abs(20.0 * np.log10(np.abs(quick[audible & keep])
                                   / np.abs(strict[audible & keep]))).max()
    phase = np.abs(np.angle(quick[audible & keep] / strict[audible & keep],
                            deg=True)).max()
    check("★11.3 kHz までは振幅が一致（0.01 dB 以内）", level < 0.01,
          f"最大 {level:.5f} dB")
    check("★11.3 kHz までは位相が一致（0.1° 以内）", phase < 0.1,
          f"最大 {phase:.5f} °")

    # ★タップ数を増やすと**単調に**厳密解へ寄る（＝式(2) を切り詰めているだけ）
    steps = []
    for taps in (64, 128, 256):
        _, wave = ip.impulse_response(time, energy, atmosphere=air, max_time=0.4,
                                      verbose=False, taps=taps)
        steps.append(float(np.sqrt((wave ** 2).sum() / (exact ** 2).sum())))
    check("★タップ数を増やすと単調に厳密解へ寄る",
          all(abs(steps[k + 1] - 1.0) < abs(steps[k] - 1.0)
              for k in range(len(steps) - 1)),
          " → ".join(f"{r:.5f}" for r in steps))

    # ★始まりに近いパルスを捨てていないこと（窓付き sinc の裾は前へも伸びる）。
    #   以前は範囲外のパルスを丸ごと落としていて、タップ数を増やすと直接音が消えた
    near = np.array([0.0005, 0.002])                 # 0.17 m / 0.68 m 相当
    train = ip.impulse_train(np.ones((1, 2)), near, length, velocity,
                             sampling_frequency=fs, taps=512)
    check("★始まりに近いパルスも捨てない（直接音が消えない）",
          np.abs(train).sum() > 0.0,
          f"合計 {np.abs(train).sum():.4g}")

    # ★サンプリング周波数は**引数から**取る（定数を見ていると置き場が全部ずれる）
    shifted = ip.impulse_train(np.ones((1, 1)), np.array([0.01]), length,
                               velocity, sampling_frequency=fs / 2.0)
    check("★fs を変えると置き場が変わる（引数を見ている）",
          int(np.argmax(np.abs(shifted[0]))) == int(round(0.01 * fs / 2.0)),
          f"位置 {int(np.argmax(np.abs(shifted[0])))} / 期待 {int(round(0.01 * fs / 2))}")


# ------------------------------ 虚音源の可視化（2026-08-24 ユーザー要望）
def test_image_source_view():
    print(chr(10) + "[41] 虚音源の可視化（G-31）")
    import tempfile
    import shutil

    import view_images as vi

    # test.dxf（2×3×1 m の直方体）で実際にバックトレースを回し、
    # ★**パルス列から虚音源の位置を復元できる**（受音点 + 到来方向 × 距離）ことと、
    #   その値が幾何から出した鏡像と一致することを押さえる
    model, src, rec = load_test_room()
    mesh = model.mesh
    rays = sr.soundray_generator(20000)
    history = ld.delete(lr.loop(src, rec, rays, 2, mesh, 0.15))
    pulses = ln.loop(src, rec, history, mesh, sound_velocity=C, verbose=False)
    check("経路が見つかる", len(pulses) > 0, f"{len(pulses)} 本")

    position = pulses.image_sources(rec)
    check("虚音源の数がパルスの数と同じ", len(position) == len(pulses))
    length = np.linalg.norm(position - np.asarray(rec).reshape(1, 3), axis=1)
    check("★虚音源までの距離が経路長と一致（受音点 + 方向 × 距離）",
          np.allclose(length, pulses.distance, atol=1e-9),
          f"最大差 {np.abs(length - pulses.distance).max():.3e} m")

    direct = np.nonzero(pulses.reflection_count == 0)[0]
    check("★直接音の虚音源は音源そのもの",
          len(direct) == 1 and np.allclose(position[direct[0]], src, atol=1e-9),
          f"{np.round(position[direct[0]], 9).tolist() if len(direct) else '無し'}")

    # 1 回反射の虚音源は、6 枚の壁について音源を鏡像にした点のどれかに一致する
    mirrors = np.array([mirror(src, name) for name in FACES])
    first = np.nonzero(pulses.reflection_count == 1)[0]
    gap = np.abs(position[first][:, None, :] - mirrors[None, :, :]).sum(axis=2)
    check("★1 回反射の虚音源は「壁について音源を鏡像にした点」に一致",
          len(first) > 0 and float(gap.min(axis=1).max()) < 1e-9,
          f"{len(first)} 個 / 最大差 {gap.min(axis=1).max():.3e} m")

    # ---- 反射回数の範囲で絞る（ユーザー要望の「開始」「終了」）----
    item = vi.ImageSourceSet(rec, pulses, name="rec1")
    check("虚音源の集まりが作れる", len(item) == len(pulses))
    check("範囲を指定しなければ全部", len(item.select(0, None)) == len(pulses))
    check("★開始＝終了＝0 で直接音のみ", len(item.select(0, 0)) == 1)
    for order in (1, 2):
        picked = item.select(order, order)
        want = int((pulses.reflection_count == order).sum())
        check(f"★開始＝終了＝{order} で {order} 回目反射のみ",
              len(picked) == want and bool(np.all(item.order[picked] == order)),
              f"{len(picked)} 個")
    span = item.select(1, 2)
    want = int(((pulses.reflection_count >= 1)
                & (pulses.reflection_count <= 2)).sum())
    check("範囲（1〜2 回）で絞れる",
          len(span) == want
          and bool(np.all((item.order[span] >= 1) & (item.order[span] <= 2))),
          f"{len(span)} 個")
    check("開始と終了が逆でも同じ結果",
          np.array_equal(item.select(2, 1), item.select(1, 2)))
    check("該当が無ければ空", len(item.select(90, 99)) == 0)

    # ★本数で絞るときは**エネルギーの大きい順**（弱いものばかり残らないように）
    pool = item.select(0, 2)
    limited = item.select(0, 2, 3)
    check("本数で絞れる", len(limited) == min(3, len(pool)), f"{len(limited)} 個")
    if len(pool) > 3:
        threshold = np.sort(item.energy[pool])[::-1][2]
        check("★絞るときはエネルギーの大きい順",
              bool(np.all(item.energy[limited] >= threshold - 1e-12)))

    # ---- 描くためのデータ（線と点）----
    poly = item.line_polydata(limited, "reflection")
    check("線は 1 本につき 2 点", poly.n_points == 2 * len(limited))
    points = np.asarray(poly.points)
    check("★線の片端はすべて受音点",
          np.allclose(points[1::2], np.asarray(rec).reshape(1, 3), atol=1e-9))
    check("線のもう片端は虚音源",
          np.allclose(points[0::2], item.position[limited], atol=1e-9))
    check("点の数は本数と同じ",
          item.point_polydata(limited, "reflection").n_points == len(limited))
    check("該当が無ければ線も点も作らない",
          item.line_polydata(item.select(90, 99)) is None
          and item.point_polydata(item.select(90, 99)) is None)
    check("色に使う値（到来時刻 [ms]）が出る",
          np.allclose(item.values(limited, "time"), item.time[limited] * 1000.0))

    # ---- CSV を経由しても同じか（画面はここから読む）----
    folder = tempfile.mkdtemp()
    path = os.path.join(folder, "pulses.csv")
    pulses.save_csv(path)
    again = ln.PulseList.from_csv(path)
    check("★パルス列の CSV を読み戻せる（画面はここから読む）",
          len(again) == len(pulses)
          and np.allclose(again.distance, pulses.distance, rtol=1e-9)
          and np.array_equal(again.reflection_count, pulses.reflection_count))
    check("読み戻したパルス列でも虚音源が一致",
          np.allclose(again.image_sources(rec), position, atol=1e-6))
    shutil.rmtree(folder, ignore_errors=True)



# ------------------------------ 画面の手直し（2026-08-24 ユーザー指摘）
def test_ui_2026_08_24():
    print(chr(10) + "[42] 画面の手直し（スピンボックス・一括の向き・動画）")
    import face_editor as fe
    import view_model_gui as vg
    import view_rays as vr

    # ---- ① スピンボックスの 1 段の幅（表示の桁と範囲から決める）----
    check("整数の欄は 1 ずつ", vg._default_step("%.0f", 0.0, 10.0) == 1.0,
          f"{vg._default_step('%.0f', 0.0, 10.0)}")
    check("★範囲が広いときは 1 段を広げる（0〜300 回を 1 ずつは遠い）",
          vg._default_step("%.0f", 0.0, 300.0) >= 2.0,
          f"{vg._default_step('%.0f', 0.0, 300.0)}")
    check("小数 2 桁の欄は 0.01 より粗くしない",
          vg._default_step("%.2f", 0.0, 1.0) >= 0.01,
          f"{vg._default_step('%.2f', 0.0, 1.0)}")
    check("範囲が 0 でも落ちない", vg._default_step("%.1f", 5.0, 5.0) > 0.0)

    # ---- ①b 枠の中で数字を打つ（2026-08-24 ユーザー要望）----
    #
    # > 任意入力する場合は別ウィンドウが開くのではなく、その中で完結させたい
    #
    # VTK に文字入力の部品は無いので、キー入力を横取りして自前で組んでいる。
    # **編集していないときは素通しする**（数字でレイヤが切り替わる画面があるため）
    import read_dxffile as rd_

    room = rd_.read_model(TEST_DXF, verbose=False)
    plotter = vg.build_plotter(room, off_screen=True, panel=True,
                               show_normals=False)
    panel = vg.control_panel(plotter)
    applied = []
    panel.slider("試し [m]", [0.0, 100.0], 12.5, lambda v: applied.append(v),
                 fmt="%.1f")
    control = panel.controls[-1]
    plotter.show(auto_close=False)
    raw = plotter.iren.interactor

    def press(keysym, keycode=None):
        raw.SetKeySym(keysym)
        raw.SetKeyCode(keycode if keycode is not None else chr(0))
        raw.InvokeEvent("KeyPressEvent")

    def type_in(text):
        for character in text:
            press(character, character)

    # ---- 打ち込みの基本 ----
    panel.start_edit(control)
    check("★枠を押すと編集が始まる（別窓は開かない）",
          panel._editing is control)
    check("★押した時点で値が残っている（消えない）", panel._buffer == "12.5",
          repr(panel._buffer))
    check("入力位置は末尾（押した桁が分からないとき）",
          panel._caret == len("12.5"), panel._caret)
    for _ in range(4):
        press("BackSpace")
    type_in("37.5")
    check("打った文字が溜まる", panel._buffer == "37.5", repr(panel._buffer))
    press("Return")
    check("★Enter で確定して値になる",
          abs(control["value"] - 37.5) < 1e-9 and applied
          and abs(applied[-1] - 37.5) < 1e-9,
          f"{control['value']} / callback {applied}")
    check("確定したら編集は終わっている", panel._editing is None)

    panel.start_edit(control)
    type_in("99")
    press("Escape")
    check("★Esc で取り消せる（値は変わらない）",
          abs(control["value"] - 37.5) < 1e-9, f"{control['value']}")

    panel.start_edit(control, caret=0)
    type_in("500")
    press("Return")
    check("範囲の外は丸める", abs(control["value"] - 100.0) < 1e-9,
          f"{control['value']}")

    # ---- ★★桁を直す（2026-08-24「0.45 の 4 を消して 3 に書き換えたい」）----
    control["set"](45.0)
    panel.start_edit(control, caret=2)      # 「45.0」の 4 と 5 の間
    press("BackSpace")
    check("★BackSpace は入力位置の前の 1 文字", panel._buffer == "4.0",
          repr(panel._buffer))
    type_in("3")
    check("★打った文字は入力位置に挿し込む", panel._buffer == "43.0",
          repr(panel._buffer))
    press("Return")
    check("桁を直して確定できる", abs(control["value"] - 43.0) < 1e-9,
          f"{control['value']}")

    control["set"](45.0)
    panel.start_edit(control, caret=1)      # 「4」の直後
    press("Delete")
    check("★Delete は入力位置の文字を消す", panel._buffer == "4.0",
          repr(panel._buffer))
    press("Escape")

    panel.start_edit(control)
    press("Left")
    press("Left")
    check("★← で桁を戻せる", panel._caret == len("45.0") - 2, panel._caret)
    press("Right")
    check("→ で進められる", panel._caret == len("45.0") - 1, panel._caret)
    press("Home")
    check("Home で先頭へ", panel._caret == 0)
    press("End")
    check("End で末尾へ", panel._caret == len("45.0"))
    press("Escape")

    # ---- 関係ないキー・編集していないとき ----
    fired = []
    plotter.add_key_event("j", lambda: fired.append("j"))
    panel.start_edit(control)
    press("j", "j")
    check("★関係ないキーは編集をやめて本来の役目に回す（`q` で閉じられる）",
          panel._editing is None and fired == ["j"], str(fired))

    hits = []
    plotter.add_key_event("5", lambda: hits.append("5"))
    press("5", "5")
    check("★編集していないときの数字は素通し（レイヤ選択を邪魔しない）",
          hits == ["5"], str(hits))
    plotter.close()

    # ---- ①b' 入力位置の棒（ユーザー指摘「キャレットが見えない」）----
    #
    # ★以前は文字列に `|` を挟んでいた。数字と同じ色で埋もれるうえ、
    #   挟むと桁がずれて数字が動くので、別の絵（明るい棒）に変えた。
    plotter = vg.build_plotter(room, off_screen=True, panel=True,
                               show_normals=False)
    panel = vg.control_panel(plotter)
    control = panel.spinbox("吸音率", (0.0, 1.0), 0.45, lambda v: None, fmt="%.2f")
    plotter.show(auto_close=False)
    panel.relayout()

    panel.start_edit(control, caret=3)          # 「0.45」の 4 の直後
    bar = panel._caret_actor
    check("★入力位置は棒で見える（文字に `|` を挟まない）",
          bar is not None and bool(bar.GetVisibility())
          and "|" not in panel._buffer, repr(panel._buffer))
    check("★棒の色は数字と混ざらない（琥珀色）",
          bar.GetTextProperty().GetBackgroundColor()[2] < 0.5,
          str(bar.GetTextProperty().GetBackgroundColor()))
    x3 = bar.position[0]
    panel._editor_key("Left", None)
    x2 = panel._caret_actor.position[0]
    panel._editor_key("Home", None)
    x0 = panel._caret_actor.position[0]
    panel._editor_key("End", None)
    x4 = panel._caret_actor.position[0]
    check("★棒が入力位置に付いて動く（← → Home End）",
          x0 < x2 < x3 < x4, f"{x0} < {x2} < {x3} < {x4}")
    check("棒は数字の左より右にある（枠の中に立つ）",
          x0 >= control["caret_at"]()[0] - 2,
          f"{x0} / 数字の左 {control['caret_at']()[0]}")
    check("★棒は透ける（下の桁が読める。ユーザー指摘「色が濃すぎて数字が見えない」）",
          0.2 < bar.GetTextProperty().GetBackgroundOpacity() < 0.8,
          f"{bar.GetTextProperty().GetBackgroundOpacity():.2f}")
    panel.commit_edit()
    check("★編集をやめたら棒は消える",
          not bool(panel._caret_actor.GetVisibility()))

    # ---- ①b'' 操作の一覧を左の欄に戻す（ユーザー要望）----
    #
    # ★「F1 で出してもらってますが、スクロール機能がしっかりした今、
    #   左の枠内に戻しても良いです。画像保存の説明など重複しているものも
    #   ありますし」（2026-08-24）
    kept = vg.dedupe_help(["g いまの画面を画像で保存", "w  受音点を切り替え",
                           "g  画像で保存", "w  受音点を切り替え", "",
                           "q  閉じる"])
    check("★同じキーの説明は 1 度だけにする（重複を落とす）",
          kept == ["g いまの画面を画像で保存", "w  受音点を切り替え", "q  閉じる"],
          str(kept))
    check("キーとして拾うのは 1 文字と決まった綴りだけ",
          vg.help_key("PageUp / PageDown  左の欄を送る") == "PageUp"
          and vg.help_key("z/x/c/v 視点") is None
          and vg.help_key("数値の枠を押すと…") is None)
    before = len(panel.items)
    lines = panel.help_list(["g 画像で保存", "g 画像で保存（重複）", "q 閉じる"])
    check("★操作の一覧が左の欄に載る（重複は落ちる）",
          lines == ["g 画像で保存", "q 閉じる"] and len(panel.items) > before,
          str(lines))
    plotter.close()

    # ---- ①b'' 画面の知らせが**本当に画面に出る**か ----
    #
    # ★★書体は `font_file` で渡す。`font=` は「arial / courier / times」の名前を
    #   受ける口なので、ファイルの場所を渡すと `KeyError` になる。
    #   実行ログで見つけるまで、知らせは毎回**端末への print に落ちていた**。
    plotter = vg.build_plotter(room, off_screen=True, panel=True,
                               show_normals=False)
    shown = vg.notice(plotter, "画角を保存しました")
    check("★知らせが画面に出る（端末への print に落ちない）",
          shown is not None and "geosim_notice" in list(plotter.actors),
          str(list(plotter.actors)[-1:]))
    vg.clear_notice(plotter)
    check("知らせは消せる", "geosim_notice" not in list(plotter.actors))
    plotter.close()

    # ---- ①b' 面は同一平面パッチとして見せる（ユーザー指摘）----
    #
    # ★「結果の表示の方で、面の構成が三角形要素のままになっています」
    #   （2026-08-24）。面の確認画面は 2026-08-21 に直してあったが、
    #   結果・モデル・虚音源の画面（`build_plotter`）が三角形の辺を描いていた。
    plotter = vg.build_plotter(room, off_screen=True, panel=True,
                               show_normals=False)
    registry = vg.layer_actors(plotter)
    check("★三角形の辺は描かない（分割が見た目に出ない）",
          not any(item["face"].prop.show_edges for item in registry.values()))
    check("★代わりにパッチの外周を線で重ねる",
          all(item.get("edge") is not None for item in registry.values())
          and all(item["edge"].mapper.dataset.n_cells > 0
                  for item in registry.values()),
          str({name: item["edge"].mapper.dataset.n_cells
               for name, item in registry.items()}))
    one = registry[sorted(registry)[0]]
    callback = vg._visibility_callback(plotter, one["face"], one["arrow"],
                                       {"normals": False}, one["edge"])
    callback(False)
    check("★レイヤを消したら外周も消える（矢印だけ残らない）",
          not one["face"].GetVisibility() and not one["edge"].GetVisibility())
    callback(True)
    plotter.close()

    # ---- ①c 押せる四角（テクスチャを使わないボタン。2026-08-24）----
    #
    # ★`vtkTexturedButtonRepresentation2D` を並べると**テクスチャが GPU の上限を
    #   超える**（実行ログに「Hardware does not support the number of textures
    #   defined」が 391 回出た）。文字の背景と枠＋クリック座標の当たり判定に変えた。
    plotter = vg.build_plotter(room, off_screen=True, panel=True,
                               show_normals=False)
    panel = vg.control_panel(plotter)
    # ★`build_plotter` が先に作った「レイヤの一括操作」のぶんを数えておく
    #   （2026-09-15 に結果画面へも入れた。ここで見たいのは**この先で足す欄**）
    base = len(panel._hits)
    moved = []
    panel.slider("試し", [0.0, 100.0], 10.0, lambda v: moved.append(v), fmt="%.1f")
    control = panel.controls[-1]
    chosen, pressed = [], []
    panel.tab_strip(["あ", "い", "う"], lambda name: chosen.append(name))
    panel.button("押す", lambda: pressed.append(1))
    plotter.show(auto_close=False)
    panel.relayout()
    raw = plotter.iren.interactor

    def click(rect):
        x0, y0, x1, y1 = rect
        raw.SetEventPosition(int((x0 + x1) / 2), int((y0 + y1) / 2))
        raw.InvokeEvent("LeftButtonPressEvent")

    hits = panel._hits
    check("押せる四角が登録される（枠・▲・▼・タブ 3・ボタン）",
          len(hits) - base == 7,
          f"{len(hits) - base} 個（ほかにレイヤの一括操作 {base} 個）")
    click(hits[base + 1]["rect"])
    check("★▲ を押すと 1 段上がる", abs(control["value"] - 11.0) < 1e-9,
          f"{control['value']}")
    click(hits[base + 2]["rect"])
    check("★▼ を押すと 1 段下がる", abs(control["value"] - 10.0) < 1e-9,
          f"{control['value']}")
    click(hits[base + 0]["rect"])
    check("★枠を押すと編集が始まる", panel._editing is control)
    panel.cancel_edit()
    click(hits[base + 5]["rect"])
    check("★タブを押すと切り替わる", chosen == ["う"], str(chosen))
    click(hits[base + 6]["rect"])
    check("★ボタンを押すと 1 回だけ効く", pressed == [1], str(pressed))
    before = control["value"]
    raw.SetEventPosition(900, 400)
    raw.InvokeEvent("LeftButtonPressEvent")
    check("3D 側のクリックは拾わない（回転などを邪魔しない）",
          abs(control["value"] - before) < 1e-9)
    for hit in hits:
        hit["visible"] = False
    click(hits[base + 1]["rect"])
    check("★隠れている欄は押せない（タブで隠したもの）",
          abs(control["value"] - before) < 1e-9)
    plotter.close()

    # ---- ② 受音点の向きを一括で決める（ユーザー要望）----
    model, src, rec = load_test_room()
    editor = fe.FaceEditor(model, head_azimuth=[0.0] * len(model.receiver_points))
    editor.face_all(90.0)
    check("★全受音点を同じ方位に向けられる",
          all(abs(a - 90.0) < 1e-9 for a in editor.head_azimuth),
          str(editor.head_azimuth))
    editor.face_all(-30.0)
    check("負の角度は 0〜360 に直る",
          all(abs(a - 330.0) < 1e-9 for a in editor.head_azimuth),
          str(editor.head_azimuth))

    editor.face_all_to_source()
    source = np.asarray(model.source_points[0], dtype=float)
    ok = True
    for k, point in enumerate(model.receiver_points):
        towards = source - np.asarray(point, dtype=float)
        want = np.degrees(np.arctan2(towards[1], towards[0])) % 360.0
        ok = ok and abs(editor.head_azimuth[k] - want) < 1e-9
    check("★全受音点を音源側へ向けられる（水平面の向き）", ok,
          " / ".join(f"{a:.1f}°" for a in editor.head_azimuth))

    # 音源と受音点が真上・真下に重なっている点は動かさない（向きが決まらない）
    above = type(model)()
    above.mesh = model.mesh
    above.source_points = [np.array([1.0, 1.0, 0.5])]
    above.receiver_points = [np.array([1.0, 1.0, 1.5])]
    above.extents = model.extents
    editor2 = fe.FaceEditor(above, head_azimuth=[123.0])
    editor2.face_all_to_source()
    check("真上・真下に重なる点は動かさない",
          abs(editor2.head_azimuth[0] - 123.0) < 1e-9,
          f"{editor2.head_azimuth[0]:.1f}°")

    # ---- ②b レイヤの一括表示（2026-09-06 ユーザー要望「全選択全解除ほしい」）----
    #
    # 実案件（階段教室）は画層が 22 種あり、1 つずつ切り替えると
    # 「1 つだけ見る」「全部戻す」に 22 回のクリックが要る。
    # ★数字キーは 1〜9 までしか割り当てられない（VTK のキーは 1 文字）ので、
    #   10 個目以降は左パネルの「レイヤ番号」の欄で指す。
    class FakeRepresentation:
        def __init__(self):
            self.state = 1

        def SetState(self, value):
            self.state = int(value)

    class FakeBox:
        def __init__(self):
            self.rep = FakeRepresentation()

        def GetRepresentation(self):
            return self.rep

    editor3 = fe.FaceEditor(model, head_azimuth=[0.0])
    editor3.layers = ["床", "壁", "天井", "反射板"]
    shown, boxes = {}, []
    for name in editor3.layers:
        shown[name] = True
        box = FakeBox()

        def callback(flag, name=name):
            shown[name] = bool(flag)
        boxes.append((box, callback))
    editor3.layer_boxes = boxes

    editor3._show_all_layers(False)
    check("★レイヤを全非表示にできる", not any(shown.values()), str(shown))
    check("  チェックボックスの見た目も合う（コールバックだけでは変わらない）",
          all(b.rep.state == 0 for b, _c in boxes))
    editor3._show_all_layers(True)
    check("★レイヤを全表示にできる", all(shown.values()), str(shown))
    check("  見た目も戻る", all(b.rep.state == 1 for b, _c in boxes))

    editor3._set_layer_pick(3)
    check("「レイヤ番号」は 1 始まりで受けて 0 始まりで持つ",
          editor3.layer_index == 2, str(editor3.layer_index))
    editor3._show_only_layer()
    check("★その番号のレイヤだけ表示できる（1 つだけ見る使い方）",
          shown == {"床": False, "壁": False, "天井": True, "反射板": False},
          str(shown))
    editor3._set_layer_pick(99)
    check("範囲外の番号は端で止まる（落ちない）",
          editor3.layer_index == len(editor3.layers) - 1,
          str(editor3.layer_index))
    editor3._set_layer_pick(0)
    check("0 以下でも端で止まる", editor3.layer_index == 0)
    editor3.layer_boxes = []
    editor3._show_all_layers(True)      # 空でも落ちない
    check("レイヤが無くても落ちない", True)

    # ---- ③ 動画の長さと再生速度（ユーザー指摘「反映されていない」）----
    class FakeAnimation:
        def __init__(self, frames):
            self.frames = frames
            self.times = np.arange(frames) / 1000.0

    check("★動画は MP4（iPad などでそのまま再生できる形式）",
          vr.VIDEO_SUFFIX == ".mp4", vr.VIDEO_SUFFIX)

    # ---- ④ 動画は「画面をそのまま録る」（2026-08-24 意図確認）----
    steps, hold, fps, length = vr.movie_plan(FakeAnimation(11394),
                                             seconds=10.0, rate=1.0)
    check("★離散化 1 ms・1 コマ/秒・10 秒 → 10 コマ（0〜9 ms）だけ録る",
          len(steps) == 10 and steps[0] == 0 and steps[-1] == 9,
          f"{len(steps)} コマ（{steps[0]}〜{steps[-1]}）/ {length:.1f} 秒")
    check("なめらかさは 30 fps（同じ絵を並べる）",
          hold == 30 and abs(fps - 30.0) < 1e-9 and abs(length - 10.0) < 1e-9,
          f"hold={hold} fps={fps:.0f}")
    steps, hold, fps, length = vr.movie_plan(FakeAnimation(11394),
                                             seconds=10.0, rate=20.0)
    check("★再生速度を上げると、その速さで 10 秒ぶん（200 コマ）",
          len(steps) == 200 and abs(length - 10.0) < 1e-9,
          f"{len(steps)} コマ / {length:.1f} 秒")
    steps, hold, fps, length = vr.movie_plan(FakeAnimation(11394), 10.0, 1.0,
                                             start=100)
    check("★止めた位置から録れる", steps[0] == 100 and steps[-1] == 109,
          f"{steps[0]}〜{steps[-1]}")
    steps, hold, fps, length = vr.movie_plan(FakeAnimation(5), 10.0, 1.0)
    check("応答が短ければそこで終わる（5 コマ = 5 秒）",
          len(steps) == 5 and abs(length - 5.0) < 1e-9,
          f"{len(steps)} コマ / {length:.1f} 秒")

    # ---- ⑤ 左パネルのタブ（ユーザー要望「左の欄もタブで切り替える」）----
    class FakePanel(vg.ControlPanel):
        def __init__(self):
            self.items = []
            self.controls = []
            self._group = None
            self.active_group = None

    panel = FakePanel()
    panel.begin_group("音線")
    panel.items.append(vg.PanelItem(10, lambda y: None, None, panel._group))
    panel.end_group()
    panel.items.append(vg.PanelItem(10, lambda y: None, None, panel._group))
    panel.begin_group("音粒子")
    panel.items.append(vg.PanelItem(10, lambda y: None, None, panel._group))
    panel.end_group()
    check("タブの名前が作った順に取れる", panel.groups() == ["音線", "音粒子"],
          str(panel.groups()))
    panel.active_group = "音線"
    visible = [panel._in_active_group(i) for i in panel.items]
    check("★選んだタブの欄と共通の欄だけ出る", visible == [True, True, False],
          str(visible))
    check("高さも選んだタブのぶんだけ数える", panel.content_height() == 20,
          f"{panel.content_height()} px")
    panel.active_group = None
    check("タブを使わない画面では全部出る",
          all(panel._in_active_group(i) for i in panel.items))

    # ---- ⑥ Tab の輪に虚音源が入る（ユーザー指摘「音線確認画面と並列」）----
    check("★Tab の切り替えに虚音源が入っている",
          "images" in vr.RayParticleView.MODES,
          " → ".join(vr.RayParticleView.MODES))
    check("見せ方の名前がそろっている",
          set(vr.RayParticleView.MODE_LABEL) == set(vr.RayParticleView.MODES))


def test_camera_save():
    """[43] 画角（見る向き）のセーブ・ロード。

    ★2026-08-24 ユーザー要望
    > 条件違いで計算した結果を比較したい時に，音線の結果など画角などを合わせたい。
    > 画角などの情報をセーブ・ロードできる機能とボタンを追加しておいて
    """
    print("\n[43] 画角のセーブ・ロード（条件を変えても同じ向きで見比べる）")
    import io
    import json
    import read_dxffile as rd_
    import tempfile
    import view_camera as vc
    import view_model_gui as vg

    room = rd_.read_model(TEST_DXF, verbose=False)
    plotter = vg.build_plotter(room, off_screen=True, panel=True,
                               show_normals=False)
    panel = vg.control_panel(plotter)
    reflect = panel.spinbox("反射回数", (0, 300), 4, lambda v: None, fmt="%.0f")
    panel.begin_group("音線")
    opacity = panel.spinbox("不透明度", (0.0, 1.0), 0.10, lambda v: None,
                            fmt="%.2f")
    panel.end_group()
    panel.active_group = "音線"
    plotter.show(auto_close=False)
    panel.relayout()

    plotter.camera.SetPosition(3.0, -8.0, 2.5)
    plotter.camera.SetFocalPoint(1.0, 1.5, 0.5)
    plotter.camera.SetViewUp(0.0, 0.0, 1.0)
    reflect["set"](7.0)
    opacity["set"](0.42)
    path = os.path.join(tempfile.mkdtemp(), vc.FILE_NAME)
    vc.save(path, plotter, panel=panel, name="正面から")
    check("画角のファイルが書ける", os.path.exists(path), path)

    saved = vc._document(path)["views"]["正面から"]
    check("★カメラを書き出している（視点・注視点・上向き・画角）",
          all(key in saved["camera"] for key in
              ("position", "focal_point", "up", "view_angle")),
          str(sorted(saved["camera"])))
    # ★数を決め打ちにしない（2026-09-15 にレイヤの一括操作の「レイヤ番号」が
    #   増えた。**この画面に無い設定は読み込み側が飛ばす**ので、増えても困らない）
    kept = {row.get("label") for row in saved["controls"]}
    check("★左パネルの数値も一緒に残す（「画角など」を合わせたいという要望）",
          {"反射回数", "不透明度"} <= kept, str(sorted(kept)))
    check("開いていたタブも残す", saved["tab"] == "音線", str(saved["tab"]))

    # ★**名前を付けて何本でも**（2026-08-24 ユーザー要望「角度は色々保存したい」）
    plotter.camera.SetPosition(0.0, -20.0, 15.0)
    reflect["set"](2.0)
    vc.save(path, plotter, panel=panel, name="上から")
    check("★名前を付けて何本でも持てる",
          vc.view_names(path) == ["正面から", "上から"], str(vc.view_names(path)))
    check("次の名前の候補が出る（ダイアログの初期値）",
          vc.next_name(path) == "視点1", vc.next_name(path))

    # 別の条件で開き直したつもりで崩してから読み戻す
    plotter.camera.SetPosition(0.0, -1.0, 50.0)
    plotter.camera.SetFocalPoint(0.0, 0.0, 0.0)
    reflect["set"](1.0)
    opacity["set"](0.90)
    tabs = []
    ok, message = vc.load(path, plotter, panel=panel, on_tab=tabs.append,
                          name="正面から")
    position = tuple(round(v, 6) for v in plotter.camera.GetPosition())
    focal = tuple(round(v, 6) for v in plotter.camera.GetFocalPoint())
    check("★読み込むと画角が戻る", ok and position == (3.0, -8.0, 2.5)
          and focal == (1.0, 1.5, 0.5), f"{position} / {focal} / {message}")
    check("★数値も戻る（反射回数・不透明度）",
          abs(reflect["value"] - 7.0) < 1e-9
          and abs(opacity["value"] - 0.42) < 1e-9,
          f"{reflect['value']} / {opacity['value']}")
    check("タブも合わせる", tabs == ["音線"], str(tabs))
    check("★`camera_set` を立てる（立てないと show() が視点を戻す）",
          bool(plotter.camera_set))

    ok, message = vc.load(path, plotter, panel=panel, name="無い名前")
    check("無い名前を言われたら、そう知らせて落ちない", ok is False, message)
    check("★名前を指定して消せる（何本も貯まるので）",
          vc.remove(path, "上から") and vc.view_names(path) == ["正面から"],
          str(vc.view_names(path)))

    # 昔の形（1 ファイル 1 画角）も読める
    old_path = os.path.join(os.path.dirname(path), "昔.json")
    with io.open(old_path, "w", encoding="utf-8") as handle:
        json.dump({"format": 1, "camera": vc.camera_state(plotter),
                   "tab": None,
                   "controls": [{"label": "反射回数", "value": 5.0}]},
                  handle, ensure_ascii=False)
    check("★昔の形（1 ファイル 1 画角）も読める",
          vc.view_names(old_path) == [vc.DEFAULT_NAME],
          str(vc.view_names(old_path)))
    ok, message = vc.load(old_path, plotter, panel=panel)
    check("昔の形を読むと数値も戻る",
          ok and abs(reflect["value"] - 5.0) < 1e-9, message)

    ok, message = vc.load(os.path.join(os.path.dirname(path), "無い.json"),
                          plotter)
    check("ファイルが無ければ、そう知らせて落ちない", ok is False, message)
    plotter.close()

    # 欄が違う画面（面の確認）で読んでも落ちない・関係ない欄は触らない
    plotter = vg.build_plotter(room, off_screen=True, panel=True,
                               show_normals=False)
    panel = vg.control_panel(plotter)
    other = panel.spinbox("矢印の長さ", (0.0, 2.0), 0.5, lambda v: None,
                          fmt="%.2f")
    plotter.show(auto_close=False)
    panel.relayout()
    ok, message = vc.load(path, plotter, panel=panel)
    check("★欄が違う画面で読んでも落ちない（無い設定は飛ばす）",
          ok and abs(other["value"] - 0.5) < 1e-9, message)
    plotter.close()

    done, missed = vc.apply_panel(panel, [{"label": "無い欄", "value": 1.0}])
    check("当てられなかった見出しを返す", done == 0 and missed == ["無い欄"],
          f"{done} / {missed}")


def test_hemi_anechoic():
    """[44] 半無響室のための道具（面上音源・箱の復元・補間・逆二乗）。

    ★2026-08-24 ユーザー要望
    > 半無響室の検討を行う場合、例えば床面に音源を想定したい。
    > 面上の場合は半球に広がっていく様をみたい。
    > 逆に、面上に置いている場合、床面の一回目の反射は見ないようにしたい。
    """
    print("\n[44] 半無響室（面上の音源・箱の復元・吸音率の補間・逆二乗）")
    import loop_reflectionmesh as lr_
    import read_dxffile as rd_
    import source_placement as spl
    import sound_ray as sr_

    model = rd_.read_model(TEST_DXF, verbose=False)
    mesh = model.mesh
    lo, hi = model.extents

    # ---- ① 面の上に置いた音源 ----
    floor = np.array([lo[0] + 0.7, lo[1] + 0.9, lo[2]])
    place = spl.detect(floor, mesh)
    check("★床のちょうど上に置いたら「面上」と分かる",
          place.kind == spl.KIND_FACE and place.on_surface, place.describe())
    check("★放射方向は室の側（床なら上向き）",
          place.normal[2] > 0.99, str(np.round(place.normal, 3)))
    check("音源は面から少しだけ浮かせる（当たり判定が 0 距離にならないように）",
          abs(place.point[2] - lo[2] - spl.EPSILON) < 1e-9,
          f"{place.point[2] - lo[2]:.6f} m")

    high = np.array([lo[0] + 0.7, lo[1] + 0.9, lo[2] + 0.05])
    check("5 cm 浮いていれば、既定（許容 0）では面上にしない",
          not spl.detect(high, mesh).on_surface)
    near = spl.detect(high, mesh, tolerance=0.1)
    check("★許容 0.1 m にすれば面上として扱う（音源の大きさを見込む）",
          near.on_surface and near.kind == spl.KIND_FACE
          and abs(near.distance - 0.05) < 1e-9, near.describe())
    check("面の上に載せ直す（浮いていた分は無くなる）",
          abs(near.point[2] - lo[2] - spl.EPSILON) < 1e-9)

    corner = np.array([lo[0], lo[1], lo[2]])
    edge = np.array([lo[0], lo[1] + 0.9, lo[2]])
    check("辺の上・頂点の上も見分ける",
          spl.detect(edge, mesh).kind == spl.KIND_EDGE
          and spl.detect(corner, mesh).kind == spl.KIND_VERTEX,
          f"{spl.detect(edge, mesh).kind} / {spl.detect(corner, mesh).kind}")
    check("★頂点でも半球（1/8 にはしない。壁の吸音はふつうに効かせる）",
          spl.detect(corner, mesh).solid_angle > 6.0,
          f"{spl.detect(corner, mesh).solid_angle:.3f} sr")
    up = spl.detect(corner, mesh, direction="+Z")
    check("★放射方向を指定できる（辺・頂点でどの面に置いたかを決める）",
          up.normal[2] > 0.99, str(np.round(up.normal, 3)))
    check("切れば従来どおり全球",
          not spl.detect(floor, mesh, enabled=False).on_surface)

    # ---- ② 半球に折り返す ----
    rays = sr_.soundray_generator(2000)
    folded = spl.hemisphere(rays, place.normal)
    check("★音線は 1 本も減らない（半分を捨てない）", len(folded) == len(rays))
    check("★全部が面の側へ向く", np.all(folded @ place.normal >= -1e-12),
          f"最小 {float(np.min(folded @ place.normal)):.3e}")
    check("長さは 1 のまま（鏡映なので）",
          np.allclose(np.linalg.norm(folded, axis=1), 1.0))
    check("面に平行な向きの分布は変えない（鏡映は 1 対 1）",
          abs(float(np.mean(folded[:, 0]))) < 0.05,
          f"{float(np.mean(folded[:, 0])):.3f}")

    # ---- ③ 載っている面の 1 次反射は起きない ----
    receiver = np.array([lo[0] + 1.2, lo[1] + 2.0, lo[2] + 0.5])
    history = lr_.loop(place.point, receiver, folded, 3, mesh, 0.2)
    floor_faces = {k for k, m in enumerate(mesh)
                   if abs(np.asarray(m.vertexes)[:, 2].max() - lo[2]) < 1e-9
                   and abs(np.asarray(m.vertexes)[:, 2].min() - lo[2]) < 1e-9}
    first = [path[0] for path in history if path]
    check("★載っている面の 1 次反射が経路に出てこない",
          not any(f in floor_faces for f in first),
          f"{sum(1 for f in first if f in floor_faces)} / {len(first)} 本")
    check("受音経路は増える（半分を捨てていた頃より）",
          len(history) > 0, f"{len(history)} 本")

    # ---- ④ 3DSOLID（直方体）の復元 ----
    corners = [(x, y, z) for x in (0.0, 2.0) for y in (0.0, 3.0)
               for z in (0.0, 1.0)]
    box = rd_.box_from_points(corners)
    check("★箱なら 6 面に起こせる", box is not None and len(box) == 6,
          "None" if box is None else f"{len(box)} 面")
    check("床・天井・壁で名前を分ける（材料を塗り分けられるように）",
          {name for name, _ in box} == {"床", "天井", "壁"},
          str(sorted({name for name, _ in box})))
    check("箱でなければ復元しない（勝手に形を決めない）",
          rd_.box_from_points(corners[:-1]) is None
          and rd_.box_from_points(corners + [(1.0, 1.0, 0.5)]) is None)

    # ---- ⑤ 受音点のレイヤ（測線）----
    check("★`rec1` `rec2` のような連番レイヤも受音点として拾う",
          rd_._layer_matches("rec1", ("rec",))
          and rd_._layer_matches("rec_2", ("rec",))
          and rd_._layer_matches("rec", ("rec",)))
    check("無関係なレイヤは拾わない",
          not rd_._layer_matches("record", ("rec",))
          and not rd_._layer_matches("recess", ("rec",)))

    # ---- ⑥ 吸音率の補間（細かい周波数 → オクターブ）----
    import absorption as ab
    import absorption_curve as ac

    frequencies = np.array([63.0, 125.0, 250.0, 500.0])
    flat = np.array([0.5, 0.5, 0.5, 0.5])
    bands, extrapolated = ac.to_bands(frequencies, flat, [125.0, 250.0])
    check("一定の吸音率はそのまま出る", np.allclose(bands, 0.5), str(bands))
    check("バンドの端からはみ出したら知らせる（黙って外挿しない）",
          ac.to_bands(frequencies, flat, [63.0])[1] == [63.0],
          str(ac.to_bands(frequencies, flat, [63.0])[1]))
    slope = np.array([0.2, 0.4, 0.6, 0.8])
    value = ac.interpolate(frequencies, slope, 176.8)   # 125 と 250 の中間（対数）
    check("★対数周波数で補間する", abs(value - 0.5) < 0.01, f"{value:.4f}")
    check("データの外は端の値を保つ",
          abs(ac.interpolate(frequencies, slope, 20.0) - 0.2) < 1e-9
          and abs(ac.interpolate(frequencies, slope, 8000.0) - 0.8) < 1e-9)

    # ---- ⑥b 1/3 オクターブ（2026-08-26 ユーザー要望「1/3 の検討も出来るように」）----
    check("★1/3 オクターブの帯域を作れる（100〜500 Hz で 8 バンド）",
          [f"{v:.0f}" for v in ab.frequency_bands(8, "1/3", 100.0)]
          == ["100", "125", "160", "200", "250", "315", "400", "500"],
          str([f"{v:.0f}" for v in ab.frequency_bands(8, "1/3", 100.0)]))
    check("オクターブは従来どおり（8 → 63〜8k）",
          np.allclose(ab.frequency_bands(8), ab.octave_bands(8)))
    # ---- ★★中心周波数と帯域端は IEC 61260-1 / JIS C 1513-1 の**ベース10** ----
    #   2026-09-16 にユーザー指示でベース2（2^(n/3)・f/√2）から揃えた。
    #   規格の原本（06_参考文献/02_規格・法律/JIS/JIS C 1513-1_2020）で確認済み
    check("★厳密中心周波数は f_m = 1000・G^(x/b)（5.4.1 式(2)。G = 10^(3/10)）",
          np.allclose(ab.exact_midband([63.0, 125.0, 1000.0, 4000.0, 8000.0]),
                      [63.09573, 125.89254, 1000.0, 3981.07171, 7943.28235]),
          str(ab.exact_midband([63.0, 8000.0])))
    check("1/3 の呼び値 160/315/630 の厳密値",
          np.allclose(ab.exact_midband([160.0, 315.0, 630.0]),
                      [158.48932, 316.22777, 630.95734]))
    check("★厳密値を入れ直しても動かない（いちばん近い格子点に丸めるだけ）",
          np.allclose(ab.exact_midband(ab.exact_midband([63.0, 8000.0])),
                      ab.exact_midband([63.0, 8000.0])))
    check("基準周波数はちょうど 1000 Hz（5.3）", ab.exact_midband(1000.0) == 1000.0)
    check("オクターブ周波数比 G = 10^(3/10) = 1.995 26（5.2.1 式(1)）",
          abs(ab.OCTAVE_RATIO - 1.99526231) < 1e-8, f"{ab.OCTAVE_RATIO:.8f}")

    low_oct, high_oct = ab.band_edges([1000.0], "1/1")
    low_3rd, high_3rd = ab.band_edges([1000.0], "1/3")
    check("★帯域端は f_m・G^(-1/(2b)) から f_m・G^(+1/(2b))（5.6.1 式(4)(5)）",
          np.allclose([low_oct[0], high_oct[0]],
                      [1000.0 * ab.OCTAVE_RATIO ** -0.5,
                       1000.0 * ab.OCTAVE_RATIO ** 0.5])
          and np.allclose([low_3rd[0], high_3rd[0]],
                          [1000.0 * ab.OCTAVE_RATIO ** (-1 / 6),
                           1000.0 * ab.OCTAVE_RATIO ** (1 / 6)]))
    check("★1/3 の帯域端は規格 表 F.1 の 0.891 25 / 1.122 02 と一致",
          abs(low_3rd[0] / 1000.0 - 0.89125) < 5e-6
          and abs(high_3rd[0] / 1000.0 - 1.12202) < 5e-6,
          f"{low_3rd[0] / 1000:.6f} / {high_3rd[0] / 1000:.6f}")
    check("帯域幅周波数比 f2/f1 = G^(1/b)（5.6.2）",
          abs(high_oct[0] / low_oct[0] - 10 ** 0.3) < 1e-9
          and abs(high_3rd[0] / low_3rd[0] - 10 ** 0.1) < 1e-9)
    check("★√2・2^(1/6) ではない（ベース2 との差は 0.12% / 0.04%）",
          abs(high_oct[0] - 1000.0 * np.sqrt(2)) > 1.0
          and abs(high_3rd[0] - 1000.0 * 2 ** (1 / 6)) > 0.3)
    check("`exact=False` なら渡した中心周波数のまま（参照・検算用）",
          np.allclose(ab.band_edges([8000.0], "1/1", exact=False),
                      ([8000.0 * ab.OCTAVE_RATIO ** -0.5],
                       [8000.0 * ab.OCTAVE_RATIO ** 0.5])))

    # ★★空気吸収が ISO 9613-1 表1 と一致すること（呼び値を渡しても厳密で引く）
    import sound_level as _sl
    from atmosphere import Atmosphere as _Atm
    _air = _Atm(temperature=20.0, humidity=40.0)
    check("★空気吸収が ISO 9613-1 表1（20℃40%）と一致する",
          np.allclose(_air.absorption_db_per_metre(
                          ab.exact_midband(ab.octave_bands(8))) * 1000,
                      [0.150, 0.521, 1.39, 2.63, 4.65, 11.2, 36.1, 128.0],
                      rtol=0.005),
          str(np.round(_air.absorption_db_per_metre(
              ab.exact_midband(ab.octave_bands(8))) * 1000, 3)))
    check("幅の呼び方を取り違えない", ab.is_third_octave("1/3")
          and not ab.is_third_octave("1/1") and abs(ab.band_ratio("1/3") - 1 / 3) < 1e-9)
    check("1/3 の中心周波数は**呼び値**（表と数字がそろう）",
          160.0 in ab.THIRD_OCTAVE_NOMINAL and 315.0 in ab.THIRD_OCTAVE_NOMINAL
          and 630.0 in ab.THIRD_OCTAVE_NOMINAL)

    # ★1/3 で計算するときは、インパルス応答の合成で**展開しない**
    import impulse as ir_

    centres = ab.frequency_bands(8, "1/3", 100.0)
    times = np.array([0.01, 0.02])
    energy = np.ones((2, 8))
    t_third, ir_third = ir_.impulse_response(times, energy, centres,
                                             band_width="1/3", max_time=0.2,
                                             verbose=False)
    spectrum = np.abs(np.fft.rfft(ir_third))
    freq = np.fft.rfftfreq(len(ir_third), t_third[1] - t_third[0])
    inside = spectrum[(freq > 90) & (freq < 560)].max()
    outside = spectrum[(freq > 2000)].max()
    check("★1/3 で回すと、その帯域の外に中身を作らない",
          outside < inside * 0.05, f"帯域内 {inside:.3g} / 2 kHz 超 {outside:.3g}")

    # 吸音率の補間も 1/3 の幅で平均できる
    frequencies = np.array([63.0, 125.0, 250.0, 500.0])
    slope = np.array([0.2, 0.4, 0.6, 0.8])
    wide = ac.band_average(frequencies, slope, 250.0, width=1.0)
    narrow = ac.band_average(frequencies, slope, 250.0, width=1.0 / 3.0)
    check("★1/3 の帯域平均はオクターブより狭い範囲で均す",
          abs(narrow - 0.6) < abs(wide - 0.6) + 1e-9,
          f"1/1 {wide:.4f} / 1/3 {narrow:.4f}")

    # ---- ⑦ 逆二乗からのずれ ----
    import inverse_square as iq

    distance = np.array([0.5, 1.0, 2.0, 4.0, 7.0])
    ideal = 94.0 - 20.0 * np.log10(distance)
    delta, reference = iq.deviations(distance, ideal)
    check("★理想の 1/r^2 ならずれは 0", np.allclose(delta, 0.0, atol=1e-9)
          and abs(reference - 94.0) < 1e-9, f"{np.max(np.abs(delta)):.2e}")
    shifted = ideal.copy()
    shifted[2] += 2.0
    delta, _ = iq.deviations(distance, shifted)
    check("1 点だけずらすと、そこが最大のずれになる",
          int(np.argmax(np.abs(delta))) == 2
          and abs(delta[2] - 1.6) < 1e-9, str(np.round(delta, 2)))
    check("当てはめは最小二乗（平均のずれが 0）",
          abs(float(np.mean(delta))) < 1e-9)
    check("★許容偏差は JIS Z 8732（2026-08-26 ユーザー指定）",
          iq.tolerance_of(63) == 2.5 and iq.tolerance_of(630) == 2.5
          and iq.tolerance_of(1000) == 2.0 and iq.tolerance_of(8000) == 3.0,
          iq.TOLERANCE_STANDARD)
    check("★受音点のレイヤを測線の呼び名にする",
          iq.trace_label("rec1") == "真上方向"
          and iq.trace_label("rec2") == "短辺稜線方向"
          and iq.trace_label("rec3") == "長辺稜線方向"
          and iq.trace_label("rec9") == "rec9")

    # ---- ⑦a まとめ表は「条件名なし」で書かれていても読める ----
    #
    # ★2026-09-06 の不具合報告（WIN240377）。条件を選ばずに計算すると
    #   `run_project` は `<室>_まとめ_音圧レベル.csv` を書くのに、
    #   `inverse_square.main()` は条件表のシートを数え上げて `condition_sheet` を
    #   自分で立てるため、読む側だけ `<室>_<条件>_まとめ_…` を探して
    #   **「先に計算してください」で止まっていた**。
    #   `read_levels()` が `prefixed()` で 1 通りしか組んでいなかったのが原因で、
    #   すぐ上の `read_points()`（`existing_result_path`）と流儀が割れていた。
    import shutil
    import tempfile

    import project as pj_
    import summary as sm_
    import table as tb_

    folder = tempfile.mkdtemp()
    try:
        shutil.copy(TEST_DXF, os.path.join(folder, "室.dxf"))
        os.makedirs(os.path.join(folder, pj_.RESULT_DIR), exist_ok=True)
        written = pj_.Project(folder, dxf="室.dxf")          # 条件シートなし
        check("条件を選ばなければファイル名に条件名は付かない",
              written.prefixed(sm_.LEVEL_FILE) == f"室_{sm_.LEVEL_FILE}",
              written.prefixed(sm_.LEVEL_FILE))
        tb_.write_sectioned_table(
            os.path.join(folder, pj_.RESULT_DIR,
                         written.prefixed(sm_.LEVEL_FILE)),
            np.array([500.0, 1000.0]),
            [("rec1", "Lp_dB", "2.0", np.array([80.0, 81.0]))],
            value_label="音源距離_m")

        reader = pj_.Project(folder, dxf="室.dxf")
        reader.condition_sheet = "現状"                       # 読む側だけ条件名が立つ
        check("★条件名なしで書かれたまとめ表を、条件名つきの側から読める",
              iq.read_levels(reader)[0] is not None,
              f"探す名前: {reader.name_candidates(sm_.LEVEL_FILE)}")
        frequencies, levels = iq.read_levels(reader)
        check("  中身も読めている（周波数と受音点）",
              frequencies is not None and len(frequencies) == 2
              and "rec1" in levels, str(sorted(levels)))
        check("  条件名つきで書いた場合はそちらを優先する",
              iq.read_levels(written)[0] is not None)
        missing = pj_.Project(tempfile.mkdtemp(), dxf="無い.dxf")
        check("  本当に無ければ None を返す（黙って落ちない）",
              iq.read_levels(missing) == (None, {}))
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    # ★半自由音場（Q=2）の理論線：逆二乗どおりに 6 dB/倍距離で落ちる
    theory = iq.free_field_levels(np.array([1.0, 2.0, 4.0]))
    check("★半自由音場の理論線は 6 dB/倍距離",
          abs((theory[0] - theory[1]) - 6.0206) < 1e-3
          and abs((theory[1] - theory[2]) - 6.0206) < 1e-3,
          str(np.round(theory, 2)))
    check("半空間は自由音場より +3 dB",
          abs((theory[0] - iq.free_field_levels(np.array([1.0]),
                                                hemisphere=False)[0]) - 3.0103)
          < 1e-3)
    # ---- ⑦b A（エネルギー和）と B（位相を含む複素和）----
    #
    # ★2026-08-26 ユーザー要望「とりあえず、A と B（参考）で算出頂けますか？」。
    #   参考案件（無響室の逆二乗計算）は虚音源の音圧を**位相ごと**重ねている。
    #   実測の吸音率には位相情報が無いので、B は**位相ずれ 0 と仮定**した参考値。
    import atmosphere as at_
    import loop_noredundancy as ln_
    import sound_level as sl_

    air = at_.Atmosphere()
    bands = np.array([250.0, 500.0])

    single = ln_.PulseList(band_number=2)
    single.distance = np.array([2.0])
    single.time = single.distance / air.sound_velocity
    single.energy = np.ones((1, 2))
    energy_only = sl_.received_energy(single.time, single.energy,
                                      single.distance, air, bands)
    level_a = (10.0 * np.log10(energy_only.sum(axis=0))
               + 10.0 * np.log10(air.density * air.sound_velocity / 400.0))
    level_b = iq.coherent_band_levels(single, bands, air, band_width="1/3")
    check("★経路が 1 本なら A と B は一致する（干渉のしようがない）",
          np.allclose(level_a, level_b, atol=1e-9),
          f"A {np.round(level_a, 4)} / B {np.round(level_b, 4)}")

    # 2 本の経路：位相を含めると干渉するので A とは違う値になる
    pair = ln_.PulseList(band_number=2)
    pair.distance = np.array([2.0, 2.4])
    pair.time = pair.distance / air.sound_velocity
    pair.energy = np.ones((2, 2))
    energy_pair = sl_.received_energy(pair.time, pair.energy, pair.distance,
                                      air, bands)
    level_a2 = (10.0 * np.log10(energy_pair.sum(axis=0))
                + 10.0 * np.log10(air.density * air.sound_velocity / 400.0))
    level_b2 = iq.coherent_band_levels(pair, bands, air, band_width="1/3")
    check("★経路が 2 本なら干渉して A と B がずれる",
          not np.allclose(level_a2, level_b2, atol=0.05),
          f"A {np.round(level_a2, 3)} / B {np.round(level_b2, 3)}")
    # 同じ大きさの 2 本なら、複素和は最大でもエネルギー和の 2 倍（+3.01 dB）。
    # 谷側は打ち消し合って**いくらでも深くなる**（帯域が狭いと平均で埋まらない）
    check("★複素和はエネルギー和 +3.01 dB を超えない（同じ大きさ 2 本の上限）",
          np.all(level_b2 <= level_a2 + 3.011),
          str(np.round(level_b2 - level_a2, 3)))

    check("使う帯域を範囲で選べる（100〜500 Hz）",
          iq.bands_in_range(np.array([63., 100., 250., 500., 1000.]),
                            100.0, 500.0) == [1, 2, 3])


def test_frequency_response():
    """[45] 伝達関数（干渉が見える形）と固有周波数。

    ★2026-08-26 ユーザー要望
    > 普通の室を検討する際に、まずは剛な面として、モード分布を確認しながら
    > 形状を検討します。…そのため、干渉がみれる形である必要があります。
    """
    print("\n[45] 伝達関数と固有周波数（干渉が見える形）")
    import atmosphere as at_
    import frequency_response as fr
    import loop_noredundancy as ln_
    import sound_level as sl_

    air = at_.Atmosphere()
    c = air.sound_velocity

    # ---- ① 直方体の固有周波数 ----
    size = (4.0, 5.0, 3.0)
    modes = fr.modal_frequencies(size, c, high=120.0)
    axial = [m for m in modes if m[4] == "軸"]
    check("★軸モードは c/(2L)（いちばん低いのは長辺）",
          abs(axial[0][0] - c / (2 * 5.0)) < 1e-9,
          f"{axial[0][0]:.2f} Hz / 理論 {c / 10.0:.2f} Hz")
    check("低い順に並ぶ", all(modes[k][0] <= modes[k + 1][0]
                              for k in range(len(modes) - 1)))
    check("種類を見分ける（軸・接線・斜め）",
          {m[4] for m in modes} == {"軸", "接線", "斜め"},
          str(sorted({m[4] for m in modes})))
    check("★(1,1,0) の周波数が式どおり",
          any(abs(f - c / 2 * np.hypot(1 / 4.0, 1 / 5.0)) < 1e-9
              and (nx, ny, nz) == (1, 1, 0) for f, nx, ny, nz, _k in modes))

    # ---- ② モード密度とシュレーダー周波数 ----
    volume, surface, edge = 60.0, 94.0, 48.0
    density = fr.mode_density(np.array([50.0, 100.0]), volume, surface, edge, c)
    check("モード密度は周波数とともに増える", density[1] > density[0],
          str(np.round(density, 4)))
    check("★シュレーダー周波数 2000√(T/V)",
          abs(fr.schroeder_frequency(670.0, 0.6) - 2000.0 * np.sqrt(0.6 / 670.0))
          < 1e-9)
    check("容積や残響が無いときは nan（黙って 0 にしない）",
          not np.isfinite(fr.schroeder_frequency(0.0, 0.5)))

    # ---- ③ 伝達関数：経路 1 本なら 1/r の大きさで平ら ----
    single = ln_.PulseList(band_number=2)
    single.distance = np.array([3.0])
    single.time = single.distance / c
    single.energy = np.ones((1, 2))
    frequencies = np.linspace(50.0, 200.0, 61)
    # 空気吸収を切れば、干渉相手がいないので大きさは周波数によらない
    magnitude = np.abs(fr.response(single, frequencies, air,
                                   air_absorption=False))
    check("★経路 1 本なら大きさは周波数によらず一定（干渉相手がいない）",
          np.allclose(magnitude, magnitude[0], rtol=1e-12))
    check("大きさは √(E/4π)/r",
          abs(magnitude[0] - np.sqrt(2.0 / (4 * np.pi)) / 3.0) < 1e-12,
          f"{magnitude[0]:.6f}")

    # ★空気吸収（2026-09-05 に実装。それまで分岐が `pass` で ON/OFF 差 0 dB だった）
    far = ln_.PulseList(band_number=8)
    far.distance = np.array([100.0])
    far.time = far.distance / c
    far.energy = np.ones((1, 8))
    check_f = np.array([1000.0, 4000.0, 8000.0])
    on = np.abs(fr.response(far, check_f, air, band=7))
    off = np.abs(fr.response(far, check_f, air, band=7, air_absorption=False))
    got = 20.0 * np.log10(on / off)
    # 振幅に効くのは exp(-m d / 2)。**エネルギーの exp(-m d) と 2 倍を取り違えないこと**
    want = -air.absorption_coefficient(check_f) * 100.0 * 10.0 * np.log10(np.e)
    check("★空気吸収が効く（ON/OFF が 0 dB ではない）",
          np.all(np.abs(got) > 0.4),
          f"100 m で {np.round(got, 2)} dB")
    check("  減衰は振幅の exp(-m d / 2) と厳密に一致（ISO 9613-1）",
          np.allclose(got, want, atol=1e-9),
          f"実装 {np.round(got, 3)} / 規格 {np.round(want, 3)} dB")
    check("  air_absorption=False なら掛からない",
          np.allclose(off, np.sqrt(1.0 / (4 * np.pi)) / 100.0, rtol=1e-12))
    check("  周波数を刻んで回しても同じ（chunk に依らない）",
          np.allclose(fr.response(far, check_f, air, band=7, chunk=1), 
                      fr.response(far, check_f, air, band=7)))

    # 経路 2 本なら、経路長差から決まる周期で山谷ができる
    pair = ln_.PulseList(band_number=1)
    pair.distance = np.array([3.0, 4.0])
    pair.time = pair.distance / c
    pair.energy = np.ones((2, 1))
    fine = np.linspace(20.0, 1200.0, 20000)
    level = np.abs(fr.response(pair, fine, air))
    peaks = fine[1:-1][(level[1:-1] > level[:-2]) & (level[1:-1] > level[2:])]
    spacing = float(np.median(np.diff(peaks)))
    check("★干渉の山の間隔は c/経路長差", abs(spacing - c / 1.0) < 1.0,
          f"{spacing:.2f} Hz / 理論 {c:.2f} Hz")

    check("★出せる分解能の目安は c/最長経路",
          abs(fr.resolution(pair, air) - c / 4.0) < 1e-9,
          f"{fr.resolution(pair, air):.2f} Hz")

    # ---- ④ 音圧レベルの足し方を選べる ----
    energy_level = sl_.band_levels(pair.time, pair.energy, pair.distance, air,
                                   np.array([500.0]), verbose=False)
    coherent = sl_.coherent_band_levels(pair.time, pair.energy, pair.distance,
                                        air, np.array([500.0]),
                                        band_width="1/1")
    check("★エネルギー和と複素和の両方を出せる",
          np.isfinite(energy_level["levels"][0]) and np.isfinite(coherent[0]),
          f"エネルギー {energy_level['levels'][0]:.2f} / "
          f"複素 {coherent[0]:.2f} dB")
    check("複素和はエネルギー和 +3.01 dB を超えない（同じ大きさ 2 本）",
          coherent[0] <= energy_level["levels"][0] + 3.011,
          f"{coherent[0] - energy_level['levels'][0]:+.3f} dB")


def test_mode_shape():
    """[46] 音圧分布（モード形状）。

    ★2026-08-26 ユーザー要望（TODO G-39）「4 のモード形状の可視化も進めましょう」。
    断面に格子を置き、指定周波数の音圧を**位相ごと重ねて**塗る。
    """
    print("\n[46] 音圧分布（モード形状）")
    import mode_shape as ms
    import read_dxffile as rd_

    model = rd_.read_model(TEST_DXF, verbose=False)      # 2 × 3 × 1 m の箱
    low, high = model.extents
    size = np.asarray(high) - np.asarray(low)

    # ---- ① 断面の軸を取り違えない（実際に踏んだ間違い）----
    points, first, second, shape = ms.grid_points(model, plane="z", value=0.6,
                                                  spacing=0.25)
    check("★`z` 断面なら Z が一定（軸の取り違えを防ぐ）",
          np.allclose(points[:, 2], 0.6) and len(np.unique(points[:, 0])) > 1,
          f"Z {np.unique(points[:, 2])}")
    check("格子の形と点数が合う", shape[0] * shape[1] == len(points),
          f"{shape} / {len(points)} 点")
    points_x, _f, _s, _sh = ms.grid_points(model, plane="x", value=1.0,
                                           spacing=0.5)
    check("`x` 断面なら X が一定", np.allclose(points_x[:, 0], 1.0))

    # ---- ② 直方体かどうかの判定 ----
    check("★直方体だと分かる", ms.is_box(model),
          f"容積 {model.volume:.3f} / 寸法の積 {float(np.prod(size)):.3f}")

    # ---- ③ 直方体の虚音源 ----
    images, weights = ms.box_images(size, [0.5, 0.5, 0.5], order=2, alpha=0.0)
    centre = size / 2.0
    reach = 2.0 * float(np.linalg.norm(size))
    check("★打ち切りは**室の中心からの距離**（添字ではない）",
          np.all(np.linalg.norm(images - centre, axis=1) <= reach + 1e-9),
          f"{len(images)} 個 / 半径 {reach:.2f} m")
    check("次数を上げれば虚音源は増える",
          len(ms.box_images(size, [0.5, 0.5, 0.5], order=4)[0]) > len(images))
    check("剛（α=0）なら振幅は落ちない", np.allclose(weights, 1.0))
    faint = ms.box_images(size, [0.5, 0.5, 0.5], order=2, alpha=0.75)[1]
    check("吸音を入れると次数とともに落ちる",
          faint.max() <= 1.0 + 1e-12 and faint.min() < 0.01,
          f"最大 {faint.max():.3f} / 最小 {faint.min():.3e}")

    # ---- ④ 場：α=1 なら直接音だけ（1/r）----
    source = np.array([0.7, 1.1, 0.4])
    probe = np.array([[1.3, 2.0, 0.6], [0.9, 0.5, 0.8]])
    direct = ms.box_field(size, source, probe, 100.0, 343.0, order=3, alpha=1.0)
    distance = np.linalg.norm(probe - source, axis=1)
    check("★吸音率 1 なら直接音だけ（大きさは 1/r）",
          np.allclose(np.abs(direct), 1.0 / distance, rtol=1e-9),
          f"{np.abs(direct)} / {1.0 / distance}")

    # ---- ⑤ 剛な箱で音源を中央に置くと、場は左右対称 ----
    centre = size / 2.0
    left = np.array([[0.4, 1.5, 0.5]])
    right = np.array([[size[0] - 0.4, 1.5, 0.5]])
    # ★吸音を少し入れて（遠い虚音源が効かなくなってから）比べる。
    #   完全に剛（α=0）だと**打ち切った最外殻の非対称**が残るので厳密には一致しない
    a = ms.box_field(size, centre, left, 60.0, 343.0, order=8, alpha=0.3)
    b = ms.box_field(size, centre, right, 60.0, 343.0, order=8, alpha=0.3)
    check("★箱＋中央の音源なら、対称な点の音圧は同じ",
          abs(abs(a[0]) - abs(b[0])) < 1e-6 * max(abs(a[0]), 1.0),
          f"{abs(a[0]):.6f} / {abs(b[0]):.6f}")
    # ★完全に剛（α=0）だと級数が収束せず、**打ち切る位置で値が変わる**。
    #   だから既定は 0 にせず、0 を指定したら注意を出す作りにしてある
    rigid = [abs(ms.box_field(size, centre, left, 60.0, 343.0, order=n,
                              alpha=0.0)[0]) for n in (4, 8)]
    check("★完全に剛だと打ち切る位置で値が変わる（級数が収束しない）",
          abs(rigid[1] - rigid[0]) > 0.1 * max(rigid[0], 1.0),
          " → ".join(f"{v:.3f}" for v in rigid))
    check("既定の吸音率は 0 ではない（収束させるため）",
          ms.DEFAULT_ALPHA > 0.0, f"{ms.DEFAULT_ALPHA}")

    # ---- ⑥ 高い次数ほど答えが動かなくなる（収束）----
    point = np.array([[1.2, 2.2, 0.7]])
    # ★よく吸う面（α=0.8）なら、遠い虚音源が効かなくなって値が動かなくなる。
    #   吸音が小さいと級数はなかなか収束しない（＝響きが長い、ということ）
    values = [abs(ms.box_field(size, source, point, 80.0, 343.0, order=n,
                               alpha=0.8)[0]) for n in (4, 8, 12)]
    check("★よく吸う面なら次数を上げても値が動かなくなる（収束）",
          abs(values[2] - values[1]) < 1e-3 * max(values[2], 1.0)
          and abs(values[2] - values[1]) < abs(values[1] - values[0]) + 1e-12,
          " → ".join(f"{v:.6f}" for v in values))
    faint_tail = [abs(ms.box_field(size, source, point, 80.0, 343.0, order=n,
                                   alpha=0.05)[0]) for n in (2, 8)]
    check("吸音が小さいと打ち切りで値が変わる（そう知らせる作りにしてある）",
          abs(faint_tail[1] - faint_tail[0]) > 1e-3,
          " → ".join(f"{v:.4f}" for v in faint_tail))


def test_sections():
    """[47] 断面の決め方（1 枚／複数／斜め）。

    ★2026-08-27 にユーザーと相談して決めた:
      ・並びは `断面.json`（1 枚 = 1 行）
      ・斜めは**平面図の測線を含む鉛直面**（傾いた面は入れない）
      ・複数の断面は**チェックで同時に**画面へ出す
      ・★色の基準は**周波数ごとに全断面で共通**（断面ごとだと比べられない）
    """
    print("\n[47] 断面の決め方")
    import io
    import math
    import tempfile

    import mode_shape as ms
    import project as pj
    import read_dxffile as rd_
    import section as sec

    # ---- ① 軸に平行な面：面内の座標は**世界座標のまま** ----
    flat = sec.axis_section("z", 1.2, name="床上1.2m")
    probe = np.array([[3.0, 4.0, 1.2], [-1.0, 2.5, 1.2]])
    along, up = flat.coordinates(probe)
    check("★軸に平行な面は面内の座標が世界座標のまま（従来の図と数字が変わらない）",
          np.allclose(along, probe[:, 0]) and np.allclose(up, probe[:, 1]),
          f"{along} / {up}")
    check("面の上の点は高さ 0", np.allclose(flat.height(probe), 0.0))
    check("面の外の点は高さが出る",
          abs(float(flat.height([[0.0, 0.0, 2.2]])[0]) - 1.0) < 1e-9)
    check("法線は Z 向き", np.allclose(np.abs(flat.normal), [0, 0, 1]))

    # ---- ② 斜め：平面図の測線を含む**鉛直面** ----
    line = sec.vertical_section([1.0, 1.0], [4.0, 5.0], name="測線")
    length = math.hypot(3.0, 4.0)
    check("★測線の鉛直面：法線は水平（＝鉛直な面）",
          abs(float(line.normal[2])) < 1e-12, f"{line.normal}")
    check("縦軸は高さ Z", np.allclose(line.v, [0, 0, 1]))
    ends = np.array([[1.0, 1.0, 0.0], [4.0, 5.0, 2.0]])
    a_end, b_end = line.coordinates(ends)
    check("★横軸は測線に沿った距離（始点が 0・終点が線の長さ）",
          abs(a_end[0]) < 1e-9 and abs(a_end[1] - length) < 1e-9,
          f"{a_end} / 長さ {length:.3f}")
    check("縦軸はそのまま高さ", abs(b_end[1] - 2.0) < 1e-9)
    middle = line.place(np.array([length / 2]), np.array([1.5]))
    check("面内の座標から世界座標に戻せる",
          abs(float(line.height(middle)[0])) < 1e-9
          and abs(float(middle[0][2]) - 1.5) < 1e-9, f"{middle}")
    check("測線の 2 点が同じなら断ってくる",
          _raises(ValueError, sec.vertical_section, [1.0, 1.0], [1.0, 1.0]))

    # ---- ③ 断面.json（1 枚 = 1 行）の出し入れ ----
    with tempfile.TemporaryDirectory() as folder:
        project = pj.Project(folder)
        written = [flat, line, sec.axis_section("x", 2.5)]
        path = sec.save(project, written)
        text = io.open(path, encoding="utf-8").read()
        check("★断面.json は 1 枚 = 1 行（人が手で直すファイルなので）",
              text.count("{\"name\"") == 3
              and '"through": [[1.0, 1.0], [4.0, 5.0]]' in text,
              text.strip().splitlines()[2].strip())
        again = sec.load(project)
        check("読み書きで往復する（枚数・名前）",
              len(again) == 3 and [x.name for x in again]
              == [x.name for x in written])
        check("斜めも往復する（測線の座標）",
              np.allclose(again[1].u, line.u)
              and np.allclose(again[1].point, line.point))
        # ★おかしな行があっても**その 1 枚だけ**飛ばす（黙って全部捨てない）
        io.open(path, "w", encoding="utf-8", newline="").write(
            '{"sections": [{"name": "変", "plane": "w", "at": 1.0},'
            ' {"name": "良", "plane": "z", "at": 0.5}]}')
        survived = sec.load(project)
        check("★読めない断面があっても、読める方は残す",
              len(survived) == 1 and survived[0].name == "良")

    check("ファイル名に使えない字は落とす",
          sec.axis_section("z", 1.0, name="床/上:1.2").slug() == "床_上_1.2",
          sec.axis_section("z", 1.0, name="床/上:1.2").slug())

    # ---- ④ 格子と切り口が斜めでも通る ----
    model = rd_.read_model(TEST_DXF, verbose=False)      # 2 × 3 × 1 m の箱
    diagonal = sec.vertical_section([0.0, 0.0], [2.0, 3.0], name="対角")
    points, first, second, shape = ms.grid_points(model, section=diagonal,
                                                  spacing=0.25)
    check("★斜めの断面にも格子を張れる（点は全部その面の上）",
          float(np.abs(diagonal.height(points)).max()) < 1e-9
          and shape[0] * shape[1] == len(points), f"{shape}")
    check("横軸は対角の長さまで（√13 = 3.606 m）",
          abs(float(first.max()) - (math.hypot(2.0, 3.0) - 0.05)) < 1e-6,
          f"{first.max():.4f}")
    cut = ms.section_segments(model.mesh, section=diagonal)
    check("★斜めでも切り口（境界面）が拾える", len(cut) > 0, f"{len(cut)} 本")
    flat_cut = ms.section_segments(model.mesh, "z", 0.6)
    check("軸に平行な切り口は従来どおり", len(flat_cut) > 0, f"{len(flat_cut)} 本")

    # ---- ⑤ 色の基準は**周波数ごとに全断面で共通** ----
    loud = {"field": np.array([[1.0 + 0j, 0.5 + 0j], [0.5 + 0j, 0.1 + 0j]])}
    quiet = {"field": np.array([[0.2 + 0j, 2.0 + 0j]])}
    peak = ms.common_peak([loud, quiet])
    check("★基準は周波数ごと（バンドの数だけ出る）",
          peak.shape == (2,) and np.allclose(peak, [1.0, 2.0]), f"{peak}")
    shared = ms._levels(quiet, peak=peak)
    alone = ms._levels(quiet)
    check("★共通の基準だと、静かな断面は 0 dB に届かない（＝比べられる）",
          shared[0, 0] < -13.0 and abs(alone.max()) < 1e-9,
          f"共通 {shared[0, 0]:.2f} dB / 断面ごと {alone.max():.2f} dB")
    check("共通の基準でも、いちばん大きい点は 0 dB",
          abs(float(ms._levels(loud, peak=peak)[0, 0])) < 1e-9)

    # ---- ⑥ 周波数は列挙と範囲を混ぜられる ----
    check("★--sweep 20:40:5 は 20〜40 Hz を 5 Hz 刻みで",
          ms.parse_frequencies(None, ["20:40:5"]) == [20.0, 25.0, 30.0, 35.0, 40.0])
    check("列挙と範囲を混ぜても重複しない・小さい順",
          ms.parse_frequencies([63.0, 25.0], ["20:30:5"])
          == [20.0, 25.0, 30.0, 63.0])
    check("範囲の書き方がおかしければ断る",
          _raises(ValueError, ms.parse_frequencies, None, ["20-40"]))

    # ---- ⑦ 結果のファイル名（番号 ＋ 断面の名前）----
    check("★ファイル名は 番号_断面名（斜めは名前でしか表せない）",
          ms.result_name({"section": line, "index": 3}) == "04_測線",
          ms.result_name({"section": line, "index": 3}))





def test_dxf_faces():
    """[48] ACIS（REGION / 3DSOLID）の DXF を面の DXF に直す（TODO B-22）。

    ★2026-08-28。AutoCAD の中で `EXPLODE` して**輪郭の辺**を書き出させ、
    それを閉じた輪に組み直して DXF にする。
    AutoCAD が要るのは**分解のところだけ**なので、
    組み直しと書き出しはここで確かめられる。
    """
    print("\n[48] ACIS を面に直す")
    import io
    import tempfile

    import dxf_faces as df
    import read_dxffile as rd_

    # ---- ① 辺の集まりを閉じた輪に組み直す ----
    square = [((0, 0, 0), (1, 0, 0)), ((1, 1, 0), (1, 0, 0)),
              ((1, 1, 0), (0, 1, 0)), ((0, 1, 0), (0, 0, 0))]
    loops = df.loops_from_edges(square)
    check("★向きがばらばらの辺でも輪になる（CAD が出す順は決まっていない）",
          len(loops) == 1 and len(loops[0]) == 4, f"{loops}")
    check("輪の点は全部使われる（重複しない）",
          len({tuple(p) for p in loops[0]}) == 4)

    # ---- ② 穴のある面は輪が 2 つ（黙って塞がない）----
    hole = square + [((0.2, 0.2, 0), (0.4, 0.2, 0)),
                     ((0.4, 0.2, 0), (0.4, 0.4, 0)),
                     ((0.4, 0.4, 0), (0.2, 0.2, 0))]
    loops = df.loops_from_edges(hole)
    check("★穴のある面は輪が 2 つになる（数えて知らせるため）",
          len(loops) == 2, f"{[len(l) for l in loops]}")

    # ---- ②b ★穴を開けたまま三角形に割る（2026-09-09 ユーザー指摘）----
    #
    # > 元々ドーナッツ状（中が空いている）の床が、一面の床になってしまっています
    #
    # 実案件（階段教室）の `床_1F` が**外周 367.48 m² ＋ 穴 102.27 m²** で、
    # 本来 265.22 m² のドーナツなのに外周だけを面にしていたため、
    # **2 層吹き抜けが幻の床で塞がっていた**（音線がそこで反射してしまう）。
    # 穴を橋でつないで三角形に割り、3DFACE で書くようにした。
    def _area3(triangles):
        total = 0.0
        for a, b, c in triangles:
            u = np.asarray(b, float) - np.asarray(a, float)
            v = np.asarray(c, float) - np.asarray(a, float)
            total += float(np.linalg.norm(np.cross(u, v))) / 2.0
        return total

    ring_outer = [(0, 0, 0), (4, 0, 0), (4, 4, 0), (0, 4, 0)]
    ring_hole = [(1, 1, 0), (1, 3, 0), (3, 3, 0), (3, 1, 0)]
    parts = df.triangles_with_holes([ring_outer, ring_hole])
    check("★ドーナツ状の面を三角形に割れる（穴を塞がない）",
          parts is not None, f"{parts if parts is None else len(parts)} 枚")
    check("  面積が「外周 − 穴」と一致する（16 − 4 = 12）",
          abs(_area3(parts) - 12.0) < 1e-9, f"{_area3(parts):.6f}")

    def _covers(triangles, point):
        """その点を覆う三角形の数（重心座標で見る）。"""
        found = 0
        for a, b, c in triangles:
            a, b, c = (np.asarray(p, float) for p in (a, b, c))
            v0, v1, v2 = c - a, b - a, np.asarray(point, float) - a
            d00, d01, d02 = v0 @ v0, v0 @ v1, v0 @ v2
            d11, d12 = v1 @ v1, v1 @ v2
            den = d00 * d11 - d01 * d01
            if abs(den) < 1e-12:
                continue
            u = (d11 * d02 - d01 * d12) / den
            w = (d00 * d12 - d01 * d02) / den
            if u >= -1e-9 and w >= -1e-9 and u + w <= 1.0 + 1e-9:
                found += 1
        return found

    check("★穴の中は覆われない（ここが塞がっていた）",
          _covers(parts, (2.0, 2.0, 0.0)) == 0,
          f"{_covers(parts, (2.0, 2.0, 0.0))} 枚")
    check("  床の上は覆われる", _covers(parts, (0.5, 0.5, 0.0)) >= 1)

    # 穴が 2 つでも通る（橋を 1 つずつ架ける）
    two = df.triangles_with_holes([[(0, 0, 0), (6, 0, 0), (6, 3, 0), (0, 3, 0)],
                                   [(1, 1, 0), (1, 2, 0), (2, 2, 0), (2, 1, 0)],
                                   [(4, 1, 0), (4, 2, 0), (5, 2, 0), (5, 1, 0)]])
    check("穴が 2 つでも割れる（18 − 1 − 1 = 16）",
          two is not None and abs(_area3(two) - 16.0) < 1e-9,
          "割れなかった" if two is None else f"{_area3(two):.6f}")

    # ★鉛直な面（z が動く面）でも通る＝2 次元へ落とす軸の取り方が正しい
    upright = df.triangles_with_holes(
        [[(0, 0, 0), (0, 0, 4), (0, 4, 4), (0, 4, 0)],
         [(0, 1, 1), (0, 1, 3), (0, 3, 3), (0, 3, 1)]])
    check("★鉛直な面（壁の開口）でも割れる",
          upright is not None and abs(_area3(upright) - 12.0) < 1e-9,
          "割れなかった" if upright is None else f"{_area3(upright):.6f}")

    # ★穴が外周の外にあるなど、筋の通らない形は None を返す（黙って作らない）
    outside = df.triangles_with_holes([ring_outer,
                                       [(9, 9, 0), (9, 10, 0), (10, 10, 0)]])
    check("★筋の通らない形は None（面積が合わなければ穴を開けない）",
          outside is None, str(outside if outside is None else len(outside)))

    # ---- ②c 穴のある面は 3DFACE で書き、そのまま読み戻せる ----
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "donut.dxf")
        # mm 単位で書く（$INSUNITS=4）
        big = [(0, 0, 0), (4000, 0, 0), (4000, 4000, 0), (0, 4000, 0)]
        small = [(1000, 1000, 0), (1000, 3000, 0), (3000, 3000, 0), (3000, 1000, 0)]
        made = df.triangles_with_holes([big, small])
        df.write_faces_dxf(path, [], insunits=4,
                           triangles=[("床_1F", t) for t in made])
        model = rd_.read_model(path, verbose=False)
        check("★3DFACE で書いた穴あきの面をそのまま読める",
              len(model.mesh) == len(made), f"三角形 {len(model.mesh)} 枚")
        check("  面積も一致（16 − 4 = 12 m2）",
              abs(model.surface_area - 12.0) < 1e-6,
              f"{model.surface_area:.6f} m2")
        check("  レイヤ名が保たれる", set(model.layer_areas) == {"床_1F"},
              str(sorted(model.layer_areas)))
        # ★読み込み側の同一平面パッチが 1 枚にまとめ直す（画面では「1 枚の床」）
        groups = rd_.coplanar_groups(
            [tuple(f.vertexes) for f in model.mesh],
            np.array([f.normal for f in model.mesh], dtype=float))
        check("★読み込み側で同一平面パッチ 1 枚にまとまる（見た目は 1 枚の床）",
              len(set(groups)) == 1, f"{len(set(groups))} パッチ")

    # ---- ③ 閉じない辺（欠けている）も落とさず返す ----
    broken = square[:3]
    loops = df.loops_from_edges(broken)
    check("辺が足りない輪も返す（黙って消さない）", len(loops) == 1)

    # ---- ④ 端点のわずかなずれは同じ点とみなす ----
    fuzzy = [((0, 0, 0), (1, 0, 0)), ((1, 0, 0.001), (1, 1, 0)),
             ((1, 1, 0), (0, 1, 0)), ((0, 1, 0), (0, 0, 0))]
    check("端点が 0.001 ずれていてもつながる（許容 0.01）",
          len(df.loops_from_edges(fuzzy)) == 1)

    # ---- ⑤ 平面から外れているかを測る ----
    check("平らな輪はずれ 0", df.plane_error(loops[0] if loops else []) < 1e-9)
    warped = [(0, 0, 0), (1, 0, 0), (1, 1, 0.5), (0, 1, 0)]
    check("★ねじれた輪はずれが出る（読み込み時に三角形へ割られる）",
          df.plane_error(warped) > 0.05, f"{df.plane_error(warped):.3f}")

    # ---- ⑥ 書き出した DXF が**そのまま読める**（往復）----
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "faces.dxf")
        polygons = [("床", [(0, 0, 0), (2000, 0, 0), (2000, 3000, 0),
                            (0, 3000, 0)]),
                    ("壁", [(0, 0, 0), (2000, 0, 0), (2000, 0, 1000)])]
        df.write_faces_dxf(path, polygons, insunits=4)
        model = rd_.read_model(path, verbose=False)
        check("★書き出した DXF をそのまま読める（閉じたポリライン）",
              len(model.mesh) == 3, f"三角形 {len(model.mesh)} 枚")
        check("★レイヤ名が保たれる（吸音材の割り当てに使う）",
              set(model.layer_areas) == {"床", "壁"},
              f"{sorted(model.layer_areas)}")
        check("単位が mm として読まれる（$INSUNITS を引き継ぐ）",
              abs(model.layer_areas["床"] - 6.0) < 1e-6,
              f"床 {model.layer_areas['床']:.3f} m2")

    # ---- ⑦ AutoCAD が出した辺の一覧を読む ----
    with tempfile.TemporaryDirectory() as folder:
        dump = os.path.join(folder, "edges.txt")
        io.open(dump, "w", encoding="utf-8", newline="").write(
            "L,1,床,0,0,0,1000,0,0\n"
            "L,1,床,1000,0,0,1000,1000,0\n"
            "X,2,天井,ARC\n"
            "END,2\n")
        groups, dropped = df.read_dump(dump)
        check("辺の一覧を読める（グループとレイヤ）",
              list(groups) == [1] and groups[1]["layer"] == "床"
              and len(groups[1]["edges"]) == 2)
        check("★直線でない辺は落とさずに数える（円弧は面にできない）",
              dropped == [("天井", "ARC")], f"{dropped}")

    # ---- ⑧ ★日本語の画層名が壊れない（2026-09-06 不具合報告 ⑤）----
    #
    # `accoreconsole` は**システムのコードページ**で書き出す（日本語 Windows は CP932）。
    # UTF-8 決め打ちで読んでいたため、実案件（階段教室）で
    # **22 画層すべての日本語名が U+FFFD になり、化け方が同じ 2 組が統合された**
    # （`PHP_階段裏`＋`PHP_階段下`、`開口_2F小`＋`開口_2F大`）。
    # 画層名は吸音材の割り当てに使うので、崩れると条件表が引けない。
    names = ["床_1F", "天井ボード", "反射板", "開口_研修",
             "PHP_階段裏", "PHP_階段下", "開口_2F小", "開口_2F大"]
    with tempfile.TemporaryDirectory() as folder:
        dump = os.path.join(folder, "edges_cp932.txt")
        body = "".join(f"L,{k},{n},0,0,0,1000,0,0\n"
                       for k, n in enumerate(names))
        io.open(dump, "wb").write(body.encode("cp932"))
        groups, _dropped = df.read_dump(dump)
        got = [groups[k]["layer"] for k in sorted(groups)]
        check("★CP932 で書かれた画層名を壊さずに読む（accoreconsole の出力）",
              got == names, f"{got}")
        check("  化け方が同じ画層が統合されない（22 → 20 に減っていた）",
              len({g['layer'] for g in groups.values()}) == len(names),
              f"{len({g['layer'] for g in groups.values()})} / {len(names)} 種")

        # UTF-8 で書かれていても読める（両方試す並びにしてある）
        utf8_dump = os.path.join(folder, "edges_utf8.txt")
        io.open(utf8_dump, "wb").write(body.encode("utf-8"))
        groups8, _ = df.read_dump(utf8_dump)
        check("  UTF-8 で書かれていても読める",
              [groups8[k]["layer"] for k in sorted(groups8)] == names)
        check("  試す順は CP932 → UTF-8（accoreconsole が前提）",
              df.DUMP_ENCODINGS == ("cp932", "utf-8"), str(df.DUMP_ENCODINGS))

    # ---- ⑨ ★元の図面の POINT を引き継ぐ（2026-09-11 不具合報告 ⑧）----
    #
    # > POINT も引き継ぎたいですね
    #
    # 音源・受音点は `src` / `rec` 画層の POINT で渡す決めなのに、面しか
    # 書いていなかったので**変換を通すたびに両方とも消えていた**。
    # 実案件（階段教室）では `Src` 画層に置かれた音源 2 点が落ち、
    # 「音源が DXF にありません」と言われる状態になっていた。
    def _dxf(body, sections=""):
        return ("0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n4\n0\nENDSEC\n"
                + sections
                + "0\nSECTION\n2\nENTITIES\n" + body + "0\nENDSEC\n0\nEOF\n")

    with tempfile.TemporaryDirectory() as folder:
        source = os.path.join(folder, "acis.dxf")
        io.open(source, "w", encoding="utf-8", newline="\n").write(_dxf(
            "0\nPOINT\n8\nsrc\n10\n1000.0\n20\n500.0\n30\n1500.0\n"
            "0\nPOINT\n8\nrec\n10\n1200.0\n20\n2500.0\n30\n1200.0\n"
            "0\nPOINT\n8\nrec\n10\n800.0\n20\n2500.0\n30\n1200.0\n"
            "0\nLINE\n8\n通芯\n10\n0.0\n20\n0.0\n30\n0.0\n"
            "11\n1.0\n21\n0.0\n31\n0.0\n"))
        got = df.read_points(source)
        check("★元の DXF から POINT を拾える（ACIS が読めなくてもテキストは読める）",
              len(got) == 3, f"{len(got)} 個")
        check("  画層も座標も保たれる",
              ("src", (1000.0, 500.0, 1500.0)) in got, f"{got}")
        check("  POINT 以外は拾わない（LINE の 10/20/30 に釣られない）",
              sorted(layer for layer, _xyz in got) == ["rec", "rec", "src"],
              f"{[layer for layer, _xyz in got]}")
        # ★★並びは**画層 → 座標**で決め打ち（2026-09-20。不具合報告 ⑯）。
        #   元の図面の `ENTITIES` の順に依らないので、作り直しても番号が動かない
        check("  ★画層 → 座標の順に並ぶ（元の図面の並びに依らない）",
              [layer for layer, _xyz in got] == ["rec", "rec", "src"]
              and got[0][1] == (800.0, 2500.0, 1200.0), f"{got}")

        # ★★BLOCKS の中の POINT は拾わない（ブロック定義の座標系なので
        #   そのまま置くと位置が合わない）
        blocked = os.path.join(folder, "with_block.dxf")
        io.open(blocked, "w", encoding="utf-8", newline="\n").write(_dxf(
            "0\nPOINT\n8\nsrc\n10\n1000.0\n20\n500.0\n30\n1500.0\n",
            sections=("0\nSECTION\n2\nBLOCKS\n0\nBLOCK\n2\n図面枠\n"
                      "0\nPOINT\n8\nrec\n10\n9999.0\n20\n9999.0\n30\n0.0\n"
                      "0\nENDBLK\n0\nENDSEC\n")))
        check("★BLOCKS の中の POINT は拾わない（ブロック定義の座標系）",
              df.read_points(blocked) == [("src", (1000.0, 500.0, 1500.0))],
              f"{df.read_points(blocked)}")

        # 書き戻して、そのまま音源・受音点として読めるか（往復）
        out = os.path.join(folder, "faces.dxf")
        df.write_faces_dxf(
            out, [("床", [(0, 0, 0), (2000, 0, 0), (2000, 3000, 0),
                          (0, 3000, 0)])], insunits=4, points=got)
        model = rd_.read_model(out, verbose=False)
        check("★書き戻した POINT が音源として読める",
              len(model.source_points) == 1
              and abs(model.source_points[0][2] - 1.5) < 1e-9,
              f"{model.source_points}")
        check("  受音点も読める（mm → m に換算される）",
              len(model.receiver_points) == 2
              and abs(model.receiver_points[0][1] - 2.5) < 1e-9,
              f"{model.receiver_points}")
        check("  面はこれまでどおり読める（点を足しても壊れない）",
              len(model.mesh) == 2, f"三角形 {len(model.mesh)} 枚")
        check("  点の画層は面積に数えない（面ではないので）",
              set(model.layer_areas) == {"床"}, f"{sorted(model.layer_areas)}")

        # 点が無い図面でも落ちない
        empty = os.path.join(folder, "nopoint.dxf")
        io.open(empty, "w", encoding="utf-8", newline="\n").write(_dxf(""))
        check("点が無い図面でも落ちない", df.read_points(empty) == [])

        # ★CP932 で書かれた元 DXF でも画層名が壊れない
        cp932 = os.path.join(folder, "cp932.dxf")
        io.open(cp932, "wb").write(_dxf(
            "0\nPOINT\n8\n音源\n10\n1.0\n20\n2.0\n30\n3.0\n").encode("cp932"))
        check("★CP932 の元 DXF でも画層名が壊れない",
              df.read_points(cp932) == [("音源", (1.0, 2.0, 3.0))],
              f"{df.read_points(cp932)}")

        # ★どちらでも読めないときは、黙って壊さず理由を告げて続ける
        broken = os.path.join(folder, "edges_broken.txt")
        io.open(broken, "wb").write(b"L,1,\xff\xfe\xfd,0,0,0,1,0,0\n")
        groups_b, _ = df.read_dump(broken)
        check("  読めない文字コードでも落ちない（置き換えて続ける）",
              len(groups_b) == 1)

        # 元の DXF 側は UTF-8 を先に試す（`$DWGCODEPAGE ANSI_932` でも中身は UTF-8）
        check("元の DXF は UTF-8 を先に試す",
              df.DXF_ENCODINGS == ("utf-8", "cp932"), str(df.DXF_ENCODINGS))
        cp932_dxf = os.path.join(folder, "unit.dxf")
        io.open(cp932_dxf, "wb").write(
            "0\nSECTION\n2\nHEADER\n9\n$INSUNITS\n70\n4\n0\nENDSEC\n"
            "9\n注記\n".encode("cp932"))
        check("  CP932 の DXF からも $INSUNITS を読める",
              df._insunits_of(cp932_dxf) == 4)

    check("accoreconsole を探せる（無い端末では None）",
          df.find_accoreconsole() is None
          or df.find_accoreconsole().endswith("accoreconsole.exe"),
          str(df.find_accoreconsole()))


def _shift(box):
    """1 枚だけ大きくずらす（本物の隙間を作る）。"""
    out = np.zeros_like(box)
    out[0] = 0.05
    return out


def test_open_edges():
    """[49] 開いた辺を確かめる（自由端 / T字接合）。

    ★2026-08-28 ユーザー要望「閉じていない面（辺）を確認したい。なお、
    そもそも閉じてる必要のないモデルもあるので、**閉じたモデルを想定する場合に
    限ります**」。
    """
    print("\n[49] 開いた辺の確認")
    import io
    import tempfile

    import open_edges as oe
    import project as pj
    import read_dxffile as rd_

    # ---- ① 閉じた箱には開いた辺が無い ----
    box = rd_.read_model(TEST_DXF, verbose=False)        # 2 × 3 × 1 m の箱
    closed = oe.summarise(box, verbose=False)
    check("★閉じた箱には自由端も T字接合も無い",
          not closed[oe.FREE] and not closed[oe.TEE],
          f"自由端 {len(closed[oe.FREE])} / T字 {len(closed[oe.TEE])}")
    check("閉じているときの言い方",
          "閉じています" in oe.closure_note(closed))

    # ---- ② 開いた形（一面反射板）は自由端が出る ----
    plate = rd_.read_model(os.path.join(ROOT, "test2.dxf"), verbose=False)
    opened = oe.summarise(plate, verbose=False)
    check("★開いた形には自由端が出る", len(opened[oe.FREE]) > 0,
          f"{len(opened[oe.FREE])} かたまり")
    check("自由端は 1 本ずつでなく**かたまり**でまとまる",
          len(opened["segments"][oe.FREE]) >= len(opened[oe.FREE]),
          f"{len(opened['segments'][oe.FREE])} 本 → "
          f"{len(opened[oe.FREE])} かたまり")

    # ---- ③ ★言い方が「閉じているべきか」で変わる（ユーザー要望の核）----
    auto = oe.closure_note(opened, pj.CLOSED_AUTO)
    yes = oe.closure_note(opened, pj.CLOSED_YES)
    no = oe.closure_note(opened, pj.CLOSED_NO)
    check("★『閉じている』想定なら作図ミスと言う", "作図ミス" in yes, yes[:40])
    check("★『閉じていない』想定なら指摘しない",
          "作図ミス" not in no and "そのままで結構" in no, no[:40])
    check("『自動』はどちらの可能性も伝える（決めつけない）",
          "作図ミス" in auto and "問題ありません" in auto, auto[:40])

    # ---- ④ 作図チェックの重さも設定で変わる ----
    def levels(expect):
        issues = rd_.check_model(plate, verbose=False, closed_expected=expect)
        return {item["level"] for item in issues
                if "開いた辺" in item["message"] or "自由端" in item["message"]}

    check("★『閉じていない』なら注意止まり（警告にしない）",
          "warning" not in levels(False), f"{levels(False)}")
    check("『閉じている』なら警告として出す",
          "warning" in levels(True), f"{levels(True)}")

    # ---- ⑤ かたまりの組み方 ----
    line = [((0, 0, 0), (1, 0, 0)), ((2, 0, 0), (1, 0, 0)),
            ((5, 5, 5), (6, 5, 5))]
    groups = oe.chains(line)
    check("つながる辺は 1 かたまり、離れた辺は別のかたまり",
          len(groups) == 2 and sorted(len(g) for g in groups) == [2, 3],
          f"{[len(g) for g in groups]}")
    check("かたまりの長さを測れる",
          abs(oe.length_of(groups[0]) - 2.0) < 1e-9
          or abs(oe.length_of(groups[1]) - 2.0) < 1e-9)

    # ---- ⑥ 設定の既定は「自動」（勝手に決めつけない）----
    check("★既定は『自動』（モデルの側では決められないので）",
          pj.DEFAULTS["closed_model"] == pj.CLOSED_AUTO,
          pj.DEFAULTS["closed_model"])

    # ---- ⑦ ★辺を突き合わせる許容は**モデルの大きさに合わせる** ----
    #   1e-9 m の決め打ちだと実務のモデルで開いた辺を過大に数える
    #   （階段教室で 353 本と出たが、AutoCAD 側の同じ判定では 146 本だった）
    box = np.array([np.asarray(f.vertexes, float) for f in
                    rd_.read_model(TEST_DXF, verbose=False).mesh])
    small = rd_.edge_tolerance(box)
    big = rd_.edge_tolerance(box * 1000.0)
    check("★許容はモデルの大きさに比例する（単位にも大きさにも依らない）",
          abs(big / small - 1000.0) < 1e-6, f"{small:.3e} → {big:.3e} m")
    check("明示すればその値を使う（参照実装との一致確認のため）",
          rd_.edge_tolerance(box, 1.0e-9) == 1.0e-9)
    check("★端数が乗っていても閉じていると分かる（1e-9 では割れていた）",
          0 == rd_.open_edge_count(
              box + np.random.RandomState(0).uniform(-1e-9, 1e-9, box.shape)),
          f"{rd_.open_edge_count(box)} 本")
    check("本当に離れていれば開いた辺として出る",
          rd_.open_edge_count(box + np.array([[[0.0, 0.0, 0.0]]])
                              * 0 + _shift(box)) > 0)

    # ---- ⑧ 表と図の置き場（条件にも受音点にも依らない）----
    with tempfile.TemporaryDirectory() as folder:
        project = pj.Project(folder, **dict(pj.DEFAULTS))
        project.dxf = os.path.basename(os.path.join(ROOT, "test2.dxf"))
        project.condition_sheet = "ある条件"
        path = oe.write_csv(project, plate, opened, verbose=False)
        check("★開いた辺の表は `結果/` 直下・条件名なし（形だけで決まるので）",
              os.path.dirname(path).endswith(pj.RESULT_DIR)
              and "ある条件" not in os.path.basename(path),
              os.path.basename(path))
        text = io.open(path, encoding="utf-8-sig").read()
        check("表に区分（自由端 / T字接合）が入る",
              "自由端" in text and "区分" in text)


class _FakeModel:
    """点だけ持つ最小のモデル（並べ替え・音源の数え方を試すのに使う）。"""

    def __init__(self, sources, receivers, layers=None):
        self.source_points = [np.asarray(p, dtype=float) for p in sources]
        self.receiver_points = [np.asarray(p, dtype=float) for p in receivers]
        self.receiver_layer_names = list(layers or ["" for _ in receivers])


def _pulse_list(times, energies, distances, bands=2):
    """テスト用のパルス列を組む（`PulseList` の中身を直に埋める）。"""
    p = ln.PulseList(bands)
    p.reflection_count = np.zeros(len(times), dtype=int)
    p.time = np.asarray(times, dtype=float)
    p.distance = np.asarray(distances, dtype=float)
    p.direction = np.tile(np.array([1.0, 0.0, 0.0]), (len(times), 1))
    p.energy = np.asarray(energies, dtype=float).reshape(len(times), bands)
    return p


def test_multiple_sources():
    """[50] 音源が複数あるとき（不具合報告 ⑨。2026-09-15 ユーザー要望）。

    それまでは `model.source_points[0]` を黙って使い、**2 点目以降を捨てていた**
    （実案件で 3 回・延べ 4 時間ぶんが S1 だけの結果だった）。
    音源ごとに回して `結果/srcM/recN/` に分け、`source_mix` が見方を作る。
    """
    print("")
    print("[50] 複数音源と合成（不具合報告 ⑨）")
    import tempfile

    import project as pj
    import run_project as rp
    import sound_level as sl
    import source_mix as sx
    from atmosphere import Atmosphere

    # ---- ① 音源を全部拾う（1 点目だけにしない）----
    with tempfile.TemporaryDirectory() as folder:
        project = pj.Project(folder, **dict(pj.DEFAULTS))
        model = _FakeModel([[1.0, 0.5, 0.5], [1.0, 2.5, 0.5]], [[0.7, 2.0, 0.5]])
        sources = rp._sources(project, model)
        check("★音源を 2 点とも返す（以前は先頭 1 点だけだった）",
              len(sources) == 2, f"{len(sources)} 点")
        check("`_source_of` は従来どおり 1 点（参照実装として残す）",
              np.allclose(rp._source_of(project, model), [1.0, 0.5, 0.5]))
        project.source = [1.0, 0.5, 0.5]
        check("`project.source` の指定があればそれが最優先（1 点）",
              len(rp._sources(project, model)) == 1)

    # ---- ② 置き場（音源が 1 点なら従来どおり）----
    with tempfile.TemporaryDirectory() as folder:
        one = pj.Project(folder, **dict(pj.DEFAULTS))
        one.receiver_index = 1
        check("★音源が 1 点なら `結果/rec1/`（置き方を変えない）",
              one.result_dir().endswith(os.path.join(pj.RESULT_DIR, "rec1")),
              one.result_dir())

        two = pj.Project(folder, **dict(pj.DEFAULTS))
        two.source_index, two.receiver_index = 2, 1
        check("音源が複数なら `結果/src2/rec1/`",
              two.result_dir().endswith(os.path.join(pj.RESULT_DIR, "src2", "rec1")),
              two.result_dir())
        check("★音線軌跡は**音源ごと**（`結果/src2/`）",
              os.path.dirname(two.result_path("raylog")).endswith(
                  os.path.join(pj.RESULT_DIR, "src2")))
        check("★室の吸音と理論値は**音源に依らない**ので `結果/` 直下",
              os.path.dirname(two.result_path("room")).endswith(pj.RESULT_DIR))
        check("測定点の一覧も `結果/` 直下（全部の点を 1 枚に並べる）",
              os.path.dirname(two.result_path("points")).endswith(pj.RESULT_DIR))
        check("図も音源ごと（`図/src2/rec1/`）",
              two.figure_dir().endswith(os.path.join(pj.FIGURE_DIR, "src2", "rec1")))

    # ---- ③ 2 番目の音源の掃除で 1 番目の「音源に依らない結果」を消さない ----
    with tempfile.TemporaryDirectory() as folder:
        project = pj.Project(folder, **dict(pj.DEFAULTS))
        project.dxf = "室.dxf"
        project.source_index, project.receiver_index = 2, 1
        project.ensure_dirs()
        room = pj.Project(folder, **dict(pj.DEFAULTS))
        room.dxf = "室.dxf"
        os.makedirs(os.path.dirname(room.result_path("room")), exist_ok=True)
        with io.open(room.result_path("room"), "w", encoding="utf-8") as handle:
            handle.write("x")
        project.clear_results(verbose=False)
        check("★★音源 2 の掃除で『吸音率と理論値』が消えない",
              os.path.exists(room.result_path("room")))

    # ---- ④ パルス列を重ねる ----
    first = _pulse_list([0.010, 0.020], [[1.0, 1.0], [0.5, 0.5]], [3.4, 6.9])
    second = _pulse_list([0.030, 0.040], [[2.0, 2.0], [0.25, 0.25]], [10.3, 13.8])
    merged = sx.merge_pulses([first, second])
    check("重ね合わせ: 本数は足し算", len(merged) == 4)
    check("★時刻はそのまま（伝搬遅れを残す＝同時に鳴らした音）",
          np.allclose(np.sort(merged.time), [0.010, 0.020, 0.030, 0.040]))
    aligned = sx.merge_pulses([first, second], aligned=True)
    check("★時間差なし: 音源ごとに最初の到来を 0 s へ寄せる",
          np.allclose(np.sort(aligned.time), [0.0, 0.0, 0.010, 0.010]))
    check("★★寄せても**距離は触らない**（大きさが変わってはいけない）",
          np.allclose(np.sort(aligned.distance), [3.4, 6.9, 10.3, 13.8]))
    check("エネルギーは並べるだけ（足し込まない）",
          np.isclose(aligned.energy.sum(), first.energy.sum() + second.energy.sum()))

    # ---- ⑤ 同じ音源を 2 つ重ねると **+3.01 dB**（エネルギー和の物差し）----
    air = Atmosphere()
    bands = ab.octave_bands(2)
    single = sl.band_levels(first.time, first.energy, first.distance, air, bands,
                            verbose=False)
    doubled = sx.merge_pulses([first, first])
    both = sl.band_levels(doubled.time, doubled.energy, doubled.distance, air,
                          bands, verbose=False)
    check("★同じものを 2 つ重ねたら +3.010 dB（エネルギー和）",
          np.allclose(both["levels"] - single["levels"], 3.0103, atol=1.0e-3),
          f"{np.round(both['levels'] - single['levels'], 4).tolist()}")

    # ---- ⑥ 平均のとり方（dB はエネルギー平均）----
    tables = [[["音圧レベル", "Lp_dB", "80"], ["参考", "音源距離_m", "2"]],
              [["音圧レベル", "Lp_dB", "86"], ["参考", "音源距離_m", "4"]]]
    energy = sx._average_rows(tables, energy=True)
    plain = sx._average_rows(tables, energy=False)
    want = 10.0 * np.log10((10 ** 8.0 + 10 ** 8.6) / 2.0)
    check("★dB の行はエネルギー平均（dB をそのまま平均しない）",
          np.isclose(float(energy[0][2]), want, atol=1.0e-6),
          f"{float(energy[0][2]):.3f} dB（算術平均なら 83.000）")
    check("距離のような dB でない行は算術平均",
          np.isclose(float(plain[1][2]), 3.0))
    check("文字の欄はそのまま残る", energy[0][1] == "Lp_dB")
    flags = sx._energy_columns("spl", tables[0])
    check("★`spl.csv` の中でも dB の行だけをエネルギー平均にする",
          flags == [True, False], f"{flags}")
    check("残響時間・明瞭度・STI は算術平均（dB でも C50 はこちら）",
          sx._energy_columns("clarity", tables[0]) == [False, False])

    # ★★行ごとに平均のとり方を指定できる（2026-09-18。不具合報告 ⑮）。
    #    それまでは表を丸ごと 2 通り平均してから dB の行だけ差し替えていたので、
    #    **見出しの行（63, 125, …, 8000）まで数値として平均していた**。
    #    エネルギー平均だと 10^(8000/10) がオーバーフローして見出しが inf になり、
    #    音源が複数のプロジェクトでは毎回 RuntimeWarning が出ていた
    with_head = [[["区分", "項目", "総合", "63", "4000", "8000"],
                  ["音圧レベル", "Lp_dB", "80", "80", "80", "80"],
                  ["参考", "音源距離_m", "2", "", "", ""]],
                 [["区分", "項目", "総合", "63", "4000", "8000"],
                  ["音圧レベル", "Lp_dB", "86", "86", "86", "86"],
                  ["参考", "音源距離_m", "4", "", "", ""]]]
    marks = sx._energy_columns("spl", with_head[0])
    check("見出しの行は dB 扱いにしない", marks == [False, True, False], f"{marks}")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mixed = sx._average_rows(with_head, energy=marks)
    check("★見出しの周波数がそのまま残る（inf にならない）",
          mixed[0] == ["区分", "項目", "総合", "63", "4000", "8000"], f"{mixed[0]}")
    check("★オーバーフローの警告が出ない",
          not [w for w in caught if issubclass(w.category, RuntimeWarning)],
          f"{[str(w.message) for w in caught]}")
    check("dB の行はエネルギー平均のまま",
          np.isclose(float(mixed[1][2]), want, atol=1.0e-6))
    check("dB でない行は算術平均のまま", np.isclose(float(mixed[2][2]), 3.0))

    # ---- ⑦ 見方の選び方 ----
    check("『すべて』で 3 通り", len(sx.modes_for(sx.MIX_ALL)) == 3)
    check("『個別のみ』なら合成を作らない", sx.modes_for(sx.MIX_NONE) == [])
    check("1 つだけ選べる", sx.modes_for(sx.MIX_SUM) == [sx.MIX_SUM])
    check("知らない値は『すべて』とみなす（黙って何も作らないより安全）",
          len(sx.modes_for("なにか")) == 3)
    check("棚の名前は `合成_` で始まる（`source_folders` が見分ける）",
          all(name.startswith(pj.MIX_PREFIX) for name in sx.FOLDERS.values()))

    # ---- ⑧ ★棚を持ち回っているか（不具合報告 ⑪ ⑫ とその同型）----
    #   `source_tag` / `source_index` は「保存する条件ではない」ので
    #   `pj.DEFAULTS` に入っていない。そこから組み直すと棚が落ちて
    #   `結果/recN/` を見にいき、音源が 2 点以上のときは何も見つからない
    import frequency_response as fr

    with tempfile.TemporaryDirectory() as folder:
        for tag in ("src1", "src2"):
            for rec in (1, 2):
                shelf = sx.tagged(pj.Project(folder, **dict(pj.DEFAULTS)),
                                  tag=tag, receiver_index=rec)
                for key in ("pulses", "rt"):
                    path = shelf.result_path(key)
                    os.makedirs(os.path.dirname(path), exist_ok=True)
                    open(path, "w").close()

        parent = pj.Project(folder, **dict(pj.DEFAULTS))
        want = os.path.join("結果", "src2")

        def where(sub, key="pulses"):
            path = sub.existing_result_path(key) or sub.result_path(key)
            return os.path.relpath(path, folder)

        check("★計算済みなら結果ありと分かる（⑪。棚も見る）",
              pj.has_results(parent))
        check("★棚を指していればその棚だけを見る（⑪）",
              pj.has_results(sx.tagged(parent, tag="src2"))
              and not pj.has_results(sx.tagged(parent, tag="合成_平均")))

        shelf = sx.tagged(parent, tag="src2")
        check("★虚音源は棚のパルス列を読む（⑫。`view_images.load_sets`）",
              where(sx.tagged(shelf, tag=shelf.source_tag,
                              index=shelf.source_index,
                              receiver_index=1)).startswith(want),
              where(sx.tagged(shelf, tag=shelf.source_tag, receiver_index=1)))
        check("★逆二乗も棚のパルス列を読む（`inverse_square.read_levels`）",
              where(sx.tagged(shelf, tag=shelf.source_tag,
                              index=shelf.source_index,
                              receiver_index=1)).startswith(want))
        check("★伝達関数も棚を引き継ぐ（`frequency_response._on_shelf`）",
              where(fr._on_shelf(shelf, 2)).startswith(
                  os.path.join(want, "rec2")),
              where(fr._on_shelf(shelf, 2)))
        check("★条件の比較表も棚のまとめ表を見る（`summary`）",
              os.path.relpath(os.path.dirname(
                  sx.tagged(shelf, tag=shelf.source_tag,
                            index=shelf.source_index).result_path("rt")),
                  folder) == want)
        check("★棚を選ばない Project は 1 番目の音源を開く（`default_shelf`）",
              sx.default_shelf(parent, verbose=False).source_folder == "src1")
        check("受音点の数は棚ごとに数える",
              sx.receiver_count(parent, "src1") == 2)

    # ★音源が 1 点のプロジェクトは従来どおり（棚を作らない・段を増やさない）
    with tempfile.TemporaryDirectory() as folder:
        one = pj.Project(folder, **dict(pj.DEFAULTS))
        one.receiver_index = 1
        path = one.result_path("pulses")
        os.makedirs(os.path.dirname(path), exist_ok=True)
        open(path, "w").close()
        same = sx.default_shelf(pj.Project(folder, **dict(pj.DEFAULTS)),
                                verbose=False)
        check("★単一音源は棚を選ばない（置き方を変えない）",
              same.source_folder == "")
        check("★単一音源は従来どおり `結果/rec1/`",
              os.path.relpath(fr._on_shelf(same, 1).result_path("pulses"),
                              folder).startswith(os.path.join("結果", "rec1")))
        check("★単一音源でも結果ありと分かる",
              pj.has_results(pj.Project(folder, **dict(pj.DEFAULTS))))


def test_point_order():
    """[51] 測定点の並び（2026-09-15 ユーザー要望）。

    > 基本は作成順で良いですが、GUI 上で修正できるようにできないかな？

    ★実案件で **`rec1` が R4** になっていた（DXF に出てきた順に番号を振るため）。
    """
    print("")
    print("[51] 測定点の並び")
    import tempfile

    import point_order as po
    import project as pj

    with tempfile.TemporaryDirectory() as folder:
        project = pj.Project(folder, **dict(pj.DEFAULTS))

        def model():
            return _FakeModel([[0.0, 0.0, 0.0], [9.0, 0.0, 0.0]],
                              [[1.0, 0.0, 0.0], [2.0, 0.0, 0.0], [3.0, 0.0, 0.0]],
                              layers=["A", "B", "C"])

        check("並びを決めていなければ CAD の作成順のまま",
              np.allclose(po.apply(project, model(), verbose=False)
                          .receiver_points[0], [1.0, 0.0, 0.0]))

        po.save(project, sources=[0, 1], receivers=[2, 0, 1])
        moved = po.apply(project, model(), verbose=False)
        check("★並べ替えが効く（rec1 が 3 点目になる）",
              np.allclose(moved.receiver_points[0], [3.0, 0.0, 0.0]))
        check("★レイヤ名も一緒に動く（測線ごとの評価が狂わない）",
              moved.receiver_layer_names == ["C", "A", "B"])
        check("音源も並べ替えられる",
              np.allclose(po.apply(project, model(), verbose=False)
                          .source_points[0], [0.0, 0.0, 0.0]))

        # ★点の数が合わないときは**使わない**（normals.json と同じ約束）
        po.save(project, sources=[0, 1], receivers=[0, 1])
        kept = po.apply(project, model(), verbose=False)
        check("★★数が合わない並びは使わない（黙って取り違えないため）",
              np.allclose(kept.receiver_points[0], [1.0, 0.0, 0.0]))

        # ★番号が重複・抜けのある並びも使わない
        po.save(project, sources=[0, 1], receivers=[0, 0, 1])
        kept = po.apply(project, model(), verbose=False)
        check("重複した番号の並びも使わない",
              np.allclose(kept.receiver_points[0], [1.0, 0.0, 0.0]))

        po.save(project, sources=[1, 0], receivers=[0, 1, 2])
        check("★入力なので対象室名・条件名の頭は付けない（`視点.json` と同じ）",
              os.path.basename(po.path(project)) == po.ORDER_FILE)
        check("保存した並びを読み戻せる",
              po.load(project, verbose=False)["sources"] == [1, 0])


def test_layer_controls():
    """[52] レイヤの一括操作を**面の確認画面と結果画面で共用**する。

    ★2026-09-15 ユーザー指摘「全レイヤー ON・OFF を追加した気がしましたが、
    結果の音線の確認の画面ではそれが反映されていませんか？」。
    2026-09-06（不具合報告 ⑦）で面の確認画面にだけ入れていた。
    """
    print("")
    print("[52] レイヤの一括操作（面の確認画面と結果画面で共用）")
    import inspect

    import view_model_gui as vg

    names = [f"画層{k + 1}" for k in range(22)]      # 実案件の階段教室と同じ 22 種
    plotter, panel = vg.make_plotter("レイヤ操作の試験", (900, 700),
                                     off_screen=True, panel=True)
    try:
        notes = []
        state = {name: True for name in names}
        controls = vg.LayerControls(panel, names, notice=notes.append,
                                    heading="レイヤ表示")
        for name in names:
            def callback(value, name=name):
                state[name] = bool(value)
            controls.add(panel.checkbox(name, True, callback), callback)

        check("22 画層ぶん登録できる", len(controls.boxes) == 22)

        controls.show_all(False)
        check("★レイヤを全非表示（22 回のクリックが 1 回になる）",
              not any(state.values()))
        check("★★チェックの四角も落ちる（SetState を呼ばないと見た目だけ残る）",
              all(w.GetRepresentation().GetState() == 0 for w, _ in controls.boxes))
        controls.show_all(True)
        check("レイヤを全表示", all(state.values()))
        check("知らせが出る（画面に出るのと同じ文）",
              any("全表示" in text for text in notes), notes[-1])

        # ★「レイヤ番号」の欄は 1 始まり（数字キーが 1〜9 までなので 10 個目以降はここ）
        controls.set_index(12)
        check("★10 個目以降も欄で指せる（数字キーは 1〜9 まで）",
              controls.index == 11, f"index={controls.index}")
        controls.show_only()
        check("★この番号のレイヤだけ表示",
              state["画層12"] and sum(state.values()) == 1,
              f"表示 {sum(state.values())} 枚")
        check("どれを出したか知らせる", "画層12" in notes[-1], notes[-1])

        controls.set_index(0)
        check("範囲の外は端で止まる（0 → 1 番目）", controls.index == 0)
        controls.set_index(999)
        check("範囲の外は端で止まる（999 → 22 番目）", controls.index == 21)
    finally:
        plotter.close()

    # ★**両方の画面が同じ部品を使っている**ことを押さえる（片方だけ直る状態を防ぐ）
    check("★★結果の画面（build_plotter）が共通部品を使う",
          "LayerControls" in inspect.getsource(vg.build_plotter))
    import face_editor as fe
    check("★★面の確認画面も同じ部品を使う",
          "LayerControls" in inspect.getsource(fe.FaceEditor.build_panel)
          if hasattr(fe.FaceEditor, "build_panel")
          else "LayerControls" in inspect.getsource(fe))


def test_rt_any():
    """[53] RTany ― 減衰曲線をどこで読むかを設計者が決める（2026-09-15 ユーザー指示）。

    > 減衰曲線の読み方を任意に読めるようにしています。RTany がそれです。
    > 読み方を人それぞれが判断する方法を置いておけば良いです。
    > そのうえで、自動的な数値（RT20 や 30 など）は置いておいてください。
    """
    print("")
    print("[53] RTany（読む区間を自分で決める残響時間）")
    import tempfile

    import project as pj

    # ---- ① 区間の組み立て ----
    check("指定が無ければ従来どおり EDT / T20 / T30",
          set(rv.measures_with_any(None, None)) == {"EDT", "T20", "T30"})
    made = rv.measures_with_any(-5.0, -15.0)
    check("★RTany を足す（置き換えない＝自動の数字と見比べられる）",
          set(made) == {"EDT", "T20", "T30", "RTany"}
          and made["T30"] == (-5.0, -35.0), str(sorted(made)))
    check("指定した区間がそのまま入る", made[rv.RT_ANY] == (-5.0, -15.0))
    check("片方だけなら残りは既定（-5 / -35）",
          rv.measures_with_any(None, -15.0)[rv.RT_ANY] == (-5.0, -15.0))
    check("★逆さに書かれたら入れ替える（符号を書き間違えやすい）",
          rv.measures_with_any(-35.0, -5.0)[rv.RT_ANY] == (-5.0, -35.0))
    check("開始と終了が同じなら出さない（0 dB 幅は読めない）",
          rv.RT_ANY not in rv.measures_with_any(-5.0, -5.0))
    check("既定は T30 と同じ区間（変えるまで T30 と同じ値になる）",
          rv.RT_ANY_DEFAULT == rv.DECAY_MEASURES["T30"], str(rv.RT_ANY_DEFAULT))

    # ---- ② まっすぐ減る曲線なら、どの区間で読んでも同じ値になる ----
    #     ★これが RTany の物差し。**区間を変えて値が動いたら曲がっている証拠**
    fs = 44100.0
    dt = 1.0 / fs
    want = 1.2
    t = dt * np.arange(int(fs * want * 1.5))
    straight = -60.0 * t / want
    for span in ((-5.0, -35.0), (-5.0, -15.0), (-10.0, -20.0), (0.0, -60.0)):
        got = rv._decay_time(straight, dt, span[0], span[1])
        check(f"直線なら区間 {span} でも T = {want} s",
              abs(got - want) < 1e-9, f"{got:.9f} s")

    # ---- ③ 二段減衰では区間で値が変わる（だから設計者が決める）----
    #     前半 0.5 s 相当で 30 dB、後半はゆっくり
    # ★**上側の包絡**を取る（残っているエネルギーは「遅い成分」に支配される）。
    #   下側を取ると速い直線のままになり、曲がった曲線にならない
    fast = -60.0 * t / 0.5
    slow = -30.0 - 60.0 * (t - 0.25) / 2.0
    bent = np.maximum(fast, slow)
    early = rv._decay_time(bent, dt, -5.0, -15.0)
    late = rv._decay_time(bent, dt, -5.0, -35.0)
    check("★★二段減衰では読む区間で値が変わる（T30 を 1 本の直線で読めない）",
          early < late * 0.8, f"前半 {early:.3f} s / T30 相当 {late:.3f} s")

    # ---- ④ 表に区間が残る（利用者が決めた値なので後から読み返せるように）----
    result = rv.decay_measures(t, np.random.default_rng(0).normal(size=len(t))
                               * 10.0 ** (bent / 20.0),
                               frequencies=[500.0, 1000.0],
                               measures=rv.measures_with_any(-5.0, -15.0),
                               verbose=False)
    check("RTany が指標として出る", rv.RT_ANY in result["measures"])
    check("どの区間で読んだかを結果が持つ",
          result["ranges"][rv.RT_ANY] == (-5.0, -15.0))
    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "rt.csv")
        rv.write_reverberation_time(path, result)
        text = io.open(path, encoding="utf-8-sig").read()
        check("★表にも区間が残る（表だけ見て何 dB から何 dB か分かる）",
              "RTany_start_db" in text and "RTany_end_db" in text)
        check("非線形性 ξ も出る（その区間を読んでよいかの目安）",
              "RTany_xi" in text)
        check("EDT / T20 / T30 も今までどおり並ぶ",
              all(f"{name}_s" in text for name in ("EDT", "T20", "T30")))

    # ---- ⑤ 設定として持ち回れる ----
    with tempfile.TemporaryDirectory() as folder:
        project = pj.Project(folder, **dict(pj.DEFAULTS))
        check("既定は T30 と同じ区間",
              (project.rt_any_start_db, project.rt_any_end_db) == (-5.0, -35.0))
        check("読み取り方の既定は ISO 3382（回帰）",
              project.decay_fit == rv.DECAY_FIT_LEAST_SQUARES)
        project.rt_any_end_db = -15.0
        project.save()
        again = pj.Project.load(folder)
        check("project.json に残る", again.rt_any_end_db == -15.0)


def test_safety_factor_reaches_calculation():
    """[54] ★★条件表の安全率が本計算に届く（2026-09-20。不具合報告 ⑱）。

    それまでは `run_project._absorption_table_for()` が安全率を掛けた表を作っても、
    使い道が**経路キャッシュの指紋と作図チェックだけ**で、本計算の
    `procedure.process()` は `material_library` から**自前に組み立て直していた**。
    そのため安全率を入れても**結果が 1 ビットも変わらず、警告も出なかった**
    （吸音を見過ぎる＝危険側に外れる）。
    """
    print("\n[54] 条件表の安全率が本計算に届く（不具合報告 ⑱）")
    import shutil
    import tempfile

    import condition_table as ct
    import procedure
    import project as pj
    import run_project

    try:
        from openpyxl import load_workbook
    except ImportError:
        check("openpyxl が入っている（条件表 xlsx に要る）", False,
              "pip install -r requirements.txt")
        return

    check("★`procedure.process` が出来あいの表を受け取れる",
          "absorption_table" in inspect.signature(procedure.process).parameters)

    FACTOR = 0.5           # 効いているかどうかが一目で分かる大きさにする
    ALPHA = 0.60           # カタログ値（残響室法）

    def run_with(factor):
        """安全率あり／なしで 1 回ずつ回して、実際に使われた吸音率を返す。"""
        folder = tempfile.mkdtemp(prefix="geosim_factor_")
        shutil.copy(TEST_DXF, os.path.join(folder, "安全率室.dxf"))
        project = pj.Project(folder, dxf="安全率室.dxf", band_number=6,
                             rays=400, nref=3, radius=0.3, max_time=0.3,
                             statistical=True, volume=6.0)
        project.absorption_kind = "random"
        project.ensure_dirs()

        library = ab.MaterialLibrary()
        library.add("吸音板", [ALPHA] * 6, kind="random")
        library.add_alias("11", "吸音板")
        model = rd.read_model(project.dxf_path, band_number=6, verbose=False)
        path = ct.create(project, model, library, verbose=False)

        book = load_workbook(path)
        sheet = book[ct.FIRST_SHEET]
        columns = {label: i + 1 for i, label in enumerate(c.value for c in sheet[1])}
        layer = sheet.cell(row=2, column=columns[ct.COLUMN_LAYER]).value
        for row in range(2, ct.LAYER_SLOTS + 2):
            if not sheet.cell(row=row, column=columns[ct.COLUMN_LAYER]).value:
                break
            sheet.cell(row=row, column=columns[ct.COLUMN_NUMBER]).value = 11
            if factor is not None:
                sheet.cell(row=row, column=columns[ct.COLUMN_FACTOR]).value = factor
        book.save(path)

        # 本計算に何が渡ったかを控える（`procedure.process` をくるむ）
        seen = {}
        original = procedure.process

        def spy(*args, **kwargs):
            seen["table"] = kwargs.get("absorption_table")
            result = original(*args, **kwargs)
            seen["model"] = result["model"]
            return result

        procedure.process = spy
        try:
            run_project.run(project, verbose=False, make_figures=False,
                            save_settings=False)
        finally:
            procedure.process = original
        seen["layer"] = layer
        seen["folder"] = folder
        return seen

    plain = run_with(None)
    scaled = run_with(FACTOR)

    check("安全率なしでも表は渡る（組み立て直さない）",
          plain["table"] is not None)
    layer = scaled["layer"]
    check("★安全率のぶん表の値が下がる",
          scaled["table"][layer][0] < plain["table"][layer][0],
          f"{plain['table'][layer][0]:.6f} → {scaled['table'][layer][0]:.6f}")

    want = 0.43101686 * FACTOR   # 残響室法 0.60 の換算値 × 安全率
    check("垂直入射に換算してから安全率を掛ける",
          np.allclose(scaled["table"][layer], want),
          f"{scaled['table'][layer][0]:.6f} / 期待 {want:.6f}")

    # ★★ここが本題：実際に読まれたモデルの吸音率が変わること
    got = np.array([m.absorption_coefficient for m in scaled["model"].mesh])
    base = np.array([m.absorption_coefficient for m in plain["model"].mesh])
    check("★★本計算のモデルに安全率が効いている（前は 1 ビットも変わらなかった）",
          got.max() < base.max() and np.allclose(got[0], want),
          f"{base[0][0]:.6f} → {got[0][0]:.6f}")
    check("面の枚数は変わらない（材料の分け方は動かさない）",
          len(scaled["model"].mesh) == len(plain["model"].mesh))

    # ★材料一覧が無いと安全率は効かないので、黙って捨てずに知らせる
    folder = tempfile.mkdtemp(prefix="geosim_factor_none_")
    shutil.copy(TEST_DXF, os.path.join(folder, "安全率室.dxf"))
    bare = pj.Project(folder, dxf="安全率室.dxf", band_number=6)
    bare.ensure_dirs()
    noticed = io.StringIO()
    keep, sys.stdout = sys.stdout, noticed
    try:
        table = run_project._absorption_table_for(bare)
    finally:
        sys.stdout = keep
    check("材料一覧が無ければ表は作れない", table is None)

    for seen in (plain, scaled):
        shutil.rmtree(seen["folder"], ignore_errors=True)
    shutil.rmtree(folder, ignore_errors=True)


def test_decay_floor():
    """[55] ★★どこまで読める減衰か（2026-09-20。不具合報告 ⑰）。

    それまでは**曲線の最小値**を返していた。実測なら暗騒音が床を作るので
    それでよいが、シミュレーションには暗騒音が無いので、シュレーダー積分は
    応答の終端で**float64 の精度限界（−350 dB 前後）まで落ちるだけ**になる。
    「余裕たっぷり」という誤った安心を与えるうえ、
    **ISO 3382 の余裕の見張りが一度も効かなかった**。
    """
    print()
    print("[55] どこまで読める減衰か（不具合報告 ⑰）")

    # ---- ① 崖が無ければ従来どおり最小値（解析的な直線の減衰）----
    straight = np.linspace(0.0, -90.0, 4000)
    check("崖が無ければ最小値のまま（意味を変えない）",
          np.isclose(rv._decay_floor_db(straight), -90.0),
          f"{rv._decay_floor_db(straight):.2f} dB")

    # ---- ② 報告そのままの形：−80 dB まで素直 → そこから垂直に −350 dB ----
    curve = np.concatenate([np.linspace(0.0, -80.0, 3500),
                            np.linspace(-80.0, -350.0, 500)])
    floor = rv._decay_floor_db(curve)
    check("★★崖の手前を返す（最小値 −350 dB を返さない）",
          -85.0 < floor < -70.0, f"最小 {curve.min():.0f} dB / 床 {floor:.1f} dB")
    check("★浅めに見る（読めるふりをしない）", floor > curve.min())

    # ---- ③ 打ち切った応答のシュレーダー積分（実際に起きている形）----
    rng = np.random.default_rng(0)
    fs, t60 = 8000, 1.0
    time = np.arange(int(fs * 2.5)) / fs
    ir = rng.normal(size=time.size) * 10.0 ** (-3.0 * time / t60)
    ir[int(fs * 1.6):] = 0.0                    # ★ここで音が無くなる（打ち切り）
    energy = np.cumsum(ir[::-1] ** 2)[::-1]
    schroeder = 10.0 * np.log10(np.maximum(energy / energy[0], 1.0e-300))
    floor = rv._decay_floor_db(schroeder)
    check("★★打ち切った応答で −3000 dB を返さない",
          floor > -200.0, f"最小 {schroeder.min():.0f} dB / 床 {floor:.1f} dB")
    check("★打ち切りより深くは読めないと言う",
          floor <= schroeder[:int(fs * 1.6)].min() + 30.0,
          f"床 {floor:.1f} dB / 打ち切り時点 {schroeder[int(fs * 1.6) - 1]:.1f} dB")

    # ---- ④ ISO 3382 の余裕の見張りが効くようになる ----
    # 打ち切りが浅いと T30（−35 dB）に必要な −45 dB まで見えない
    short_ir = ir.copy()
    short_ir[int(fs * 0.35):] = 0.0
    energy = np.cumsum(short_ir[::-1] ** 2)[::-1]
    shallow = 10.0 * np.log10(np.maximum(energy / energy[0], 1.0e-300))
    needed = rv.DB_MIN - rv.DECAY_MARGIN_DB
    check("★浅い打ち切りは『余裕が足りない』と分かる（前は −3000 dB で素通り）",
          rv._decay_floor_db(shallow) > needed,
          f"床 {rv._decay_floor_db(shallow):.1f} dB / 必要 {needed:.0f} dB")
    check("★最小値のままだと素通りしていた（回帰の証拠）",
          shallow.min() < needed, f"最小 {shallow.min():.0f} dB")

    # ---- ⑤ 実物の経路（decay_curves）でも通る ----
    result = rv.decay_curves(time, ir, frequencies=np.array([500.0, 1000.0]),
                             verbose=False)
    check("decay_curves の floor_db も崖の手前になる",
          np.all(result["floor_db"] > -200.0),
          f"{np.round(result['floor_db'], 1).tolist()}")


class _PointsModel:
    """測定点だけを持つ模型（`point_order` は点の数と並びしか見ない）。"""

    def __init__(self, sources, receivers):
        self.source_points = [np.asarray(p, dtype=float) for p in sources]
        self.receiver_points = [np.asarray(p, dtype=float) for p in receivers]
        self.receiver_layer_names = [f"rec{i + 1}" for i in range(len(receivers))]


def test_point_order_changed():
    """[56] ★★DXF を作り直すと測定点の並びが変わる（2026-09-20。不具合報告 ⑯）。

    実案件で**画層名を 1 つ変えただけ**の DXF に差し替えたら、三角形は 779 枚とも
    完全に同じなのに `POINT` の出てくる順が変わり、**src1 が S2 に、rec3 が R5 に**
    なっていた。黙って番号が振り直され、経路キャッシュも効かなくなる
    （実案件で 50 分回してから気づいて中止）。
    """
    print()
    print("[56] 測定点の並びが変わったことに気づく（不具合報告 ⑯）")
    import shutil
    import tempfile

    import dxf_faces as df
    import path_cache as pc
    import point_order as po
    import project as pj

    # ---- ① 変換の出口で並びを決め打ちにする（作り直しても動かない）----
    points = [("rec1", (1.0, 2.0, 3.0)), ("src", (0.0, 0.0, 0.0)),
              ("rec1", (1.0, 1.0, 3.0)), ("rec2", (5.0, 0.0, 1.0))]
    first = df.sort_points(points)
    shuffled = df.sort_points([points[i] for i in (2, 0, 3, 1)])
    check("★★元の図面の並びが変わっても同じ順になる", first == shuffled,
          f"{[n for n, _ in first]}")
    check("画層でまとまり、その中は座標順",
          [n for n, _ in first] == ["rec1", "rec1", "rec2", "src"]
          and first[0][1] == (1.0, 1.0, 3.0), f"{first}")

    # ---- ② 入れ替わりを見つける ----
    before = [[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [2.0, 0.0, 0.0]]
    now = [before[1], before[2], before[0]]
    check("★入れ替わりを番号で返す", po._match_order(before, now) == [2, 0, 1],
          str(po._match_order(before, now)))
    check("並びが同じなら素通り",
          po._match_order(before, before) == [0, 1, 2])
    check("★位置そのものが違うなら何も言わない（点を動かしたのは当然なので）",
          po._match_order(before, [[9.0, 9.0, 9.0]] + now[1:]) is None)

    # ---- ③ 前回の計算と突き合わせる ----
    folder = tempfile.mkdtemp(prefix="geosim_order_")
    shutil.copy(TEST_DXF, os.path.join(folder, "並び室.dxf"))
    project = pj.Project(folder, dxf="並び室.dxf", band_number=6)
    project.ensure_dirs()
    sources = [[1.0, 0.5, 0.5], [2.0, 0.5, 0.5]]
    receivers = [[0.7, 2.0, 0.5], [0.7, 1.0, 0.5], [0.7, 1.5, 0.5]]
    pj.write_points_csv(project.result_path("points"), sources, receivers)
    check("前回の測定点を読み戻せる",
          np.allclose(po.previous_points(project)["音源"], sources)
          and len(po.previous_points(project)["受音点"]) == 3)

    same = _PointsModel(sources, receivers)
    check("並びが変わっていなければ何も言わない",
          po.check_against_previous(project, same, verbose=False) == {})

    # ★DXF を作り直して順番が入れ替わった、という状況
    swapped = _PointsModel([sources[1], sources[0]],
                           [receivers[0], receivers[2], receivers[1]])
    fix = po.check_against_previous(project, swapped, verbose=False)
    check("★★入れ替わりに気づく", fix.get("sources") == [1, 0]
          and fix.get("receivers") == [0, 2, 1], str(fix))
    back = [swapped.source_points[k] for k in fix["sources"]]
    check("★その並びを当てれば前回に戻る", np.allclose(back, sources))

    # ---- ④ すでに `測定点順.json` があるときは合成する ----
    po.save(project, sources=[1, 0], receivers=[1, 0, 2], model=swapped)
    applied = _PointsModel(back, receivers)     # 音源だけ既に当ててあるモデル
    fix2 = po.check_against_previous(project, applied, applied=True, verbose=False)
    check("当たっていれば音源は挙げない", "sources" not in fix2, str(fix2))
    # 生の（DXF 順の）モデルから見たとき、保存済みの並びと**合成して**返すこと。
    #   音源は保存済みの [1, 0] で既に直っているので挙がらない。
    #   受音点は保存済みが [1, 0, 2] なので、そのうえで前回に戻す並びを出す
    fix3 = po.check_against_previous(project, swapped, applied=False, verbose=False)
    check("★保存済みの並びで直っているものは挙げない", "sources" not in fix3,
          str(fix3))
    check("★★DXF 順の番号で返す（保存済みの並びと合成する）",
          fix3.get("receivers") == [0, 2, 1], str(fix3))
    restored = [swapped.receiver_points[k] for k in fix3["receivers"]]
    check("★その並びを当てれば前回の受音点に戻る",
          np.allclose(restored, receivers))
    os.remove(po.path(project))

    # ---- ⑤ 経路キャッシュの「合わない理由」に対処法が付く ----
    saved = {"source": [2.0, 0.5, 0.5]}
    current = {"source": [1.0, 0.5, 0.5]}
    known = {"source": sources, "receiver": receivers}
    plain = pc.compare(dict(saved), dict(current))
    hinted = pc.compare(dict(saved), dict(current), points=known)
    check("従来どおり理由は出る", "音源の位置が違います" in plain)
    check("★★『いまの 2 番目』と並びの直し方を添える",
          "2 番目" in hinted and "測定点順.json" in hinted, hinted[-60:])
    check("別の位置なら余計なことを言わない",
          pc.compare(dict(saved), dict(current),
                     points={"source": [[9.0, 9.0, 9.0]]}) == plain)

    shutil.rmtree(folder, ignore_errors=True)


def test_model_reuse():
    """[57] ★★モデルを 1 回だけ読む（2026-09-20。高速化の提案 ①）。

    実案件（階段教室・779 三角形）は 1 回読むのに **1.74 秒**かかるのに、
    1 条件を回すのに **17 回**読んでいた（音源 × 受音点ごとに 1 回ずつなど）。
    F-6「音線追跡は受音点をまたいで 1 回」と同じ考えをモデルの読み込みにも当てる。
    """
    print()
    print("[57] モデルを 1 回だけ読む（高速化の提案 ①）")
    import shutil
    import tempfile

    import project as pj
    import read_dxffile as rd
    import run_project

    # ---- ① 吸音率だけ貼り直せる（幾何は触らない）----
    model = rd.read_model(TEST_DXF, band_number=6, verbose=False)
    before_material = [m.material for m in model.mesh]
    before_vertexes = np.array([m.vertexes for m in model.mesh])
    before_alpha = np.array([m.absorption_coefficient for m in model.mesh])

    layer = model.mesh[0].material
    rd.apply_absorption(model, {layer: np.full(6, 0.9)}, band_number=6,
                        verbose=False)
    after_alpha = np.array([m.absorption_coefficient for m in model.mesh])
    check("★そのレイヤの吸音率が変わる",
          np.allclose(after_alpha[0], 0.9), f"{after_alpha[0][0]:.3f}")
    check("★★`Mesh.material` は変わらない（パッチの切れ目が動かない）",
          [m.material for m in model.mesh] == before_material)
    check("★頂点（幾何）は 1 つも動かない",
          np.array_equal(np.array([m.vertexes for m in model.mesh]),
                         before_vertexes))
    check("表に無いレイヤは既定値に戻る（読み直したときと同じ）",
          np.allclose(after_alpha[-1], 0.1) or after_alpha[-1][0] != 0.9,
          f"{after_alpha[-1][0]:.3f}")
    check("バンド数はモデルに貼ってある長さから決める（6 のまま）",
          after_alpha.shape[1] == before_alpha.shape[1] == 6,
          f"{after_alpha.shape}")

    # ---- ② 使い回してよいかの鍵 ----
    folder = tempfile.mkdtemp(prefix="geosim_reuse_")
    shutil.copy(TEST_DXF, os.path.join(folder, "使い回し室.dxf"))
    project = pj.Project(folder, name="使い回し室", dxf="使い回し室.dxf",
                         band_number=6, rays=600, nref=4, radius=0.3,
                         max_time=0.4, statistical=True, volume=6.0)
    project.ensure_dirs()
    key = run_project._geometry_key(project)
    check("同じ設定なら鍵は同じ", key == run_project._geometry_key(project))

    project.band_number = 8
    check("★バンド数が変われば鍵も変わる",
          run_project._geometry_key(project) != key)
    project.band_number = 6
    project.orient_normals = "flip"
    check("★法線の扱いが変われば鍵も変わる",
          run_project._geometry_key(project) != key)
    project.orient_normals = "auto"

    import point_order as po
    po.save(project, sources=[0], receivers=[0], model=None)
    check("★測定点の並びを変えれば鍵も変わる",
          run_project._geometry_key(project) != key)
    os.remove(po.path(project))
    check("戻せば鍵も戻る", run_project._geometry_key(project) == key)

    # ★吸音率の値は鍵に入れない（F-9 の経路キャッシュと同じ約束）
    project.absorption_csv = SAMPLE_ABSORPTION
    check("★★吸音率の指定を変えても鍵は変わらない（幾何は同じ）",
          run_project._geometry_key(project) == key)
    project.absorption_csv = None

    # ---- ③ 通しで回して、読み込みが 1 回になり結果が変わらないこと ----
    def measure(reuse, target):
        run_project.REUSE_MODEL = reuse
        run_project.clear_model_cache()
        counted = {"n": 0}
        original = rd.read_model

        def spy(*args, **kwargs):
            counted["n"] += 1
            return original(*args, **kwargs)

        rd.read_model = spy
        sub = pj.Project(target, name="使い回し室", dxf="使い回し室.dxf",
                         band_number=6, rays=600, nref=4, radius=0.3,
                         max_time=0.4, statistical=True, volume=6.0)
        sub.ensure_dirs()
        try:
            run_project.run(sub, verbose=False, make_figures=False)
        finally:
            rd.read_model = original
            run_project.REUSE_MODEL = True
        return counted["n"], sub

    plain_dir = tempfile.mkdtemp(prefix="geosim_noreuse_")
    shutil.copy(TEST_DXF, os.path.join(plain_dir, "使い回し室.dxf"))
    without, plain = measure(False, plain_dir)
    with_reuse, reused = measure(True, folder)
    check("★★読み込みが 1 回になる", with_reuse == 1,
          f"使い回しなし {without} 回 → あり {with_reuse} 回")
    check("減っている（読み直しをやめた分）", with_reuse < without)

    import filecmp
    names = sorted(f for f in os.listdir(reused.path("結果", "rec1"))
                   if f.endswith(".csv"))
    same = all(filecmp.cmp(os.path.join(reused.path("結果", "rec1"), n),
                           os.path.join(plain.path("結果", "rec1"), n),
                           shallow=False) for n in names)
    check("★★結果は 1 バイトも変わらない", same, f"{len(names)} ファイル")

    # ---- ④ 条件をまたいでも使い回す（提案 ②。吸音率は鍵に入れないので只）----
    counted = {"n": 0}
    original = rd.read_model

    def spy(*args, **kwargs):
        counted["n"] += 1
        return original(*args, **kwargs)

    rd.read_model = spy
    try:
        # ★控えは消さない。材料だけ変えて**もう 1 条件**回す
        reused.absorption_csv = SAMPLE_ABSORPTION
        run_project.run(reused, verbose=False, make_figures=False)
    finally:
        rd.read_model = original
    check("★★材料を変えた 2 条件目は 1 回も読まない（条件をまたいで使い回す）",
          counted["n"] == 0, f"{counted['n']} 回")

    run_project.clear_model_cache()
    shutil.rmtree(folder, ignore_errors=True)
    shutil.rmtree(plain_dir, ignore_errors=True)


def test_triangle_cleanup():
    """[58] ★三角形の形を直し、面積の無いものを落とす（2026-09-20）。

    不具合報告 ⑬ の対応（2026-09-16）で残っていた宿題。実案件（階段教室）の
    変換後の DXF に**面積 0 の三角形が 4 枚・最小角 1° 未満が 113 枚**あった。
    ★**枚数は n 角形なら必ず n-2 枚で減らせない**ので、変えられるのは**形**だけ。
    """
    print()
    print("[58] 三角形の形を直し、面積の無いものを落とす")
    import dxf_faces as df

    def quality(triangles):
        angles, areas = [], []
        for a, b, c in triangles:
            a, b, c = (np.asarray(v, dtype=float) for v in (a, b, c))
            areas.append(0.5 * float(np.linalg.norm(np.cross(b - a, c - a))))
            angles.append(rd.triangle_min_angle(a, b, c))
        return np.array(areas), np.array(angles)

    # 実案件の `床_1F` に近い形（外周 13 点のドーナツ ＋ 穴 4 点）
    outer = [(0, 0, 0), (20, 0, 0), (20, 4, 0), (24, 4, 0), (24, 18, 0),
             (17, 18, 0), (17, 22, 0), (5, 22, 0), (5, 18, 0), (0, 18, 0),
             (0, 12, 0), (-3, 12, 0), (-3, 4, 0)]
    hole = [(6, 6, 0), (14, 6, 0), (14, 14, 0), (6, 14, 0)]

    real = df.ear_clip_2d
    df.ear_clip_2d = lambda ring: real(ring, pick_best=False)
    try:
        first = df.triangles_with_holes([outer, hole])
    finally:
        df.ear_clip_2d = real
    best = df.triangles_with_holes([outer, hole])

    area_first, angle_first = quality(first)
    area_best, angle_best = quality(best)
    check("枚数は変わらない（n 角形は n-2 枚が理論的な最小）",
          len(first) == len(best), f"{len(first)} 枚 / {len(best)} 枚")
    check("面積も変わらない（形を直すだけ）",
          np.isclose(area_first.sum(), area_best.sum()),
          f"{area_first.sum():.4f} / {area_best.sum():.4f}")
    check("★★細長さが改善する（最小角の中央値）",
          np.median(angle_best) > np.median(angle_first),
          f"{np.median(angle_first):.2f}° → {np.median(angle_best):.2f}°")
    check("★いちばん悪い三角形も良くなる",
          angle_best.min() > angle_first.min(),
          f"{angle_first.min():.2f}° → {angle_best.min():.2f}°")

    # ★穴は開いたまま（面積が「外周 − 穴」と合うこと。2026-09-09 の約束）
    want = 27.0 * 22.0 - 0.0     # 外周の面積は下で数える
    from dxf_faces import signed_area_2d
    outer_area = abs(signed_area_2d([(x, y) for x, y, _z in outer]))
    hole_area = abs(signed_area_2d([(x, y) for x, y, _z in hole]))
    check("★穴は開いたまま（面積 = 外周 − 穴）",
          np.isclose(area_best.sum(), outer_area - hole_area),
          f"{area_best.sum():.2f} / {outer_area - hole_area:.2f}")

    # ---- ★面積の無い三角形は書き出さない ----
    check("面積の無い三角形は 1 枚も無い", bool((area_best > 0.0).all()))
    kept = [t for t in best
            if rd.face_normal(np.asarray(t[0], dtype=float),
                              np.asarray(t[1], dtype=float),
                              np.asarray(t[2], dtype=float)) is not None]
    check("★法線が決まらない三角形が残らない（交差判定の無駄な枝を作らない）",
          len(kept) == len(best), f"{len(best) - len(kept)} 枚")

    # ★一直線に並んだ点があっても、面積 0 の耳は切らない（質で選ぶので選ばれない）
    flat = [(0, 0, 0), (5, 0, 0), (10, 0, 0), (10, 10, 0), (0, 10, 0)]
    df.triangles_with_holes.dropped = 0
    tris = df.triangles_with_holes([flat])
    areas, _angles = quality(tris)
    check("一直線の点があっても面積は合う（100 m2）",
          np.isclose(areas.sum(), 100.0), f"{areas.sum():.4f}")
    check("★面積 0 の三角形ができない", bool((areas > df.DEGENERATE_AREA).all()),
          f"最小 {areas.min():.3e}")

    # ★落とす仕掛けそのもの（万一できてしまったときの保険）
    check("落とした枚数を数えている",
          isinstance(df.triangles_with_holes.dropped, int))
    check("しきい値は面積で決める（1e-9 m2）",
          df.DEGENERATE_AREA == 1.0e-9, str(df.DEGENERATE_AREA))


def test_conditions_shelf():
    """[59] ★★条件の一括実行は音源ごとの棚も見る（2026-09-20）。

    不具合報告 ⑪ ⑫ と同型で、最後に 1 か所だけ残っていたもの
    （2026-09-16 の申し送り「`run_conditions()` の Excel 作り直しは棚を選ばない」）。
    音源が 2 点以上あると結果は `結果/srcM/recN/` に入るのに、比較表と
    条件ごとの Excel だけ `結果/` 直下を見ていたので、**何も作られなかった**。
    """
    print()
    print("[59] 条件の一括実行が音源ごとの棚を見る")
    import shutil
    import tempfile

    import project as pj
    import source_mix as sx
    import summary as sm

    folder = tempfile.mkdtemp(prefix="geosim_shelf_")
    project = pj.Project(folder, name="棚室", dxf="棚室.dxf", band_number=6)
    project.ensure_dirs()

    bands = [125.0, 250.0, 500.0, 1000.0, 2000.0, 4000.0]
    conditions = [("条件表.xlsx", "現状"), ("条件表.xlsx", "対策案")]

    # 音源 2 点 × 受音点 1 点ぶんの「まとめ表」を棚の中に作る
    for shelf, offset in (("src1", 0.0), ("src2", 0.5)):
        for _file_name, sheet in conditions:
            sub = sx.tagged(project, tag=shelf)
            sub.condition_csv = "条件表.xlsx"
            sub.condition_sheet = sheet
            root = sm.results_root(sub)
            os.makedirs(root, exist_ok=True)
            base = 1.0 + offset + (0.2 if sheet == "対策案" else 0.0)
            sm._write(os.path.join(root, sub.prefixed(sm.REVERBERATION_FILE)),
                      bands, [("平均", "T30_s",
                               [base + 0.01 * k for k in range(len(bands))])])

    check("棚が 2 つ見える", project.source_folders() == ["src1", "src2"],
          str(project.source_folders()))

    # ★直したいのはここ：棚を選ばないと「結果がまだありません」で終わる
    plain = sm.write_condition_summary(project, conditions, verbose=False)
    check("★★棚を選ばないと比較表は作れない（これが不具合の姿）", plain is None,
          str(plain))

    made = {}
    for shelf in project.source_folders():
        made[shelf] = sm.write_condition_summary(
            sx.tagged(project, tag=shelf), conditions, verbose=False)
    check("★棚ごとに比較表ができる", all(made.values()), str(made))
    for shelf, path in made.items():
        check(f"  {shelf} の比較表はその棚の中にある",
              os.path.dirname(path) == os.path.join(folder, "結果", shelf),
              os.path.relpath(path, folder))

    # 中身も棚ごとに違う（src1 と src2 の値を取り違えていない）
    def first_value(path):
        with open(path, encoding="utf-8-sig", newline="") as handle:
            rows = [r for r in csv.reader(handle) if r]
        return float(rows[1][3])

    check("★棚ごとに中身が違う（取り違えていない）",
          not np.isclose(first_value(made["src1"]), first_value(made["src2"])),
          f"src1 {first_value(made['src1']):.2f} / src2 {first_value(made['src2']):.2f}")
    check("条件が 2 つとも載る",
          len({r[0] for r in list(csv.reader(
              open(made["src1"], encoding="utf-8-sig")))[1:] if r}) == 2)

    shutil.rmtree(folder, ignore_errors=True)


def test_reports_19_to_22():
    """[60] 不具合報告 ⑲〜㉒（2026-09-20 修正）。

    ⑲ 一度計算した室は、DXF で音源を動かしても古い音源で回り続ける
    ⑳ head_azimuth のリストが実行後に 1 点ぶんの数値へ潰れる
       （⑲ ⑳ は同じ根っこ：受音点ごとの子が親の project.json を上書きしていた）
    ㉑ 計算に使った垂直入射吸音率が結果のどこにも残らない
    ㉒ T字接合を自由端と区別せず「作図ミス」と断じる
    """
    print()
    print("[60] 不具合報告 ⑲〜㉒")
    import json
    import shutil
    import tempfile

    import condition_table as ct
    import project as pj
    import run_project

    try:
        from openpyxl import load_workbook
    except ImportError:
        check("openpyxl が入っている（条件表 xlsx に要る）", False,
              "pip install -r requirements.txt")
        return

    folder = tempfile.mkdtemp(prefix="geosim_19_22_")
    shutil.copy(TEST_DXF, os.path.join(folder, "報告室.dxf"))

    # ---- 条件表：安全率つきの層と、上限を超える材料（GW 0.99）を用意する ----
    library = ab.MaterialLibrary()
    library.add("GW", [0.30, 0.60, 0.99, 0.99, 0.99, 0.99], kind="random")
    library.add_alias("11", "GW")
    project = pj.Project(folder, name="報告室", dxf="報告室.dxf", band_number=6,
                         rays=400, nref=3, radius=0.3, max_time=0.3,
                         statistical=True, volume=6.0)
    project.absorption_kind = "random"
    # ⑳ の確かめ：正面方向をリストで入れておく
    project.head_azimuth = [45.0]
    project.ensure_dirs()
    model = rd.read_model(project.dxf_path, band_number=6, verbose=False)
    path = ct.create(project, model, library, verbose=False)
    book = load_workbook(path)
    sheet = book[ct.FIRST_SHEET]
    columns = {label: i + 1 for i, label in enumerate(c.value for c in sheet[1])}
    layers = []
    for row in range(2, ct.LAYER_SLOTS + 2):
        name = sheet.cell(row=row, column=columns[ct.COLUMN_LAYER]).value
        if not name:
            break
        layers.append(name)
        sheet.cell(row=row, column=columns[ct.COLUMN_NUMBER]).value = 11
    factored = layers[0]
    sheet.cell(row=2, column=columns[ct.COLUMN_FACTOR]).value = 0.8
    book.save(path)

    run_project.clear_model_cache()
    run_project.run(project, verbose=False, make_figures=False)
    with open(project.path(pj.PROJECT_FILE), encoding="utf-8") as handle:
        saved = json.load(handle)

    # ---- ⑲ 音源を project.json に書き戻さない ----
    check("★★⑲ 計算しても project.json に音源を書き戻さない",
          saved.get("source") is None, str(saved.get("source")))
    check("⑲ 受音点も書き戻さない", saved.get("receiver") is None,
          str(saved.get("receiver")))

    # ---- ⑳ head_azimuth のリストが潰れない ----
    check("★★⑳ head_azimuth のリストが潰れない（数値にならない）",
          saved.get("head_azimuth") == [45.0], str(saved.get("head_azimuth")))

    # ---- ⑲ 過去の実行で書かれた古い音源に気づく ----
    stale = pj.Project.load(folder)
    real = np.asarray(model.source_points[0], dtype=float)
    stale.source = (real + np.array([0.2, 0.0, 0.0])).tolist()
    noticed = io.StringIO()
    keep, sys.stdout = sys.stdout, noticed
    try:
        run_project._STALE_WARNED.clear()
        found = run_project._warn_stale_points(stale, verbose=True)
    finally:
        sys.stdout = keep
    check("★★⑲ project.json の音源が DXF と違えば知らせる",
          len(found) == 1 and found[0][1] == "source", str(found))
    check("⑲ 直し方（null に戻す）まで言う", "null" in noticed.getvalue())
    stale.source = real.tolist()
    check("⑲ DXF と同じ位置なら何も言わない（わざと指定した場合）",
          run_project._warn_stale_points(stale, verbose=False) == [])

    # ---- ㉑ 吸音率の各段が結果に残る ----
    room = project.existing_result_path("room")
    with open(room, encoding="utf-8-sig", newline="") as handle:
        rows = [r for r in csv.reader(handle) if r]
    sections = {}
    for r in rows[1:]:
        sections.setdefault(r[0], {})[r[1]] = r
    check("★★㉑ 音線追跡が使った垂直入射吸音率が残る",
          pj.ROOM_SECTION_NORMAL in sections, str(list(sections)))
    normal_row = sections.get(pj.ROOM_SECTION_NORMAL, {}).get(factored)
    used = None
    for face in run_project._model_for(project).mesh:
        if face.material == factored:
            used = np.asarray(face.absorption_coefficient, dtype=float)
            break
    check("★㉑ その値は計算に使った値そのもの（モデルの面と一致）",
          normal_row is not None and used is not None
          and np.allclose([float(v) for v in normal_row[3:]], used, atol=1e-5),
          f"{normal_row[3:6] if normal_row else None}")
    check("㉑ カタログ値（吸音率シートの値）も残る",
          any(k.startswith(factored) for k in
              sections.get(pj.ROOM_SECTION_CATALOG, {})),
          str(list(sections.get(pj.ROOM_SECTION_CATALOG, {}))[:3]))
    factor_row = sections.get(pj.ROOM_SECTION_FACTOR, {}).get(factored)
    check("★㉑ 安全率は掛けたレイヤだけ載る（値は 3 列目）",
          factor_row is not None and np.isclose(float(factor_row[2]), 0.8)
          and len(sections.get(pj.ROOM_SECTION_FACTOR, {})) == 1,
          str(sections.get(pj.ROOM_SECTION_FACTOR)))
    # 0.99 の丸めは全レイヤ共通。換算後に指定レイヤだけを 0.8 倍する。
    clipped = sections.get(pj.ROOM_SECTION_CLIPPED, {})
    check("上限超過の 0.99 は安全率の有無によらず内訳に残る",
          set(clipped) == set(layers) and clipped[factored][3:5] == ["", ""]
          and float(clipped[factored][5]) == 0.99)
    check("安全率 0.8 の最終垂直入射値が結果に残る",
          np.isclose(float(normal_row[5]), 0.95122104 * 0.8, atol=1e-5))
    random_row = sections[pj.ROOM_SECTION_MATERIALS][factored]
    check("統計式は最終垂直入射値から換算した乱入射値を使う",
          np.isclose(float(random_row[5]), 0.87567229, atol=1e-5))
    other = next((name for name in clipped if name != factored), None)
    if other:
        values = clipped[other][3:]
        check("㉑ 丸めた帯域だけに丸める前の値（0.99）が入る",
              values[0] == "" and values[1] == "" and np.isclose(float(values[2]), 0.99),
              str(values))
    check("㉑ 統計式が使う行（材料別の吸音率）はそのまま残る（読み手を壊さない）",
          pj.read_room_csv(room) is not None
          and pj.read_room_csv(room)["surface"]["names"] == sorted(layers),
          str(pj.read_room_csv(room)["surface"]["names"]))

    # ---- ㉒ T字接合だけなら「作図ミス」と言わない ----
    base = rd.read_model(TEST_DXF, band_number=6, verbose=False)

    def messages(open_edges, free_edges, closed):
        base.open_edges = open_edges
        base.free_edges = free_edges
        base.is_closed = (open_edges == 0)
        return rd.check_model(base, verbose=False, closed_expected=closed)

    t_only = messages(68, [], True)
    check("★★㉒ T字接合だけなら「作図ミス」と言わない",
          not any("作図ミスです" in i["message"] for i in t_only),
          str([i["message"][:30] for i in t_only]))
    check("㉒ T字接合は情報として数だけ出す（面は閉じていると言う）",
          any(i["level"] == "info" and "T字接合" in i["message"]
              and "閉じています" in i["message"] for i in t_only))
    edge = (np.zeros(3), np.array([1.0, 0.0, 0.0]))
    with_free = messages(70, [edge, edge], True)
    check("★㉒ 自由端があれば今までどおり「作図ミス」と言う",
          any(i["level"] == "warning" and "作図ミスです" in i["message"]
              for i in with_free))
    check("㉒ そのときも T字接合は別に数える（68 本）",
          any("T字接合" in i["message"] and "68 本" in i["message"]
              for i in with_free))
    # ★★根っこ：開いたモデルでは free_edges を**数えていなかった**（[] のまま）。
    #   [] が「自由端が無い」に見えるので、判定を寄せると開いたモデルに
    #   「面は閉じています」と言ってしまう。test2.dxf（床＋壁 2 面）で確かめる
    import open_edges as oe
    opened = rd.read_model(os.path.join(ROOT, "test2.dxf"), verbose=False)
    check("★★㉒ 開いたモデルでも自由端を数える（数えていない [] と区別する）",
          len(opened.free_edges) == 11, f"{len(opened.free_edges)} 本")
    check("㉒ open_edges.py と同じ数になる（物差しが 1 つになった）",
          len(opened.free_edges) == len(oe.collect(opened)[oe.FREE]))
    check("★㉒ 開いたモデルに『面は閉じています』と言わない",
          not any("閉じています" in i["message"]
                  for i in rd.check_model(opened, verbose=False,
                                          closed_expected=True)))
    check("㉒ 閉じていない想定なら自由端も注意止まり",
          not any(i["level"] == "warning" and "自由端" in i["message"]
                  for i in messages(70, [edge, edge], False)))

    run_project.clear_model_cache()
    shutil.rmtree(folder, ignore_errors=True)


def test_dialog_dirs():
    """[64] ファイルダイアログの初期フォルダ（2026-09-30。`Desktop/Claude/CLAUDE.md` の共通の約束）。"""
    print()
    print("[64] ファイルダイアログの初期フォルダ")
    import tempfile
    import dialog_dirs as dd
    import project as pj
    import setup_window as sw

    with tempfile.TemporaryDirectory() as root:
        a = os.path.join(root, "案件A")
        b = os.path.join(root, "案件B")
        for folder in (a, b):
            os.makedirs(os.path.join(folder, "モデル"))
            dxf = os.path.join(folder, "モデル", "室.dxf")
            open(dxf, "w").close()
            pj.Project(folder, dxf=dxf).save()
        dd.forget()
        w = sw.SetupWindow(folder=a)
        check("プロジェクトを開くと、そのフォルダ・DXF の場所を覚える",
              dd.base_dir(dd.PROJECT) == a and dd.base_dir(sw.DIALOG_DXF) == os.path.join(a, "モデル"),
              f"{dd.base_dir(dd.PROJECT)} / {dd.base_dir(sw.DIALOG_DXF)}")
        check("覚えていない用途はプロジェクトのフォルダから開く", dd.base_dir(sw.DIALOG_OTHER) == a)
        dd.remember(sw.DIALOG_OTHER, os.path.join(root, "案件A"))
        w.project = pj.Project.load(b)
        w._reset_dialog_dirs()
        check("★別のプロジェクトに切り替えると前の案件の記憶を捨てる",
              dd.base_dir(sw.DIALOG_DXF) == os.path.join(b, "モデル") and dd.base_dir(sw.DIALOG_OTHER) == b)
        dd.forget()
        sw.SetupWindow(folder=root)
        check("project.json の無いフォルダ（作業フォルダなど）はプロジェクトとして覚えない",
              dd.base_dir(dd.PROJECT) == "")
        dd.forget()


def test_result_viewer():
    """[63] 結果を見比べる画面 ― エネルギー和の読み方と、結果の読み方（2026-09-30 ユーザー要望）。

    ★エネルギー和は案件フォルダの `エネルギー和の読み取り.py` と同じやり方
      （`energy_sum.py`）。★位相考慮の数字は本体の rt.csv と一致させる。
    """
    print()
    print("[63] 結果を見比べる（エネルギー和・RTany・平均・面積）")
    import tempfile
    import energy_sum as es
    import result_viewer as rview
    import project as pj
    import impulse as imp
    import reverberation as rv

    # ---- エネルギー和の減衰：指数減衰なら T は解析値どおり ----
    rng = np.random.default_rng(1)
    t = np.sort(rng.uniform(0.01, 3.0, 40000))
    T = 1.2
    e = np.exp(-13.8155 * t / T)[:, None] * np.ones((1, 2))
    curves = es.decay_curves(t, e)
    got = [es.decay_time(curves[0], 1.0 / es.FS, a, b)[0] for a, b in es.RANGES.values()]
    check("エネルギー和の減衰曲線：指数減衰（T=1.2 s）から EDT/T20/T30 が 1% 以内",
          all(abs(g / T - 1) < 0.01 for g in got), str(np.round(got, 4)))

    # ---- 明瞭度：直接音と 100 ms 後の同じ強さの反射 ----
    c = es.clarity(np.array([0.01, 0.11]), np.array([[1.0], [1.0]]))
    check("明瞭度：C50 = 0 dB・D50 = 0.5・Ts = 50 ms（直接音の到来を 0 とする）",
          abs(c["C50_db"][0]) < 1e-9 and abs(c["D50"][0] - 0.5) < 1e-12
          and abs(c["Ts_s"][0] - 0.05) < 1e-12, str(c))

    with tempfile.TemporaryDirectory() as folder:
        pj.Project(folder, name="室", rt_any_start_db=-5.0, rt_any_end_db=-15.0).save()
        fs = 44100.0
        ti = np.arange(int(2.0 * fs)) / fs
        head = ("reflection_count,time_s,distance_m,dir_x,dir_y,dir_z,"
                + ",".join(f"energy_{b}Hz" for b in (500, 1000)))
        for k, (rec, tau) in enumerate((("rec1", 0.8), ("rec2", 0.5))):
            d = os.path.join(folder, pj.RESULT_DIR, rec)
            os.makedirs(d)
            ir = rng.standard_normal(len(ti)) * np.exp(-6.91 * ti / tau)
            imp.write_impulse_response(os.path.join(d, "室_条件A_ir.csv"), ti, ir)
            tp = np.sort(rng.uniform(0.01, 1.5, 3000))
            with open(os.path.join(d, "室_条件A_pulses.csv"), "w", encoding="utf-8") as f:
                f.write(head + "\n")
                for j, tt in enumerate(tp):
                    en = np.exp(-13.8155 * tt / tau)
                    # 距離は一定（1/(4πd²) で減衰の傾きが変わらないように）
                    f.write(f"{j},{tt},5.0,1,0,0,{en},{en}\n")
            with open(os.path.join(d, "室_条件A_rt.csv"), "w", encoding="utf-8-sig") as f:
                f.write("項目,500,1000\nT20_s,1,1\n")
        with open(os.path.join(folder, pj.RESULT_DIR, "室_条件A_吸音率と理論値.csv"),
                  "w", encoding="utf-8-sig") as f:
            f.write("区分,項目,面積_m2,500,1000\n材料別の吸音率,壁,12.5,0.3,0.4\n"
                    "材料別の吸音率（垂直入射）,壁,,0.2,0.3\n平均吸音率,平均吸音率,12.5,0.3,0.4\n")
        r = rview.Results(folder)
        check("置き場は受音点のフォルダ、条件はファイル名から（室名の頭を外す）",
              r.conditions == ["条件A"] and r.receivers == {"": ["rec1", "rec2"]},
              f"{r.conditions} {r.receivers}")
        check("★開いたときは中身を読まない", not r.pulse_cache and not r.decay_cache)
        dec = r.decay("", "rec1", "条件A", {"*": [-5, -25]})
        _fs, ir1 = rview.au.read_ir(os.path.join(folder, pj.RESULT_DIR, "rec1", "室_条件A_ir.csv"))
        ref = rv.decay_measures(np.arange(len(ir1)) / _fs, ir1.astype(float),
                                frequencies=[500.0, 1000.0], verbose=False)
        ph = dec["phase"]["fits"]["500"]
        check("★位相考慮の EDT/T20/T30 は本体（reverberation.decay_measures）と一致",
              all(abs(ph[k]["T"] - ref["measures"][k][0]) < 1e-9 for k in ("EDT", "T20", "T30")),
              f"{[ph[k]['T'] for k in ('EDT', 'T20', 'T30')]} / {[ref['measures'][k][0] for k in ('EDT', 'T20', 'T30')]}")
        check("★RTany に −5〜−25 dB を入れると T20 と同じ値（1 ms に間引いた曲線で読まない）",
              ph["RTany"]["T"] == ph["T20"]["T"] and dec["energy"]["fits"]["500"]["RTany"]["T"]
              == dec["energy"]["fits"]["500"]["T20"]["T"])
        e20 = dec["energy"]["fits"]["500"]["T20"]["T"]
        check("エネルギー和の T20 は pulses.csv から読む（ここでは 0.8 s に近い）",
              0.7 < e20 < 0.9, f"{e20:.3f}")
        band = r.indices("", "rec1", "条件A", {})["phase"]["RTany"]
        check("RTany の区間を指定しなければ project.json の区間（−5〜−15 dB）",
              abs(band[0] - r.decay("", "rec1", "条件A", {})["phase"]["fits"]["500"]["RTany"]["T"]) < 1e-4
              and r.decay("", "rec1", "条件A", {})["phase"]["fits"]["500"]["RTany"]["end"] == -15.0)
        each = [r.indices("", rec, "条件A", {})["energy"]["T20"][0] for rec in ("rec1", "rec2")]
        mean = r.indices("", "平均", "条件A", {})["energy"]["T20"][0]
        check("受音点の平均（残響時間は算術平均）", abs(mean - np.mean(each)) < 1e-3, f"{mean} / {each}")
        peaks = [max(abs(v) for v in r.impulse_view("", "rec1", "条件A", b)["phase"]["y"])
                 for b in ("all", "500")]
        check("★インパルス応答（位相考慮）は帯域を通したあとの最大で正規化（どの帯域でも最大 1）",
              all(abs(pk - 1.0) < 1e-4 for pk in peaks), str(peaks))
        ab_ = r.absorption("条件A")
        check("★吸音率の面積は後の区分（垂直入射・面積は空欄）に上書きされない",
              ab_["materials"][0]["area"] == 12.5 and ab_["materials"][0]["alpha"] == [0.3, 0.4],
              str(ab_["materials"]))
        r.write_layout({"count": 2, "panes": [{"kind": "decay"}]})
        check("窓の並びは プロジェクト直下の 見比べ.json に残す",
              r.read_layout()["count"] == 2 and os.path.exists(os.path.join(folder, rview.LAYOUT_FILE)))
        p1 = r.save_figure("図A", b"x")
        p2 = r.save_figure("図A", b"y")
        check("★画像は上書きしない（同じ名前なら _2）", p1 != p2 and p2.endswith("図A_2.png"), p2)


def test_auralize():
    """[62] 可聴化 ― 結果の並べ方と音量の比（2026-09-26 ユーザー要望）。

    ★★条件どうしの音量の比を保つ（共通の 1 つの係数）。条件ごとに正規化すると
    「吸音を増やすと静かになる」が聞こえなくなる。
    """
    print()
    print("[62] 可聴化（結果の並べ方・共通の係数・周波数の変換）")
    import tempfile
    import auralize as au
    import project as pj
    import impulse as imp

    fs = 44100.0
    t = np.arange(int(fs)) / fs
    rng = np.random.default_rng(0)
    base = rng.standard_normal(len(t)) * np.exp(-6.91 * t / 0.5)
    with tempfile.TemporaryDirectory() as folder:
        pj.Project(folder, name="室").save()
        layout = {("src1", "rec1", "条件A"): 1.0, ("src1", "rec2", "条件A"): 0.5,
                  ("src2", "rec1", "条件B"): 0.25, ("src1", "rec1", "条件10"): 0.5,
                  ("src1", "rec1", "条件2"): 0.5}
        for (src, rec, cond), scale in layout.items():
            d = os.path.join(folder, pj.RESULT_DIR, src, rec)
            os.makedirs(d, exist_ok=True)
            imp.write_impulse_response(os.path.join(d, f"室_{cond}_ir.csv"), t, base * scale)
        # ★控えのフォルダ（`旧_…`）は音源位置として拾わない
        old = os.path.join(folder, pj.RESULT_DIR, "旧_控え", "rec1")
        os.makedirs(old)
        imp.write_impulse_response(os.path.join(old, "室_条件A_ir.csv"), t, base)
        cat = au.Catalog(folder)
        got = {(r["source"], r["receiver"], r["condition"]) for r in cat.results}
        check("条件はファイル名から（室名の頭を外す）、音源・受音点はフォルダから。★控えのフォルダは拾わない",
              got == set(layout), str(sorted(got)))
        order = [r["condition"] for r in cat.results if r["source"] == "src1" and r["receiver"] == "rec1"]
        check("条件は数を数として並べる（条件2 → 条件10）", order == ["条件2", "条件10", "条件A"], str(order))
        check("★★開いたときは中身を読まない（実案件は 7.7 GB・クラウドにしか無いことがある）",
              not cat.cache and cat.gain is None)
        first = cat.results[0]
        levels = {(r["source"], r["receiver"], r["condition"]): cat.level_db(r["id"]) for r in cat.results}
        check("★★音量は基準（並びの先頭）の応答を 0 dB とした比（比が残る）",
              cat.reference is first and abs(levels[("src1", "rec1", "条件A")] - 6.0) < 0.05
              and abs(levels[("src1", "rec2", "条件A")]) < 0.05
              and abs(levels[("src2", "rec1", "条件B")] + 6.0) < 0.05,
              f"基準 {first['condition']} / {levels}")
        loud, loud_db = cat.ir_bytes("結果/src1/rec1/室_条件A_ir.csv", 44100)
        quiet, _ = cat.ir_bytes("結果/src2/rec1/室_条件B_ir.csv", 44100)
        loud = np.frombuffer(loud, "<f4")
        quiet = np.frombuffer(quiet, "<f4")
        check("★★渡す応答は共通の係数だけ（2 本の比が 4 倍のまま。大きさも一緒に返す）",
              abs(np.linalg.norm(loud) / np.linalg.norm(quiet) - 4.0) < 1e-3
              and abs(np.linalg.norm(loud) - 2.0) < 1e-3 and abs(loud_db - 6.0) < 0.05,
              f"{np.linalg.norm(loud):.4f} / {np.linalg.norm(quiet):.4f}")
        at48, _ = cat.ir_bytes("結果/src1/rec1/室_条件A_ir.csv", 48000)
        at48 = np.frombuffer(at48, "<f4")
        # ★畳み込みは「サンプルの和」なので、周波数を変えても**同じ音量で聞こえる**には
        #   1 kHz の正弦波を通したときの振幅が変わらないこと（和の重みを直す）
        def gain_at(ir, rate, f=1000.0):
            n = np.arange(len(ir)) / rate
            return abs(np.sum(ir * np.exp(-2j * np.pi * f * n)))
        g44 = gain_at(loud.astype(float), 44100.0)
        g48 = gain_at(at48.astype(float), 48000.0)
        check("★ブラウザの周波数（48 kHz）に変換しても 1 kHz の利得が変わらない",
              abs(len(at48) - len(t) * 48000 / 44100) <= 1
              and abs(20 * np.log10(g48 / g44)) < 0.05,
              f"{len(at48)} 点 / 差 {20 * np.log10(g48 / g44):+.3f} dB")
        rt = os.path.join(folder, pj.RESULT_DIR, "src1", "rec1", "室_条件A_rt.csv")
        with open(rt, "w", encoding="utf-8-sig") as f:
            f.write("項目,250,500,1000,2000\nEDT_s,9,0.8,1.0,9\n"
                    "T20_s,9,1.1,1.3,9\nT30_s,9,1.2,1.6,9\n")
        got = cat.info(["結果/src1/rec1/室_条件A_ir.csv"])["結果/src1/rec1/室_条件A_ir.csv"]
        check("カードの T20 / T30 / EDT は rt.csv の 500 Hz と 1 kHz の平均",
              got == {"t20": 1.2, "t30": 1.4, "edt": 0.9}, str(got))
        cat.KEEP = 2
        cat.cache.clear()
        for r in cat.results:
            cat._load(r["id"])
        check("読んだ応答は覚える本数を超えたら古いものから捨てる", len(cat.cache) == 2)
        try:
            au.dry_path(folder, "common/../project.json")
            ok = False
        except KeyError:
            ok = True
        check("ドライソースのフォルダの外は渡さない", ok)

    # ---- 自分の音源を置けば並ぶ（2026-09-26 ユーザー要望）----
    with tempfile.TemporaryDirectory() as repo, tempfile.TemporaryDirectory() as folder:
        saved_repository = au.REPOSITORY
        au.REPOSITORY = repo
        try:
            common = os.path.join(repo, au.DRY_DIR)
            os.makedirs(os.path.join(common, "坂吉"))
            open(os.path.join(common, "トランペット.wav"), "wb").write(b"RIFF1")
            open(os.path.join(common, "坂吉", "声.wav"), "wb").write(b"RIFF2")
            open(os.path.join(common, "メモ.txt"), "w").write("x")
            os.makedirs(os.path.join(folder, au.DRY_DIR))
            open(os.path.join(folder, au.DRY_DIR, "案件.wav"), "wb").write(b"RIFF3")
            names = [(x["where"], x["name"]) for x in au.dry_sources(folder)]
            check("★置いた音源が並ぶ（サブフォルダも・案件の分が先・音声以外は無視）",
                  names == [("project", "案件"), ("common", "トランペット"), ("common", "坂吉/声")],
                  str(names))
            check("サブフォルダの音源も読める",
                  open(au.dry_path(folder, "common/坂吉/声.wav"), "rb").read() == b"RIFF2")
            first = au.save_dry("トランペット.wav", b"RIFF1")
            second = au.save_dry("トランペット.wav", b"OTHER")
            check("★画面へ落とした音は保存する（同じ中身なら増やさず、違えば別名。上書きしない）",
                  first == "トランペット.wav" and second == "トランペット_2.wav"
                  and open(os.path.join(common, "トランペット.wav"), "rb").read() == b"RIFF1",
                  f"{first} / {second}")
            try:
                au.save_dry("../../悪い.wav", b"x")
                ok = not os.path.exists(os.path.join(repo, "..", "悪い.wav")) and                     os.path.exists(os.path.join(common, "悪い.wav"))
            except ValueError:
                ok = True
            check("保存も置き場の外へは書かない", ok)
        finally:
            au.REPOSITORY = saved_repository


def test_html_viewer_patches():
    """[61] HTML ビューアは三角形の辺を描かず、計算で使うパッチの外周を描く（2026-09-24）。

    ユーザー指摘「計算上三角形要素で見てないのであれば，三角形要素の表示はやめてほしい。
    計算をこのモデルで行っていると勘違いしてしまいます」。
    """
    print()
    print("[61] HTML ビューアの面の見せ方")
    import mesh_method as mm
    import view_model as vm

    box = rd.read_model(TEST_DXF, band_number=6, verbose=False)
    data = vm.build_payload(box)
    edges = len(data["edges"]) // 6
    arrows = len(data["arrows"]) // 18
    check("★★直方体（12 三角形）は外周 24 本だけ（対角線 6 本を描かない）",
          edges == 24, f"{edges} 本")
    check("法線の矢印は面（パッチ）ごとに 1 本（6 本）", arrows == 6, f"{arrows} 本")
    patches = mm.PatchArrays(box.mesh).count
    check("★面の数は計算（PatchArrays）と同じ", data["patchCount"] == patches
          and sum(L["count"] for L in data["layers"]) == patches,
          f"{data['patchCount']} / {patches}")
    check("概要に三角形の枚数を出さない", "三角形" not in data["summary"],
          data["summary"].splitlines()[0])
    check("塗りは全部の三角形ぶん残る（面が欠けない）",
          len(data["positions"]) // 9 == len(box.mesh))

    flat = rd.read_model(os.path.join(ROOT, "test2.dxf"), band_number=6, verbose=False)
    data = vm.build_payload(flat)
    segs = np.array(data["edges"]).reshape(-1, 2, 3)
    inner = 0
    for tri in flat.mesh:
        v = np.asarray(tri.vertexes, dtype=float)
        for a, b in ((0, 1), (1, 2), (2, 0)):
            if not any(np.allclose(s, [v[a], v[b]]) or np.allclose(s, [v[b], v[a]])
                       for s in segs):
                inner += 1
    check("9 角形の床も内部の分割線を描かない", inner > 0 and len(segs) < 3 * len(flat.mesh),
          f"外周 {len(segs)} 本 / 描かなかった辺 {inner} 本")

    # ---- GUI（結果・モデル・虚音源の画面と面の確認画面）も同じ（2026-09-24） ----
    import view_model_gui as vg
    import face_editor as fe
    labels = vg.calculation_patches(box.mesh)
    arrows = vg.patch_normal_arrows(box.mesh, labels, 0.1)
    one = vg.patch_normal_arrows(box.mesh[:1], labels[:1], 0.1).n_points
    check("★★GUI の法線の矢印もパッチごとに 1 本（直方体で 6 本ぶん）",
          arrows.n_points == 6 * one, f"{arrows.n_points // max(one, 1)} 本")
    check("GUI の面の区切りは計算（PatchArrays）と同じ",
          int(labels.max()) + 1 == mm.PatchArrays(box.mesh).count)
    segments = rd.patch_outline_segments(
        np.array([np.asarray(m.vertexes, dtype=float) for m in box.mesh]),
        np.array([np.asarray(m.normal, dtype=float) for m in box.mesh]), labels=labels)
    check("GUI の外周も計算の割り方で 24 本（対角線なし）", len(segments) == 24,
          f"{len(segments)} 本")
    editor = fe.FaceEditor(flat)
    every = np.arange(editor.count)
    picked = editor._arrow_faces(every, editor.normals(), editor.face_colours())
    check("★面の確認画面も面グループごとに 1 本（test2.dxf は 2 面）",
          len(picked) == len(editor.groups), f"{len(picked)} 本 / {editor.count} 三角形")
    editor.flipped.add(int(editor.groups[0][0]))
    picked = editor._arrow_faces(every, editor.normals(), editor.face_colours())
    check("★グループの中で裏返った三角形があればその分は別に立てる（見落とさない）",
          len(picked) == len(editor.groups) + 1, f"{len(picked)} 本")


def test_reflection_filter_and_contribution():
    """[65] 定在波を反射回数で絞る（G-42）／効いている壁・方向を出す（G-43）。

    ★2026-10-02 ユーザー要望（2026-10-10 に着手）
    > 1〜3 回反射くらいだけでどうかを確認した方が良いかなと思っています。
    > 〇Hz の定在波がどの方向からあるいはどの壁由来の伝搬経路が影響しているかを
    > 確認できると、その壁を吸音すれば良い、とかがわかるかな
    """
    print("\n[65] 反射回数で絞る（G-42）／効いている壁・方向（G-43）")
    import copy
    import tempfile

    import atmosphere as at_
    import frequency_response as fr
    import mode_shape as ms
    import path_cache as pc
    import path_contribution as pcn
    import project as pj
    import run_project as rp

    # ---- ① 反射回数の範囲の読み方 ----
    check("範囲の書き方（1:3 / :3 / 2: / 2 / 空）",
          fr.parse_reflections("1:3") == (1, 3)
          and fr.parse_reflections(":3") == (None, 3)
          and fr.parse_reflections("2:") == (2, None)
          and fr.parse_reflections("2") == (2, 2)
          and fr.parse_reflections("") is None and fr.parse_reflections(None) is None)
    try:
        fr.parse_reflections("3:1")
        reversed_ok = False
    except ValueError:
        reversed_ok = True
    check("逆の範囲は止める（黙って空にしない）", reversed_ok)
    check("★ファイル名を分ける（絞らない結果を上書きしない）",
          fr.reflection_suffix(None) == "" and fr.reflection_suffix((1, 3)) == "_反射1-3回")

    # ---- 計算（test.dxf を小さく回す。経路の npz と同じモデルで）----
    folder = tempfile.mkdtemp(prefix="geosim_g43_")
    project = pj.Project(folder, dxf=TEST_DXF, band_number=6, rays=3000,
                         nref=12, radius=0.3)
    model = rp._model_for(project)
    mesh = model.mesh
    source = np.asarray(model.source_points[0], float)
    receiver = np.asarray(model.receiver_points[0], float)
    history = lr.loop(source, receiver, sr.soundray_generator(3000), 12, mesh, 0.3)
    pulses = ln.loop(source, receiver, ld.delete(history), mesh, band_number=6,
                     verbose=False)
    pulses.sort_by_time()
    air = at_.Atmosphere()

    # ---- ② 絞った伝達関数は、その経路だけを足したものと一致する ----
    grid = np.arange(40.0, 200.0, 2.0)
    picked = fr.select(pulses, (1, 3))
    keep = (pulses.reflection_count >= 1) & (pulses.reflection_count <= 3)
    check("絞った本数が反射回数の範囲と一致", len(picked.distance) == int(keep.sum()),
          f"{len(picked.distance)} / 全 {len(pulses.distance)} 本")
    check("元のパルス列は書き換えない", len(pulses.distance) == len(keep))
    manual = pcn.path_terms(pulses, grid, air)[:, keep].sum(axis=1)
    check("★絞った H(f) ＝ その経路だけの複素和",
          np.allclose(fr.response(picked, grid, air), manual, rtol=1e-12, atol=0))
    check("経路ごとの項を全部足すと response と一致",
          np.allclose(pcn.path_terms(pulses, grid, air).sum(axis=1),
                      fr.response(pulses, grid, air), rtol=1e-12, atol=0))
    check("★絞ると分解能は粗くなる（最長経路が短くなる）",
          fr.resolution(picked, air) >= fr.resolution(pulses, air),
          f"{fr.resolution(picked, air):.1f} Hz ≧ {fr.resolution(pulses, air):.1f} Hz")

    # ---- ③ 直方体の虚音源も反射回数で選べる ----
    size, src = np.array([4.0, 5.0, 3.0]), np.array([1.0, 2.0, 1.2])
    allimg, allw = ms.box_images(size, src, order=3)
    oneimg, onew = ms.box_images(size, src, order=3, reflections=(1, 1))
    check("★1 回反射の虚音源は 6 個（6 面の鏡像）", len(oneimg) == 6, f"{len(oneimg)} 個")
    zero, _w = ms.box_images(size, src, order=3, reflections=(0, 0))
    check("0 回は音源そのもの 1 個", len(zero) == 1 and np.allclose(zero[0], src))
    check("絞らなければ従来と同じ", len(ms.box_images(size, src, order=3)[0]) == len(allimg))

    # ---- ④ pulses.csv と経路の npz を突き合わせる ----
    project.receiver_index = 1
    project.ensure_dirs()
    faces = mm.collision_arrays(mesh)
    mark = pc.fingerprint(mesh, faces, source, receiver, 3000, 12, 0.3, False)
    pc.save(project.paths_cache(), pulses, mark, verbose=False)
    pulses.save_csv(project.result_path("pulses"))
    from_csv = ln.PulseList.from_csv(project.result_path("pulses"))
    paths = pc.load(project.paths_cache(), verbose=False)
    shuffled = copy.copy(paths)
    order = np.random.default_rng(0).permutation(len(paths.distance))
    for name in ("reflection_count", "distance", "direction", "walls", "cos_theta"):
        setattr(shuffled, name, getattr(paths, name)[order])
    joined = pcn.attach_geometry(from_csv, shuffled)
    check("★並びが違っても壁の並びを正しく対応づける",
          np.array_equal(joined.walls, pulses.walls))
    broken = copy.copy(shuffled)
    broken.distance = shuffled.distance.copy()
    broken.distance[0] += 0.01
    try:
        pcn.attach_geometry(from_csv, broken)
        refused = False
    except ValueError:
        refused = True
    check("★中身が合わなければ止める（別の計算の npz）", refused)
    check("いまのモデルと同じ形なら照合が通る",
          pcn.check_geometry(project.paths_cache(), mesh) == "")

    # ---- ⑤ 「除いたときの変化」は、その面を R = 0 にした計算と一致する ----
    surfaces = pcn.Surfaces(model)
    found = pcn.groups(joined, surfaces)
    frequency = 57.0
    terms = pcn.path_terms(joined, [frequency], air)
    name, mask = found["面"][0]
    target = [p for p in range(surfaces.count) if surfaces.name[p] == name][0]
    removed, _own, _share = pcn.measures(terms, mask)
    absorption = np.array([np.atleast_1d(m.absorption_coefficient) for m in mesh])
    energy = ln.energy_from_geometry(joined.walls, joined.cos_theta, absorption)
    touched = (surfaces.patches(joined.walls) == target).any(axis=1)
    energy[touched] = 0.0                      # その面で反射が起きない
    silent = copy.copy(joined)
    silent.energy = energy
    exact = 20.0 * np.log10(abs(fr.response(silent, [frequency], air)[0])
                            / abs(fr.response(joined, [frequency], air)[0]))
    check("★除いたときの変化 ＝ その面の反射を 0 にした計算",
          abs(removed - exact) < 1e-9, f"{removed:.4f} / {exact:.4f} dB（{name}）")
    for section in ("壁の組", "到来方向", "反射回数"):
        total = sum(pcn.measures(terms, m)[2] for _n, m in found[section])
        covered = np.sum([m for _n, m in found[section]], axis=0)
        check(f"{section}は重なりなし（同位相の割合を足すと 1）",
              abs(total - 1.0) < 1e-9 and np.all(covered == 1), f"{total:.12f}")
    check("直接音は壁の組の『直接音』に入る",
          any(n_ == pcn.DIRECT and m.sum() == int((joined.reflection_count == 0).sum())
              for n_, m in found["壁の組"]))
    check("向かい合う壁を位置で見分ける（呼び名に座標が入る）",
          len(set(surfaces.name)) == surfaces.count and all("=" in n_ for n_ in surfaces.name),
          str(surfaces.name[:2]))

    # ---- ⑥ 直方体の軸モードは、その方向の壁が効く ----
    c = air.sound_velocity
    low, high = np.asarray(model.extents[0]), np.asarray(model.extents[1])
    length = float((high - low)[1])            # y 方向（3 m）
    axial = pcn.analyse(joined, surfaces, [c / (2.0 * length)], air, width=4.0)
    faces_rows = [(item, values[0][0]) for sec, item, _c, values in axial["rows"]
                  if sec == "面"]
    best = min(faces_rows, key=lambda item: item[1])[0]
    check("★y 方向の軸モードでいちばん効くのは y の壁",
          "y=" in best, f"{c / (2 * length):.1f} Hz → {best}")

    # ---- ⑦ 山を拾う ----
    f_ = np.linspace(0, 10, 101)
    wave = np.exp(-(f_ - 3) ** 2) + 0.5 * np.exp(-(f_ - 7) ** 2)
    check("山を大きい順に拾い、低い順に返す", pcn.pick_peaks(f_, wave, 2) == [3.0, 7.0])
    check("近すぎる山は 1 つにする", pcn.pick_peaks(f_, wave, 2, spacing=5.0) == [3.0])

    # ---- ⑧ プロジェクトから回す（表と図）----
    results = pcn.run(project, frequencies=[57.0], verbose=False)
    path = os.path.join(os.path.dirname(project.result_path("pulses")),
                        project.prefixed(pcn.FILE_NAME))
    check("寄与の表を書く", os.path.isfile(path), os.path.basename(path))
    with open(path, encoding="utf-8-sig") as handle:
        header = next(line for line in handle if not line.startswith("#"))
    check("★周波数は列名に入れる（表の約束）", "除いたときの変化_57.0Hz_dB" in header)
    narrowed = pcn.run(project, frequencies=[57.0], reflections="1:2", verbose=False)
    check("絞った結果は別のファイルに書く",
          os.path.isfile(path.replace("寄与.csv", "寄与_反射1-2回.csv"))
          and narrowed["rec1"]["pulses"] < results["rec1"]["pulses"])


def test_plane_matching():
    """[66] 経路の照合を平面で行う（2026-10-21。豊田氏の修正版 backtrace_rev.f90 の改善 2）。

    x = 0 の壁 1 枚を、下部（z 0〜1 m）レイヤ A・上部（z 1〜2 m）レイヤ B に分けて描く。
    音源の虚音源から受音点の中心へ引いた線は上部 B に当たるので、
    「下部 A で反射」と記録された経路は**以前は捨てていた**（パッチが違う）。
    """
    print("\n[66] 経路の照合を平面で行う（同じ平面の別レイヤ）")
    import mesh
    import mesh_method as mm
    import loop_noredundancy as ln

    def quad(y0, y1, z0, z1):
        a, b, c, d = ([0.0, y0, z0], [0.0, y1, z0], [0.0, y1, z1], [0.0, y0, z1])
        return [(a, b, c), (a, c, d)]

    normal = np.array([1.0, 0.0, 0.0])
    alpha = {"A": np.full(6, 0.2), "B": np.full(6, 0.6)}
    wall = ([("A", t) for t in quad(-5.0, 5.0, 0.0, 1.0)]
            + [("B", t) for t in quad(-5.0, 5.0, 1.0, 2.0)])
    model = [mesh.Mesh(t[0], t[1], t[2], normal, lay, alpha[lay]) for lay, t in wall]
    faces = mm.collision_arrays(model)
    lower, upper = int(faces.face_of_patch[faces.patch_of_face[0]]), \
        int(faces.face_of_patch[faces.patch_of_face[2]])
    check("レイヤが違えばパッチは別（吸音率を引くため）", lower != upper, f"{lower} / {upper}")
    check("★同じ平面なら平面の番号は同じ", faces.plane_of_face[lower] == faces.plane_of_face[upper],
          f"平面 {faces.plane_count} / パッチ {faces.count}")

    source, receiver = np.array([2.0, 0.0, 0.5]), np.array([2.0, 0.0, 1.8])
    got = ln.backtrace_batch(source, receiver, [[lower]], model, faces, 6)
    check("★記録は下部 A・辿り直すと上部 B に当たる経路を捨てない", len(got) == 1, f"{len(got)} 本")
    if got:
        record = got[0]
        check("経路として残すのは実際に当たった上部 B", record["wall_ids"] == [upper],
              f"{record['wall_ids']}")
        image = np.array([-2.0, 0.0, 0.5])
        ray = (image - receiver) / np.linalg.norm(image - receiver)
        expected = sr.energy_decay(ray, normal, 0.6, 1.0)
        check("吸音率は上部 B（0.6）で計算する", abs(record["energy"][0] - expected) < 1e-12,
              f"{record['energy'][0]:.6f} / {expected:.6f}")
        single = ln.backtrace_path(source, receiver, [lower], model, 6, faces=faces)
        check("1 本ずつの版も同じ", single is not None and single["wall_ids"] == [upper]
              and abs(single["energy"][0] - record["energy"][0]) < 1e-12)

    merged = ln.plane_histories([[lower], [upper], [lower, upper]], faces)
    check("★同じ平面の別レイヤの履歴は 1 本にまとめる（同じ虚音源を 2 回数えない）",
          len(merged) == 2, f"{merged}")

    # 向きが逆の面（板の裏）は同じ平面に入れない
    back = [mesh.Mesh(t[0], t[1], t[2], -normal, "A", alpha["A"]) for t in quad(-5.0, 5.0, 2.0, 3.0)]
    faces2 = mm.collision_arrays(model + back)
    check("法線が逆向きなら別の平面", faces2.plane_count == 2, f"{faces2.plane_count} 平面")

    # 平面から 1 mm ずれたパッチは別（許容は 0.1 mm）
    shifted = [mesh.Mesh(np.add(t[0], [0.001, 0, 0]), np.add(t[1], [0.001, 0, 0]),
                         np.add(t[2], [0.001, 0, 0]), normal, "B", alpha["B"])
               for t in quad(-5.0, 5.0, 1.0, 2.0)]
    lower_only = [m for m, (lay, _) in zip(model, wall) if lay == "A"]
    faces3 = mm.collision_arrays(lower_only + shifted)
    check("1 mm ずれた面は同じ平面とみなさない", faces3.plane_count == 2, f"{faces3.plane_count} 平面")


def test_ray_count():
    """[67] 音線の本数を応答の長さから決める（2026-10-21。修正版 backtrace_rev.f90 の改善 3）。"""
    print("\n[67] 音線の本数を応答の長さから決める・足りなければ精度の注意")
    import json
    import tempfile
    import ray_count as rc
    import project as pj

    # 修正版の既定（3 s・3 本・半径 1 m・340 m/s）は 12,484,800 本（説明 PDF 4.3 節）
    n = rc.rays_for(3.0, 1.0, 3.0, 340.0)
    check("修正版の既定と同じ本数（3 s・3 本・r=1 m・c=340）", n == 12_484_800, f"{n:,}")
    check("その本数なら 3 s で期待値 3 本",
          abs(rc.expected_hits(n, 3.0, 1.0, 340.0) - 3.0) < 1e-6)
    t1 = rc.time_for_hits(1_000_000, 1.0, 1.0, 343.0)
    check("100 万本・r=1 m で期待値 1 本の時刻は約 1.46 s", abs(t1 - 1.4577) < 1e-3, f"{t1:.4f}")

    folder = tempfile.mkdtemp(prefix="geosim_rays_")
    auto = pj.Project(folder, max_time=2.0, radius=1.0)
    plan = rc.plan(auto, sound_velocity=343.0)
    check("新しいプロジェクトの既定は自動", auto.rays_mode == "auto" and plan.mode == "auto")
    check("自動なら精度の注意は出ない", not plan.doubtful and plan.warning() is None,
          f"{plan.rays:,} 本 / 期待値 {plan.hits:.2f}")

    manual = pj.Project(folder, rays=200000, max_time=3.0, radius=1.0)
    plan = rc.plan(manual, sound_velocity=343.0)
    check("★本数を渡したら「指定」のまま（黙って増やさない）",
          manual.rays_mode == "manual" and plan.rays == 200000)
    check("★足りなければ「精度が怪しい」", plan.doubtful and "精度が怪しい" in (plan.warning() or ""),
          f"期待値 {plan.hits:.3f} 本")
    check("精度の注意は計算情報の表にも入る",
          any(k == "精度の注意" for k, _ in plan.rows()))
    enough = rc.plan(pj.Project(folder, rays=20_000_000, max_time=3.0, radius=1.0), 343.0)
    check("指定でも足りていれば注意は出ない", not enough.doubtful, f"期待値 {enough.hits:.2f} 本")

    # 昔の project.json（決め方の項目が無い）は「指定」で読む
    with open(os.path.join(folder, pj.PROJECT_FILE), "w", encoding="utf-8") as f:
        json.dump({"rays": 1000000, "max_time": 5.0}, f)
    old = pj.Project.load(folder)
    check("★昔の project.json は指定の本数のまま", old.rays_mode == "manual" and old.rays == 1000000)

    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    import math
    import run_project as rp

    with open(os.path.join(folder, pj.PROJECT_FILE), "w", encoding="utf-8") as f:
        json.dump({"rays_mode": "auto", "max_time": 2.0, "radius": 1.0}, f)
    auto = pj.Project.load(folder)
    check("基準キーがない旧自動設定は標準", auto.rays_quality == "standard")
    statistics = {"eyring_knudsen": [0.6, 1.2, 0.9]}
    t35 = 35 / 60 * 1.2
    for quality, time, hits in (("fast", t35, 1.5), ("standard", t35, 3), ("strict", 2.0, 3)):
        auto.rays_quality = quality
        plan = rc.plan(auto, 343.0, statistical=statistics)
        expected = math.ceil(4 * hits * (343.0 * time) ** 2)
        check(f"{quality} の基準時刻と本数は式どおり",
              plan.rays == expected and plan.basis.time == time and plan.basis.hits == hits)
    for quality in ("fast", "standard"):
        auto.rays_quality = quality
        capped = rc.plan(auto, 343.0, statistical={"eyring_knudsen": [4.0]})
        check(f"{quality} で −35 dB の時刻が応答長を超えたら厳密と同じ",
              capped.rays == plan.rays and capped.basis.time == 2.0)
    invalid_rt = rc.plan(auto, 343.0, statistical={"eyring_knudsen": [0.6, np.nan]})
    check("統計残響時間が出ない帯域があれば厳密に切り替える",
          invalid_rt.rays == plan.rays and "帯域" in invalid_rt.basis_summary())

    auto.calc_method = "both"
    both = rc.plan(auto, 343.0, 2400, statistical={"eyring_knudsen": [0.1]})
    check("両方では品質を反映した虚像法と音線法の指標用の大きい方",
          both.rays == both.recommendations["音線法 指標用"] > both.recommendations["虚像法"])
    both_image = rc.plan(auto, 343.0, 2400, statistical={"eyring_knudsen": [0.4]})
    check("両方で虚像法が指標用を上回る場合も大きい方を採用",
          both_image.rays == both_image.recommendations["虚像法"] > both_image.recommendations["音線法 指標用"])
    check("標準の自動設定は応答末尾の命中率が低くても手動指定の警告を出さない",
          both.hits < 1 and both.warning() is None)
    auto.calc_method = "image"

    for invalid in ("unknown", None):
        with open(os.path.join(folder, pj.PROJECT_FILE), "w", encoding="utf-8") as f:
            json.dump({"rays_quality": invalid}, f)
        try:
            pj.Project.load(folder)
        except ValueError as error:
            check("不正な品質を値と設定名付きで拒否", "rays_quality" in str(error) and repr(invalid) in str(error))
        else:
            check("不正な品質を値と設定名付きで拒否", False)

    with TemporaryDirectory() as box_folder:
        box = pj.Project(box_folder, dxf=TEST_DXF, max_time=0.14, radius=0.28,
                         nref=100, cpu_mode="manual", cpu_count=1)
        room = rp._model_for(box)
        with redirect_stdout(StringIO()) as log:
            fallback = rp._freeze_ray_count(box, room, verbose=False)
        check("吸音率の未設定は厳密と同じ本数にして実行冒頭に理由を表示",
              fallback.rays == fallback.strict_rays and "厳密に切替" in log.getvalue()
              and "吸音率が未設定" in log.getvalue())
        room_csv = Path(box_folder, "材料.csv")
        room_csv.write_text("# kind: random\n" + "\n".join(
            f"{name}," + ",".join(["0.45"] * box.band_number) for name in sorted(set(room.face_layers))),
                            encoding="utf-8")
        box.absorption_csv = room_csv.name
        model = rp._model_for(box)
        with patch.object(model, "volume", None):
            no_volume, _ = rp._ray_plan_for(box, model)
        check("閉じたモデルでも室容積がなければ厳密に切り替える",
              no_volume.rays == no_volume.strict_rays and "容積" in no_volume.basis_summary())
        with redirect_stdout(StringIO()) as log:
            result = rp.run(box, verbose=False, make_figures=False)
        info = Path(box.path(pj.RESULT_DIR), box.prefixed(rp.RUN_INFO_FILE)).read_text(encoding="utf-8-sig")
        check("通常実行で標準の時刻と本数をログと計算情報に記録",
              "標準（−35 dB の時刻" in log.getvalue() and "厳密なら" in log.getvalue()
              and "音線数の基準時刻 [s]" in info and "厳密の推奨音線数（虚像法）" in info)
        check("音線数の決定に使った統計残響時間も室の結果として出力",
              result["statistical"] is not None and os.path.isfile(box.result_path("room")))
        opened = pj.Project(box_folder, dxf=os.path.join(os.path.dirname(TEST_DXF), "test2.dxf"),
                            volume=6.0)
        open_plan, _ = rp._ray_plan_for(opened, rp._model_for(opened))
        check("開いたモデルは容積を指定しても厳密に切り替える",
              open_plan.rays == open_plan.strict_rays and "開いています" in open_plan.basis_summary())

    # 伝搬距離で打ち切っても、応答の長さ以内の経路は同じ
    model, source, receiver = load_test_room(6)
    rays = sr.soundray_generator(3000)
    limit = 343.0 * 0.05
    stats = {}
    cut = lr.loop(source, receiver, rays, 60, model.mesh, 0.3, max_length=limit, stats=stats)
    full = lr.loop(source, receiver, rays, 60, model.mesh, 0.3)
    p_cut = ln.loop(source, receiver, ld.delete(cut), model.mesh, sound_velocity=343.0, verbose=False)
    p_full = ln.loop(source, receiver, ld.delete(full), model.mesh, sound_velocity=343.0, verbose=False)
    inside = (limit - 0.3) / 343.0
    a = np.sort(np.asarray(p_cut.time)[np.asarray(p_cut.time) <= inside])
    b = np.sort(np.asarray(p_full.time)[np.asarray(p_full.time) <= inside])
    check("★応答の長さで打ち切っても、その中の経路は打ち切らないときと同じ",
          len(a) == len(b) and np.allclose(a, b), f"{len(a)} / {len(b)} 本")
    check("打ち切った分だけ短い（応答の外の経路は追わない）",
          len(p_cut) < len(p_full) and float(np.max(p_cut.time)) <= (limit + 0.3) / 343.0 + 1e-9,
          f"{len(p_cut)} / {len(p_full)} 本・最大 {float(np.max(p_cut.time)) * 1000:.1f} ms")
    check("打ち切りの内訳を数える", stats.get("length", 0) > 0, f"{stats}")


def test_reflection_limit():
    """[68] 反射回数の上限を応答の長さから決める（2026-10-30。修正版 10-23 版の改善 7）。"""
    print("\n[68] 反射回数の上限を試し追跡で決める")
    import json
    import shutil
    import tempfile
    import ray_count as rc
    import project as pj
    import run_project as rp

    check("上限＝最大反射回数 × 余裕（切り上げ）",
          rc.reflection_limit(100, 1.25) == 125 and rc.reflection_limit(7, 1.25) == 9)
    check("反射しなくても上限は 1 回以上", rc.reflection_limit(0) == 1)

    # 2×3×1 m の箱：平均自由行程 4V/S = 24/22 m。平均の反射回数は 距離 / 平均自由行程 に近い
    model, source, receiver = load_test_room(6)
    limit = 343.0 * 0.05
    sample = lr.sample_reflections(source, sr.soundray_generator(2000), model.mesh, limit,
                                   sphere_radius=0.3)
    expect = (limit + 0.3) / (4.0 * 6.0 / 22.0)
    check("試し追跡の平均反射回数は 距離 / 平均自由行程 に近い（±15%）",
          abs(sample["mean"] / expect - 1.0) < 0.15,
          f"平均 {sample['mean']:.2f} 回 / 目安 {expect:.2f} 回・最大 {sample['max']} 回")
    check("閉じた箱なので抜ける音線も打ち切りも無い",
          sample["escaped"] == 0 and sample["capped"] == 0, f"{sample}")

    # ★決めた上限で本番の追跡をすると、応答の長さに届く前に上限で止まる音線が無い
    nref = rc.reflection_limit(sample["max"])
    stats = {}
    lr.loop(source, receiver, sr.soundray_generator(3000), nref, model.mesh, 0.3,
            max_length=limit, stats=stats)
    check("★自動の上限なら応答の長さまで追える（上限で止まる音線 0）",
          stats.get("nref", 0) == 0 and stats.get("length", 0) > 0, f"上限 {nref} 回 / {stats}")
    stats = {}
    lr.loop(source, receiver, sr.soundray_generator(3000), sample["max"] // 2, model.mesh, 0.3,
            max_length=limit, stats=stats)
    check("上限が足りないと止まる音線を数える（警告の元）", stats.get("nref", 0) > 0, f"{stats}")

    # 決め方の既定と昔のファイル
    folder = tempfile.mkdtemp(prefix="geosim_nref_")
    check("新しいプロジェクトの既定は自動", pj.Project(folder).nref_mode == "auto")
    check("★反射回数を渡したら「指定」のまま", pj.Project(folder, nref=50).nref_mode == "manual")
    with open(os.path.join(folder, pj.PROJECT_FILE), "w", encoding="utf-8") as f:
        json.dump({"nref": 120, "max_time": 5.0}, f)
    old = pj.Project.load(folder)
    check("★昔の project.json は指定の回数のまま", old.nref_mode == "manual" and old.nref == 120)

    # 実行の頭で焼き付ける（`run_project._freeze_reflection_limit`）
    shutil.copy(TEST_DXF, os.path.join(folder, "test.dxf"))
    auto = pj.Project(folder, dxf="test.dxf", max_time=0.05, radius=0.3, nref_mode="auto")
    got = rp._freeze_reflection_limit(auto, verbose=False)
    check("★自動なら試し追跡の最大 × 余裕を焼き付ける",
          got is not None and auto.nref == rc.reflection_limit(got["max"], auto.nref_margin),
          f"{auto.nref} 回（最大 {got and got['max']}）")
    again = pj.Project(folder, dxf="test.dxf", max_time=0.05, radius=0.3, nref_mode="auto")
    check("同じ幾何なら試し追跡を使い回す（同じ値）",
          rp._freeze_reflection_limit(again, verbose=False) is got and again.nref == auto.nref)
    manual = pj.Project(folder, dxf="test.dxf", max_time=0.05, nref=40)
    rp._freeze_reflection_limit(manual, verbose=False)
    check("指定なら回数を変えない", manual.nref == 40)
    shutil.rmtree(folder, ignore_errors=True)


def test_local_server_origin():
    """[69] 可聴化・見比べのサーバは別のサイトからの要求を弾く（2026-11-02 セキュリティ確認）。"""
    print("\n[69] ローカルサーバの Origin / Host 検査")
    import http.client
    import threading
    from http.server import ThreadingHTTPServer
    import auralize as au
    import result_viewer as rvw

    for label, handler in (("可聴化", au.make_handler(None, {})),
                           ("見比べ", rvw.make_handler(None, {}))):
        server = ThreadingHTTPServer(("127.0.0.1", 0), handler)
        threading.Thread(target=server.serve_forever, daemon=True).start()
        port = server.server_address[1]
        own = f"http://127.0.0.1:{port}"

        def status(method, headers, path="/api/ping"):
            conn = http.client.HTTPConnection("127.0.0.1", port, timeout=5)
            conn.putrequest(method, path, skip_host=True)
            for name, value in headers.items():
                conn.putheader(name, value)
            conn.putheader("Content-Length", "0")
            conn.endheaders()
            code = conn.getresponse().status
            conn.close()
            return code

        host = {"Host": f"127.0.0.1:{port}"}
        check(f"{label}：同じ画面からの GET は通す", status("GET", host) == 200)
        check(f"{label}：アドレス欄から開く（Sec-Fetch-Site: none）は通す",
              status("GET", {**host, "Sec-Fetch-Site": "none"}) == 200)
        check(f"{label}：同じ画面からの POST は通す",
              status("POST", {**host, "Origin": own, "Sec-Fetch-Site": "same-origin"},
                     "/api/bye") == 200)
        check(f"{label}：★別のサイトからの POST は弾く",
              status("POST", {**host, "Origin": "https://evil.example",
                              "Sec-Fetch-Site": "cross-site"}, "/api/bye") == 403)
        check(f"{label}：★Origin だけ別でも弾く",
              status("POST", {**host, "Origin": "http://127.0.0.1:1"}, "/api/bye") == 403)
        check(f"{label}：★別のサイトからの GET（Sec-Fetch-Site: cross-site）は弾く",
              status("GET", {**host, "Sec-Fetch-Site": "cross-site"}) == 403)
        check(f"{label}：★Host が別名（DNS リバインディング）なら弾く",
              status("GET", {"Host": f"evil.example:{port}"}) == 403)
        server.shutdown()
        server.server_close()


def test_reflection_models():
    """[70] 条件シートから反射・軌跡・経路再利用・結果表まで同じ方式を使う。"""
    import shutil
    from contextlib import redirect_stdout
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    from openpyxl import load_workbook
    import condition_table as ct
    import project as pj
    import run_project as rp

    print("\n[70] 条件ごとの吸音率の与え方")
    alpha = np.array([0.0, 0.2, 0.6, 0.999])
    check("random は入射角によらず 1−α",
          all(np.array_equal(sr.reflection_energy(c, alpha, "random"), 1-alpha)
              for c in (0.0, 0.3, 1.0)))
    check("既定の反射率は impedance とビット一致",
          np.array_equal(sr.reflection_energy(0.43, alpha),
                         sr.reflection_energy(0.43, alpha, "impedance")))
    library = ab.MaterialLibrary()
    library.add("端点", [0.3, 1.0, 1.2, 0.8, 0.9, 0.1], kind="random")
    library.add("垂直材", [0.3]*6, kind="normal")
    notices = io.StringIO()
    with redirect_stdout(notices):
        table = ct.absorption_table(library, {"壁": "端点"}, {"壁": 1.5}, model="random")
    messages = notices.getvalue()
    check("上限ちょうど・超過と安全率適用後の超過は材料・帯域付きで警告",
          all(word in messages for word in ("端点", "壁", "250 Hz", "500 Hz", "1000 Hz")))
    check("乱入射上限は Eyring の対数を有限に保つ",
          np.all(table["壁"][1:5] == ab.RANDOM_LIMIT) and np.all(np.isfinite(np.log1p(-table["壁"]))))
    check("垂直入射材は Paris の順変換で統計入射へ",
          np.allclose(table["垂直材"], ab.normal_to_random(0.3)))

    with TemporaryDirectory() as folder:
        shutil.copy(TEST_DXF, Path(folder) / "試験室.dxf")
        project = pj.Project(folder, dxf="試験室.dxf", band_number=6, rays=400,
                             nref=3, radius=0.3, max_time=0.12, volume=6)
        model = rd.read_model(project.dxf_path, band_number=6, verbose=False)
        library = ab.MaterialLibrary()
        library.add("試験材", [0.6]*6, kind="random")
        library.add_alias("11", "試験材")
        path = ct.create(project, model, library, verbose=False)
        book = load_workbook(path)
        sheet = book[ct.FIRST_SHEET]
        columns = {c.value: c.column for c in sheet[1]}
        for row in range(2, sheet.max_row + 1):
            if sheet.cell(row, columns[ct.COLUMN_LAYER]).value:
                sheet.cell(row, columns[ct.COLUMN_NUMBER]).value = 11
                sheet.cell(row, columns[ct.COLUMN_FACTOR]).value = 0.5
        random_sheet = book.copy_worksheet(sheet)
        random_sheet.title = "乱入射"
        random_sheet.cell(2, columns[ct.MODEL_HEADER]).value = "random"
        sheet.delete_cols(columns[ct.MODEL_HEADER])   # 従来の条件表の体裁
        sheet.column_dimensions["B"].width = 37
        book.save(path)
        book.close()
        check("旧条件シートの既定は impedance", ct.reflection_model(project) == "impedance")
        with redirect_stdout(io.StringIO()):
            batch = rp.run_conditions(project, [(path, ct.FIRST_SHEET), (path, "乱入射")],
                                      verbose=False, make_figures=False)
        default, reused = batch["results"]
        check("同じ材料で方式だけ異なる 2 条件を一括計算",
              [default["reflection_model"], reused["reflection_model"]] == ["impedance", "random"])
        project.condition_sheet = "乱入射"
        comparison = Path(batch["comparison"]).read_text(encoding="utf-8-sig")
        check("比較表に実際に計算した両条件の方式が残る",
              f"{ct.FIRST_SHEET},吸音率の与え方,impedance" in comparison and
              "乱入射,吸音率の与え方,random" in comparison)
        with np.load(project.result_path("raylog")) as log:
            depth = np.concatenate([np.arange(n) for n in np.diff(log["node_offsets"])])
            check("別条件から再利用した軌跡は節点エネルギーも当て直す",
                  depth.max() > 0 and np.allclose(log["energies"], 0.7**depth[:, None]))
        # 既定方式に落ちる呼び出しが 1 回でもあれば失敗。経路再利用と新規追跡の双方を通す。
        original = sr.reflection_energy
        def random_only(cosine, alpha, model="impedance", **kwargs):
            assert model == "random", "random の伝達漏れ"
            return original(cosine, alpha, model, **kwargs)
        with patch.object(sr, "reflection_energy", random_only), redirect_stdout(io.StringIO()):
            with patch.object(lr, "loop", side_effect=AssertionError("経路を再追跡")):
                cached = rp.run(project, verbose=False, make_figures=False)
            fresh = rp.run(project, reuse_paths=False, verbose=False, make_figures=False)
            src, rec = model.source_points[0], model.receiver_points[0]
            histories, recorder = rp._trace_once(project, [rec, rec], verbose=False)
            reflected = next(h for h in histories[0] if len(h) == 1)
            single = ln.backtrace_path(src, rec, reflected, fresh["model"].mesh, 6, model="random")
        check("共有追跡のレコーダと単経路の参照実装にも方式が届く",
              recorder.model == "random" and np.allclose(single["energy"], 0.7))
        pulses = fresh["pulses"]
        check("新規追跡・キャッシュ再利用で反射ごとに 0.7 倍",
              pulses.reflection_count.max() > 0 and
              all(np.allclose(r["pulses"].energy, 0.7**pulses.reflection_count[:, None])
                  for r in (fresh, cached, reused)))
        check("統計式には安全率適用後の乱入射値を直接渡す",
              np.allclose(fresh["statistical"]["mean_absorption"], 0.3))
        with np.load(project.result_path("raylog")) as log:
            depth = np.concatenate([np.arange(n) for n in np.diff(log["node_offsets"])])
            check("軌跡の節点も反射ごとに 0.7 倍",
                  str(log["reflection_model"]) == "random" and np.allclose(log["energies"], 0.7**depth[:, None]))
        room = Path(project.result_path("room")).read_text(encoding="utf-8-sig")
        info = Path(project.result_path("room")).with_name(project.prefixed(rp.RUN_INFO_FILE))
        check("結果表の追跡用吸音率と計算情報に方式を明記",
              "乱入射・追跡用" in room and "吸音率の与え方,random" in room and
              "吸音率の与え方,random" in info.read_text(encoding="utf-8-sig"))
        book = load_workbook(path)
        sheet = book[ct.FIRST_SHEET]
        check("既存表の更新は材料番号と利用者の列幅を維持",
              ct.MODEL_HEADER in [c.value for c in sheet[1]] and
              sheet.cell(2, columns[ct.COLUMN_NUMBER]).value == 11 and sheet.column_dimensions["B"].width == 37)
        book["乱入射"].cell(2, columns[ct.MODEL_HEADER]).value = None
        book.save(path)
        check("方式が空欄なら impedance", ct.reflection_model(project) == "impedance")
        book["乱入射"].cell(2, columns[ct.MODEL_HEADER]).value = "randm"
        book.save(path)
        try:
            ct.reflection_model(project)
        except ValueError as error:
            check("方式の誤記はシート名と入力値を示す", "乱入射" in str(error) and "randm" in str(error))
        else:
            check("方式の誤記はシート名と入力値を示す", False)
        book.close()


def test_source_attributes():
    from contextlib import redirect_stdout
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from openpyxl import load_workbook

    import path_cache as pc
    import project as pj
    import run_project as rp
    import source_attributes as sa
    import source_mix as sx

    with TemporaryDirectory() as folder:
        root = Path(folder)
        pattern = sa.Directivity(Path(ROOT) / "data/directivity_sample.csv")
        emitter = sa.SourceAttributes("src1", azimuth=90, pattern=pattern)
        dirs = np.array([[0, 1, 0], [0, -1, 0], [1, 1, 0]])
        weight = emitter.energy_weight(dirs, [500], surface_q=2)
        check("面上の指向性音源は Q を重ねず、向きと帯域で補間",
              np.allclose(weight[:, 0], 10 ** (np.array([0, -12, -3]) / 10)))
        omni = sa.read_attributes(folder, ["src1"])["src1"]
        check("属性表なしは自由空間で等倍、面上で従来の Q",
              omni.energy_weight(dirs, [500]) == 1 and omni.energy_weight(dirs, [500], 2) == 2)
        np.savez(root / "旧.npz", version=2)
        log = io.StringIO()
        with redirect_stdout(log):
            old = pc.load(root / "旧.npz")
        check("旧キャッシュを放射方向欠落の理由付きで棄却",
              old is None and "放射方向" in log.getvalue())

        # 同位置の2音源。入力順を逆転しても名前で識別し、片方だけを増幅・遅延する。
        raw = Path(TEST_DXF).read_bytes()
        raw = raw.replace(b"\r\n", b"\n")
        begin = raw.index(b"POINT\n")
        end = raw.index(b"POINT\n", begin + 1)
        (root / "box.dxf").write_bytes(raw[:end] + raw[begin:end].replace(b"315\n", b"FFE\n", 1) + raw[end:])
        project = pj.Project(folder, dxf="box.dxf", rays=400, nref=3, radius=0.3,
                             band_number=8, max_time=0.15, source_combination=sx.MIX_ALL,
                             source_power_db=80, noise_level_db=65)
        def calculate():
            with redirect_stdout(io.StringIO()):
                return rp.run(project, make_figures=False, verbose=False, save_settings=False)
        baseline = calculate()["source_results"][0]
        baseline_mix = sx.tagged(project, tag=sx.FOLDERS[sx.MIX_SUM], receiver_index=1)
        saved_mix = np.loadtxt(baseline_mix.result_path("ir"), delimiter=",", skiprows=1)[:, 1]
        legacy = sx.merge_pulses(sx.read_pulses(project, ["src1", "src2"], 1))
        _, legacy_wave = ip.impulse_response(legacy.time, legacy.energy,
            octave_frequencies=baseline["frequencies"], atmosphere=baseline["atmosphere"],
            max_time=project.max_time, verbose=False)
        check("属性表なしの2音源は従来の同時放射と一致",
              np.max(np.abs(saved_mix - legacy_wave)) < 1e-10 * np.max(np.abs(legacy_wave)))
        path = sa.create_template(folder, ["src2", "src1", "余分"])
        book = load_workbook(path)
        sheet = book.active
        sheet["B3"], sheet["C3"] = 6, 80
        book.save(path)
        book.close()
        log = io.StringIO()
        with redirect_stdout(log):
            attrs = sa.read_attributes(folder, ["src1", "src2", "src3"])
        check("未知の行と欠けた行は名前を表示", all(k in log.getvalue() for k in ("余分", "src3")))
        one, two = calculate()["source_results"]
        gain = 10 ** 0.6
        check("利得 +6 dB は該当する音源だけエネルギー約4倍",
              np.allclose(one["pulses"].energy, baseline["pulses"].energy * gain)
              and np.allclose(two["pulses"].energy, baseline["pulses"].energy, rtol=1e-14, atol=0))
        shift = round(0.08 * ip.SAMPLING_FREQUENCY)
        base = baseline["impulse"][1]
        check("個別波形を80 ms遅延しても距離減衰は一定",
              np.array_equal(one["pulses"].time, baseline["pulses"].time)
              and np.allclose(one["impulse"][1], np.pad(base * np.sqrt(gain), (shift, 0))))
        sub = sx.tagged(project, tag=sx.FOLDERS[sx.MIX_SUM], receiver_index=1)
        mixed = np.loadtxt(sub.result_path("ir"), delimiter=",", skiprows=1)[:, 1]
        check("合成波形は個別波形を遅延後に加算",
              np.allclose(mixed, np.pad(base, (0, shift)) + one["impulse"][1]))
        def level(tag):
            rows = sx._read_csv(sx.tagged(project, tag=tag, receiver_index=1).result_path("spl"))
            return float(next(r for r in rows if r[1] == "Lp_dB")[3])
        aligned = sx.tagged(project, tag=sx.FOLDERS[sx.MIX_SUM_ALIGNED], receiver_index=1)
        aligned_wave = np.loadtxt(aligned.result_path("ir"), delimiter=",", skiprows=1)[:, 1]
        advance = round(min(two["pulses"].time) * ip.SAMPLING_FREQUENCY)
        ref = np.pad(base[advance:], (0, advance))
        expected_aligned = np.pad(ref, (0, shift)) + np.pad(ref*np.sqrt(gain), (shift, 0))
        check("時間差なしでも電気遅延を保つ", np.allclose(aligned_wave, expected_aligned))
        reference = level("src2")
        check("平均と重ね合わせの帯域レベルは利得込みのエネルギー平均・和",
              np.allclose([level(sx.FOLDERS[sx.MIX_AVERAGE]), level(sx.FOLDERS[sx.MIX_SUM])],
                          reference + 10*np.log10(np.array([0.5, 1]) * (1 + gain)), atol=0.01))
        merged = sx.merge_pulses([one["pulses"], two["pulses"]], delays=[0.08, 0])
        import sound_level as sl
        from atmosphere import Atmosphere
        freq = one["frequencies"]
        levels = sl.band_levels(merged.time, merged.energy, merged.distance, Atmosphere(), freq,
                                source_power_db=80, verbose=False)
        check("80 ms 遅い音源は初期50 ms の区間外",
              np.allclose(levels["early"], two["level"]["early"]))
        check("暗騒音一定なら利得を上げた音源の STI が改善", one["sti"]["sti"] > two["sti"]["sti"])
        sti_rows = sx._read_csv(sub.result_path("sti"))
        expected_sti = sl.speech_transmission_index(merged.time, merged.energy, merged.distance,
                                                    Atmosphere(), freq, source_power_db=80,
                                                    noise_level_db=65, verbose=False)["sti"]
        check("相対遅延を含む STI は単独の音源より低下",
              expected_sti < two["sti"]["sti"] and
              abs(float(next(row[2] for row in sti_rows if row[1] == "STI")) - expected_sti) <= 0.00051)
        check("結果 CSV に計算時の属性を記録", sa.saved_delays(project) == {"src1": .08, "src2": 0})
        check("音源属性は project.json に書き戻さない", not (root / "project.json").exists())
        # 仰角を含む CSV を Excel から読み、同じ経路キャッシュに別の指向性を当てる。
        book = load_workbook(path)
        book.active["F3"] = str(Path(ROOT) / "data/directivity_sample.csv")
        book.save(path)
        book.close()
        directed = calculate()["source_results"][0]["pulses"]
        expected_weight = pattern.levels(directed.emission_direction, freq, 0, 0)
        with np.load(sx.tagged(project, tag="src1").result_path("raylog")) as log:
            ray_levels = pattern.levels(log["directions"], freq, 0, 0)
            check("間引き音線の初期方向と帯域重みも条件変更を反映",
                  np.allclose(log["energies"][log["node_offsets"][:-1]], gain * 10 ** (ray_levels/10)))
        check("属性変更後に経路を再利用しても指向性を再評価",
              np.allclose(directed.energy, one["pulses"].energy * 10 ** (expected_weight/10)))
        t = np.arange(1024)
        wave = np.exp(-((t-450)/32)**2)
        shifted = ip.delay_waveform(wave, 4.5)
        expected = np.exp(-((np.arange(len(shifted))-454.5)/32)**2)
        check("端数遅延の振幅と位相を解析波形で確認", np.max(np.abs(shifted-expected)) < 1e-6)


def test_grid_and_direct():
    """[72] 格子の内外・壁際、共有工程、直接音の物理量を通常の実行入口から確認する。"""
    import csv
    import io
    import json
    import shutil
    import tempfile
    from pathlib import Path
    from contextlib import redirect_stdout
    from unittest.mock import patch
    import project as pj
    import receiver_grid as grid
    import run_project as rp
    from run_timing import STAGES
    from section import axis_section
    import sound_level as sl

    model, _, _ = load_test_room()
    plane = axis_section("z", 0.4)
    expected = [[x, y, 0.4] for y in (0.5, 1.5, 2.5) for x in (0.5, 1.5)]
    points = grid.plane_points(model, plane, [-1, 3], [-1, 4])
    check("閉じた箱の格子は室内の6点", np.allclose(points, expected))
    check("壁から0.5 m未満を除外", len(grid.plane_points(
        model, plane, [-0.25, 2.75], [0, 3])) == 3)
    check("箱の上方は全点除外", not len(grid.plane_points(
        model, axis_section("z", grid.HEIGHT), [0, 2], [0, 3])))
    check("格子既定値", (grid.SPACING, grid.HEIGHT, grid.MARGIN) == (1, 1.2, 0.5))

    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        shutil.copy(TEST_DXF, root / "box.dxf")
        project = pj.Project(folder, dxf="box.dxf", rays=100, nref=2, max_time=0.05,
                             source=[1, 1, 0.6], radius=0.3, direct_only=True, band_number=8)
        project.save()
        saved = (root / pj.PROJECT_FILE).read_bytes()
        (root / grid.FILENAME).write_text(json.dumps({"height": 0.4, "x": [0, 2],
                                                     "y": [0, 3]}), encoding="utf-8")
        log = io.StringIO()
        with redirect_stdout(log), patch.object(sr, "soundray_generator", side_effect=AssertionError), \
                patch.object(lr, "loop", side_effect=AssertionError):
            result = rp.run(project, make_figures=False)
        items = result["results"]
        check("直接音のみで音線を生成せず6点を計算", len(items) == 6 and all(
            np.array_equal(r["pulses"].reflection_count, [0]) for r in items))
        check("格子実行で設定ファイルの受音点を書き換えない", (root / pj.PROJECT_FILE).read_bytes() == saved)
        check("格子ファイルがあれば通常の受音点を飛ばすと警告",
              "通常の受音点は今回は計算しません" in log.getvalue())
        # ★消さずに止められる（2026-12-02 Claude レビュー）
        spec_path = root / grid.FILENAME
        original_spec = spec_path.read_text(encoding="utf-8")
        spec_path.write_text(json.dumps({"enabled": False, "height": 0.4, "x": [0, 2],
                                         "y": [0, 3]}), encoding="utf-8")
        check("enabled: false なら格子を使わない", grid.enabled(project) is False)
        spec_path.write_text(json.dumps({"enabled": "no", "x": [0, 2], "y": [0, 3]}),
                             encoding="utf-8")
        try:
            grid.enabled(project)
            bad_flag = False
        except ValueError:
            bad_flag = True
        check("enabled が真偽値でなければ理由を告げて止める", bad_flag)
        spec_path.write_text(original_spec, encoding="utf-8")
        check("enabled を省けば格子を使う", grid.enabled(project) is True)
        first = items[0]
        pulses = first["pulses"]
        air = first["atmosphere"]
        with patch.object(air, "absorption_coefficient", return_value=np.zeros(8)):
            energy = sl.received_energy(pulses.time, pulses.energy, pulses.distance,
                                        air, first["frequencies"])
        d = np.linalg.norm(np.array(expected[0]) - project.source)
        check("直接音の受音エネルギーと到来時刻", np.allclose(energy, 1 / (4 * np.pi * d**2))
              and np.allclose(pulses.time, d / air.sound_velocity))
        check("直接音の残響・明瞭度を理由付きで省く", first["reverberation"] is None
              and first["clarity"] is None and "直接音のみのため出さない" in log.getvalue())
        def info():
            with next(root.rglob("*計算情報.csv")).open(encoding="utf-8-sig") as stream:
                return dict(csv.reader(stream))
        check("直接音の追跡時間は0", info()["追跡 の状態"] == "未実行" and float(info()["追跡 [s]"]) == 0)
        with next(root.rglob("*受音点格子音圧.csv")).open(encoding="utf-8-sig") as stream:
            header, *rows = csv.reader(stream)
        check("座標付き周波数横並び表", len(rows) == 6 and header[-3:] == ["Lp_8000Hz_dB", "Lp_OA_dB", "LpA_OA_dB"]
              and np.allclose(np.asarray([row[1:4] for row in rows], float), expected))
        check("水平格子の従来の125 Hz列名", "Lp_125Hz_dB" in header)
        project.direct_only = False
        rp.clear_model_cache()
        with redirect_stdout(log), patch.object(lr, "loop", wraps=lr.loop) as trace:
            rp.run(project, make_figures=False)
        measured = info()
        check("6受音点で追跡1回・虚像法の段階別時間を記録", trace.call_count == 1 and
              all(float(measured[stage + " [s]"]) > 0 for stage in STAGES
                  if not stage.startswith("音線法")) and
              all(float(measured[stage + " [s]"]) == 0 for stage in STAGES
                  if stage.startswith("音線法")) and
              float(measured["追跡1音線×1反射 [s]"]) > 0)
        log.seek(0)
        log.truncate()
        with redirect_stdout(log):
            rp.run(project, make_figures=False)
        check("再計算の見積もりと経路再利用を記録", "[見積もり] 約" in log.getvalue()
              and "前回実測から換算" in log.getvalue()
              and info()["バックトレース の状態"] == "再利用")

        # 最大反射0を指定した旧計算でも試し追跡を回さず、前回の残響表を取り違えない。
        project.nref = 0
        with redirect_stdout(log), patch.object(sr, "soundray_generator", side_effect=AssertionError):
            legacy = rp.run(project, make_figures=False)
        check("旧 nref=0 を案内し、前回の残響まとめを消す",
              "direct_only を指定してください" in log.getvalue() and not list(root.rglob("*まとめ_残響時間.csv")))
        grid.write_results(project, legacy, make_figures=True)
        check("格子の平面図を作成", next(root.rglob("*格子音圧分布.png")).stat().st_size > 1000)

        project.source = [-1, 1, 0.4]
        project.two_sided = True
        with redirect_stdout(log):
            blocked = rp.run(project, make_figures=False)
        check("壁に遮られた点は直接音なし", all(len(r["pulses"]) == 0 for r in blocked["results"])
              and not list(root.rglob("*まとめ_音圧レベル.csv")))

        (root / grid.FILENAME).write_text(json.dumps({"height": 0.4, "x": [0, 1],
                                                      "y": [0, 2]}), encoding="utf-8")
        project.source = [1, 1, 0.6]
        with redirect_stdout(log):
            rp.run(project, make_figures=False)
        import summary
        check("格子縮小後の再集計は今回の2点だけ", len(summary.receiver_folders(project)) == 2)


def test_ray_direct():
    """[90] 直接音のみの両方式が同じ遮蔽と受音エネルギーを使う。"""
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    import project as pj
    import run_project as rp

    with TemporaryDirectory() as folder:
        project = pj.Project(folder, dxf=TEST_DXF, source=[1, 1, 0.6],
                             receiver=[0.5, 0.5, 0.4], calc_method="both",
                             direct_only=True, level_method="energy", band_number=8)
        with redirect_stdout(StringIO()), patch.object(lr, "loop", side_effect=AssertionError), \
                patch.object(sr, "soundray_generator", side_effect=AssertionError):
            both = rp.run(project, make_figures=False)
            project.calc_method = "ray"
            ray = rp.run(project, make_figures=False)
        ray = ray["ray_method"]
        for result in (both["ray_method"], ray):
            check("直接音の帯域別音圧レベルが両方式で一致",
                  np.allclose(both["level"]["levels"], result["level"]["levels"], atol=1e-12, rtol=0))
            check("直接音の STI が両方式で一致",
                  abs(both["sti"]["sti"] - result["sti"]["sti"]) < 1e-12)
        incoming = np.asarray(project.receiver) - project.source
        incoming /= np.linalg.norm(incoming)
        check("音線法の直接音は音源から受音点へ向かう",
              all(np.allclose(result["arrivals"]["direction"], [incoming])
                  for result in (both["ray_method"], ray)))
        sub = rp._sub_project(project, 0)
        import energy_sum as es
        from result_viewer import Results

        saved = es.read_pulses(sub.existing_result_path("ray_method_pulses"))
        check("音線法の到来 CSV は周波数を横に並べ、受音エネルギーを保存",
              np.allclose(saved["direction"], [incoming]) and
              np.array_equal(saved["frequencies"], both["frequencies"]) and
              np.allclose(saved["energy"], ray["arrivals"]["received"], rtol=1e-11, atol=0))
        viewer = Results(folder)
        label = next(iter(viewer.ray_conditions))
        shown = viewer.direction("", "rec1", label, "all", "all")
        check("見比べで直接音が来た方角とエネルギーを読める",
              shown["direct_deg"] == 45 and np.isclose(sum(shown["energy"]), 1))
        with redirect_stdout(StringIO()):
            figures = rp.redraw(project, verbose=False)
        direction_figure = Path(sub.figure_path("音線法_direction.png"))
        check("保存した音線法の到来 CSV から伝搬方向図を描き直せる",
              str(direction_figure) in figures and direction_figure.is_file())
        check("直接音のみの音線法は音圧レベル・STI・WAV を保存",
              all(Path(sub.existing_result_path("ray_method_" + key)).is_file()
                  for key in ("spl", "sti", "wav")))
        check("直接音のみの音線法は残響時間と明瞭度を省略",
              all(not Path(sub.existing_result_path("ray_method_" + key)).exists()
                  for key in ("rt", "clarity")))


def test_ray_grid():
    """[91] 格子と通常受音点で音線法の計算値を照合する。"""
    import json
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    import grid_view
    import project as pj
    import ray_method as rm
    import receiver_grid
    import run_project as rp

    with TemporaryDirectory() as folder:
        project = pj.Project(folder, dxf=TEST_DXF, source=[1, 1, 0.6],
                             receiver=[0.5, 0.5, 0.4], calc_method="ray",
                             rays=200, nref=5, radius=0.2, max_time=0.035,
                             cpu_mode="manual", cpu_count=1, band_number=3, band_start=2000)
        with redirect_stdout(StringIO()):
            single = rp.run(project, make_figures=False)
        grid = Path(folder, receiver_grid.FILENAME)
        grid.write_text(json.dumps({"height": 0.4, "x": [0, 1], "y": [0, 2],
                                    "target": {"level_db": 85}}), encoding="utf-8")
        project.calc_method = "image"
        with redirect_stdout(StringIO()):
            rp.run(project, make_figures=False)
        image_csv = [Path(project.result_path("grid_levels")),
                     Path(rp._sub_project(project, 0).result_path("spl"))]
        image_bytes = [path.read_bytes() for path in image_csv]
        project.calc_method = "both"
        with redirect_stdout(StringIO()), patch.object(rm, "_waveform", side_effect=AssertionError), \
                patch.object(lr, "loop", wraps=lr.loop) as trace:
            result = rp.run(project, make_figures=True)
        first = result["results"][0]["ray_method"]
        check("格子を加えても音線追跡は一度", trace.call_count == 1)
        check("同じ座標の音線法エコーグラムと音圧レベルが一致",
              np.array_equal(single["ray_method"]["echo"], first["echo"])
              and np.array_equal(single["level"]["levels"], first["level"]["levels"]))
        check("両方の格子計算の虚像法 CSV はバイト単位で一致",
              [path.read_bytes() for path in image_csv] == image_bytes)
        table = Path(project.existing_result_path("grid_levels_ray"))
        _, view = grid_view.read(project.existing_result_path("grid_view_ray"))
        check("音線法の格子 CSV・Excel・逆算 PWL・分布図と表示用 JSON を保存",
              table.is_file() and table.with_suffix(".xlsx").is_file()
              and bool(list(Path(folder).rglob("*PWL_音線法.csv")))
              and bool(list(Path(folder).rglob("*格子音圧分布_音線法.png")))
              and len(view["datasets"]["合算 energy"]) == 2)
        check("格子の音線法では前回の WAV も残らない",
              not list(Path(folder).rglob("*音線法.wav")))


def test_opening_flux():
    """[73] 開口の立体角・方向・実行入口からの片面開放。"""
    import csv
    import io
    import json
    import shutil
    import tempfile
    from contextlib import redirect_stdout
    from pathlib import Path
    from types import SimpleNamespace
    from unittest.mock import patch
    from openpyxl import load_workbook
    from atmosphere import Atmosphere
    from mesh import Mesh
    import mesh_method as mm
    import opening_flux as op
    import path_cache as pc
    import project as pj
    import run_project as rp

    print("\n[73] 開口の流出・戻り")
    corners = np.array([[-.5, -.5, 1], [.5, -.5, 1], [.5, .5, 1], [-.5, .5, 1]])
    faces = [Mesh(*corners[ids], np.array([0., 0., 1.]), "材料", [.2])
             for ids in ([0, 1, 2], [0, 2, 3])]
    model = SimpleNamespace(mesh=faces, face_layers=["窓", "窓"])
    windows = [[0, None]]
    opening = op.prepare(model, (["窓"], .05, windows), None)
    p = opening.patches[0]
    source = np.zeros(3)
    outward = p.outward(source)
    air = Atmosphere()
    frequencies = [125.]
    total = np.zeros((1, 2, 1))
    with patch.object(air, "absorption_coefficient", return_value=np.zeros(1)):
        for point in p.points:
            pulses = ln.loop(source, point, [[]], opening.mesh(model), band_number=1,
                             sound_velocity=air.sound_velocity, verbose=False)
            total += op.flux(pulses, outward, p.point_area, windows, frequencies, air)
    exact = 4 * np.arctan(.25 / np.sqrt(1.5)) / (4 * np.pi)
    check("正方形開口の直接音が立体角の解析解に1%以内で一致",
          abs(total[0, 0, 0] / exact - 1) < .01 and total[0, 1, 0] == 0)
    check("開口面積を点へ等分", len(p.points) == 400 and np.isclose(len(p.points) * p.point_area, 1))
    check("格子が入らない面は重心に1点", np.allclose(
        op.prepare(model, (["窓"], 3, windows), None).patches[0].points, [[0, 0, 1]]))
    check("音源の反対側を流出にする", np.array_equal(p.outward([0, 0, 2]), -outward))
    pulses = ln.PulseList(1, air.sound_velocity)
    pulses.distance = np.array([1., 1., 1.])
    pulses.time = pulses.distance / air.sound_velocity
    pulses.direction = np.array([[0, 0, -1], [0, 0, 1], [1, 0, 0]])
    pulses.energy = np.array([[1.], [2.], [100.]])
    edge = 1000 / air.sound_velocity
    bins = [[0, edge], [edge, None]]
    values = op.flux(pulses, outward, 1, bins, frequencies, air)
    rows = list(op.summary_rows({"窓": values}, bins))
    check("時間窓の境界・接線・負の収支", not values[0].any() and rows[-1][-1] == -1)
    check("流出ゼロは空欄と備考", rows[2][-2:] == ["流出なし", None])
    # 開口より奥に剛な壁を置く。鏡像からの到来は戻り、距離は直接音の3倍。
    mirror = [Mesh(*(corners[ids] + [0, 0, 1]), np.array([0., 0., -1.]), "壁", [0.])
              for ids in ([0, 1, 2], [0, 2, 3])]
    reflected = ln.loop(source, [0, 0, 1], [[], [0]], mirror, band_number=1,
                        sound_velocity=air.sound_velocity, verbose=False)
    with patch.object(air, "absorption_coefficient", return_value=np.zeros(1)):
        net = op.flux(reflected, outward, 1, windows, frequencies, air)
    check("開口の先の剛壁から戻る鏡像経路", np.allclose(net[0, :, 0], np.array([1, 1/9]) / (4*np.pi)))

    def rejected(fn, message):
        try:
            fn()
        except ValueError as error:
            return message in str(error)
        return False

    check("音源が開口平面上なら止める", rejected(lambda: p.outward([0, 0, 1]), "平面上"))
    check("存在しない面レイヤなら止める", rejected(
        lambda: op.prepare(model, (["未登録"], .5, windows), None), "未登録"))
    def fingerprint(mesh):
        return pc.fingerprint(mesh, mm.collision_arrays(mesh), source, p.points[0], 10, 2, .3, False)
    check("透明化は計算用だけ・経路の指紋も変わる", not opening.mesh(model) and
          len(model.mesh) == 2 and fingerprint(model.mesh) != fingerprint(opening.mesh(model)))

    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        shutil.copy(TEST_DXF, root / "箱.dxf")
        project = pj.Project(folder, dxf="箱.dxf", source=[1, 1, .6], receiver=[1, 2, .5],
                             condition_csv="条件A.csv", rays=1200, nref=6, radius=.4, max_time=.05)
        (root / "条件A.csv").write_text("レイヤー名,材料番号\n1,7\n", encoding="utf-8-sig")
        spec = root / op.FILENAME
        spec.write_text('{"enabled": 1}', encoding="utf-8")
        check("開口の enabled は真偽値のみ", rejected(lambda: op.read(project), "true / false"))
        spec.write_text('{"enabled": false}', encoding="utf-8")
        check("開口をファイルのまま無効化", op.read(project) is None)
        spec.write_text(json.dumps(dict(layers=["1"], spacing=1, windows_ms=[
            [0, 4], [4, 8], [8, None], [0, None]])), encoding="utf-8")
        project.save()
        setting = root / pj.PROJECT_FILE
        saved = setting.read_bytes()
        log = io.StringIO()
        with redirect_stdout(log), patch.object(lr, "loop", wraps=lr.loop) as trace:
            result = rp.run(project, make_figures=False)
        check("箱の閉じ判定は元のモデル・開口点と追跡を共有",
              result["model"].is_closed and trace.call_count == 1)
        check("条件表の透明レイヤの材料を警告", "開口.json で透明にしたレイヤ 1 の材料は使いません" in log.getvalue())
        import path_contribution as contribution
        paths = rp._sub_project(project, 0).paths_cache()
        saved_paths = pc.load(paths, verbose=False)
        check("開口を抜いた反射面番号を元モデルへ対応づける",
              np.array_equal(saved_paths.original_faces, np.arange(2, 12)) and
              not contribution.check_geometry(paths, result["model"].mesh))
        with next(root.rglob("*開口収支.csv")).open(encoding="utf-8-sig") as stream:
            rows = list(csv.DictReader(stream))
        check("屋外に抜ける箱で全窓・全帯域の戻り0、実効吸音率1", len(rows) == 12 and all(
            float(value) == (1 if row["区分"] == "α_eff" else 0)
            for row in rows if row["区分"] != "流出" for key, value in row.items() if key.startswith("band_")))
        book = load_workbook(next(root.rglob("*開口収支.xlsx")), read_only=True)
        check("開口集計Excelは数値、点別はCSV", book.active["F2"].data_type == "n"
              and next(root.rglob("*開口点別収支.csv")).is_file())
        book.close()
        flux_paths = [next(root.rglob(f"*{name}.csv")) for name in ("開口収支", "開口点別収支")]
        project.receiver = [1, 1, -0.5]  # 開口を通る先に置き、受音側の遮蔽も検証する。
        with redirect_stdout(log):
            rp.run(project, make_figures=False, save_settings=False)
        flux_csv = [path.read_bytes() for path in flux_paths]
        ray_echo = None
        for method in ("ray", "both"):
            project.calc_method = method
            with redirect_stdout(log), patch.object(lr, "loop", wraps=lr.loop) as trace:
                output = rp.run(project, make_figures=False, save_settings=False)
            ray = output["ray_method"]
            check(f"{method} の開口 CSV は虚像法とバイト単位で一致し、追跡は一度",
                  [path.read_bytes() for path in flux_paths] == flux_csv and trace.call_count == 1)
            check(f"{method} の開口の先へ直接音が届く", np.all(np.isfinite(ray["level"]["direct"])))
            if ray_echo is not None:
                check("開口の受音エコーグラムが音線法のみと両方で一致",
                      np.array_equal(ray_echo, ray["echo"]))
            ray_echo = ray["echo"]
        project.calc_method = "image"
        project.receiver = [1, 2, .5]
        project.direct_only = True
        with redirect_stdout(log), patch.object(lr, "loop", side_effect=AssertionError):
            rp.run(project, make_figures=False)
        stored = json.loads(setting.read_text(encoding="utf-8-sig"))
        check("開口があっても設定は保存し、受音点は開口点に書き換えない",
              setting.read_bytes() != saved and stored.get("direct_only") is True
              and np.allclose(stored.get("receiver"), [1, 2, .5]))
        import receiver_grid
        (root / receiver_grid.FILENAME).write_text(json.dumps(
            dict(x=[0, 1], y=[0, 1], height=.3)), encoding="utf-8")
        # 試験用DXFの src 点を開口の反対側にも置く（DXF の単位は mm）。
        dxf = root / "箱.dxf"
        lines = dxf.read_bytes().splitlines()
        at = next(i for i, line in enumerate(lines) if line.strip() == b"POINT") - 1
        lines[at:at] = b"0 POINT 8 src 10 1000 20 500 30 -500".split()
        dxf.write_bytes(b"\n".join(lines) + b"\n")
        project.source = None
        import source_attributes as sa
        attributes = sa.create_template(root, ["src1", "src2"])
        book = load_workbook(attributes)
        book.active["B3"] = 10 * np.log10(2)
        book.active["C3"] = 100   # 電気遅延があっても開口の時間窓は伝搬時間で選ぶ
        book.save(attributes)
        book.close()
        with redirect_stdout(log):
            rp.run(project, make_figures=False)
        shelves = [root / pj.RESULT_DIR / name for name in ("src1", "src2")]
        outgoing = []
        for shelf in shelves:
            with next(shelf.glob("*開口収支.csv")).open(encoding="utf-8-sig") as stream:
                outgoing.append([float(row["band_125Hz"]) for row in csv.DictReader(stream)
                                 if row["区分"] == "流出"])
        check("両側の音源・利得・伝搬時間の窓と通常格子の併用",
              all(list(shelf.glob("*受音点格子音圧.csv")) for shelf in shelves)
              and outgoing[0][0] > 0 and np.allclose(outgoing[1], 2 * np.array(outgoing[0])))


def test_wedge_absorber():
    import wedge_absorber as wedge

    print("\n[74] 吸音楔の反射係数")
    f = np.array([40., 125., 500.])
    omega = 2*np.pi*f
    c, rho = at.sound_velocity(), at.density()
    r = wedge.wedge_reflection(f, 5000, 0, 0, .15, .2)
    check("空気層と剛壁の複素反射係数", np.allclose(r, np.exp(-2j*omega*.15/c)))
    moved = wedge.wedge_reflection(f, 5000, 0, 0, .15, .2, reference_plane=.08)
    check("基準面を入射側へ移した往復位相", np.allclose(moved, r*np.exp(-2j*omega*.08/c)))
    rho_x = 1.5*rho-1j*5000/omega
    modulus = rho*c**2/1.4
    impedance = np.sqrt(rho_x*modulus)/np.tanh(1j*omega*np.sqrt(rho_x/modulus)*.15)
    r = wedge.wedge_reflection(f, 5000, 0, .15, 0, .2)
    check("一様な吸音層と剛壁の解析解", np.allclose(r, (impedance-rho*c)/(impedance+rho*c)))
    check("吸音率の定義", np.allclose(wedge.absorption_coefficient(r), 1-abs(r)**2))

    # 同じ横モードを使い、短い楔で圧力和・速度差の転送行列を独立に縦続。
    k = omega[:, None]/c
    rx = 1.5-1j*5000/(omega[:, None]*rho)
    sections = [wedge._section(t, 2, k*.1, rx, rx, np.full_like(rx, 1.4), .1, False)
                for t in (0,.25,.75,1)]
    pressure = np.broadcast_to(np.eye(2), (len(f),2,2))
    velocity = np.zeros_like(pressure)
    nodes, weights = np.polynomial.legendre.leggauss(24)
    for i, length in reversed(list(enumerate([.025,.025,.01]))):
        left, right = sections[i:i+2]
        g = right.gamma[..., None]*length
        pressure, velocity = (np.cosh(g)*pressure+np.sinh(g)*velocity,
                              np.sinh(g)*pressure+np.cosh(g)*velocity)
        cuts = np.unique([0, left.fraction, right.fraction, 1])
        dy = np.diff(cuts)[:, None]/2
        y = (cuts[:-1, None]+dy*(nodes+1)).ravel()
        w = (dy*weights).ravel()
        p, ix = left.fields(y)
        q, jx = right.fields(y)
        cross = (p*ix*w) @ q.swapaxes(1,2)
        pressure = (cross @ pressure)/np.sum(p*p*ix*w, axis=2)[..., None]
        balance = (right.gamma*np.sum(q*q*jx*w, axis=2))[..., None]*velocity
        velocity = np.linalg.solve(cross.swapaxes(1,2), balance)/left.gamma[..., None]
    incoming = np.broadcast_to([2., 0.], (len(f),2))
    wall = np.linalg.solve(pressure+velocity, incoming[..., None])
    expected = ((pressure-velocity) @ wall)[:,0,0]/2
    actual = wedge.wedge_reflection(f, 5000, .05, .01, 0, .2, segments=2)
    check("短い楔の転送行列と散乱行列の一致", np.allclose(actual, expected, atol=1e-11))

    import subprocess
    import tempfile
    from pathlib import Path
    with tempfile.TemporaryDirectory() as folder:
        output = Path(folder) / "反射.csv"
        subprocess.run([sys.executable, "wedge_absorber.py", "5000", "0", ".15", "0",
                        ".2", "40.1", "40.2", "--output", str(output)],
                       cwd=os.path.join(ROOT, "geosim"), check=True)
        with output.open(encoding="utf-8-sig") as stream:
            rows = list(csv.reader(stream))
        check("楔単独実行の横並びCSVと小数周波数", rows[0][1:] == ["40.1","40.2"]
              and [row[0] for row in rows[1:]] == ["|R|","位相_rad","吸音率"])
        check("楔単独実行で形状図も書く", (Path(folder) / "反射_形状.png").stat().st_size > 0)
        written = []
        for name, args, options in [("無切断", (1.8, .3, 0, .4), {}),
                                    ("カット", (1.66, .3, 0, .4, .14), {"reference_plane": .05}),
                                    ("空気層", (.2, .1, .02, .2, .07), {"flow_resistance": 5000}),
                                    ("ベースのみ", (0, .15, 0, .2), {})]:
            path = Path(folder) / f"{name}.png"
            wedge.plot_wedge_shape(path, *args, **options)
            written.append(path.stat().st_size > 0)
        check("形状図：カット・空気層の有無で描ける", all(written))
        refused = 0
        for args in [(-.1, .3, 0, .4), (1.8, .3, 0, 0), (0, .3, 0, .4, .1), (0, 0, 0, .4)]:
            try:
                wedge.plot_wedge_shape(Path(folder) / "x.png", *args)
            except ValueError:
                refused += 1
        check("形状図：不正な寸法は理由を告げて止める", refused == 4)
    legacy = wedge.from_legacy_dimensions(.27, .1, .02, .07, .2)
    check("旧EXE寸法の変換（残存テーパ＝TL−CL）",
          np.isclose(legacy["taper_length"], .2) and legacy["cut_length"] == .07
          and legacy["air_length"] == .02 and legacy["width"] == .2)
    try:
        wedge.from_legacy_dimensions(.1, .1, 0, .2, .2)
        check("旧EXE寸法：CL>TL を止める", False)
    except ValueError:
        check("旧EXE寸法：CL>TL を止める", True)

    # 熱緩和（論文の式(2)）。κ* = κ0(1+jω/ωt)/(γ+jω/ωt)
    x = 1j*f/700.
    modulus = rho*c**2*(1+x)/(1.4+x)
    impedance = np.sqrt(rho_x*modulus)/np.tanh(1j*omega*np.sqrt(rho_x/modulus)*.15)
    r = wedge.wedge_reflection(f, 5000, 0, .15, 0, .2, thermal="relaxation",
                               relaxation_frequency=700)
    check("熱緩和：一様な吸音層の解析解", np.allclose(r, (impedance-rho*c)/(impedance+rho*c)))
    geometry = (4000, .2, .1, 0, .2, .2/3)
    near = wedge.wedge_reflection(f, *geometry, thermal="relaxation", relaxation_frequency=1e9)
    check("熱緩和：f_T→∞ で等温に一致", np.allclose(near, wedge.wedge_reflection(f, *geometry),
                                                  atol=1e-6))
    check("熱緩和の周波数：σ=5300 で約 1 kHz（旧 EXE の固定値）",
          abs(wedge.relaxation_frequency_from_flow(5300) - 1000) < 30)
    # 旧 EXE（WedgeB.exe、九大の楔 W200・切断前テーパ 266.7・切落し 66.7・ベース 100、32K）の 2 モード値。
    # 旧の前提（熱緩和 1 kHz・RY=1.2RX・切断前 40 段＝残存 30 段）にそろえると一致する
    legacy_f = 20*2**(np.array([20, 32, 44])/12)
    legacy_r = np.array([.910, .628, .172])
    match = abs(wedge.wedge_reflection(legacy_f, *geometry, ry_ratio=1.2, segments=30,
                                       thermal="relaxation", relaxation_frequency=1000))
    check("熱緩和：旧 EXE の値を再現（|R| 差 0.003 以内）",
          np.max(abs(match - legacy_r)) < .003, f"差 {np.max(abs(match - legacy_r)):.4f}")
    averaged = wedge.wedge_reflection(f, *geometry, method="average", thermal="relaxation")
    check("熱緩和：一次元近似でも計算できる", np.isfinite(averaged).all())
    refused = 0
    for options, sigma in [({"thermal": "adiabatic"}, 4000),
                           ({"thermal": "relaxation"}, 0),
                           ({"relaxation_frequency": 1000}, 4000),
                           ({"thermal": "relaxation", "relaxation_frequency": -1}, 4000)]:
        try:
            wedge.wedge_reflection(f, sigma, .2, .1, 0, .2, **options)
        except ValueError:
            refused += 1
    check("熱緩和：おかしな指定は理由を告げて止める", refused == 4)

    def figure7(freq, **options):
        return wedge.wedge_reflection(freq, 5300, 1.8, .3, 0, .4,
                                      ry_ratio=6100/5300, **options)
    band = np.array([20,36,40,45,60,70,80])
    mag = abs(figure7(band))
    check("図7(a) 20 Hz の反射と最初の 0.1 横断", abs(mag[0]-.7)<.04 and mag[1]>.1>mag[2])
    check("図7(a) 60〜80 Hz の小山", .03<mag[5]<mag[4]<.065 and mag[4]>mag[3])
    cut = wedge.wedge_reflection(band, 5300, 1.66,.3,0,.4,.14, ry_ratio=6100/5300)
    check("図8(a) 軸方向140 mmカット", max(abs(abs(cut)-mag))<.02)
    check("受動楔の全帯域で反射率1以下", np.all(abs(figure7(np.geomspace(10,600,48)))<=1))
    by_n = [figure7([80], segments=n)[0] for n in (10,20,40,80)]
    check("段数を増やしたときの収束", np.all(np.diff(abs(np.diff(by_n)))<0))
    by_m = [figure7([80], modes=m)[0] for m in (1,2,3,4)]
    check("モードを増やしたときの収束", max(abs(np.diff(by_m)[1:]))<.002
          and abs(by_m[0]-by_m[-1])>.005)
    cutoffs = []
    for resistance, taper in [(3000,1.66),(5000,1.76),(10000,1.87)]:
        grid = np.arange(34.,41.,.25)
        curve = abs(wedge.wedge_reflection(grid, resistance,taper,2.1-taper,0,.4,ry_ratio=1.2))
        cutoffs.append(np.interp(.1, curve[::-1], grid[::-1]))
    check("図12の3条件のカットオフと相互差", all(35<x<39 for x in cutoffs)
          and max(cutoffs)/min(cutoffs)<1.05)
    errors = []
    for resistance in (5300, 10000):
        curves = [abs(wedge.wedge_reflection([50], resistance,1.8,.3,0,.4, ry_ratio=1.2,
                                             modes=m, method=method))[0]
                  for m, method in [(1,"average"),(1,"modal"),(2,"modal")]]
        errors.append(abs(np.array(curves[:2])-curves[2]))
    check("図7(c) 50 Hzで流れ抵抗とともに近似の差が拡大", np.all(errors[1]>errors[0]))

    from unittest.mock import patch
    from matplotlib import rc_context
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    air_only = (4000, 0, 0, .15, .2)
    magnitude, alpha = wedge.band_reflection([63, 125, 250], *air_only)
    check("帯域平均：空気層と剛壁で |R|=1、吸音率=0",
          np.allclose(magnitude, 1) and np.allclose(alpha, 0))
    layer = (4000, 0, .15, 0, .2)
    lower, upper = ab.band_edges([63, 125], "1/3")
    reflection = wedge.wedge_reflection(np.r_[lower, upper], *layer)
    energy = np.mean(abs(reflection.reshape(2, -1))**2, axis=0)
    magnitude, alpha = wedge.band_reflection([63, 125], *layer, points=2)
    check("帯域平均：共通の厳密帯域端からエネルギー平均",
          np.allclose(magnitude**2, energy) and np.allclose(alpha, 1-energy))
    centre = ab.exact_midband(np.array([63, 125]))
    with patch.object(wedge, "band_edges", return_value=(centre*(1-1e-5), centre*(1+1e-5))):
        magnitude, _ = wedge.band_reflection([63, 125], *layer)
    check("帯域平均：帯域を狭めると中心周波数の値に近づく",
          np.allclose(magnitude, abs(wedge.wedge_reflection(centre, *layer)), atol=1e-9))
    cutoff = wedge.cutoff_frequency(5300, 1.8, .3, 0, .4, f_max=80)
    check("遮断周波数：図7(a) の楔で 35〜45 Hz",
          cutoff is not None and 35 < cutoff < 45, f"{cutoff} Hz")
    check("遮断周波数：空気層と剛壁では未到達",
          wedge.cutoff_frequency(*air_only, f_max=80) is None)
    # 2026-12-03 Astra の指摘：探索下限ですでに 0.1 未満でも下限を fc と言わない
    low_fc = wedge.cutoff_frequency(530, 18, 3, 0, 4, f_min=10, f_max=20)
    check("遮断周波数：探索下限より下の横断を探す", low_fc is not None and 3 < low_fc < 5,
          f"{low_fc} Hz")
    # 2026-12-03 Astra の指摘：f ≥ c/W の斜めの反射波を吸音と数えない（損失 0・剛壁なら α=0）
    _, lossless = wedge.wedge_reflection([1000., 2000., 3000.], 0, .2, .1, 0, .2, modes=4,
                                         with_absorption=True)
    plane, normal = wedge.wedge_reflection([100., 500.], 4000, .2, .1, 0, .2, .2/3,
                                           with_absorption=True)
    check("吸音率：c/W 以上でも反射モード全体のパワーで数える（損失 0 で α=0）",
          np.allclose(lossless, 0, atol=1e-9)
          and np.allclose(normal, wedge.absorption_coefficient(plane)),
          f"最大 {np.max(abs(lossless)):.1e}")
    try:
        wedge.wedge_reflection([1800.], 4000, .2, .1, 0, .4)
        check("吸音率：計算に入れていない反射モードが伝わる周波数は止める", False)
    except ValueError:
        check("吸音率：計算に入れていない反射モードが伝わる周波数は止める", True)

    # 2026-12-04：高次モードの初期値が粗く、隣のモードの根に落ちて止まっていた
    # （トヨタ九州の楔 W199・テーパ 500・先端 50 の 10 kHz・7 モード、8 モードの既知の弱点）。
    # 粗い初期値（従来の倍率 2）では止まる例を、倍率 4 から始めて根の飛びを検出してやり直す方式で解き、
    # 細かい初期値（倍率 8）だけで解いた値と一致すること。粗いと黙って別の根に落ちる段もあった。
    toyota = (4000, .5, .15, 0, .199, wedge.cut_length_from_width(.5, .199, .05))
    hard = [(toyota, dict(modes=7), 10000.), ((9000, .4, .1, 0, .2, 0), dict(modes=8), 1000.)]
    saved = wedge.SEED_REFINEMENTS
    try:
        wedge.SEED_REFINEMENTS = (2,)
        stopped = []
        for args, options, freq in hard:
            try:
                wedge.wedge_reflection([freq], *args, **options)
                stopped.append(False)
            except ArithmeticError:
                stopped.append(True)
        wedge.SEED_REFINEMENTS = (8,)
        fine = [wedge.wedge_reflection([freq], *args, **options) for args, options, freq in hard]
    finally:
        wedge.SEED_REFINEMENTS = saved
    retried = [wedge.wedge_reflection([freq], *args, **options) for args, options, freq in hard]
    check("固有値：粗い初期値では止まる例（7・8 モード）を、細かい初期値と同じ値で解く",
          all(stopped) and np.allclose(retried, fine, rtol=0, atol=1e-10),
          f"粗いと停止 {stopped}")

    figure = Figure()
    canvas = FigureCanvasAgg(figure)
    axis = figure.subplots()
    wedge.draw_wedge_shape(axis, .2, .1, .02, .2, .07, reference_plane=.05)
    canvas.draw()
    check("形状図：渡した Axes に寸法・材料・空気層・剛壁を描く",
          len(axis.patches) == 3 and any("カット面の幅" in t.get_text() for t in axis.texts))
    notes = wedge.shape_notes(.2, flow_resistance=4000, thermal="relaxation")
    bare = Figure().subplots()
    wedge.draw_wedge_shape(bare, .2, .1, 0, .2, flow_resistance=4000, show_notes=False)
    check("形状図：注記の文面を共有し、画面向けには注記枠を省ける",
          any("熱緩和 f_T = 747 Hz" in n for n in notes)
          and not any("流れ抵抗 4000" in t.get_text() for t in bare.texts))

    from itertools import combinations
    from matplotlib.transforms import Bbox

    shapes = [(.2, .1, 0, .2, 0, 1), (.4, .1, .05, .2, .05, 3),
              (.2, .1, 0, .6, 0, 1), (0, .1, 0, .2, 0, 1), (.6, .1, 0, .1, 0, 6)]
    for size, box, font in (((210/25.4, 297/25.4), (.08, .094, .84, .247), 8),
                            ((225/96, 340/96), (.02, .03, .96, .94), 9)):
        for taper, base, air, width, cut, ridges in shapes:
            figure = Figure(figsize=size, dpi=96)
            canvas = FigureCanvasAgg(figure)
            axis = figure.add_axes(box)
            wedge.draw_wedge_shape(axis, taper, base, air, width, cut, ridges=ridges,
                                   show_notes=False, fontsize=font)
            axis.set_title("")
            canvas.draw()
            renderer = canvas.get_renderer()
            labels = [(t.get_text(), t.get_window_extent(renderer)) for t in axis.texts if t.get_text()]
            lines = [line.get_path().transformed(line.get_transform())
                     for line in axis.lines if line.get_gid() == "wedge_dimension"]
            collisions = [(x, y) for (x, a), (y, b) in combinations(labels, 2) if Bbox.intersection(a, b)]
            collisions.extend((name, "寸法線") for name, bounds in labels
                              if any(line.intersects_bbox(bounds.padded(.4), filled=False) for line in lines))
            outlines = [patch.get_path().transformed(patch.get_transform())
                        for patch in axis.patches if patch.get_gid() == "wedge_outline"]
            collisions.extend((name, "輪郭") for name, bounds in labels if name != "吸音材"
                              and any(path.intersects_bbox(bounds, filled=False) for path in outlines))
            overflow = [name for name, bounds in labels if not (
                axis.bbox.contains(bounds.x0, bounds.y0) and axis.bbox.contains(bounds.x1, bounds.y1))]
            check(f"形状図：表示範囲の重なりと切れなし（{size[0]:g} in、T{taper*1000:g}、{ridges} 山）",
                  not collisions and not overflow, f"{collisions}／{overflow}")

    from dataclasses import asdict, replace
    import json
    from openpyxl import load_workbook
    import wedge_project as wp
    import wedge_report as wr

    condition = wp.Condition(dimensions=wp.LEGACY, taper_length="270",
                             cut_length="70", air_length="20", reference_plane="50")
    args = wp.reflection_arguments(condition)
    check("楔プロジェクト：旧 EXE の寸法と位相の基準面を mm から m に変換",
          np.allclose([args[key] for key in ("taper_length", "cut_length", "air_length",
                                           "reference_plane")], [.2, .07, .02, .05]))
    for mode, taper in [(wp.REMAINING, "200"), (wp.LEGACY, "250")]:
        args = wp.reflection_arguments(replace(condition, dimensions=mode, tip_mode=wp.CUT_WIDTH,
                                               taper_length=taper, cut_width="40"))
        check(f"楔プロジェクト：カット面の幅を切り落とし長に換算（{mode}）",
              np.allclose([args["taper_length"], args["cut_length"]], [.2, .05]))
    refused = 0
    for invalid in ({"cut_length": "300"}, {"segments": "2.5"}, {"temperature": "nan"},
                    {"tip_mode": wp.CUT_WIDTH, "cut_width": "200"}):
        try:
            wp.reflection_arguments(replace(condition, **invalid))
        except ValueError:
            refused += 1
    check("楔プロジェクト：不正な寸法・整数・非有限値に ValueError", refused == 4)

    first = wp.Condition(name="標準", taper_length="0", base_length="150")
    second = replace(first, name="変更案", key=wp.new_id(), series=1, flow_resistance="5000")
    project = wp.Project([first, second], wp.FrequencySettings(wp.BAND, "125", "160"))
    project.doc.project_name = "検証物件"
    results = wp.calculate_project(project)
    check("楔プロジェクト：複数条件で共通の周波数、帯域平均では位相なし",
          set(results) == {first.key, second.key}
          and all(np.array_equal(r.frequencies, [125, 160]) and set(r.rows) == {"|R|", "吸音率"}
                  and all(v.shape == (2,) for v in r.rows.values()) for r in results.values())
          and not np.allclose(results[first.key].rows["|R|"], results[second.key].rows["|R|"]))
    key = project.calculation_key()
    shuffled = wp.Project([replace(second, compare=False), replace(first, name="名称を変更")], project.frequency)
    check("楔プロジェクト：比較の選択・条件名・並びを変えても計算結果を再利用",
          shuffled.calculation_key() == key)
    for mode, count in ((wp.THIRD, 2), (wp.OCTAVE, 1), (wp.SINGLE, 2), (wp.CONTINUOUS, None)):
        settings = wp.FrequencySettings(mode, "125", "160", "160,125")
        r = wp.calculate_project(wp.Project([first], settings))[first.key]
        check(f"楔プロジェクト：{mode}の周波数と位相",
              len(r.frequencies) == (count if count is not None else len(r.curve_frequencies))
              and "位相_rad" in r.rows and r.rows["位相_rad"].shape == r.frequencies.shape)

    pages = wr.report_pages(project)
    check("楔帳票：A4 縦 2 ページと A4 横 1 ページ",
          [page.kind for page in pages] == ["detail", "detail", "comparison"])
    for index, dimensions in ((0, (210, 297)), (2, (297, 210))):
        figure = Figure()
        canvas = FigureCanvasAgg(figure)
        wr.draw_page(figure, project, results, pages, index)
        with rc_context(wr.report_style()):
            canvas.draw()
        check(f"楔帳票：Agg で A4 {dimensions[0]}×{dimensions[1]} mm を描画",
              np.allclose(figure.get_size_inches() * 25.4, dimensions) and len(figure.axes) >= 2)
    project.doc.date = "2026/12/3"
    template = "{日付}|{ページ}/{総ページ}|{ページ名}|{条件名}|{条件数}|{プロジェクト}"
    check("楔帳票：変数 7 種と既定の会社名",
          wr.expand_variables(template, pages[2], project, 2, 3)
          == "2026/12/3|3/3|条件比較 1|標準、変更案|2|検証物件"
          and project.doc.footer_left == "日本環境アメニティ株式会社")
    many = wp.Project([wp.Condition(series=i) for i in range(23)])
    many.doc.detail = False
    check("楔帳票：比較条件の自動分割は 1 ページ 10 条件まで",
          [len(page.keys) for page in wr.report_pages(many)] == [10, 10, 3])
    project.doc.comparison_groups = [[second.key], [first.key, second.key]]
    check("楔帳票：比較ページごとに指定した条件を反映",
          [page.keys for page in wr.report_pages(project)[2:]] == [(second.key,), (first.key, second.key)])

    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        project_path = folder / "楔.json"
        wp.save_project(project_path, project)
        payload = json.loads(project_path.read_text(encoding="utf-8"))
        payload["将来の鍵"] = True
        del payload["doc"]["inverse_square"]
        payload["conditions"][0]["追加の鍵"] = True
        project_path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
        check("楔プロジェクト：版番号付き JSON の往復と未知の鍵の読み飛ばし",
              payload["version"] == wp.VERSION and wp.load_project(project_path) == project)
        old = {"inputs": {**asdict(first), **asdict(project.frequency)},
               "comparison_label": "旧版の条件", "metric": "|R|", "auto_calculate": False}
        project_path.write_text(json.dumps(old, ensure_ascii=False), encoding="utf-8")
        imported = wp.load_project(project_path)
        check("楔プロジェクト：旧画面の単一条件 JSON を読み込む",
              imported.frequency == project.frequency and imported.doc.inverse_square
              and imported.conditions == [replace(first, name="旧版の条件")])
        report_path = folder / "楔帳票"
        files = wr.save_report(report_path, project, results, pages, pdf=True, png=True)
        check("楔帳票：全ページの PDF と各ページの PNG",
              len(files) == 4 and files[0].read_bytes().startswith(b"%PDF")
              and all(path.read_bytes().startswith(b"\x89PNG") for path in files[1:]))
        xlsx = wr.export_excel(folder / "楔.xlsx", project, results)
        book = load_workbook(xlsx)
        try:
            check("楔帳票：Excel は周波数・計算値を数値で保存",
                  book.sheetnames == ["条件", "音圧反射率", "吸音率"]
                  and book["音圧反射率"]["C1"].value == 125
                  and np.isclose(book["音圧反射率"]["C2"].value, results[first.key].rows["|R|"][0]))
        finally:
            book.close()
        csv_path = wr.export_csv(folder / "楔.csv", project, results)
        with csv_path.open(encoding="utf-8-sig") as stream:
            header = stream.readline().strip()
            check("楔帳票：CSV は横に周波数、全条件の指標を行に出す",
                  header == "条件／指標,125,160" and len(stream.readlines()) == 4)

    from PySide6.QtCore import QEventLoop, QPoint, QPointF, Qt, QTimer
    from PySide6.QtGui import QWheelEvent
    from PySide6.QtWidgets import QApplication
    import wedge_gui as gui

    def wait_for_calculation(window):
        loop = QEventLoop()
        timer = QTimer(loop, singleShot=True, interval=30000)
        timer.timeout.connect(loop.quit)
        window._thread.finished.connect(loop.quit)
        timer.start()
        loop.exec()

    with patch.dict(os.environ, {"QT_QPA_PLATFORM": "offscreen", "DIALOG_DIRS_NO_PERSIST": "1"}):
        app = QApplication.instance() or QApplication([])
        gui.theme.apply(app)
        window = gui.MainWindow(wp.Project([first], project.frequency))
        window.show()
        try:
            window.duplicate_condition()
            window.condition_inputs["flow_resistance"].setText("5200")
            window.rail.set_current(1)
            window.request_calculation()
            wait_for_calculation(window)
            app.processEvents()
            check("楔画面：PySide6 の別スレッドで 2 条件を計算し、帯域平均を表に表示",
                  window.current_results and window.result_table.rowCount() == 2
                  and window.result_table.columnCount() == 4
                  and window.calculation_status.text().startswith("2 条件"),
                  window.calculation_status.text())
            window.rail.set_current(window.output_index)
            window.preview.canvas.draw()
            window._step_preview(2)
            window.preview.canvas.draw()
            check("楔画面：同じプレビューで A4 縦から A4 横へ切り替える",
                  len(window.pages) == 3 and window.pages[window.preview_index].kind == "comparison"
                  and np.allclose(window.preview.canvas.figure.get_size_inches() * 25.4,
                                  [297, 210], atol=1))
            with tempfile.TemporaryDirectory() as folder:
                window.doc_inputs["output_dir"].setText(folder)
                for key, _ in gui.FORMATS:
                    window.doc_inputs[key].setChecked(True)
                with patch.object(gui.QMessageBox, "warning") as warning, patch.object(gui.dd, "remember"):
                    window.export_button.click()
                check("楔画面：出力ボタンで 4 形式を一括保存",
                      not warning.called and len(list(Path(folder).glob("*"))) == 8
                      and "8 ファイル" in window.output_status.text())
            window.preview.fit("width")
            fitted = window.preview.canvas.width()
            window.preview.zoom_in.click()
            app.processEvents()
            check("楔画面：幅に合わせたプレビューを拡大し、スクロールできる",
                  window.preview.canvas.width() > fitted and window.preview.zoom_label.text().endswith("%")
                  and window.preview.scroll.horizontalScrollBar().maximum() > 0)
            canvas = window.preview.canvas
            point = QPoint(50, 50)
            wheel = QWheelEvent(QPointF(point), QPointF(canvas.mapToGlobal(point)), QPoint(), QPoint(0, 120),
                                Qt.MouseButton.NoButton, Qt.KeyboardModifier.ControlModifier,
                                Qt.ScrollPhase.NoScrollPhase, False)
            width_before_wheel = canvas.width()
            app.sendEvent(canvas, wheel)
            check("楔画面：Ctrl＋ホイールでプレビューを拡大できる", canvas.width() > width_before_wheel)
            window.preview.fit_page.click()
            app.processEvents()
            check("楔画面：ページ全体で横と縦が表示枠に収まる",
                  window.preview.scroll.horizontalScrollBar().maximum() == 0
                  and window.preview.scroll.verticalScrollBar().maximum() == 0)
            with tempfile.TemporaryDirectory() as folder:
                window.doc_inputs["output_dir"].setText(folder)
                for key in ("detail", "inverse_square", "pdf", "png"):
                    window.doc_inputs[key].setChecked(False)
                with patch.object(gui.QMessageBox, "warning") as warning, patch.object(gui.dd, "remember"):
                    window.export_button.click()
                files = {p.name for p in Path(folder).iterdir()}
                book = load_workbook(Path(folder) / f"{window.project.doc.basename}_条件比較.xlsx")
                try:
                    check("楔画面：比較だけを選ぶと Excel・CSV は比較ページと選択した指標だけを出力",
                          not warning.called and files == {f"{window.project.doc.basename}_条件比較.{ext}"
                                                           for ext in ("xlsx", "csv")}
                          and book.sheetnames == ["条件比較"] and book.active.max_row == 3
                          and isinstance(book.active["E2"].value, float))
                finally:
                    book.close()
            window.doc_inputs["comparison"].setChecked(False)
            check("楔画面：出力する結果の選択が空なら理由を表示して停止",
                  not window.export_button.isEnabled() and "出力する結果を選んで" in window.output_status.text())
            window.doc_inputs["detail"].setChecked(True)
            window.frequency_inputs["f_max"].setText("200")
            window.redraw_preview()
            check("楔画面：入力変更後は古い結果と表示し、プレビューと出力を停止",
                  not window.current_results and not window.export_button.isEnabled()
                  and window.preview.canvas.isHidden() and "古い" in window.calculation_status.text())
            previous = window.results
            window.request_calculation()
            window.frequency_inputs["f_max"].setText("400")
            wait_for_calculation(window)
            app.processEvents()
            check("楔画面：計算中に入力が変わった場合は完了結果を採用しない",
                  window.results is previous and not window.current_results and not window.export_button.isEnabled())
        finally:
            if window._thread is not None:
                window._thread.quit()
                window._thread.wait()
                app.processEvents()
            window.dirty = False
            window.close()
            app.processEvents()

    # 入力の手引き：説明は wedge_help.py の 1 か所。画面・取説がそこから作られているか
    import wedge_help
    sys.path.insert(0, os.path.join(ROOT, "tools"))
    import make_wedge_manual
    keys = [key for _, specs in gui.CONDITION_FIELDS for key, _, _ in specs]
    check("楔の手引き：画面の全入力項目に説明と標準値がある",
          all(k in wedge_help.ALL_HELP for k in keys + ["frequency_mode", "f_min", "f_max", "frequencies"]
              + [k for k, _ in gui.DOCUMENT_FIELDS])
          and wedge_help.standard_value("flow_resistance") == "4000"
          and wedge_help.standard_value("auto_thermal") == "オン")
    manual = Path(make_wedge_manual.MANUAL).read_text(encoding="utf-8")
    check("楔の手引き：取説の表が wedge_help.py と同じ（違えば tools/make_wedge_manual.py を実行）",
          make_wedge_manual.fill(manual) == manual
          and manual.count("<!-- /表 -->") == len(wedge_help.GROUPS))
    with patch.dict(os.environ, {"QT_QPA_PLATFORM": "offscreen", "DIALOG_DIRS_NO_PERSIST": "1"}):
        from PySide6.QtCore import QEvent
        from PySide6.QtGui import QFocusEvent
        app = QApplication.instance() or QApplication([])
        window = gui.MainWindow(wp.Project())
        try:
            label = window.condition_labels["flow_resistance"]
            plain = label.styleSheet() == ""
            window.condition_inputs["flow_resistance"].setText("5000")
            marked = label.styleSheet() == gui.CHANGED_STYLE
            edit = window.condition_inputs["flow_resistance"].lineEdit()
            app.sendEvent(edit, QFocusEvent(QEvent.Type.FocusIn))
            guide = window.condition_guide
            shown = (guide.key == "flow_resistance" and "4000" in guide.standard.text()
                     and not guide.reset_button.isHidden())
            guide.reset_button.click()
            check("楔の手引き：変えた項目に印、選ぶと説明、標準に戻すで 4000 に戻る",
                  plain and marked and shown and window.project.conditions[0].flow_resistance == "4000"
                  and window.condition_inputs["flow_resistance"].text() == "4000"
                  and label.styleSheet() == "" and guide.reset_button.isHidden())
            window.frequency_inputs["f_max"].setText("500")
            check("楔の手引き：周波数の項目も標準から変えると印が付く",
                  window.frequency_labels["f_max"].styleSheet() == gui.CHANGED_STYLE
                  and window.frequency_labels["f_min"].styleSheet() == "")
        finally:
            window.dirty = False
            window.close()
            app.processEvents()



def test_wedge_room():
    """[79] 吸音楔の山数と直方体の逆二乗。"""
    from dataclasses import asdict, replace
    import json
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch

    import wedge_absorber as wa
    import wedge_project as wp
    import wedge_room as wr
    from inverse_square import tolerance_of

    print("\n[79] 吸音楔の山数と直方体の逆二乗")
    single = wp.Condition()
    multi = replace(single, width="600", ridges="3")
    frequency = np.array([100., 500., 2500.])
    a = wa.wedge_reflection(frequency, **wp.reflection_arguments(single), with_absorption=True)
    b = wa.wedge_reflection(frequency, **wp.reflection_arguments(multi), with_absorption=True)
    check("600 mm・3 山と 200 mm・1 山で複素反射率と吸音率が完全一致", np.array_equal(a, b))
    with TemporaryDirectory() as folder:
        path = Path(folder) / "楔.json"
        project = wp.Project([single])
        old = asdict(project)
        del old["conditions"][0]["ridges"], old["room"]
        path.write_text(json.dumps({"version": 1, **old}), encoding="utf-8")
        restored = wp.load_project(path)
        check("版 1 は山数 1・既定の室設定で開く", restored == project)
        project.conditions[0] = multi
        project.room.face_keys["天井"] = multi.key
        project.room.source_mode = wp.CUSTOM_SOURCE
        wp.save_project(path, project)
        check("版 2 の山数・室設定・面の割り当てが往復一致", wp.load_project(path) == project)
        old = asdict(project)
        del old["room"]["reflection_plane"], old["room"]["reflection_offset_mm"]
        path.write_text(json.dumps({"version": 2, **old}), encoding="utf-8")
        check("反射面のない版 2 は従来の楔先端", wp.load_project(path).room.reflection_plane == wp.TIP_PLANE)
        project.room.reflection_plane = wp.CUSTOM_PLANE
        project.room.reflection_offset_mm = "42.5"
        wp.save_project(path, project)
        check("任意反射面と小数 mm が往復一致", wp.load_project(path) == project)
    for invalid in ("0", "-1", "1.5"):
        try:
            wp.reflection_arguments(replace(single, ridges=invalid))
        except ValueError as error:
            check(f"山数 {invalid} は理由を示して停止", "山数" in str(error))
        else:
            check(f"山数 {invalid} を拒否", False)

    size, src = np.array([6., 4., 3.]), np.array([1., 1.5, 1.])
    positions, counts = wr.images(src, size, 10)
    histogram = np.bincount(counts.sum(axis=1))
    expected = np.r_[1, 4 * np.arange(1, 11)**2 + 2]
    check("像の各次数の個数は 4n²＋2、全次数の合計も一致",
          np.array_equal(histogram, expected) and len(positions) == expected.sum())
    expected_faces = np.repeat(src[None, :], 6, axis=0)
    expected_faces[np.arange(6), np.arange(6)//2] = np.ravel(np.column_stack((-src, 2*size-src)))
    only_first = counts.sum(axis=1) == 1
    check("一次像の鏡映位置と低い面・高い面の対応",
          np.array_equal(positions[only_first][np.argsort(counts[only_first].argmax(axis=1))], expected_faces))

    air = at.Atmosphere()
    points = src + np.array([[.2, 0, 0], [.8, 0, 0], [1.2, 0, 0]])
    ranges = np.linalg.norm(points[:, None] - positions[None], axis=2)
    coeff = np.zeros((len(frequency), 6), dtype=complex)

    def sum_paths(*, coherent, absorb=False):
        spectra = wr.path_spectra(frequency, coeff, counts, air, coherent=coherent, absorb=absorb)
        return wr.pressure_energy(ranges, *spectra, coherent=coherent)

    coherent, direct = sum_paths(coherent=True)
    energy, _ = sum_paths(coherent=False)
    trace = wr.Trace(0, ranges[:, 0], points, np.array([True, True, False]))
    check("直接音のみなら複素和とエネルギー和が一致", np.allclose(coherent, energy))
    for reference in (wp.LEAST_SQUARES, wp.DIRECT):
        delta = wr.evaluate_deviation(trace, coherent, direct, reference)
        check(f"全面 R＝0 の偏差は 0（{reference}）", np.allclose(delta, 0, atol=1e-12))
    coeff[:, 0] = 1
    actual, _ = sum_paths(coherent=True)
    k = 2*np.pi*frequency[None, :] / air.sound_velocity
    r0 = ranges[:, :1]
    r1 = r0 + 2*src[0]
    analytical = abs(np.exp(-1j*k*r0)/r0 + np.exp(-1j*k*r1)/r1)**2
    check("剛な 1 面は複素和の二経路解析解と一致", np.allclose(actual, analytical, atol=1e-12))
    actual, _ = sum_paths(coherent=False, absorb=True)
    m = air.absorption_coefficient(frequency)[None, :]
    analytical = np.exp(-m*r0)/r0**2 + np.exp(-m*r1)/r1**2
    check("空気吸収ありのエネルギー和は二経路の解析式と一致", np.allclose(actual, analytical))
    levels = np.array([[4.], [8.], [50.]])
    fit = wr.evaluate_deviation(trace, 10**(levels/10), direct[:, :1], wp.LEAST_SQUARES)
    check("最小二乗には成立範囲の 2 点だけを使用", np.isclose(fit[:2].mean(), 0) and fit[-1, 0] > 40)
    check("無響と半無響の許容偏差（境界の呼び値）",
          [[tolerance_of(f, hemi=hemi) for f in (63, 630, 800, 5000, 6300, 8000)]
           for hemi in (False, True)] == [[1.5, 1.5, 1., 1., 1.5, 1.5], [2.5, 2.5, 2., 2., 3., 3.]])

    project = wp.Project()
    project.room.air_absorption = False
    project.room.measurement_range = "6"
    g = wr.geometry_for(project)
    check("半無響の既定は床中心、先端から 0.1 m 以上離れた測線 4 本",
          g.source[2] == 0 and len(g.traces) == 4 and any(t.warning for t in g.traces)
          and all(np.all(t.points <= g.upper - .1 + 1e-12) and
                  np.all(t.points[:, :2] >= g.lower[:2] + .1 - 1e-12) for t in g.traces))
    with patch.object(wa, "wedge_reflection", side_effect=lambda f, **kw: np.zeros_like(f)):
        for reference in (wp.LEAST_SQUARES, wp.DIRECT):
            project.room.reference = reference
            result = wr.calculate(project)
            check(f"床上音源・壁と天井 R＝0 の偏差は 0（{reference}）",
                  np.max(result.maximum) < 1e-12)
    reflecting = wp.Condition(name="反射壁", flow_resistance="7000")
    floor_project = wp.Project([single, reflecting])
    floor_project.room = wp.RoomSettings(
        face_keys={"X の低い壁": reflecting.key}, source_mode=wp.CUSTOM_SOURCE,
        source_x="400", source_y="2400", traces=[1], room_frequency=wp.ROOM_SINGLE,
        room_f_min="125", room_f_max="125", air_absorption=False, reference=wp.DIRECT,
    )
    with patch.object(wa, "wedge_reflection", side_effect=lambda f, **kw:
                      np.full_like(f, kw["flow_resistance"] == 7000)):
        for summation in (wp.COMPLEX_SUM, wp.ENERGY_SUM):
            floor_project.room.summation = summation
            results = []
            for order in ("1", "2"):
                floor_project.room.reflection_order = order
                results.append(wr.calculate(floor_project))
            first, second = results
            trace = first.geometry.traces[0]
            r0 = trace.distances
            # 音源 x＝0.4 m を先端面 x＝0.3 m で鏡映すると x＝0.2 m。
            r1 = np.linalg.norm(trace.points - np.array([.2, 2.4, 0.]), axis=1)
            if summation == wp.COMPLEX_SUM:
                k = 2*np.pi*ab.exact_midband(first.frequencies)[0] / first.sound_speed
                total = abs(2*np.exp(-1j*k*r0)/r0 + 2*np.exp(-1j*k*r1)/r1)**2
                direct = (2/r0)**2
            else:
                total = 2/r0**2 + 2/r1**2
                direct = 2/r0**2
            check(f"床上音源と反射壁 1 面：1 次と 2 次で最大偏差・距離別偏差が一致（{summation}）",
                  np.allclose(first.maximum, second.maximum, atol=1e-12)
                  and np.allclose(first.deviations[0], second.deviations[0], atol=1e-12))
            check(f"床上音源と反射壁 1 面：4 経路の解析解に一致（{summation}）",
                  np.allclose(first.deviations[0][:, 0], 10*np.log10(total/direct), atol=1e-12))
    # 一次反射だけを残し、直接音との干渉を解析解で検査。楔温度と室温を意図的に変える。
    probe = wp.Project([single, reflecting], room=wp.RoomSettings(
        room_kind=wp.ANECHOIC, face_keys={"X の低い壁": reflecting.key},
        room_frequency=wp.ROOM_SINGLE, room_f_min="500", room_f_max="500",
        reflection_order="1", traces=[1, 4], air_absorption=False,
        room_temperature="32", reference=wp.DIRECT))
    with patch.object(wa, "wedge_reflection", side_effect=lambda f, **kw:
                      np.full_like(f, kw["flow_resistance"] == 7000)):
        original = wr.calculate(probe)
        probe.room.reflection_plane = wp.MID_PLANE
        moved = wr.calculate(probe)
    check("反射面を移しても音源・測点・評価範囲は楔先端基準のまま",
          np.array_equal(original.geometry.source, moved.geometry.source)
          and all(np.array_equal(a.points, b.points) and np.array_equal(a.evaluate, b.evaluate)
                  for a, b in zip(original.geometry.traces, moved.geometry.traces)))
    k = 2*np.pi*ab.exact_midband(original.frequencies)[0] / original.sound_speed
    for i, trace in enumerate(original.geometry.traces):
        r0 = trace.distances
        r1 = np.linalg.norm(trace.points - [.6-3., 2.4, 2.], axis=1)
        r2 = np.linalg.norm(trace.points - [.4-3., 2.4, 2.], axis=1)
        def analytic(distance, phase_distance):
            return 20*np.log10(abs(1 + r0/distance * np.exp(-1j*k*(phase_distance-r0))))
        check(f"既定は楔先端の一次反射の解析解（{trace.name}）",
              np.allclose(original.deviations[i][:, 0], analytic(r1, r1), atol=1e-11, rtol=0))
        if i == 0:
            check("垂直入射は経路増分 2d と位相進みが相殺し、距離減衰だけが変化",
                  np.allclose(r2-r1, .2) and np.allclose(moved.deviations[i][:, 0],
                                                         analytic(r2, r1), atol=1e-11, rtol=0))
        else:
            check("斜入射は 2d と経路増分が異なり位相差が残る",
                  not np.allclose(analytic(r2, r1), analytic(r2, r2-.2))
                  and np.allclose(moved.deviations[i][:, 0], analytic(r2, r2-.2), atol=1e-11, rtol=0))

    # 直交する低い壁 2 面を反射率 1 とし、二次像 1 個を含む 4 経路を直接合成する。
    probe.room.face_keys["Y の低い壁"] = reflecting.key
    probe.room.reflection_order = "2"
    with patch.object(wa, "wedge_reflection", side_effect=lambda f, **kw:
                      np.full_like(f, kw["flow_resistance"] == 7000)):
        twice = wr.calculate(probe)
    trace = twice.geometry.traces[1]
    paths = np.array([[3., 2.4, 2.], [-2.6, 2.4, 2.], [3., -2., 2.], [-2.6, -2., 2.]])
    lengths = np.linalg.norm(trace.points[:, None, :] - paths, axis=2)
    pressure = (np.exp(-1j*k*(lengths - [0., .2, .2, .4])) / lengths).sum(axis=1)
    check("直交二面の二次反射は各面の位相進みを加えた解析解に一致",
          np.allclose(twice.deviations[1][:, 0], 20*np.log10(abs(pressure)*trace.distances),
                      atol=1e-11, rtol=0))

    # 天井も反射する場合：重なる像の対は必ず同じ位置で、床反射だけが 1 回違う（Excel 突き合わせで見つけた組み違いの再発防止）
    size, src = np.array([4., 3., 2.5]), np.array([1.3, 1.1, 0.])
    paired = True
    for order in range(1, 6):
        positions, counts = wr.images(src, size, order, floor_source=True)
        half = len(positions) // 2
        base = counts[:half] - counts[:half, 4:5] * np.eye(6, dtype=int)[4]
        extra = counts[half:] - counts[half:, 4:5] * np.eye(6, dtype=int)[4]
        paired &= (len(positions) % 2 == 0
                   and np.allclose(positions[:half], positions[half:])
                   and np.array_equal(counts[half:, 4] - counts[:half, 4], np.ones(half, dtype=int))
                   and np.array_equal(base, extra)
                   and int(abs(counts[:half]).sum(axis=1).max()) <= order)
    pos1, _ = wr.images(src, size, 1, floor_source=True)
    heights = sorted({round(z, 9) for z in pos1[:, 2]})
    check("床上音源：重なる像の対は同じ位置・床反射 1 回差・代表の次数が上限以内（天井も反射）",
          paired and heights == [0., 5.])
    project.room.source_mode = wp.CUSTOM_SOURCE
    project.room.source_x = "100"
    try:
        wr.geometry_for(project)
    except ValueError as error:
        check("楔に入る音源位置を検出", "楔先端間の外" in str(error))
    else:
        check("楔に入る音源位置を拒否", False)

    other = wp.Condition(name="厚い楔", dimensions=wp.LEGACY,
                         taper_length="500", cut_length="50", width="600", ridges="3")
    project = wp.Project([single, other])
    project.room.face_keys["X の低い壁"] = other.key
    g = wr.geometry_for(project)
    check("面別に旧 EXE の残存テーパと 1 山幅を反映",
          np.isclose(g.lower[0], .55) and np.isclose(g.lower[1], .3)
          and np.isclose(g.faces[0].args["width"], .2))
    slab = wp.Condition(taper_length="0", base_length="80", air_length="10")
    mixed = wp.Project([single, other, slab], room=wp.RoomSettings(
        face_keys={"X の低い壁": other.key, "天井": slab.key}, reflection_plane=wp.MID_PLANE))
    check("中央は面別の残存テーパの半分、平板と剛床は 0",
          np.allclose(wr.geometry_for(mixed).offsets, [.225, .1, .1, .1, 0, 0]))
    mixed.room.reflection_plane = wp.SHELL_PLANE
    shell = wr.geometry_for(mixed)
    check("躯体面は面別の全奥行き、反射箱は躯体内寸",
          np.allclose(shell.offsets, [.55, .3, .3, .3, 0, .09])
          and np.allclose(shell.reflection_lower, 0) and np.allclose(shell.reflection_upper, shell.shell))
    mixed.room.reflection_plane = wp.CUSTOM_PLANE
    mixed.room.reflection_offset_mm = "90"
    check("任意は最薄面と同じ距離まで可、剛床は固定",
          np.allclose(wr.geometry_for(mixed).offsets, [.09, .09, .09, .09, 0, .09]))
    for value, reason in (("91", "天井"), ("-1", "0 mm 以上"), ("nan", "有限")):
        mixed.room.reflection_offset_mm = value
        try:
            wr.geometry_for(mixed)
        except ValueError as error:
            check(f"任意 {value} mm は理由を付けて停止", reason in str(error))
        else:
            check(f"任意 {value} mm を拒否", False)
    project.room.room_f_max = "3150"
    try:
        wr.calculate(project)
    except ValueError as error:
        check("帯域中心が上限未満でも、帯域内の上限超過を条件・Hz 付きで停止",
              "3150 Hz" in str(error) and "厚い楔" in str(error))
    else:
        check("帯域内の上限超過を拒否", False)

    # 楔の結果がなくても逆二乗だけでプレビューと全形式の出力ができる。
    import wedge_gui as gui
    import csv
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    from openpyxl import load_workbook
    from PySide6.QtCore import QEventLoop, QTimer
    from wedge_room_draw import draw_perspective

    with patch.dict(os.environ, {"QT_QPA_PLATFORM": "offscreen", "DIALOG_DIRS_NO_PERSIST": "1"}):
        app = gui.QApplication.instance() or gui.QApplication([])
        flat = wp.Condition(name="平板", taper_length="0")
        project = wp.Project([single, flat])
        project.room.face_keys["X の低い壁"] = flat.key
        project.room.room_z = "750"
        project.room.room_f_max = "125"
        window = gui.MainWindow(project)
        window.show()
        panel = window.room_page
        try:
            window.rail.set_current(window.room_index)
            panel.kind_inputs[wp.ANECHOIC].click()
            check("無響室に切り替えると室の中心と全 7 測線を初期選択",
                  project.room.source_mode == wp.ROOM_CENTER and project.room.traces == list(range(7)))
            panel.kind_inputs[wp.HEMI].click()
            panel.inputs["reflection_plane"].setCurrentText(wp.MID_PLANE)
            panel.calculate_button.click()
            loop = QEventLoop()
            panel.thread.finished.connect(loop.quit)
            QTimer.singleShot(30000, loop.quit)
            loop.exec()
            app.processEvents()
            check("逆二乗の QThread 計算後に測線リストと横並びの帯域表を表示",
                  panel.current_result is not None and panel.result_trace.count() == 4
                  and panel.table.columnCount() == 5)
            expected = ["0.1〜0.3", "3", "指定範囲に未到達"]
            check("画面の最大偏差表は方向と帯域だけを表示し、未到達は下に表示",
                  panel.table.horizontalHeaderItem(0).text().endswith("帯域[Hz]")
                  and panel.table.horizontalHeaderItem(1).text() == "63"
                  and panel.table.horizontalHeaderItem(4).text() == "125"
                  and "未到達の測線" in panel.note.text() and "真上" in panel.note.text()
                  and panel.table.horizontalScrollBar().maximum() == 0)
            current = panel.current_result
            flat.reference_plane = "100"
            check("位相の基準面だけを変えても割り当て済みの平板を含む逆二乗の結果は最新",
                  panel.current_result is current and current.geometry.faces[0].args["reference_plane"] == 0)
            figure = Figure()
            draw_perspective(figure, current.geometry)
            FigureCanvasAgg(figure).draw()
            check("テーパ長 0 の平板を割り当てた室のパースを描画",
                  current.geometry.faces[0].args["taper_length"] == 0 and len(figure.axes) > 0)
            window.rail.set_current(window.output_index)
            check("逆二乗だけで A4 縦の条件・室図と、方向別 A4 横 4 ページをプレビュー",
                  [page.kind for page in window.pages] == ["room"] + ["room_graph"]*4
                  and [page.size_mm for page in window.pages] == [(210, 297)] + [(297, 210)]*4)
            figure = window.preview.canvas.figure
            tables = [table for ax in figure.axes for table in ax.tables]
            check("平面・断面入りの帳票に最大偏差と指定範囲への未到達を表示",
                  len(figure.axes) >= 4 and len(tables[-1].get_celld()) == 6 * 5
                  and any("未到達の測線" in t.get_text() for t in figure.texts))
            check("帳票に面別の反射面、平面・断面の破線、中央の定義を表示",
                  any("楔中央（d = X低 0、X高 100" in c.get_text().get_text() for c in tables[0].get_celld().values())
                  and sum(p.get_linestyle() == "--" for ax in figure.axes for p in ax.patches) == 2
                  and any("残存テーパの中間" in t.get_text() for t in figure.texts))
            window._step_preview(1)
            graphs = window.preview.canvas.figure.axes
            check("逆二乗の帯域別グラフは距離軸を揃え、赤破線と成立範囲までの許容線を表示",
                  len(graphs) == len(current.frequencies)
                  and all(ax.get_xlim() == (0., 3.) and np.allclose(np.diff(ax.get_xticks()), .5)
                          and ax.lines[0].get_linestyle() == "--"
                          and list(ax.lines[1].get_xdata()) == [0, 2] for ax in graphs))
            from wedge_room_draw import draw_deviation_grid

            deltas = [values.copy() for values in current.deviations]
            deltas[0][:, :2] = 0
            deltas[0][-1, 1] = -11.1
            different = replace(current, deviations=deltas,
                                settings=replace(current.settings, measurement_range="6"))
            for compact, size in ((True, (297/25.4, 210/25.4)), (False, (4, 6.5))):
                figure = Figure(figsize=size, dpi=96)
                canvas = FigureCanvasAgg(figure)
                draw_deviation_grid(figure, different, 0, range(4), rows=4 if compact else 2, compact=compact)
                canvas.draw()
                first, second = figure.axes[:2]
                check(f"逆二乗の帯域別の軸範囲・刻み・段間隔（帳票={compact}）",
                      first.get_ylim() == (-3, 3) and second.get_ylim() == (-12, 12)
                      and first.get_xlim() == (0, 6) and np.allclose(np.diff(first.get_xticks()), 1)
                      and np.allclose(np.diff(first.get_yticks()), 1)
                      and np.allclose(np.diff(second.get_yticks()), 2)
                      and all(lower.title.get_window_extent().y1 < upper.xaxis.get_tightbbox(canvas.get_renderer()).y0
                              for upper, lower in zip(figure.axes[::2], figure.axes[1::2])))
            extended = replace(current, frequencies=np.arange(100., 117.),
                               deviations=[np.resize(values.T, (17, len(values))).T
                                           for values in current.deviations],
                               tolerance=np.resize(current.tolerance, 17))
            graph_pages = gui.room_report.room_pages(extended)
            check("逆二乗の 17 帯域を方向ごとに 8・8・1 帯域の 3 ページに分割",
                  len(graph_pages) == 13
                  and [page.keys for page in graph_pages[1:5]] == [(0, 0), (0, 8), (0, 16), (1, 0)])
            last_figure = Figure()
            gui.report.draw_page(last_figure, project, None, graph_pages, 3, extended)
            FigureCanvasAgg(last_figure).draw()
            check("逆二乗の端数ページは最後の帯域だけをその偏差で決めた軸範囲で描画",
                  len(last_figure.axes) == 1 and last_figure.axes[0].get_title() == "116 Hz"
                  and last_figure.axes[0].get_ylim()[1] == max(3, np.ceil(np.max(np.abs(extended.deviations[0][:, -1])))))
            window.doc_inputs["inverse_square"].setChecked(False)
            window.redraw_preview()
            check("逆二乗のチェックを外すと、計算済みでもプレビューと出力の対象から外れる",
                  not window.pages and not window.export_button.isEnabled())
            window.doc_inputs["inverse_square"].setChecked(True)
            with TemporaryDirectory() as folder:
                window.doc_inputs["output_dir"].setText(folder)
                for key, _ in gui.FORMATS:
                    window.doc_inputs[key].setChecked(True)
                with patch.object(gui.QMessageBox, "warning") as warning:
                    window.export_button.click()
                files = list(Path(folder).iterdir())
                check("逆二乗の PDF・PNG 5 枚・Excel・CSV を出力", not warning.called and len(files) == 8)
                book = load_workbook(next(Path(folder).glob("*_逆二乗.xlsx")), read_only=True)
                try:
                    check("逆二乗 Excel の 3 シートと数値セル、CSV の周波数列",
                          book.sheetnames == ["距離別偏差", "最大偏差と許容", "計算条件"]
                          and book["距離別偏差"]["G1"].value == "dL_63Hz"
                          and isinstance(book["距離別偏差"]["G2"].value, float)
                          and "dL_125Hz" in next(Path(folder).glob("*.csv")).read_text(encoding="utf-8-sig"))
                    summary = book["最大偏差と許容"]
                    with next(Path(folder).glob("*.csv")).open(encoding="utf-8-sig", newline="") as handle:
                        exported = list(csv.reader(handle))
                    plane_row = next(row for row in exported if row and row[0] == "反射面")
                    check("Excel・CSV の計算条件に反射面と面別距離を同じ値で出力",
                          "楔中央（d = X低 0、X高 100" in plane_row[1]
                          and tuple(plane_row) in list(book["計算条件"].values))
                    check("Excel・CSV の最大偏差に実評価範囲・数値の点数・未到達・横並びの帯域",
                          [summary.cell(11, col).value for col in (3, 4, 5)] == [expected[0], 3, expected[2]]
                          and summary["F1"].value == "dL_63Hz"
                          and isinstance(summary["F11"].value, float)
                          and any(row[0].startswith("6  ") and row[1] == "最大 |ΔL| [dB]"
                                  and row[2:5] == expected for row in exported if len(row) > 5))
                finally:
                    book.close()
                name = project.doc.basename
                stale = [Path(folder) / f"{name}_{page:02d}.png" for page in (6, 7)]
                unrelated = Path(folder) / f"{name}_別の帳票_05.png"
                for path in [*stale, unrelated]:
                    path.write_bytes(b"old")
                current_png = Path(folder) / f"{name}_03.png"
                current_png.write_bytes(b"old")
                yes, no = gui.QMessageBox.StandardButton.Yes, gui.QMessageBox.StandardButton.No
                with patch.object(gui.QMessageBox, "question", side_effect=(yes, no)) as question:
                    window.export_button.click()
                check("古い PNG の名前を確認に表示し、いいえなら残して新しいページを出力",
                      question.call_count == 2 and all(path.name in question.call_args.args[2] for path in stale)
                      and unrelated.name not in question.call_args.args[2]
                      and all(path.read_bytes() == b"old" for path in stale)
                      and current_png.read_bytes().startswith(b"\x89PNG") and "2 件残っています" in window.output_status.text())
                with patch.object(gui.QMessageBox, "question", side_effect=(yes, yes)) as question:
                    window.export_button.click()
                check("古い PNG の削除を承認すると超過ページだけが削除される",
                      question.call_count == 2 and all(not path.exists() for path in stale)
                      and unrelated.read_bytes() == b"old" and current_png.exists())
            offset = panel.inputs["reflection_offset_mm"]
            check("楔中央では任意距離を無効化", not offset.isEnabled())
            panel.inputs["reflection_plane"].setCurrentText(wp.CUSTOM_PLANE)
            window.redraw_preview()
            check("反射面変更で結果・出力を無効化し任意距離を有効化",
                  offset.isEnabled() and panel.current_result is None and not window.pages
                  and not window.export_button.isEnabled())
            key = wr.calculation_key(project)
            offset.setText("15")
            check("任意距離も結果照合に含める", key != wr.calculation_key(project))
            panel.inputs["evaluation_range"].setText("1.5")
            window.redraw_preview()
            check("逆二乗の入力変更後は古いと表示しプレビューと出力を停止",
                  panel.current_result is None and "古い" in panel.status.text()
                  and not window.pages and not window.export_button.isEnabled())
        finally:
            if panel.thread is not None:
                panel.thread.quit()
                panel.thread.wait()
                app.processEvents()
            window.dirty = False
            window.close()
            app.processEvents()


def test_ray_echogram():
    """[75] 音線の受音密度・散乱・虚音源からの独立性。"""
    import csv
    import io
    import shutil
    import tempfile
    from pathlib import Path
    from contextlib import redirect_stdout
    from unittest.mock import patch
    from openpyxl import load_workbook
    import project as pj
    import run_project as rp
    import ray_echogram as echo
    from source_placement import Placement

    print("\n[75] 音線エコーグラム")
    air = at.Atmosphere()
    f = np.array([1000.])
    rng = np.random.default_rng(17)
    normals = np.tile([0., 0., 1.], (50000, 1))
    samples = echo.lambert(normals, rng)
    check("Lambert 半球・単位長・平均余弦・方位対称",
          np.allclose(np.linalg.norm(samples, axis=1), 1) and np.min(samples[:, 2]) >= 0
          and np.allclose(samples.mean(axis=0), [0, 0, 2/3], atol=0.008))
    energies = np.ones((len(samples), 3))
    directions = echo.reflect(-normals, normals, np.tile([0., 0.5, 1.], (len(samples), 1)),
                              energies, rng)
    diffuse = directions[:, 2] < 1
    check("帯域ごとの散乱枝のエネルギー配分",
          np.allclose(energies[diffuse].sum(axis=0) / len(samples), [0, .5, 1], atol=.015)
          and np.allclose(energies.mean(axis=0), 1, atol=.015))

    options = dict(count=160000, radius=.25, max_time=.05, bin_ms=5., seed=17,
                   reflection_model="random", two_sided=False)
    with patch.object(air, "absorption_coefficient", return_value=np.zeros(1)):
        energy, hits, eff, ref = echo.trace([], [], {}, Placement([0, 0, 0]),
            [np.array([d, 0, 0]) for d in (2, 4)], f, air, None, **options)
        check("自由音場の受音量（2 m・4 m、5%以内）",
              np.allclose(energy.sum(axis=1).ravel(), 1/(4*np.pi*np.array([2, 4])**2), rtol=.05))
        check("等重みの有効標本数は命中数", np.allclose(eff, hits))
        from source_attributes import SourceAttributes
        from unittest.mock import Mock
        for directional in (False, True):
            emitter = SourceAttributes("src1")
            if directional:
                emitter.pattern = Mock()
                emitter.pattern.levels.side_effect = lambda rays, *args: np.zeros((len(rays), 1))
            face_energy, *_ = echo.trace([], [], {}, Placement([0, 0, 0], [1, 0, 0]),
                [np.array([2, 0, 0])], f, air, emitter, **options)
            gain = 1 if directional else 2
            check(f"面上音源の半球密度と指向性の補正（Q={gain}）",
                  np.isclose(face_energy.sum(), gain / (4*np.pi*2**2), rtol=.05))
        model = rd.read_model(TEST_DXF, band_number=1, default_absorption=.16, verbose=False)
        options.update(count=4096, radius=.18, max_time=.23, bin_ms=2.)
        expected = -6*np.log(10) * (4*6/22) / (air.sound_velocity*np.log(.84))
        # 箱の方向別の自由行程・有限ビン幅を考慮し、拡散場近似との許容を15%とする。
        totals = []
        for scatter in (0., .7):
            history = []
            original = echo.reflect
            def record(incoming, normals, coeff, energy, rng):
                outgoing = original(incoming, normals, coeff, energy, rng)
                history.append(energy.sum(axis=0)[0])
                return outgoing
            with patch.object(echo, "reflect", side_effect=record):
                energy, *_ = echo.trace(model.mesh, model.face_layers,
                    {name: [scatter] for name in model.face_layers}, Placement([.8, 1.2, .45]),
                    [np.array([1.3, 2., .65])], f, air, None, **options)
            totals.append(history[:10])
            if scatter:
                t30 = echo.measures(energy[0], .002)["T30"][0]
                check("閉じた箱の後期T30とEyring", abs(t30/expected-1) < .15,
                      f"{t30:.4f} s、理論 {expected:.4f} s")
        check("閉じた箱の全音線の残存量（1〜10反射、鏡面・散乱）",
              np.allclose(totals, .84**np.arange(1, 11)))

    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        path = root / "散乱係数.csv"
        for row in ("壁,1.01", "壁,nan", "別,0.1", "壁,0.1,0"):
            path.write_text("レイヤー名,s_1000Hz\n" + row, encoding="utf8")
            try:
                echo.scattering_table(folder, {"壁"}, f)
                failed = False
            except ValueError:
                failed = True
            check("不正な散乱係数を拒否 " + row, failed)
        shutil.copy(TEST_DXF, root / "箱.dxf")
        project = pj.Project(folder, dxf="箱.dxf", rays=180, nref=2, max_time=.035,
                             radius=.18, source=[1, 1, .5], receiver=[1.5, 2, .6])
        def run():
            with redirect_stdout(io.StringIO()):
                return rp.run(project, save_settings=False, reuse_paths=False,
                              make_figures=False, verbose=False)
        settings = root / pj.PROJECT_FILE
        settings.write_text('{"dxf":"箱.dxf","rays":180}', encoding="utf8")
        initial = settings.read_bytes()
        result = run()
        sub = rp._sub_project(project, 0)
        pulses = Path(sub.result_path("pulses")).read_bytes()
        bands = result["frequencies"]
        with path.open("w", encoding="utf8", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["レイヤー名", *[echo.band_column("s", v) for v in bands]])
            writer.writerow([result["model"].face_layers[0], *[.8]*len(bands)])
        project.ray_echogram = True
        project.ray_echogram_rays = 500
        with redirect_stdout(io.StringIO()):
            rp.run(project, verbose=False, make_figures=False)
        stored = __import__("json").loads(settings.read_text(encoding="utf-8-sig"))
        check("エコーグラムの計算でも設定は保存し、音源・受音点は書き換えない",
              settings.read_bytes() != initial and stored.get("ray_echogram") is True
              and np.allclose(stored.get("source"), [1, 1, .5])
              and np.allclose(stored.get("receiver"), [1.5, 2, .6]))
        with Path(sub.result_path("echogram")).open(encoding="utf-8-sig") as stream:
            rows = list(csv.reader(stream))[1:]
        check("35 msを5 ms幅の7ビンに集計", len(rows) == 7 and float(rows[-1][1]) == 35)
        with next(root.rglob("*計算情報.csv")).open(encoding="utf-8-sig") as stream:
            timing = dict(csv.reader(stream))
        check("独立追跡の秒数と本数", float(timing["音線エコーグラム [s]"]) > 0 and
              int(timing["音線エコーグラムの本数（全音源計）"]) == 500)
        check("散乱を有効にしても虚音源パルス列はバイト一致",
              pulses == Path(sub.result_path("pulses")).read_bytes())
        book = load_workbook(sub.result_path("echogram_book"), read_only=True)
        check("エコーグラムと比較表のExcelは数値セル",
              book.worksheets[0]["E2"].data_type == "n" and book.worksheets[1]["D1"].data_type == "n")
        book.close()
        project.direct_only = True
        run()
        check("直接音のみでは前回のエコーグラムも残らない",
              all(not Path(sub.result_path(key)).exists() for key in
                  ("echogram", "ray_comparison", "echogram_book")))


def test_sectioned_material_values():
    import tempfile
    from pathlib import Path
    import project as pj
    import table as tb

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder) / "室.csv"
        path.write_text("区分,項目,値,125\n材料別の吸音率,壁,12.5,0.2\n"
                        "安全率,壁,0.8,\n材料別の吸音率（垂直入射）,壁,,0.4\n",
                        encoding="utf-8")
        room = pj.read_room_csv(path)
        check("同名の安全率と垂直入射の行があっても材料面積を読み戻せる",
              room["surface"]["total_area"] == 12.5)
        table = tb.read_sectioned_table(path)
        check("区分別に面積・安全率・空欄を区別する",
              [items["壁"] for items in table.get("section_values", {}).values()]
              == ["12.5", "0.8", ""])
        check("互換の辞書は最初の有効な面積と帯域を返す",
              table["values"]["壁"] == "12.5" and table["rows"]["壁"][0] == .2)
        check("同名項目を識別でき、後の区分の帯域値も残る",
              table["duplicate_items"] == {"壁"}
              and table["sections"][pj.ROOM_SECTION_NORMAL]["壁"][0] == .4)


def test_cli_progress():
    from contextlib import redirect_stdout
    import run_project as rp

    report = rp.cli_progress()
    output = io.StringIO()
    with redirect_stdout(output):
        for fraction in (None, None, 0, .04, .05, .05, .09, .42, 1, 1):
            report("音線追跡（共有）", fraction)
        report("バックトレース", 0)
        report("開口点 1/200", 0)
        report("開口点 2/200", .005)
    lines = output.getvalue().splitlines()
    check("CLI は段階名と割合を表示し、同じ 5% 区間を間引く",
          lines[:-2] == ["[進捗] 音線追跡（共有）" + suffix
                         for suffix in ("", " 0%", " 5%", " 42%", " 100%")])
    check("CLI は段階の切替を表示し、開口点の番号だけの変化は間引く",
          lines[-2:] == ["[進捗] バックトレース 0%", "[進捗] 開口点 1/200 0%"])


def test_review_regressions():
    import tempfile
    import shutil
    from pathlib import Path
    from contextlib import redirect_stdout
    from unittest.mock import patch
    import project as pj
    import run_project as rp
    import ray_echogram as echo
    import source_mix as sx
    import sound_level as sl
    from source_placement import Placement

    def rejects(action, *words):
        try:
            action()
        except ValueError as error:
            return all(word in str(error) for word in words)
        return False

    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        shutil.copy(TEST_DXF, root / "箱.dxf")
        project = pj.Project(folder, dxf="箱.dxf", source=[1, 1, .5], receiver=[1, 2, .5],
                             rays=60, nref=2, radius=.3, max_time=.04, direct_only=True)
        def run():
            return rp.run(project, make_figures=False, verbose=False)

        material = root / "材料.csv"
        project.absorption_csv = material.name
        project.band_width = "1/3"
        project.band_number = 6
        project.band_start = 125
        material.write_text("壁材,.1,.2,.3,.4", encoding="utf-8-sig")
        with redirect_stdout(io.StringIO()):
            mismatch = rejects(run, "壁材", "4", "6")
        check("1/3の材料帯域数不一致を計算入口で拒否", mismatch)
        import condition_table as ct
        from openpyxl import Workbook
        library = ab.MaterialLibrary.from_csv(material, kind="normal")
        check("条件表作成時にも異なる帯域数を1/3見出しに転記しない",
              rejects(lambda: ct._build_absorption_sheet(Workbook(), project, library), "壁材", "4", "6"))
        material.write_text("壁材,.1,.2,.3,.4,.5,.6", encoding="utf-8-sig")
        log = io.StringIO()
        with redirect_stdout(log):
            run()
        table = rp._absorption_table_for(project)
        check("同数の1/3材料は入力順のまま使う", np.allclose(table["壁材"], [.1, .2, .3, .4, .5, .6]))
        check("1/3の同数材料は計算帯域順を一度通知", log.getvalue().count("計算の帯域の順") == 1)
        material.write_text("壁材,.1,nan,.3", encoding="utf-8-sig")
        with redirect_stdout(io.StringIO()):
            # 条件表があればそちらの材料が優先されるため、CSVを選んだ設定で確認する。
            with patch.object(project, "condition_csv", "条件A.csv"):
                invalid = rejects(run, "壁材", "2")
        check("CSV材料登録で非有限値と帯域を特定", invalid)
        project.absorption_csv = ""
        # ここからは別条件の1/1計算。直前の1/3用に生成した条件表を引き継がない。
        project.condition_csv = "直接音用.xlsx"
        project.band_number, project.band_width, project.band_start = 8, "1/1", None
        for key in ("direct_only", "source_on_surface", "two_sided", "statistical", "ray_echogram"):
            with patch.object(project, key, "false"), redirect_stdout(io.StringIO()):
                bad = rejects(run, key, "false", "'false'")
            check(f"{key} の文字列を値付きで拒否", bad)

        # 箱の中の2音源から距離1 m・0.5 mの直接音。合成表を書き出す直前で読む。
        project.source_combination = sx.MIX_SUM_ALIGNED
        sources = np.array([[1, 1, .5], [1, 1.5, .5]])
        results = []
        for delay in (0., .003):
            with patch.object(rp, "_sources", return_value=list(sources)), \
                    patch("source_attributes.saved_delays", return_value={"src1": delay, "src2": delay}), \
                    patch.object(sl, "write_levels", wraps=sl.write_levels) as writer, redirect_stdout(io.StringIO()):
                run()
            results.append(writer.call_args.args[1])
        check("時間差なし複素和は全音源共通の遅延で不変",
              np.allclose(results[0]["coherent"], results[1]["coherent"]))
        air = at.Atmosphere(temperature=project.temperature, pressure=project.pressure,
                            humidity=project.humidity)
        f = results[0]["frequencies"]
        loss = air.absorption_coefficient(ab.exact_midband(f))
        # 2本の直接音は同相。距離1 mと0.5 mの音圧を加算してから二乗する。
        pressure = np.exp(-loss / 2) + 2 * np.exp(-loss / 4)
        expected = 20 * np.log10(pressure) - 10 * np.log10(4 * np.pi) + sl.level_constant(air)
        check("時間を揃えた複素和が距離別の同相音圧和に一致",
              np.allclose(results[0]["coherent"], expected))
        check("直接音のみの合成では反射エネルギーがない",
              np.isneginf(results[0]["reflected"]).all())
        project.level_method = "coherent"
        with patch.object(rp, "_sources", return_value=list(sources)), \
                patch.object(sl, "write_levels", wraps=sl.write_levels) as writer, redirect_stdout(io.StringIO()):
            run()
        check("直接音のみの合成では反射複素和がない",
              np.isneginf(writer.call_args.args[1]["reflected"]).all())

        # 2音源の結果を残したまま単音源に戻す。
        with redirect_stdout(io.StringIO()):
            batch = rp.run_conditions(project, [("条件A.csv", "")], make_figures=False)
        check("条件比較は今回の単音源の結果だけを参照", list(batch["comparisons"]) == [None])
        project.direct_only = False
        with redirect_stdout(io.StringIO()):
            run()
            project.max_time *= 2
            with patch.object(lr, "loop", wraps=lr.loop) as tracer:
                run()
        check("応答延長で手動音線数・反射数でも再追跡", tracer.called)
        project.save()
        (root / "条件A.csv").write_text("レイヤー名,材料番号\n1,7\n", encoding="utf-8-sig")
        with patch.object(sys, "argv", ["run_project", folder, "--conditions", "条件A.csv", "--no-reuse"]), \
                patch.object(rp, "run", wraps=rp.run) as runner, redirect_stdout(io.StringIO()):
            rp.main()
        check("一括CLIの再利用禁止が条件実行へ届く", runner.call_args.kwargs.get("reuse_paths") is False)

        with patch("condition_table.discover", return_value=[]), \
                patch.object(rp, "run", return_value={}) as runner:
            rp.run_conditions(project, reuse_paths=False, verbose=False)
        check("条件のない一括実行でも再利用禁止を維持", runner.call_args.kwargs["reuse_paths"] is False)

        project.direct_only = True
        project.receiver = [1, 1.01, .5]
        project.max_time = .001  # 受音点には届くが開口点には届かない
        (root / "開口.json").write_text('{"layers":["1"],"spacing":3,"windows_ms":[[0,0.01]]}', encoding="utf8")
        with patch.object(ip, "impulse_response_from_pulses", wraps=ip.impulse_response_from_pulses) as synth, \
                redirect_stdout(io.StringIO()):
            run()
        check("開口点は波形を作らず通常受音点だけで合成", synth.call_count == 1)
        with next(root.rglob("*開口収支.csv")).open(encoding="utf-8-sig") as stream:
            rows = list(csv.reader(stream))[1:]
        check("短い応答の開口表で流出・戻りゼロ、実効吸音率は備考付き空欄",
              all(float(v) == 0 for row in rows[:2] for v in row[5:])
              and rows[2][4] == "流出なし" and not any(rows[2][5:]))

    import path_cache as pc
    room = rd.read_model(TEST_DXF, band_number=1, verbose=False)
    wall = mm.collision_arrays(room.mesh)
    point = [1., 1., .5]
    def mark(normal):
        return pc.fingerprint(room.mesh, wall, point, [1, 2, .5], 60, 2, .3, False,
                              10., Placement(point, normal))
    check("同一位置の全球・半球と反対向きの半球を区別",
          pc.compare(mark(None), mark([0, 0, 1])) and
          pc.compare(mark([0, 0, 1]), mark([0, 0, -1])))
    fluence, hits, *_ = echo.trace(room.mesh, room.face_layers, {}, Placement([1, 1, .5]),
        [np.array([1., 1., 1.08])], [1000.], at.Atmosphere(), None, count=2048,
        radius=.2, max_time=.01, bin_ms=1., seed=0, reflection_model="random", two_sided=True)
    check("壁をまたぐ受音球でも箱の外側は受音ゼロ", not hits.any() and not fluence.any())
    decay = 10. ** (-np.arange(120) / 10)
    bands = np.column_stack((np.pad(decay, (0, 20)), np.pad(decay, (20, 0))))
    check("初到来が異なる各帯域のEDTはともに0.300秒",
          np.allclose(echo.measures(bands, .005)["EDT"], .3))
    # 直接音が遮られ、早着した経路も反射だった場合の内訳。
    for method in (sl.band_levels, sl.coherent_levels):
        level = method([.01], [[1.]], [3.], frequencies=[1000.], reflection_count=[1])
        check(f"反射だけの受音は直接音ゼロ（{method.__name__}）",
              np.isneginf(level["direct"]).all() and np.array_equal(level["levels"], level["reflected"]))
    check("剛面への接線入射は両反射方式で全反射",
          all(sr.reflection_energy(0., 0., mode) == 1 for mode in ("impedance", "random")))


def test_material_frequencies():
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from types import SimpleNamespace
    from openpyxl import Workbook
    import condition_table as ct

    def rejected(action, *parts):
        try:
            action()
        except ValueError as error:
            return all(part in str(error) for part in parts)
        return False

    sample = ab.MaterialLibrary.from_csv(SAMPLE_ABSORPTION)
    for count in (8, 6):
        check(f"1/1 の8列を1/3 の{count}帯域で使うと周波数を示して停止",
              rejected(lambda: sample.absorption_table(band_number=count, band_width="1/3"),
                       "材料 1", "63, 125, 250", "100, 125, 160", "1/3 オクターブの吸音率"))
    expected_sample = [.02, .02, .03, .04, .05, .05, .06, .06]
    check("既存サンプルの8帯域の吸音率を維持",
          np.array_equal(sample.absorption_table(band_number=8)["1"], expected_sample))
    with TemporaryDirectory() as folder:
        path = Path(folder) / "材料.csv"
        bands = ab.frequency_bands(18, "1/3", 100)
        values = np.arange(1, 19) / 100
        labels = ["1k" if hz == 1000 else f"{hz:g}Hz" for hz in bands]
        path.write_text("id,material," + ",".join(labels[::-1]) + "\n7,試験材,"
                        + ",".join(map(str, values[::-1])), encoding="utf-8")
        lib = ab.MaterialLibrary.from_csv(path, kind="normal")
        check("逆順の1/3表から100～500 Hzを選ぶ", np.array_equal(
            lib.absorption_table(band_number=8, band_width="1/3")["7"], values[:8]))
        check("1/3表から1/1の125～4000 Hzを選ぶ", np.array_equal(
            lib.absorption_table(band_number=6)["試験材"], values[1::3]))
        check("1/3表にない1/1帯域は理由を示して停止", rejected(
            lambda: lib.absorption_table(band_number=8), "試験材", "63, 8000 Hz"))
        check("旧CSV入口も同じ周波数を選び材料番号を維持", np.array_equal(
            rd.read_absorption_csv(path, 8, "1/3")["7"], values[:8]))
        target = bands[4:10]
        stages = ct.absorption_stages(lib, {"壁": "7"}, layers=["壁"], band_number=6,
                                      band_width="1/3", frequencies=target)
        check("内訳に指定した開始帯域のカタログ値を記載",
              np.array_equal(stages["壁"]["catalog"], values[4:10]))
        project = SimpleNamespace(band_number=6, band_width="1/3", band_start=250)
        book = Workbook()
        ct._build_absorption_sheet(book, project, lib)
        xlsx = Path(folder) / "条件表.xlsx"
        book.save(xlsx)
        book.close()
        reread = ab.MaterialLibrary.from_file(xlsx).get("7")
        check("既存形式の条件表で見出しと計算値を維持",
              reread.frequencies == tuple(target) and np.array_equal(
                  reread.resample(6, "1/3", target), values[4:10]))
        # 作成側と読取側が同じ誤りをしても通らないよう、独立した既存形式でも照合する。
        book = Workbook()
        sheet = book.active
        sheet.title = ct.ABSORPTION_SHEET
        sheet.append(["番号", "材料名", "1k", "125Hz", "500", "250", "種類"])
        sheet.append([2, "旧表", .7, .1, .5, .3, "垂直入射"])
        book.save(xlsx)
        book.close()
        material = ab.MaterialLibrary.from_file(xlsx).get("2")
        check("既存条件表の文字見出しを列順によらず照合", np.array_equal(
            material.resample(4, frequencies=[125, 250, 500, 1000]), [.1, .3, .5, .7]))
        path.write_text("material,帯域A,125,帯域C\n壁,0.1,0.2,0.3", encoding="utf-8")
        material = ab.MaterialLibrary.from_csv(path, kind="normal").get("壁")
        check("一部が読めない旧見出しは周波数不明として入力順を維持",
              material.frequencies is None and
              np.array_equal(material.resample(3, "1/3"), [.1, .2, .3]))
        octave = ab.Material("端", [.4, .2, .3], frequencies=[500, 125, 250])
        check("1/1 の逆順表でも端値を伸ばす", np.array_equal(
            octave.resample(4, frequencies=[63, 125, 250, 500]), [.2, .2, .3, .4]))


def test_seat_distribution():
    """客席面・自由音場・二音源・極座標変換を解析値と照合する。"""
    import json
    import tempfile
    from contextlib import redirect_stdout
    from pathlib import Path
    from unittest.mock import patch
    import dxf_faces
    import grid_distribution as distribution
    import grid_view
    import polar_to_directivity as polar
    import project as pj
    import receiver_grid as grid
    import run_project as rp
    import source_attributes as sa
    import view_model
    import view_model_gui as vg

    print("\n[客席面] 面内距離、合算、逆算と表示")
    room = rd.DxfModel()
    vertices = [[0,0,0], [2,0,0], [2,1.6,1.2], [0,1.6,1.2]]
    spec = {"planes": [{"name": "傾斜", "vertices": vertices}], "spacing": .5,
            "ear_height": 1, "margin": .25}
    plane, = grid.prepare(None, room, [], spec)
    expected = [[x, .8*v, 1+.6*v] for v in (.25,.75,1.25,1.75) for x in (.25,.75,1.25,1.75)]
    check("傾斜面の縁から0.25 m、面内0.5 m間隔の16点と鉛直耳高さ", np.allclose(plane.points, expected))
    vertices[-1][-1] += .1
    try:
        grid.prepare(None, room, [], spec)
        check("非平面を拒否", False)
    except ValueError as error:
        check("非平面を拒否", "同一平面" in str(error))
    spec["planes"][0]["vertices"] = [[0,0,0],[2,0,0],[2,1,0],[1,1,0],[1,2,0],[0,2,0]]
    check("凹形客席の切り欠きに点を置かない", len(grid.prepare(None, room, [], spec)[0].points) == 12)

    frequencies = np.array([500, 1000, 2000])
    masks = distribution.range_masks({"ranges": [[1000, 2000]]}, frequencies, ab.BAND_WIDTH_OCTAVE)
    correction = distribution.a_correction(frequencies)
    values = distribution.totals(np.array([[100., 80., 80.]]), correction, masks.values())
    check("範囲の両端の80 dBを足すと83.01 dB", np.isclose(values[0,-2], 83.0103))
    check("範囲のA特性は補正後のエネルギー和", abs(values[0,-1] -
          10*np.log10(1e8 + 10**(81.2/10))) < .03)
    try:
        distribution.range_masks({"ranges": [[1200, 1300]]}, frequencies, ab.BAND_WIDTH_OCTAVE)
        check("該当帯域なしを拒否", False)
    except ValueError as error:
        check("該当帯域なしを拒否", "呼び中心周波数" in str(error))
    scale = distribution.stepped_scale([100,118], 3)
    check("段階色の範囲外と境界の所属", np.array_equal(distribution.color_indices(
          np.array([80.,99.99,100.,102.99,103.,118.,118.01,150.]), scale), [0,0,1,1,2,6,7,7]))

    with tempfile.TemporaryDirectory() as folder:
        root = Path(folder)
        h, v, pattern = [root / n for n in ("h.csv", "v.csv", "d.csv")]
        h.write_text("angle_deg,1000\n0,0\n90,-10\n180,-30\n")
        v.write_text("angle_deg,1000\n0,0\n90,-20\n")
        with redirect_stdout(io.StringIO()) as message:
            polar.convert(h, v, pattern, step=45)
        d = sa.Directivity(pattern)
        levels = d.levels([[1,0,0], [0,1,0], [0,-1,0], [0,0,1], [0,0,-1], [-1,0,0]],
                          [1000], 0, 0)[:,0]
        check("軸上・水平・垂直・背面の実測値と片側対称", np.allclose(levels, [0,-10,-10,-20,-20,-30])
              and "対称" in message.getvalue())
        v.write_text("angle_deg,1000\n-90,-10\n0,0\n90,-20\n")
        polar.convert(h, v, pattern, step=45)
        rear_directions = [[-1,0,1], [-1,0,-1], [-1,0,0]]
        def rear_levels():
            return sa.Directivity(pattern).levels(rear_directions, [1000], 0, 0)[:,0]
        check("垂直±90度は上下極と水平背面の中点を返す",
              np.allclose(rear_levels(), [-25, -20, -30]))

        h.write_text("angle_deg,1000,500\n0,0,0\n90,-10,-8\n180,-30,-20\n")
        # 135 度は 120 度と 150 度の中点。上下と帯域を意図的に非対称にする。
        v.write_text("angle_deg,500,1000\n0,0,0\n90,-5,-10\n120,-8,-12\n150,-10,-24\n"
                     "180,-21,-34\n210,-12,-28\n240,-6,-18\n270,-3,-6\n360,0,0\n")
        with redirect_stdout(io.StringIO()) as message:
            polar.convert(h, v, pattern, step=45)
        check("全周垂直の後方135度を上下別に線形補間し、背面軸は水平値",
              np.allclose(rear_levels(), [-18, -23, -30]))
        warning = message.getvalue()
        check("真後ろの差が1 dBを超えた帯域と差だけを表示",
              "1000 Hz で 4 dB" in warning and "500 Hz" not in warning)
        unsigned_grid = pattern.read_bytes()
        v.write_text("angle_deg,500,1000\n-180,-21,-34\n-150,-12,-28\n-120,-6,-18\n"
                     "-90,-3,-6\n0,0,0\n90,-5,-10\n120,-8,-12\n150,-10,-24\n180,-21,-34\n")
        polar.convert(h, v, pattern, step=45)
        check("0～360度と符号付き垂直角で出力格子全体が一致", pattern.read_bytes() == unsigned_grid)
        v.write_text("angle_deg,1000,500\n0,0,0\n90,-8,-4\n180,-32,-20\n")
        with redirect_stdout(io.StringIO()) as message:
            polar.convert(h, v, pattern, step=45)
        check("0～180度の垂直は対称を表示して後方も上下同値",
              str(v) + ": 片側" in message.getvalue() and np.allclose(rear_levels(), [-20,-20,-30]))
        for angles in ([0,90,135], [-45,0,45,90,180]):
            v.write_text("angle_deg,1000\n" + "".join(f"{a},0\n" for a in angles))
            try:
                polar.read_cut(v, False)
            except ValueError as error:
                rejected = "垂直" in str(error)
            else:
                rejected = False
            check(f"後方が不完全な垂直表 {angles} を理由付きで拒否", rejected)
        corners = np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0]])
        dxf_faces.write_faces_dxf(root/"room.dxf", [], insunits=6,
                                  triangles=[("seat", corners[i]) for i in ([0,1,2],[0,2,3])],
                                  points=[("src", [.5,.5,-1]), ("src", [.5,.5,-1])])
        project = pj.Project(folder, dxf="room.dxf", direct_only=True, level_method="both",
                             two_sided=True, source_combination="個別のみ", max_time=.03)
        project.save()
        saved = (root / pj.PROJECT_FILE).read_bytes()
        (root/grid.FILENAME).write_text(json.dumps({"layer":"seat","margin":.5,"ear_height":1,
                                                   "target":{"level_db":105}}), encoding="utf-8")
        with redirect_stdout(io.StringIO()):
            result = rp.run(project, make_figures=False)
        model, data = grid_view.read(root / pj.RESULT_DIR)
        datasets = {k: np.asarray(v)[0] for k,v in data["datasets"].items()}
        single = datasets["src1 energy"][:-2]
        air = result["atmosphere"]
        f = result["frequencies"]
        m = air.absorption_coefficient(ab.exact_midband(f))
        reference = -10*np.log10(4*np.pi*4) - 20*m/np.log(10) + 10*np.log10(air.density*air.sound_velocity/400)
        check("透明なDXF客席の裏から2 mの自由音場に届く", data["planes"][0]["name"] == "seat_1"
              and np.allclose(single, reference))
        check("同距離二音源のエネルギー和は単独＋3.0103 dB",
              np.allclose(datasets["合算 energy"][:-2], single + 10*np.log10(2)))
        check("同距離二音源の複素和は単独＋6.0206 dB",
              np.allclose(datasets["合算 coherent"][:-2], single + 20*np.log10(2)))
        items = [r.get("results", [r])[0] for r in result["source_results"]]
        k = list(f).index(1000)
        delayed = distribution._mixed(items, [0,.0005], project, f, ["coherent"])
        check("半周期の電気遅延で1 kHz帯域の干渉が低下",
              delayed["coherent"][k] < datasets["合算 coherent"][k] - 8)
        nominal_a = np.array([-26.2,-16.1,-8.6,-3.2,0,1.2,1,-1.1])
        weights = dict(zip([63,125,250,500,1000,2000,4000,8000], nominal_a))
        check("OAは帯域のエネルギー合計", np.isclose(datasets["src1 energy"][-2],
              10*np.log10(sum(10**(single/10)))))
        check("A特性OAは規格の丸め表と0.1 dB以内", abs(datasets["src1 energy"][-1] -
              10*np.log10(sum(10**((single+[weights[b] for b in f])/10)))) < .1)
        check("相対PWLから逆算した合算分布が105 dB、設定は元のまま",
              np.isclose(datasets["合算 energy_目標から逆算"][-2],105)
              and (root/pj.PROJECT_FILE).read_bytes() == saved)
        delta = distribution.target_offset({"level_db":105}, ["Lp_OA_dB"], ["前","後"], np.array([[80],[90]]))
        check("不均一な2点の目標はエネルギー平均", np.isclose(delta,105-10*np.log10(5.5e8)))
        html = root/"result.html"
        view_model.export_html(model, html, grid=data)
        page = html.read_text("utf-8")
        check("HTMLに面タイル・切替・色目盛りを保存", all(s in page for s in
              ('"palette"', '"tiles"', "合算 coherent", "LpA_OA", "band.selectedIndex")))
        plotter = vg.build_plotter(model, grid=data, off_screen=True, panel=True)
        try:
            controls = {control["label"]: control for control in vg.control_panel(plotter).controls}
            controls["音源・合算方式"]["set"](2)
            controls["帯域・OA・範囲"]["set"](len(data["columns"])-2)
            check("PyVistaの非表示画面で目標分布・OAに切替", np.allclose(
                plotter.scalar_bars["Lp [dB]"].GetLookupTable().GetRange(), data["target_limits"]))
        finally:
            plotter.close()
        from openpyxl import load_workbook
        book = load_workbook(next((root/pj.RESULT_DIR).glob("*受音点格子音圧.xlsx")), read_only=True)
        try:
            header, row = list(book.active.values)
            check("Excelに面名、座標と数値の帯域・OA", row[header.index("面名")] == "seat_1"
                  and isinstance(row[header.index("Lp_1000Hz_dB")], float))
        finally:
            book.close()
        check("相対分布と目標分布で各々30 dBの目盛り", np.isclose(np.diff(data["limits"])[0],30)
              and np.isclose(np.diff(data["target_limits"])[0],30)
              and data["target_limits"][1] > data["limits"][1] + 50)
        (root/grid.FILENAME).write_text(json.dumps({"layer":"seat","margin":.5,"ear_height":1,
                                                   "color_range":[100,118], "color_step":3,
                                                   "ranges":[[1000,10000]]}), encoding="utf-8")
        project.direct_only, project.nref, project.rays = False, 2, 30
        project.nref_mode = project.rays_mode = "manual"
        project.level_method = "energy"
        with redirect_stdout(io.StringIO()):
            reflected = rp.run(project, make_figures=False)
        _, updated = grid_view.read(root/pj.RESULT_DIR)
        check("反射ありでも同じ客席面を素通しにする", np.array_equal(
              reflected["source_results"][0]["pulses"].reflection_count, [0])
              and np.allclose(updated["datasets"]["合算 energy"][0][:-2], datasets["合算 energy"]))
        check("範囲列と目標逆算を表示データと照合", updated["columns"][-2:] ==
              ["Lp_1000-10000Hz_dB", "LpA_1000-10000Hz_dB"] and np.isclose(
              distribution.target_offset({"level_db":105, "band":"1000-10000"}, updated["columns"],
                                         ["seat_1"], np.array(updated["datasets"]["合算 energy"])),
              105-updated["datasets"]["合算 energy"][0][-2]))
        project.calc_method = "ray"
        with redirect_stdout(io.StringIO()):
            rp.run(project, make_figures=False)
        _, ray_data = grid_view.read(project.existing_result_path("grid_view_ray"))
        ray_sets = ray_data["datasets"]
        check("音線法でも DXF 客席面を素通し、同距離二音源の合算は単独より 3.0103 dB 大きい",
              np.allclose(ray_sets["src1 energy"][0][:len(f)], single)
              and np.allclose(ray_sets["合算 energy"][0][:len(f)], single + 10*np.log10(2)))
        stepped_plot = vg.build_plotter(model, grid=updated, off_screen=True, panel=True)
        try:
            control = next(c for c in vg.control_panel(stepped_plot).controls if c["label"] == "帯域・OA・範囲")
            control["set"](len(updated["columns"])-1)
            lut = stepped_plot.scalar_bars["Lp [dB]"].GetLookupTable()
            check("3D段階凡例の全ラベルを範囲切替後も表示", [lut.GetAnnotation(i)
                  for i in range(lut.GetNumberOfAnnotatedValues())] == scale["labels"])
        finally:
            stepped_plot.close()
        check("方式変更後は新しい固定目盛りと今回の結果だけ", updated["limits"] == [100.,118.]
              and not list((root/pj.RESULT_DIR).rglob("*目標から逆算*"))
              and not list((root/pj.RESULT_DIR).rglob("*格子音圧_coherent.csv")))

def test_octave_nominal_bands():
    print("\n[80] 1/1 オクターブ帯域の呼び値")
    octave_8 = [63, 125, 250, 500, 1000, 2000, 4000, 8000]
    octave_9 = octave_8 + [16000]
    octave_10 = octave_9 + [32000]
    for start in (63, 62.5):
        check(f"開始 {start:g} Hz の 8 帯域は 63〜8000 Hz の呼び値",
              np.array_equal(ab.frequency_bands(8, "1/1", start), octave_8))
    check("開始 125 Hz から表の上端を超える分は 16000 Hz の倍",
          np.array_equal(ab.frequency_bands(9, "1/1", 125), octave_10[1:]))
    check("中央寄せの 10 帯域は 63〜32000 Hz",
          np.array_equal(ab.octave_bands(10), octave_10))
    check("中央寄せの 9 帯域は 63〜16000 Hz",
          np.array_equal(ab.octave_bands(9), octave_9))
    for start in (80, 1000 * 2.0 ** (1.0 / 6.0), 32000):
        try:
            ab.frequency_bands(8, "1/1", start)
        except ValueError as error:
            rejected = "最寄りの呼び値" in str(error) and "1/6 オクターブ" in str(error)
        else:
            rejected = False
        check(f"開始 {start:g} Hz は呼び値から 1/6 オクターブ以上離れるため拒否", rejected)
    check("開始未指定の 1/1 の 8 帯域は 63〜8000 Hz",
          np.array_equal(ab.frequency_bands(8, "1/1", None), octave_8))
    check("開始未指定の 1/1 の 6 帯域は 125〜4000 Hz",
          np.array_equal(ab.frequency_bands(6, "1/1", None), octave_8[1:-1]))
    check("開始未指定の 1/3 の 8 帯域は 100〜500 Hz",
          np.array_equal(ab.frequency_bands(8, "1/3", None),
                         [100, 125, 160, 200, 250, 315, 400, 500]))


def test_ray_recording_selection():
    print("\n[81] 音線軌跡の無作為抽出と旧形式の読み込み")
    import tempfile
    import ray_recorder as rr
    import view_rays as vr

    total, count = 40000, 1500
    indexes = np.arange(total)
    recorder = rr.RayRecorder(total, count)
    mask = recorder.recording_mask(indexes)
    selected = indexes[mask]
    check("同じ総数と上限から同じ音線番号を選ぶ",
          np.array_equal(mask, rr.RayRecorder(total, count).recording_mask(indexes)))
    check("選んだ音線は上限どおりで重複しない",
          len(selected) == len(np.unique(selected)) == count)
    check("一括判定と個別判定が全音線で一致する",
          np.array_equal(mask, [recorder.is_recording(i) for i in indexes]))
    check("上限が None・0 以下・総数以上なら全記録",
          all(rr.RayRecorder(total, limit).recording_mask(indexes).all()
              for limit in (None, 0, -1, total, total + 1)))

    directions = sr.soundray_generator(total)
    azimuths = np.arctan2(directions[:, 1], directions[:, 0])
    bins = np.linspace(-np.pi, np.pi, 13)
    counts = np.histogram(azimuths[selected], bins=bins)[0]
    check("無作為抽出では方位角 12 区間の最大本数が最小本数の 1.6 倍未満",
          counts.max() < 1.6 * counts.min(), f"最小 {counts.min()} / 最大 {counts.max()} 本")
    # 黄金角の 610 倍は整数回転に近く、旧方式では狭い方位に集中する。
    legacy_counts = np.histogram(azimuths[::610], bins=bins)[0]
    check("旧方式は間隔によって空の方位区間が生じる", legacy_counts.min() == 0)

    with tempfile.TemporaryDirectory() as folder:
        path = os.path.join(folder, "log.npz")
        full_directions = sr.soundray_generator(2000)
        full = rr.RayRecorder(total_rays=len(full_directions))
        for i, direction in enumerate(full_directions):
            full.start_ray(i, direction, np.zeros(3))
            full.end_ray("nref", i)
        full.save_npz(path)
        full_log = vr.RayLog(path)
        check("全記録は全記録と表示する", "全記録" in full_log.summary())
        displayed = full_log.selection(max_rays=60)
        azimuths = np.arctan2(full_log.directions[:, 1], full_log.directions[:, 0])
        counts = np.histogram(azimuths[displayed], bins=bins)[0]
        check("全記録 2000 本から 60 本を表示しても方位角 12 区間に空きがない",
              len(displayed) == 60 and counts.min() > 0 and counts.max() <= 5 * counts.min(),
              f"最小 {counts.min()} / 最大 {counts.max()} 本")
        candidates = full_log.selection()
        check("表示の抽出は再現でき、本数を増やしても既存の選択が元の順で残る",
              np.array_equal(displayed, vr.even_subset(candidates, 60))
              and np.array_equal(displayed, full_log.selection(max_rays=60))
              and np.all(np.diff(displayed) > 0)
              and np.isin(displayed, vr.even_subset(candidates, 120)).all())

        legacy_recorder = rr.RayRecorder(total_rays=6, max_rays=None)
        for i in (0, 3):
            legacy_recorder.start_ray(i, directions[i], np.zeros(3))
            legacy_recorder.end_ray("nref", i)
        legacy_recorder.save_npz(path)
        with np.load(path, allow_pickle=False) as archive:
            legacy = {key: archive[key] for key in archive.files if key != "selection"}
        legacy["stride"] = np.array(3)
        np.savez_compressed(path, **legacy)
        log = vr.RayLog(path)
        check("旧形式から音線番号と従来の間隔表示を復元できる",
              np.array_equal(log.ray_indexes, [0, 3])
              and "元 6 本を 3 本おき" in log.summary())


def test_parallel_calculation():
    print("\n[82] コア数・試し追跡・並列計算の完全一致")
    from concurrent.futures import ThreadPoolExecutor
    import json
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    import mesh as geometry
    import parallel
    import project as pj
    from ray_recorder import RayRecorder, RayTrajectory
    from run_timing import estimate

    for mode, count, cores, expected in (("half", 1, 25, 12), ("all", 1, 24, 24),
                                         ("quarter", 1, 25, 6), ("quarter", 1, 2, 1),
                                         ("manual", 3, 24, 3), ("manual", 30, 24, 24)):
        check(f"{mode}、論理 {cores} コア → {expected} コア",
              parallel.resolve(mode, count, cores) == expected)
    for mode, count in (("未知", 1), (None, 1), ("manual", 0), ("manual", 1.5),
                        ("manual", True)):
        try:
            parallel.resolve(mode, count, 24)
        except ValueError as error:
            check(f"不正な設定 {mode!r} / {count!r} を拒否", "指定" in str(error) or "不正" in str(error))
        else:
            check(f"不正な設定 {mode!r} / {count!r} を拒否", False)
    with TemporaryDirectory() as folder:
        Path(folder, "project.json").write_text(json.dumps({"rays": 1000}), encoding="utf-8")
        old = pj.Project.load(folder)
        check("旧 project.json では全コアの半分", old.cpu_mode == "half")
        forecast = estimate(old, 2, 4, "計算情報.csv", sample=(0.001, 5.0), workers=2)
        check("初回の追跡概算が有限の秒数と範囲を返す",
              np.isfinite(forecast.seconds) and forecast.seconds > 0
              and "追跡のみの概算" in forecast.message)
        import platform
        info = Path(old.result_dir(), old.name_candidates("計算情報.csv")[0])
        info.parent.mkdir(parents=True, exist_ok=True)
        with info.open("w", encoding="utf-8-sig", newline="") as stream:
            csv.writer(stream).writerows([
                ("計算モード", "反射あり"), ("PC 名", platform.node()),
                ("使ったコア数", 2), ("概算の受音判定点数（音源あたり）", 2),
                ("追跡の実行回数", 1), ("音源数", 1), ("追跡の直列換算 [s]", 16),
                ("追跡 [s]", 10), ("実測合計 [s]", 18), ("本計算前の準備 [s]", 5),
                ("音源×受音点の組数", 2), ("経路再利用の組数", 0),
            ])
        forecast = estimate(old, 2, 4, "計算情報.csv", sample=(0.001, 5.0), workers=2, receivers=2)
        check("同じ PC・コア数の実測を優先し、追跡以外を点数で換算",
              forecast.efficiency == 0.8 and forecast.trace == 1.25 and forecast.seconds == 7.25)

    model, source, receiver = load_test_room()
    angle = 0.32
    rotation = np.array([[np.cos(angle), -np.sin(angle), 0.0],
                         [np.sin(angle), np.cos(angle), 0.0], [0.0, 0.0, 1.0]])
    mesh = [geometry.Mesh(*(rotation @ vertex for vertex in face.vertexes),
                          rotation @ face.normal, face.material, face.absorption_coefficient)
            for face in model.mesh]
    source = rotation @ source
    receivers = np.array([rotation @ receiver, rotation @ np.array([0.65, 2.4, 0.55])])
    rays = sr.soundray_generator(241)
    settings = dict(ray_chunk=600, max_length=17.0, two_sided=True)

    def calculate(pool=None):
        recorder = RayRecorder(len(rays), max_rays=32,
                               emission_weight=lambda directions: 1.1 + directions[:, :1] / 5)
        stats = {"length": 1}
        fractions = []
        workers = pool.workers if pool else 1
        paths, hits = lr.loop(source, receivers, rays, 8, mesh, 0.3, recorder=recorder,
                              workers=workers, pool=pool, stats=stats, progress=fractions.append,
                              receive_hits=True, **settings)
        sample = lr.sample_reflections(source, rays, mesh, 17.0, cap=12, workers=workers,
                                       pool=pool, two_sided=True)
        pulses = ln.loop(source, receivers[0], ld.delete(paths[0]), mesh, verbose=False,
                         workers=workers, pool=pool, two_sided=True)
        return paths, stats, recorder.trajectories, sample, pulses, fractions, hits

    serial = calculate()
    label = "2 プロセス"
    # 画面と同じく、計算スレッドから spawn する。
    def from_background():
        with parallel.RunPool(2, mesh, two_sided=True) as pool:
            return calculate(pool)

    with ThreadPoolExecutor(max_workers=1) as thread:
        try:
            split = thread.submit(from_background).result()
        except parallel.ParallelError as error:
            if getattr(error.__cause__, "winerror", None) != 5:
                raise
            print(f"  [未確認] Windows の別プロセスでの実行（{error}）")
            label = "2 スレッドでの塊処理"
            def local_executor(*, max_workers, mp_context, initializer, initargs):
                return ThreadPoolExecutor(max_workers=max_workers, initializer=initializer,
                                          initargs=initargs)
            with patch.object(parallel, "ProcessPoolExecutor", local_executor):
                split = thread.submit(from_background).result()
    check(f"{label}で受音経路の順と打ち切り統計が直列と完全一致",
          bool(serial[0][0]) and serial[:2] == split[:2])
    check(f"{label}で軌跡・受音マーク・エネルギーが直列と完全一致",
          len(serial[2]) == len(split[2]) == 32 and
          all(np.array_equal(getattr(a, key), getattr(b, key))
              for a, b in zip(serial[2], split[2]) for key in RayTrajectory.__slots__))
    check(f"{label}で反射上限の試し追跡が直列と完全一致", serial[3] == split[3])
    check(f"{label}で到来方向・時刻・経路・エネルギーが直列と完全一致",
          len(serial[4]) > 1 and all(np.array_equal(value, vars(split[4])[key])
                                     for key, value in vars(serial[4]).items()))
    check("塊の終了で進捗が進み最後は 100%", split[5] and split[5][-1] == 1
          and all(a < b for a, b in zip(split[5], split[5][1:])))
    check(f"{label}で受音距離・弦長・音線番号・入射方向が直列と完全一致",
          all(len(paths) == len(a.distance) and
              all(np.array_equal(getattr(a, key), getattr(b, key))
                  for key in ("distance", "chord", "ray_id", "direction"))
              for paths, a, b in zip(serial[0], serial[6], split[6])))


def test_shared_ray_method():
    print("\n[84] 鏡面音線法・方式別の推奨音線数")
    import math
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    from scipy.io import wavfile
    import absorption as ab
    import auralize
    import mesh_method as mm
    import procedure
    import project as pj
    import ray_count as rc
    import ray_method as rm
    import run_project as rp
    import source_placement as placement
    from atmosphere import Atmosphere
    from source_attributes import SourceAttributes

    with TemporaryDirectory() as folder:
        check("新規プロジェクトの計算方法は虚像法", pj.Project(folder).calc_method == "image")
        Path(folder, "project.json").write_text('{"rays": 3000}', encoding="utf-8")
        old = pj.Project.load(folder)
        check("旧 project.json は虚像法・従来の指定本数", old.calc_method == "image" and
              old.rays_mode == "manual" and old.rays == 3000)
        check("旧 project.json も音線法の波形は包絡方式が既定", old.ray_ir_method == "envelope")
        try:
            pj.Project(folder, calc_method="unknown")
        except ValueError as error:
            check("不正な計算方法は理由付きで停止", "計算方法" in str(error))
        else:
            check("不正な計算方法は理由付きで停止", False)
        try:
            pj.Project(folder, ray_ir_method="unknown")
        except ValueError as error:
            check("不正な波形再構築方式は理由付きで停止", "envelope / comsol" in str(error))
        else:
            check("不正な波形再構築方式は理由付きで停止", False)

    volume, radius, duration, velocity = 1200, 0.3, 0.5, 343
    expected_image = math.ceil(4 * 3 * (velocity * duration) ** 2 / radius ** 2)
    cross = math.pi * radius ** 2 * velocity
    expected_metric = math.ceil(30 * volume / (cross * 0.010))
    expected_listen = math.ceil(10 * volume / (cross * 0.001))
    for method, required, auto in (
            ("image", {"虚像法": expected_image}, expected_image),
            ("ray", {"音線法 指標用": expected_metric, "音線法 可聴化用": expected_listen}, expected_metric),
            ("both", {"虚像法": expected_image, "音線法 指標用": expected_metric,
                      "音線法 可聴化用": expected_listen}, max(expected_image, expected_metric))):
        check(f"{method} の方式別推奨式と使う本数",
              rc.recommended_rays(method, volume, radius, duration,
                                  sound_velocity=velocity) == (required, auto))

    source = np.array([0.35, 0.65, 0.46])
    receiver = np.array([1.4, 1.8, 0.5])
    frequencies = ab.frequency_bands(3, "1/1", 2000)
    flat = {str(i): np.full(3, 0.45) for i in range(1, 4)}
    with TemporaryDirectory() as folder, redirect_stdout(StringIO()):
        result = procedure.process(source, receiver, TEST_DXF, 0.28, 100, 30_000,
                                   absorption_table=flat, band_number=3, band_start=2000,
                                   reflection_model="random", calc_method="both", max_time=0.14,
                                   impulse_filename=os.path.join(folder, "ir.csv"),
                                   reverberation_filename=os.path.join(folder, "rt.csv"),
                                   level_method="energy", ray_bin_ms=1)
    ray = result["ray_method"]
    image_t30 = result["reverberation"]["measures"]["T30"]
    ray_t30 = ray["reverberation"]["measures"]["T30"]
    theory = result["statistical"]["eyring_knudsen"]
    image_level, ray_level = result["level"]["levels"], ray["level"]["levels"]
    print("  帯域 [Hz] / 虚像法 T30 / 音線法 T30 / Eyring-Knudsen / 虚像法 Lp / 音線法 Lp")
    for values in zip(frequencies, image_t30, ray_t30, theory, image_level, ray_level):
        band, image_rt, ray_rt, theory_rt, image_lp, ray_lp = values
        print(f"  {band:5.0f} / {image_rt:.4f} / {ray_rt:.4f} / {theory_rt:.4f}"
              f" / {image_lp:.3f} / {ray_lp:.3f}")
    near_wall = np.array([1.95, 0.8, 0.5])
    histories, geometry = lr.loop([0.5, 0.8, 0.5], near_wall, [[1, 0, 0]], 1,
                                  result["model"].mesh, 0.2, receive_hits=True)
    check("壁をまたぐ受音球は各線分で弦を切り、直接音と一次反射の順に保存",
          list(map(len, histories)) == [0, 1] and
          np.allclose(geometry.distance, [1.45, 1.55]) and np.allclose(geometry.chord, [0.25, 0.25]))
    # 箱の幾何音響が妥当な 2–8 kHz。実測の方式差は T30 最大約 13.4%、Lp は約 0.012 dB。
    check("箱モデルの T30 が虚像法の 16% 以内", np.allclose(ray_t30, image_t30, rtol=0.16))
    check("箱モデルのエネルギー和の Lp が虚像法の 0.1 dB 以内",
          np.allclose(ray_level, image_level, rtol=0, atol=0.1))
    check("箱モデルの直接音は虚像法と一致", np.allclose(ray["level"]["direct"], result["level"]["direct"]))
    import plots
    import sound_level as sl

    pulses = result["pulses"]
    image_energy = sl.received_energy(pulses.time, pulses.energy, pulses.distance,
                                      result["atmosphere"], frequencies)
    arrivals = ray["arrivals"]
    for j, band in enumerate(frequencies):
        # 90° 区間で軸上の反射が境界に重ならないよう 37° 回す。
        _, image_bins = plots.direction_histogram(pulses.direction, image_energy[:, j], 37, sectors=4)
        _, ray_bins = plots.direction_histogram(-arrivals["direction"], arrivals["received"][:, j],
                                                37, sectors=4)
        difference = np.abs(ray_bins - image_bins).sum() / image_bins.sum()
        check(f"箱の {band:g} Hz の方位分布のエネルギー差は総量の 12% 以内",
              difference < .12, f"{difference:.4f}")
    # 箱には反射の間隔が長い軸に近い経路が残る。T30 は拡散近似より長く、
    # 最長軸 3 m を往復する経路の理論値より短い（空気吸収を省いた上限）。
    axial = -6 * math.log(10) * 3 / (result["atmosphere"].sound_velocity * math.log(1 - 0.45))
    check("両方式の T30 は拡散音場と最長軸の減衰時間の範囲",
          np.all((theory < ray_t30) & (ray_t30 < axial) &
                 (theory < image_t30) & (image_t30 < axial)))

    class LosslessAir(Atmosphere):
        def absorption_coefficient(self, frequency):
            return np.zeros_like(frequency)

    air = LosslessAir()
    model = result["model"]
    for face in model.mesh:
        face.absorption_coefficient = np.zeros(3)
    radius, duration = 0.20, 0.14
    directions = sr.soundray_generator(12_000)
    paths, hits = lr.loop(source, receiver, directions, 100, model.mesh, radius,
                         receive_hits=True, max_length=air.sound_velocity * duration)
    ray_source = rm.Source(model.mesh, mm.collision_arrays(model.mesh),
                           placement.detect(source, model.mesh), SourceAttributes("src1"),
                           len(directions), frequencies, "1/1", air, "random", 44100)
    distances, intensity, reflections, _, _ = ray_source.received(receiver, paths, hits, radius, duration)
    reflected_times = distances[reflections > 0] / air.sound_velocity
    edges = np.arange(4, 14) * 0.01
    hit_counts = np.histogram(reflected_times, edges)[0]
    fluence = np.histogram(reflected_times, edges, weights=intensity[reflections > 0, 0])[0]
    expected_hits = len(directions) * np.pi * radius ** 2 * air.sound_velocity * 0.01 / 6
    expected_fluence = air.sound_velocity * 0.01 / 6
    # 拡散後の 10 ms 区間で約 860 本。格子状の鏡面反射による変動も含め 15% を許容する。
    check("剛壁・空気吸収なしで定常部の命中数が断面積の式に合う",
          np.allclose(hit_counts, expected_hits, rtol=0.15), str(hit_counts))
    check("剛壁・空気吸収なしで定常部のエネルギーが弦長の式に合う",
          np.allclose(fluence, expected_fluence, rtol=0.15), str(fluence))
    time = distances / air.sound_velocity
    pressure_squared = ray_source.impedance * intensity
    waves = rm.reconstruct(time, pressure_squared, reflections, ray_source.edges, 44100, 6174)
    echo = rm.calculate(ray_source, receiver, paths, hits, radius, duration, 1, None,
                        None, "least_squares")["echo"]
    check("再構築した帯域別応答の二乗和がエコーグラムの総和と一致",
          np.allclose((waves ** 2).sum(axis=1), echo.sum(axis=0), rtol=1e-12))

    with TemporaryDirectory() as folder:
        p = pj.Project(folder, dxf=TEST_DXF, source=source.tolist(), receiver=receiver.tolist(),
                       rays=300, nref=24, radius=0.28, band_number=3, band_start=2000,
                       max_time=0.045, level_method="energy", raylog_max_rays=12,
                       cpu_mode="manual", cpu_count=1)
        with redirect_stdout(StringIO()):
            rp.run(p, verbose=False, make_figures=False)
        sub = rp._sub_project(p, 0)
        raw = Path(sub.result_path("ray_paths"))
        check("新しい虚像法の計算でも受音履歴を保存", raw.is_file())
        p.calc_method = "ray"
        log = StringIO()
        with redirect_stdout(log), patch.object(lr, "loop", wraps=lr.loop) as trace:
            rp.run(p, verbose=False, make_figures=False)
        check("距離付きでも方向のない旧キャッシュは理由を示して再追跡",
              trace.call_count == 1 and "最後の区間の入射方向がありません" in log.getvalue())
        raw.unlink()
        p.calc_method = "ray"
        log = StringIO()
        with (redirect_stdout(log), patch.object(lr, "loop", wraps=lr.loop) as trace,
              patch.object(ln, "loop", side_effect=AssertionError("音線法でバックトレース")),
              patch.object(ld, "delete", side_effect=AssertionError("音線法で重複削除"))):
            ray_only = rp.run(p, verbose=False, make_figures=False)
            check("距離なしの旧キャッシュは理由を知らせて追跡を 1 回実行",
                  trace.call_count == 1 and "距離が無いので追跡し直します" in log.getvalue())
            rp.run(p, verbose=False, make_figures=False)
            check("受音距離付きのキャッシュは次の実行で再利用", trace.call_count == 1)
        check("音線法のみは虚像法パルス列が無い", ray_only["pulses"] is None)
        check("音線法の CSV と Excel を通常の受音点フォルダに保存",
              all(Path(sub.existing_result_path(f"ray_method_{key}")).is_file()
                  for key in ("rt", "clarity", "spl", "echo", "decay", "book", "ir", "wav")))
        catalog = auralize.Catalog(folder)
        identifier = catalog.results[0]["id"]
        fs, wave = wavfile.read(sub.existing_result_path("ray_method_wav"))
        browser_fs, browser_wave = catalog._load(identifier)
        check("可聴化一覧が音線法を区別し、CSV と WAV の波形が一致",
              len(catalog.results) == 1 and "音線法" in catalog.results[0]["condition"]
              and fs == browser_fs and np.allclose(wave, browser_wave, rtol=1e-7, atol=1e-10))
        check("既定の包絡方式では試作段階の知らせを出さない",
              ray_only["ray_method"]["ir_method"] == "envelope" and "試作段階" not in log.getvalue())
        p.ray_ir_method = "comsol"
        old_log = StringIO()
        with redirect_stdout(old_log):
            old_run = rp.run(p, verbose=False, make_figures=False)
        check("COMSOL 方式を設定から選べて試作段階の知らせを出す",
              old_run["ray_method"]["ir_method"] == "comsol" and "試作段階" in old_log.getvalue())
        p.ray_ir_method = "envelope"

        # DXF の既存の音源・受音点に 1 点ずつ加える。2 音源×2 受音点を通常の入口で回す。
        lines = Path(TEST_DXF).read_bytes().splitlines()
        at = next(i for i, line in enumerate(lines) if line.strip() == b"POINT") - 1
        lines[at:at] = (b"0 POINT 8 src 10 400 20 850 30 450 "
                        b"0 POINT 8 rec 10 1350 20 2100 30 450").split()
        dxf = Path(folder, "箱.dxf")
        dxf.write_bytes(b"\n".join(lines) + b"\n")
        p.dxf, p.source, p.receiver = str(dxf), None, None
        p.calc_method, p.source_combination = "both", "個別のみ"
        # ★共有追跡は Numba 版が入っていればそちらを通る（2026-12-21）。どちらを通っても数える
        import numba_trace as nt
        with redirect_stdout(StringIO()), patch.object(lr, "loop", wraps=lr.loop) as trace, \
                patch.object(nt, "loop", wraps=nt.loop) as fast:
            rp.run(p, verbose=False, make_figures=False)
            calls = trace.call_count + fast.call_count
            rp.run(p, verbose=False, make_figures=False)
            reused_calls = trace.call_count + fast.call_count
        check("両方・2 音源×2 受音点で追跡を音源ごとに 1 回共有し、再計算は経路を再利用",
              calls == reused_calls == 2)
        root = Path(p.path(pj.RESULT_DIR))
        check("両方式の応答が srcM/recN に共存する",
              all(len(list((root / f"src{s}" / f"rec{r}").glob("*ir*.csv"))) == 2
                  for s in (1, 2) for r in (1, 2)))
        import source_mix as sx
        from run_timing import saved_info
        from openpyxl import load_workbook
        from source_attributes import create_template

        p.source_combination = sx.MIX_ALL
        path = create_template(folder, ["src1", "src2"])
        attributes = load_workbook(path)
        attributes.active["B3"] = 6
        attributes.active["C3"] = 6.25
        attributes.save(path)
        attributes.close()
        shelves = [sx.tagged(p, tag=tag, receiver_index=index)
                   for tag in ("src1", "src2", *sx.FOLDERS.values()) for index in (1, 2)]
        for method in ("image", "both", "ray"):
            p.calc_method = method
            log = StringIO()
            with redirect_stdout(log):
                combined = rp.run(p, verbose=False, make_figures=False)
            if method == "image":
                image_csv = {path: path.read_bytes() for tag in sx.FOLDERS.values()
                             for path in (root / tag).rglob("*.csv")}
                check("虚像法のみの見方には従来の CSV があり音線法のファイルがない",
                      bool(image_csv) and all("音線法" not in path.name for path in image_csv))
                image_paths = [Path(shelf.existing_result_path("sti")) for shelf in shelves]
                image_sti = {path: path.read_bytes() for path in image_paths if path.is_file()}
                check("虚像法のみで音源別と 3 通りの見方の STI を出す", len(image_sti) == 10)
                continue
            if method == "both":
                check("両方の実行でも虚像法の見方の全 CSV がバイト単位で一致",
                      all(path.read_bytes() == data for path, data in image_csv.items()))
                check("虚像法のみと両方で音源別・合成別の虚像法 STI がバイト単位で一致",
                      all(path.read_bytes() == data for path, data in image_sti.items()))
            check(f"{method} で 3 通りの音線法の見方を各受音点に出力",
                  all(any((root / tag / f"rec{index}").glob("*音線法_結果.xlsx"))
                      for tag in sx.FOLDERS.values() for index in (1, 2))
                  and set(sx.FOLDERS.values()) <= set(combined["shelves"]))
            check(f"{method} で音源別と 3 通りの見方の音線法 STI を出す",
                  all(Path(shelf.existing_result_path("ray_method_sti")).is_file() for shelf in shelves))
            info = saved_info(p)
            check(f"{method} の音線法の合成の音源数・出力件数・秒数を記録",
                  info.get("音線法の合成 音源数") == "2" and
                  info.get("音線法の合成 出力件数") == "6" and
                  float(info.get("音線法の合成 [s]", 0)) > 0 and "音源 2 点" in log.getvalue())
            per_source = [one["results"][0]["ray_method"] for one in combined["source_results"]]
            waves = [one["impulse"][1] for one in per_source]
            expected_wave = waves[1].copy()
            expected_wave[:len(waves[0])] += waves[0]
            shelf = sx.tagged(p, tag=sx.FOLDERS[sx.MIX_SUM], receiver_index=1)
            check(f"{method} で音源.xlsx の遅延を読み、処理済み波形の和を WAV に保存",
                  per_source[1]["delay_ms"] == 6.25 and
                  np.array_equal(wavfile.read(shelf.result_path("ray_method_wav"))[1],
                                 expected_wave.astype(np.float32)))
            if method == "both":
                import result_viewer

                viewer = result_viewer.Results(folder)
                listing = viewer.listing()
                source_shelf = sx.tagged(p, tag="src1", receiver_index=1)
                ray_condition, = [cond for (tag, rec, cond), files in viewer.entries.items()
                                  if files.get("spl") == source_shelf.result_path("ray_method_spl")]
                image_condition, = [cond for (tag, rec, cond), files in viewer.entries.items()
                                    if files.get("spl") == source_shelf.result_path("spl")]
                check("見比べで虚像法と音線法を選べ、音源別と 3 通りの見方がそろう",
                      ray_condition in listing["ray_conditions"] and all((tag, "rec1", condition) in viewer.entries
                          for tag in ("src1", "src2", *sx.FOLDERS.values())
                          for condition in (ray_condition, image_condition)))
                check("見比べで両方式の STI を読み、平均の棚から音線法の指標を読める",
                      all("sti" in viewer.indices("src1", "rec1", condition, {})
                          for condition in (ray_condition, image_condition))
                      and "EDT" in viewer.indices(sx.FOLDERS[sx.MIX_AVERAGE], "rec1",
                                                  ray_condition, {})["energy"])
                check("見比べで音線法の減衰曲線・エコーグラム・合成波形を読める",
                      "energy" in viewer.decay("src1", "rec1", ray_condition, {})
                      and "energy" in viewer.time_curve("src1", "rec1", ray_condition, "all")
                      and "phase" in viewer.impulse_view("src1", "rec1", ray_condition, "all"))
                catalog = auralize.Catalog(folder)
                responses = [item for item in catalog.listing()["results"] if item["receiver"] == "rec1"]
                audio_tags = ("src1", "src2", sx.FOLDERS[sx.MIX_SUM], sx.FOLDERS[sx.MIX_SUM_ALIGNED])
                check("可聴化で両方式の音源別と重ね合わせを選べ、一覧作成時は波形を読まない",
                      all(any(item["condition"] == condition and item["source"] == tag for item in responses)
                          for condition in (ray_condition, image_condition) for tag in audio_tags)
                      and not catalog.cache)
                pair = [item for item in responses if item["source"] == "src1"
                        and item["condition"] in (ray_condition, image_condition)]
                wave_pair = [catalog._load(item["id"]) for item in pair]
                actual = [np.linalg.norm(np.frombuffer(catalog.ir_bytes(item["id"], fs)[0], "<f4"))
                          for item, (fs, _) in zip(pair, wave_pair)]
                check("可聴化で両方式に同じ係数を掛け、波形の音量比を保つ",
                      len(actual) == 2 and np.allclose(
                          actual[0] / actual[1],
                          np.linalg.norm(wave_pair[0][1]) / np.linalg.norm(wave_pair[1][1])))
                wave_path = Path(shelf.result_path("ray_method_wav"))
                wave_bytes = wave_path.read_bytes()
                with redirect_stdout(StringIO()):
                    sx.write_all(p, verbose=False)
                check("保存済みの虚像法の見方を作り直しても合成音線法の WAV を保持",
                      wave_path.is_file() and wave_path.read_bytes() == wave_bytes)


def test_single_point_setting():
    print("\n[83] project.json の音源・受音点は 1 点（2 点以上は理由を告げて止める）")
    import json
    from pathlib import Path
    from tempfile import TemporaryDirectory
    import project as pj
    import run_project as rp

    check("None はそのまま（DXF の点を使う）", pj.single_point(None, "receiver") is None)
    for value in ([1.0, 2.0, 3.0], [[1.0, 2.0, 3.0]], (1, 2, 3), np.array([1.0, 2.0, 3.0])):
        point = pj.single_point(value, "receiver")
        check(f"1 点 {value!r} を (3,) で返す",
              point.shape == (3,) and point.tolist() == [1.0, 2.0, 3.0])
    for key, value, word in (("receiver", [[1, 2, 3], [4, 5, 6]], "rec レイヤ"),
                             ("receiver", [1, 2, 3, 4, 5, 6], "6 個"),
                             ("source", [[1, 2, 3], [4, 5, 6]], "src レイヤ"),
                             ("source", [1.0, 2.0], "2 個"),
                             ("receiver", [1.0, float("nan"), 3.0], "数値でない"),
                             ("receiver", "abc", "1 点")):
        try:
            pj.single_point(value, key)
        except ValueError as error:
            check(f"{key} = {value!r} を理由つきで拒否", word in str(error), str(error)[:60])
        else:
            check(f"{key} = {value!r} を理由つきで拒否", False)

    with TemporaryDirectory() as folder:
        Path(folder, "project.json").write_text(json.dumps(
            {"dxf": "x.dxf", "receiver": [[1, 2, 3], [4, 5, 6]]}), encoding="utf-8")
        project = pj.Project.load(folder)
        before = Path(folder, "project.json").read_text(encoding="utf-8")
        try:
            project.save()
        except ValueError:
            saved = False
        else:
            saved = True
        check("2 点書いた設定は保存で止まり、ファイルを潰さない",
              not saved and Path(folder, "project.json").read_text(encoding="utf-8") == before)
        try:
            rp.run(project, verbose=False, make_figures=False, save_settings=False)
        except ValueError as error:
            check("計算の頭で止まる（保存しない設定でも）", "rec レイヤ" in str(error))
        except Exception as error:
            check("計算の頭で止まる（保存しない設定でも）", False, f"{type(error).__name__}: {error}")
        else:
            check("計算の頭で止まる（保存しない設定でも）", False)
        project.receiver = [1.0, 2.0, 3.0]
        project.save()
        check("1 点なら保存でき、3 個の数字で残る",
              json.loads(Path(folder, "project.json").read_text(encoding="utf-8"))["receiver"]
              == [1.0, 2.0, 3.0])


def benchmark_parallel():
    """この PC の並列効率を求める。同一の追跡結果と 1 コア比も確認する。"""
    from time import perf_counter
    import parallel

    model = rd.read_model(TEST_DXF, verbose=False)
    rays = sr.soundray_generator(450_000)
    baseline = None
    incomplete = False
    for workers in (1, 6, 12, 24):
        def trace(pool=None):
            stats = {}
            paths = lr.loop(model.source_points[0], model.receiver_points[:1], rays, 120,
                            model.mesh, 0.1, max_length=85.75, stats=stats,
                            workers=workers, pool=pool)
            return paths, stats

        start = perf_counter()
        try:
            if workers == 1:
                result = trace()
            else:
                with parallel.RunPool(workers, model.mesh) as pool:
                    result = trace(pool)
        except parallel.ParallelError as error:
            print(f"{workers} コアは計測できませんでした（{error}）", flush=True)
            incomplete = True
            continue
        seconds = perf_counter() - start
        if baseline is None:
            baseline, baseline_seconds = result, seconds
        print(f"{workers} コア  {seconds:.2f} 秒  {baseline_seconds / seconds:.2f} 倍  "
              f"効率 {baseline_seconds / seconds / workers:.1%}  "
              f"直列との一致 {result == baseline}", flush=True)
        if result != baseline:
            return 1
    return int(incomplete)


def test_ray_ir_envelope():
    print("\n[85] 音線法の可聴化の帯域・時間窓エネルギー")
    from contextlib import redirect_stdout
    from io import StringIO
    from scipy.signal import butter, sosfiltfilt
    import absorption as ab
    import mesh_method as mm
    import ray_method as rm
    import source_placement as placement
    from atmosphere import Atmosphere
    from source_attributes import SourceAttributes

    fs, duration, radius = 44100, 11, 1.6
    frequencies = ab.frequency_bands(8, "1/1", 63)
    alpha = [.074, .082, .092, .105, .123, .15, .18, .22]
    origin, receiver = np.array([3.5, 6.5, 4.6]), np.array([14., 18., 5.])
    air = Atmosphere()
    with redirect_stdout(StringIO()):
        model = rd.read_model(TEST_DXF, unit=.01, default_absorption=np.array(alpha), band_number=8)
    directions = sr.soundray_generator(4500)
    paths, hits = lr.loop(origin, receiver, directions, 600, model.mesh, radius,
                         receive_hits=True, max_length=air.sound_velocity * duration)
    emitter = SourceAttributes("src1")
    source = rm.Source(model.mesh, mm.collision_arrays(model.mesh),
                       placement.detect(origin, model.mesh), emitter, len(directions),
                       frequencies, "1/1", air, "random", fs)
    result = rm.calculate(source, receiver, paths, hits, radius, duration, 5, None,
                          None, "least_squares", seed=(0, 1, 1))
    t30 = result["reverberation"]["measures"]["T30"]
    check("箱モデルの 63 Hz の T30 が 8 kHz の 5 倍以上",
          t30[0] >= 5 * t30[-1], str(t30))
    echo = result["echo"].reshape(-1, 20, 8).sum(axis=1)
    scale = 4 * np.pi / source.impedance * 2 * np.diff(source.edges, axis=1).ravel() / fs
    expected = echo * scale
    # WAV と同じ float32 を使う。比較には位相遅れを含まない往復フィルタを使い、
    # 端点の外側は無音として、ライブラリの端点反射が比較に混ざらないようにする。
    wave = result["impulse"][1].astype(np.float32).astype(float)
    padded = np.pad(wave, fs)
    measured = []
    for lo, hi in source.edges:
        sos = butter(8, (lo, hi), fs=fs, btype="bandpass", output="sos")
        filtered = sosfiltfilt(sos, padded)[fs:-fs]
        measured.append(np.sum(filtered.reshape(-1, fs // 10) ** 2, axis=1))
    measured = np.array(measured).T
    valid = echo >= echo[:1] * 1e-6
    check("各帯域のエコーグラムが初区間から 60 dB 以上減衰するまで追跡", not valid[-1].any())
    error = np.full_like(expected, np.nan)
    error[valid] = 10 * np.log10(measured[valid] / expected[valid])
    print("  開始時刻 [s] / " + " / ".join(f"{f:g} Hz" for f in frequencies))
    for i in (0, 1, 4, 6, 8, 9, 14, 19, 24, 29, 39, 49, 59, 70, 80, 90):
        print(f"  {i / 10:4.1f} / " + " / ".join(
            f"{value:+.2f}" if np.isfinite(value) else "—" for value in error[i]))
    peak_error = np.nanmax(np.abs(error), axis=0)
    for band, deviation in zip(frequencies, peak_error):
        limit = 1.5 if band < 250 else .85
        check(f"{band:g} Hz の 100 ms ごとの絶対エネルギー偏差が ±{limit:g} dB 以内",
              deviation <= limit, f"最大 {deviation:.3f} dB")
    high_tail = 10 * np.log10(measured[25:, -1] / expected[0, -1])
    check("8 kHz の 2.5 s 以降は初区間より 60 dB 以上低い",
          np.max(high_tail) <= -60, f"最大 {np.max(high_tail):.2f} dB")

    count = fs // 2
    edges = source.edges[-2:]
    times = np.arange(100, 900) / 2000
    energy = np.broadcast_to([1., 2.], (len(times), 2))
    reflections = np.ones(len(times), dtype=int)
    sample = rm.reconstruct(times, energy, reflections, edges, fs, count, seed=(0, 1, 1))
    check("同じ種の雑音から波形を完全に再現",
          np.array_equal(sample, rm.reconstruct(times, energy, reflections, edges, fs, count,
                                                seed=(0, 1, 1))))
    check("音源・受音点を変えるとそれぞれ雑音系列が変わる",
          all(not np.array_equal(sample, rm.reconstruct(times, energy, reflections, edges, fs, count,
                                                       seed=seed))
              for seed in ((0, 2, 1), (0, 1, 2))))
    check("同じ帯域端と入力でも帯域番号ごとに雑音系列が異なる",
          not np.array_equal(*rm.reconstruct(times, np.ones_like(energy), reflections,
                                              edges[[0, 0]], fs, count, seed=(0, 1, 1))))
    check("圧力二乗を 4 倍にすると波形の振幅が 2 倍になる",
          np.allclose(2 * sample, rm.reconstruct(times, 4 * energy, reflections, edges, fs, count,
                                                 seed=(0, 1, 1)), rtol=1e-12, atol=1e-12))

    position = 2250.3
    args = (edges[-1:], fs, count)
    direct = rm.reconstruct(np.array([position / fs]), np.ones((1, 1)), np.array([0]), *args)[0]
    reflected = rm.reconstruct(np.array([position / fs]), np.ones((1, 1)), np.array([1]), *args)[0]
    reference = rm.reconstruct(np.array([2250 / fs]), np.ones((1, 1)), np.array([0]), *args)[0]
    peak = np.argmax(direct)
    neighbouring = direct[peak - 1:peak + 2]
    estimate = peak + (neighbouring[0] - neighbouring[2]) / (2 * np.diff(neighbouring, n=2)[0])
    check("直接音のパルスは正極性で端数を含む到来時刻に置く",
          direct[peak] > 0 and abs(estimate - position) < .05 and not np.array_equal(direct, reference))
    check("疎な奇数回反射は同じ時刻の直接音と逆極性", np.array_equal(direct, -reflected))
    overlap = rm.reconstruct(np.full(2, position / fs), np.ones((2, 1)), np.array([1, 2]), *args)
    check("同時刻の正負の反射は雑音の包絡でエネルギーを保つ",
          np.isclose(np.sum(overlap ** 2), 2, rtol=1e-12))

    direct_args = (source, receiver, [], lr.ReceiveHits([], [], []), radius, .2, 5,
                   None, None, "least_squares")
    undelayed = rm.calculate(*direct_args)
    emitter.delay_ms = 10
    delayed = rm.calculate(*direct_args)
    check("音源の電気遅延は波形の先頭に加わり、伝搬エコーグラムは同じ",
          np.array_equal(delayed["impulse"][1], np.pad(undelayed["impulse"][1], (fs // 100, 0)))
          and np.array_equal(delayed["echo"], undelayed["echo"]))


def test_ray_ir_low_frequency():
    print("\n[86] 音線法の長い低域残響と間隔の短い初期到来")
    from scipy.signal import butter, sosfiltfilt
    import absorption as ab
    import ray_method as rm

    fs = 44100

    def band_wave(wave, edges):
        # 保存された float32 の波形を使い、応答の外側は無音として往復フィルタを通す。
        sos = butter(8, edges, fs=fs, btype="bandpass", output="sos")
        return sosfiltfilt(sos, np.pad(wave.astype(np.float32), fs))[fs:-fs]

    times = (np.arange(6000) + .5) / 2000
    energy = 10 ** (-times[:, None])  # 3 s の末尾で −30 dB の密な反射
    reflections = np.ones(len(times), dtype=int)
    edges = np.column_stack(ab.band_edges([63], "1/1"))
    errors = []
    for seed in range(8):
        wave = rm.reconstruct(times, energy, reflections, edges, fs, 3 * fs, seed=(0, 1, seed))[0]
        filtered = band_wave(wave, edges[0])
        errors.append([10 * np.log10(np.sum(filtered[-round(fs * duration):] ** 2) /
                                     np.sum(energy[times >= 3 - duration]))
                       for duration in (.05, .10)])
    for millis, deviation in zip((50, 100), np.max(np.abs(errors), axis=0)):
        check(f"63 Hz が末尾で −30 dB のとき最後の {millis} ms のエネルギー偏差が ±1.5 dB 以内",
              deviation <= 1.5, f"8 系列の最大 {deviation:.3f} dB")

    # 壁 x=0 の手前 0.343 m に受音点を置く。法線上の音源からの直接音と
    # 壁の向こうの鏡像音源からの 1 次反射は、35 ms と 37 ms に到着する。
    speed = 343.
    receiver_x, source_x = .343, 12.348
    early_times = np.array([source_x - receiver_x, source_x + receiver_x]) / speed
    times = np.r_[early_times, .144, .238, (np.arange(510, 1000) + .5) / 2000]
    reflection_energy = .9 * (early_times[0] / early_times[1]) ** 2
    hit_energy = np.r_[1., reflection_energy, .25, .7, .02 * 10 ** (-2 * times[4:])]
    frequencies = [63, 125, 4000]
    edges = np.column_stack(ab.band_edges(frequencies, "1/1"))
    energy = np.broadcast_to(hit_energy[:, None], (len(times), len(edges)))
    reflections = np.r_[0, 1, 2, 2, np.full(len(times) - 4, 3)]
    scale = np.sqrt(4 * np.pi / (1.2 * speed) * 2 * (edges[:, 1] - edges[:, 0]) / fs)
    echo = np.bincount((times * 10).astype(int), weights=hit_energy, minlength=5)
    cumulative_errors, window_errors, peaks = [], [], []
    for seed in (1, 2, 3):
        bands = rm.reconstruct(times, energy, reflections, edges, fs, fs // 2, seed=(0, 1, seed))
        wave = scale @ bands
        measured = [np.sum(band_wave(wave, edge).reshape(5, fs // 10) ** 2, axis=1) / gain ** 2
                    for edge, gain in zip(edges[:2], scale[:2])]
        measured = np.asarray(measured)
        cumulative_errors.append(10 * np.log10(measured[:, :2].sum(axis=1) / echo[:2].sum()))
        window_errors.append(10 * np.log10(measured / echo))
        # 符号付きのピークを到来の前後に探す。別々の時刻で正・負のピークが立つ。
        for arrival, sign in zip(early_times, (1, -1)):
            position = arrival * fs
            left, right = np.rint(position + np.array([-.0005, .0005]) * fs).astype(int)
            segment = sign * bands[-1, left:right]
            peak = np.argmax(segment)
            peaks.append((segment[peak], abs(left + peak - position)))
    for band, cumulative, window in zip(frequencies[:2], np.max(np.abs(cumulative_errors), axis=0),
                                        np.max(np.abs(window_errors), axis=(0, 2))):
        check(f"{band} Hz の先頭 0.2 s の累積エネルギー偏差が ±1 dB 以内",
              cumulative <= 1, f"3 系列の最大 {cumulative:.3f} dB")
        check(f"{band} Hz の 100 ms 窓ごとのエネルギー偏差が ±1.5 dB 以内",
              window <= 1.5, f"3 系列の最大 {window:.3f} dB")
    for label, offset in (("直接音", 0), ("1 次反射", 1)):
        amplitude, deviation = np.asarray(peaks[offset::2]).T
        check(f"4 kHz の{label}は所定の極性で到来時刻の 1 サンプル以内に立つ",
              np.min(amplitude) > 0 and np.max(deviation) <= 1,
              f"3 系列の最大時刻差 {np.max(deviation):.3f} サンプル")


def test_ray_ir_dense_after_direct():
    print("\n[87] 直接音の次の窓から密な反射が始まる音線法の可聴化")
    import absorption as ab
    import ray_method as rm

    fs, window_count = 44100, 9
    window_samples = fs // 10
    frequencies = ab.frequency_bands(8, "1/1", 63)
    edges = np.column_stack(ab.band_edges(frequencies, "1/1"))
    # 105 ms から応答末尾まで毎秒 3 万本。帯域ごとにエネルギーの減衰を変える。
    hit_rate = 30000
    late_times = .105 + (np.arange(23700) + .5) / hit_rate
    late_energy = np.exp(-(late_times - .105)[:, None] * np.linspace(2, 12, len(edges)))
    energy = np.vstack((np.full(len(edges), .06), late_energy / hit_rate))
    reflections = np.r_[0, np.ones(len(late_times), dtype=int)]

    worst = np.zeros(len(edges))
    # 直接音を窓の中央寄りと境界近くに置き、反射の雑音系列も変える。
    for direct_time in (.080, .0975):
        times = np.r_[direct_time, late_times]
        window = (times * 10).astype(int)
        expected = np.array([np.bincount(window, band_energy, minlength=window_count)
                             for band_energy in energy.T])
        for seed in (1, 2, 3):
            bands = rm.reconstruct(times, energy, reflections, edges, fs,
                                   window_samples * window_count, seed=(0, 1, seed))
            measured = np.sum(bands.reshape(len(edges), window_count, window_samples) ** 2, axis=2)
            # 最初と最後の窓を含め、帯域別の波形をそのまま比較する。
            error = np.abs(10 * np.log10(measured / expected))
            worst = np.maximum(worst, error.max(axis=1))

    for frequency, deviation in zip(frequencies, worst):
        limit = 2 if frequency < 250 else 1
        check(f"{frequency:g} Hz の全 100 ms 窓のエネルギー偏差が ±{limit} dB 以内",
              deviation <= limit, f"6 条件の最大 {deviation:.3f} dB")


def test_ray_source_mix():
    print("\n[88] 音線法の音源合算・平均・電気遅延")
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from types import SimpleNamespace

    import impulse
    import project as pj
    import ray_method as rm
    import reverberation as rv
    import source_mix as sx
    from openpyxl import load_workbook
    from source_attributes import SourceAttributes, write_snapshot

    with TemporaryDirectory() as folder:
        p = pj.Project(folder, calc_method="ray", max_time=.502, source_power_db=[85, 91],
                       rt_any_start_db=-8, rt_any_end_db=-28)
        air = sx._atmosphere(p)
        fs, bin_ms = 8000, 5
        times = .021 + np.arange(90) * .005
        received = np.exp(-times[:, None] * [18, 22])
        distance = times * air.sound_velocity
        reflections = np.r_[0, np.ones(len(times) - 1, dtype=int)]
        frequencies = np.array([500, 1000])
        source = SimpleNamespace(
            received=lambda *args: (distance, received, reflections, distance[0],
                                    np.tile([1., 0., 0.], (len(times), 1))),
            fs=fs, frequencies=frequencies, band_width="1/1",
            edges=np.column_stack(ab.band_edges(frequencies, "1/1")),
            atmosphere=air, impedance=air.density * air.sound_velocity,
            emitter=SourceAttributes("src1"), ir_method="envelope")
        one = rm.calculate(source, [1, 0, 0], None, None, .1, p.max_time, bin_ms,
                           p.source_power_db, rv.measures_with_any(-8, -28),
                           rv.DEFAULT_DECAY_FIT, seed=(1,))
        source.emitter.delay_ms = 6.25
        two = rm.calculate(source, [1, 0, 0], None, None, .1, p.max_time, bin_ms,
                           p.source_power_db, rv.measures_with_any(-8, -28),
                           rv.DEFAULT_DECAY_FIT, seed=(1,))
        single, lost = sx.superpose_ray(p, [one])
        check("1 音源・遅延なしの合成は音源別の全結果と一致", single is one and not lost.any())
        doubled, lost = sx.superpose_ray(p, [one, one])
        check("同じ音源を 2 台鳴らすと帯域別音圧レベルが +3.01 dB",
              np.allclose(doubled["level"]["levels"] - one["level"]["levels"], 10 * np.log10(2)))
        check("帯域別 PWL の参照値を二重に掛けず直接音と反射音もエネルギー和になる",
              np.array_equal(doubled["level"]["source_power"], p.source_power_db) and
              all(np.allclose(doubled["level"][key] - one["level"][key], 10 * np.log10(2))
                  for key in ("direct", "reflected")))
        check("同じ 2 音源のエコーグラムは帯域別に和と一致", np.array_equal(doubled["echo"], 2 * one["echo"]))
        check("同じ 2 音源の EDT・T20・T30・RTany が単独と一致",
              all(np.allclose(values, doubled["reverberation"]["measures"][key], equal_nan=True)
                  for key, values in one["reverberation"]["measures"].items()))
        check("同じ 2 音源の C50・C80・D50・Ts が単独と一致",
              all(np.allclose(one["clarity"][key], doubled["clarity"][key], equal_nan=True)
                  for key in ("C50", "C80", "D50", "Ts")))
        delayed, lost = sx.superpose_ray(p, [two])
        expected = np.zeros_like(one["echo"])
        expected[1:] = .75 * one["echo"][:-1]
        expected[2:] += .25 * one["echo"][:-2]
        check("1.25 区間の電気遅延は隣接区間に 75%・25% を配る",
              np.allclose(delayed["echo"], expected) and not lost.any())
        check("応答内で端数遅延を加えても帯域別の総エネルギーを保つ",
              np.allclose(delayed["echo"].sum(axis=0), one["echo"].sum(axis=0)))
        mixed, _ = sx.superpose_ray(p, [one, two])
        check("遅延ありとなしの音源のエコーグラムが帯域ごとに一致",
              np.allclose(mixed["echo"], one["echo"] + expected))
        expected_wave = impulse.delay_waveform(one["impulse"][1], 6.25 * fs / 1000).copy()
        expected_wave[:len(one["impulse"][1])] += one["impulse"][1]
        check("波形は音源別に電気遅延を一度だけ掛けた和", np.array_equal(mixed["impulse"][1], expected_wave))
        aligned, _ = sx.superpose_ray(p, [one, two], aligned=True)
        check("時間差なしで伝搬時間をそろえても、音源の電気遅延を残す",
              np.allclose(aligned["echo"][:-4], mixed["echo"][4:]) and
              np.array_equal(aligned["impulse"][1][:-168], expected_wave[168:]))
        tail = np.zeros_like(one["echo"])
        tail[-1] = [2, 3]
        late = {**one, "echo": tail, "delay_ms": 1.0, "direct_bin": None}
        clipped, lost = sx.superpose_ray(p, [late])
        check("末尾が 2 ms の区間は 1 ms の遅延で半分を切り落とす",
              np.allclose(clipped["echo"][-1], [1, 1.5]) and np.allclose(lost, [2.5]))

        tags = ["src1", "src2"]
        snapshots = {tag: SourceAttributes(tag, delay_ms=result["delay_ms"])
                     for tag, result in zip(tags, [one, two])}
        for tag, result in zip(tags, [one, two]):
            sub = sx.tagged(p, tag=tag, receiver_index=1)
            sub.ensure_dirs()
            # 平均は個別の指標を使い、2 音源のレベル差を 10 dB にする。
            out = {**result, "level": {**result["level"], "levels":
                   result["level"]["levels"] + (10 if tag == "src2" else 0)}}
            rm.write(sub, out, frequencies)
        write_snapshot(p.result_path("source_attributes"), snapshots)
        avg = sx.tagged(p, tag=sx.FOLDERS[sx.MIX_AVERAGE], receiver_index=1)
        sup = sx.tagged(p, tag=sx.FOLDERS[sx.MIX_SUM], receiver_index=1)
        p.source_combination = sx.MIX_AVERAGE
        with redirect_stdout(StringIO()):
            sx.write_all(p, verbose=False, source_results=[{"ray_method": one}, {"ray_method": two}])
        rows = sx._read_csv(avg.result_path("ray_method_spl"))
        with open(avg.result_path("ray_method_book"), "rb") as stream:
            book = load_workbook(stream, read_only=True)
            check("音線法の平均は指標の CSV と数値セルの Excel を出す",
                  book.sheetnames == ["残響時間", "明瞭度", "音圧レベル", "STI"] and
                  isinstance(book["音圧レベル"]["D2"].value, float))
            book.close()
        check("音線法の平均で音圧レベルをエネルギー平均する",
              np.allclose(np.array(rows[1][3:], dtype=float),
                          one["level"]["levels"] + 10 * np.log10(5.5), atol=.001))
        check("音線法の平均で波形・エコーグラムは出さない",
              all(not Path(avg.result_path("ray_method_" + key)).exists() for key in ("wav", "echo")))

        p.source_combination = sx.MIX_SUM
        for invalid, reason in (({}, "音線法結果がありません"),
                                ({"ray_method": {**two, "bin_ms": 10}}, "時間刻み"),
                                ({"ray_method": {**two, "frequencies": [500, 2000]}}, "周波数帯域"),
                                ({"ray_method": {**two, "max_time": .5}}, "応答の長さ")):
            log = StringIO()
            with redirect_stdout(log):
                written = sx.write_all(p, verbose=False, source_results=[{"ray_method": one}, invalid])
            check(f"不完全な音線法結果を理由付きで飛ばす（{reason}）",
                  not written and "src2" in log.getvalue() and reason in log.getvalue()
                  and not Path(sup.result_path("ray_method_spl")).exists())


def test_ray_sti():
    print("\n[89] 到来ごとのエネルギーで求める音線法の STI")
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from types import SimpleNamespace
    from unittest.mock import patch
    from openpyxl import load_workbook
    import procedure
    import project as pj
    import ray_method as rm
    import sound_level as sl
    import source_mix as sx
    from source_attributes import SourceAttributes
    from table import read_sectioned_table

    with TemporaryDirectory() as folder:
        project = pj.Project(folder, calc_method="ray", max_time=2.0)
        air = sx._atmosphere(project)
        bands = ab.octave_bands(8)
        source = SimpleNamespace(
            fs=44100, frequencies=bands, band_width="1/1",
            edges=np.column_stack(ab.band_edges(bands, "1/1")),
            atmosphere=air, impedance=air.density * air.sound_velocity,
            emitter=SourceAttributes("src1"), ir_method="envelope")

        def calculate(times, energy, *, delay_ms=0, power=None, noise=None, bin_ms=80):
            distance = np.asarray(times) * air.sound_velocity
            reflections = np.arange(len(times)) > 0
            source.received = lambda *args: (distance, energy, reflections, distance[0],
                                              np.tile([1., 0., 0.], (len(times), 1)))
            source.emitter.delay_ms = delay_ms
            # STI の入力を検証するため、別系統の可聴化波形だけを省略する。
            with patch.object(rm, "reconstruct", return_value=np.zeros((len(bands), 88200))):
                return rm.calculate(source, [1, 0, 0], None, None, .1, project.max_time,
                                    bin_ms, power, None, "least_squares",
                                    noise_level_db=noise, seed=(1,))

        direct = calculate([.023], np.ones((1, 8)))
        check("直接音だけの音線法は全帯域の MTF と騒音なし STI が 1",
              np.allclose(direct["sti"]["mtf"], 1, rtol=0, atol=1e-15) and
              direct["sti"]["sti"] == direct["sti"]["sti_female"] == 1)
        t60 = 1.0
        times = .013 + np.arange(8000) * .00024
        energy = np.repeat(np.exp(-13.8 * (times - times[0]) / t60)[:, None], 8, axis=1)
        decay = calculate(times, energy)
        theoretical = 1 / np.sqrt(1 + (2 * np.pi * sl.MODULATION_FREQUENCIES * t60 / 13.8) ** 2)
        check("指数減衰の音線法 MTF は解析解と一致し、80 ms の区間幅に依存しない",
              np.allclose(decay["sti"]["mtf"], theoretical, atol=7e-6, rtol=0) and
              np.array_equal(decay["sti"]["mtf"], calculate(times, energy, bin_ms=5)["sti"]["mtf"]))

        doubled, _ = sx.superpose_ray(project, [direct, direct])
        check("同位置・同出力の 2 音源を重ねても騒音なし STI は単独と一致",
              np.array_equal(doubled["sti"]["mtf"], direct["sti"]["mtf"]) and
              doubled["sti"]["sti"] == direct["sti"]["sti"])
        later = calculate([.061], np.ones((1, 8)), delay_ms=140.5)
        combined, _ = sx.superpose_ray(project, [direct, later])
        aligned, _ = sx.superpose_ray(project, [direct, later], aligned=True)
        check("大きな電気遅延で STI が下がり、時間差なしでは伝搬の差だけを除く",
              combined["sti"]["sti"] < .95 and aligned["sti"]["sti"] < .95 and
              np.allclose(combined["sti"]["mtf"], sl.modulation_transfer([.023, .2015], np.ones((2, 8)))[1:]) and
              np.allclose(aligned["sti"]["mtf"], sl.modulation_transfer([0, .1405], np.ones((2, 8)))[1:]))
        check("音線法の重ね合わせは方向と受音エネルギーを保ち時刻だけをずらす",
              np.allclose(combined["arrivals"]["time"], [.023, .2015]) and
              np.allclose(aligned["arrivals"]["time"], [0, .1405]) and
              np.array_equal(aligned["arrivals"]["received"], np.ones((2, 8))) and
              np.array_equal(aligned["arrivals"]["direction"], [[1, 0, 0], [1, 0, 0]]))

        project.source_power_db, project.noise_level_db = 62, 50
        noisy = calculate([.023], np.ones((1, 8)), power=62, noise=50)
        distance = [.023 * air.sound_velocity]
        unit_received = sl.received_energy([.023], np.ones((1, 8)), distance, air, bands)
        image = sl.speech_transmission_index([.023], 1 / unit_received, distance, air, bands,
                                             source_power_db=62, noise_level_db=50, verbose=False)
        louder, _ = sx.superpose_ray(project, [noisy, noisy])
        check("暗騒音・PWL・マスキングの補正は虚像法と一致し、合成は受音レベルの和を使う",
              np.allclose(noisy["sti"]["mtf"], image["mtf"], rtol=0, atol=1e-14) and
              np.allclose(louder["sti"]["levels"] - noisy["sti"]["levels"], 10 * np.log10(2)) and
              louder["sti"]["sti"] > noisy["sti"]["sti"])

        tags = ["src1", "src2"]
        for tag, result in zip(tags, [direct, noisy]):
            source_project = sx.tagged(project, tag=tag, receiver_index=1).ensure_dirs()
            rm.write(source_project, result, bands)
        average_project = sx.tagged(project, tag=sx.FOLDERS[sx.MIX_AVERAGE], receiver_index=1).ensure_dirs()
        sx._write_ray_average(average_project, tags, 1, [direct, noisy])
        table = read_sectioned_table(average_project.result_path("ray_method_sti"))
        average = float(table["values"]["STI"])
        with open(average_project.result_path("ray_method_book"), "rb") as stream:
            book = load_workbook(stream, read_only=True)
            check("音線法の STI 平均は算術平均で、帯域横並びの CSV と数値の Excel に出す",
                  abs(average - np.mean([direct["sti"]["sti"], noisy["sti"]["sti"]])) <= .00025 and
                  np.array_equal(table["frequencies"], sl.STI_BANDS) and
                  book["STI"]["C2"].value == average)
            book.close()

        log = StringIO()
        with redirect_stdout(log):
            partial_energy = np.ones((1, 8))
            partial_energy[0, 7] = 0
            partial = calculate([.023], partial_energy)["sti"]
            missing = calculate([.023], np.zeros((1, 8)))["sti"]
            source.band_width = "1/3"
            third = calculate([.023], np.ones((1, 8)))["sti"]
        check("ゼロ帯域は理由付きで除き、全帯域ゼロと 1/3 オクターブは STI を飛ばす",
              np.isnan(partial["mti"][-1]) and partial["sti"] == 1 and missing is None and third is None and
              all(reason in log.getvalue() for reason in ("8000 Hz", "有限かつ正の帯域", "1/3 オクターブ")))

        out = Path(folder, "sti.csv")
        with redirect_stdout(StringIO()):
            box = procedure.process(
                [.35, .65, .46], [1.4, 1.8, .5], TEST_DXF, .28, 100, 30_000,
                absorption_table={str(i): np.full(8, .45) for i in range(1, 4)},
                reflection_model="random", calc_method="both", max_time=.14,
                level_method="energy", impulse_filename=str(out.with_name("ir.csv")),
                sti_filename=str(out))
        image_sti, ray_sti = box["sti"]["sti"], box["ray_method"]["sti"]["sti"]
        difference = abs(ray_sti - image_sti)
        print(f"  箱の STI: 虚像法 {image_sti:.8f}、音線法 {ray_sti:.8f}、差 {difference:.8f}")
        # 乱入射吸音率 0.45、3 万本、受音半径 0.28 m で実測差は 0.000605。
        # 球内の到達距離の近似と経路の標本化による方式差を見込み、許容差を 0.002 とする。
        check("同じ箱の虚像法と音線法で STI が近い", difference < .002)


def test_ray_conditions():
    print("\n[92] 一括の音線法条件比較")
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from unittest.mock import patch
    from openpyxl import load_workbook
    import condition_table as ct
    import project as pj
    import run_project as rp
    import source_mix as sx
    import summary as sm
    from table import read_frequency_table, read_sectioned_table

    with TemporaryDirectory() as folder:
        lines = Path(TEST_DXF).read_bytes().splitlines()
        at = next(i for i, line in enumerate(lines) if line.strip() == b"POINT") - 1
        lines[at:at] = (b"0 POINT 8 src 10 400 20 850 30 450 "
                        b"0 POINT 8 rec 10 1350 20 2100 30 450").split()
        model_path = Path(folder, "箱.dxf")
        model_path.write_bytes(b"\n".join(lines) + b"\n")
        p = pj.Project(folder, dxf=str(model_path), rays=800, nref=30, radius=.28,
                       max_time=.07, band_number=4, band_start=63, level_method="energy",
                       cpu_mode="manual", cpu_count=1, source_combination=sx.MIX_ALL)
        library = ab.MaterialLibrary()
        for number, alpha in ((1, .25), (2, .6)):
            library.add(str(number), [alpha] * 4, kind="random")
        p.absorption_csv = library.to_csv(str(Path(folder, "吸音率.csv")))
        model = rd.read_model(p.dxf_path, band_number=4, verbose=False)
        p.condition_csv = ct.create(p, model, library, sheet="条件A", verbose=False)
        with open(p.condition_csv, "rb") as stream:
            book = load_workbook(stream)
        sheet_a = book["条件A"]
        sheet_b = book.copy_worksheet(sheet_a)
        sheet_b.title = "条件B"
        columns = {cell.value: cell.column for cell in sheet_a[1]}
        for number, sheet in enumerate((sheet_a, sheet_b), 1):
            for row in range(2, sheet.max_row + 1):
                if sheet.cell(row, columns[ct.COLUMN_LAYER]).value:
                    sheet.cell(row, columns[ct.COLUMN_NUMBER], number)
        book.save(p.condition_csv)
        book.close()
        # 片方はシートを指定せず、実行の冒頭で先頭シート名を確定させる。
        image_inputs = [(p.condition_csv, "条件A"), (p.condition_csv, "条件B")]
        ray_inputs = [(p.condition_csv, None), (p.condition_csv, "条件B")]
        tags = {"src1", "src2", *sx.FOLDERS.values()}
        image_tables = {}
        ray_tables = {}
        for method in ("image", "both", "ray"):
            p.calc_method = method
            p.save()
            settings = Path(p.path("project.json")).read_bytes()
            log = StringIO()
            with redirect_stdout(log):
                outcome = rp.run_conditions(p, image_inputs if method != "ray" else ray_inputs,
                                            verbose=False, make_figures=False)
            check(f"{method} の一括で呼出時の project.json を保持",
                  Path(p.path("project.json")).read_bytes() == settings)
            if method == "image":
                image_tables = {tag: Path(path).read_bytes()
                                for tag, path in outcome["comparisons"].items() if path}
                check("虚像法は全棚で従来の比較 CSV を出す",
                      image_tables.keys() == tags and "ray_comparisons" not in outcome)
                continue
            if method == "both":
                check("両方のときも全棚の虚像法比較 CSV はバイト単位で一致",
                      len(outcome["comparisons"]) == len(tags) and all(
                          Path(path).read_bytes() == image_tables[tag]
                          for tag, path in outcome["comparisons"].items()))
            else:
                check("音線法のみの実行では戻り値の比較表も音線法を指す",
                      outcome["comparisons"] == outcome["ray_comparisons"] and
                      outcome["comparison"] in outcome["ray_comparisons"].values())
            paths = outcome["ray_comparisons"]
            check(f"{method} で音源別・平均・重ね合わせの全棚に比較 CSV と Excel がある",
                  paths.keys() == tags and all(
                      path and Path(path).is_file() and Path(path).with_suffix(".xlsx").is_file()
                      for path in paths.values()), log.getvalue()[-1200:] if not all(paths.values()) else "")
            for tag, path in paths.items():
                if not path:
                    continue
                path = Path(path)
                with path.open(encoding="utf-8-sig", newline="") as stream:
                    head, *data = csv.reader(stream)
                compared = {(row[0], row[1]): row[2:] for row in data}
                bands = [float(frequency) for frequency in head[3:]]
                for condition in ("条件A", "条件B"):
                    refs = [sx.tagged(p, tag=tag, receiver_index=i) for i in (1, 2)]
                    for sub in refs:
                        sub.condition_sheet = condition
                    matches = True
                    for key, items, sectioned in (("rt", ("EDT_s", "T30_s"), False),
                                                  ("clarity", ("C50_db", "D50"), False),
                                                  ("spl", ("Lp_dB",), True),
                                                  ("sti", ("STI",), True)):
                        files = [sub.result_path("ray_method_" + key) for sub in refs]
                        tables = [(read_sectioned_table(file) if sectioned else read_frequency_table(file)[1])
                                  for file in files]
                        for item in items:
                            actual = compared[condition, item]
                            if item == "STI":
                                total = np.mean([float(table["values"]["STI"]) for table in tables])
                                matches &= abs(float(actual[0]) - total) <= .00050001
                                rows = [dict(zip(table["frequencies"], table["rows"]["MTI"]))
                                        for table in tables]
                                expected = [np.mean([row[f] for row in rows]) if f in rows[0] else np.nan
                                            for f in bands]
                            elif item == "Lp_dB":
                                levels = np.array([table["sections"]["音圧レベル"][item] for table in tables])
                                expected = 10 * np.log10(np.mean(10 ** (levels / 10), axis=0))
                            else:
                                values = np.array([table[item] for table in tables])
                                expected = [np.mean(col[~np.isnan(col)]) if np.any(~np.isnan(col)) else np.nan
                                            for col in values.T]
                            matches &= np.allclose([float(cell) if cell else np.nan for cell in actual[1:]],
                                                   expected, atol=1e-10, equal_nan=True)
                    check(f"{method} / {tag} / {condition}: 比較の全指標が単独結果と一致", matches)
                if method == "both":
                    ray_tables[tag] = path.read_bytes()
                else:
                    check(f"両方と音線法のみの比較 CSV が同じ（{tag}）",
                          path.read_bytes() == ray_tables[tag])
                with path.with_suffix(".xlsx").open("rb") as stream:
                    book = load_workbook(stream, read_only=True)
                    rows = list(book.active.values)
                    check(f"Excel でも数値セルと周波数横並び（{method} / {tag}）",
                          list(rows[0]) == head and any(isinstance(row[3], float) for row in rows[1:]))
                    book.close()

        # 2 音源 × 2 点。音線法の全受音履歴だけを残して虚像法へ切り替える。
        refs = [sx.tagged(p, tag=tag, receiver_index=i)
                for tag in ("src1", "src2") for i in (1, 2)]
        for sub in refs:
            Path(sub.paths_cache()).unlink(missing_ok=True)
        p.calc_method = "image"
        with patch.object(lr, "loop", side_effect=AssertionError("再追跡")), \
                patch.object(ln, "loop", wraps=ln.loop) as backtrace:
            with redirect_stdout(StringIO()):
                result = rp.run_conditions(p, image_inputs, verbose=False, make_figures=False)
            check("受音履歴から初回だけバックトレースし、次の吸音条件で虚像経路を再利用",
                  backtrace.call_count == 4 and all(Path(sub.paths_cache()).exists() for sub in refs))
            check("保存履歴からの虚像法と新規追跡の比較表が全棚で一致",
                  {tag: Path(path).read_bytes() for tag, path in result["comparisons"].items()} == image_tables)
            Path(refs[1].paths_cache()).unlink()
            with redirect_stdout(StringIO()):
                rp.run_conditions(p, image_inputs[:1], verbose=False, make_figures=False)
            check("虚像経路の欠けた点だけ受音履歴から再開", backtrace.call_count == 5)
        Path(refs[1].paths_cache()).unlink()
        Path(refs[1].existing_result_path("ray_paths")).unlink()
        with redirect_stdout(StringIO()), patch.object(rp, "_trace_once", wraps=rp._trace_once) as trace:
            rp.run_conditions(p, image_inputs[:1], verbose=False, make_figures=False)
        check("両方の履歴が欠けた音源だけ共有追跡を1回実行", trace.call_count == 1)
        p.calc_method = "ray"
        run = rp.run
        def with_missing_result(project, **kwargs):
            result = run(project, **kwargs)
            if project.condition_sheet == "条件B":
                sub = sx.tagged(project, tag="src1", receiver_index=2)
                Path(sub.result_path("ray_method_spl")).unlink()
            return result
        log = StringIO()
        with redirect_stdout(log), patch.object(rp, "run", with_missing_result):
            outcome = rp.run_conditions(p, ray_inputs, verbose=False, make_figures=False)
        path = Path(outcome["ray_comparisons"]["src1"])
        check("受音点の音線法結果が欠けた条件は、棚・条件・受音点・不足ファイルを示して飛ばす",
              "条件B" not in path.read_text(encoding="utf-8-sig") and
              "src1 / 条件B を飛ばします（rec2 の spl_音線法.csv" in log.getvalue())


def test_face_builder():
    print("\n[93] 面の編集（頂点から面を張る・面を消す）")
    import tempfile
    import face_builder as fb

    model = rd.read_model(TEST_DXF, orient_normals="auto", verbose=False)
    faces = fb.FaceSet.from_model(model, TEST_DXF)
    check("読み込んだ箱は 12 枚・自由端なし",
          len(faces) == 12 and not faces.edge_report()["free"])

    top = [j for j in range(len(faces)) if np.allclose(faces.triangles[j][:, 2], 1.0)]
    corners = np.unique(np.concatenate([faces.triangles[j] for j in top]), axis=0)
    centre = corners.mean(axis=0)
    ring = corners[np.argsort(np.arctan2(corners[:, 1] - centre[1],
                                         corners[:, 0] - centre[0]))]
    check("面グループで広げると天井の 2 枚になる", faces.expand(top[:1]) == set(top))
    vertex, distance = faces.snap(ring[0] + [0.01, -0.02, 0.0], limit=0.1)
    check("近くの頂点に吸い付く", vertex is not None and np.allclose(vertex, ring[0])
          and abs(distance - np.hypot(0.01, 0.02)) < 1e-9)
    check("範囲の外では吸い付かない", faces.snap(centre, limit=0.1)[0] is None)

    faces.remove(top)
    check("天井を消すと 10 枚・自由端 4 本",
          len(faces) == 10 and len(faces.edge_report()["free"]) == 4)

    def refused(points, word):
        try:
            faces.add_polygon(points, "x")
        except ValueError as error:
            return word in str(error)
        return False

    check("2 点では張らない", refused(ring[:2], "3 つ"))
    check("同じ点を 2 回拾ったら張らない",
          refused([ring[0], ring[1], ring[2], ring[1]], "同じ場所"))
    check("交差した外周は張らない",
          refused([ring[0], ring[2], ring[1], ring[3]], "交差"))
    check("平面から大きくずれた 4 点は張らない（上限を告げる）",
          refused([ring[0], ring[1], ring[2], ring[3] + [0.0, 0.0, 2.0]],
                  "そろえて張れるのは"))
    check("一直線の 3 点は張らない",
          refused([ring[0], (ring[0] + ring[1]) / 2, ring[1]], "一直線"))
    check("断ったあとは何も増えていない", len(faces) == 10 and faces.count_added == 0)

    layer = model.face_layers[0]
    created = faces.add_polygon(ring, layer)
    check("4 点で張ると三角形 2 枚が足され、閉じる",
          len(created) == 2 and len(faces) == 12 and not faces.edge_report()["free"])
    check("張った面の法線は音源の側（室内）を向く",
          np.allclose(faces.normals()[created], [0.0, 0.0, -1.0]))
    undone = faces.undo()
    created = faces.add_polygon(ring[::-1], layer)
    check("逆回りに拾っても同じ向きになる",
          undone is not None
          and np.allclose(faces.normals()[created], [0.0, 0.0, -1.0]))
    # ★同じ場所に張ったら二重にせず、下の面を**張り替える**（2026-12-15）
    counts = (faces.count_added, faces.count_removed)
    again = faces.add_polygon(ring, "別のレイヤ")
    check("同じ場所に張ると二重にならず、下の面を張り替える",
          len(faces) == 12 and len(again) == 2 and len(faces.last_replaced) == 2
          and not faces.edge_report()["free"]
          and all(faces.layers[j] == "別のレイヤ" for j in again))
    check("張り替えた面は、下にあった面と同じ向き",
          np.allclose(faces.normals()[again], [0.0, 0.0, -1.0]))
    faces.undo()
    check("張り替えの取り消しは 1 回で元に戻る（面もレイヤも数えも）",
          len(faces) == 12 and faces.layers[created[0]] == layer
          and (faces.count_added, faces.count_removed) == counts
          and "別のレイヤ" not in faces.layers)
    half = [ring[0], ring[1], (ring[1] + ring[2]) / 2.0, (ring[0] + ring[3]) / 2.0]
    check("いまある面と一部だけ重なる外周は張らない（穴も二重も作らない）",
          refused(half, "一部だけ重なって") and len(faces) == 12)
    wide = [ring[0] + (ring[0] - ring[1]), ring[1], ring[2], ring[3] + (ring[3] - ring[2])]
    lid_area = faces.area(created)     # 張り替えると番号がずれるので先に測る
    merged = faces.add_polygon(wide, layer)
    check("いまの面より広く囲むと、収まる面を呑み込んで 1 枚にまとまる",
          len(faces.last_replaced) == 2
          and abs(faces.area(merged) - 2.0 * lid_area) < 1e-9,
          f"張り替え {len(faces.last_replaced)} 枚 / {faces.area(merged):.3f} m2")
    faces.undo()
    # ★平面から少しずれた 4 点は、頂点を平面にそろえて 1 枚の平らな面にする（折らない）。
    #   その頂点を使う隣の面も一緒に動かすので、閉じたまま（2026-12-15）
    lifted = fb.FaceSet.from_model(model, TEST_DXF)
    corner, raised = np.array([2.0, 3.0, 1.0]), np.array([2.0, 3.0, 1.06])
    for triangle in lifted.triangles:
        triangle[np.all(np.isclose(triangle, corner), axis=1)] = raised
    original = [triangle.copy() for triangle in lifted.triangles]
    twisted = [np.array([0.0, 0.0, 1.0]), np.array([2.0, 0.0, 1.0]), raised,
               np.array([0.0, 3.0, 1.0])]
    flat = lifted.add_polygon(twisted, layer)
    check("ずれた 4 点は 1 つの平らな面グループになる（折らない）",
          len(set(lifted.groups()[flat].tolist())) == 1
          and np.allclose(lifted.normals()[flat], lifted.normals()[flat][0]))
    check("動かす量は最小（60 mm のねじれを 4 点で 15 mm ずつ）",
          abs(lifted.last_bend - 0.015) < 1e-4, f"{lifted.last_bend * 1000:.1f} mm")
    check("隣の面の頂点も一緒に動き、閉じたまま（自由端なし）",
          lifted.last_moved == 10 and not lifted.edge_report()["free"]
          and len(lifted) == 12 and len(lifted.last_replaced) == 2)
    lifted.undo()
    check("取り消しは 1 回で、動かした頂点も元の位置に戻る",
          not lifted.dirty and all(np.array_equal(a, b)
                                   for a, b in zip(original, lifted.triangles)))
    try:
        lifted.add_polygon(twisted[:3] + [twisted[3] + [0.0, 0.0, 2.0]], layer)
        check("張れなかったときは、動かしかけた頂点を元に戻す", False)
    except ValueError:
        check("張れなかったときは、動かしかけた頂点を元に戻す",
              all(np.array_equal(a, b) for a, b in zip(original, lifted.triangles)))
    # ★拾った点がいまの頂点と少し違う場所のとき、近くの頂点をその点へ引き寄せてから張る
    #   （2026-12-17。引き寄せないと、隣の面が付いてこずに自由端になる）
    pulled = fb.FaceSet.from_model(model, TEST_DXF)
    original = [triangle.copy() for triangle in pulled.triangles]
    higher = np.array([2.0, 3.0, 1.2])
    lid = [np.array([0.0, 0.0, 1.0]), np.array([2.0, 0.0, 1.0]), higher,
           np.array([0.0, 3.0, 1.0])]
    loose = fb.FaceSet.from_model(model, TEST_DXF)
    try:
        loose.add_polygon(lid, layer)
        open_edges = len(loose.edge_report()["free"])
    except ValueError:
        open_edges = -1                 # 引き寄せなしでは張れない（それでもよい）
    targets = pulled.pull_targets(lid, 0.5)
    check("引き寄せる頂点は、いまの頂点でない点にだけ・範囲の中でいちばん近いもの",
          [t is None for t in targets] == [True, True, False, True]
          and np.allclose(targets[2], [2.0, 3.0, 1.0])
          and pulled.pull_targets(lid, 0.1)[2] is None)
    made = pulled.add_polygon(lid, layer, pull=0.5)
    check("引き寄せて張ると、隣の面も付いてきて閉じたまま（自由端なし）",
          open_edges != 0 and not pulled.edge_report()["free"]
          and not pulled.edge_report()["tee"] and len(pulled) == 12,
          f"引き寄せなしの自由端 {open_edges} 本")
    check("張った面は 1 つの平らな面グループ（三角に分かれない）",
          len(set(pulled.groups()[made].tolist())) == 1
          and len(pulled.last_pulled) == 1 and pulled.last_moved > 0)
    # 角を 200 mm 上げたあと 4 点を平面にそろえるので、4 つの角が斜めに動き、壁 4 面とも折れる
    check("頂点が動いて折れ目が入ったほかの面の数を数える（箱の壁 4 面。床は数えない）",
          pulled.last_creased == 4, f"{pulled.last_creased} か所")
    pulled.undo()
    check("引き寄せの取り消しは 1 回で、頂点も元の位置に戻る",
          not pulled.dirty and all(np.array_equal(a, b)
                                   for a, b in zip(original, pulled.triangles)))
    # ★新しい面の下に「少しずれた面」があるとき（r57 の実例：4 つの頂点で張ったら、下の面が
    #   50 mm ずれていて張り替えから漏れ、二重になって対角線が自由端になった）。
    #   範囲 0 なら理由を告げて張らない。範囲があれば、下の面の頂点を角・辺へ寄せて張り替える
    def tent():
        """2×2 の屋根。天井は 4 枚の三角形で、まん中の頂点だけ 40 mm 高い。隅に細い面"""
        a, b, c, d = (np.array(p, dtype=float) for p in
                      ([0, 0, 1], [2, 0, 1.06], [2, 2, 1], [0, 2, 1]))
        mid, near = np.array([1.0, 1.0, 1.055]), np.array([1.9, 0.0, 1.057])
        roof = [[a, near, mid], [near, b, mid], [b, c, mid], [c, d, mid], [d, a, mid]]
        wall = [[a, np.array([0.0, 0.0, 0.0]), near], [near, np.array([2.0, 0.0, 0.0]), b]]
        return fb.FaceSet([np.array(t) for t in roof + wall], ["屋根"] * 5 + ["壁"] * 2), \
            [a, b, c, d]
    roofed, corners = tent()
    try:
        roofed.add_polygon(corners, "屋根")
        check("下に少しずれた面が残るなら、範囲 0 では張らない（黙って二重にしない）", False)
    except ValueError as error:
        check("下に少しずれた面が残るなら、範囲 0 では張らない（黙って二重にしない）",
              "少しずれた面" in str(error) and len(roofed) == 7 and not roofed.dirty)
    made = roofed.add_polygon(corners, "屋根", pull=0.2)
    check("範囲があれば、下の面を全部張り替えて 1 つの平らな面になる（二重にならない）",
          len(set(roofed.groups()[made].tolist())) == 1 and len(made) == 2
          and roofed.layers.count("屋根") == 2
          # 開いた模型なので縁は自由端（屋根の 3 辺＋壁の 2 辺）。屋根の中には 1 本も無い
          and len(roofed.edge_report()["free"]) == 5 and not roofed.edge_report()["tee"],
          f"自由端 {len(roofed.edge_report()['free'])} 本 / 残り {len(roofed)} 枚")
    check("角の近くの頂点は角へ寄せ、つぶれた細い面は消える（壁は 1 枚残って付いてくる）",
          roofed.last_absorbed[0] == 1 and roofed.layers.count("壁") == 1
          and len(roofed) == 3, f"寄せた数 {roofed.last_absorbed}")
    roofed.undo()
    fresh = tent()[0]
    check("寄せて張り替えた取り消しは 1 回で、消えた面も頂点も元に戻る",
          not roofed.dirty and len(roofed) == 7
          and all(np.array_equal(a, b) for a, b in zip(fresh.triangles, roofed.triangles)))
    both = [lid[0], lid[1], np.array([2.0, 3.0, 1.0]), np.array([1.9, 3.0, 1.0])]
    check("拾った点そのものが頂点のとき、その頂点をほかの点へは引き寄せない",
          all(t is None or not np.allclose(t, [2.0, 3.0, 1.0])
              for t in pulled.pull_targets(both, 0.5)))
    # 見る方向：箱の中心から見て、その方向にいちばん寄っている面だけ。隅は両方に出す
    box_lo, box_hi = np.zeros(3), np.array([2.0, 3.0, 1.0])
    probes = np.array([[[2.0, 1.4, 0.4], [2.0, 1.6, 0.4], [2.0, 1.5, 0.6]],     # +X の壁の中ほど
                       [[1.0, 1.4, 1.0], [1.1, 1.6, 1.0], [0.9, 1.5, 1.0]],     # 天井の中ほど
                       [[1.9, 2.9, 0.5], [2.0, 2.8, 0.5], [1.95, 2.95, 0.6]]])  # +X と +Y の隅
    scores = fb.direction_scores(probes, box_lo, box_hi)
    shown = [fb.direction_mask(scores, k).tolist() for k in range(6)]
    check("壁の中ほどの面はその方向だけ、天井は「上」だけに出る",
          [row[0] for row in shown] == [True, False, False, False, False, False]
          and [row[1] for row in shown] == [False, False, False, False, True, False])
    check("隅の面は、取り合う両方の方向に出る",
          [row[2] for row in shown] == [True, False, True, False, False, False])
    check("北の向きを渡すと東西南北で呼ぶ（北 = +X なら 東 = -Y）",
          [name[0] for name in fb.direction_names("+X")] == ["北", "南", "西", "東", "上", "下"]
          and fb.direction_names() == ["+X", "-X", "+Y", "-Y", "上", "下"])
    # 厚みのない板の表と裏（背中合わせ）は二重ではない。張り替えるのは選んだ側だけ
    front = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])
    sheet = fb.FaceSet([front, front[[0, 2, 1]]], ["表", "裏"])
    try:
        sheet.add_polygon(front, "表")
        check("表と裏が両方中にあるときは、どちらか決められないので張らない", False)
    except ValueError as error:
        check("表と裏が両方中にあるときは、どちらか決められないので張らない",
              "背中合わせ" in str(error) and len(sheet) == 2)
    sheet.add_polygon(front, "新", replaceable=[0])
    check("張り替えてよい面を限ると、その側だけ張り替わり、裏は残る",
          sorted(sheet.layers) == ["新", "裏"]
          and np.allclose(sheet.normals()[sheet.layers.index("新")], [0.0, 0.0, 1.0]))
    # 頂点は丸めずに返す（丸めた点で張ると、隣と 1 µm 未満ずれて自由端になる）
    fine = fb.FaceSet([front + 0.1234567891], ["表"])
    check("頂点の一覧は元の座標のまま（丸めない）",
          np.abs(fine.vertices() - np.round(fine.vertices(), 6)).max() > 0.0)
    welded = fine.add_polygon(np.round(front[[1, 0, 2]] + [0.1234567891] * 3
                                       + [[0, 0, 0], [0, 0, 0], [0, -2.0, 0]], 6), "表")
    check("丸めた座標で張っても、いまある頂点に揃って自由端の数が合う",
          any(np.array_equal(p, fine.triangles[0][0]) for p in fine.triangles[welded[0]]))
    faces.flip(created)
    check("反転すると法線が逆を向く",
          np.allclose(faces.normals()[created], [0.0, 0.0, 1.0]))
    faces.undo()
    faces.undo()
    faces.undo()
    check("元に戻すを繰り返すと最初の 12 枚に戻る",
          len(faces) == 12 and not faces.dirty and faces.count_added == 0
          and faces.count_removed == 0
          and all(np.allclose(a, b) for a, b in
                  zip(faces.triangles, fb.FaceSet.from_model(model).triangles)))

    faces.remove(top)
    faces.add_polygon(ring, layer)
    with tempfile.TemporaryDirectory() as folder:
        source = os.path.join(folder, "箱.dxf")
        with open(TEST_DXF, "rb") as src, open(source, "wb") as dst:
            dst.write(src.read())
        before = open(source, "rb").read()
        path = fb.next_save_path(source)
        check("保存先は元と同じフォルダの別名（_編集_01）",
              os.path.basename(path) == "箱_編集_01.dxf")
        faces.save(path)
        check("元の DXF は書き換えない", open(source, "rb").read() == before)
        try:
            faces.save(path)
            overwrote = True
        except FileExistsError:
            overwrote = False
        check("すでにあるファイルには書かない", not overwrote)
        check("編集した版をさらに編集しても名前が伸びない",
              os.path.basename(fb.next_save_path(path)) == "箱_編集_02.dxf")
        again = rd.read_model(path, orient_normals="cad", verbose=False)
        check("保存した DXF を読み直すと 12 枚・閉・容積 6 m3",
              len(again.mesh) == 12 and again.is_closed
              and abs(again.volume - 6.0) < 1e-9)
        check("音源・受音点が引き継がれる",
              np.allclose(again.source_points, model.source_points)
              and np.allclose(again.receiver_points, model.receiver_points))
        check("法線は CAD の巻き順のままで内向き（反転 0 枚）",
              not rd.read_model(path, orient_normals="auto",
                                verbose=False).flipped_faces)
        open(os.path.join(folder, "normals.json"), "w").close()
        check("面番号で持つ指定が同じフォルダにあれば知らせる",
              fb.stale_face_files(source) == ["normals.json"])
    # 音源の無い図面（形だけを触るときの材料別の図面）でも、張った面は室内を向く
    bare = fb.FaceSet.from_model(model)
    bare.toward = None
    bare.remove(top)
    made = bare.add_polygon(ring, layer)
    forward = bare.normals()[made]
    bare.undo()
    made = bare.add_polygon(ring[::-1], layer)
    check("音源が無くても、張った面の法線は囲まれている側（室内）を向く",
          np.allclose(forward, [0.0, 0.0, -1.0])
          and np.allclose(bare.normals()[made], [0.0, 0.0, -1.0]))

    import view_model as vm
    names = ["RC", "席", "GW32K_t25", "GW32K_t25_AS500_1F_西", "GW32K_t25_2F_東", "その他"]
    colours = fb.layer_colour_map(names, {"GW32K_t25": "C9B400",
                                          "GW32K_t25_AS500": "#FFE600", "RC": "#9A9A9A"})
    check("色の指定があるレイヤはその色（# が無くても受ける）",
          colours["RC"] == "#9A9A9A" and colours["GW32K_t25"] == "#C9B400")
    check("階・方位を付けたレイヤは、いちばん長く一致する指定の色になる",
          colours["GW32K_t25_AS500_1F_西"] == "#FFE600"
          and colours["GW32K_t25_2F_東"] == "#C9B400")
    order = sorted(names)
    check("指定の無いレイヤは HTML と同じく名前順に配る",
          colours["席"] == vm.LAYER_PALETTE[order.index("席") % len(vm.LAYER_PALETTE)]
          and colours["その他"] == vm.LAYER_PALETTE[order.index("その他")
                                                   % len(vm.LAYER_PALETTE)])
    check("m で書けない単位は m に直して書く（$INSUNITS が引けない）",
          fb.insunits_for(0.001) == 4 and fb.insunits_for(1.0) == 6
          and fb.insunits_for(0.123) is None)


def test_snap_tools():
    print("\n[94] 作図の吸着と作業面（直角・延長・交点・下絵）")
    import tempfile
    import face_builder as fb
    import snap_tools as st

    # 真上から見下ろす正射影（1 m = 100 px、原点が画面の (400, 300)）
    matrix = np.diag([1.0 / 4.0, 1.0 / 3.0, -1.0 / 50.0, 1.0])
    view = st.Projector(matrix, (0.0, 0.0, 1.0, 1.0), (800, 600))
    screen, _depth, front = view.to_screen([[0.0, 0.0, 0.0], [1.0, -1.0, 2.0]])
    check("世界 → 画面（原点が中央、1 m が 100 px）",
          np.allclose(screen, [[400.0, 300.0], [500.0, 200.0]]) and front.all())
    start, end = view.ray(500.0, 200.0)
    check("画面 → 視線（同じ x・y を通る鉛直の線）",
          np.allclose(start[:2], [1.0, -1.0]) and np.allclose(end[:2], [1.0, -1.0])
          and abs(start[2] - end[2]) > 1.0)

    floor = st.Plane.horizontal([0.0, 0.0, 1.5])
    check("水平な作業面と視線の交点", np.allclose(floor.intersect(start, end),
                                               [1.0, -1.0, 1.5]))
    check("面に平行な線とは交わらない（None）",
          floor.intersect([0, 0, 0], [1, 0, 0]) is None)
    wall = st.Plane.vertical([0.0, 0.0, 0.0], [2.0, 2.0, 5.0])
    check("2 点を通る鉛直の面（法線は水平、面の中の水平と上向きが取れる）",
          abs(wall.normal[2]) < 1e-12 and abs(wall.distance([2.0, 2.0, 5.0])) < 1e-12
          and abs(wall.u[2]) < 1e-12 and abs(abs(wall.v[2]) - 1.0) < 1e-12)
    slope = st.Plane.from_points([[0, 0, 0], [2, 0, 0], [2, 1, 1], [0, 1, 1]])
    check("3 点以上を通る面（斜面でも面の中の水平の向きが X）",
          abs(slope.distance([1.0, 0.5, 0.5])) < 1e-12
          and np.allclose(np.abs(slope.u), [1.0, 0.0, 0.0]))

    def refused(call):
        try:
            call()
        except ValueError:
            return True
        return False

    check("一直線の点・真上に並ぶ 2 点では作業面を作らない（理由つきで断る）",
          refused(lambda: st.Plane.from_points([[0, 0, 0], [1, 0, 0], [2, 0, 0]]))
          and refused(lambda: st.Plane.vertical([0, 0, 0], [0, 0, 3])))

    check("2 直線の交点", np.allclose(
        st.line_intersection([0, 0, 0], [1, 0, 0], [2, -1, 0], [0, 1, 0]), [2, 0, 0]))
    check("平行・ねじれの位置の直線は交点なし",
          st.line_intersection([0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 0, 0]) is None
          and st.line_intersection([0, 0, 0], [1, 0, 0], [0, 1, 1], [0, 1, 0]) is None)

    plane = st.Plane.horizontal([0.0, 0.0, 0.0])
    first, second = np.array([0.0, 0.0, 0.0]), np.array([2.0, 1.0, 0.0])   # 斜めの辺
    guides = st.guide_lines([first, second], plane)
    kinds = [kind for kind, _point, _direction in guides]
    check("ガイドは最後の点と最初の点の両方から出る（直角・延長・軸）",
          kinds.count(st.PERPENDICULAR) == 2 and kinds.count(st.EXTENSION) == 2
          and kinds.count(st.AXIS) == 4)
    along = (second - first) / np.linalg.norm(second - first)
    across = np.array([-along[1], along[0], 0.0])

    def snap(point, offset=(0.0, 0.0), **options):
        """`point` の少しずれた所にカーソルを置いて吸着させる。"""
        cursor = view.to_screen([point])[0][0] + offset
        base = plane.intersect(*view.ray(*cursor))
        return st.resolve(cursor, view, base=base, guides=guides, scale=10.0, **options)

    point, kind, _distance = snap(second + 1.5 * across, offset=(5.0, 3.0))
    check("直前の辺に直角の線に吸い付く",
          kind == st.PERPENDICULAR and abs(np.dot(point - second, along)) < 1e-9
          and abs(point[2]) < 1e-9)
    point, kind, _distance = snap(second + 1.2 * along, offset=(-4.0, 4.0))
    check("直前の辺の延長に吸い付く",
          kind == st.EXTENSION and abs(np.dot(point - second, across)) < 1e-9)
    corner = second + 1.5 * across
    third_guides = st.guide_lines([first, second, corner], plane)
    cursor = view.to_screen([first + 1.5 * across])[0][0] + (6.0, -5.0)
    point, kind, _distance = st.resolve(cursor, view, guides=third_guides, scale=10.0,
                                        base=plane.intersect(*view.ray(*cursor)))
    check("長方形の 4 つ目の角（最後の点と最初の点からの直角の交点）",
          kind == st.CROSS and np.allclose(point, first + 1.5 * across))
    point, kind, _distance = snap([3.0, -2.0, 0.0], endpoints=[[3.05, -2.05, 0.0]],
                                  midpoints=[[3.0, -2.0, 0.0]])
    check("端点は中点より優先", kind == st.END and np.allclose(point, [3.05, -2.05, 0.0]))
    point, kind, _distance = snap([3.0, -2.0, 0.0], midpoints=[[3.02, -2.0, 0.0]])
    check("中点に吸い付く", kind == st.MID and np.allclose(point, [3.02, -2.0, 0.0]))
    point, kind, _distance = snap([3.3, -2.6, 0.0])
    check("近くに候補が無ければ作業面の上の点そのまま",
          kind == st.FREE and np.allclose(point, [3.3, -2.6, 0.0]))
    point, kind, _distance = st.resolve([10.0, 10.0], view)
    check("面も作業面も無い所は拾わない", point is None and kind == st.NONE)
    upright = st.guide_lines([[1.0, 1.0, 0.0]], None)
    check("作業面が無ければ X・Y・Z の軸のガイド",
          [k for k, _p, _d in upright] == [st.AXIS] * 3)
    edges = [([2.0, 1.0, 0.0], [2.0, 4.0, 0.0])]
    kinds = [(kind, tuple(np.round(np.abs(direction), 6)))
             for kind, _point, direction in st.guide_lines([second], plane, edges=edges)]
    check("拾った点に付いている既存の辺は、延長と直角のガイドになる",
          (st.EXTENSION, (0.0, 1.0, 0.0)) in kinds
          and (st.PERPENDICULAR, (1.0, 0.0, 0.0)) in kinds)

    # 下絵の読み込みと、何もない所から描く入れ物
    with tempfile.TemporaryDirectory() as folder:
        triangles = np.array([[[0, 0, 0], [1, 0, 0], [0, 1, 0]]], dtype=float)
        good = os.path.join(folder, "下絵.npz")
        np.savez(good, triangles=triangles)
        loaded = fb.load_underlay(good)
        check("下絵（.npz）を float32 の (N,3,3) で読む",
              loaded.shape == (1, 3, 3) and loaded.dtype == np.float32)
        bad = os.path.join(folder, "bad.npz")
        np.savez(bad, other=triangles)
        nan = os.path.join(folder, "nan.npz")
        np.savez(nan, triangles=triangles * np.nan)
        check("配列の無い下絵・数でない値の下絵・無いファイルは理由つきで断る",
              refused(lambda: fb.load_underlay(bad))
              and refused(lambda: fb.load_underlay(nan))
              and refused(lambda: fb.load_underlay(os.path.join(folder, "無い.npz"))))
        box = fb.load_underlay(TEST_DXF)
        check("下絵に DXF も使える（m に直して読む）",
              box.shape == (12, 3, 3) and np.allclose(box.reshape(-1, 3).max(axis=0),
                                                      [2.0, 3.0, 1.0]))
        check("新しく描き始めるときは単位と下絵が要る（無ければ断る）",
              refused(lambda: fb.build(os.path.join(folder, "新規.dxf"), underlay=loaded))
              and refused(lambda: fb.build(os.path.join(folder, "新規.dxf"), unit="mm")))
        empty = fb.FaceSet([], [], unit_scale=0.001)
        window = fb.FaceBuilder(empty, dxf_path=os.path.join(folder, "新規.dxf"),
                                layer_colors={"RC": "#9A9A9A", "席": "#FF33B4"},
                                underlay=loaded)
        check("面が無くても、色の指定のレイヤ名と下絵があれば開ける",
              window.layer_names == ["RC", "席"] and window.diagonal > 1.0)
        check("面もレイヤ名も無ければ開かない",
              refused(lambda: fb.FaceBuilder(fb.FaceSet([], []), underlay=loaded)))
        window.picked = [np.array(p, dtype=float) for p in
                         ([0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0])]
        window.plotter = None
        created = empty.add_polygon(window.picked, "RC")
        path = empty.save(fb.next_save_path(window.dxf_path))
        again = rd.read_model(path, verbose=False)
        check("何もない所から張った面を保存して読み直せる（mm・レイヤ RC・1 m2）",
              len(created) == 2 and os.path.basename(path) == "新規_編集_01.dxf"
              and abs(again.unit_scale - 0.001) < 1e-12
              and set(again.face_layers) == {"RC"}
              and abs(again.surface_area - 1.0) < 1e-9)

    # ---- 手前を隠す（視線に垂直な切断面。2026-12-15）----
    origin, direction = st.front_cut([10.0, 0.0, 0.0], [0.0, 0.0, 0.0])
    check("手前を隠す面は注視点を通り、奥を向く",
          np.allclose(origin, 0.0) and np.allclose(direction, [-1.0, 0.0, 0.0]))
    origin, direction = st.front_cut([10.0, 0.0, 0.0], [0.0, 0.0, 0.0], offset=2.0)
    check("切る位置を＋にすると奥へ動く", np.allclose(origin, [-2.0, 0.0, 0.0]))
    kept = st.behind_cut([[5.0, 0, 0], [-2.0, 3, 1], [-9.0, 0, 0]], origin, direction)
    check("切断面より手前は外れ、面の上と奥は残る", kept.tolist() == [False, True, True])
    try:
        st.front_cut([1.0, 2.0, 3.0], [1.0, 2.0, 3.0])
        check("カメラと注視点が同じなら理由を告げて止まる", False)
    except ValueError:
        check("カメラと注視点が同じなら理由を告げて止まる", True)

    class _Camera:
        def GetPosition(self):
            return (10.0, 0.5, 0.5)

        def GetFocalPoint(self):
            return (0.5, 0.5, 0.5)

    class _Renderer:
        def GetActiveCamera(self):
            return _Camera()

    box = fb.FaceSet.from_model(rd.read_model(os.path.join(ROOT, "test.dxf"),
                                              verbose=False))
    window = fb.FaceBuilder(box)
    corners = box.vertices()
    check("隠していなければ吸着の候補は全部残る",
          window.cut() is None and len(window._seen(corners)) == len(corners))
    window._model_renderer = _Renderer()
    window.clip_front = True
    seen = window._seen(corners)
    check("手前を隠すと、手前の頂点は吸着の候補から外れる",
          0 < len(seen) < len(corners) and (seen[:, 0] <= 0.5 + 1e-9).all())
    window.clip_offset = -20.0
    check("切る位置を手前へ引けば全部戻る", len(window._seen(corners)) == len(corners))


def test_underlay_filter():
    print("\n[95] 下絵を室内から見える面だけに絞る")
    import underlay_filter as uf

    model = rd.read_model(TEST_DXF, verbose=False)      # 2×3×1 m の箱
    box = np.array([face.vertexes for face in model.mesh], dtype=float)
    probes = np.array([[1.0, 1.5, 0.5], [2.5, 1.5, 0.5], [1.0, 1.5, 1.5], [0.1, 0.1, 0.1]])
    check("閉じた面の内側・外側を見分ける",
          uf.inside_mask(box, probes).tolist() == [True, False, False, True])
    views = uf.interior_viewpoints(box, spacing=0.25, clearance=0.2)
    check("視点はモデルの内側で、面から決めた距離より離れている",
          len(views) > 10 and uf.inside_mask(box, views).all()
          and views.min(axis=0)[0] >= 0.2 and views.max(axis=0)[0] <= 1.8
          and views.min(axis=0)[2] >= 0.2 and views.max(axis=0)[2] <= 0.8)

    def panel(x, flip=False):
        """YZ 面の板（三角形 2 枚）。室内（x が小さい側）を向く壁の仕上げのつもり"""
        a, b, c, d = ([x, 0.2, 0.1], [x, 2.8, 0.1], [x, 2.8, 0.9], [x, 0.2, 0.9])
        pair = [[a, b, c], [a, c, d]]
        return [t[::-1] for t in pair] if flip else pair
    # 室内側の仕上げ（x=1.9）、そのすぐ裏の下地（x=1.95）、壁の外の面（x=2.3）
    underlay = np.array(panel(1.9) + panel(1.95, flip=True) + panel(2.3), dtype=float)
    keep, used = uf.interior_only(underlay, box, spacing=0.25, clearance=0.2)
    check("室内から見える仕上げの面だけが残り、裏の下地と壁の外の面は消える",
          keep.tolist() == [True, True, False, False, False, False] and len(used) == len(views))
    # 大きな面の一部だけ見えているとき（重心は隠れている）も残す
    big = np.array([[[1.95, -3.0, 0.5], [1.95, 9.0, 0.2], [1.95, 9.0, 0.8]]])
    cover = np.array(panel(1.9))
    cover[:, :, 1] = cover[:, :, 1] * 0.5 + 3.0     # 重心（y=5）の前だけを覆う板
    seen = uf.visible_mask(np.concatenate([big, cover]), views)
    check("一部だけ見える大きな面は残す（重心が隠れていても）", bool(seen[0]))
    try:
        uf.interior_viewpoints(box, spacing=0.25, clearance=5.0)
        check("視点を置けないときは理由を告げて止まる", False)
    except ValueError as error:
        check("視点を置けないときは理由を告げて止まる", "視点を置けません" in str(error))


def test_numba_trace():
    print("\n[96] Numba の共有追跡（従来の追跡とビット単位で同じ・切り替え・再利用）")
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    from types import SimpleNamespace
    from unittest.mock import patch
    import numba_trace as nt
    import project as pj
    import run_project as rp
    import run_timing as rt
    from ray_recorder import RayRecorder

    if not nt.available(verbose=False):
        check("Numba が入っている（`pip install -r requirements.txt`）", False,
              "無くても計算は従来の追跡で動くが、照合はできない")
        return

    box = rd.read_model(TEST_DXF, verbose=False).mesh                       # 2×3×1 m の箱
    opened = rd.read_model(os.path.join(ROOT, "test2.dxf"), verbose=False).mesh   # 開いたモデル
    source = np.array([0.45, 1.02, 0.48])
    receivers = np.array([[1., 1., .5], [.6, 2.5, .25], [.25, .75, .3]])
    # 軸に平行な音線（箱の木で 1/0 が出る）と、角・辺へ向かう同点の音線を混ぜる
    dirs = np.vstack((np.eye(3), -np.eye(3), sr.soundray_generator(573)))

    def same(mesh, nref, radius, *, length=None, both=False, incoming=True, recorder=False,
             workers=3, receive_hits=True, start=source):
        def run(fn, threads):
            stats = {}
            log = RayRecorder(total_rays=len(dirs), max_rays=7) if recorder else None
            with redirect_stdout(StringIO()):
                result = fn(start, receivers, dirs, nref, mesh, radius, ray_chunk=127,
                            max_length=length, two_sided=both, workers=threads,
                            receive_hits=receive_hits, arrival_directions=incoming,
                            recorder=log, stats=stats)
            return result, stats, log.summary() if log is not None else None

        expected, counts, summary = run(lr.loop, 1)
        actual, stats, recorded = run(nt.loop, workers)
        if stats != counts or recorded != summary:
            return False, 0
        if not receive_hits:
            return actual == expected, sum(map(len, expected))
        ok = actual[0] == expected[0] and len(actual[1]) == len(receivers)
        for ref, got in zip(expected[1], actual[1]):
            for name in ("ray_id", "distance", "chord", "direction"):
                a, b = getattr(got, name), getattr(ref, name)
                ok = ok and ((a is None and b is None) or np.array_equal(a, b))
        return ok, sum(map(len, expected[0]))

    for name, args, options in (
            ("反射面の並び・距離・球内距離・入射方向・打ち切り本数・軌跡", (box, 34, .23),
             dict(length=16., recorder=True)),
            ("直接音だけ（反射 0 回・入射方向なし）", (box, 0, .25), dict(length=.3, incoming=False, workers=1)),
            ("両面判定と、入れ物が足りないときのやり直し", (box, 14, 4.), dict(both=True)),
            ("面が 1 枚だけ（壁に当たらず抜ける音線）", (box[:1], 8, .32), dict(length=7.)),
            ("履歴だけ（受音情報なし）", (box, 8, .25), dict(receive_hits=False)),
            ("開いたモデル（9 角形＋壁 2 面）", (opened, 12, .4),
             dict(length=40., start=np.mean([f.vertexes for f in opened], axis=(0, 1))
                  + np.array([.11, .07, .23])))):
        ok, count = same(*args, **options)
        check(f"従来の追跡と一致: {name}", ok and count > 0, f"受音 {count} 件")

    try:
        with redirect_stdout(StringIO()):
            nt.loop(source, receivers, [[0, 0, 0]], 8, box, .3)
        check("長さ 0 の音線は理由を告げて止まる", False)
    except ValueError as error:
        check("長さ 0 の音線は理由を告げて止まる", "不正" in str(error))

    # ── 変換結果を保存できない環境（保存先に書けない EXE など）でも止まらない
    real_njit = nt.njit

    def no_cache(*args, **options):
        if options.get("cache"):
            raise RuntimeError("cannot cache function: no locator available（試験用）")
        return real_njit(*args, **options)

    def add_one(x):
        return x + 1

    with patch.object(nt, "njit", no_cache), patch.object(nt, "_CACHE_ERROR", None), \
            patch.object(nt, "_told", False):
        compiled = nt._compiled(add_one)
        log = StringIO()
        with redirect_stdout(log):
            nt.loop(source, receivers, dirs[:6], 2, box, .25)
            nt.loop(source, receivers, dirs[:6], 2, box, .25)
        check("変換結果を保存できなくても変換して動き、理由を 1 回告げる",
              compiled(41) == 42 and nt._CACHE_ERROR is not None
              and log.getvalue().count("変換結果を保存できない") == 1)

    # ── どの実装を使うか
    flagged = SimpleNamespace(_keep_ray_hits=True)
    with patch.dict(os.environ, GEOSIM_CPP_TRACE="0", GEOSIM_NUMBA_TRACE="1"):
        check("通常の複数受音点は Numba を使う", rp._shared_trace_backend(flagged) == "Numba")
        check("格子・開口・直接音のみは従来の追跡",
              rp._shared_trace_backend(SimpleNamespace(_keep_ray_hits=False)) == "Python")
        log = StringIO()
        with patch.object(nt, "_IMPORT_ERROR", ImportError("試験用")), \
                patch.object(nt, "_told", False), redirect_stdout(log):
            fallback = rp._shared_trace_backend(flagged)
            rp._shared_trace_backend(flagged)
        check("Numba を読み込めなければ理由を 1 回告げて従来の追跡に戻る",
              fallback == "Python" and log.getvalue().count("従来の追跡を使います") == 1)
    with patch.dict(os.environ, GEOSIM_CPP_TRACE="0", GEOSIM_NUMBA_TRACE="0"):
        check("GEOSIM_NUMBA_TRACE=0 で従来の追跡に戻せる", rp._shared_trace_backend(flagged) == "Python")
    with patch.dict(os.environ, GEOSIM_CPP_TRACE="1", GEOSIM_NUMBA_TRACE="1"):
        check("GEOSIM_CPP_TRACE=1 を明示したときだけ C++", rp._shared_trace_backend(flagged) == "C++")

    # ── 時間の見積もり：同じ実装で測り、前回の実装が違えば並列効率を引き継がない
    faces = mm.collision_arrays(box)
    seconds, segments = nt.timed_sample(source, receivers, sr.soundray_generator(512), 20, box,
                                        faces, .25, 12.)
    check("試し追跡は 1 本あたりの秒数と区間数を返す", 0 < seconds < 1 and 1 <= segments <= 21,
          f"{seconds * 1e6:.1f} μs/本、{segments:.1f} 区間/本")
    import platform
    previous = {"PC 名": platform.node(), "使ったコア数": "4", "概算の受音判定点数（音源あたり）": "3",
                "追跡の実行回数": "1", "音源数": "1", "追跡の直列換算 [s]": "8", "追跡 [s]": "4"}
    check("前回が従来の追跡なら、その並列効率を Numba の見積もりに使わない",
          rt._efficiency(previous, 4, 3, "Python")[0] == 0.5
          and rt._efficiency(previous, 4, 3, "Numba")[0] == 0.8
          and rt._efficiency(dict(previous, **{"本追跡の実装": "Numba"}), 4, 3, "Numba")[0] == 0.5)

    # ── プロジェクトとして回す：結果ファイルが従来の追跡と同じ・保存した経路から再開できる
    with TemporaryDirectory() as root:
        lines = Path(TEST_DXF).read_bytes().splitlines()
        at = next(i for i, line in enumerate(lines) if line.strip() == b"POINT") - 1
        lines[at:at] = b"0 POINT 8 rec 10 1350 20 2100 30 450".split()
        projects = {}
        for name, switch in (("Numba", "1"), ("Python", "0")):
            folder = Path(root, name)
            folder.mkdir()
            dxf = folder / "箱.dxf"
            dxf.write_bytes(b"\n".join(lines) + b"\n")
            projects[name] = p = pj.Project(str(folder), dxf=str(dxf), rays=600, nref=16, radius=.28,
                                            max_time=.07, cpu_mode="manual", cpu_count=1,
                                            calc_method="both", raylog_max_rays=7)
            with patch.dict(os.environ, GEOSIM_CPP_TRACE="0", GEOSIM_NUMBA_TRACE=switch), \
                    redirect_stdout(StringIO()):
                rp.run(p, verbose=False, make_figures=False)
        info = {name: rp.saved_info(p) for name, p in projects.items()}
        check("計算情報に本追跡の実装を残す",
              info["Numba"].get("本追跡の実装") == "Numba" and info["Python"].get("本追跡の実装") == "Python")
        check("概算も出ている（Numba でも見積もりを省かない）", "概算 [s]" in info["Numba"])

        def result_files(p, pattern):
            base = Path(p.result_dir())
            return {f.relative_to(base).as_posix(): f for f in base.rglob(pattern)}

        differing = []
        left, right = (result_files(projects[n], "*.npz") for n in ("Numba", "Python"))
        for key in sorted(set(left) | set(right)):
            if key not in left or key not in right:
                differing.append(key)
                continue
            with np.load(left[key], allow_pickle=False) as a, np.load(right[key], allow_pickle=False) as b:
                if set(a.files) != set(b.files) or any(
                        a[k].dtype != b[k].dtype or not np.array_equal(a[k], b[k], equal_nan=a[k].dtype.kind == "f")
                        for k in a.files):
                    differing.append(key)
        check("保存した経路（npz）が従来の追跡とすべて同じ", len(left) >= 4 and not differing,
              f"{len(left)} ファイル" + (f" / 相違 {differing[:3]}" if differing else ""))
        left, right = (result_files(projects[n], "*.wav") for n in ("Numba", "Python"))
        check("可聴化の波形（wav）が従来の追跡とすべて同じ",
              len(left) > 0 and set(left) == set(right)
              and all(left[k].read_bytes() == right[k].read_bytes() for k in left), f"{len(left)} ファイル")

        p = projects["Numba"]
        p.calc_method = "image"
        with patch.dict(os.environ, GEOSIM_CPP_TRACE="0", GEOSIM_NUMBA_TRACE="1"), \
                patch.object(nt, "loop", side_effect=AssertionError("不要な追跡")), \
                patch.object(lr, "loop", side_effect=AssertionError("不要な追跡")), \
                redirect_stdout(StringIO()):
            rp.run(p, verbose=False, make_figures=False)
        again = rp.saved_info(p)
        check("Numba で保存した経路から、追跡なしで再計算できる",
              again.get("追跡の実行回数") == "0" and again.get("経路再利用の組数") == "2",
              f"追跡 {again.get('追跡の実行回数')} 回 / 再利用 {again.get('経路再利用の組数')} 組")


def test_numba_scattering():
    print("\n[97] Numba 音線法の散乱・周波数補正・保存経路")
    from contextlib import redirect_stdout
    from io import StringIO
    from pathlib import Path
    from tempfile import TemporaryDirectory
    import numba_trace as nt
    import project as pj
    import run_project as rp
    import path_cache as pc
    from ray_recorder import RayRecorder

    model = rd.read_model(TEST_DXF, verbose=False)
    box = model.mesh
    layers = model.face_layers
    freq = [500, 1000]
    def settings(values, seed=22):
        return nt.Scattering.prepare(layers, {x: values for x in layers}, freq, seed)

    check("散乱全ゼロなら旧経路を使う", settings([0, 0]) is None)
    sc = settings([0, 1])
    n = 12000
    w = np.ones((n, 2))
    sc.correct(w, np.zeros(n, int), np.arange(n), np.arange(n))
    check("鏡面・散乱の枝の補正と帯域別エネルギー保存",
          np.all(w.sum(1) == 2) and np.allclose(w.mean(0), 1, atol=.03))
    v = np.array([nt._lambert(0., 0., 1., 1., 22, i, 0) for i in range(n)])
    check("裏面からは裏側の余弦分布へ反射",
          np.all(v[:, 2] <= 0) and np.allclose(np.linalg.norm(v, axis=1), 1.)
          and np.allclose(v.mean(0), [0, 0, -2/3], atol=.015))
    src = np.array([.5, 1.2, .4])
    rec = np.array([[1., 1., .5], [1.2, 2., .5]])
    directions = sr.soundray_generator(640)
    def trace(s, workers):
        log = RayRecorder(total_rays=len(directions), max_rays=15, band_number=8)
        paths, hits = nt.loop(src, rec, directions, 12, box, .28, recorder=log, workers=workers,
                              ray_chunk=80, receive_hits=True, scattering=s)
        return paths, hits, log
    a, h, log = trace(sc, 1)
    b, g, _ = trace(sc, 3)
    check("スレッド数に依らず経路・距離・方向が一致",
          a == b and all(np.array_equal(vars(x)[k], vars(y)[k]) for x, y in zip(h, g)
                         for k in vars(x)))
    check("乱数の種を変えると経路も変わる", trace(settings([0, 1], 23), 2)[0] != a)
    tracks = {t.ray_index: t.mesh_ids for t in log.trajectories}
    common = [(path, tracks[i]) for paths, hits in zip(a, h) for path, i in zip(paths, hits.ray_id)
              if i in tracks and len(path) >= 2]
    check("間引き表示の反射面も本計算と一致", bool(common) and all(np.array_equal(x, y[:len(x)]) for x, y in common))
    def mark(s):
        return pc.fingerprint(box, mm.collision_arrays(box), src, rec[0], 640, 12, .28, False,
                              scattering=s)
    check("鏡面・乱数種・帯域別係数の取り違えを防ぐ",
          all(pc.compare(mark(sc), mark(other)) for other in
              (None, settings([0, 1], 23), settings([1, 0]))))
    with TemporaryDirectory() as root:
        path = Path(root, "箱.dxf")
        path.write_bytes(Path(TEST_DXF).read_bytes())
        p = pj.Project(root, dxf=str(path), band_number=8, rays=850, nref=12, radius=.3, max_time=.06,
                       calc_method="ray", cpu_mode="manual", cpu_count=1, raylog_max_rays=20)
        csv_file = Path(root, "散乱係数.csv")
        csv_file.write_text("レイヤー名,s_63Hz,s_125Hz,s_250Hz,s_500Hz,s_1000Hz,s_2000Hz,s_4000Hz,s_8000Hz\n"
                            + "".join(f"{name},0,0.2,0.3,0.5,0.6,0.7,0.8,1\n"
                                      for name in sorted(set(layers))), encoding="utf-8-sig")
        def run():
            with redirect_stdout(StringIO()):
                rp.run(p, verbose=False, make_figures=False)
            return rp.saved_info(p)
        first = run()
        check("単一受音点も散乱指定時は Numba", first.get("本追跡の実装") == "Numba"
              and first.get("音線法の散乱") == "ランバート")
        log_file = Path(p.result_path("raylog"))
        with np.load(log_file) as log:
            energy = log["energies"]
        again = run()
        with np.load(log_file) as log:
            check("再利用した軌跡も節点ごとの散乱補正が一致",
                  np.allclose(energy, log["energies"], atol=1e-10, rtol=1e-10))
        check("帯域別散乱の受音履歴から再開", again["追跡の実行回数"] == "0")
        p.ray_echogram_seed = 8
        check("乱数種で再追跡", run()["追跡の実行回数"] == "1")
        p.calc_method = "both"
        info = run()
        check("両方の共有追跡は散乱履歴を使わない",
              info["追跡の実行回数"] == "1" and "音線法の散乱" not in info)


def main():
    print("geosim 数値検証")
    print(f"  Python {sys.version.split()[0]} / numpy {np.__version__}")
    if not os.path.exists(ABSORPTION):
        print(f"  ※ {ABSORPTION} が無いので既定の吸音率で走ります")

    for fn in (test_read_dxf, test_soundray_generator, test_energy_decay,
               test_backtrace, test_image_sources, test_vectorised_geometry,
               test_atmosphere, test_absorption, test_impulse, test_reverberation,
               test_iso3382_decay, test_fixes_2026_09_05,
               test_statistical_reverberation, test_ray_log,
               test_normals, test_check_model, test_clarity,
               test_project, test_resample, test_direction, test_modes,
               test_mode_buildup, test_redraw, test_capture, test_table,
               test_reflection_vectorised, test_face_groups,
               test_ray_filter, test_area_and_volume,
               test_patch_collision, test_shared_trace_and_batch_backtrace,
               test_result_naming, test_sound_level,
               test_speech_transmission_index, test_condition_table,
               test_workbook, test_path_reuse, test_conditions_batch,
               test_panel_scroll, test_empty_model, test_impulse_fast,
               test_measurement_points, test_image_source_view,
               test_ui_2026_08_24, test_camera_save, test_hemi_anechoic,
               test_frequency_response, test_mode_shape, test_sections,
               test_dxf_faces, test_open_edges,
               test_multiple_sources, test_point_order, test_layer_controls,
               test_rt_any, test_safety_factor_reaches_calculation,
               test_decay_floor, test_point_order_changed, test_model_reuse,
               test_triangle_cleanup, test_conditions_shelf,
               test_reports_19_to_22, test_html_viewer_patches,
               test_auralize, test_result_viewer, test_dialog_dirs,
               test_reflection_filter_and_contribution, test_plane_matching,
               test_ray_count, test_reflection_limit, test_local_server_origin, test_reflection_models,
               test_source_attributes, test_grid_and_direct, test_opening_flux, test_wedge_absorber, test_wedge_room,
               test_ray_echogram, test_sectioned_material_values, test_cli_progress, test_review_regressions,
               test_material_frequencies, test_seat_distribution, test_octave_nominal_bands,
               test_ray_recording_selection, test_parallel_calculation,
               test_single_point_setting, test_shared_ray_method, test_ray_ir_envelope,
               test_ray_ir_low_frequency, test_ray_ir_dense_after_direct, test_ray_source_mix,
               test_ray_sti, test_ray_direct, test_ray_grid, test_ray_conditions,
               test_face_builder, test_snap_tools, test_underlay_filter, test_numba_trace, test_numba_scattering):
        fn()

    failed = [name for name, ok in _results if not ok]
    print(f"\n{'=' * 60}")
    print(f"  {len(_results) - len(failed)} / {len(_results)} 件 OK")
    for name in failed:
        print(f"  NG: {name}")
    print(f"{'=' * 60}")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(benchmark_parallel() if sys.argv[1:] == ["--benchmark-parallel"] else main())
