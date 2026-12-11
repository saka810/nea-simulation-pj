"""論理コア数の設定と、計算中に共有するプロセスプール。"""
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from concurrent.futures.process import BrokenProcessPool
from contextlib import contextmanager
from numbers import Integral
import multiprocessing as mp
import multiprocessing.spawn as mp_spawn
import os
from threading import Lock

import numpy as np

import mesh_method as mm


CPU_LABELS = {"half": "全コアの半分", "all": "全コア", "quarter": "全コアの1/4",
              "manual": "数を指定"}
_THREAD_ENV = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
               "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")
_SPAWN_LOCK = Lock()


def logical_cores():
    return os.cpu_count() or 1


def resolve(mode, count, cores=None):
    """設定を実行する PC のプロセス数に換算する。"""
    cores = logical_cores() if cores is None else cores
    if mode == "manual":
        if isinstance(count, bool) or not isinstance(count, Integral) or count < 1:
            raise ValueError(f"使うコア数は 1 以上の整数で指定してください（指定値 {count!r}）")
        if count > cores:
            print(f"[run] 警告: 指定した {count} コアはこの PC の論理コア数を超えるため、"
                  f"{cores} コアを使います")
        return min(int(count), cores)
    if mode not in ("half", "all", "quarter"):
        raise ValueError(f"コア数の決め方 {mode!r} が不正です（half / all / quarter / manual）")
    return max(1, cores // {"half": 2, "all": 1, "quarter": 4}[mode])


class ParallelError(RuntimeError):
    """並列計算を続けられないときは、原因を表示して実行を止める。"""


def _initialize(faces, absorption, shape):
    global _worker_faces, _worker_absorption
    _worker_faces = faces
    _worker_absorption = np.frombuffer(absorption, dtype=np.float64).reshape(shape)


def _execute(function, arguments):
    return function(_worker_faces, _worker_absorption, *arguments)


def _light_preparation_data(name):
    """ワーカーに**起動スクリプト（`__main__`）を読み直させない**。

    spawn は子プロセスで起動スクリプトをもう一度読み込む。`run_project.py` や `app.py` から
    起動すると、図・画面まわりの重いライブラリまでワーカーの数だけ読み直すことになり、
    大規模アリーナのモデル・12 コアで追跡が 18 秒かかった（読み直しをやめると 3 秒。
    2026-12-11 実測）。ワーカーが呼ぶ関数はすべて `geosim/` のモジュールにあるので、
    起動スクリプトは要らない（`sys.path` は引き継がれる）。
    ★副作用として、起動スクリプトに `if __name__ == "__main__":` が無くても
      子プロセスが画面や計算を再実行することがなくなる。
    """
    data = _original_preparation_data(name)
    data.pop("init_main_from_path", None)
    data.pop("init_main_from_name", None)
    return data


_original_preparation_data = mp_spawn.get_preparation_data


@contextmanager
def _single_thread_before_spawn():
    # spawn では初期化関数より先に NumPy が読み込まれる。子が環境を継承する間だけ設定する。
    with _SPAWN_LOCK:
        previous = {name: os.environ.get(name) for name in _THREAD_ENV}
        try:
            os.environ.update(dict.fromkeys(_THREAD_ENV, "1"))
            mp_spawn.get_preparation_data = _light_preparation_data
            yield
        finally:
            mp_spawn.get_preparation_data = _original_preparation_data
            for name, value in previous.items():
                if value is None:
                    os.environ.pop(name, None)
                else:
                    os.environ[name] = value


# ワーカーへ 1 回に渡す本数の上限（2026-12-11 実測。HBN240018・論理 24 コア・箱モデル）。
#   元の塊（2 万本）のまま渡すと、一時配列がキャッシュに収まらず、同時に走るワーカーが
#   メモリの読み書きを取り合って伸びない（12 コアで 2.4 倍）。1,000 本に刻むと 6.4 倍。
#   500 本にしても変わらない。★結果を並べる単位は元の塊のままなので、結果は変わらない
PIECE = 1000

# 追跡で 1 回に渡す「音線数 × 面（同一平面パッチ）の数」の目安（2026-12-11 実測）。
#   交差判定の一時配列はこの大きさになるので、本数でなく積で決める。
#   箱モデル（12 面）は 1,000〜2,000 本、大規模アリーナ（849 パッチ）は 15〜30 本が最速で、
#   どちらも積が 1.3 万〜2.5 万。アリーナ・12 コアで 1,000 本 6.5 秒 → 30 本 2.2 秒。
#   8 本より小さくすると、呼び出しの手間が勝って遅くなる
RAY_ELEMENTS = 16000


def ray_piece(faces):
    """追跡でワーカーへ 1 回に渡す音線の本数（面が多いほど少なくする）。"""
    count = int(getattr(faces, "count", 0) or len(faces.normal))
    return max(8, min(PIECE, RAY_ELEMENTS // max(1, count)))


def chunks(total, step, workers, piece=PIECE):
    """元の塊（結果を並べる単位）を保ったまま、ワーカーへ渡す大きさに刻む。

    `workers` が 1 のとき（直列の試し追跡）は刻まない。
    """
    if workers <= 1:
        substep = step
    else:
        substep = max(1, min(step, piece, total // workers))
    for group in range(0, total, step):
        end = min(group + step, total)
        for start in range(group, end, substep):
            yield group, start, min(start + substep, end)


class RunPool:
    """音源・受音点・計算段階をまたいで、同じ形状をワーカーに保持する。"""

    def __init__(self, workers, mesh, two_sided=False, faces=None):
        self.workers = workers
        self.used_workers = 0
        self.faces = mm.collision_arrays(mesh, two_sided) if faces is None else faces
        context = mp.get_context("spawn")
        shape = (len(mesh), len(np.atleast_1d(mesh[0].absorption_coefficient)) if mesh else 0)
        try:
            # 吸音率だけを工程の間に貼り替える。処理中のワーカーは読み取り専用。
            absorption = context.RawArray("d", shape[0] * shape[1])
            self.absorption = np.frombuffer(absorption, dtype=np.float64).reshape(shape)
            self.executor = ProcessPoolExecutor(
                max_workers=workers, mp_context=context, initializer=_initialize,
                initargs=(self.faces, absorption, shape))
        except (OSError, RuntimeError, ValueError) as error:
            raise ParallelError(f"{workers} コアの計算プールを作れません: {error}") from error

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.executor.shutdown(cancel_futures=True)

    def map(self, function, tasks, total, progress=None):
        """進捗は完了順に通知し、結果は入力順に返す。待機中の塊数を制限する。"""
        remaining = iter(enumerate(tasks))
        pending, ordered = {}, {}
        next_result = submitted = completed = 0
        try:
            while True:
                # 先頭の塊が遅い場合も、未連結の結果を無制限に貯めない。
                limit = next_result + 2 * self.workers
                batch = []
                while len(pending) + len(batch) < self.workers and submitted < limit:
                    item = next(remaining, None)
                    if item is None:
                        break
                    index, (size, args) = item
                    batch.append((index, size, args))
                    submitted += 1
                if batch:
                    with _single_thread_before_spawn():
                        for index, size, args in batch:
                            future = self.executor.submit(_execute, function, args)
                            pending[future] = index, size
                    self.used_workers = min(self.workers, max(self.used_workers, submitted))
                if not pending:
                    break
                finished, _ = wait(pending, return_when=FIRST_COMPLETED)
                for future in finished:
                    index, size = pending.pop(future)
                    ordered[index] = future.result()
                    completed += size
                if progress is not None:
                    progress(completed / total)
                while next_result in ordered:
                    yield ordered.pop(next_result)
                    next_result += 1
        except (BrokenProcessPool, OSError) as error:
            raise ParallelError(f"{self.workers} コアの並列計算を続けられません: "
                                f"{type(error).__name__}: {error}") from error
