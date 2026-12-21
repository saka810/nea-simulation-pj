"""ビルド後に実行する任意の C++ 共有追跡の照合。"""
from contextlib import redirect_stdout
from io import StringIO
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "geosim"))
import cpp_trace
import loop_reflectionmesh as lr
import read_dxffile as rd
import sound_ray as sr
from ray_recorder import RayRecorder


class TestCppTrace(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mesh = rd.read_model(str(ROOT / "test.dxf"), verbose=False).mesh
        cls.source = np.array([0.45, 1.02, 0.48])
        cls.receivers = np.array([[1., 1., .5], [.6, 2.5, .25], [.25, .75, .3]])
        cls.dirs = np.vstack((np.eye(3), -np.eye(3), sr.soundray_generator(573)))

    def compare(self, mesh, nref, radius, *, length=None, both=False, incoming=True,
                recorder=False, workers=3, receive_hits=True):
        def run(fn, threads):
            stats = {}
            log = RayRecorder(total_rays=len(self.dirs), max_rays=7) if recorder else None
            result = fn(self.source, self.receivers, self.dirs, nref, mesh, radius,
                        ray_chunk=127, max_length=length, two_sided=both, workers=threads,
                        receive_hits=receive_hits, arrival_directions=incoming,
                        recorder=log, stats=stats)
            return result, stats, log.summary() if log is not None else None

        expected, counts, summary = run(lr.loop, 1)
        actual, stats, recorded = run(cpp_trace.loop, workers)
        self.assertEqual(stats, counts)
        self.assertEqual(recorded, summary)
        if not receive_hits:
            self.assertEqual(actual, expected)
            return
        self.assertEqual(actual[0], expected[0])
        self.assertEqual(len(actual[1]), len(self.receivers))
        for ref, got in zip(expected[1], actual[1]):
            for name in ("ray_id", "distance", "chord", "direction"):
                np.testing.assert_array_equal(getattr(got, name), getattr(ref, name))

    def test_history_order(self):
        self.compare(self.mesh, 34, .23, length=16., recorder=True)

    def test_direct(self):
        self.compare(self.mesh, 0, .25, length=.3, incoming=False, workers=1)

    def test_two_sided_and_growing_buffer(self):
        self.compare(self.mesh, 14, 4., both=True)

    def test_open_end(self):
        self.compare(self.mesh[:1], 8, .32, length=7.)

    def test_paths_only(self):
        self.compare(self.mesh, 8, .25, receive_hits=False)

    def test_invalid_direction(self):
        with self.assertRaises(ValueError):
            cpp_trace.loop(self.source, self.receivers, [[0, 0, 0]], 8, self.mesh, .3)

    def test_project_switch_and_reuse(self):
        import project as pj
        import run_project as rp

        with TemporaryDirectory() as folder, redirect_stdout(StringIO()):
            lines = (ROOT / "test.dxf").read_bytes().splitlines()
            at = next(i for i, line in enumerate(lines) if line.strip() == b"POINT") - 1
            lines[at:at] = b"0 POINT 8 rec 10 1350 20 2100 30 450".split()
            dxf = Path(folder, "箱.dxf")
            dxf.write_bytes(b"\n".join(lines) + b"\n")
            project = pj.Project(folder, dxf=str(dxf), rays=600, nref=16, radius=.28,
                                 max_time=.07, cpu_mode="manual", cpu_count=1,
                                 calc_method="ray", raylog_max_rays=7)
            with patch.dict(os.environ, GEOSIM_CPP_TRACE="1"):
                rp.run(project, verbose=False, make_figures=False)
            self.assertEqual(rp.saved_info(project)["本追跡の実装"], "C++")
            project.calc_method = "image"
            with patch.dict(os.environ, GEOSIM_CPP_TRACE="0"), \
                    patch.object(lr, "loop", side_effect=AssertionError("不要な追跡")):
                rp.run(project, verbose=False, make_figures=False)
            info = rp.saved_info(project)
            self.assertEqual(info["追跡の実行回数"], "0")
            self.assertEqual(info["バックトレースの実行回数"], "2")
            self.assertEqual(info["経路再利用の組数"], "2")


if __name__ == "__main__":
    unittest.main()
