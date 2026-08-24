from __future__ import annotations

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np


STAGE_DIR = Path(__file__).resolve().parents[1]
PROJECT_ROOT = STAGE_DIR.parent
sys.path.insert(0, str(PROJECT_ROOT / "lib"))

from topolock import datafile


def write_dump(path: Path, steps: list[int]) -> None:
    with path.open("w", encoding="utf-8") as handle:
        for step in steps:
            handle.write(f"ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n4\n")
            handle.write("ITEM: BOX BOUNDS pp pp pp\n-10 10\n-10 10\n-10 10\n")
            handle.write("ITEM: ATOMS id type xu yu zu\n")
            for atom in range(1, 5):
                handle.write(f"{atom} 1 {atom + step / 100:.3f} 0 0\n")


class ResumeReaderTests(unittest.TestCase):
    def test_abandoned_branch_is_removed(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp)
            write_dump(run / "traj.lammpstrj", [0, 10, 20, 30])
            write_dump(run / "traj.part1.lammpstrj", [20, 30, 40])
            (run / "passage_log.tsv").write_text(
                "# start_step 0\n# step_prev\tstep_curr\ti\tj\ts\tsign\n"
                "0\t10\t0\t2\t0.5\t1\n20\t25\t0\t2\t0.5\t-1\n25\t30\t0\t2\t0.5\t1\n",
                encoding="utf-8",
            )
            (run / "passage_log.part1.tsv").write_text(
                "# start_step 20\n# step_prev\tstep_curr\ti\tj\ts\tsign\n"
                "20\t25\t0\t2\t0.5\t1\n30\t35\t0\t2\t0.5\t-1\n",
                encoding="utf-8",
            )
            trajectory = datafile.read_run_trajectory(run)
            events = datafile.read_run_passage_log(run)
            self.assertEqual(trajectory.steps.tolist(), [0, 10, 20, 30, 40])
            self.assertEqual(events["step_curr"].tolist(), [10, 25, 35])
            self.assertTrue(np.all(np.diff(trajectory.steps) > 0))


if __name__ == "__main__":
    unittest.main()

