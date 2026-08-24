from __future__ import annotations

import math
import os
from pathlib import Path
import tempfile
import unittest

from helpers import FIXTURES, PROJECT_ROOT
from topolock_integration.errors import ContractError
from topolock_integration.level1 import (
    REFERENCE_ROLE,
    aggregate_ring_replay,
    load_ctd_endpoint_reference,
    load_density_reference,
    replay_recorded_ring_run,
)


LEVEL1_FIXTURES = FIXTURES / "level1"
DENSITY_HEADER = (
    "phi\tn_pass\tn_create\tn_remove\tn_pass_from_unknot\t"
    "n_pass_from_knot\tP_create\tP_remove\tB_topo\n"
)


class Level1ReplayTests(unittest.TestCase):
    def test_bundled_density_reference_is_strictly_reference_only(self):
        rows = load_density_reference(LEVEL1_FIXTURES / "density_reference.tsv")
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(row["role"] == REFERENCE_ROLE for row in rows))
        self.assertTrue(all(not row["runtime_transition_allowed"] for row in rows))
        self.assertAlmostEqual(rows[0]["P_create"], 1 / 4)
        self.assertAlmostEqual(rows[0]["P_remove"], 2 / 4)
        self.assertAlmostEqual(rows[0]["B_topo"], -1 / 4)
        self.assertTrue(math.isnan(rows[-1]["B_topo"]))

    def test_density_count_probability_and_btopo_identities_fail_closed(self):
        invalid_rows = {
            "count partition": "0\t9\t1\t2\t4\t4\t0.25\t0.5\t-0.25\n",
            "create numerator": "0\t8\t5\t2\t4\t4\t1.0\t0.5\t0.5\n",
            "conditional probability": "0\t8\t1\t2\t4\t4\t0.3\t0.5\t-0.2\n",
            "probability range": "0\t8\t1\t2\t4\t4\t1.2\t0.5\t0.7\n",
            "B_topo identity": "0\t8\t1\t2\t4\t4\t0.25\t0.5\t0.0\n",
            "zero denominator": "0\t4\t0\t2\t0\t4\t0.0\t0.5\t-0.5\n",
        }
        with tempfile.TemporaryDirectory() as directory:
            for name, row in invalid_rows.items():
                with self.subTest(name=name):
                    table = Path(directory) / f"{name.replace(' ', '-')}.tsv"
                    table.write_text(DENSITY_HEADER + row, encoding="utf-8")
                    with self.assertRaises(ContractError):
                        load_density_reference(table)

    def test_bundled_ctd_axes_remain_distinct_and_reference_only(self):
        rows = load_ctd_endpoint_reference(LEVEL1_FIXTURES / "ctd_endpoint_reference.tsv")
        axes = {(row["line"], row["axis1_name"], row["axis2_name"]) for row in rows}
        self.assertIn(("explicit-particles", "N_prot", "eps_P"), axes)
        self.assertIn(("implicit-spring", "N_bridge", "k_off"), axes)
        self.assertTrue(all(not row["runtime_transition_allowed"] for row in rows))

    def test_ctd_endpoint_probability_must_match_counts(self):
        text = (
            "line\taxis1_name\taxis1\taxis2_name\taxis2\tn\tn_endpoint\tp_endpoint\n"
            "explicit-particles\tN_prot\t20\teps_P\t3.5\t4\t3\t0.5\n"
        )
        with tempfile.TemporaryDirectory() as directory:
            table = Path(directory) / "invalid-ctd.tsv"
            table.write_text(text, encoding="utf-8")
            with self.assertRaises(ContractError):
                load_ctd_endpoint_reference(table)

    def test_ring_reference_aggregation(self):
        result = aggregate_ring_replay(
            [
                {"before": "unknot", "after": "3_1"},
                {"before": "unknot", "after": "unknot"},
                {"before": "3_1", "after": "unknot"},
                {"before": "3_1", "after": "3_1"},
            ],
            passage_enabled=True,
        )
        self.assertEqual(result["P_create"], 0.5)
        self.assertEqual(result["P_remove"], 0.5)
        self.assertEqual(result["B_topo"], 0.0)
        self.assertEqual(result["role"], REFERENCE_ROLE)
        self.assertFalse(result["runtime_transition_allowed"])

    def test_passage_off_btopo_is_nan(self):
        result = aggregate_ring_replay([], passage_enabled=False)
        self.assertTrue(math.isnan(result["P_create"]))
        self.assertTrue(math.isnan(result["P_remove"]))
        self.assertTrue(math.isnan(result["B_topo"]))

    def test_recorded_ring_fixture_replays_exact_endpoints(self):
        replay = replay_recorded_ring_run(
            LEVEL1_FIXTURES / "ring_passages.tsv",
            LEVEL1_FIXTURES / "ring_topology.tsv",
            passage_enabled=True,
        )
        self.assertEqual(replay["n_intervals"], 4)
        self.assertEqual(replay["n_unavailable_attribution_events"], 0)
        self.assertFalse(replay["runtime_transition_allowed"])
        aggregate = replay["aggregate"]
        self.assertEqual(aggregate["n_pass"], 4)
        self.assertEqual(aggregate["n_create"], 1)
        self.assertEqual(aggregate["n_remove"], 1)
        self.assertEqual(aggregate["P_create"], 0.5)
        self.assertEqual(aggregate["P_remove"], 0.5)

    def test_multi_event_attribution_rejects_by_default(self):
        with self.assertRaisesRegex(ContractError, "individual topology attribution is unavailable"):
            replay_recorded_ring_run(
                LEVEL1_FIXTURES / "ring_passages_multi.tsv",
                LEVEL1_FIXTURES / "ring_topology.tsv",
                passage_enabled=True,
            )

    def test_multi_event_attribution_can_be_explicitly_unavailable(self):
        replay = replay_recorded_ring_run(
            LEVEL1_FIXTURES / "ring_passages_multi.tsv",
            LEVEL1_FIXTURES / "ring_topology.tsv",
            passage_enabled=True,
            multi_event_policy="unavailable",
        )
        self.assertEqual(replay["n_unavailable_attribution_events"], 2)
        self.assertEqual(
            replay["intervals"][0]["individual_event_attribution"],
            "unavailable_multi_event",
        )
        self.assertEqual(replay["aggregate"]["n_pass"], 3)
        self.assertEqual(replay["aggregate"]["P_create"], 0.5)

    def test_recorded_ring_replay_rejects_missing_endpoint_label(self):
        with tempfile.TemporaryDirectory() as directory:
            labels = Path(directory) / "labels.tsv"
            labels.write_text("# step\tlabel\n100\tUN\n", encoding="utf-8")
            with self.assertRaisesRegex(ContractError, "lacks exact endpoint"):
                replay_recorded_ring_run(
                    LEVEL1_FIXTURES / "ring_passages_multi.tsv",
                    labels,
                    passage_enabled=True,
                    multi_event_policy="unavailable",
                )

    def test_recorded_passage_off_rejects_any_event(self):
        with self.assertRaisesRegex(ContractError, "passage-off"):
            replay_recorded_ring_run(
                LEVEL1_FIXTURES / "ring_passages.tsv",
                LEVEL1_FIXTURES / "ring_topology.tsv",
                passage_enabled=False,
            )

    def test_recorded_passage_off_requires_topology_invariance(self):
        with tempfile.TemporaryDirectory() as directory:
            passages = Path(directory) / "passages.tsv"
            passages.write_text(
                "# step_prev\tstep_curr\ti\tj\ts\tsign\n",
                encoding="utf-8",
            )
            invariant = Path(directory) / "invariant.tsv"
            invariant.write_text("# step\tlabel\n0\tUN\n10\tunknot\n", encoding="utf-8")
            replay = replay_recorded_ring_run(
                passages,
                invariant,
                passage_enabled=False,
            )
            self.assertEqual(replay["aggregate"]["n_pass"], 0)
            changed = Path(directory) / "changed.tsv"
            changed.write_text("# step\tlabel\n0\tUN\n10\t3_1\n", encoding="utf-8")
            with self.assertRaisesRegex(ContractError, "changes global ring topology"):
                replay_recorded_ring_run(passages, changed, passage_enabled=False)

    @unittest.skipUnless(
        os.environ.get("TOPOLOCK_RUN_REAL_LEVEL1") == "1",
        "real upstream Level-1 replay is optional; set TOPOLOCK_RUN_REAL_LEVEL1=1",
    )
    def test_optional_real_upstream_ring_replay(self):
        run_dir = (
            PROJECT_ROOT
            / "03-H1-density"
            / "outfile"
            / "C-fine"
            / "topo_R20.27_rep00"
        )
        replay = replay_recorded_ring_run(
            run_dir / "passage_log.tsv",
            run_dir / "knot_labels.tsv",
            passage_enabled=True,
            multi_event_policy="unavailable",
        )
        self.assertGreater(replay["aggregate"]["n_pass"], 0)
        self.assertGreater(replay["n_unavailable_attribution_events"], 0)


if __name__ == "__main__":
    unittest.main()
