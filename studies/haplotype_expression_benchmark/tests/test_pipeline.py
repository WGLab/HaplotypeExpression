import csv
import importlib.util
import json
import math
import sys
import tempfile
import unittest
from pathlib import Path

from hapbench.demo import make_demo
from hapbench.evaluate import bootstrap, correlation, evaluate, metrics
from hapbench.labels import cluster_counts, config_from, exclusion, load_wgs, prepare, reconcile
from hapbench.metadata import build_metadata
from hapbench.tables import read_table, write_table


def snv(pos, ha=0.9, depth=100, alt="G"):
    return {"geneID": "g", "geneChr": "chr1", "snv_pos": str(pos), "snv_ref": "A", "snv_alt": alt,
            "hat_Z_prob_revised": "0.95", "snv_depth_bulk": str(depth), "h_A": str(ha)}


class PhaseTests(unittest.TestCase):
    def setUp(self):
        self.cfg = config_from()
        self.wgs = {("chr1", 100): ("A", "G", 1, 0), ("chr1", 200): ("A", "G", 1, 0)}
        self.positions = {"chr1": [100, 200]}

    def test_orientation_and_tie(self):
        for ha, orientation in ((0.9, 1), (0.1, -1)):
            result = reconcile([snv(100, ha), snv(200, ha)], self.wgs, self.positions, self.cfg)
            self.assertEqual(result["o_g"], orientation)
            self.assertAlmostEqual(result["phi_g"], 1)
        tie = reconcile([snv(100, 0.9), snv(200, 0.1)], self.wgs, self.positions, self.cfg)
        self.assertEqual(tie["orientation_resolved"], 0)
        self.assertEqual(tie["o_g"], "")

    def test_single_anchor_is_not_two_anchors(self):
        result = reconcile([snv(100)], self.wgs, self.positions, self.cfg)
        self.assertEqual(result["phi_g"], 1)
        self.assertEqual(result["n_anchors"], 1)
        self.assertEqual(result["effective_anchors"], 1)

    def test_no_direction_at_half_and_no_neighbor(self):
        a = reconcile([snv(100, 0.5)], self.wgs, self.positions, self.cfg)
        b = reconcile([snv(100)], self.wgs, {"chr1": [100]}, self.cfg)
        self.assertEqual(a["orientation_resolved"], 0)
        self.assertEqual(b["orientation_resolved"], 0)

    def test_ref_alt_mismatch_does_not_anchor(self):
        result = reconcile([snv(100, alt="C")], self.wgs, self.positions, self.cfg)
        self.assertEqual(result["allele_mismatch"], 1)
        self.assertEqual(result["n_anchors"], 0)

    def test_duplicate_snv_not_double_counted(self):
        result = reconcile([snv(100), snv(100)], self.wgs, self.positions, self.cfg)
        self.assertEqual(result["n_anchors"], 1)
        with self.assertRaisesRegex(ValueError, "conflicting"):
            reconcile([snv(100), snv(100, 0.1)], self.wgs, self.positions, self.cfg)

    def test_coordinates_can_be_one_based_explicitly(self):
        a = reconcile([snv(100), snv(200)], self.wgs, self.positions, self.cfg)
        cfg = {**self.cfg, "la_coordinate_base": 1}
        b = reconcile([snv(101), snv(201)], self.wgs, self.positions, cfg)
        self.assertEqual(a, b)

    def test_invalid_values_fail(self):
        for field, value in (("h_A", "nan"), ("snv_depth_bulk", "-1"), ("hat_Z_prob_revised", "1.5")):
            row = snv(100)
            row[field] = value
            with self.assertRaises(ValueError):
                reconcile([row], self.wgs, self.positions, self.cfg)

    def test_minor_alpha_retains_phasable_budget(self):
        row = {"n_reads": "100", "n_reads_phasable": "40", "alpha_hat": ".2", "major_hap": "B"}
        self.assertEqual(cluster_counts(row, self.cfg), (8, 32, 100))
        row["alpha_hat"] = ".8"
        with self.assertRaises(ValueError):
            cluster_counts(row, self.cfg)

    def test_zero_phasable_allows_missing_alpha(self):
        self.assertEqual(cluster_counts({"n_reads": "100", "n_reads_phasable": "0"}, self.cfg), (0, 0, 100))

    def test_direct_counts_preserve_fractional_reads(self):
        cfg = {**self.cfg, "count_mode": "cluster_counts", "summary_columns": {
            "total": "total", "cluster_a": "a", "cluster_b": "b"}}
        self.assertEqual(cluster_counts({"total": 100, "a": 20.5, "b": 15.2}, cfg), (20.5, 15.2, 100))
        with self.assertRaises(ValueError):
            cluster_counts({"total": 10, "a": 20.5, "b": 15.2}, cfg)

    def test_cells_excluded(self):
        row = {"sample_type": "cell_line", "condition": "unperturbed", "tissue": "Cells - Cultured fibroblasts"}
        self.assertEqual(exclusion(row), "cell_line")
        row["sample_type"] = "tissue"
        with self.assertRaises(ValueError):
            exclusion(row)

    def test_legacy_numeric_parity_for_informative_inputs(self):
        legacy = Path(__file__).resolve().parents[3] / "src/confide_loader/reconcile.py"
        if not legacy.exists():
            self.skipTest("standalone checkout does not include legacy reference")
        spec = importlib.util.spec_from_file_location("legacy_reconcile", legacy)
        module = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = module
        spec.loader.exec_module(module)
        rows = [snv(100, .9, 100), snv(200, .1, 40)]
        old = module.reconcile_gene([module.SnvPhase(100, .95, 100, 1, 1), module.SnvPhase(200, .95, 40, -1, 1)], [100, 200])
        new = reconcile(rows, self.wgs, self.positions, self.cfg)
        self.assertAlmostEqual(new["phi_g"], old.phi_g)
        self.assertAlmostEqual(new["Phi_g"], old.Phi_g)
        self.assertEqual(new["o_g"], old.o_g)


class EvaluationTests(unittest.TestCase):
    def test_centering_removes_gene_baseline(self):
        rows = []
        for g, base in (("g1", 0), ("g2", 100000)):
            for i in range(5):
                rows.append({"gene_id": g, "donor_id": str(i), "obs_A": base + i,
                             "pred_A": base - i, "obs_D": i - 2, "pred_D": i - 2})
        result = metrics(rows, [1] * len(rows))
        self.assertAlmostEqual(result["r_A"], -1)
        self.assertAlmostEqual(result["r_D"], 1)
        self.assertAlmostEqual(result["gap"], 2)
        self.assertEqual(bootstrap(rows, 40, 2), bootstrap(rows, 40, 2))

    def test_undefined_correlation_not_zero(self):
        self.assertIsNone(correlation([1, 1, 1], [1, 2, 3], [1, 1, 1]))
        self.assertIsNone(correlation([1, 2], [1, 2], [0, 0]))

    def test_end_to_end_matched_sets_and_direction(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture = root / "input"
            make_demo(fixture)
            labels = prepare(fixture / "manifest.tsv", root / "labels")
            self.assertEqual(len(labels), 48)
            self.assertTrue(all(r["eligible"] for r in labels))
            self.assertTrue(all(r["n_H1"] + r["n_H2"] == r["n_phasable"] for r in labels))
            result = evaluate(root / "labels/labels.tsv", fixture / "predictions.tsv", fixture / "totals.tsv",
                              root / "eval", resamples=40)
            self.assertEqual(len(result), 2)
            self.assertEqual(result[0]["n_rows"], result[1]["n_rows"])
            self.assertGreater(result[0]["r_D"], .99)
            self.assertTrue((root / "eval/figure1_pilot.svg").exists())
            # Flip only DNA prediction orientation: must expose a strongly negative r_D.
            predictions = list(read_table(fixture / "predictions.tsv"))
            for row in predictions:
                row["prediction_H1"], row["prediction_H2"] = row["prediction_H2"], row["prediction_H1"]
            write_table(fixture / "flipped.tsv", predictions)
            flipped = evaluate(root / "labels/labels.tsv", fixture / "flipped.tsv", fixture / "totals.tsv",
                               root / "flip", resamples=20)
            self.assertAlmostEqual(flipped[0]["r_D"], -result[0]["r_D"])
            self.assertAlmostEqual(flipped[0]["r_A"], result[0]["r_A"])
            # A missing prediction in one model removes that key for both models.
            write_table(fixture / "missing.tsv", predictions[1:])
            missing = evaluate(root / "labels/labels.tsv", fixture / "missing.tsv", fixture / "totals.tsv",
                               root / "missing", resamples=20)
            self.assertEqual([r["n_rows"] for r in missing], [47, 47])
            with self.assertRaisesRegex(ValueError, "empty"):
                prepare(fixture / "manifest.tsv", root / "labels")

    def test_replicates_fail_and_cells_need_no_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            rows = make_demo(root / "input")
            rows.append({**rows[0], "sample_id": "replicate"})
            write_table(root / "input/duplicate.tsv", rows)
            with self.assertRaisesRegex(ValueError, "duplicate key"):
                prepare(root / "input/duplicate.tsv", root / "bad")
            rows[-1] = {**rows[0], "sample_id": "cell", "sample_type": "cell_line",
                        "donor_id": "", "summary_path": "missing", "snv_path": "missing", "wgs_path": "missing"}
            write_table(root / "input/with_cell.tsv", rows)
            labels = prepare(root / "input/with_cell.tsv", root / "ok")
            self.assertEqual(len(labels), 48)
            self.assertEqual(len(list(read_table(root / "ok/excluded_samples.tsv"))), 1)

    def test_failed_qc_rows_remain_and_unresolved_counts_are_blank(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            make_demo(root / "input")
            path = root / "input/DEMO-S0.snv.tsv"
            rows = list(read_table(path))
            rows[1]["h_A"] = ".1"  # Two equally weighted anchors now conflict.
            rows[2]["snv_alt"] = "T"  # Explicit REF/ALT mismatch for the next gene.
            write_table(path, rows)
            labels = prepare(root / "input/manifest.tsv", root / "labels")
            tie, mismatch = labels[:2]
            self.assertEqual(len(labels), 48)
            self.assertEqual(tie["n_H1"], "")
            self.assertEqual(tie["observed_log_ratio"], "")
            self.assertIn("unresolved_orientation", tie["qc_reasons"])
            self.assertEqual(tie["eligible"], 0)
            self.assertIn("allele_mismatch", mismatch["qc_reasons"])
            self.assertEqual(mismatch["eligible"], 0)

    def test_wrong_wgs_donor_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            make_demo(Path(tmp) / "input")
            with self.assertRaisesRegex(ValueError, "donor mismatch"):
                load_wgs(Path(tmp) / "input/DEMO-D0.wgs.tsv", "wrong")


class MetadataTests(unittest.TestCase):
    def test_public_cohort_reproduces_offline(self):
        source = Path(__file__).resolve().parents[1] / "metadata/gtex_v9"
        with tempfile.TemporaryDirectory() as tmp:
            records = build_metadata(source / "long_read_header.tsv", source / "annotation_subset.tsv", Path(tmp) / "metadata")
            included = [r for r in records if r["include"]]
            self.assertEqual(len(records), 92)
            self.assertEqual(len(included), 66)
            self.assertEqual(len({r["donor_id"] for r in included}), 46)
            self.assertEqual(len({r["tissue"] for r in included}), 13)
            self.assertEqual(len({r["specimen_id"] for r in included}), 54)


if __name__ == "__main__":
    unittest.main()
