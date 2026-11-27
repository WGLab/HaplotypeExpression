import csv
import tempfile
import unittest
from pathlib import Path

from hapbench.coverage import coverage
from hapbench.la_light import adapt, merge_blocks
from hapbench.tables import read_table, write_table


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["", *rows[0].keys()])
        writer.writeheader()
        for i, row in enumerate(rows):
            writer.writerow({"": i, **row})


def la_dir(root, alpha="0.25", hap_a="3.0", hat="0.75"):
    d = Path(root) / "la"
    (d / "PARAMS_gtboth.txt").parent.mkdir(parents=True, exist_ok=True)
    (d / "PARAMS_gtboth.txt").write_text("tissue=Liver sample=S1 donor=D1\ncommit=abc date=x\n")
    write_csv(d / "summary_statistics_gtboth" / "summary_statistics.csv",
              [{"geneID": "g", "n_reads": "6", "n_reads_phasable": "4", "alpha_hat": alpha,
                "major_hap": "A", "n_phase_blocks": "2"}])
    write_csv(d / "count_matrix_hap_gtboth" / "all_genes" / "isoform_agg.csv",
              [{"hapA": hap_a, "hapB": str(4 - float(hap_a)), "geneID": "g"}])
    write_csv(d / "snv_hap_gtboth" / "snv_hap_map.csv",
              [{"chrom": "chr1", "pos": "100", "ref": "A", "alt": "G", "depth": "4", "h_m": "1",
                "h_A": "1", "phase_block": "1", "geneID": "g"},
               {"chrom": "chr1", "pos": "900", "ref": "A", "alt": "G", "depth": "4", "h_m": "1",
                "h_A": "0", "phase_block": "2", "geneID": "g"}])
    reads = [{"Read": f"r{i}", "reads_phasable": "1", "hat_I": h, "hat_I_B": "0", "read_block": b, "geneID": "g"}
             for i, (h, b) in enumerate([("1", "1"), ("1", "1"), (hat, "2"), ("0.25", "2")])]
    reads.append({"Read": "r9", "reads_phasable": "0", "hat_I": "1", "hat_I_B": "0", "read_block": "0", "geneID": "g"})
    write_csv(d / "snv_hap_gtboth" / "read_hap_map.csv", reads)
    return d


class AdapterTests(unittest.TestCase):
    def test_gene_and_block_units(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            adapt(la_dir(tmp), "S1", "D1", out, split_blocks=True)
            gene = list(read_table(out / "summary.tsv"))
            self.assertEqual((gene[0]["n_clusA"], gene[0]["n_clusB"]), ("3.0", "1.0"))
            blocks = {r["gene_id"]: r for r in read_table(out / "summary_blocks.tsv")}
            self.assertEqual(set(blocks), {"g::1", "g::2"})
            self.assertAlmostEqual(float(blocks["g::2"]["n_clusA"]), 1.0)
            self.assertEqual({r["geneID"] for r in read_table(out / "snv_blocks.tsv")}, {"g::1", "g::2"})

    def test_rejects_non_minor_alpha_and_frame_mismatch(self):
        for kwargs, msg in (({"alpha": "0.75"}, "alpha_hat"), ({"hap_a": "2.0", "alpha": "0.5"}, "read_hap_map")):
            with tempfile.TemporaryDirectory() as tmp:
                with self.assertRaisesRegex(ValueError, msg):
                    adapt(la_dir(tmp, **kwargs), "S1", "D1", Path(tmp) / "out")

    def test_rejects_sample_binding_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(ValueError, "sample/donor"):
                adapt(la_dir(tmp), "S2", "D1", Path(tmp) / "out")


def label(sample, donor, tissue, gene, eligible="1", **extra):
    return {"sample_id": sample, "donor_id": donor, "tissue": tissue, "gene_id": gene,
            "eligible": eligible, **extra}


class CoverageTests(unittest.TestCase):
    def test_donors_deduplicated_across_tissues(self):
        rows = [label("s1", "d1", "Liver", "g"), label("s2", "d2", "Liver", "g"),
                label("s3", "d1", "Lung", "g"), label("s4", "d3", "Lung", "g", "0"),
                label("s5", "d4", "Lung", "h")]
        with tempfile.TemporaryDirectory() as tmp:
            write_table(Path(tmp) / "labels.tsv", rows)
            genes = {r["gene_id"]: r for r in coverage(Path(tmp) / "labels.tsv", Path(tmp) / "cov")}
            g = genes["g"]
            self.assertEqual(g["n_unique_donors_pre_qc"], 3)
            self.assertEqual(g["n_unique_donors_post_qc"], 2)
            self.assertEqual(g["n_tissues_post_qc"], 2)
            self.assertEqual(g["n_tissues_ge2_donors_post_qc"], 1)
            self.assertEqual(g["n_within_group_dimensions"], 1)
            gt = {(r["gene_id"], r["tissue"]): r for r in read_table(Path(tmp) / "cov" / "gene_tissue_donor_counts.tsv")}
            self.assertEqual((gt["g", "Lung"]["n_donors_pre_qc"], gt["g", "Lung"]["n_donors_post_qc"]), ("2", "1"))

    def test_two_libraries_one_donor_tissue_rejected(self):
        rows = [label("s1", "d1", "Liver", "g"), label("s2", "d1", "Liver", "g")]
        with tempfile.TemporaryDirectory() as tmp:
            write_table(Path(tmp) / "labels.tsv", rows)
            with self.assertRaisesRegex(ValueError, "one library"):
                coverage(Path(tmp) / "labels.tsv", Path(tmp) / "cov")


class MismatchRuleTests(unittest.TestCase):
    def test_mismatch_drops_snv_not_gene_when_configured(self):
        import json
        from hapbench.labels import config_from, reconcile
        snv = lambda pos, alt: {"geneID": "g", "chrom": "chr1", "pos": str(pos), "ref": "A", "alt": alt,
                                "h_m": "1", "depth": "10", "h_A": "0.9"}
        wgs = {("chr1", p): ("A", "G", 1, 0) for p in (100, 200, 300)}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "c.json"
            path.write_text(json.dumps({"exclude_gene_on_allele_mismatch": False, "snv_columns": {
                "gene": "geneID", "chrom": "chrom", "pos": "pos", "ref": "ref", "alt": "alt",
                "confidence": "h_m", "depth": "depth", "h_A": "h_A"}}))
            cfg = config_from(path)
        rec = reconcile([snv(100, "G"), snv(200, "G"), snv(300, "C")], wgs, {"chr1": [100, 200, 300]}, cfg)
        self.assertEqual((rec["allele_mismatch"], rec["n_anchors"], rec["o_g"]), (1, 2, 1))
        with self.assertRaisesRegex(ValueError, "true or false"):
            with tempfile.TemporaryDirectory() as tmp:
                (Path(tmp) / "c.json").write_text('{"exclude_gene_on_allele_mismatch": 0}')
                config_from(Path(tmp) / "c.json")


class MergeBlockTests(unittest.TestCase):
    def test_blocks_summed_only_when_all_pass(self):
        base = {"n_total": "10", "phi_g": "1", "n_anchors": "2"}
        rows = [label("s", "d", "T", "g::1", n_H1="3", n_H2="1", n_phasable="4", qc_reasons="low_allelic_depth", **base),
                label("s", "d", "T", "g::2", n_H1="2", n_H2="0", n_phasable="2", qc_reasons="", **base),
                label("s", "d", "T", "h::1", n_H1="1", n_H2="1", n_phasable="2", qc_reasons="", **base),
                label("s", "d", "T", "h::2", n_H1="", n_H2="", n_phasable="2", qc_reasons="unresolved_orientation", **base)]
        with tempfile.TemporaryDirectory() as tmp:
            write_table(Path(tmp) / "labels.tsv", rows)
            out = {r["gene_id"]: r for r in merge_blocks(Path(tmp) / "labels.tsv", Path(tmp) / "m")}
            self.assertEqual((out["g"]["n_H1"], out["g"]["n_H2"]), (5.0, 1.0))
            self.assertEqual(out["h"]["n_H1"], "")
            self.assertAlmostEqual(out["h"]["kept_share"], 0.5)


if __name__ == "__main__":
    unittest.main()
