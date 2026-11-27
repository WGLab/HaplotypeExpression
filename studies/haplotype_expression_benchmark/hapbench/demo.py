"""Deterministic synthetic end-to-end fixture; never a biological result."""
import math
import random
from pathlib import Path

from .tables import new_output, write_table


def make_demo(output):
    out = new_output(output)
    rng = random.Random(21)
    manifest, predictions, totals = [], [], []
    for i in range(8):
        donor, sample = f"DEMO-D{i}", f"DEMO-S{i}"
        summary, snvs, wgs = [], [], []
        for j in range(6):
            gene = f"DEMO-G{j}"
            sign = -1 if (i + j) % 2 else 1
            alpha = 0.1 + rng.random() * 0.3
            phas = 80 + rng.randrange(120)
            summary.append({"geneID": gene, "n_reads": phas + 100, "n_reads_phasable": phas,
                            "alpha_hat": alpha, "major_hap": "A"})
            for offset in (100, 200):
                pos = j * 10000 + offset
                snvs.append({"geneID": gene, "geneChr": "chr1", "snv_pos": pos,
                             "snv_ref": "A", "snv_alt": "G", "hat_Z_prob_revised": 0.95,
                             "snv_depth_bulk": phas, "h_A": 0.9})
                wgs.append({"donor_id": donor, "chrom": "chr1", "pos": pos,
                            "ref": "A", "alt": "G", "hap1": int(sign == 1), "hap2": int(sign == -1)})
            h1, h2 = (1 - alpha) * phas, alpha * phas
            if sign == -1:
                h1, h2 = h2, h1
            for model, noise in (("DEMO-good", 0.03), ("DEMO-noisy", 0.4)):
                predictions.append({"sample_id": sample, "gene_id": gene, "model": model,
                                    "track_id": "SYNTHETIC", "modality": "RNA_SEQ",
                                    "prediction_H1": (h1 + 0.5) * math.exp(rng.gauss(0, noise)),
                                    "prediction_H2": (h2 + 0.5) * math.exp(rng.gauss(0, noise))})
            totals.append({"sample_id": sample, "gene_id": gene,
                           "total_expression": math.log1p((phas + 1) / 2) + rng.gauss(0, 0.3),
                           "normalization": "SYNTHETIC_log_expression"})
        # TSV writer uses tabs regardless of file name; choose .tsv consistently.
        write_table(out / f"{sample}.summary.tsv", summary)
        write_table(out / f"{sample}.snv.tsv", snvs)
        write_table(out / f"{donor}.wgs.tsv", wgs)
        manifest.append({"sample_id": sample, "donor_id": donor, "tissue": "DEMO-tissue",
                         "sample_type": "tissue", "condition": "unperturbed",
                         "summary_path": f"{sample}.summary.tsv", "snv_path": f"{sample}.snv.tsv",
                         "wgs_path": f"{donor}.wgs.tsv"})
    write_table(out / "manifest.tsv", manifest)
    write_table(out / "predictions.tsv", predictions)
    write_table(out / "totals.tsv", totals)
    return manifest


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    make_demo(parser.parse_args().out)
