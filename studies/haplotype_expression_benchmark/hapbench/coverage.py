"""Independent-donor coverage of labels: gene x tissue, then gene across tissues.

Donors are counted as unique IDs (deduplicated across tissues, never summed).
"pre_qc" = a labels row exists (gene in the LA summary for that sample);
"post_qc" = eligible == 1.
"""
from collections import Counter, defaultdict

from .tables import new_output, provenance, read_table, write_table


def coverage(labels, output):
    by_group = defaultdict(lambda: {"pre": set(), "post": set()})
    samples = defaultdict(set)
    for row in read_table(labels, ("sample_id", "donor_id", "tissue", "gene_id", "eligible")):
        key = row["gene_id"], row["tissue"]
        if row["sample_id"] in samples[key]:
            raise ValueError(f"duplicate labels row for {row['sample_id']} {key}")
        samples[key].add(row["sample_id"])
        by_group[key]["pre"].add(row["donor_id"])
        if row["eligible"] == "1":
            by_group[key]["post"].add(row["donor_id"])
    for key, s in samples.items():
        if len(s) != len(by_group[key]["pre"]):
            raise ValueError(f"{key}: more than one library per donor x tissue")
    gt_rows = [{"gene_id": g, "tissue": t, "n_donors_pre_qc": len(v["pre"]), "n_donors_post_qc": len(v["post"])}
               for (g, t), v in sorted(by_group.items())]
    genes = defaultdict(list)
    for (g, t), v in by_group.items():
        genes[g].append((t, v))
    gene_rows = []
    for g, groups in sorted(genes.items()):
        post = [(t, v["post"]) for t, v in groups if v["post"]]
        gene_rows.append({
            "gene_id": g,
            "n_tissues_pre_qc": len(groups),
            "n_unique_donors_pre_qc": len(set().union(*(v["pre"] for _, v in groups))),
            "n_tissues_post_qc": len(post),
            "n_unique_donors_post_qc": len(set().union(*(d for _, d in post))) if post else 0,
            "n_tissues_ge2_donors_post_qc": sum(len(d) >= 2 for _, d in post),
            # ANALYSIS_PLAN diagnostic sum_t(n_gt - 1) over groups with >= 2 donors; not a sample size.
            "n_within_group_dimensions": sum(len(d) - 1 for _, d in post if len(d) >= 2),
        })
    dist = []
    for field in ("n_donors_pre_qc", "n_donors_post_qc"):
        for value, n in sorted(Counter(r[field] for r in gt_rows).items()):
            dist.append({"table": "gene_tissue", "field": field, "value": value, "n_rows": n})
    for field in ("n_unique_donors_post_qc", "n_tissues_post_qc", "n_tissues_ge2_donors_post_qc",
                  "n_within_group_dimensions"):
        for value, n in sorted(Counter(r[field] for r in gene_rows).items()):
            dist.append({"table": "gene", "field": field, "value": value, "n_rows": n})
    out = new_output(output)
    write_table(out / "gene_tissue_donor_counts.tsv", gt_rows,
                ("gene_id", "tissue", "n_donors_pre_qc", "n_donors_post_qc"))
    write_table(out / "gene_coverage.tsv", gene_rows,
                ("gene_id", "n_tissues_pre_qc", "n_unique_donors_pre_qc", "n_tissues_post_qc",
                 "n_unique_donors_post_qc", "n_tissues_ge2_donors_post_qc", "n_within_group_dimensions"))
    write_table(out / "coverage_distribution.tsv", dist, ("table", "field", "value", "n_rows"))
    provenance(out, [labels], {}, {"gene_tissue_groups": len(gt_rows), "genes": len(gene_rows)})
    return gene_rows
