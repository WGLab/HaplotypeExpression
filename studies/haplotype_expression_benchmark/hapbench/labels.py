"""LA -> WGS alignment using the legacy weighted-vote formula with explicit QC.

Source: src/confide_loader/reconcile.py at a9579607104c0bb385a70db12a6b59d7386e5999.
Nearest neighbours here use the supplied chromosome-wide phased-het scaffold,
not the legacy model-specific window. REF/ALT joins are exact; no strand guessing.
"""
import bisect
import json
import math
from collections import Counter, defaultdict
from pathlib import Path

from .tables import integer, new_output, number, provenance, read_table, unique, write_table


DEFAULTS = {
    "decay_bp": 24000.0, "min_phi": 0.9, "min_anchors": 2,
    "min_phasable_reads": 20.0, "min_phasable_fraction": 0.0,
    "min_anchor_depth": 1.0, "min_anchor_confidence": 0.0,
    "allelic_pseudocount": 0.5, "la_coordinate_base": 0,
    "genome_build": "GRCh38", "count_mode": "minor_alpha",
    # True: one REF/ALT-mismatched SNV excludes the gene. False: only that SNV is dropped
    # (it never anchors either way); the count stays in labels.tsv.
    "exclude_gene_on_allele_mismatch": True,
    "summary_columns": {"gene": "geneID", "total": "n_reads", "phasable": "n_reads_phasable",
                        "alpha": "alpha_hat", "major": "major_hap"},
    "snv_columns": {"gene": "geneID", "chrom": "geneChr", "pos": "snv_pos",
                    "ref": "snv_ref", "alt": "snv_alt", "confidence": "hat_Z_prob_revised",
                    "depth": "snv_depth_bulk", "h_A": "h_A"},
}
MANIFEST = ("sample_id", "donor_id", "tissue", "sample_type", "condition", "summary_path", "snv_path", "wgs_path")


def config_from(path=None):
    cfg = json.loads(json.dumps(DEFAULTS))
    if path:
        supplied = json.loads(Path(path).read_text())
        if set(supplied) - set(cfg):
            raise ValueError(f"unknown config fields: {sorted(set(supplied) - set(cfg))}")
        cfg.update(supplied)
    for key in ("decay_bp", "allelic_pseudocount"):
        if number(cfg[key], key, 0) == 0:
            raise ValueError(f"{key} must be positive")
    for key in ("min_phi", "min_phasable_fraction", "min_anchor_confidence"):
        number(cfg[key], key, 0, 1)
    for key in ("min_phasable_reads", "min_anchor_depth"):
        number(cfg[key], key, 0)
    integer(cfg["min_anchors"], "min_anchors", 1)
    if not isinstance(cfg["exclude_gene_on_allele_mismatch"], bool):
        raise ValueError("exclude_gene_on_allele_mismatch must be true or false")
    if cfg["la_coordinate_base"] not in (0, 1):
        raise ValueError("la_coordinate_base must be 0 or 1")
    if cfg["count_mode"] not in ("minor_alpha", "cluster_counts"):
        raise ValueError("count_mode must be minor_alpha or cluster_counts")
    return cfg


def exclusion(row):
    if row["sample_type"] not in ("tissue", "cell_line"):
        raise ValueError(f"unknown sample_type: {row['sample_type']}")
    if row["sample_type"] == "cell_line":
        return "cell_line"
    if row["condition"] != "unperturbed":
        return "perturbation_or_unknown_condition"
    if any(s in row["tissue"].lower() for s in ("cells", "cultured", "fibroblast", "k562", "lymphoblast")):
        raise ValueError("cell-line tissue name marked sample_type=tissue")
    return ""


def load_wgs(path, donor):
    """One donor TSV(.gz): donor_id,chrom,pos,ref,alt,hap1,hap2; pos is 0-based.

    Requires all phased biallelic het SNVs for nearest-neighbour weighting.
    Homozygous records are accepted but do not provide phase anchors.
    """
    records, positions = {}, defaultdict(list)
    for row in read_table(path, ("donor_id", "chrom", "pos", "ref", "alt", "hap1", "hap2")):
        if row["donor_id"] != donor:
            raise ValueError(f"{path}: WGS donor mismatch {row['donor_id']} != {donor}")
        pos = integer(row["pos"], "WGS pos")
        key = row["chrom"], pos
        if key in records:
            raise ValueError(f"{path}: duplicate WGS position {key}")
        ref, alt = row["ref"].upper(), row["alt"].upper()
        if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt:
            raise ValueError(f"{path}: expected biallelic SNV at {key}")
        h1, h2 = integer(row["hap1"], "hap1"), integer(row["hap2"], "hap2")
        if h1 not in (0, 1) or h2 not in (0, 1):
            raise ValueError(f"{path}: invalid phased genotype at {key}")
        records[key] = (ref, alt, h1, h2)
        if h1 != h2:
            positions[row["chrom"]].append(pos)
    if not records:
        raise ValueError(f"{path}: empty WGS file")
    return records, {c: sorted(p) for c, p in positions.items()}


def nearest_other(pos, positions):
    i = bisect.bisect_left(positions, pos)
    if i == len(positions) or positions[i] != pos:
        raise ValueError("anchor absent from WGS phased-het scaffold")
    left = pos - positions[i - 1] if i else math.inf
    right = positions[i + 1] - pos if i + 1 < len(positions) else math.inf
    return min(left, right)


def reconcile(rows, wgs, positions, cfg):
    col = cfg["snv_columns"]
    anchors, seen, counts = [], {}, Counter()
    chroms = set()
    for row in rows:
        chrom = row[col["chrom"]]
        chroms.add(chrom)
        pos = integer(row[col["pos"]], "LA pos", cfg["la_coordinate_base"]) - cfg["la_coordinate_base"]
        ref, alt = row[col["ref"]].upper(), row[col["alt"]].upper()
        z = number(row[col["confidence"]], "confidence", 0, 1)
        depth = number(row[col["depth"]], "depth", 0)
        ha = number(row[col["h_A"]], "h_A", 0, 1)
        key = chrom, pos
        signature = ref, alt, z, depth, ha
        if key in seen:
            if seen[key] != signature:
                raise ValueError(f"conflicting LA rows at {key}")
            counts["duplicate_snv_rows"] += 1
            continue
        seen[key] = signature
        record = wgs.get(key)
        if record is None:
            counts["missing_wgs"] += 1
            continue
        wr, wa, h1, h2 = record
        if (ref, alt) != (wr, wa):
            counts["allele_mismatch"] += 1
            continue
        if h1 == h2:
            counts["nonhet_wgs"] += 1
            continue
        if ha == 0.5 or depth < cfg["min_anchor_depth"] or z < cfg["min_anchor_confidence"] or depth == 0 or z == 0:
            counts["uninformative_snv"] += 1
            continue
        distance = nearest_other(pos, positions[chrom])
        q = math.exp(-distance / cfg["decay_bp"])
        if q == 0:
            counts["zero_distance_weight"] += 1
            continue
        anchors.append((z, depth, q, (1 if ha > 0.5 else -1) * (1 if h1 == 1 else -1)))
    if len(chroms) > 1:
        raise ValueError("one gene has SNVs on multiple chromosomes")
    max_depth = max((a[1] for a in anchors), default=0)
    weights = [z * depth / max_depth * q for z, depth, q, _ in anchors]
    total = math.fsum(weights)
    signed = math.fsum(w * a[3] for w, a in zip(weights, anchors))
    resolved = total > 0 and abs(signed) > 1e-12 * total
    result = {
        "gene_chr": next(iter(chroms), ""), "Phi_g": signed, "sum_s": total,
        "phi_g": abs(signed) / total if total else 0.0,
        "o_g": (1 if signed > 0 else -1) if resolved else "",
        "orientation_resolved": int(resolved), "n_anchors": len(anchors),
        "anchor_depth_sum": sum(a[1] for a in anchors),
        "effective_anchors": 1 / math.fsum((w / total) ** 2 for w in weights) if total else 0.0,
    }
    for key in ("duplicate_snv_rows", "missing_wgs", "allele_mismatch", "nonhet_wgs", "uninformative_snv", "zero_distance_weight"):
        result[key] = counts[key]
    return result


def cluster_counts(row, cfg):
    col = cfg["summary_columns"]
    total = number(row[col["total"]], "n_total", 0)
    if cfg["count_mode"] == "minor_alpha":
        phas = number(row[col["phasable"]], "n_phasable", 0, total)
        if phas == 0:
            return 0.0, 0.0, total
        alpha = number(row[col["alpha"]], "minor alpha", 0, 0.5)
        major = row[col["major"]]
        if major not in ("A", "B"):
            raise ValueError(f"major_hap must be A or B, got {major!r}")
        a, b = (1 - alpha) * phas, alpha * phas
        return (a, b, total) if major == "A" else (b, a, total)
    a = number(row[col["cluster_a"]], "cluster A count", 0)
    b = number(row[col["cluster_b"]], "cluster B count", 0)
    if a + b > total + 1e-6:
        raise ValueError("cluster counts exceed total reads")
    return a, b, total


def prepare(manifest_path, output, config_path=None):
    cfg = config_from(config_path)
    manifest = list(read_table(manifest_path, ("sample_id", "tissue", "sample_type", "condition")))
    if not manifest:
        raise ValueError("empty manifest")
    unique(manifest, ("sample_id",), "manifest")
    selected, excluded = [], []
    for row in manifest:
        reason = exclusion(row)
        if reason:
            excluded.append({"sample_id": row["sample_id"], "reason": reason})
        else:
            for key in ("donor_id", *MANIFEST[5:]):
                if not row.get(key):
                    raise ValueError(f"{row['sample_id']}: missing {key}")
            selected.append(row)
    unique(selected, ("donor_id", "tissue"), "manifest (select one library per donor/tissue before labels)")
    if not selected:
        raise ValueError("no unperturbed tissue samples")
    base = Path(manifest_path).resolve().parent
    inputs = [manifest_path] + ([config_path] if config_path else [])
    output = new_output(output)
    labels, qc = [], []
    cached_key, cached_wgs = None, None
    for sample in sorted(selected, key=lambda r: (r["donor_id"], r["sample_id"])):
        paths = {k: (base / sample[k]).resolve() for k in MANIFEST[5:]}
        inputs.extend(paths.values())
        key = sample["donor_id"], paths["wgs_path"]
        if key != cached_key:
            cached_wgs = None  # Release the previous donor before loading a large scaffold.
            cached_wgs = load_wgs(paths["wgs_path"], sample["donor_id"])
            cached_key = key
        snvs = defaultdict(list)
        for row in read_table(paths["snv_path"], cfg["snv_columns"].values()):
            snvs[row[cfg["snv_columns"]["gene"]]].append(row)
        col = cfg["summary_columns"]
        # Zero-phasable genes may legitimately have blank alpha/major fields.
        required = [col["gene"], col["total"]]
        required += [col["phasable"]] if cfg["count_mode"] == "minor_alpha" else [col["cluster_a"], col["cluster_b"]]
        summary = unique(read_table(paths["summary_path"], required), (col["gene"],), str(paths["summary_path"]))
        if not summary:
            raise ValueError(f"{paths['summary_path']}: empty summary")
        tally = Counter()
        for (gene,), row in summary.items():
            a, b, total = cluster_counts(row, cfg)
            rec = reconcile(snvs.get(gene, []), *cached_wgs, cfg)
            frac = (a + b) / total if total else 0.0
            reasons = []
            if not rec["orientation_resolved"]:
                reasons.append("unresolved_orientation")
            if rec["n_anchors"] < cfg["min_anchors"]:
                reasons.append("few_anchors")
            if rec["phi_g"] < cfg["min_phi"]:
                reasons.append("phase_conflict")
            if a + b == 0 or a + b < cfg["min_phasable_reads"]:
                reasons.append("low_allelic_depth")
            if frac < cfg["min_phasable_fraction"]:
                reasons.append("low_phasable_fraction")
            # Mismatched alleles indicate an input-contract problem; do not salvage by voting.
            if rec["allele_mismatch"] and cfg["exclude_gene_on_allele_mismatch"]:
                reasons.append("allele_mismatch")
            h1, h2, lar = "", "", ""
            if rec["orientation_resolved"]:
                h1, h2 = (a, b) if rec["o_g"] == 1 else (b, a)
                pc = cfg["allelic_pseudocount"]
                lar = math.log((h1 + pc) / (h2 + pc))
            labels.append({
                "sample_id": sample["sample_id"], "donor_id": sample["donor_id"], "tissue": sample["tissue"],
                "gene_id": gene, "n_cluster_A": a, "n_cluster_B": b, "n_H1": h1, "n_H2": h2,
                "n_total": total, "n_phasable": a + b, "phasable_frac": frac, "observed_log_ratio": lar,
                **rec, "eligible": int(not reasons), "qc_reasons": ";".join(reasons),
            })
            tally.update(reasons)
            tally["genes"] += 1
            tally["eligible_genes"] += not reasons
        qc.append({"sample_id": sample["sample_id"], "donor_id": sample["donor_id"], "tissue": sample["tissue"],
                   "genes": tally["genes"], "eligible_genes": tally["eligible_genes"],
                   "snv_genes_without_summary": len(set(snvs) - {k[0] for k in summary}),
                   "reasons_json": json.dumps(dict(tally), sort_keys=True)})
    write_table(output / "labels.tsv", labels)
    write_table(output / "sample_qc.tsv", qc)
    write_table(output / "excluded_samples.tsv", excluded, ("sample_id", "reason"))
    provenance(output, inputs, cfg, {"samples": len(selected), "excluded_samples": len(excluded),
                                   "genes": len(labels), "eligible_rows": sum(r["eligible"] for r in labels)})
    return labels
