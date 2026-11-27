"""Explicit adapter for LongAllele-light (gtboth arm) output directories.

Verified against sc_ase commit ffae74b4 output (Liver/GTEX-UTHO, 2026-10-11):

- ``summary_statistics_<prefix>/summary_statistics.csv``: one row per gene.
  ``alpha_hat`` is the MINOR share in [0, 0.5]; ``major_hap`` is chosen over ALL reads,
  whose non-phasable members carry a placeholder ``hat_I`` (1.0 or alpha), so the
  default ``minor_alpha`` mode is NOT used here.
- ``count_matrix_hap_<prefix>/all_genes/isoform_agg.csv``: per-gene sums of ``hat_I``
  (cluster A) and ``1 - hat_I`` (cluster B) over PHASABLE reads only. A + B equals
  ``n_reads_phasable``; this is the cluster-frame count used below.
- ``snv_hap_<prefix>/snv_hap_map.csv``: one row per gene x marker; ``pos`` 0-based
  (checked against the GRCh38 2020-A FASTA), ``h_A`` = P(cluster A carries ALT),
  ``h_m`` = posterior marker probability, ``phase_block`` = LA phase block.
- ``snv_hap_<prefix>/read_hap_map.csv``: per-read ``hat_I`` rounded to 3 decimals,
  ``reads_phasable`` and ``read_block``.

LA's cross-block orientation is arbitrary (one EM frame, blocks split at zero-bridge
gaps). ``split_blocks=True`` therefore emits one unit per gene x phase block, named
``<gene>::<block>``, so each block is oriented to WGS separately.
"""
import json
from collections import defaultdict
from pathlib import Path

from .tables import new_output, number, provenance, read_table, write_table

SEP = "::"


def _paths(sample_dir, prefix):
    d = Path(sample_dir)
    paths = {
        "summary": d / f"summary_statistics_{prefix}" / "summary_statistics.csv",
        "agg": d / f"count_matrix_hap_{prefix}" / "all_genes" / "isoform_agg.csv",
        "snv": d / f"snv_hap_{prefix}" / "snv_hap_map.csv",
        "reads": d / f"snv_hap_{prefix}" / "read_hap_map.csv",
        "params": d / f"PARAMS_{prefix}.txt",
    }
    for name, path in paths.items():
        if not path.is_file():
            raise FileNotFoundError(f"{name}: {path}")
    return paths


def _params(path):
    out = {}
    for line in Path(path).read_text().splitlines():
        for token in line.split(" "):
            if "=" in token and not token.startswith("'"):
                key, value = token.split("=", 1)
                out.setdefault(key, value)
    return out


def adapt(sample_dir, sample_id, donor_id, output, prefix="gtboth", split_blocks=False):
    paths = _paths(sample_dir, prefix)
    params = _params(paths["params"])
    if params.get("sample") != sample_id or params.get("donor") != donor_id:
        raise ValueError(f"{paths['params']}: sample/donor {params.get('sample')}/{params.get('donor')} "
                         f"!= manifest {sample_id}/{donor_id}")
    summary = {}
    for row in read_table(paths["summary"], ("geneID", "n_reads", "n_reads_phasable", "alpha_hat",
                                              "major_hap", "n_phase_blocks")):
        gene = row["geneID"]
        if gene in summary:
            raise ValueError(f"{paths['summary']}: duplicate gene {gene}")
        summary[gene] = row
    agg = {}
    for row in read_table(paths["agg"], ("geneID", "hapA", "hapB")):
        gene = row["geneID"]
        if gene in agg:
            raise ValueError(f"{paths['agg']}: duplicate gene {gene} (multi-isoform rows not expected in light mode)")
        agg[gene] = number(row["hapA"], "hapA", 0), number(row["hapB"], "hapB", 0)
    if set(summary) != set(agg):
        raise ValueError(f"summary/isoform_agg gene sets differ: {len(set(summary) ^ set(agg))} genes")

    units = []
    for gene, row in summary.items():
        a, b = agg[gene]
        total = number(row["n_reads"], "n_reads", 0)
        phas = number(row["n_reads_phasable"], "n_reads_phasable", 0, total)
        if abs(a + b - phas) > 1e-6 * max(1.0, phas):
            raise ValueError(f"{gene}: hapA+hapB={a + b} != n_reads_phasable={phas}")
        if phas > 0:
            alpha = number(row["alpha_hat"], "alpha_hat", 0, 0.5)
            if abs(min(a, b) / phas - alpha) > 1e-6:
                raise ValueError(f"{gene}: alpha_hat {alpha} is not the minor phasable share {min(a, b) / phas}")
        units.append({"gene_id": gene, "n_total": total, "n_clusA": a, "n_clusB": b,
                      "n_phase_blocks": row["n_phase_blocks"]})

    # Per-read hat_I (3-decimal rounding) must reproduce isoform_agg: same run, same frame.
    block_counts = defaultdict(lambda: [0.0, 0.0, 0])
    gene_sums = defaultdict(lambda: [0.0, 0])
    for row in read_table(paths["reads"], ("geneID", "reads_phasable", "hat_I", "read_block")):
        if row["reads_phasable"] != "1":
            continue
        hat = number(row["hat_I"], "hat_I", 0, 1)
        gene_sums[row["geneID"]][0] += hat
        gene_sums[row["geneID"]][1] += 1
        c = block_counts[row["geneID"], row["read_block"]]
        c[0] += hat
        c[1] += 1 - hat
        c[2] += 1
    for gene, (a, b) in agg.items():
        s, n = gene_sums.get(gene, (0.0, 0))
        if abs(s - a) > 0.0005 * n + 1e-6:
            raise ValueError(f"{gene}: read_hap_map sum(hat_I)={s} != isoform_agg hapA={a}")

    out = new_output(output)
    snv_fields = ("geneID", "chrom", "pos", "ref", "alt", "depth", "h_m", "h_A", "phase_block")
    snvs = [{k: r[k] for k in snv_fields} for r in read_table(paths["snv"], snv_fields)]
    unknown = {r["geneID"] for r in snvs} - set(summary)
    if unknown:
        raise ValueError(f"{paths['snv']}: {len(unknown)} SNV genes absent from summary")
    write_table(out / "summary.tsv", units)
    write_table(out / "snv.tsv", snvs, snv_fields)
    record = {"sample_id": sample_id, "donor_id": donor_id, "prefix": prefix, "genes": len(units),
              "snv_rows": len(snvs), "la_params": params}
    if split_blocks:
        block_units = []
        for (gene, block), (a, b, n) in sorted(block_counts.items()):
            if block == "0":
                continue  # Phasable reads touching no blocked marker carry no orientable frame.
            block_units.append({"gene_id": f"{gene}{SEP}{block}", "n_total": number(summary[gene]["n_reads"], "n", 0),
                                "n_clusA": a, "n_clusB": b, "n_phase_blocks": summary[gene]["n_phase_blocks"]})
        block_snvs = [dict(r, geneID=f"{r['geneID']}{SEP}{r['phase_block']}") for r in snvs if r["phase_block"] != "0"]
        write_table(out / "summary_blocks.tsv", block_units)
        write_table(out / "snv_blocks.tsv", block_snvs, snv_fields)
        record.update(block_units=len(block_units),
                      block0_phasable_reads=sum(c[2] for (g, blk), c in block_counts.items() if blk == "0"))
    (out / "adapter.json").write_text(json.dumps(record, indent=2) + "\n")
    provenance(out, [p for k, p in paths.items()], {"adapter": "la_light", "prefix": prefix,
                                                    "split_blocks": split_blocks}, record)
    return units


def merge_blocks(block_labels, output, min_block_share=1.0):
    """Sum per-block WGS-oriented H1/H2 back to genes.

    A gene is kept only if the blocks that pass QC (resolved, phi, anchors; NOT the
    per-block depth gate) carry at least ``min_block_share`` of its blocked phasable reads.
    """
    genes = defaultdict(list)
    for row in read_table(block_labels, ("sample_id", "donor_id", "tissue", "gene_id", "n_phasable", "n_total")):
        if {"n_H1", "n_H2", "qc_reasons"} - set(row):  # may be blank, so not 'required'
            raise ValueError(f"{block_labels}: missing n_H1/n_H2/qc_reasons")
        if SEP not in row["gene_id"]:
            raise ValueError(f"{block_labels}: {row['gene_id']} is not a gene{SEP}block unit")
        gene, block = row["gene_id"].rsplit(SEP, 1)
        genes[row["sample_id"], row["donor_id"], row["tissue"], gene].append(row)
    rows = []
    for (sample, donor, tissue, gene), blocks in sorted(genes.items()):
        ok = [b for b in blocks if not set(b["qc_reasons"].split(";")) - {"", "low_allelic_depth"}]
        phas = sum(float(b["n_phasable"]) for b in blocks)
        kept = sum(float(b["n_phasable"]) for b in ok)
        share = kept / phas if phas else 0.0
        h1 = sum(float(b["n_H1"]) for b in ok)
        h2 = sum(float(b["n_H2"]) for b in ok)
        rows.append({"sample_id": sample, "donor_id": donor, "tissue": tissue, "gene_id": gene,
                     "n_blocks": len(blocks), "n_blocks_ok": len(ok), "blocked_phasable": phas,
                     "kept_phasable": kept, "kept_share": share,
                     "n_H1": h1 if share >= min_block_share else "",
                     "n_H2": h2 if share >= min_block_share else "",
                     "n_total": blocks[0]["n_total"]})
    out = new_output(output)
    write_table(out / "gene_from_blocks.tsv", rows)
    provenance(out, [block_labels], {"min_block_share": min_block_share}, {"genes": len(rows)})
    return rows
