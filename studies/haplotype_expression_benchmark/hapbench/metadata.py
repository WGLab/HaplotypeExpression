"""Reconstruct the GTEx v9 long-read tissue cohort from official public files."""
import csv
import gzip
from collections import defaultdict
from pathlib import Path

from .tables import new_output, provenance, read_table, write_table

COUNTS_URL = "https://storage.googleapis.com/adult-gtex/long-read-data/v9/long-read-RNA-seq/quantification_gencode.counts.txt.gz"
ATTRIBUTES_URL = "https://storage.googleapis.com/adult-gtex/annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt"


def specimen(sample):
    # Long- and short-read library aliquot IDs differ. Only use this join for
    # tissue annotation; it does NOT establish library identity or pairing.
    return sample.split("-SM-")[0].upper()


def build_metadata(counts_path, attributes_path, output):
    opener = gzip.open if str(counts_path).endswith(".gz") else open
    with opener(counts_path, "rt") as handle:
        header = next(csv.reader(handle, delimiter="\t"))
    if header[0] != "transcript" or len(header) < 2 or len(set(header)) != len(header):
        raise ValueError("unexpected GTEx transcript-count header")
    sample_ids = header[1:]
    annotation = defaultdict(list)
    for row in read_table(attributes_path, ("SAMPID", "SMTSD")):
        annotation[specimen(row["SAMPID"])].append(row)
    records, source_rows = [], {}
    for sample in sample_ids:
        is_k562 = sample.startswith("K562_")
        matches = [] if is_k562 else annotation[specimen(sample)]
        tissues = {r["SMTSD"] for r in matches}
        if not is_k562 and len(tissues) != 1:
            raise ValueError(f"{sample}: missing or ambiguous tissue annotation: {tissues}")
        tissue = "K562" if is_k562 else next(iter(tissues))
        cell_line = is_k562 or tissue.startswith("Cells - ")
        for row in matches:
            source_rows[row["SAMPID"]] = {"SAMPID": row["SAMPID"], "SMTSD": row["SMTSD"]}
        records.append({
            "sample_id": sample, "specimen_id": specimen(sample),
            "donor_id": "" if is_k562 else "-".join(sample.split("-")[:2]),
            "tissue": tissue, "sample_type": "cell_line" if cell_line else "tissue",
            "condition": "perturbed" if "_exp" in sample else "unperturbed",
            "include": int(not cell_line), "exclusion_reason": "cell_line" if cell_line else "",
            "annotation_match": "cell_line_name" if is_k562 else "specimen_prefix_before_SM",
            "summary_path": "", "snv_path": "", "wgs_path": "",
        })
    included = [r for r in records if r["include"]]
    stats = []
    for tissue in sorted({r["tissue"] for r in included}):
        subset = [r for r in included if r["tissue"] == tissue]
        nd = len({r["donor_id"] for r in subset})
        stats.append({"tissue": tissue, "n_libraries": len(subset), "n_donors": nd,
                      "n_specimens": len({r["specimen_id"] for r in subset}),
                      "donor_level_pilot_candidate": int(nd >= 3)})
    out = new_output(output)
    write_table(out / "all_libraries.tsv", records)
    write_table(out / "tissue_libraries.tsv", included)
    write_table(out / "tissue_counts.tsv", stats)
    write_table(out / "annotation_subset.tsv", sorted(source_rows.values(), key=lambda r: r["SAMPID"]))
    (out / "long_read_header.tsv").write_text("\t".join(header) + "\n")
    provenance(out, (counts_path, attributes_path),
               {"counts_url": COUNTS_URL, "attributes_url": ATTRIBUTES_URL,
                "rule": "exclude K562 and all Cells - annotations; no library replicate merging"},
               {"all_libraries": len(records), "tissue_libraries": len(included),
                "donors": len({r["donor_id"] for r in included}), "tissues": len(stats),
                "unique_specimens": len({r["specimen_id"] for r in included})})
    return records
