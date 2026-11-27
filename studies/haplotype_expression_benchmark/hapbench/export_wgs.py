"""Optional adapter for the existing donor-partitioned Pass A parquet cache."""
import csv
import gzip
import json
import re
from collections import Counter
from pathlib import Path

from .labels import exclusion
from .tables import new_output, provenance, read_table


def export_wgs(cache, manifest, output, drop_multiallelic=False):
    """Export per-donor scaffolds.

    The Pass A cache splits multiallelic sites into several biallelic records at one
    position (e.g. C>A 0|1 and C>T 1|0 = A|T, neither haplotype REF). Those records are
    not valid REF/ALT SNVs, and labels rejects duplicate positions. With
    ``drop_multiallelic`` every position carrying >1 record is removed and written to
    ``<donor>.multiallelic_dropped.tsv.gz``; counts go to run.json.
    """
    try:
        import pyarrow.dataset as ds
    except ImportError as exc:
        raise RuntimeError("export-wgs requires pyarrow in the server environment; other commands use only stdlib") from exc
    samples = list(read_table(manifest, ("sample_id", "tissue", "sample_type", "condition")))
    selected = [r for r in samples if not exclusion(r)]
    if any(not r.get("donor_id") for r in selected):
        raise ValueError("tissue sample missing donor_id")
    donors = sorted({r["donor_id"] for r in selected})
    if not donors:
        raise ValueError("no tissue donors in manifest")
    dataset = ds.dataset(cache, format="parquet", partitioning="hive")
    fields = ("donor_id", "chrom", "pos", "ref", "alt", "hap1", "hap2")
    if set(fields) - set(dataset.schema.names):
        raise ValueError("WGS parquet schema does not match legacy Pass A")
    out = new_output(output)
    counts, source_stats = {}, {}
    for donor in donors:
        if not re.fullmatch(r"[A-Za-z0-9_-]+", donor):
            raise ValueError(f"unsafe donor ID {donor!r}")
        filt = ds.field("donor_id") == donor
        for fragment in dataset.get_fragments(filter=filt):
            path = Path(fragment.path)
            stat = path.stat()
            source_stats[str(path.resolve())] = {"size": stat.st_size, "mtime_ns": stat.st_mtime_ns}
        count = 0
        batches = (b.to_pylist() for b in dataset.scanner(columns=list(fields), filter=filt).to_batches())
        dropped = []
        if drop_multiallelic:
            rows = [r for b in batches for r in b]
            per_pos = Counter((r["chrom"], r["pos"]) for r in rows)
            dropped = [r for r in rows if per_pos[r["chrom"], r["pos"]] > 1]
            batches = iter([[r for r in rows if per_pos[r["chrom"], r["pos"]] == 1]])
        with gzip.open(out / f"{donor}.tsv.gz", "wt", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            for rows in batches:
                writer.writerows(rows)
                count += len(rows)
        if drop_multiallelic:
            with gzip.open(out / f"{donor}.multiallelic_dropped.tsv.gz", "wt", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
                writer.writeheader()
                writer.writerows(dropped)
        if not count:
            raise ValueError(f"no WGS cache rows for {donor}")
        counts[donor] = {"rows": count, "multiallelic_rows_dropped": len(dropped),
                         "multiallelic_positions_dropped": len({(r["chrom"], r["pos"]) for r in dropped})}
    (out / "source_fragments.json").write_text(json.dumps(source_stats, indent=2) + "\n")
    provenance(out, [manifest, out / "source_fragments.json"],
               {"cache": str(Path(cache).resolve()), "coordinate_base": 0, "drop_multiallelic": drop_multiallelic,
                "source_fingerprint": "fragment path/size/mtime only; labels stage hashes exported WGS files"}, counts)
    return counts
