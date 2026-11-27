"""Pass A reader -- per-donor WGS genotype cache (loader implementation plan Section 3).

WHY THIS EXISTS
    L3 needs each donor's genotypes inside each gene window. The source is the 944-donor joint
    phased VCF (4.2 GB, tabix-indexed); querying it per-(donor, gene) per-batch decompresses +
    parses a 944-wide GT block just to keep one donor -- I/O + parse bound over an epoch. Pass A is
    a one-time linear demux of that VCF into a compact donor-partitioned parquet (baizhantang owns
    the extraction script; this module is the READER the loader uses per batch).

PASS A SCHEMA (locked with baizhantang 2026-06-13 VI/VII, ``baizhantang-xiaoxiong`` channel)
    A single logical hive dataset partitioned by ``donor_id``; within a partition rows are sorted by
    (chrom, pos) for predicate pushdown. Columns:

        donor_id  string   hive partition key (one dir per donor)
        chrom     string   e.g. "chr12"
        pos       int32    *** 0-based *** genomic position
        ref       string   single base (SNV only; indels are P2)
        alt       string   single base
        hap1      int8     0=ref / 1=alt  -- phased GT left  allele
        hap2      int8     0=ref / 1=alt  -- phased GT right allele

    Records collected by the extractor: phased het (0|1, 1|0) and hom-ALT (1|1) ONLY. hom-ref (0|0)
    and missing (./.) are dropped at extraction (treated as reference backbone), so this reader never
    sees them -- callers do not re-filter for them.

COORDINATE BASE -- 0-based, half-open (the trap baizhantang caught 2026-06-13)
    ``pos`` is 0-based, matching ALL upstream (LongAllele README "all output coords 0-based";
    gene_snv.snv_pos / snv_hap_map; baizhantang's genotype TSV ``pos0 = rec.pos - 1``) and
    ``contract.Variant.pos``. ``query_window(start, end)`` takes a 0-based half-open ``[start, end)``
    window -- exactly the interval ``window.window_bounds`` returns. A het exactly at ``start`` is
    IN; a het exactly at ``end`` is OUT. Mixing a 1-based bound in here would off-by-one every L2
    join and every q_W d_nn distance (memory: feedback_pipeline_coordinates).

DERIVED (computed here, not stored -- keeps the cache narrow):
    is_het   = hap1 != hap2
    is_hom_alt = hap1 == 1 and hap2 == 1
    x_W      = WGS-frame ALT-carrier sign for a het: (1,0) -> +1 (WGS hap 1 carries ALT),
               (0,1) -> -1 (WGS hap 2 carries ALT). hom records have no orientation -> None.
               This is the ``x_W(e)`` of the Pass B reconciliation (plan Section 4) and the
               ``hap_alt`` of ``contract.Variant`` once a het is promoted into V_g.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

try:
    import pyarrow.dataset as ds
except ImportError as exc:  # pragma: no cover - env guard
    raise ImportError(
        "wgs_cache requires pyarrow (in the `conformal` env). Pass A reading is not available in "
        "the stdlib-only contract/test path."
    ) from exc


#: Column order of the Pass A parquet (donor_id is the hive partition key, materialized on read).
PASS_A_COLUMNS: tuple[str, ...] = ("donor_id", "chrom", "pos", "ref", "alt", "hap1", "hap2")

#: Data columns to pull from a window query (donor_id/chrom are already pinned by the filter).
_DATA_COLUMNS: list[str] = ["chrom", "pos", "ref", "alt", "hap1", "hap2"]


@dataclass(frozen=True)
class WgsRecord:
    """One Pass A genotype record (phased het OR hom-ALT) for a single donor.

    A lower-level object than ``contract.Variant``: it carries only the raw WGS genotype, before any
    gene annotation / fine-mapping PIP / phasing-source label. ``reconcile.py`` and ``l2.py`` promote
    a subset of these into ``Variant`` rows.
    """

    chrom: str
    pos: int          # 0-based
    ref: str
    alt: str
    hap1: int         # 0=ref / 1=alt
    hap2: int         # 0=ref / 1=alt

    @property
    def is_het(self) -> bool:
        return self.hap1 != self.hap2

    @property
    def is_hom_alt(self) -> bool:
        return self.hap1 == 1 and self.hap2 == 1

    @property
    def x_W(self) -> Optional[int]:
        """WGS-frame ALT-carrier sign, or ``None`` for a hom record (no orientation).

        (hap1, hap2) == (1, 0) -> +1 (WGS hap 1 carries the ALT)
        (hap1, hap2) == (0, 1) -> -1 (WGS hap 2 carries the ALT)
        """
        if not self.is_het:
            return None
        return +1 if self.hap1 == 1 else -1


class WgsCache:
    """Reader over the donor-partitioned Pass A parquet dataset.

    Open once; query per (donor, window). Window queries use Arrow predicate pushdown -- the
    donor_id partition is pruned to one directory and the (chrom, pos) range is pushed into the
    parquet row-group statistics, so a window read touches only the relevant row groups of one
    donor's file rather than the 944-wide joint VCF.

    For the training hot path where one donor's many genes are queried in sequence, call
    :meth:`load_donor` once to pull that donor's whole table into memory and slice windows from it
    (a donor is ~3.3M narrow rows, tens of MB) -- avoids re-opening the parquet per gene.
    """

    def __init__(self, root: str) -> None:
        """Open the hive dataset rooted at ``root`` (e.g. /path/to/wgs_cache/)."""
        self.root = root
        self._dataset = ds.dataset(root, format="parquet", partitioning="hive")

    def donors(self) -> list[str]:
        """Sorted list of donor_id partition values present in the dataset."""
        table = self._dataset.to_table(columns=["donor_id"])
        return sorted(set(table.column("donor_id").to_pylist()))

    def query_window(self, donor_id: str, chrom: str, start: int, end: int) -> list[WgsRecord]:
        """Pass A records for ``donor_id`` in the 0-based half-open window ``[start, end)`` on
        ``chrom``, sorted by ``pos`` ascending.

        ``start`` / ``end`` MUST be the same 0-based bounds that ``window.window_bounds`` returns and
        that the FASTA fetch uses -- otherwise the genotype patch desyncs from the sequence. ``chrom``
        must match the stored convention (GTEx WGS is "chr"-prefixed, e.g. "chr12").
        """
        if start > end:
            raise ValueError(f"start ({start}) must be <= end ({end})")
        filt = (
            (ds.field("donor_id") == donor_id)
            & (ds.field("chrom") == chrom)
            & (ds.field("pos") >= start)
            & (ds.field("pos") < end)
        )
        table = self._dataset.to_table(filter=filt, columns=_DATA_COLUMNS)
        return self._rows_to_records(table)

    def het_positions(self, donor_id: str, chrom: str, start: int, end: int) -> list[int]:
        """Sorted 0-based positions of WGS-phased het SNVs in the window.

        The building block for the Pass B reliability kernel: ``d_nn(e)`` = distance from a
        transcribed het ``e`` to the nearest position in this list, then ``q_W(e) = exp(-d_nn / L)``
        (plan Section 4). hom-ALT records are excluded (only hets define the phasing scaffold).
        """
        return [r.pos for r in self.query_window(donor_id, chrom, start, end) if r.is_het]

    def load_donor(self, donor_id: str) -> "DonorGenotypes":
        """Pull a donor's whole table into memory for fast in-process window slicing (hot path)."""
        filt = ds.field("donor_id") == donor_id
        table = self._dataset.to_table(filter=filt, columns=_DATA_COLUMNS)
        return DonorGenotypes(donor_id, self._rows_to_records(table))

    @staticmethod
    def _rows_to_records(table) -> list[WgsRecord]:
        """Arrow table -> list[WgsRecord], sorted by (chrom, pos). Pure-python row build keeps the
        return type stdlib-friendly for the downstream reconcile/l2/l3 code."""
        cols = {name: table.column(name).to_pylist() for name in _DATA_COLUMNS}
        records = [
            WgsRecord(
                chrom=cols["chrom"][i],
                pos=cols["pos"][i],
                ref=cols["ref"][i],
                alt=cols["alt"][i],
                hap1=cols["hap1"][i],
                hap2=cols["hap2"][i],
            )
            for i in range(table.num_rows)
        ]
        records.sort(key=lambda r: (r.chrom, r.pos))
        return records


@dataclass
class DonorGenotypes:
    """One donor's full Pass A table held in memory, sorted by (chrom, pos). Slice windows from it
    without re-touching disk -- the hot-path companion to :meth:`WgsCache.load_donor`."""

    donor_id: str
    records: list[WgsRecord]

    def window(self, chrom: str, start: int, end: int) -> list[WgsRecord]:
        """In-memory equivalent of :meth:`WgsCache.query_window` (0-based half-open ``[start, end)``)."""
        if start > end:
            raise ValueError(f"start ({start}) must be <= end ({end})")
        return [
            r for r in self.records
            if r.chrom == chrom and start <= r.pos < end
        ]

    def het_positions(self, chrom: str, start: int, end: int) -> list[int]:
        return [r.pos for r in self.window(chrom, start, end) if r.is_het]
