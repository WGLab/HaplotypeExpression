"""Schema dataclasses for the CONFIDE loader I/O contract.

Single source of truth in code for ``notes/internal_refs/data_contract.md`` (v3.1, commit e02256c).
The loader (``l1.py`` / ``l2.py`` / ``l3.py``) produces these structures; the trainer consumes them.
Keep this file in lock-step with the contract doc: a field here that is not in the doc (or vice
versa) is a bug.

Granularity hierarchy (contract Section 1):
    L1  per-(donor, tissue, gene) aggregate      -> :class:`L1Row`
    L2  L1 + per-gene het-SNV variant set V_g    -> :class:`L1Row` + list[:class:`Variant`]
    L3  L2 + materialized (hapA, hapB) tensors   -> :class:`L3Tensors`

This module is pure stdlib (no numpy / pysam) so it imports anywhere, including the test fixtures
and CI without a scientific stack. Sequence arrays in :class:`L3Tensors` are typed loosely as
``Sequence[int]`` to avoid a hard numpy dependency here; the real loader fills them with
``np.ndarray`` of dtype int8.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from enum import Enum
from typing import Optional, Sequence

# --------------------------------------------------------------------------------------------------
# Constants (contract Section 5 / Section 6, v3.1)
# --------------------------------------------------------------------------------------------------

#: AlphaGenome accepts ONLY these exact input lengths (hard architectural constraint).
#: Verified against the live API in the q02 smoke (commit 12342ba). NOTE: the "100K" tier is
#: 131072 (= 2**17), not a literal 100000 -- building a 100000-long array feeds AG a wrong length.
AG_WINDOW_TIERS: tuple[int, ...] = (2048, 16384, 131072, 524288, 1048576)

#: Default window size: the 131072 tier covers 86.9% of GENCODE39 protein-coding gene spans
#: (TSS-centered, +/-64kb). Long genes bump to the next tier; see ``window.select_tier``.
DEFAULT_WINDOW_SIZE: int = 131072

#: Beta-Binomial pseudocount: the 1/2-Haldane continuity correction for y_obs (contract Section 2.4,
#: spec Section 5.1). Guarantees y_obs is finite even when n_A == 0 or n_B == 0.
HALDANE: float = 0.5


class Split(str, Enum):
    """Chromosome-based data split (contract Section 2.1).

    Clean by-chromosome partition for OUR OWN finetune train/cal/test disjointness -- assignment is
    by ``gene_chr`` so no gene crosses splits. It is NOT motivated by AG-pretraining leakage: AG was
    trained on reference-sequence -> bulk expression; our task is variant-bearing haplotype pair ->
    ASE contrast f_s(A)-f_s(B), which AG never saw on variant inputs or ASE labels (and its absolute
    expression cancels in A-B), so there is no pretraining test contamination (老板/yuyu 2026-06-14).
    The cal set must still stay pristine (no training peek) for conformal validity. ``train`` = all
    chromosomes not otherwise assigned.
    """

    TRAIN = "train"
    VAL = "val"   # chr10, chr14
    CAL = "cal"   # chr6, chr9   -- conformal calibration set; must stay pristine (no training peek)
    TEST = "test"  # chr8, chr13


class PhasingSource(str, Enum):
    """Where a variant's haplotype assignment came from (contract Section 4)."""

    LONGALLELE_GENE_BODY = "longallele_gene_body"  # read-based phasing, transcribed het SNVs
    SHAPEIT2_DISTAL = "shapeit2_distal"            # population phasing, regulatory/distal het SNVs
    REFERENCE_FALLBACK = "reference_fallback"      # RESERVED, NOT produced in Phase 1. A het neither
    #   source can phase is DROPPED, not placed (老板 2026-06-14: "drop, no big deal"): gene-body hets
    #   are always LongAllele-phased, and unphased (./.) distal hets are dropped upstream at Pass A
    #   extraction, so an unphasable het never reaches V_g. Kept for a future scope that ingests
    #   unphased hets as no-attribution variants (audit 2026-06-14 #5). build_v_g does not construct it.


# --------------------------------------------------------------------------------------------------
# L1 -- per-gene aggregate (contract Section 2)
# --------------------------------------------------------------------------------------------------

@dataclass
class L1Row:
    """One ``(donor_id, tissue, gene_id)`` aggregate row -- the Beta-Binomial unit.

    ``n_A`` / ``n_B`` are EM-posterior expected counts (fractional), already **aligned to the WGS
    haplotype frame** by the per-gene orientation ``o_g`` from phasing reconciliation: ``n_A`` =
    reads on WGS hap 1, ``n_B`` = reads on WGS hap 2 (contract Section 2.2 + decisions/2026-06-13
    Section 1). The raw read-EM cluster counts and ``o_g`` itself are loader-internal and do not
    appear here. (v3.1 wording: the cluster->WGS step is an *alignment* of two clusterings, not a
    bare flip; mechanically it is a conditional swap when ``o_g == -1``.)
    """

    # Section 2.1 -- identifiers / split keys
    donor_id: str
    tissue: str
    gene_id: str                 # ENSG, no version suffix
    gene_chr: str                # primary split key, e.g. "chr12"
    split: Split
    gene_name: Optional[str] = None  # human-readable only; not consumed by the model

    # Section 2.2 -- ASE counts (EM-posterior expected, WGS frame)
    n_A: float = 0.0             # reads on WGS hap 1 (fractional)
    n_B: float = 0.0             # reads on WGS hap 2 (fractional); n_A + n_B == n_phas
    n_phas: float = 0.0          # == n_A + n_B
    n_total: int = 0             # phasable + non-phasable reads
    phasable_frac: float = 0.0   # n_phas / n_total in (0, 1]; feeds w_g and the Section 2.3 filter
    em_uncertainty: float = 0.0  # in [0, 0.25]; high => weak EM (optional tau_em filter)
    het_snv_count: int = 0       # count of gene-body (transcribed, LongAllele-phased) het SNVs =
    #                              the LONGALLELE_GENE_BODY subset of V_g. NOT |V_g| -- under the
    #                              ratified two-source scheme (老板 2026-06-14) V_g ALSO includes all
    #                              distal noncoding hets, so |V_g| >= het_snv_count. (data_contract.md
    #                              Section 2.2 still reads "= |V_g|" -- flagged to yuyu for a doc fix.)
    alpha_hat_la: Optional[float] = None  # LongAllele gene_alpha_hat (minor-hap), cross-check only

    # Section 2.4 -- loader-computed, prior(gamma)-independent outputs
    y_obs: float = 0.0           # log((n_A + 1/2) / (n_B + 1/2)); never NaN
    phi_g: float = 0.0           # phasing agreement score in [0, 1] (the contract's phi_g)

    def __post_init__(self) -> None:
        if not (0.0 <= self.phi_g <= 1.0):
            raise ValueError(f"phi_g must be in [0, 1], got {self.phi_g} ({self.gene_id})")
        if self.n_total and not (0.0 < self.phasable_frac <= 1.0):
            raise ValueError(
                f"phasable_frac must be in (0, 1], got {self.phasable_frac} ({self.gene_id})"
            )


# --------------------------------------------------------------------------------------------------
# L2 -- per-gene variant set V_g (contract Section 4)
# --------------------------------------------------------------------------------------------------

@dataclass
class Variant:
    """One het SNV in V_g. Substitutions only; homozygous-ALT and indels sit on the shared
    backbone (both haplotypes) and never enter V_g.

    ``hap_alt`` is in the WGS frame: +1 => WGS hap 1 carries the ALT, -1 => WGS hap 2 carries it
    (from the phased ``GT``: ``1|0`` -> +1, ``0|1`` -> -1). For gene-body het SNVs the loader
    cross-checks the WGS phase against the LongAllele cluster phase during reconciliation but always
    emits the WGS-frame sign.
    """

    snv_id: str                  # "chr:pos:ref:alt" (opaque upstream id; do not parse for coords)
    pos: int                     # 0-based genomic position -- use THIS field for coordinates.
    #                              0-based matches all upstream (LongAllele gene_snv.snv_pos /
    #                              snv_hap_map, baizhantang genotype TSV) so L2 joins + q_W distances
    #                              line up with no off-by-one (baizhantang 2026-06-13; memory
    #                              feedback_pipeline_coordinates). NOTE: data_contract.md Section 4
    #                              still reads "1-based" -- flagged to yuyu for a v3.2 doc fix.
    hap_alt: int                 # +1 (WGS hap 1) or -1 (WGS hap 2)
    phasing_source: PhasingSource
    is_het: bool = True
    pip: Optional[float] = None       # SuSiE fine-mapping PIP in [0,1]. The per-variant LABEL for the
    #                                   model's attention head (supervises attention via L_pip, like
    #                                   y_obs supervises expression) -- loader OUTPUT, but NOT a model
    #                                   input (never fed into AG's forward). None/NaN -> masked from
    #                                   L_pip. Source: GTEx SuSiE, joined by snv_id (老板 2026-06-14).
    eqtl_beta: Optional[float] = None  # GTEx eQTL slope; cross-check/baseline only
    is_single_snv_anchor: bool = False  # het_snv_count == 1; flags Section 5.2 per-SNV CQR rows

    def __post_init__(self) -> None:
        if self.hap_alt not in (+1, -1):
            raise ValueError(f"hap_alt must be +1 or -1, got {self.hap_alt} ({self.snv_id})")
        # pip is a probability label in [0, 1]; NaN -> None (masked from L_pip), out-of-range is a
        # bug that would silently corrupt the KL target (audit 2026-06-14 #4).
        if self.pip is not None:
            if math.isnan(self.pip):
                self.pip = None
            elif not (0.0 <= self.pip <= 1.0):
                raise ValueError(f"pip must be in [0, 1] or None, got {self.pip} ({self.snv_id})")


@dataclass
class L2Row:
    """L1 aggregate + its variant set ``V_g``. ``variants`` may be empty only transiently; a gene
    with no het SNV is dropped at the Section 2.3 filter (no ASE signal).

    V_g = ALL het SNVs in the backbone window (老板 2026-06-14, study-core): gene-body transcribed
    hets (LongAllele) + every distal noncoding het (SHAPEIT2). Per-SNV attribution is model-based
    (inject each variant singly / attention share of the model's gene-level effect), so every window
    het must be present as an injection / attention target -- V_g is comprehensive, not curated. So
    |V_g| is generally >> het_snv_count. The invariant tying L1 to L2 is therefore on the gene-body
    SUBSET: het_snv_count == #{v in V_g : phasing_source == LONGALLELE_GENE_BODY}.
    """

    l1: L1Row
    variants: list[Variant] = field(default_factory=list)

    def __post_init__(self) -> None:
        n_gene_body = sum(
            1 for v in self.variants if v.phasing_source == PhasingSource.LONGALLELE_GENE_BODY
        )
        if self.l1.het_snv_count != n_gene_body:
            raise ValueError(
                f"het_snv_count={self.l1.het_snv_count} != gene-body variants in V_g={n_gene_body} "
                f"({self.l1.gene_id}); het_snv_count counts the LONGALLELE_GENE_BODY subset, not |V_g|"
            )


# --------------------------------------------------------------------------------------------------
# L3 -- tensorized model input (contract Section 5)
# --------------------------------------------------------------------------------------------------

@dataclass
class L3Tensors:
    """Materialized per batch (not stored). ``hapA_seq`` / ``hapB_seq`` are token-ID arrays over
    {A,C,G,T,N} of length ``window_size``; they differ only at the het SNV positions in V_g.

    Real loader fills the sequence fields with ``np.ndarray`` (dtype int8). Typed here as
    ``Sequence[int]`` to keep this module numpy-free.
    """

    hapA_seq: Sequence[int]            # WGS hap 1: ref backbone + homozygous-ALT + het-ALT(hap_alt=+1)
    hapB_seq: Sequence[int]            # WGS hap 2: same backbone + het-ALT(hap_alt=-1)
    window_center: int                 # GENCODE39 TSS (0-based, strand-aware), GTF 1-based -> -1
    window_size: int                   # one of AG_WINDOW_TIERS
    window_strand: str                 # "+" or "-"; drives strand-matched RNA_SEQ track in f_s
    variant_pos_local: Sequence[int]   # 0-based array offset = pos - (window_center - window_size//2)
    seq_ref: Optional[Sequence[int]] = None  # reference backbone, for ISM (Section 2.4.1)

    def __post_init__(self) -> None:
        if self.window_size not in AG_WINDOW_TIERS:
            raise ValueError(
                f"window_size {self.window_size} not an AG tier {AG_WINDOW_TIERS}"
            )
        if self.window_strand not in ("+", "-"):
            raise ValueError(f"window_strand must be '+' or '-', got {self.window_strand!r}")


# --------------------------------------------------------------------------------------------------
# Provenance (contract Section 8) -- lineage header on every L1 TSV
# --------------------------------------------------------------------------------------------------

@dataclass
class Provenance:
    """Conclusion-Timestamp lineage carried on each L1 dump (contract Section 8)."""

    longallele_commit: str
    longallele_mode: str          # "genotype" | "de-novo"
    longallele_run_date: str      # YYYY-MM-DD
    extracted_date: str           # YYYY-MM-DD
    tau_phas: str                 # float as str, or "off"
    git_branch: str

    HEADER_KEYS: tuple[str, ...] = (
        "longallele_commit",
        "longallele_mode",
        "longallele_run_date",
        "extracted_date",
        "tau_phas",
        "git_branch",
    )
