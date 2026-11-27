"""Window placement and AG-tier selection (contract Section 5 / Section 11 #5, v3.1).

The window is the model's receptive field. Its size is **adjustable per gene** but snapped to one of
AlphaGenome's allowed discrete lengths (``AG_WINDOW_TIERS``) -- AG accepts only those, so a
continuous "+/-n bp" window is not available. The size is the smallest tier that holds the gene body
plus a regulatory ``flank`` on each side.

Two roles of the window, kept separate (老板 alignment 2026-06-13):
    (a) model CONTEXT    -- larger window = more regulatory sequence the model can read.
    (b) variant ATTRIB.  -- every het in the window enters the (seq^A, seq^B) pair and must be
                            phased; distal hets are phased less reliably by WGS, so they get a low
                            c(n) and are auto-down-weighted at attribution time.
The phasing-reliability horizon (q_W = exp(-d/L), L ~ 24 kb) bounds (b), not (a). So a generous
window for context is fine; c(n) governs distal attribution.

``flank`` is the headline ablation knob (default deferred to yuyu/老板). Tier distribution over
GENCODE39 protein-coding genes as a function of flank (computed 2026-06-13):

    flank/side   ->128K   ->512K   ->1M     (512K = 4x the AG forward cost of 128K; 1M = 8x)
      16 kb        82%      16%      1%
      32 kb        74%      24%      2%
      50 kb        54%      44%      2%
     100 kb         0%      96%      3%      (~ Borzoi-style 512K-for-all)
     200 kb         0%      86%     13%
"""

from __future__ import annotations

from .contract import AG_WINDOW_TIERS, DEFAULT_WINDOW_SIZE

#: Hard floor on the per-gene window tier (yuyu 2026-06-13, locked): short genes do NOT shrink below
#: 131072. The 128K floor is the joint minimum of three constraints pointing the same way -- AG
#: context budget, the phasing-reliability horizon (q_W = exp(-d/L), L ~ 24 kb), and the ENCODE cCRE
#: distance-to-TSS distribution. So 16384 / 2048 are never selected for a gene window (they remain
#: valid AG tiers for other uses).
WINDOW_FLOOR: int = DEFAULT_WINDOW_SIZE  # 131072

#: Regulatory flank per side used by the auto-windowing tier trigger. This is an IMPLEMENTATION
#: detail of when a gene bumps above the 128K floor, NOT a science ablation knob (yuyu withdrew the
#: earlier flank-as-ablation framing 2026-06-13). Default chosen to align with the ~24 kb phasing
#: horizon; the final value is informed by baizhantang's H100 forward-time benchmark (cost of the
#: 512K/1M tiers is unmeasured) and is not swept in the ablation grid.
DEFAULT_FLANK: int = 16384  # 16 kb/side; pending baizhantang bench confirmation


def select_tier(gene_span: int, flank: int = DEFAULT_FLANK, max_tier: int | None = None) -> int:
    """Smallest AG window tier (>= the 128K floor) holding ``gene_span + 2 * flank``.

    Auto-per-gene windowing (contract Section 11 #5, v3.1): the floor is 131072; long genes bump to
    512K / 1M. ``flank`` is an implementation knob, not an ablation parameter (see ``DEFAULT_FLANK``).

    Args:
        gene_span: TES - TSS in bp (>= 0).
        flank: regulatory flank per side in bp (>= 0).
        max_tier: optional upper clamp on the selected tier (bp). ``None`` (default) = no clamp, the
            historical behaviour -- so every existing caller is unchanged. P4 training passes
            ``max_tier=524288`` to cap the 1 Mb tier down to 512 Kb (老板 window policy
            ``notes/decisions/2026-06-15_window_policy_oom.md``): the 1 Mb-window genes (1.3%) are the
            last ones that OOM C1/C2 even with gc+bf16 (师兄 IX), and a 1M->512K clamp keeps the gene
            (no gene is dropped) while only removing far-distal context beyond ~256 kb from the TSS --
            which is already past the phasing-reliability horizon (q_W = exp(-d/L), L ~ 24 kb) and so
            carries near-zero attribution weight. Must be >= the 128K floor.

    Returns:
        One of ``AG_WINDOW_TIERS`` >= ``WINDOW_FLOOR`` (and <= ``max_tier`` when set). Genes whose
        required width exceeds the largest allowed tier are clamped to it -- the loader accepts
        truncation of the distal gene body (the A-vs-B contrast mostly cancels out-of-window exons;
        see contract Section 5 sequence-realism caveat).
    """
    if gene_span < 0:
        raise ValueError(f"gene_span must be >= 0, got {gene_span}")
    if flank < 0:
        raise ValueError(f"flank must be >= 0, got {flank}")
    if max_tier is not None and max_tier < WINDOW_FLOOR:
        raise ValueError(f"max_tier ({max_tier}) must be >= the 128K floor ({WINDOW_FLOOR})")
    required = gene_span + 2 * flank
    for tier in AG_WINDOW_TIERS:
        if tier < WINDOW_FLOOR:
            continue  # never select below the 128K floor
        if max_tier is not None and tier > max_tier:
            return max_tier            # clamp long genes down to the requested cap (keeps the gene)
        if required <= tier:
            return tier
    return max_tier if max_tier is not None else AG_WINDOW_TIERS[-1]  # giants -> cap, else 1 Mb


def window_bounds(tss: int, tes: int, strand: str, window_size: int) -> tuple[int, int]:
    """Half-open ``[start, end)`` genomic window of ``window_size`` centered on the TSS.

    COORDINATE BASE: ``tss`` / ``tes`` MUST be 0-based, and the returned ``start`` is 0-based. The
    whole loader works in 0-based to match all upstream (LongAllele / WGS genotype cache / contract
    ``Variant.pos``). GENCODE GTF is 1-based inclusive, so the GTF reader (io.py) converts before
    calling this -- pass ``gtf_pos - 1``. The returned ``start`` is then used for BOTH the 0-based
    FASTA fetch and ``to_local`` so the two stay aligned (an off-by-one in the center would shift the
    whole window but not corrupt ``variant_pos_local``; a base mismatch between ``tss`` and ``pos``
    WOULD corrupt it -- hence both must be 0-based).

    The TSS is strand-aware: ``+`` strand TSS = ``tss`` (smaller coord), ``-`` strand TSS = ``tes``
    (larger coord). For genes longer than the window the distal body extends past one edge (accepted;
    see ``select_tier``).
    """
    if strand == "+":
        center = tss
    elif strand == "-":
        center = tes
    else:
        raise ValueError(f"strand must be '+' or '-', got {strand!r}")
    half = window_size // 2
    start = center - half
    return start, start + window_size


def to_local(pos: int, window_start: int) -> int:
    """Window-local array offset for ``f_b(.)[pos(v)]`` (contract Section 5 ``variant_pos_local``).

    Both ``pos`` (contract ``Variant.pos``) and ``window_start`` (from ``window_bounds``) are 0-based,
    so the result is a 0-based index into the ``window_size``-long sequence array. ``window_start``
    here MUST be the same value used to FASTA-fetch the window, or the offset desyncs.
    """
    return pos - window_start
