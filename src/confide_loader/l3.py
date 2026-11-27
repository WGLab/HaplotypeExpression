"""L3 build -- tensorize the (hapA, hapB) model input (loader plan Section 5; contract Section 5).

Reconstructs the donor's two haplotype sequences over the backbone window, as token-ID arrays over
{A,C,G,T,N}. Per contract Section 5 / decisions/2026-06-13_phasing_frame_and_weight.md Section 1:

    seq_ref    reference FASTA over the window                           (pure reference; ISM base)
    backbone   reference + donor homozygous-ALT (Pass A)                 (shared by BOTH haps)
    hapA_seq   backbone + het-ALT for variants with hap_alt == +1        (WGS hap 1)
    hapB_seq   backbone + het-ALT for variants with hap_alt == -1        (WGS hap 2)

hapA and hapB differ ONLY at the het SNV positions in V_g -- they are not independently assembled
genomes (sequence-realism caveat, Section 5). homozygous-ALT and indel variants sit on the shared
backbone, so the A-vs-B contrast cancels them and is exact. ``variant_pos_local`` gives each V_g
variant's window-local offset for ``f_b(.)[pos(v)]`` and for the single-variant ISM injection.

Pure stdlib: the load-bearing transform operates on token LISTS, so it imports with no numpy / no
pysam / no FASTA. The FASTA fetch (reference -> ref_tokens over the window) is the io.py boundary;
the real loader swaps the list[int] sequences for np.ndarray(int8).
"""

from __future__ import annotations

from .contract import L3Tensors, Variant
from .window import to_local

#: token IDs over the DNA alphabet; anything else (incl. lowercase soft-mask, IUPAC) -> N.
BASE_TO_TOKEN: dict[str, int] = {"A": 0, "C": 1, "G": 2, "T": 3, "N": 4}
TOKEN_TO_BASE: dict[int, str] = {v: k for k, v in BASE_TO_TOKEN.items()}
N_TOKEN: int = BASE_TO_TOKEN["N"]


def tokenize(base: str) -> int:
    """Single-base -> token id; unknown / non-ACGT (incl. masked, IUPAC) -> N."""
    return BASE_TO_TOKEN.get(base.upper(), N_TOKEN)


def variant_alt_token(variant: Variant) -> int:
    """ALT-allele token for a V_g variant, from the ``chr:pos:ref:alt`` snv_id (substitutions only,
    so ALT is a single base). The id is built by ``l2.snv_id`` in this exact format -- the ALT field
    is parsed here for the *allele* only; the *coordinate* authority remains ``variant.pos``."""
    alt = variant.snv_id.rsplit(":", 1)[-1]
    return tokenize(alt)


def place_variants(
    ref_tokens: list[int],
    hom_alt_local: list[tuple[int, int]],
    het_local: list[tuple[int, int, int]],
) -> tuple[list[int], list[int]]:
    """Low-level pure transform: build (hapA, hapB) from reference tokens.

    Args:
        ref_tokens: reference token ids over the window (length ``window_size``); not mutated.
        hom_alt_local: ``(local_pos, alt_token)`` for donor homozygous-ALT -> patched onto BOTH haps.
        het_local: ``(local_pos, alt_token, hap_alt)`` for V_g het SNVs; hap_alt +1 -> hapA only,
            -1 -> hapB only.

    Returns:
        ``(hapA, hapB)`` token lists. They share the hom-ALT backbone and differ only at het sites.
    """
    backbone = list(ref_tokens)
    for lpos, tok in hom_alt_local:
        backbone[lpos] = tok
    hapA = list(backbone)
    hapB = list(backbone)
    for lpos, tok, hap_alt in het_local:
        if hap_alt == +1:
            hapA[lpos] = tok
        elif hap_alt == -1:
            hapB[lpos] = tok
        else:
            raise ValueError(f"hap_alt must be +1 or -1, got {hap_alt} at local {lpos}")
    return hapA, hapB


def variant_local_positions(variants, window_center: int, window_size: int) -> list[int]:
    """Window-local offsets of V_g variants (= ``L3Tensors.variant_pos_local``) WITHOUT building the hap
    token tensors. The cheap arithmetic part of ``build_l3_tensors`` (no FASTA fetch, no place_variants) —
    for L2-only assembly (overlay precompute, 小熊/师兄 2026-06-28: assert anchor for the common_mask
    sidecar). Mirrors ``build_l3_tensors`` lines 113-118 EXACTLY so the two agree by construction; raises
    on the same out-of-window condition. ``window_center`` strand-aware (= the same value build_l3_tensors
    gets), ``window_size`` the AG tier."""
    window_start = window_center - window_size // 2
    out: list[int] = []
    for v in variants:
        lp = to_local(v.pos, window_start)
        if not (0 <= lp < window_size):
            raise ValueError(f"variant at pos {v.pos} maps to local {lp} outside [0,{window_size})")
        out.append(lp)
    return out


def build_l3_tensors(
    ref_tokens: list[int],
    variants: list[Variant],
    hom_alts: list[tuple[int, str]],
    window_center: int,
    window_size: int,
    window_strand: str,
) -> L3Tensors:
    """Assemble the :class:`L3Tensors` for one (donor, gene) window.

    Args:
        ref_tokens: reference token ids over the window, length ``window_size`` (from io.py FASTA
            fetch over ``[window_center - window_size//2, +window_size//2)``, 0-based).
        variants: V_g (gene-body + distal het SNVs); each carries ``pos`` (0-based), ``hap_alt``,
            and the ALT allele in ``snv_id``.
        hom_alts: ``(pos, alt_base)`` donor homozygous-ALT sites in the window (Pass A hom-ALT
            records); patched onto both haps. 0-based ``pos``.
        window_center: strand-aware TSS, 0-based (GTF 1-based -> -1 upstream).
        window_size: one of the AG tiers.
        window_strand: "+" or "-".

    Returns:
        ``L3Tensors`` with hapA/hapB/seq_ref token lists and ``variant_pos_local``. Raises if a
        variant or hom-ALT falls outside the window (signals a V_g/window mismatch upstream).
    """
    if len(ref_tokens) != window_size:
        raise ValueError(f"ref_tokens length {len(ref_tokens)} != window_size {window_size}")
    window_start = window_center - window_size // 2

    def _local(pos: int, what: str) -> int:
        lp = to_local(pos, window_start)
        if not (0 <= lp < window_size):
            raise ValueError(f"{what} at pos {pos} maps to local {lp} outside [0,{window_size})")
        return lp

    hom_alt_local = [(_local(pos, "hom-ALT"), tokenize(alt)) for pos, alt in hom_alts]

    het_local: list[tuple[int, int, int]] = []
    variant_pos_local: list[int] = []
    for v in variants:
        lp = _local(v.pos, "variant")
        het_local.append((lp, variant_alt_token(v), v.hap_alt))
        variant_pos_local.append(lp)

    hapA, hapB = place_variants(ref_tokens, hom_alt_local, het_local)
    return L3Tensors(
        hapA_seq=hapA,
        hapB_seq=hapB,
        window_center=window_center,
        window_size=window_size,
        window_strand=window_strand,
        variant_pos_local=variant_pos_local,
        seq_ref=list(ref_tokens),
    )
