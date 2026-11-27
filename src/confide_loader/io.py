"""Reference I/O -- FASTA + GENCODE GTF readers (loader plan Section 5; contract Section 5).

The two real-data readers the loader needs to place a window and fill its reference backbone:

    FastaReader     random-access indexed-FASTA fetch (0-based half-open) -> ref_tokens for L3
    read_gene_model GENCODE GTF -> GeneModel (chrom, strand, 0-based span + exons, strand-aware TSS)

Ported from the coordinate-audited q02 smoke (`ag_inference_smoke.py`, verified 2026-06-13): stdlib
only (no pysam -- the env is not guaranteed to carry it; faidx math is simple). EVERYTHING here is
0-based to match the rest of the loader; GTF is 1-based inclusive so the conversion (``-1`` on
starts, TSS strand pick) lives at this boundary and nowhere else.
"""

from __future__ import annotations

import os
import subprocess
from dataclasses import dataclass, field

from .l3 import tokenize
from .window import select_tier, window_bounds


class FastaReader:
    """Random-access reader for an indexed FASTA (``<fa>`` + ``<fa>.fai``). 0-based half-open."""

    def __init__(self, fasta_path: str):
        self.fasta_path = fasta_path
        self.index: dict[str, tuple[int, int, int, int]] = {}
        with open(fasta_path + ".fai") as fh:
            for line in fh:
                name, length, offset, linebases, linewidth = line.split("\t")[:5]
                self.index[name] = (int(length), int(offset), int(linebases), int(linewidth))
        self._fh = open(fasta_path, "rb")
        self._pid = os.getpid()

    def _ensure_fh(self) -> None:
        """Fork-safety: a child process inheriting this reader (e.g. prebuild_cache.py's multiprocessing
        workers) must NOT share the parent's file handle -- the shared OS fd means concurrent
        seek()+read() across forked workers clobber each other's offset -> corrupt reads / hang (the
        cere prebuild val-tail stall). Re-open per process so each has its own fd."""
        if self._pid != os.getpid():
            self._fh = open(self.fasta_path, "rb")
            self._pid = os.getpid()

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """Uppercase reference over 0-based half-open ``[start, end)`` on ``chrom``.

        Returns EXACTLY ``end - start`` bases: positions outside the contig (``start < 0`` near the
        chromosome start, or ``end > length`` near the end) are padded with ``N`` so the window frame
        is preserved -- ``variant_pos_local = pos - window_start`` stays valid even when a gene window
        runs off a telomere. (Audit 2026-06-14 #1: clamping silently shortened the sequence and broke
        the contract Section 5 ``(window_size,)`` shape + the local-offset coordinate frame.)
        """
        if chrom not in self.index:
            raise KeyError(f"{chrom} not in {self.fasta_path}.fai")
        if end < start:
            raise ValueError(f"end ({end}) < start ({start})")
        length, offset, linebases, linewidth = self.index[chrom]
        req_len = end - start
        lo = max(0, min(start, length))   # readable interval clamped into [0, length]
        hi = max(lo, min(end, length))
        core = ""
        if hi > lo:
            byte_start = offset + (lo // linebases) * linewidth + (lo % linebases)
            byte_end = offset + (hi // linebases) * linewidth + (hi % linebases)
            self._ensure_fh()                          # fork-safe: own fd per process
            self._fh.seek(byte_start)
            core = self._fh.read(byte_end - byte_start).replace(b"\n", b"").replace(b"\r", b"").decode("ascii").upper()
        left = max(0, lo - start)          # off-contig positions before the read region
        out = "N" * left + core
        if len(out) < req_len:             # right-pad off-contig tail to the exact window length
            out += "N" * (req_len - len(out))
        return out[:req_len]

    def fetch_tokens(self, chrom: str, start: int, end: int) -> list[int]:
        """Reference as {A,C,G,T,N} token ids over ``[start, end)`` -- the L3 ref_tokens / seq_ref."""
        return [tokenize(b) for b in self.fetch(chrom, start, end)]

    def close(self) -> None:
        self._fh.close()

    def __enter__(self) -> "FastaReader":
        return self

    def __exit__(self, *exc) -> None:
        self.close()


@dataclass
class GeneModel:
    """A gene's location + canonical-transcript exon structure, 0-based half-open throughout."""

    name: str
    chrom: str
    strand: str
    gene_start: int                # 0-based (GTF 1-based start - 1)
    gene_end: int                  # 0-based exclusive (GTF 1-based inclusive end)
    exons: list[tuple[int, int]] = field(default_factory=list)  # 0-based half-open [s, e)

    @property
    def span(self) -> int:
        return self.gene_end - self.gene_start

    @property
    def tss(self) -> int:
        """Strand-aware transcription start, 0-based: + strand -> gene_start, - strand -> last base."""
        return self.gene_start if self.strand == "+" else self.gene_end - 1

    def window(self, flank_or_tier=None, max_tier: int | None = None) -> tuple[int, int, int]:
        """Return ``(window_start, window_end, window_size)``: auto-select the AG tier from the gene
        span (window.select_tier) and place a strand-aware TSS-centered window (window.window_bounds).
        ``window_center`` for L3 is ``self.tss``. ``max_tier`` (default None = no clamp) caps the tier;
        P4 training passes 524288 to clamp 1M-window genes down to 512K (老板 window policy)."""
        window_size = select_tier(self.span, max_tier=max_tier)
        start, end = window_bounds(self.gene_start, self.gene_end - 1, self.strand, window_size)
        return start, end, window_size


def _attr(field9: str, key: str) -> str | None:
    tok = f'{key} "'
    i = field9.find(tok)
    if i < 0:
        return None
    j = field9.find('"', i + len(tok))
    return field9[i + len(tok):j]


def _gene_model_from_lines(gene_name: str, lines: list[str]) -> GeneModel:
    """Build a GeneModel from the GTF lines of ONE gene (gene + transcript + exon rows). Canonical
    transcript = the ``Ensembl_canonical``-tagged one; falls back to the exon union. GTF 1-based
    inclusive -> 0-based half-open (the loader's frame)."""
    gene_row = None
    canonical_tx = None
    exons_by_tx: dict[str, list[tuple[int, int]]] = {}
    for ln in lines:
        f = ln.split("\t")
        if len(f) < 9:
            continue
        feat, start, end, strand, attrs = f[2], int(f[3]), int(f[4]), f[6], f[8]
        if feat == "gene":
            gene_row = (f[0], strand, start, end)
        elif feat == "transcript":
            if 'tag "Ensembl_canonical"' in attrs:
                canonical_tx = _attr(attrs, "transcript_id")
        elif feat == "exon":
            tx = _attr(attrs, "transcript_id")
            exons_by_tx.setdefault(tx, []).append((start, end))

    if gene_row is None:
        raise ValueError(f"no `gene` feature for {gene_name!r}")
    chrom, strand, gstart, gend = gene_row

    if canonical_tx and canonical_tx in exons_by_tx:
        exons_1based = sorted(exons_by_tx[canonical_tx])
    else:  # fallback: union of all exon intervals
        merged: list[tuple[int, int]] = []
        for ex in sorted(e for exs in exons_by_tx.values() for e in exs):
            if merged and ex[0] <= merged[-1][1] + 1:
                merged[-1] = (merged[-1][0], max(merged[-1][1], ex[1]))
            else:
                merged.append(ex)
        exons_1based = merged

    # GTF 1-based inclusive [s, e] -> 0-based half-open [s-1, e)
    exons = [(s - 1, e) for s, e in exons_1based]
    return GeneModel(gene_name, chrom, strand, gstart - 1, gend, exons)


def read_gene_model(gtf_path: str, gene_name: str) -> GeneModel:
    """Pull a gene's canonical-transcript exon structure from a GENCODE GTF, converted to 0-based.

    Prefilters the gene block with ``grep`` (the GTF is ~1.5 GB). For many genes use
    :func:`read_gene_models` (one pass) -- per-gene grep is O(genes) full scans.
    """
    pattern = f'gene_name "{gene_name}";'
    out = subprocess.run(["grep", "-F", pattern, gtf_path], capture_output=True, text=True)
    if out.returncode not in (0, 1):
        raise RuntimeError(f"grep failed on GTF: {out.stderr[:200]}")
    lines = [ln for ln in out.stdout.splitlines() if ln]
    if not lines:
        raise ValueError(f"gene_name {gene_name!r} not found in {gtf_path}")
    return _gene_model_from_lines(gene_name, lines)


def read_gene_models(gtf_path: str, gene_names) -> dict[str, GeneModel]:
    """Bulk GeneModel lookup: ONE ``grep -F -f`` pass over the GTF -> ``{gene_name: GeneModel}``.

    The full training set needs a GeneModel per gene; per-gene :func:`read_gene_model` would rescan the
    1.5 GB GTF once per gene (O(genes) full reads). This prefilters all requested genes in a single
    pass, then groups the matched lines by their ``gene_name`` attribute and parses each. Genes not
    found in the GTF are simply absent from the returned dict (the caller skips them). The
    ``gene_name "X";`` patterns are exact-anchored by the trailing ``";`` so ``X`` never matches ``X2``.
    """
    names = sorted({n for n in gene_names if n})
    if not names:
        return {}
    import os
    import tempfile
    from collections import defaultdict

    tf = tempfile.NamedTemporaryFile("w", suffix=".grep", delete=False)
    try:
        tf.write("\n".join(f'gene_name "{n}";' for n in names))
        tf.close()
        out = subprocess.run(["grep", "-F", "-f", tf.name, gtf_path], capture_output=True, text=True)
    finally:
        os.unlink(tf.name)
    if out.returncode not in (0, 1):
        raise RuntimeError(f"grep -f failed on GTF: {out.stderr[:200]}")

    wanted = set(names)
    by_name: dict[str, list[str]] = defaultdict(list)
    for ln in out.stdout.splitlines():
        if not ln:
            continue
        f = ln.split("\t")
        if len(f) < 9:
            continue
        gn = _attr(f[8], "gene_name")
        if gn in wanted:
            by_name[gn].append(ln)
    return {gn: _gene_model_from_lines(gn, lns) for gn, lns in by_name.items()}
