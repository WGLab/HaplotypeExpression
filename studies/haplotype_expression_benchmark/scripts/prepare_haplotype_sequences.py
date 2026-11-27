#!/usr/bin/env python3
"""Prepare model-window H1/H2 FASTA pairs using the existing CONFIDE readers."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from confide_loader.io import FastaReader, GeneModel
from confide_loader.window import select_tier, window_bounds
from hapbench.tables import read_table, write_table, digest


def gene_models(path, wanted, strip_version=False):
    """Read gene coordinates by Ensembl ID, never by potentially ambiguous symbol."""
    result = {}
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'rt') as handle:
        for line in handle:
            if line.startswith('#') or not line.strip():
                continue
            f = line.rstrip('\n').split('\t')
            if len(f) != 9:
                raise ValueError('Malformed GTF row')
            if f[2] != 'gene':
                continue
            match = re.search(r'(?:^|;)\s*gene_id "([^"]+)"', f[8])
            if not match:
                raise ValueError('GTF gene row missing gene_id')
            gid = match[1].split('.')[0] if strip_version else match[1]
            if gid not in wanted:
                continue
            if gid in result:
                raise ValueError(f'Ambiguous GTF gene ID: {gid}')
            start, end = int(f[3]) - 1, int(f[4])
            if start < 0 or end <= start or f[6] not in ('+', '-'):
                raise ValueError(f'Invalid gene coordinates: {gid}')
            result[gid] = GeneModel(gid, f[0], f[6], start, end)
    missing = wanted - result.keys()
    if missing:
        raise ValueError(f'Genes absent from GTF: {sorted(missing)[:10]}')
    return result


def window(gene, model, ag_max_tier=None):
    size = {'enformer': 196608, 'borzoi': 524288}.get(model)
    if model == 'alphagenome':
        size = select_tier(gene.span, max_tier=ag_max_tier)
    if size is None:
        raise ValueError(f'Unknown model {model}')
    return window_bounds(gene.gene_start, gene.gene_end - 1, gene.strand, size)


class ConflictingAlleles(ValueError):
    """One haplotype carries two different ALT alleles at a position (or contradictory duplicate rows)."""


def build_pair(reference, start, chrom, records):
    """Merge split multiallelic SNVs before patching; cache GT 0 is not a veto.

    For C>A 1|0 plus C>T 0|1 the answer is A|T, independent of row order.
    Conflicting ALT assignments on the same haplotype fail closed.
    """
    reference = ''.join(b if b in 'ACGT' else 'N' for b in reference.upper())
    groups = {}
    n_records = 0
    for r in records:
        if r.chrom != chrom or not start <= r.pos < start + len(reference):
            raise ValueError('WGS query returned an out-of-window record')
        if r.ref not in 'ACGT' or len(r.ref) != 1 or r.alt not in 'ACGT' or len(r.alt) != 1 or r.ref == r.alt:
            raise ValueError(f'Not a valid SNV: {chrom}:{r.pos}')
        if r.hap1 not in (0, 1) or r.hap2 not in (0, 1):
            raise ValueError(f'Invalid phased genotype: {chrom}:{r.pos}')
        loc = r.pos - start
        if reference[loc] != r.ref:
            raise ValueError(f'REF mismatch: {chrom}:{r.pos} FASTA={reference[loc]} WGS={r.ref}')
        alleles = groups.setdefault(loc, {})
        genotype = (r.hap1, r.hap2)
        if r.alt in alleles and alleles[r.alt] != genotype:
            raise ConflictingAlleles(f'Contradictory duplicate ALT: {chrom}:{r.pos}')
        alleles[r.alt] = genotype
        n_records += 1
    h1, h2 = list(reference), list(reference)
    for loc, alleles in groups.items():
        for hap, target in enumerate((h1, h2)):
            alts = {alt for alt, gt in alleles.items() if gt[hap] == 1}
            if len(alts) > 1:
                raise ConflictingAlleles(f'Conflicting ALT alleles on H{hap+1}: {chrom}:{start+loc}')
            if alts:
                target[loc] = next(iter(alts))
    return ''.join(h1), ''.join(h2), {'variant_records': n_records,
        'variant_positions': len(groups),
        'multiallelic_positions': sum(len(a) > 1 for a in groups.values())}


def fingerprint(path):
    p = Path(path).resolve()
    s = p.stat()
    return {'path': str(p), 'size': s.st_size, 'mtime_ns': s.st_mtime_ns}


def run(args):
    if args.shard_count < 1 or not 0 <= args.shard_index < args.shard_count:
        raise ValueError('Require 0 <= shard-index < shard-count')
    if args.ag_max_tier and args.model != 'alphagenome':
        raise ValueError('--ag-max-tier only applies to alphagenome')
    keys = sorted({(r['donor_id'], r['gene_id']) for r in
                   read_table(args.keys, ('donor_id', 'gene_id'))})
    if not keys:
        raise ValueError('Empty keys table')
    keys = [k for i, k in enumerate(keys) if i % args.shard_count == args.shard_index]
    # Explicitly strip BOTH key and annotation versions; preserve original key in output.
    normalize = lambda gid: gid.split('.')[0] if args.strip_gene_version else gid
    genes = gene_models(args.gtf, {normalize(g) for _, g in keys}, args.strip_gene_version)
    from confide_loader.wgs_cache import WgsCache
    import pyarrow.dataset as ds
    cache = WgsCache(args.wgs_cache)
    fragments = []
    for donor in sorted(set(d for d, _ in keys)):
        donor_fragments = list(cache._dataset.get_fragments(filter=ds.field('donor_id') == donor))
        if not donor_fragments:
            raise ValueError(f'Requested donor absent from WGS cache: {donor}')
        fragments.extend(fingerprint(f.path) for f in donor_fragments)
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=False)  # never reuse potentially stale sequences
    meta = {'status': 'running', 'arguments': vars(args), 'coordinate_base': 0,
            'sequence_orientation': 'genomic forward, including minus-strand genes',
            'variant_policy': 'SNV-only; phased het + hom-ALT; merge split multiallelics',
            'keys_sha256': digest(args.keys), 'gtf_sha256': digest(args.gtf),
            'source_fingerprints': [fingerprint(args.fasta), fingerprint(args.fasta + '.fai')],
            'fingerprint_limit': 'FASTA and WGS files identified by path/size/mtime, not content hash',
            'wgs_fragments': fragments,
            'code_sha256': {str(p.relative_to(ROOT)): digest(p) for p in
                            [Path(__file__).resolve(), ROOT/'src/confide_loader/io.py',
                             ROOT/'src/confide_loader/window.py', ROOT/'src/confide_loader/wgs_cache.py']}}
    run_path = out / 'run.json'
    run_path.write_text(json.dumps(meta, indent=2) + '\n')
    rows, excluded = [], []
    try:
        with FastaReader(args.fasta) as fasta:
            for donor, gid in keys:
                gene = genes[normalize(gid)]
                start, end = window(gene, args.model, args.ag_max_tier)
                ref = fasta.fetch(gene.chrom, start, end)
                try:
                    h1, h2, stats = build_pair(ref, start, gene.chrom,
                                              cache.query_window(donor, gene.chrom, start, end))
                except ConflictingAlleles as exc:
                    # Split multiallelic records phased independently can put two ALTs on one
                    # haplotype; the true allele per haplotype is unknown, so the window is
                    # excluded and counted rather than guessed (SERVER_TASK step 3).
                    excluded.append(dict(donor_id=donor, gene_id=gid, model=args.model,
                                         reason='conflicting_alt_alleles', detail=str(exc)))
                    continue
                key = hashlib.sha256(json.dumps([donor, gid]).encode()).hexdigest()[:24]
                name = key + '.fa.gz'
                with gzip.open(out / name, 'wt') as handle:
                    for hap, seq in [('H1', h1), ('H2', h2)]:
                        handle.write(f'>{hap}\n')
                        for i in range(0, len(seq), 80):
                            handle.write(seq[i:i+80] + '\n')
                rows.append(dict(donor_id=donor, gene_id=gid, annotation_gene_id=normalize(gid),
                    model=args.model, chrom=gene.chrom, strand=gene.strand, tss=gene.tss,
                    window_start=start, window_end=end, window_size=end-start,
                    gene_within_input=int(start <= gene.gene_start and gene.gene_end <= end),
                    reference_n_bases=sum(b not in 'ACGT' for b in ref),
                    h1_sha256=hashlib.sha256(h1.encode()).hexdigest(),
                    h2_sha256=hashlib.sha256(h2.encode()).hexdigest(), fasta_path=name, **stats))
        write_table(out / 'sequences.tsv', rows, list(rows[0]) if rows else ['donor_id', 'gene_id'])
        write_table(out / 'excluded.tsv', excluded, ['donor_id', 'gene_id', 'model', 'reason', 'detail'])
        meta.update(status='complete', pairs=len(rows), excluded_pairs=len(excluded))
    except Exception as exc:
        meta.update(status='failed', error=str(exc))
        raise
    finally:
        run_path.write_text(json.dumps(meta, indent=2) + '\n')
    print(f'Prepared {len(rows)} H1/H2 pairs in {out}')
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ('keys', 'gtf', 'fasta', 'wgs-cache', 'out'):
        p.add_argument('--' + name, required=True)
    p.add_argument('--model', choices=['alphagenome', 'borzoi', 'enformer'], required=True)
    p.add_argument('--ag-max-tier', type=int, choices=[131072, 524288, 1048576])
    p.add_argument('--strip-gene-version', action='store_true')
    p.add_argument('--shard-index', type=int, default=0)
    p.add_argument('--shard-count', type=int, default=1)
    run(p.parse_args())


if __name__ == '__main__':
    main()
