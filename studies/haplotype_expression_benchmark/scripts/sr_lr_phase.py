#!/usr/bin/env python3
"""B. Per donor x phASER gene: v8 population phase (phASER gw_phased frame) vs current v9 WGS H1.

For one chromosome, stream the v9 and v8 phased VCFs for the matched donors; an anchor is a
biallelic SNV (single record at the position in both VCFs, same REF/ALT) that is a phased het
in both. Agreement = v8 haplotype 1 carries the same allele as v9 H1. Anchors inside each phASER
gene interval are counted; classification happens downstream (hapbench.sr_lr.classify_orientation).
Allelic counts are never read here.

Limitation: phASER also read-back phased variants; those per-sample phased genotypes are on
dbGaP/AnVIL only and are not used. Anchors come from the population-phased v8 VCF and cover
the gene span, not specifically the variants phASER counted.
"""
import argparse
import bisect
import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hapbench.tables import read_table, write_table


def phased_hets(vcf_path, chrom, donors):
    """{donor: {pos1: (ref, alt, h1_is_alt)}} for single-record biallelic SNV phased hets."""
    import pysam
    vcf = pysam.VariantFile(vcf_path)
    vcf.subset_samples(donors)
    out = {d: {} for d in donors}
    seen, multi = set(), set()
    for r in vcf.fetch(chrom):
        if r.pos in seen:
            multi.add(r.pos)
        seen.add(r.pos)
        if len(r.alts) != 1 or len(r.ref) != 1 or len(r.alts[0]) != 1:
            continue
        for d in donors:
            s = r.samples[d]
            gt = s['GT']
            if gt is None or None in gt or len(gt) != 2 or gt[0] == gt[1] or not s.phased:
                continue
            out[d][r.pos] = (r.ref, r.alts[0], gt[0] == 1)
    for d in donors:
        for p in multi:
            out[d].pop(p, None)
    return out, len(multi)


def main():
    ap = argparse.ArgumentParser()
    for k in ('match', 'phaser', 'v8_vcf', 'v9_vcf', 'chrom', 'out'):
        ap.add_argument('--' + k.replace('_', '-'), dest=k, required=True)
    a = ap.parse_args()
    out = Path(a.out)
    if out.exists():
        raise SystemExit(f'{out} exists')
    import pysam
    match = [r for r in read_table(a.match) if r['sr_sample_id']]
    v8_samples = set(pysam.VariantFile(a.v8_vcf).header.samples)
    v9_samples = set(pysam.VariantFile(a.v9_vcf).header.samples)
    donors = sorted({r['donor_id'] for r in match})
    absent = [d for d in donors if d not in v8_samples or d not in v9_samples]
    if absent:
        raise ValueError(f'matched donors missing from a VCF: {absent}')
    genes = []
    with gzip.open(a.phaser, 'rt') as h:
        h.readline()
        for line in h:
            c, name, start, stop = line.split('\t', 4)[:4]
            if c == a.chrom:
                genes.append((name, int(start), int(stop)))
    v9, v9_multi = phased_hets(a.v9_vcf, a.chrom, donors)
    v8, v8_multi = phased_hets(a.v8_vcf, a.chrom, donors)
    rows = []
    for d in donors:
        same_pos, flip_pos, allele_diff = [], [], 0
        for p, (ref, alt, h1) in v8[d].items():
            w = v9[d].get(p)
            if w is None:
                continue
            if (w[0], w[1]) != (ref, alt):
                allele_diff += 1
                continue
            (same_pos if w[2] == h1 else flip_pos).append(p)
        same_pos.sort()
        flip_pos.sort()
        for name, start, stop in genes:  # phASER start/stop; anchors with start <= pos1 <= stop
            ns = bisect.bisect_right(same_pos, stop) - bisect.bisect_left(same_pos, start)
            nf = bisect.bisect_right(flip_pos, stop) - bisect.bisect_left(flip_pos, start)
            rows.append(dict(donor_id=d, chrom=a.chrom, sr_gene=name, start=start, stop=stop,
                             n_same=ns, n_flip=nf))
        rows.append(dict(donor_id=d, chrom=a.chrom, sr_gene='__chrom_total__', start='', stop='',
                         n_same=len(same_pos), n_flip=len(flip_pos)))
    write_table(out, rows)
    Path(str(out) + '.json').write_text(json.dumps({'chrom': a.chrom, 'donors': len(donors), 'genes': len(genes),
                                                    'v8_multi_positions': v8_multi, 'v9_multi_positions': v9_multi},
                                                   indent=2) + '\n')
    print(a.chrom, 'done', len(rows))


if __name__ == '__main__':
    main()
