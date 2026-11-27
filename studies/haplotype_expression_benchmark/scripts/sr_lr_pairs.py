#!/usr/bin/env python3
"""C. LR donor x gene x tissue table left-joined with matched SR phASER counts -> sr_lr_allelic_pairs.tsv.

Usage: python scripts/sr_lr_pairs.py --labels runs/n53/qc/blockmerged_labels.tsv --manifest data/private/pilot_manifest_n53.tsv \
         --match runs/sr_lr/match/sr_sample_match.tsv --phase-dir runs/sr_lr/phase \
         --phaser runs/sr_lr/raw/phASER_WASP_GTEx_v8_matrix.gw_phased.txt.gz --out runs/sr_lr/pairs

LR base rows = every label row (all LA genes, eligible or not); SR never adds or removes rows.
lr_n_total / lr_n_phasable_all come from the adapter gene summary (LA n_reads and hapA+hapB,
which include block 0 / unoriented phasable reads); lr_n_oriented = n_H1 + n_H2 after block-wise
WGS orientation. SR counts are phASER WASP gw_phased haplotype counts (deduplicated reads summed
over the gene's phased variants); no SR total is available, so no SR fraction is reported.
"""
import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hapbench.sr_lr import classify_orientation, contrast, orient_sr, parse_ab
from hapbench.tables import digest, new_output, read_table, write_table

FIELDS = ['donor_id', 'gene_id', 'tissue', 'lr_sample_id', 'sr_sample_id', 'match_level',
          'lr_n_total', 'lr_n_phasable_all', 'lr_n_oriented', 'lr_phasable_frac', 'lr_oriented_frac',
          'lr_n_H1', 'lr_n_H2', 'lr_contrast', 'lr_qc',
          'sr_gene', 'sr_n_A', 'sr_n_B', 'sr_n_H1', 'sr_n_H2', 'sr_n_informative', 'sr_contrast', 'sr_qc',
          'sr_phase_status', 'sr_phase_n_anchors', 'sr_phase_agreement', 'missing_reason']


def fnum(x):
    return None if x in ('', None) else float(x)


def sr_gene_index(phaser):
    """Unversioned ENSG -> versioned phASER gene; ambiguous unversioned IDs are rejected."""
    index, ambiguous, par_y = {}, set(), 0
    with gzip.open(phaser, 'rt') as h:
        h.readline()
        for line in h:
            name = line.split('\t', 2)[1]
            if name.endswith('_PAR_Y'):
                par_y += 1
                continue
            base = name.split('.')[0]
            if base in index and index[base] != name:
                ambiguous.add(base)
            index[base] = name
    for b in ambiguous:
        index.pop(b)
    return index, ambiguous, par_y


def main():
    ap = argparse.ArgumentParser()
    for k in ('labels', 'manifest', 'match', 'phase_dir', 'phaser', 'out'):
        ap.add_argument('--' + k.replace('_', '-'), dest=k, required=True)
    ap.add_argument('--min-agreement', type=float, default=0.9)
    a = ap.parse_args()
    out = new_output(a.out)

    match = {r['lr_sample_id']: r for r in read_table(a.match)}
    man = {r['sample_id']: r for r in read_table(a.manifest)}
    labels = list(read_table(a.labels))
    lr_samples = sorted({r['sample_id'] for r in labels})
    if set(lr_samples) - set(match):
        raise ValueError('label samples absent from sr_sample_match')

    # LR all-gene and all-phasable counts from the adapter gene summaries.
    lr_counts = {}
    for s in lr_samples:
        for r in read_table(man[s]['summary_path']):
            lr_counts[s, r['gene_id']] = (float(r['n_total']), float(r['n_clusA']) + float(r['n_clusB']))

    # SR counts for the matched samples only.
    gene_index, ambiguous, par_y = sr_gene_index(a.phaser)
    sr_cols = {m['sr_sample_id'] for m in match.values() if m['sr_sample_id']}
    sr = {}
    with gzip.open(a.phaser, 'rt') as h:
        header = h.readline().rstrip('\n').split('\t')
        pos = {c: i for i, c in enumerate(header) if c in sr_cols}
        if set(pos) != sr_cols:
            raise ValueError('matched SR samples missing from phASER matrix')
        for line in h:
            f = line.rstrip('\n').split('\t')
            for c, i in pos.items():
                sr[c, f[1]] = parse_ab(f[i])

    phase = {}
    for p in sorted(Path(a.phase_dir).glob('chr*.tsv')):
        for r in read_table(p):
            if r['sr_gene'] != '__chrom_total__':
                phase[r['donor_id'], r['sr_gene']] = (int(r['n_same']), int(r['n_flip']))

    rows, n_bad_order = [], 0
    for lab in labels:
        s, g = lab['sample_id'], lab['gene_id']
        m = match[s]
        tot, ph = lr_counts[s, g]
        h1, h2 = fnum(lab['n_H1']), fnum(lab['n_H2'])
        if h1 is not None and float(lab['kept_phasable']) == 0:  # no oriented block: merge_blocks wrote 0, not missing
            h1 = h2 = None
        oriented = h1 + h2 if h1 is not None else 0.0
        if not (-1e-6 <= oriented <= ph + 1e-6 and ph <= tot + 1e-6):
            n_bad_order += 1
        row = dict(donor_id=lab['donor_id'], gene_id=g, tissue=lab['tissue'], lr_sample_id=s,
                   sr_sample_id=m['sr_sample_id'], match_level=m['match_level'],
                   lr_n_total=tot, lr_n_phasable_all=ph, lr_n_oriented=oriented,
                   lr_phasable_frac=ph / tot if tot > 0 else '', lr_oriented_frac=oriented / tot if tot > 0 else '',
                   lr_n_H1='' if h1 is None else h1, lr_n_H2='' if h2 is None else h2,
                   lr_contrast='' if h1 is None else contrast(h1, h2),
                   lr_qc='eligible' if lab['eligible'] == '1' else ('unoriented' if h1 is None else 'low_oriented_depth'))
        reasons = [] if tot > 0 else ['lr_zero_total']
        sr_fields = dict(sr_gene='', sr_n_A='', sr_n_B='', sr_n_H1='', sr_n_H2='', sr_n_informative='',
                         sr_contrast='', sr_qc='', sr_phase_status='', sr_phase_n_anchors='', sr_phase_agreement='')
        if not m['sr_sample_id']:
            sr_fields['sr_qc'] = m['match_level']
            reasons.append('sr_' + m['match_level'])
        elif g in ambiguous:
            sr_fields['sr_qc'] = 'ambiguous_gene_id'
            reasons.append('sr_ambiguous_gene_id')
        elif g not in gene_index:
            sr_fields['sr_qc'] = 'gene_not_in_sr'
            reasons.append('sr_gene_not_in_matrix')
        else:
            name = gene_index[g]
            na, nb = sr[m['sr_sample_id'], name]
            ns, nf = phase.get((lab['donor_id'], name), (0, 0))
            status, n_anchor, agree = classify_orientation(ns, nf, a.min_agreement)
            sh1, sh2 = orient_sr(na, nb, status)
            sr_fields.update(sr_gene=name, sr_n_A=na, sr_n_B=nb, sr_n_informative=na + nb,
                             sr_phase_status=status, sr_phase_n_anchors=n_anchor,
                             sr_phase_agreement='' if agree is None else agree)
            if na + nb == 0:
                sr_fields['sr_qc'] = 'zero_informative'
                reasons.append('sr_zero_informative')
            elif sh1 is None:
                sr_fields['sr_qc'] = f'phase_{status}'
                reasons.append(f'sr_phase_{status}')
            else:
                sr_fields.update(sr_n_H1=sh1, sr_n_H2=sh2, sr_contrast=contrast(sh1, sh2), sr_qc='ok')
        row.update(sr_fields, missing_reason=';'.join(reasons))
        rows.append(row)
    if len(rows) != len(labels) or len({(r['lr_sample_id'], r['gene_id']) for r in rows}) != len(rows):
        raise ValueError('left join changed the LR row set')
    if n_bad_order:
        raise ValueError(f'{n_bad_order} rows violate 0 <= oriented <= phasable_all <= total')
    write_table(out / 'sr_lr_allelic_pairs.tsv', rows, FIELDS)
    summary = {'lr_rows': len(rows), 'sr_ok_rows': sum(r['sr_qc'] == 'ok' for r in rows),
               'sr_ambiguous_gene_ids': len(ambiguous), 'sr_par_y_skipped': par_y,
               'min_agreement': a.min_agreement,
               'inputs': {k: {'path': str(Path(getattr(a, k)).resolve()), 'sha256': digest(getattr(a, k))}
                          for k in ('labels', 'manifest', 'match', 'phaser')}}
    (out / 'run.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: summary[k] for k in ('lr_rows', 'sr_ok_rows', 'sr_ambiguous_gene_ids', 'sr_par_y_skipped')}))


if __name__ == '__main__':
    main()
