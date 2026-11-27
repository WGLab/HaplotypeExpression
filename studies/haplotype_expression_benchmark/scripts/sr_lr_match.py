#!/usr/bin/env python3
"""A. Match roster54 LR samples to GTEx v8 phASER SR samples -> sr_sample_match.tsv.

Usage: python scripts/sr_lr_match.py --roster ../../refs/gtex_lalight_ROSTER_54.tsv \
         --phaser runs/sr_lr/raw/phASER_WASP_GTEx_v8_matrix.gw_phased.txt.gz \
         --attributes runs/sr_lr/raw/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt --out runs/sr_lr/match
"""
import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from hapbench.sr_lr import match_sample, specimen_key
from hapbench.tables import digest, new_output, read_table, write_table


def main():
    ap = argparse.ArgumentParser()
    for k in ('roster', 'phaser', 'attributes', 'out'):
        ap.add_argument('--' + k, required=True)
    a = ap.parse_args()
    with gzip.open(a.phaser, 'rt') as h:
        cols = h.readline().rstrip('\n').split('\t')
    if cols[:4] != ['#contig', 'name', 'start', 'stop']:
        raise ValueError(f'unexpected phASER header {cols[:4]}')
    sr_ids = cols[4:]
    attrs = {}
    with open(a.attributes, newline='') as h:
        for r in csv.DictReader(h, delimiter='\t'):
            attrs[r['SAMPID']] = r
    missing = [s for s in sr_ids if s not in attrs]
    if missing:
        raise ValueError(f'{len(missing)} phASER samples lack v8 attributes, e.g. {missing[:3]}')
    sr = {s: attrs[s]['SMTSD'] for s in sr_ids}
    out = new_output(a.out)
    rows = []
    for r in read_table(a.roster, ('tissue', 'sample_id', 'donor')):
        sid, level, reason = match_sample(r['sample_id'], r['donor'], r['tissue'], sr)
        at = attrs.get(sid, {})
        rows.append(dict(donor_id=r['donor'], tissue=r['tissue'], lr_sample_id=r['sample_id'],
                         lr_specimen=specimen_key(r['sample_id']), lr_aliquot=r['sample_id'].split('-SM-')[1],
                         sr_sample_id=sid, sr_specimen=specimen_key(sid) if sid else '',
                         sr_aliquot=sid.split('-SM-')[1] if sid else '', sr_smtsd=at.get('SMTSD', ''),
                         sr_smafrze=at.get('SMAFRZE', ''), sr_rin=at.get('SMRIN', ''),
                         match_level=level, selection_reason=reason))
    if len({r['lr_sample_id'] for r in rows}) != len(rows):
        raise ValueError('duplicate LR samples in roster')
    picked = [r['sr_sample_id'] for r in rows if r['sr_sample_id']]
    if len(picked) != len(set(picked)):
        raise ValueError('one SR sample matched to several LR samples')
    write_table(out / 'sr_sample_match.tsv', rows)
    counts = {}
    for r in rows:
        counts[r['match_level']] = counts.get(r['match_level'], 0) + 1
    (out / 'run.json').write_text(json.dumps({'counts': counts, 'n_sr_samples': len(sr_ids), 'inputs': {
        k: {'path': str(Path(getattr(a, k)).resolve()), 'sha256': digest(getattr(a, k))}
        for k in ('roster', 'phaser', 'attributes')}}, indent=2) + '\n')
    print(counts)


if __name__ == '__main__':
    main()
