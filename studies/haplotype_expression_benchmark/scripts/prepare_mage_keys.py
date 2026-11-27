#!/usr/bin/env python3
"""Create frozen full/pilot/sharded MAGE inference keys after the phase audit.

Input is a normalized TSV, one donor-gene row, produced by the server adapter.
Columns: donor_id, sample_id, gene_id, n_H1, n_H2, total_cpm,
phase_status, phase_evidence. phase_status must be wgs_aligned for inclusion.
Counts alone do not establish phase; phase_evidence references an audited source.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path


def digest(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        while chunk := f.read(1024*1024):
            h.update(chunk)
    return h.hexdigest()


def rank(value):
    return hashlib.sha256(('MAGE-20261013:'+value).encode()).hexdigest()


def write(path, rows, columns):
    with open(path, 'w') as f:
        writer = csv.DictWriter(f, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def run(a):
    if a.shards < 1 or a.min_donors < 2 or a.min_depth < 1:
        raise ValueError('Invalid thresholds')
    evidence = Path(a.phase_audit)
    if not evidence.is_file() or not evidence.stat().st_size:
        raise ValueError('A nonempty phase audit report is required')
    out = Path(a.out)
    if out.exists():
        raise FileExistsError(out)
    opener = gzip.open if a.labels.endswith('.gz') else open
    seen, sample_by_donor, donor_by_sample = set(), {}, {}
    eligible, excluded = [], []
    # Provisional exclusion of swapped sources, plus the GM12878 training donor.
    excluded_donors = {'HG00237', 'NA11919', 'NA12878'}
    with opener(a.labels, 'rt') as f:
        reader = csv.DictReader(f, delimiter='\t')
        required = {'donor_id','sample_id','gene_id','n_H1','n_H2','total_cpm',
                    'phase_status','phase_evidence'}
        if required-set(reader.fieldnames or []):
            raise ValueError(f'Missing columns: {required-set(reader.fieldnames or [])}')
        for r in reader:
            donor, sample, gene = r['donor_id'], r['sample_id'], r['gene_id']
            if not donor or not sample or not gene:
                raise ValueError('Empty key')
            if (donor,gene) in seen:
                raise ValueError(f'Duplicate donor-gene: {donor}, {gene}')
            seen.add((donor,gene))
            if sample_by_donor.setdefault(donor,sample) != sample or donor_by_sample.setdefault(sample,donor) != donor:
                raise ValueError('Require one frozen RNA library/measurement per donor')
            h1, h2, cpm = map(float,(r['n_H1'],r['n_H2'],r['total_cpm']))
            if any(not math.isfinite(x) or x < 0 for x in (h1,h2,cpm)) or not h1.is_integer() or not h2.is_integer():
                raise ValueError(f'Invalid counts/CPM: {donor}, {gene}')
            reason = ('excluded_donor' if donor in excluded_donors else
                      'phase_unverified' if r['phase_status'] != 'wgs_aligned' or not r['phase_evidence'].strip() else
                      'allelic_depth' if h1+h2 < a.min_depth else '')
            r['tissue'] = 'MAGE_LCL'
            if reason:
                excluded.append(dict(r,reason=reason))
            else:
                eligible.append(r)
    n = Counter(r['gene_id'] for r in eligible)
    kept = []
    for r in eligible:
        if n[r['gene_id']] < a.min_donors:
            excluded.append(dict(r,reason='insufficient_donors'))
        else:
            kept.append(r)
    if not kept:
        raise ValueError('No eligible keys; inspect inputs/phase audit, do not relax based on model results')
    kept.sort(key=lambda r:(r['donor_id'],r['gene_id']))
    donors = sorted({r['donor_id'] for r in kept}, key=rank)
    pilot_donors = set(donors[:8])
    pilot_candidates = {r['gene_id'] for r in kept if r['donor_id'] in pilot_donors}
    pilot_genes = set(sorted(pilot_candidates,key=rank)[:64])
    pilot = [r for r in kept if r['donor_id'] in pilot_donors and r['gene_id'] in pilot_genes]
    out.mkdir(parents=True)
    columns = ['donor_id','gene_id','sample_id','tissue']
    write(out/'keys.tsv', kept, columns)
    write(out/'pilot_keys.tsv', pilot, columns)
    write(out/'labels.tsv', kept, columns+['n_H1','n_H2','total_cpm','phase_status','phase_evidence'])
    write(out/'excluded.tsv', excluded, columns+['reason'])
    write(out/'gene_counts.tsv',[dict(gene_id=g,n_donors=count) for g,count in sorted(n.items())],['gene_id','n_donors'])
    (out/'shards').mkdir()
    for i in range(a.shards):
        write(out/'shards'/f'keys_{i:04d}.tsv',kept[i::a.shards],columns)
    (out/'manifest.json').write_text(json.dumps(dict(arguments=vars(a),
        labels_sha256=digest(a.labels),phase_audit_sha256=digest(a.phase_audit),
        keys_sha256=digest(out/'keys.tsv'),n_keys=len(kept),n_donors=len(donors),
        n_genes=len({r['gene_id'] for r in kept}),n_pilot_keys=len(pilot),
        exclusions=dict(Counter(r['reason'] for r in excluded)),
        selection='depth/phase/donor availability only; no imbalance or prediction filter'),indent=2)+'\n')
    print((out/'manifest.json').read_text())


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--labels',required=True)
    p.add_argument('--phase-audit',required=True)
    p.add_argument('--out',required=True)
    p.add_argument('--min-depth',type=int,default=20)
    p.add_argument('--min-donors',type=int,default=20)
    p.add_argument('--shards',type=int,default=100)
    run(p.parse_args())
