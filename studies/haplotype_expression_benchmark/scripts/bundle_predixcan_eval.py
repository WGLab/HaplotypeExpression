#!/usr/bin/env python3
"""Bundle LA labels + PrediXcan predictions + total-expression counts for local evaluation.

Usage: python scripts/bundle_predixcan_eval.py --labels-run runs/n53 --manifest data/private/pilot_manifest_n53.tsv \
         --predixcan runs/predixcan_full_combined.tsv --out runs/eval_bundle_NEW
Controlled-access derived data: the output stays on server storage; never commit it.
"""
import argparse
import hashlib
import json
from pathlib import Path

import pandas as pd


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--labels-run', required=True)
    ap.add_argument('--manifest', required=True)
    ap.add_argument('--predixcan', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    run = Path(a.labels_run)
    man = pd.read_csv(a.manifest, sep='\t')[['sample_id', 'donor_id', 'tissue', 'la_commit', 'la_run_dir']]
    lab = pd.read_csv(run / 'qc' / 'blockmerged_labels.tsv', sep='\t')
    cnt = pd.read_csv(run / 'qc' / 'all_reads_gene_counts.tsv', sep='\t')
    pdx = pd.read_csv(a.predixcan, sep='\t')
    pdx = pdx[pdx.sample_id.isin(man.sample_id)]
    if set(lab.sample_id) != set(man.sample_id) or set(cnt.sample_id) != set(man.sample_id):
        raise SystemExit('labels / counts / manifest sample sets differ')
    if lab.duplicated(['sample_id', 'gene_id']).any() or pdx.duplicated(['sample_id', 'gene_id']).any():
        raise SystemExit('duplicate sample_id x gene_id rows')
    man.to_csv(out / 'samples.tsv', sep='\t', index=False)
    lab.to_csv(out / 'la_labels.tsv', sep='\t', index=False)
    cnt.to_csv(out / 'total_counts.tsv', sep='\t', index=False)
    pdx.drop(columns=['cause'], errors='ignore').to_csv(out / 'predixcan_predictions.tsv', sep='\t', index=False)
    for f in ('gene_tissue_donor_counts.tsv', 'gene_coverage.tsv', 'coverage_distribution.tsv'):
        (out / f).write_bytes((run / 'coverage' / f).read_bytes())
    elig = lab[lab.eligible == 1][['sample_id', 'gene_id']]
    j = elig.merge(pdx[['sample_id', 'gene_id', 'qc_status']], on=['sample_id', 'gene_id'], how='left')
    summary = {'samples': int(man.sample_id.nunique()), 'donors': int(man.donor_id.nunique()),
               'tissues': int(man.tissue.nunique()), 'label_rows': len(lab), 'eligible_label_rows': len(elig),
               'predixcan_rows': len(pdx), 'eligible_rows_with_complete_predixcan': int((j.qc_status == 'complete').sum()),
               'eligible_rows_without_predixcan_key': int(j.qc_status.isna().sum())}
    files = {p.name: sha(p) for p in sorted(out.glob('*.tsv'))}
    (out / 'manifest.json').write_text(json.dumps({'summary': summary, 'sha256': files,
                                                    'sources': vars(a)}, indent=2) + '\n')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
