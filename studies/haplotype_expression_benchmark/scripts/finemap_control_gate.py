#!/usr/bin/env python3
"""Reproduction gate for the Fig2 ablation: unedited control predictions vs the stored BEFORE predictions.

Matches on sample_id, gene_id, tissue, model. Passes (exit 0) only if every control key has a prediction, statuses
agree, and the max relative difference of raw H1/H2 (ok rows) is <= --tol. Writes control_drift.tsv / gate.json.
A failure exits 1 so dependent full-inference jobs (afterok) never start.
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--control-root', required=True)
    ap.add_argument('--prior', nargs='+', required=True)
    ap.add_argument('--tol', type=float, default=1e-3)
    a = ap.parse_args()
    root = Path(a.control_root)
    new = pd.concat([pd.read_csv(f, sep='\t') for f in root.glob('pred_*/shard_*/predictions_long.tsv')], ignore_index=True)
    keys = pd.concat([pd.read_csv(f, sep='\t') for f in root.glob('keys_r1/*.tsv')], ignore_index=True)
    prior = pd.concat([pd.read_csv(p, sep='\t', low_memory=False) for p in a.prior], ignore_index=True)
    prior = prior.drop_duplicates(['sample_id', 'gene_id', 'tissue', 'model'])
    k = ['sample_id', 'gene_id', 'tissue', 'model']
    m = new[k + ['status', 'prediction_H1', 'prediction_H2']].merge(prior[k + ['status', 'prediction_H1', 'prediction_H2']], on=k,
                                                                     how='left', suffixes=('_control', '_stored'))
    ok = m[(m.status_control == 'ok') & (m.status_stored == 'ok')].copy()
    for h in ('H1', 'H2'):
        ok[f'rel_diff_{h}'] = (ok[f'prediction_{h}_control'] - ok[f'prediction_{h}_stored']).abs() / ok[f'prediction_{h}_stored'].abs().clip(lower=1e-9)
    m = m.merge(ok[k + ['rel_diff_H1', 'rel_diff_H2']], on=k, how='left')
    m.to_csv(root / 'control_drift.tsv', sep='\t', index=False)
    res = {}
    for model, x in m.groupby('model'):
        res[model] = dict(keys=int(len(x)), stored_missing=int(x.status_stored.isna().sum()), status_equal=int((x.status_control == x.status_stored).sum()),
                          both_ok=int(x.rel_diff_H1.notna().sum()), max_rel_diff=float(np.nanmax(x[['rel_diff_H1', 'rel_diff_H2']].to_numpy())) if x.rel_diff_H1.notna().any() else None,
                          median_rel_diff=float(np.nanmedian(x[['rel_diff_H1', 'rel_diff_H2']].to_numpy())) if x.rel_diff_H1.notna().any() else None)
    passed = (len(new) == len(keys) and all(r['stored_missing'] == 0 and r['status_equal'] == r['keys'] and r['max_rel_diff'] is not None
                                            and r['max_rel_diff'] <= a.tol for r in res.values()) and len(res) == 3)
    out = dict(tol=a.tol, control_keys=len(keys), control_predictions=len(new), per_model=res, passed=passed)
    (root / 'gate.json').write_text(json.dumps(out, indent=1) + '\n')
    print(json.dumps(out, indent=1))
    sys.exit(0 if passed else 1)


if __name__ == '__main__':
    main()
