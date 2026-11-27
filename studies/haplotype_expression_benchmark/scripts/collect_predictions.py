#!/usr/bin/env python3
"""Concatenate completed prediction shards of one model into a single long table.

Usage: python scripts/collect_predictions.py --root /path/to/hapbench_runs --prefixes ag_small ag_big \
         --out /path/predictions_alphagenome.tsv.gz
Only shards whose run.json status is complete are read; incomplete or missing shards are listed in
the summary (never silently dropped). (sample_id, gene_id) must be unique across shards.
"""
import argparse
import json
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True)
    ap.add_argument('--prefixes', nargs='+', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    root = Path(a.root)
    parts, status = [], {}
    for p in a.prefixes:
        for keys in sorted((root / 'keys_r1').glob(f'{p}_*.tsv')):
            i = keys.stem.rsplit('_', 1)[1]
            rj = root / f'pred_{p}' / f'shard_{i}' / 'run.json'
            st = json.loads(rj.read_text())['status'] if rj.exists() else 'not_started'
            status.setdefault(p, {}).setdefault(st, []).append(i)
            if st == 'complete':
                parts.append(pd.read_csv(rj.parent / 'predictions_long.tsv', sep='\t', low_memory=False))
    df = pd.concat(parts, ignore_index=True)
    if df.duplicated(['sample_id', 'gene_id']).any():
        raise SystemExit('duplicate sample_id x gene_id across shards')
    if df.prediction_run_id.dropna().nunique() > 1:
        raise SystemExit(f'mixed prediction_run_id: {df.prediction_run_id.dropna().unique()}')
    df.to_csv(a.out, sep='\t', index=False)
    summary = {'rows': len(df), 'status_counts': df.status.value_counts().to_dict(),
               'samples': int(df.sample_id.nunique()), 'shards': {p: {k: len(v) for k, v in s.items()} for p, s in status.items()},
               'incomplete_shards': {p: {k: v for k, v in s.items() if k != 'complete'} for p, s in status.items()},
               'prediction_run_id': df.prediction_run_id.dropna().unique().tolist()}
    Path(a.out + '.summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({k: summary[k] for k in ('rows', 'status_counts', 'samples', 'shards')}, indent=1))


if __name__ == '__main__':
    main()
