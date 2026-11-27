#!/usr/bin/env python3
"""Merge the GPU reference single-variant predictions of matched high-PIP targets and background controls
(SERVER_TASK_FINEMAP_CONTROLS.md CURRENT AUTHORIZATION).

All queries (targets, controls, same-run duplicates) were predicted in ONE shard per model on the same H100 route.
log2fc = log2((prediction_ALT + 1e-6) / (prediction_REF + 1e-6)) (ALT/REF oriented; control_log2fc for controls).
Reproducibility audit:
  duplicates : dup_<id> vs <id> in the same run (REF and ALT relative difference)
  shared REF : identical REF sequence + tissue predicted for different queries (relative spread of prediction_REF)
  device     : target log2fc on this GPU route vs the completed CPU reference arm (reported only; targets and controls
               are compared within this GPU route)
Fixed config (checkpoint, code, tracks, GTF, readout, units) asserted equal to the stored collected tables' config.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

EPS = 1e-6
PREFIX_MODEL = {'enformer': 'enformer', 'borzoi': 'borzoi', 'ag_small': 'alphagenome'}


def read(path):
    with open(path) as f:
        d = pd.DataFrame(list(csv.DictReader(f, delimiter='\t')), dtype=object)
    for c in ('prediction_H1', 'prediction_H2'):
        d[c] = np.array([float(v) if v != '' else np.nan for v in d[c]], dtype=float)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--root', required=True, help='gpu build root (seq_*/pred_*/sequence_audit.tsv)')
    ap.add_argument('--queries', required=True)
    ap.add_argument('--cpu-reference', required=True, help='reference_variant_predictions.tsv of the CPU reference arm')
    ap.add_argument('--stored-summary', nargs='+', required=True, help='collected predictions .summary.json per model')
    ap.add_argument('--out', required=True)
    ap.add_argument('--prefixes', nargs='+', default=list(PREFIX_MODEL), help='subset for an interim return (each must be complete)')
    a = ap.parse_args()
    pm = {p: PREFIX_MODEL[p] for p in a.prefixes}
    root, out = Path(a.root), Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    fixed = {}
    for sp in a.stored_summary:
        m = Path(sp).name.split('_')[1].split('.')[0]
        fixed[m] = json.loads(Path(sp).read_text())['fixed_config']
    Q = pd.read_csv(a.queries, sep='\t', dtype=str)
    SA = pd.read_csv(root / 'sequence_audit.tsv', sep='\t', dtype=str)
    parts, prov = [], {}
    for p, model in pm.items():
        rj = json.loads((root / f'pred_{p}' / 'shard_000' / 'run.json').read_text())
        if rj['status'] != 'complete':
            raise SystemExit(f'{p}: not complete')
        bad = [k for k in fixed[model] if json.dumps(rj.get(k), sort_keys=True, default=str) != json.dumps(fixed[model][k], sort_keys=True, default=str)]
        if bad:
            raise SystemExit(f'{p}: fixed config differs from stored predictions in {bad}')
        prov[model] = {k: rj.get(k) for k in ('prediction_run_id', 'device', 'checkpoint', 'code_sha256', 'readout_id', 'track_map_sha256',
                                              'seconds_per_pair_mean', 'peak_gpu_mem_gb', 'swap_check_max_rel_diff')}
        d = read(root / f'pred_{p}' / 'shard_000' / 'predictions_long.tsv').assign(model=model)
        parts.append(d)
    P = pd.concat(parts, ignore_index=True)
    P = P.rename(columns={'donor_id': 'query_id', 'prediction_H1': 'prediction_REF', 'prediction_H2': 'prediction_ALT', 'status': 'pred_status'})
    x = Q.rename(columns={'reference_query_id': 'query_id'}).merge(SA.rename(columns={'reference_query_id': 'query_id'})
                                                                  [['query_id', 'model', 'window_start', 'window_end', 'tss', 'ref_sha256', 'alt_sha256', 'n_changed', 'status']],
                                                                  on='query_id', how='left', validate='one_to_many')
    x = x[x.model.isin(pm.values())]
    x = x.merge(P[['query_id', 'gene_id', 'tissue', 'model', 'prediction_REF', 'prediction_ALT', 'pred_status', 'prediction_run_id']],
                on=['query_id', 'gene_id', 'tissue', 'model'], how='left', validate='one_to_one')
    if len(x) != len(pm) * len(Q):
        raise SystemExit(f'{len(x)} rows != {len(pm)} x {len(Q)} queries')
    x['status'] = np.where(x.status != 'built', x.status, np.where(x.pred_status == 'ok', 'ok', 'pred_' + x.pred_status.fillna('missing')))
    x['log2fc'] = np.log2((x.prediction_ALT + EPS) / (x.prediction_REF + EPS))
    x.loc[x.status != 'ok', 'log2fc'] = np.nan
    x['epsilon'] = EPS
    x['device'] = x.model.map(lambda m: prov[m]['device'])
    x['checkpoint'] = x.model.map(lambda m: prov[m]['checkpoint'])
    x['code_sha256'] = x.model.map(lambda m: prov[m]['code_sha256'])
    # duplicates
    dup = x[x.role.str.startswith('duplicate')].copy()
    dup['orig'] = dup.query_id.str.replace('dup_', '', n=1)
    dd = dup.merge(x[['query_id', 'model', 'prediction_REF', 'prediction_ALT']].rename(columns={'query_id': 'orig'}), on=['orig', 'model'], suffixes=('', '_orig'))
    dd['rel_REF'] = (dd.prediction_REF - dd.prediction_REF_orig).abs() / dd.prediction_REF_orig.abs().clip(lower=1e-9)
    dd['rel_ALT'] = (dd.prediction_ALT - dd.prediction_ALT_orig).abs() / dd.prediction_ALT_orig.abs().clip(lower=1e-9)
    dd.to_csv(out / 'duplicate_reproducibility.tsv', sep='\t', index=False)
    # shared REF
    g = x[x.status == 'ok'].groupby(['model', 'ref_sha256', 'tissue']).prediction_REF
    spread = ((g.max() - g.min()) / g.min().abs().clip(lower=1e-9))[g.size() > 1]
    # device comparison for targets
    C = pd.read_csv(a.cpu_reference, sep='\t', dtype={'reference_query_id': str})
    t = x[x.role == 'target'].merge(C[['reference_query_id', 'model', 'reference_log2fc']].rename(columns={'reference_query_id': 'query_id'}), on=['query_id', 'model'])
    t['gpu_minus_cpu'] = t.log2fc - t.reference_log2fc
    t[['query_id', 'model', 'log2fc', 'reference_log2fc', 'gpu_minus_cpu']].to_csv(out / 'target_gpu_vs_cpu.tsv', sep='\t', index=False)
    cols = ['query_id', 'role', 'model', 'gene_id', 'tissue', 'variant_id', 'chrom', 'pos1', 'ref', 'alt', 'window_start', 'window_end', 'tss',
            'prediction_REF', 'prediction_ALT', 'log2fc', 'epsilon', 'status', 'ref_sha256', 'alt_sha256', 'n_changed', 'prediction_run_id', 'device',
            'checkpoint', 'code_sha256']
    x[cols].to_csv(out / 'target_and_control_reference_predictions.tsv.gz', sep='\t', index=False)
    ok = x.status == 'ok'
    summ = dict(rows=len(x), queries=len(Q), roles=Q.role.value_counts().to_dict(), status=x.status.value_counts().to_dict(),
                duplicates=dict(n=len(dd), max_rel_REF=dd.groupby('model').rel_REF.max().to_dict(), max_rel_ALT=dd.groupby('model').rel_ALT.max().to_dict(),
                                exactly_equal_fraction=float(((dd.rel_REF == 0) & (dd.rel_ALT == 0)).mean())),
                shared_ref=dict(groups=int(len(spread)), max_rel_spread=spread.groupby(level=0).max().to_dict(),
                                exactly_equal_fraction=(spread == 0).groupby(level=0).mean().to_dict()),
                target_gpu_vs_cpu_abs_log2fc_diff=t.groupby('model').gpu_minus_cpu.apply(lambda v: v.abs().describe(percentiles=[.5, .99]).to_dict()).unstack().to_dict(orient='index'),
                abs_log2fc_median=x[ok].assign(a=lambda d: d.log2fc.abs()).groupby(['model', 'role']).a.median().unstack().to_dict(orient='index'),
                provenance=prov)
    (out / 'merge_summary.json').write_text(json.dumps(summ, indent=1, default=str) + '\n')
    print(json.dumps(summ, indent=1, default=str))


if __name__ == '__main__':
    main()
