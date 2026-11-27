#!/usr/bin/env python3
"""Merge the device-matched CPU route of the Fig2 ablation and the reference-background arm.

Ablation (one row per target x model, 970 x 3): BEFORE and AFTER are both the CPU predictions of this route
(finemap_cpu_reshard.py), so delta_contrast carries no CPU-vs-GPU drift. The stored (GPU) BEFORE predictions are
kept alongside (prediction_H*_before_stored, contrast_before_stored) to report device drift on all rows.
  contrast = log2((H1 + 1e-6) / (H2 + 1e-6))   (same epsilon/transform as the benchmark Dhat)
  delta_contrast = contrast_before - contrast_after
  genetics_aligned_removed_effect = genetic_direction * delta_contrast
  abs_contrast_reduction = |contrast_before| - |contrast_after|
Reference background (one row per query x model, 769 x 3): H1 = REF window, H2 = same window with only the SNV set
to ALT (checked against sequence_audit hashes); reference_log2fc = log2((ALT + 1e-6) / (REF + 1e-6)).
Every shard must be complete and its fixed config (checkpoint, weights, code, track map, GTF, readout, units) equal to
the stored collected tables' config; raises otherwise.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
import pandas as pd

EPS = 1e-6
PREFIX_MODEL = {'enformer': 'enformer', 'borzoi': 'borzoi', 'ag_small': 'alphagenome'}
KEY = ['sample_id', 'donor_id', 'gene_id', 'tissue']


def contrast(h1, h2):
    return np.log2((h1 + EPS) / (h2 + EPS))


def read_pred(path):
    # stdlib csv + explicit float(): pandas 2.3.3 read_csv (C and python engines) segfaults reproducibly on the
    # well-formed pred_borzoi/shard_018 file of the CPU ablation root on compute nodes (type inference step)
    with open(path) as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    d = pd.DataFrame(rows, dtype=object)
    for c in ('prediction_H1', 'prediction_H2'):
        d[c] = np.array([float(v) if v != '' else np.nan for v in d[c]], dtype=float)
    d = d.replace({'': np.nan})
    return d


def load(root, prefix, fixed_ref):
    parts, ids, devices = [], set(), set()
    keys = sorted((root / 'keys_r1').glob(f'{prefix}_[0-9]*.tsv'))
    for k in keys:
        i = k.stem.rsplit('_', 1)[1]
        rj = root / f'pred_{prefix}' / f'shard_{i}' / 'run.json'
        meta = json.loads(rj.read_text())
        if meta['status'] != 'complete':
            raise SystemExit(f'{rj}: not complete')
        fx = {f: meta.get(f) for f in fixed_ref}
        if json.dumps(fx, sort_keys=True, default=str) != json.dumps(fixed_ref, sort_keys=True, default=str):
            raise SystemExit(f'{rj}: fixed config differs from the stored predictions')
        devices.add(meta['device'])
        ids.add(meta['prediction_run_id'])
        d = read_pred(rj.parent / 'predictions_long.tsv')
        n = len(pd.read_csv(k, sep='\t'))
        if len(d) != n:
            raise SystemExit(f'{rj}: {len(d)} rows for {n} keys')
        parts.append(d)
    df = pd.concat(parts, ignore_index=True)
    if df.duplicated(KEY).any():
        raise SystemExit(f'{root} {prefix}: duplicate keys')
    return df, dict(shards=len(keys), devices=sorted(devices), prediction_run_ids=len(ids))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--abl-src', required=True, help='original ablation build root (edit_audit.tsv, control/)')
    ap.add_argument('--abl', required=True, help='CPU ablation root')
    ap.add_argument('--refbg-src', required=True, help='reference-background build root (sequence_audit.tsv)')
    ap.add_argument('--refbg', required=True, help='CPU reference-background root')
    ap.add_argument('--prior', nargs='+', required=True, help='stored prediction tables (with .summary.json)')
    ap.add_argument('--config-dir', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    fixed = {}
    for p in a.prior:
        s = json.loads(Path(p + '.summary.json').read_text()) if Path(p + '.summary.json').exists() else None
        if s and 'fixed_config' in s:
            m = Path(p).name.split('_')[1].split('.')[0]
            if m in fixed and fixed[m] != s['fixed_config']:
                raise SystemExit(f'stored fixed configs differ for {m}')
            fixed[m] = s['fixed_config']
    if set(fixed) != {'enformer', 'borzoi', 'alphagenome'}:
        raise SystemExit(f'fixed configs found for {sorted(fixed)} only')
    prior = pd.concat([pd.read_csv(p, sep='\t', low_memory=False, usecols=KEY + ['model', 'status', 'prediction_H1', 'prediction_H2']) for p in a.prior],
                      ignore_index=True).drop_duplicates(KEY + ['model'])
    cfg = Path(a.config_dir)
    T = pd.read_csv(cfg / 'targets.tsv', sep='\t')
    audit = pd.read_csv(Path(a.abl_src) / 'edit_audit.tsv', sep='\t')
    abl, refbg, prov = Path(a.abl), Path(a.refbg), {}
    rows = []
    for p, model in PREFIX_MODEL.items():
        after, prov[f'after_{p}'] = load(abl, p, fixed[model])
        before, prov[f'before_{p}'] = load(abl, f'before_{p}', fixed[model])
        x = T[KEY + ['genetic_direction', model]].rename(columns={model: 'contrast_before_target_table'}).assign(model=model)
        x = x.merge(audit[audit.model == model][KEY + ['status', 'n_edited_snvs', 'n_changed_H1', 'n_changed_H2']].rename(columns={'status': 'edit_status'}),
                    on=KEY, how='left')
        b = before[KEY + ['prediction_H1', 'prediction_H2', 'status']].rename(columns={'prediction_H1': 'prediction_H1_before', 'prediction_H2': 'prediction_H2_before', 'status': 'status_before'})
        f = after[KEY + ['prediction_H1', 'prediction_H2', 'status', 'prediction_run_id']].rename(columns={'prediction_H1': 'prediction_H1_after', 'prediction_H2': 'prediction_H2_after', 'status': 'status_after', 'prediction_run_id': 'prediction_run_id_after'})
        s = prior[prior.model == model][KEY + ['prediction_H1', 'prediction_H2', 'status']].rename(columns={'prediction_H1': 'prediction_H1_before_stored', 'prediction_H2': 'prediction_H2_before_stored', 'status': 'status_before_stored'})
        x = x.merge(b, on=KEY, how='left').merge(f, on=KEY, how='left').merge(s, on=KEY, how='left')
        rows.append(x)
    R = pd.concat(rows, ignore_index=True)
    R['contrast_before'] = contrast(R.prediction_H1_before, R.prediction_H2_before)
    R['contrast_after'] = contrast(R.prediction_H1_after, R.prediction_H2_after)
    R['contrast_before_stored'] = contrast(R.prediction_H1_before_stored, R.prediction_H2_before_stored)
    R['delta_contrast'] = R.contrast_before - R.contrast_after
    R['genetics_aligned_removed_effect'] = R.genetic_direction * R.delta_contrast
    R['abs_contrast_reduction'] = R.contrast_before.abs() - R.contrast_after.abs()
    R['device_drift_contrast'] = R.contrast_before - R.contrast_before_stored
    st = np.where(R.edit_status.ne('edited'), R.edit_status.fillna('no_edit_audit_row'),
                  np.where(R.status_before.ne('ok'), 'before_' + R.status_before.fillna('missing'),
                           np.where(R.status_after.ne('ok'), 'after_' + R.status_after.fillna('missing'), 'ok')))
    R['status'] = st
    R['device'] = 'cpu (before and after, same route)'
    ok = R.status == 'ok'
    for c in ['contrast_before', 'contrast_after', 'delta_contrast', 'genetics_aligned_removed_effect', 'abs_contrast_reduction']:
        R.loc[~ok, c] = np.nan
    cols = KEY + ['model', 'prediction_H1_before', 'prediction_H2_before', 'prediction_H1_after', 'prediction_H2_after', 'contrast_before',
                  'contrast_after', 'delta_contrast', 'genetic_direction', 'genetics_aligned_removed_effect', 'abs_contrast_reduction',
                  'n_edited_snvs', 'n_changed_H1', 'n_changed_H2', 'status', 'prediction_H1_before_stored', 'prediction_H2_before_stored',
                  'contrast_before_stored', 'contrast_before_target_table', 'device_drift_contrast', 'status_before', 'status_after',
                  'status_before_stored', 'prediction_run_id_after', 'device']
    R[cols].to_csv(out / 'ablation_predictions.tsv', sep='\t', index=False)
    # stored-before reconstruction of the frozen target-table contrasts (checks the transform)
    tab = (R.contrast_before_stored - R.contrast_before_target_table).abs()
    summ = dict(rows=len(R), expected=len(T) * 3, status=R.status.value_counts().to_dict(),
                target_table_contrast_reproduced_from_stored_max_abs_diff=float(tab.max()),
                device_drift_contrast_abs=R.loc[ok, 'device_drift_contrast'].abs().describe(percentiles=[.5, .9, .99]).to_dict(),
                abs_delta_contrast=R.loc[ok].groupby('model').delta_contrast.apply(lambda v: v.abs().describe(percentiles=[.1, .5, .9]).to_dict()).unstack().to_dict(orient='index'),
                genetics_aligned_removed_effect=R.loc[ok].groupby('model').genetics_aligned_removed_effect.agg(['mean', 'median', lambda v: float((v > 0).mean())]).rename(columns={'<lambda_0>': 'frac_positive'}).to_dict(orient='index'),
                drift_vs_effect=R.loc[ok].groupby('model').apply(lambda g: float((g.delta_contrast.abs() > g.device_drift_contrast.abs().max()).mean())).rename('frac_abs_delta_gt_max_device_drift').to_dict(),
                provenance=prov)
    if len(R) != len(T) * 3:
        raise SystemExit(f'{len(R)} rows != {len(T) * 3}')
    # reference background
    V = pd.read_csv(cfg / 'reference_variants.tsv', sep='\t')
    SA = pd.read_csv(Path(a.refbg_src) / 'sequence_audit.tsv', sep='\t')
    rr = []
    for p, model in PREFIX_MODEL.items():
        d, prov[f'refbg_{p}'] = load(refbg, p, fixed[model])
        seqs = pd.concat([pd.read_csv(f, sep='\t') for f in sorted((refbg / f'seq_{p}').glob('shard_*/sequences.tsv'))], ignore_index=True)
        sa = SA[SA.model == model].merge(seqs[['donor_id', 'gene_id', 'h1_sha256', 'h2_sha256']].rename(columns={'donor_id': 'reference_query_id'}),
                                         on=['reference_query_id', 'gene_id'], how='left')
        if not ((sa.ref_sha256 == sa.h1_sha256) & (sa.alt_sha256 == sa.h2_sha256)).all():
            raise SystemExit(f'{model}: H1/H2 are not REF/ALT for every query')
        x = sa.merge(d[['donor_id', 'gene_id', 'tissue', 'prediction_H1', 'prediction_H2', 'status', 'reason', 'prediction_run_id']]
                     .rename(columns={'donor_id': 'reference_query_id', 'prediction_H1': 'prediction_REF', 'prediction_H2': 'prediction_ALT', 'status': 'pred_status'}),
                     on=['reference_query_id', 'gene_id', 'tissue'], how='left')
        x['config_id'] = json.dumps(fixed[model]['checkpoint']) + ' code ' + fixed[model]['code_sha256'][:12]
        rr.append(x)
    Q = pd.concat(rr, ignore_index=True)
    Q['reference_log2fc'] = np.log2((Q.prediction_ALT + EPS) / (Q.prediction_REF + EPS))
    Q['epsilon'] = EPS
    Q['status'] = np.where(Q.status.ne('built'), Q.status, np.where(Q.pred_status.eq('ok'), 'ok', 'pred_' + Q.pred_status.fillna('missing')))
    Q.loc[Q.status != 'ok', 'reference_log2fc'] = np.nan
    qcols = ['reference_query_id', 'gene_id', 'tissue', 'variant_id', 'model', 'chrom', 'pos1', 'ref', 'alt', 'window_start', 'window_end', 'tss',
             'prediction_REF', 'prediction_ALT', 'reference_log2fc', 'epsilon', 'config_id', 'prediction_run_id', 'status', 'ref_sha256', 'alt_sha256', 'n_changed']
    Q[qcols].rename(columns={'ref': 'REF', 'alt': 'ALT'}).to_csv(out / 'reference_variant_predictions.tsv', sep='\t', index=False)
    if len(Q) != len(V) * 3:
        raise SystemExit(f'reference rows {len(Q)} != {len(V) * 3}')
    # shared-REF reproducibility: identical REF sequence + tissue predicted in different queries / shards / nodes
    g = Q[Q.status == 'ok'].groupby(['model', 'ref_sha256', 'tissue']).prediction_REF
    spread = (g.max() - g.min()) / g.min().abs().clip(lower=1e-9)
    multi = g.size() > 1
    summ['reference'] = dict(rows=len(Q), status=Q.status.value_counts().to_dict(),
                             shared_ref_groups=int(multi.sum()),
                             shared_ref_max_rel_spread=spread[multi].groupby(level=0).max().to_dict(),
                             shared_ref_groups_exactly_equal=(spread[multi] == 0).groupby(level=0).mean().to_dict())
    summ['provenance'] = prov
    (out / 'merge_summary.json').write_text(json.dumps(summ, indent=1, default=str) + '\n')
    print(json.dumps(summ, indent=1, default=str))


if __name__ == '__main__':
    main()
