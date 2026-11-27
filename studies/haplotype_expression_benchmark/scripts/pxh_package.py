#!/usr/bin/env python3
"""Package the donor-held-out elastic-net baseline (SERVER_TASK_PREDIXCAN_HELDOUT.md) from the fit chunks.

Same bundle layout and prediction_run_id rule as the Fig2 priority stage (run_id = sha256 of [pxh_fit.py sha,
pxh_genotypes.py sha, heldout_donors.tsv sha] [:16]). Fits keep the chunk column `cv_r2` renamed
`cv_r2_INVALID_do_not_use` (wrong denominator) and add `cv_r2_vs_null` = 1 - cv_mse / cv_mse_null.
Coverage is exact or the script raises: every job (gene/tissue) has one fit row, every key one prediction row.
"""
import argparse
import glob
import hashlib
import json
import shutil
from pathlib import Path

import pandas as pd

KEY = ['sample_id', 'donor_id', 'gene_id', 'tissue']
PCOLS = KEY[:2] + ['gene_id', 'tissue', 'model', 'S_H1', 'S_H2', 'predicted_average', 'predicted_contrast', 'qc_status',
                   'prediction_run_id']


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--run', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--stages', nargs='+', default=['priority', 'rest'])
    a = ap.parse_args()
    H, S = Path(a.run), Path(a.out)
    S.mkdir(parents=True, exist_ok=False)
    chunks = sorted(d for st in a.stages for d in glob.glob(f'{H}/fits/{st}_*'))
    missing_done = [d for d in chunks if not Path(d, 'done.json').exists()]
    if missing_done:
        raise SystemExit(f'{len(missing_done)} chunks without done.json, e.g. {missing_done[:3]}')
    F = pd.concat([pd.read_csv(f'{d}/fits.tsv', sep='\t') for d in chunks], ignore_index=True)
    P = pd.concat([pd.read_csv(f'{d}/predictions.tsv.gz', sep='\t') for d in chunks], ignore_index=True)
    W = pd.concat([w for d in chunks if (w := pd.read_csv(f'{d}/weights.tsv.gz', sep='\t')).shape[1] > 1], ignore_index=True)
    J = pd.concat([pd.read_csv(H / f'jobs_{st}.tsv', sep='\t') for st in a.stages], ignore_index=True)
    K = pd.read_csv(H / 'keys.tsv', sep='\t')
    # exact coverage
    if F.duplicated(['gene_id', 'tissue']).any():
        raise SystemExit('duplicate fit rows')
    jf = J.merge(F[['gene_id', 'tissue']], how='left', indicator=True)
    if len(F) != len(J) or (jf._merge != 'both').any():
        raise SystemExit(f'fits {len(F)} vs jobs {len(J)}; jobs without fit {(jf._merge != "both").sum()}')
    if P.duplicated(KEY).any():
        raise SystemExit('duplicate prediction rows')
    Kj = K.merge(J, on=['gene_id', 'tissue'])
    kp = Kj.merge(P[KEY], how='left', indicator=True)
    if (kp._merge != 'both').any() or len(P) != len(Kj):
        raise SystemExit(f'keys of fitted jobs {len(Kj)} vs predictions {len(P)}; keys without row {(kp._merge != "both").sum()}')
    code = {p: sha(f'scripts/{p}') for p in ['pxh_fit.py', 'pxh_genotypes.py', 'pxh_checks.py']}
    run_id = hashlib.sha256(json.dumps([code['pxh_fit.py'], code['pxh_genotypes.py'], sha('config/predixcan_heldout/heldout_donors.tsv')]).encode()).hexdigest()[:16]
    P['prediction_run_id'] = run_id
    P = P[PCOLS]
    F['cv_r2_vs_null'] = 1 - F.cv_mse / F.cv_mse_null
    F = F.rename(columns={'cv_r2': 'cv_r2_INVALID_do_not_use'})
    T = pd.read_csv('config/finemap_ablation/targets.tsv', sep='\t')
    m = T.merge(P, on=KEY, how='left')
    cov = dict(fig2_targets=len(T), with_prediction_row=int(m.qc_status.notna().sum()),
               status=m.qc_status.fillna('missing').str.split(':').str[0].value_counts().to_dict(),
               all_keys=len(K), keys_of_fitted_jobs=len(Kj), keys_with_row=int((kp._merge == 'both').sum()))
    P.to_csv(S / 'predictions.tsv.gz', sep='\t', index=False)
    F.to_csv(S / 'fits.tsv.gz', sep='\t', index=False)
    W.drop(columns=['site_index']).to_csv(S / 'weights_raw_alt.tsv.gz', sep='\t', index=False)
    (S / 'tissues').mkdir()
    for f in glob.glob(f'{H}/tissues/*.json') + glob.glob(f'{H}/tissues/*.train_roster.tsv'):
        shutil.copy(f, S / 'tissues')
    (S / 'checks').mkdir()
    for i in range(6):
        shutil.copy(f'{H}/checks/{i}/pilot_checks.json', S / 'checks' / f'pilot_checks_{i}.json')
    for f in ['geno/donors.json', 'geno/donors.tsv', 'job_ids.tsv', 'raw/sha256sums.txt']:
        shutil.copy(H / f, S / Path(f).name)
    for f in ['pxh_fit.py', 'pxh_genotypes.py', 'pxh_checks.py', 'pxh_package.py']:
        shutil.copy(f'scripts/{f}', S / f)
    ok = F[F.status == 'ok']
    summ = dict(prediction_run_id=run_id, code_sha256=code, stages=a.stages, chunks=len(chunks), fits=len(F),
                fit_status=F.status.value_counts().to_dict(),
                converged_all=bool(F.converged_inner.fillna(True).all() and F.converged_final.fillna(True).all()),
                not_converged=dict(inner=int((F.converged_inner == False).sum()), final=int((F.converged_final == False).sum())),  # noqa: E712
                cv_r2_vs_null_ok_quantiles=ok.cv_r2_vs_null.quantile([.1, .25, .5, .75, .9]).round(4).to_dict(),
                n_nonzero_median_ok=float(ok.n_nonzero.median()), n_train_range=[int(F.n_train.min()), int(F.n_train.max())],
                fits_per_tissue=F.groupby('tissue').status.value_counts().unstack(fill_value=0).to_dict(orient='index'),
                predictions=len(P), prediction_status=P.qc_status.value_counts().to_dict(), weights_rows=len(W), coverage=cov)
    (S / 'summary.json').write_text(json.dumps(summ, indent=1, default=str) + '\n')
    print(json.dumps(summ, indent=1, default=str))


if __name__ == '__main__':
    main()
