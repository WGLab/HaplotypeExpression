#!/usr/bin/env python3
"""Donor-held-out cis elastic-net baseline (PrediXcan-style), SERVER_TASK_PREDIXCAN_HELDOUT.

  tissue : per-tissue pack — one RNASEQ sample per train_pool donor (predeclared: SMAFRZE == RNASEQ, then highest SMRIN,
           then SAMPID), outcome log2(1 + TPM) for the tissue's job genes, raw covariates, inner 5-fold donor folds
           (seed 20261013), and ancestry PCs learned separately in every partition (each inner-fold training set and the
           full training set) from a thinned genotype panel with partition-internal MAF >= 0.05; held-out-fold / test donors
           are only projected. Held-out roster donors never enter (asserted).
  fit    : chunk of gene/tissue jobs. Per job: SNVs within +/- 1 Mb of the annotation TSS. For every inner fold and then the
           full training set, ALL learned preprocessing is fitted on that partition's training donors only: covariate mean
           imputation + one-hot levels, OLS residualisation of the outcome on [1, covariates, PCs], SNV call rate >= 0.95,
           MAF >= 0.01, nonzero variance, mean imputation of missing dosages, standardisation. Elastic net l1_ratio 0.5 on
           100 log-spaced fractions (1 .. 1e-4) of the partition's own alpha_max; fraction chosen by mean validation MSE.
           Final weights refitted on the full training set. beta_raw = beta_scaled / sd_train.
           Held-out haplotype scores S_H1/S_H2 = sum(beta_raw * ALT_on_H); every nonzero-weight site must be explicitly
           phased, otherwise status incomplete. S_H1 + S_H2 is checked against the diploid genetic predictor.
"""
import os
import argparse
import gzip
import json
import re
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

SEED = 20261013
N_FOLDS = 5
L1 = 0.5
N_ALPHA = 100
MIN_TRAIN = 50
CHUNK = 10      # alphas per warm-started path segment
PATIENCE = 20   # stop the inner-CV path once mean validation MSE has not improved for this many alphas
WINDOW = 1_000_000
N_PC = 5
GTF = os.environ.get('HAPBENCH_GTF', 'genes.gtf')
MODEL_ID = 'predixcan_heldout'


def norm(s):
    return re.sub(r'[^a-z0-9]', '', s.lower())


def tss_table(genes):
    out = {}
    with open(GTF) as h:
        for line in h:
            if line.startswith('#'):
                continue
            f = line.split('\t', 9)
            if f[2] != 'gene':
                continue
            g = re.search(r'gene_id "([^"]+)"', f[8])[1].split('.')[0]
            if g in genes:
                if g in out:
                    raise ValueError(f'ambiguous gene {g}')
                out[g] = (f[0], int(f[3]) if f[6] == '+' else int(f[4]))  # 1-based TSS
    return out


def load_chrom(geno, chrom):
    d = Path(geno) / chrom
    sites = pd.read_csv(d / 'sites.tsv.gz', sep='\t')
    return sites, np.load(d / 'dosage.npy', mmap_mode='r'), np.load(d / 'hap.npy', mmap_mode='r')


# ---------------------------------------------------------------- tissue packs
def panel_sites(geno, chroms, spacing=50_000):
    out = []
    for c in chroms:
        s = pd.read_csv(Path(geno) / c / 'sites.tsv.gz', sep='\t', usecols=['pos1'])
        b = s.pos1 // spacing
        first = ~b.duplicated()
        out.append((c, np.flatnonzero(first.to_numpy())))
    return out


def pca_fit(G, n=N_PC):
    """G: donors x sites dosage (no missing handling outside). Fit on rows given; returns mean, sd, loadings."""
    G = G.astype(float)
    miss = G < 0
    G[miss] = np.nan
    mu = np.nanmean(G, axis=0)
    maf = np.minimum(mu / 2, 1 - mu / 2)
    keep = (maf >= 0.05) & (np.isnan(G).mean(axis=0) <= 0.05)
    X = np.where(np.isnan(G[:, keep]), mu[keep], G[:, keep])
    sd = X.std(axis=0)
    keep2 = sd > 0
    X = (X[:, keep2] - mu[keep][keep2]) / sd[keep2]
    _, _, vt = np.linalg.svd(X, full_matrices=False)
    return dict(keep=keep, keep2=keep2, mu=mu[keep][keep2], sd=sd[keep2], V=vt[:n].T)


def pca_project(G, p):
    G = G.astype(float)[:, p['keep']][:, p['keep2']]
    G = np.where(G < 0, p['mu'], G)
    return ((G - p['mu']) / p['sd']) @ p['V']


def tissue(a):
    out = Path(a.out) / 'tissues'
    out.mkdir(parents=True, exist_ok=True)
    D = pd.read_csv(Path(a.geno) / 'donors.tsv', sep='\t')
    held = set(pd.read_csv(a.heldout, sep='\t').donor_id)
    assert set(D.donor_id[D.role == 'heldout']) == held & set(D.donor_id)
    jobs = pd.read_csv(a.jobs, sep='\t')
    S = pd.read_csv(a.attributes, sep='\t', dtype=str, usecols=['SAMPID', 'SMTSD', 'SMAFRZE', 'SMRIN', 'SMTSISCH', 'SMNABTCHT', 'SMCENTER'])
    tm = {norm(t): t for t in pd.read_csv(a.tissue_map, sep='\t').tissue}
    S['tissue'] = S.SMTSD.fillna('').map(lambda x: tm.get(norm(x)))
    S = S[(S.tissue == a.tissue) & (S.SMAFRZE == 'RNASEQ')].copy()
    S['donor_id'] = S.SAMPID.str.split('-').str[:2].str.join('-')
    S['rin'] = pd.to_numeric(S.SMRIN, errors='coerce')
    S = S.sort_values(['donor_id', 'rin', 'SAMPID'], ascending=[True, False, True])
    n_dup = int(S.donor_id.duplicated().sum())
    S = S.drop_duplicates('donor_id')
    pool = set(D.donor_id[D.role == 'train_pool'])
    S = S[S.donor_id.isin(pool)].sort_values('donor_id').reset_index(drop=True)
    assert not set(S.donor_id) & held, 'held-out donor in training'
    P = pd.read_csv(a.phenotypes, sep='\t', dtype=str).set_index('SUBJID')
    age = P.AGE.reindex(S.donor_id).str.split('-').map(lambda x: (float(x[0]) + float(x[1])) / 2 if isinstance(x, list) else np.nan)
    cov = pd.DataFrame({'sex': pd.to_numeric(P.SEX.reindex(S.donor_id), errors='coerce').to_numpy(), 'age': age.to_numpy(),
                        'rin': S.rin.to_numpy(), 'ischemic_time': pd.to_numeric(S.SMTSISCH, errors='coerce').to_numpy(),
                        'na_batch_type': S.SMNABTCHT.fillna('NA').to_numpy(), 'center': S.SMCENTER.fillna('NA').to_numpy()})
    genes = sorted(set(jobs[jobs.tissue == a.tissue].gene_id))
    with gzip.open(a.tpm, 'rt') as h:
        h.readline(); h.readline()
        cols = h.readline().rstrip('\n').split('\t')
    missing = set(S.SAMPID) - set(cols)
    S = S[~S.SAMPID.isin(missing)].reset_index(drop=True) if missing else S
    T = pd.read_csv(a.tpm, sep='\t', skiprows=2, usecols=['Name'] + S.SAMPID.tolist(), index_col='Name')
    # unversion; keep the PAR_Y suffix so chrY PAR copies do not collapse onto the chrX gene (as hapbench.sr_totals)
    T.index = [g.split('.', 1)[0] + ('_PAR_Y' if g.endswith('_PAR_Y') else '') for g in T.index]
    dup = set(T.index[T.index.duplicated()])
    if dup & set(genes):
        raise ValueError(f'ambiguous unversioned job genes in TPM: {sorted(dup & set(genes))[:5]}')
    T = T[~T.index.isin(dup)]
    Y = np.log2(1 + T.reindex(genes)[S.SAMPID].to_numpy(float))
    rng = np.random.default_rng(SEED)
    folds = np.empty(len(S), int)
    folds[rng.permutation(len(S))] = np.arange(len(S)) % N_FOLDS
    # ancestry PCs per partition
    D2 = D.reset_index(drop=True)
    col = D2.reset_index().set_index('donor_id')['index']
    tr_idx = col.reindex(S.donor_id).to_numpy()
    te_idx = col.reindex(D2.donor_id[D2.role == 'heldout']).to_numpy()
    chroms = [c.strip() for c in open(a.chroms) if c.strip()]
    panel = panel_sites(a.geno, chroms)
    Gp = np.vstack([np.asarray(np.load(Path(a.geno) / c / 'dosage.npy', mmap_mode='r')[i]) for c, i in panel]).T  # donors x panel sites
    pcs = {}
    for f in list(range(N_FOLDS)) + ['full']:
        tr = np.flatnonzero(folds != f) if f != 'full' else np.arange(len(S))
        p = pca_fit(Gp[tr_idx[tr]])
        pcs[f] = dict(train_all=pca_project(Gp[tr_idx], p), test=pca_project(Gp[te_idx], p), n_sites=int(p['keep2'].sum()))
    np.savez_compressed(out / f'{a.tissue}.npz', Y=Y, genes=np.array(genes), donors=S.donor_id.to_numpy(), samples=S.SAMPID.to_numpy(),
                        folds=folds, cov=cov.to_numpy(dtype=object), cov_names=np.array(cov.columns),
                        geno_rows=tr_idx, test_rows=te_idx, test_donors=D2.donor_id[D2.role == 'heldout'].to_numpy(),
                        **{f'pc_{f}_train': v['train_all'] for f, v in pcs.items()}, **{f'pc_{f}_test': v['test'] for f, v in pcs.items()},
                        allow_pickle=True)
    s = dict(tissue=a.tissue, n_train_donors=len(S), dropped_duplicate_samples=n_dup, samples_missing_in_tpm=len(missing), genes=len(genes),
             genes_absent_tpm=int(np.isnan(Y).all(axis=1).sum()), pca_panel_sites={str(f): v['n_sites'] for f, v in pcs.items()},
             heldout_overlap=0, fold_sizes=np.bincount(folds).tolist())
    (out / f'{a.tissue}.json').write_text(json.dumps(s, indent=1) + '\n')
    S[['SAMPID', 'donor_id']].assign(fold=folds).to_csv(out / f'{a.tissue}.train_roster.tsv', sep='\t', index=False)
    print(s)


# ---------------------------------------------------------------- fitting
def design(cov, train, pcs_train_rows):
    """Covariate matrix learned on `train` rows: numeric mean-imputed, categorical one-hot of training levels."""
    num = cov[:, :4].astype(float)
    mu = np.nanmean(num[train], axis=0)
    mu = np.where(np.isnan(mu), 0, mu)
    num = np.where(np.isnan(num), mu, num)
    cats = []
    for j in (4, 5):
        lv = sorted(set(cov[train, j]))[1:]  # drop the first training level
        cats.append(np.column_stack([cov[:, j] == v for v in lv]).astype(float) if lv else np.zeros((len(cov), 0)))
    X = np.column_stack([np.ones(len(cov)), num] + cats + [pcs_train_rows])
    return X


def residualise(y, X, train):
    b, *_ = np.linalg.lstsq(X[train], y[train], rcond=None)
    return y - X @ b


def snp_prep(G, train):
    g = G[train].astype(float)
    g[g < 0] = np.nan
    call = 1 - np.isnan(g).mean(axis=0)
    mu = np.nanmean(g, axis=0)
    maf = np.minimum(mu / 2, 1 - mu / 2)
    keep = (call >= 0.95) & (maf >= 0.01)
    gi = np.where(np.isnan(g), mu, g)
    sd = gi.std(axis=0)
    keep &= sd > 0
    counts = dict(call_rate_fail=int((call < 0.95).sum()), maf_fail=int(((call >= 0.95) & (maf < 0.01)).sum()),
                  zero_variance=int(((call >= 0.95) & (maf >= 0.01) & ~(sd > 0)).sum()))
    return keep, np.where(np.isnan(mu), 0, mu), np.where(sd > 0, sd, 1), counts


def standardise(G, rows, keep, mu, sd):
    g = G[rows][:, keep].astype(float)
    g = np.where(g < 0, mu[keep], g)
    return (g - mu[keep]) / sd[keep]


def alpha_max(X, y):
    return np.abs(X.T @ y).max() / (len(y) * L1) if X.shape[1] else 0.0


def segment(X, y, alphas, coef_init=None, max_iter=10000):
    """Warm-started elastic-net path over `alphas`; retried with 10x iterations on non-convergence."""
    from sklearn.exceptions import ConvergenceWarning
    from sklearn.linear_model import enet_path
    if X.shape[1] == 0 or alphas[0] == 0:
        return np.zeros((X.shape[1], len(alphas))), True
    for it in (max_iter, max_iter * 10):
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter('always', ConvergenceWarning)
            _, coefs, _ = enet_path(X, y, l1_ratio=L1, alphas=alphas, max_iter=it, tol=1e-4, coef_init=coef_init)
        conv = not any(issubclass(x.category, ConvergenceWarning) for x in w)
        if conv:
            break
    return coefs, conv


def path(X, y, fracs, max_iter=10000):
    """Full path over fracs * alpha_max(X, y) (used by the pilot checks)."""
    amax = alpha_max(X, y)
    if amax == 0:
        return np.zeros((X.shape[1], len(fracs))), np.zeros(len(fracs)), True, 0.0
    coefs, conv = segment(X, y, amax * fracs, max_iter=max_iter)
    return coefs, None, conv, amax


def fit_job(gene, tissue_name, pack, chrom_cache, tss, geno_dir):
    Y, genes = pack['Y'], list(pack['genes'])
    res = dict(gene_id=gene, tissue=tissue_name, n_train=0, status='')
    if gene not in genes:
        res['status'] = 'gene_not_in_tissue_pack'
        return res, None
    y_all = Y[genes.index(gene)]
    if gene not in tss:
        res['status'] = 'gene_absent_gtf'
        return res, None
    chrom, t = tss[gene]
    if chrom not in chrom_cache:
        try:
            chrom_cache[chrom] = load_chrom(geno_dir, chrom)
        except FileNotFoundError:
            res['status'] = f'no_genotypes_{chrom}'
            return res, None
    sites, dos, hap = chrom_cache[chrom]
    lo, hi = np.searchsorted(sites.pos1.to_numpy(), [t - WINDOW, t + WINDOW + 1])
    ok = ~np.isnan(y_all)
    res.update(chrom=chrom, tss1=t, n_candidate_snvs=int(hi - lo))
    rows = pack['geno_rows'][ok]
    y = y_all[ok]
    cov = pack['cov'][ok]
    folds = pack['folds'][ok]
    n = len(y)
    res['n_train'] = n
    if np.isnan(y_all).all():
        res['status'] = 'gene_absent_expression'
        return res, None
    if n < MIN_TRAIN:
        res['status'] = 'insufficient_training'
        return res, None
    G = np.asarray(dos[lo:hi][:, rows]).T  # donors x snvs
    fracs = np.logspace(0, -4, N_ALPHA)
    mse = np.full((N_FOLDS, N_ALPHA), np.nan)
    conv_all = True
    state = []
    for f in range(N_FOLDS):
        tr, va = folds != f, folds == f
        Xc = design(cov, tr, pack[f'pc_{f}_train'][ok])
        r = residualise(y, Xc, tr)
        keep, mu, sd, _ = snp_prep(G, tr)
        Xt, Xv = standardise(G, np.flatnonzero(tr), keep, mu, sd), standardise(G, np.flatnonzero(va), keep, mu, sd)
        rt = r[tr] - r[tr].mean()
        state.append([Xt, Xv, rt, r[va], r[tr].mean(), alpha_max(Xt, rt), None])
    done = 0
    while done < N_ALPHA:  # warm-started segments; stop once the mean validation MSE minimum is PATIENCE alphas behind
        end = min(done + CHUNK, N_ALPHA)
        for f, (Xt, Xv, rt, rv, m, amax_f, last) in enumerate(state):
            coefs, conv = segment(Xt, rt, amax_f * fracs[done:end], coef_init=last)
            conv_all &= conv
            state[f][6] = coefs[:, -1].copy()
            mse[f, done:end] = ((rv[:, None] - (Xv @ coefs + m)) ** 2).mean(axis=0)
        done = end
        cvm = mse[:, :done].mean(axis=0)
        if done - 1 - int(np.argmin(cvm)) >= PATIENCE:
            break
    del state
    cvm = mse[:, :done].mean(axis=0)
    k = int(np.argmin(cvm))
    full = np.ones(n, bool)
    Xc = design(cov, full, pack['pc_full_train'][ok])
    r = residualise(y, Xc, full)
    keep, mu, sd, fcounts = snp_prep(G, full)
    Xt = standardise(G, np.arange(n), keep, mu, sd)
    intercept = float(r.mean())
    amax = alpha_max(Xt, r - intercept)
    coefs, conv = segment(Xt, r - intercept, amax * fracs[:k + 1])  # warm path down to the chosen fraction only
    coefs = coefs[:, [-1]] if coefs.shape[1] else np.zeros((Xt.shape[1], 1))
    k_col = 0
    beta = coefs[:, k_col]
    nz = np.flatnonzero(beta)
    idx = np.flatnonzero(keep)[nz]
    beta_raw = beta[nz] / sd[keep][nz]
    s = sites.iloc[lo:hi].iloc[idx]
    W = pd.DataFrame(dict(gene_id=gene, tissue=tissue_name, chrom=chrom, pos1=s.pos1.to_numpy(), ref=s.ref.to_numpy(), alt=s.alt.to_numpy(),
                          beta_raw=beta_raw, beta_scaled=beta[nz], train_mean=mu[keep][nz], train_sd=sd[keep][nz], site_index=lo + idx))
    # inner-CV diagnostic r2 at the chosen fraction (not used for exclusion)
    res.update(status='ok' if len(nz) else 'zero_model', n_snvs_after_filters=int(keep.sum()), **{f'excluded_{k_}': v for k_, v in fcounts.items()},
               n_nonzero=int(len(nz)), chosen_fraction=float(fracs[k]), chosen_alpha=float(amax * fracs[k]), alpha_max=float(amax),
               chosen_at_path_endpoint=bool(k in (0, N_ALPHA - 1)), cv_path_alphas_evaluated=int(done), cv_mse=float(cvm[k]), cv_mse_null=float(cvm[0]),
               cv_r2=float(1 - cvm[k] / np.var(r)), converged_inner=bool(conv_all), converged_final=bool(conv),
               intercept_residual_scale=intercept, centering_constant=float(-(beta_raw * mu[keep][nz]).sum()))
    return res, W


def predict(res, W, pack, chrom_cache, keys):
    """Held-out haplotype scores for this gene/tissue's keys."""
    out = []
    tdon = list(pack['test_donors'])
    for _, k in keys.iterrows():
        row = dict(sample_id=k.sample_id, donor_id=k.donor_id, gene_id=k.gene_id, tissue=k.tissue, model=MODEL_ID,
                   S_H1=np.nan, S_H2=np.nan, predicted_average=np.nan, predicted_contrast=np.nan)
        if res['status'] not in ('ok', 'zero_model'):
            row['qc_status'] = f'unavailable:{res["status"]}'
        elif k.donor_id not in tdon:
            row['qc_status'] = 'unavailable:donor_not_in_heldout_genotypes'
        elif res['status'] == 'zero_model':
            row.update(S_H1=0.0, S_H2=0.0, predicted_average=0.0, predicted_contrast=0.0, qc_status='zero_model')
        else:
            _, dos, hap = chrom_cache[res['chrom']]
            j = tdon.index(k.donor_id)
            h = np.asarray(hap[W.site_index.to_numpy(), j, :]).astype(float)
            if (h < 0).any():
                row['qc_status'] = f'incomplete:{int((h < 0).any(axis=1).sum())}_unphased_or_missing_nonzero_sites'
            else:
                s1, s2 = float((W.beta_raw * h[:, 0]).sum()), float((W.beta_raw * h[:, 1]).sum())
                drow = pack['test_rows'][j]
                dip = float((W.beta_raw * np.asarray(dos[W.site_index.to_numpy(), drow])).sum())
                if abs(s1 + s2 - dip) > 1e-9 * max(1, abs(dip)):
                    raise AssertionError('S_H1 + S_H2 != diploid genetic predictor')
                row.update(S_H1=s1, S_H2=s2, predicted_average=(s1 + s2) / 2, predicted_contrast=s1 - s2, qc_status='complete')
        out.append(row)
    return out


def fit(a):
    jobs = pd.read_csv(a.jobs, sep='\t')
    chunk = jobs.iloc[a.start:a.start + a.n]
    keys = pd.read_csv(a.keys, sep='\t')
    tss = tss_table(set(chunk.gene_id))
    out = Path(a.out) / 'fits' / f'{a.tag}_{a.start:06d}'
    if (out / 'done.json').exists():
        print('done already'); return
    out.mkdir(parents=True, exist_ok=True)
    R, Ws, P = [], [], []
    packs, cache = {}, {}
    t0 = time.time()
    for _, j in chunk.sort_values(['tissue', 'gene_id']).iterrows():
        if j.tissue not in packs:
            packs = {j.tissue: dict(np.load(Path(a.out) / 'tissues' / f'{j.tissue}.npz', allow_pickle=True))}
        p = packs[j.tissue]
        res, W = fit_job(j.gene_id, j.tissue, p, cache, tss, a.geno)
        R.append(res)
        if W is not None:
            Ws.append(W)
        P += predict(res, W, p, cache, keys[(keys.gene_id == j.gene_id) & (keys.tissue == j.tissue)])
    pd.DataFrame(R).to_csv(out / 'fits.tsv', sep='\t', index=False)
    (pd.concat(Ws) if Ws else pd.DataFrame()).to_csv(out / 'weights.tsv.gz', sep='\t', index=False)
    pd.DataFrame(P).to_csv(out / 'predictions.tsv.gz', sep='\t', index=False)
    (out / 'done.json').write_text(json.dumps(dict(jobs=len(chunk), seconds=round(time.time() - t0, 1))) + '\n')
    print('fits', len(R), 'seconds', round(time.time() - t0, 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    s = sub.add_parser('tissue')
    for k in ('tissue', 'geno', 'heldout', 'jobs', 'attributes', 'phenotypes', 'tissue_map', 'tpm', 'chroms', 'out'):
        s.add_argument('--' + k.replace('_', '-'), dest=k, required=True)
    s = sub.add_parser('fit')
    for k in ('jobs', 'keys', 'geno', 'out', 'tag'):
        s.add_argument('--' + k, required=True)
    s.add_argument('--start', type=int, required=True)
    s.add_argument('--n', type=int, required=True)
    a = ap.parse_args()
    {'tissue': tissue, 'fit': fit}[a.cmd](a)


if __name__ == '__main__':
    main()
