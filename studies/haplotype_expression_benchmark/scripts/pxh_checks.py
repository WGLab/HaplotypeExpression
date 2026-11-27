#!/usr/bin/env python3
"""Pilot checks for pxh_fit.py on real genes (several tissues):
  1 held-out exclusion: no tissue-pack training donor is a held-out roster donor;
  2 fold exclusion: perturbing validation-fold outcomes leaves every training-fold learned quantity unchanged
    (residualisation coefficients, SNV filters/means/sds, the elastic-net path);
  3 reversed allele coding: dosage -> 2 - dosage flips beta_raw and leaves the haplotype contrast unchanged;
  4 raw-dosage identity: standardised-scale prediction == centering constant + sum(beta_raw * dosage).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pxh_fit as F  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True)
    ap.add_argument('--geno', required=True)
    ap.add_argument('--heldout', required=True)
    ap.add_argument('--pairs', nargs='+', required=True, help='tissue:gene')
    a = ap.parse_args()
    held = set(pd.read_csv(a.heldout, sep='\t').donor_id)
    res = {'checks': []}
    for spec in a.pairs:
        tissue, gene = spec.split(':')
        pack = dict(np.load(Path(a.out) / 'tissues' / f'{tissue}.npz', allow_pickle=True))
        c = dict(pair=spec, heldout_in_training=len(set(pack['donors']) & held))
        tss = F.tss_table({gene})
        cache = {}
        r, W = F.fit_job(gene, tissue, pack, cache, tss, a.geno)
        c['status'] = r['status']
        if r['status'] != 'ok':
            res['checks'].append(c)
            continue
        sites, dos, hap = cache[r['chrom']]
        y_all = pack['Y'][list(pack['genes']).index(gene)]
        ok = ~np.isnan(y_all)
        rows, y, cov, folds = pack['geno_rows'][ok], y_all[ok], pack['cov'][ok], pack['folds'][ok]
        lo, hi = np.searchsorted(sites.pos1.to_numpy(), [r['tss1'] - F.WINDOW, r['tss1'] + F.WINDOW + 1])
        G = np.asarray(dos[lo:hi][:, rows]).T
        # 2 fold exclusion
        tr, va = folds != 0, folds == 0
        Xc = F.design(cov, tr, pack['pc_0_train'][ok])
        y2 = y.copy()
        y2[va] = y2[va] + np.random.default_rng(1).normal(0, 5, va.sum())
        b1, *_ = np.linalg.lstsq(Xc[tr], y[tr], rcond=None)
        b2, *_ = np.linalg.lstsq(Xc[tr], y2[tr], rcond=None)
        k1 = F.snp_prep(G, tr)
        G2 = G.copy()
        G2[va] = np.random.default_rng(2).integers(0, 3, G2[va].shape)
        k2 = F.snp_prep(G2, tr)
        r1, r2 = F.residualise(y, Xc, tr), F.residualise(y2, Xc, tr)
        X1 = F.standardise(G, np.flatnonzero(tr), *k1[:3])
        fr = np.logspace(0, -4, F.N_ALPHA)
        kk = int(np.argmin(np.abs(fr - r['chosen_fraction'])))
        fr = fr[:kk + 1]  # path down to the chosen fraction (the part the fit actually uses)
        p1 = F.path(X1, r1[tr] - r1[tr].mean(), fr)[0]
        p2 = F.path(X1, r2[tr] - r2[tr].mean(), fr)[0]
        c['fold_exclusion'] = bool(np.allclose(b1, b2) and np.array_equal(k1[0], k2[0]) and np.allclose(k1[1], k2[1]) and np.allclose(k1[2], k2[2])
                                   and np.allclose(p1, p2))
        # 3 reversed allele coding (full training set, chosen fraction)
        full = np.ones(len(y), bool)
        Xf = F.design(cov, full, pack['pc_full_train'][ok])
        rf = F.residualise(y, Xf, full)
        kf = F.snp_prep(G, full)
        Gr = np.where(G < 0, G, 2 - G)
        kr = F.snp_prep(Gr, full)
        X = F.standardise(G, np.arange(len(y)), *kf[:3])
        Xr = F.standardise(Gr, np.arange(len(y)), *kr[:3])
        cf = F.path(X, rf - rf.mean(), fr)[0][:, -1]
        cr = F.path(Xr, rf - rf.mean(), fr)[0][:, -1]
        assert np.array_equal(kf[0], kr[0]), 'filters differ under allele reversal'
        braw, brev = cf / kf[2][kf[0]], cr / kr[2][kr[0]]
        c['reversed_allele_beta_flip_maxdiff'] = float(np.abs(braw + brev).max())
        c['reversed_allele_beta_flips'] = bool(np.allclose(braw, -brev, atol=1e-8))
        hh = np.asarray(hap[lo:hi][:, 0, :]).astype(float)[kf[0]]  # first held-out donor, filtered sites
        if (hh[braw != 0] >= 0).all():
            con = (braw * hh[:, 0]).sum() - (braw * hh[:, 1]).sum()
            con_r = (brev * (1 - hh[:, 0])).sum() - (brev * (1 - hh[:, 1])).sum()
            c['reversed_allele_contrast_equal'] = bool(np.isclose(con, con_r))
        # 4 raw-dosage identity on training donors
        Gi = np.where(G < 0, kf[1], G).astype(float)[:, kf[0]]
        scaled = X @ cf
        raw = -(braw * kf[1][kf[0]]).sum() + Gi @ braw
        c['raw_dosage_identity_maxdiff'] = float(np.abs(scaled - raw).max())
        c['raw_dosage_identity'] = bool(np.allclose(scaled, raw))
        c.update({k_: r[k_] for k_ in ('n_train', 'n_candidate_snvs', 'n_snvs_after_filters', 'n_nonzero', 'cv_r2', 'chosen_at_path_endpoint', 'converged_final')})
        res['checks'].append(c)
    flags = [k for k in ('fold_exclusion', 'reversed_allele_beta_flips', 'reversed_allele_contrast_equal', 'raw_dosage_identity')]
    res['passed'] = all(x['heldout_in_training'] == 0 for x in res['checks']) and all(x.get(f, True) for x in res['checks'] for f in flags) \
        and any(x['status'] == 'ok' for x in res['checks'])
    (Path(a.out) / 'pilot_checks.json').write_text(json.dumps(res, indent=1, default=str) + '\n')
    print(json.dumps(res, indent=1, default=str))
    sys.exit(0 if res['passed'] else 1)


if __name__ == '__main__':
    main()
