"""Cluster-bootstrap donors, recenter gene x tissue, and audit per-gene R stability."""
import json

import numpy as np
import pandas as pd

from .cohort_direct_evaluate import S, read


def correlations(d, weights, donor_index):
    # Columns: predictions A/D, measurements LR-A/SR-A/LR-D/SR-D.
    cols = ['predicted_average', 'predicted_contrast', 'LR_average', 'SR_average', 'baseline', 'SR']
    b = len(weights)
    xx, yy, xy = (np.zeros((b, 4)) for _ in range(3))
    dimensions = np.zeros(b)
    for _, t in d.groupby('tissue', sort=False):
        if len(t) < 2:
            continue
        x = t[cols].to_numpy()
        scale = np.max(np.abs(x), axis=0)
        x -= x.mean(axis=0)
        x[np.abs(x) <= 64 * np.finfo(float).eps * scale] = 0
        w = weights[:, [donor_index[v] for v in t.donor_id]]
        unique = (w > 0).sum(axis=1)
        dimensions += np.maximum(unique - 1, 0)
        total = w.sum(axis=1)
        total[total == 0] = 1
        sums = np.einsum('bi,ij->bj', w, x)
        squares = np.einsum('bi,ij->bj', w, x*x) - sums*sums/total[:, None]
        pairs = x[:, [0, 0, 1, 1]] * x[:, [2, 3, 4, 5]]
        cov = np.einsum('bi,ij->bj', w, pairs) - sums[:, [0, 0, 1, 1]] * sums[:, [2, 3, 4, 5]] / total[:, None]
        squares[unique < 2] = 0
        cov[unique < 2] = 0
        xx += np.maximum(squares[:, [0, 0, 1, 1]], 0)
        yy += np.maximum(squares[:, [2, 3, 4, 5]], 0)
        xy += cov
    with np.errstate(invalid='ignore', divide='ignore'):
        r = xy / np.sqrt(xx*yy)
    r[(dimensions < 2), :] = np.nan
    return np.clip(r, -1, 1)


def main():
    source = S / 'runs/cohort_gene_phasability_2026-10-13'
    out = S / 'runs/ratio_bootstrap_2026-10-13'
    out.mkdir(parents=True, exist_ok=True)
    n_boot = 500
    models = ['alphagenome', 'borzoi', 'enformer', 'predixcan']
    data = {m: read(source / f'{m}_paired_rows.tsv.gz') for m in models}
    donors = sorted(set().union(*(set(d.donor_id) for d in data.values())))
    donor_index = {v: i for i, v in enumerate(donors)}
    rng = np.random.default_rng(20261013)
    weights = np.vstack([np.ones(len(donors)), rng.multinomial(len(donors), np.ones(len(donors))/len(donors), size=n_boot)])
    metrics = read(source / 'gene_metrics.tsv.gz')
    metrics = metrics[metrics.method.eq('pearson') & metrics.min_dimensions.eq(2)]
    records = []
    for model, d in data.items():
        m = metrics[metrics.model.eq(model)]
        a = m[m.endpoint.eq('average')].set_index('gene_id')
        c = m[m.endpoint.eq('contrast')].set_index('gene_id')
        boot_arrays, keys = [], []
        for gene, g in d[d.gene_id.isin(a.index)].groupby('gene_id', sort=True):
            r = correlations(g, weights, donor_index)
            expected = [a.at[gene, 'LR_average'], a.at[gene, 'SR_average'], c.at[gene, 'baseline'], c.at[gene, 'SR']]
            assert np.allclose(r[0], expected, atol=1e-9), (model, gene, r[0], expected)
            boot_arrays.append(r[1:].astype(np.float32))
            keys.append(gene)
            used = g[g.groupby('tissue').donor_id.transform('nunique').ge(2)]
            for platform, ai, di in [('LR', 0, 2), ('SR', 1, 3)]:
                ra, rd = r[1:, ai], r[1:, di]
                valid = np.isfinite(ra) & np.isfinite(rd)
                ratio_valid = valid & (ra != 0) & (rd != 0)
                log_r = 2*(np.log10(np.abs(ra[ratio_valid]))-np.log10(np.abs(rd[ratio_valid])))
                aq = np.quantile(ra[valid], [.025, .975]) if valid.any() else [np.nan]*2
                dq = np.quantile(rd[valid], [.025, .975]) if valid.any() else [np.nan]*2
                rq = np.quantile(log_r, [.025, .5, .975]) if len(log_r) else [np.nan]*3
                records.append(dict(model=model, gene_id=gene, platform=platform,
                    n_donors=used.donor_id.nunique(), n_rows=len(used), n_tissues=used.tissue.nunique(),
                    dimensions=len(used)-used.tissue.nunique(), r_A=r[0, ai], r_D=r[0, di],
                    n_valid=int(valid.sum()), n_finite_logR=len(log_r),
                    r_A_low=aq[0], r_A_high=aq[1], r_D_low=dq[0], r_D_high=dq[1],
                    r_D_interval_crosses_zero=dq[0] <= 0 <= dq[1],
                    log10_R_low=rq[0], log10_R_median=rq[1], log10_R_high=rq[2],
                    log10_R_interval_width=rq[2]-rq[0]))
        np.savez_compressed(out / f'{model}_bootstrap.npz', gene_id=np.array(keys),
                            r=np.stack(boot_arrays), columns=np.array(['r_A_LR', 'r_A_SR', 'r_D_LR', 'r_D_SR']))
        print(f'{model}: validated and bootstrapped {len(keys)} genes', flush=True)
    result = pd.DataFrame(records)
    result.to_csv(out / 'gene_stability.tsv.gz', sep='\t', index=False)
    summaries = []
    for (model, platform), d in result.groupby(['model', 'platform']):
        for dims in [2, 5, 10]:
            z = d[d.dimensions.ge(dims)]
            v = z[z.n_valid.ge(.8*n_boot) & z.n_finite_logR.ge(.8*n_boot)]
            summaries.append(dict(model=model, platform=platform, min_dimensions=dims,
                n_genes=len(z), n_genes_ge80pct_valid=len(v), median_donors=z.n_donors.median(),
                median_valid_fraction=z.n_valid.median()/n_boot,
                fraction_rD_interval_crosses_zero=v.r_D_interval_crosses_zero.mean(),
                median_log10_R_interval_width=v.log10_R_interval_width.median(),
                fraction_R_interval_under_10fold=v.log10_R_interval_width.lt(1).mean()))
    summary = pd.DataFrame(summaries)
    summary.to_csv(out / 'summary.tsv', sep='\t', index=False)
    (out / 'run.json').write_text(json.dumps(dict(seed=20261013, bootstrap_draws=n_boot, donors=len(donors),
        sampling='Global donor-cluster bootstrap; the same multiplicity follows a donor across tissues, genes and models. Original all-ones weights checked against every existing gene correlation.',
        centering='Re-estimate gene x tissue means in every bootstrap draw; groups with <2 distinct sampled donors give zero contribution; require >=2 distinct donor-within-tissue dimensions.',
        intervals='Descriptive percentile bootstrap intervals. Log10 R uses nonzero A/D, no epsilon; degenerate draws retained as missing. Summaries require >=80% valid draws.',
        interpretation='Stability diagnostic at small sample sizes, not calibrated coverage guarantees or a correction for attenuation.'
    ), indent=2)+'\n')
    print(summary.to_string(index=False))


if __name__ == '__main__':
    main()
