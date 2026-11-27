"""Describe existing per-gene R by fixed within-model external h2 quantiles."""
import json
import numpy as np
import pandas as pd
from .cohort_direct_evaluate import S, read


def main():
    out = S / 'runs/h2_strata_2026-10-13'
    out.mkdir(parents=True, exist_ok=True)
    d = read(S / 'runs/h2_feasibility_2026-10-13/gene_ratio_h2.tsv.gz')
    d = d[d.h2_complete].copy()
    records, assignments = [], []
    for model, g in d.groupby('model'):
        for bins in [3, 4]:
            g = g.copy()
            g['h2_group'] = pd.qcut(g.h2_median, bins, labels=False) + 1
            assignments.append(g.assign(n_groups=bins))
            for cutoff in [0, .1, .2]:
                # Same genes in LR and SR; define h2 bins BEFORE denominator filtering.
                z = g[g.r_D_LR.abs().gt(cutoff) & g.r_D_SR.abs().gt(cutoff)]
                for positive in [False, True]:
                    v = z if not positive else z[(z[['r_A_LR','r_D_LR','r_A_SR','r_D_SR']]>0).all(axis=1)]
                    for group, u in v.groupby('h2_group'):
                        for platform in ['LR', 'SR']:
                            r = u[f'R_{platform}']
                            records.append(dict(model=model, n_groups=bins, h2_group=group,
                                min_abs_rD_both=cutoff, positive_all=positive, platform=platform,
                                n_genes=len(u), h2_min=u.h2_median.min(), h2_max=u.h2_median.max(),
                                median_h2=u.h2_median.median(), median_R=r.median(),
                                q25_R=r.quantile(.25), q75_R=r.quantile(.75),
                                median_r_A=u[f'r_A_{platform}'].median(), median_r_D=u[f'r_D_{platform}'].median()))
    result = pd.DataFrame(records)
    result.to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.concat(assignments).to_csv(out/'gene_groups.tsv.gz',sep='\t',index=False)
    (out/'run.json').write_text(json.dumps(dict(
        grouping='Tertiles and quartiles of median tissue h2 among complete matches, separately per model, before rD filtering. No h2 clipping.',
        pairing='Identical gene set in LR/SR at each denominator threshold; sensitivity restricts all four A/D correlations positive.',
        interpretation='Descriptive existing-data check. Model-specific genes/tissue contributions mean groups are not common across models. Small-n individual R remains unstable; no inferential claim from group medians.'
    ),indent=2)+'\n')
    print(result.query('n_groups==4 and min_abs_rD_both==0.1 and not positive_all')[['model','platform','h2_group','n_genes','median_h2','median_R','median_r_A','median_r_D']].round(3).to_string(index=False))


if __name__=='__main__':main()
