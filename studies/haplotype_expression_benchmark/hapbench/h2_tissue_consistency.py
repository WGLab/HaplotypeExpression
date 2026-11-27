"""Sensitivity of R--h2 associations to between-tissue h2 spread.

Run from study root: python3 -m hapbench.h2_tissue_consistency
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .cohort_direct_evaluate import S, read


def main():
    source = S / 'runs/h2_feasibility_2026-10-13/gene_ratio_h2.tsv.gz'
    out = S / 'runs/h2_tissue_consistency_2026-10-13'
    out.mkdir(parents=True, exist_ok=True)
    data = read(source)
    data = data[data.h2_complete].copy()
    data['h2_range'] = data.h2_max - data.h2_min
    rows = []
    for model, d in data.groupby('model', sort=False):
        multi = d[d.n_contributing_tissues.ge(2)]
        selections = [('all_complete', d), ('single_tissue', d[d.n_contributing_tissues.eq(1)]),
                      ('multi_tissue_all', multi)]
        for limit in [.025, .05, .1, .2]:
            selections.append((f'multi_range_le_{limit:g}', multi[multi.h2_range.le(limit)]))
        # Within each model, equal-count spread strata provide an additional check.
        if len(multi):
            q = pd.qcut(multi.h2_range, 4, labels=False, duplicates='drop')
            selections.extend((f'multi_range_quartile_{int(k)+1}', multi[q.eq(k)]) for k in sorted(q.dropna().unique()))
        for selection, selected in selections:
            for platform in ['LR', 'SR']:
                for cutoff in [0, .1, .2]:
                    for positive in [False, True]:
                        z = selected[selected[f'r_D_{platform}'].abs().gt(cutoff)]
                        if positive:
                            z = z[z[f'r_A_{platform}'].gt(0) & z[f'r_D_{platform}'].gt(0)]
                        z = z[np.isfinite(z[['h2_median', f'R_{platform}']]).all(axis=1)]
                        rho = spearmanr(z.h2_median, z[f'R_{platform}']).statistic if len(z) >= 3 and z.h2_median.nunique() > 1 else np.nan
                        rows.append(dict(model=model, platform=platform, selection=selection,
                            min_abs_rD=cutoff, positive_A_D_only=positive, n_genes=len(z),
                            spearman_rho=rho, median_h2=z.h2_median.median(),
                            h2_q10=z.h2_median.quantile(.1), h2_q90=z.h2_median.quantile(.9),
                            median_h2_range=z.h2_range.median(), max_h2_range=z.h2_range.max(),
                            median_n_tissues=z.n_contributing_tissues.median()))
    result = pd.DataFrame(rows)
    result.to_csv(out / 'associations.tsv', sep='\t', index=False)
    data.to_csv(out / 'gene_data.tsv.gz', sep='\t', index=False)
    primary = result[result.min_abs_rD.eq(.1) & ~result.positive_A_D_only &
                     ~result.selection.str.contains('quartile')]
    primary.to_csv(out / 'primary_summary.tsv', sep='\t', index=False)
    (out / 'run.json').write_text(json.dumps(dict(source=str(source),
        spread='max(h2)-min(h2) across tissues actually contributing >=2 donors to the existing pooled gene correlation.',
        eligibility='Complete h2 matches only; multi-tissue filters require >=2 contributing tissues. Single-tissue genes reported separately.',
        cutoffs=[.025, .05, .1, .2],
        sensitivity='All nonzero rD, |rD|>0.1, |rD|>0.2; separately positive A and D correlations. No epsilon or clipping.',
        interpretation='Exploratory sensitivity, no selection of a cutoff based on association significance. Estimated h2 range includes estimation error; restricting range can also narrow the h2 distribution. Model-specific gene sets.'
    ), indent=2) + '\n')
    print(primary.pivot(index=['model', 'selection'], columns='platform', values=['n_genes', 'spearman_rho']).round(3).to_string())


if __name__ == '__main__':
    main()
