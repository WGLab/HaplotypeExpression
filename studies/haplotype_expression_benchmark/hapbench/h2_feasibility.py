"""Audit tissue-specific correlation support and match pooled genes to external cis h2.

Run from the study root: python3 -m hapbench.h2_feasibility
"""
import gzip
import json
import re

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from .cohort_direct_evaluate import S, corr, read


def main():
    source = S / 'runs/cohort_gene_phasability_2026-10-13'
    out = S / 'runs/h2_feasibility_2026-10-13'
    out.mkdir(parents=True, exist_ok=True)
    gtf = S.parents[2] / 'sc_ase/reference/genes.gtf.gz'
    annotation = []
    with gzip.open(gtf, 'rt') as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip().split('\t')
            if fields[2] == 'gene':
                attrs = dict(re.findall(r'(\w+) "([^"]*)"', fields[8]))
                annotation.append((attrs['gene_id'].split('.')[0], attrs.get('gene_name')))
    names = pd.DataFrame(annotation, columns=['gene_id', 'Gene']).drop_duplicates()
    names = names[~names.gene_id.duplicated(False) & ~names.Gene.duplicated(False)]
    h2 = read(S / 'metadata/external_cis_h2/mesc_gtex_v8/cis_h2_13_tissues.tsv.gz')
    h2 = h2[~h2.ambiguous_gene_symbol & np.isfinite(h2.h2cis)]
    h2 = h2.merge(names, on='Gene', validate='many_to_one')
    assert not h2.duplicated(['gene_id', 'tissue']).any()
    metrics = read(source / 'gene_metrics.tsv.gz')
    metrics = metrics[(metrics.method == 'pearson') & (metrics.min_dimensions == 2)]
    coverage, pairs, summaries, associations = [], [], [], []
    for model in ['alphagenome', 'borzoi', 'enformer', 'predixcan']:
        d = read(source / f'{model}_paired_rows.tsv.gz')
        assert not d.duplicated(['gene_id', 'tissue', 'donor_id']).any()
        counts = d.groupby(['gene_id', 'tissue']).donor_id.nunique().rename('n_donors').reset_index()
        counts['model'] = model
        for tissue, dt in d.groupby('tissue'):
            # The same numerical safeguards and pairing as the existing analysis.
            a = corr(dt, ['LR_average', 'SR_average'], 'predicted_average')
            c = corr(dt, ['baseline', 'SR'], 'predicted_contrast')
            z = a.join(c[['baseline', 'SR']]).reset_index()
            z = z.merge(h2[h2.tissue.eq(tissue)][['gene_id', 'h2cis']], on='gene_id', how='left')
            ct = counts[counts.tissue.eq(tissue)]
            row = dict(model=model, tissue=tissue, paired_donors=dt.donor_id.nunique(),
                       genes_any=len(ct), genes_ge2=int(ct.n_donors.ge(2).sum()),
                       genes_ge3=int(ct.n_donors.ge(3).sum()), genes_ge5=int(ct.n_donors.ge(5).sum()))
            finite = np.isfinite(z[['LR_average', 'SR_average', 'baseline', 'SR']]).all(axis=1)
            for n in [3, 5]:
                row[f'genes_ge{n}_finite_AD_both'] = int((finite & z.n_rows.ge(n)).sum())
                row[f'genes_ge{n}_finite_AD_both_h2'] = int((finite & z.n_rows.ge(n) & z.h2cis.notna()).sum())
            coverage.append(row)
        m = metrics[metrics.model.eq(model)]
        a = m[m.endpoint.eq('average')].set_index('gene_id')
        c = m[m.endpoint.eq('contrast')].set_index('gene_id')
        assert set(a.index) == set(c.index)
        contributing = counts[counts.gene_id.isin(a.index) & counts.n_donors.ge(2)].copy()
        contributing = contributing.merge(h2[['gene_id', 'tissue', 'Gene', 'h2cis', 'h2cis_se']],
                                           on=['gene_id', 'tissue'], how='left', validate='many_to_one')
        pairs.append(contributing)
        agg = contributing.groupby('gene_id').agg(
            n_contributing_tissues=('tissue', 'size'), n_h2_tissues=('h2cis', 'count'),
            h2_median=('h2cis', 'median'), h2_min=('h2cis', 'min'), h2_max=('h2cis', 'max'),
            h2_q25=('h2cis', lambda x: x.quantile(.25)), h2_q75=('h2cis', lambda x: x.quantile(.75)))
        agg['h2_complete'] = agg.n_contributing_tissues.eq(agg.n_h2_tissues)
        agg['h2_iqr'] = agg.h2_q75 - agg.h2_q25
        agg['model'] = model
        agg['r_A_LR'], agg['r_D_LR'] = a.LR_average, c.baseline
        agg['r_A_SR'], agg['r_D_SR'] = a.SR_average, c.SR
        for platform in ['LR', 'SR']:
            ra, rd = agg[f'r_A_{platform}'], agg[f'r_D_{platform}']
            agg[f'R_{platform}'] = (ra / rd.replace(0, np.nan)) ** 2
            # Report sensitivity, never change or add an epsilon to the ratio.
            for cutoff in [0, .1, .2]:
                for positive in [False, True]:
                    v = agg[agg.h2_complete & rd.abs().gt(cutoff)]
                    if positive:
                        v = v[(v[f'r_A_{platform}'] > 0) & (v[f'r_D_{platform}'] > 0)]
                    v = v[np.isfinite(v[[f'R_{platform}', 'h2_median']]).all(axis=1)]
                    rho = spearmanr(v.h2_median, v[f'R_{platform}']).statistic if len(v) > 2 else np.nan
                    associations.append(dict(model=model, platform=platform, min_abs_rD=cutoff,
                                             positive_A_D_only=positive, n_genes=len(v), spearman_rho=rho))
        summaries.append(agg.reset_index())
    pd.DataFrame(coverage).to_csv(out / 'tissue_feasibility.tsv', sep='\t', index=False)
    pd.concat(pairs).to_csv(out / 'contributing_tissue_h2.tsv.gz', sep='\t', index=False)
    result = pd.concat(summaries)
    result.to_csv(out / 'gene_ratio_h2.tsv.gz', sep='\t', index=False)
    pd.DataFrame(associations).to_csv(out / 'exploratory_associations.tsv', sep='\t', index=False)
    summary = result.groupby('model').agg(n_genes=('gene_id', 'size'),
        any_h2=('n_h2_tissues', lambda x: int((x > 0).sum())), complete_h2=('h2_complete', 'sum'),
        median_contributing_tissues=('n_contributing_tissues', 'median'),
        median_h2=('h2_median', 'median'), median_tissue_h2_iqr=('h2_iqr', 'median'))
    summary.to_csv(out / 'matching_summary.tsv', sep='\t')
    (out / 'run.json').write_text(json.dumps(dict(
        annotation=str(gtf), source=str(source),
        grouping='Median h2 over tissues actually contributing >=2 paired donors to each gene correlation; model-specific gene/tissue support.',
        mapping='Unique gene IDs and symbols in GENCODE; ambiguous external tissue-symbol rows excluded.',
        h2='No clipping or positivity/significance selection; unmatched tissues retained as missing. Association uses complete tissue matches.',
        interpretation='Exploratory median tissue h2, not an exact pooled heritability. Correlations and R inherit current A/D and all-stage paired selection. R can be unstable for small rD and squaring hides sign.',
        uncertainty='Tissue-level n=3 or 5 are descriptive support thresholds, not guarantees of stable correlation. No significance claims from exploratory associations.'
    ), indent=2) + '\n')
    print(summary.to_string())


if __name__ == '__main__':
    main()
