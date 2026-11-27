"""Freeze cross-tissue gene groups from paired LR/SR measurements, not model performance."""
import json
import gzip
import re
import numpy as np
import pandas as pd
from scipy.stats import norm
from .cohort_direct_evaluate import S, read


def wilson(k, n):
    z = norm.ppf(.975)
    p = k/n
    mid = (p+z*z/(2*n))/(1+z*z/n)
    half = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return mid-half, mid+half


def main():
    out = S/'runs/dual_measure_groups_2026-10-13'
    out.mkdir(parents=True,exist_ok=True)
    keys = ['sample_id','gene_id','donor_id','tissue']
    # Prediction availability defines the common cohort; prediction values are never loaded.
    d = read(S/'runs/direction_accuracy_2026-10-13/common_rows.tsv.gz')
    d = d[keys+['LR_H1','LR_H2','SR_H1','SR_H2']]
    a = read(S/'runs/cohort_gene_phasability_2026-10-13/alphagenome_paired_rows.tsv.gz')
    d = d.merge(a[keys+['LR_average','SR_average']],on=keys,validate='one_to_one')
    initial_rows, initial_genes = len(d), d.gene_id.nunique()
    d = d[d.groupby(['gene_id','tissue']).donor_id.transform('nunique').ge(2)].copy()
    assert not d.duplicated(['donor_id','gene_id','tissue']).any()
    for platform in ['LR','SR']:
        n = d[f'{platform}_H1']+d[f'{platform}_H2']
        assert n.ge(20).all()
        p = d[f'{platform}_H1']/n
        lo, hi = wilson(d[f'{platform}_H1'],n)
        d[f'{platform}_p'] = p
        d[f'{platform}_imbalance'] = (p-.5).abs()
        d[f'{platform}_depth'] = n
        d[f'{platform}_ci_lo'],d[f'{platform}_ci_hi'] = lo,hi
        d[f'{platform}_imbalance_upper95'] = np.maximum((lo-.5).abs(),(hi-.5).abs())
        d[f'{platform}_direction_supported'] = (lo>.5)|(hi<.5)
        d[f'{platform}_centered_average'] = d[f'{platform}_average']-d.groupby(['gene_id','tissue'])[f'{platform}_average'].transform('mean')
    d['both_strong_supported'] = ((d.LR_imbalance>=.1)&(d.SR_imbalance>=.1)&
                                  d.LR_direction_supported&d.SR_direction_supported)
    d['same_direction'] = np.sign(d.LR_p-.5)==np.sign(d.SR_p-.5)
    records=[]
    for gene,g in d.groupby('gene_id'):
        strong=g[g.both_strong_supported]
        r=dict(gene_id=gene,n_rows=len(g),n_donors=g.donor_id.nunique(),n_tissues=g.tissue.nunique(),
               dimensions=len(g)-g.tissue.nunique(),tissues=';'.join(sorted(g.tissue.unique())),
               n_both_strong_supported=len(strong),n_strong_donors=strong.donor_id.nunique(),
               strong_direction_agreement=strong.same_direction.mean())
        for platform in ['LR','SR']:
            v=g[f'{platform}_centered_average']
            r[f'{platform}_between_IQR']=v.quantile(.75)-v.quantile(.25)
            r[f'{platform}_between_SD']=np.sqrt((v*v).sum()/r['dimensions'])
            r[f'{platform}_within_median']=g[f'{platform}_imbalance'].median()
            r[f'{platform}_within_upper95_median']=g[f'{platform}_imbalance_upper95'].median()
            r[f'{platform}_depth_median']=g[f'{platform}_depth'].median()
        records.append(r)
    genes=pd.DataFrame(records)
    names=[]
    with gzip.open(S.parents[2]/'sc_ase/reference/genes.gtf.gz','rt') as handle:
        for line in handle:
            if line.startswith('#'):continue
            fields=line.rstrip().split('\t')
            if fields[2]=='gene':
                attrs=dict(re.findall(r'(\w+) "([^"]*)"',fields[8]))
                names.append((attrs['gene_id'].split('.')[0],attrs.get('gene_name','')))
    names=pd.DataFrame(names,columns=['gene_id','gene_name']).drop_duplicates()
    names=names[~names.gene_id.duplicated(False)]
    genes=genes.merge(names,on='gene_id',how='left',validate='one_to_one')
    genes['eligible']=genes.n_donors.ge(8)&genes.dimensions.ge(5)
    cutoffs={}
    for platform in ['LR','SR']:
        lo,hi=genes.loc[genes.eligible,f'{platform}_between_IQR'].quantile([1/3,2/3])
        cutoffs[platform]=dict(low_max=lo,high_min=hi)
        genes[f'{platform}_between_class']=np.select(
            [genes[f'{platform}_between_IQR']<=lo,genes[f'{platform}_between_IQR']>=hi],['low','high'],default='middle')
        genes[f'{platform}_within_class']=np.select(
            [genes[f'{platform}_within_median']<=.05,genes[f'{platform}_within_median']>=.1],['low','high'],default='middle')
    for axis in ['between','within']:
        left,right=genes[f'LR_{axis}_class'],genes[f'SR_{axis}_class']
        genes[f'{axis}_joint']=np.where(left.eq(right),left,'platform_discordant')
    genes['within_evidence_ok']=np.where(genes.within_joint.eq('low'),
        genes.LR_within_upper95_median.le(.1)&genes.SR_within_upper95_median.le(.1),
        np.where(genes.within_joint.eq('high'),genes.n_strong_donors.ge(3)&genes.strong_direction_agreement.ge(.8),False))
    genes['candidate_group']=np.where(genes.between_joint.isin(['low','high'])&genes.within_joint.isin(['low','high']),
        'between_'+genes.between_joint+'__within_'+genes.within_joint,'unclassified')
    genes['group']=np.select([
        ~genes.eligible,
        genes.between_joint.eq('platform_discordant')|genes.within_joint.eq('platform_discordant'),
        genes.between_joint.eq('middle')|genes.within_joint.eq('middle'),
        ~genes.within_evidence_ok],
        ['insufficient_donors','platform_discordant','intermediate','insufficient_within_evidence'],default=genes.candidate_group)
    genes.to_csv(out/'gene_groups.tsv',sep='\t',index=False)
    selected=d.merge(genes[['gene_id','eligible','candidate_group','group']],on='gene_id',validate='many_to_one')
    selected.to_csv(out/'paired_measurements.tsv.gz',sep='\t',index=False)
    summary=genes.groupby('group').agg(n_genes=('gene_id','size'),median_donors=('n_donors','median'),
        median_rows=('n_rows','median'),median_tissues=('n_tissues','median'),
        median_LR_within=('LR_within_median','median'),median_SR_within=('SR_within_median','median'))
    summary.to_csv(out/'summary.tsv',sep='\t')
    pd.crosstab(genes.loc[genes.eligible,'between_joint'],genes.loc[genes.eligible,'within_joint']).to_csv(out/'joint_axes_counts.tsv',sep='\t')
    for group in ['between_high__within_low','between_low__within_high','between_high__within_high','between_low__within_low']:
        genes[genes.group.eq(group)].to_csv(out/f'{group}.tsv',sep='\t',index=False)
    (out/'run.json').write_text(json.dumps(dict(initial_rows=initial_rows,initial_genes=initial_genes,
        rows_after_singleton_removal=len(d),eligible_genes=int(genes.eligible.sum()),
        scope='Existing cross-tissue LR/SR four-model common availability cohort. Baseline LR, same sample-gene-tissue rows in both platforms; inherited all-stage depth selection retained. No prediction values used.',
        minimum='8 unique donors and 5 residual dimensions (n_rows - n_tissues); drop gene x tissue groups with fewer than 2 donors before ALL metrics.',
        between='IQR of log2(1+CPM/2) after separate gene x tissue mean centering in each platform; lower/upper tertiles among eligible genes. SD also saved as diagnostic.',between_cutoffs=cutoffs,
        within='Median raw abs(H1/(H1+H2)-0.5) over retained rows. Low<=0.05, high>=0.10; no centering/shrinkage. Require same high/low classification in both platforms.',
        evidence='Low: each platform median per-row Wilson-95% upper bound on absolute imbalance <=0.10. High: >=3 distinct donors with both abs imbalance>=0.10 and both Wilson intervals excluding 0.5; >=80% of those observations agree in direction. Both are operational count-uncertainty checks, not biological validation.',
        uncertainty='No donor-bootstrap stability certification in this initial grouping. Repeated donor tissues are separate measurements but not extra independent donors. Wilson intervals reflect binomial counting only; shared bias is not ruled out by platform agreement.',
        interpretation='High/low are observed signal categories, not cis/trans causal labels. Low between does not mean zero variance. Disagreement/intermediate/insufficient evidence remain visible; classification cannot be used as an unbiased platform benchmark.'
    ),indent=2)+'\n')
    print('Between cutoffs:',cutoffs)
    print('Eligible genes:',genes.eligible.sum())
    print(summary.to_string())


if __name__=='__main__':main()
