"""Direct paired average/contrast correlations in the two opposing signal groups."""
import json
import numpy as np
import pandas as pd
from .cohort_direct_evaluate import S, read, corr


def main():
    out=S/'runs/signal_group_correlations_2026-10-13';out.mkdir(parents=True,exist_ok=True)
    groups=read(S/'runs/signal_group_performance_2026-10-13/gene_groups.tsv').set_index('gene_id')
    d=read(S/'runs/dual_measure_groups_2026-10-13/paired_measurements.tsv.gz')
    d=d[d.gene_id.isin(groups.index)].copy()
    d['LR_contrast']=np.log2((d.LR_H1+.5)/(d.LR_H2+.5))
    d['SR_contrast']=np.log2((d.SR_H1+.5)/(d.SR_H2+.5))
    keys=['sample_id','gene_id','donor_id','tissue'];metrics={};common=set(groups.index)
    for model in ['alphagenome','borzoi','enformer','predixcan']:
        p=read(S/f'runs/cohort_gene_phasability_2026-10-13/{model}_paired_rows.tsv.gz')
        z=d.merge(p[keys+['predicted_average','predicted_contrast']],on=keys,validate='one_to_one')
        assert len(z)==len(d)
        a=corr(z,['LR_average','SR_average'],'predicted_average')
        c=corr(z,['LR_contrast','SR_contrast'],'predicted_contrast')
        m=a.join(c[['LR_contrast','SR_contrast']])
        common &= set(m.dropna(subset=['LR_average','SR_average','LR_contrast','SR_contrast']).index)
        metrics[model]=m
    groups=groups.loc[sorted(common)]
    records=[]
    for model,m in metrics.items():
        for platform in ['LR','SR']:
            for b,w in [('High','Low'),('Low','High')]:
                ids=groups.index[groups[f'{platform}_between_tertile'].eq(b)&groups[f'{platform}_within_tertile'].eq(w)]
                for gene in ids:
                    for endpoint in ['average','contrast']:
                        records.append(dict(gene_id=gene,model=model,platform=platform,
                            group=f'between_{b.lower()}__within_{w.lower()}',endpoint=endpoint,
                            correlation=m.at[gene,f'{platform}_{endpoint}'],
                            n_donors=groups.at[gene,'n_donors'],n_rows=groups.at[gene,'n_rows']))
    result=pd.DataFrame(records);result.to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    summary=result.groupby(['platform','group','model','endpoint']).agg(n_genes=('gene_id','size'),
        median_r=('correlation','median'),mean_r=('correlation','mean'),
        q25=('correlation',lambda x:x.quantile(.25)),q75=('correlation',lambda x:x.quantile(.75)))
    summary.to_csv(out/'summary.tsv',sep='\t')
    paired=result.pivot(index=['platform','group','model','gene_id'],columns='endpoint',values='correlation')
    assert paired.notna().all().all()
    paired['D_minus_A']=paired.contrast-paired.average
    paired.to_csv(out/'paired_correlations.tsv',sep='\t')
    (out/'run.json').write_text(json.dumps(dict(source='signal_group_performance_2026-10-13',
        n_previously_grouped=len(read(S/'runs/signal_group_performance_2026-10-13/gene_groups.tsv')),
        n_defined_all_AD=len(groups),
        grouping='Frozen platform-specific measured-signal tertiles from prior analysis. No retuning or rebinning. Only between-high/within-low and between-low/within-high plotted.',
        endpoints='Both are per-gene Pearson correlations over identical donor rows, separately gene x tissue mean centered. Average log2(1+full-total CPM/2); contrast log2((H1+0.5)/(H2+0.5)). No direction accuracy in this comparison.',
        selection='All four models, both platforms and both endpoints require defined correlations on the same common genes. At least 3 donors and 2 residual dimensions inherited. Platform-specific stratum memberships differ.',
        uncertainty='Boxes represent gene distributions, not standard errors. No significance claims. Grouping and scoring use the same data; low target variance can make correlation unstable. Full paired values provided.'
    ),indent=2)+'\n')
    print(summary[['n_genes','median_r']].to_string())


if __name__=='__main__':main()
