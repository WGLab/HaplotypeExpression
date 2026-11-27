"""Compare models on identical SR/LR rows and genes, including SR quartiles."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .sr_lr_evaluate import compare, ENDPOINTS
from .correlation_ratios import add_ratios
from .phase_filter_evaluate import attach_lr_scores
from .gene_evaluate import BINS, require
from .tables import new_output, provenance


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rows',type=Path,required=True)
    p.add_argument('--sr-totals',type=Path,required=True)
    p.add_argument('--lr-phase',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    rows=pd.read_csv(a.rows,sep='\t');models=sorted(rows.model.unique())
    require(len(models)>=2,'Need multiple models')
    keys=['sample_id','gene_id']
    require(not rows.duplicated(keys+['model']).any(),'Duplicate model keys')
    common=rows.groupby(keys).model.nunique().eq(len(models))
    keys_frame=common[common].reset_index()[keys]
    m=rows.merge(keys_frame,on=keys,validate='many_to_one')
    for col in ['donor_id','tissue','observed_average','observed_contrast','sr_average','sr_log2_contrast']:
        require(m.groupby(keys)[col].nunique().eq(1).all(),'Model labels differ: '+col)
    totals=pd.read_csv(a.sr_totals,sep='\t',usecols=['sr_sample_id','gene_id','n_reads_all']).rename(columns={'n_reads_all':'sr_total_read_counts'})
    m=m.merge(totals,on=['sr_sample_id','gene_id'],validate='many_to_one')
    m['sr_proxy']=(m.sr_n_H1+m.sr_n_H2)/m.sr_total_read_counts.where(m.sr_total_read_counts>0)
    m=attach_lr_scores(m,pd.read_csv(a.lr_phase,sep='\t'))
    unique=m.drop_duplicates(keys);valid=unique.sr_proxy.between(0,1)
    cutoffs=unique.loc[valid,'sr_proxy'].quantile([.25,.5,.75])
    require(cutoffs.nunique()==3,'Non-distinct quartile thresholds')
    m['sr_quartile']=pd.cut(m.sr_proxy.where(m.sr_proxy.between(0,1)),[-np.inf]+cutoffs.tolist()+[np.inf],labels=['Q1','Q2','Q3','Q4'])
    cutoffs.rename('cutoff').to_csv(out/'sr_quartile_cutoffs.tsv',sep='\t')
    masks={'all':pd.Series(True,index=m.index),
           'LR_phi_ge0.95_anchors_ge2':(m.lr_kept_min_phi>=.95-1e-12)&(m.lr_kept_min_anchors>=2)}
    masks.update({'LR_fraction_'+b:m.fraction_bin.eq(b) for b in BINS})
    masks.update({'SR_'+q:m.sr_quartile.eq(q) for q in ['Q1','Q2','Q3','Q4']})
    metrics=[];records=[]
    for stratum,mask in masks.items():
        results={model:add_ratios(compare(g)) for model,g in m[mask].groupby('model')}
        for dims in [2,5,10]:
            sets=[set(r.loc[r.paired_all_four & r.n_within_group_dimensions.ge(dims),'gene_id']) for r in results.values()]
            genes=set.intersection(*sets)
            for model,r in results.items():
                v=r[r.gene_id.isin(genes)].copy()
                v['model']=model;v['stratum']=stratum;v['min_dimensions']=dims
                metrics.append(v)
                q=v.sr_ratio_A2_over_D2/v.lr_ratio_A2_over_D2;q=q[np.isfinite(q)&(q>0)]
                rec=dict(model=model,stratum=stratum,min_dimensions=dims,n_genes=len(v),n_rows=int((mask&m.model.eq(model)).sum()),median_Q=q.median(),n_Q=len(q),fraction_Q_gt1=(q>1).mean())
                for e in ENDPOINTS:rec[e+'_median']=v[e].median()
                for endpoint in ['average','contrast']:
                    diff=v['sr_r_'+endpoint]-v['lr_r_'+endpoint]
                    rec[endpoint+'_SR_minus_LR_mean']=diff.mean()
                    rec[endpoint+'_fraction_SR_gt_LR']=(diff>0).mean()
                records.append(rec)
    s=pd.DataFrame(records)
    s.to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.concat(metrics,ignore_index=True).to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    m.to_csv(out/'matched_rows.tsv.gz',sep='\t',index=False)
    report=['# AlphaGenome versus PrediXcan on common rows and genes','',
      'Each stratum uses identical gene-sample rows for both models and platforms, recenters within gene-tissue '
      'without SD scaling, and retains the intersection of genes with all eight correlations defined. '
      'At least two within-group dimensions; >=5 and >=10 sensitivities are in summary.tsv. '
      'AlphaGenome uses log2(1+mean haplotype exon-union coverage) and log2 haplotype ratio (epsilon 1e-6); '
      'PrediXcan retains signed linear scores. SR quartiles are based on unique common rows with '
      'SR informative-fragment/read-end proxy in [0,1], not LR thresholds. '
      'These are exploratory model-concordance metrics, not proof of measurement accuracy.','',
      'SR quartile cutoffs: '+', '.join(f'{100*v:.4f}%' for v in cutoffs)+'.','',
      '| Stratum | Model | Genes | LR average | SR average | LR contrast | SR contrast | Median Q |',
      '|---|---|---:|---:|---:|---:|---:|---:|']
    for r in s[s.min_dimensions.eq(2)].to_dict('records'):
        report.append('| '+r['stratum']+' | '+r['model']+' | '+str(r['n_genes'])+' | '+' | '.join(f'{r[k]:.3f}' for k in ['lr_r_average_median','sr_r_average_median','lr_r_contrast_median','sr_r_contrast_median','median_Q'])+' |')
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.rows,a.sr_totals,a.lr_phase],dict(models=models,common_rows=True,common_all_eight_genes=True,SR_quartile_cutoffs=cutoffs.tolist()),dict(common_rows_per_model=len(unique),samples=unique.sample_id.nunique(),donors=unique.donor_id.nunique()))
    print(s[s.min_dimensions.eq(2)].to_string(index=False))


if __name__=='__main__':main()
