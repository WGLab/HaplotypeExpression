"""Exploratory SR proxy strata; these are not matched-unit phasable fractions."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .gene_evaluate import fraction_bin, BINS, require
from .sr_lr_evaluate import compare, ENDPOINTS
from .correlation_ratios import add_ratios
from .tables import new_output, provenance


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rows',type=Path,required=True)
    p.add_argument('--audit',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--quartiles',action='store_true',help='Use empirical SR proxy quartiles on unique valid matched gene-sample rows')
    a=p.parse_args();out=new_output(a.out)
    rows=pd.read_csv(a.rows,sep='\t')
    fields=['lr_sample_id','gene_id','sr_sample_id','sr_n_informative','n_reads_all','sr_informative_per_read_end_proxy']
    audit=pd.read_csv(a.audit,sep='\t',usecols=fields).rename(columns={'lr_sample_id':'sample_id','sr_n_informative':'audit_informative','n_reads_all':'sr_total_read_counts'})
    m=rows.merge(audit,on=['sample_id','gene_id','sr_sample_id'],how='left',validate='many_to_one')
    require(np.allclose(m.sr_n_informative,m.audit_informative),'Audit count mismatch or missing keys')
    # Recompute from SR counts only; do not use the LR fraction or its bins.
    require(np.allclose(m.sr_n_H1+m.sr_n_H2,m.sr_n_informative),'SR haplotype count mismatch')
    m['sr_proxy_recomputed']=(m.sr_n_H1+m.sr_n_H2)/m.sr_total_read_counts.where(m.sr_total_read_counts>0)
    require(np.allclose(m.sr_proxy_recomputed,m.sr_informative_per_read_end_proxy,equal_nan=True),'SR proxy audit mismatch')
    m=m.rename(columns={'fraction_bin':'lr_fraction_bin','phasable_frac':'lr_phasable_frac'})
    metrics=[];summary=[];cutoffs=[]
    for scale in ([1] if a.quartiles else [1,2]):
        proxy=scale*m.sr_proxy_recomputed
        valid=np.isfinite(proxy)&proxy.between(0,1)
        bins=pd.Series('undefined',index=m.index)
        if a.quartiles:
            unique=~m.duplicated(['sample_id','gene_id'])
            thresholds=proxy[valid & unique].quantile([.25,.5,.75]).tolist()
            require(len(set(thresholds))==3,'SR quartile thresholds are not distinct')
            strata=['Q1','Q2','Q3','Q4']
            bins.loc[valid]=pd.cut(proxy[valid],[-np.inf]+thresholds+[np.inf],labels=strata,right=True).astype(str)
            cutoffs=[dict(percentile=q,proxy_cutoff=v,n_reference_rows=int((valid & unique).sum())) for q,v in zip([25,50,75],thresholds)]
        else:
            strata=BINS
            bins.loc[valid]=fraction_bin(proxy[valid]).astype(str)
        bins.loc[proxy>1]='>100% incompatible'
        m[f'sr_proxy_{scale}x_bin']=bins
        for model,g in m.groupby('model'):
            for stratum in ['all_original','all_valid_proxy']+strata+['>100% incompatible','undefined']:
                idx=g.index
                sub=g if stratum=='all_original' else g[valid.loc[idx]] if stratum=='all_valid_proxy' else g[bins.loc[idx].eq(stratum)]
                sub=sub.copy()
                sub['phasable_frac']=proxy.loc[sub.index]
                sub['fraction_bin']=bins.loc[sub.index]
                result=compare(sub)
                if result.empty:continue
                result=add_ratios(result)
                result['proxy_scale']=scale;result['model']=model;result['stratum']=stratum
                metrics.append(result)
                v=result[result.paired_all_four]
                q=v.sr_ratio_A2_over_D2/v.lr_ratio_A2_over_D2
                q=q[np.isfinite(q)&(q>0)]
                rec=dict(proxy_scale=scale,model=model,stratum=stratum,n_rows=len(sub),n_genes=len(v),n_Q=len(q),median_Q=q.median(),fraction_Q_gt1=(q>1).mean())
                for e in ENDPOINTS:rec[e+'_median']=v[e].median()
                summary.append(rec)
    m.to_csv(out/'rows.tsv.gz',sep='\t',index=False)
    pd.concat(metrics,ignore_index=True).to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    s=pd.DataFrame(summary);s.to_csv(out/'summary.tsv',sep='\t',index=False)
    report=['# SR proxy-stratified comparison','',
        'Exploratory only. Raw proxy = phASER informative fragments / RNASeQC total read ends. '
        '2x is a unit-conversion sensitivity assuming two counted ends per fragment, not an exact fraction. '
        'Filters and annotations also differ. Values >100% are separate, never clipped. '+
        ('Empirical quartiles are calculated across unique matched gene-sample rows with finite SR proxy in [0,1]. '
         'Ties remain in the lower bin; no LR cutoff is used. ' if a.quartiles else 'The >75% valid bin ends at 100%. ')+
        'Strata apply to gene-sample rows; each stratum recomputes '
        'gene-tissue means without SD scaling on identical SR/LR rows. Genes may occur in multiple strata. '
        'Q is the per-gene R_SR/R_LR; no phase-score filter is applied.','',
        '| Proxy multiplier | Stratum | Rows | Genes | LR average | LR contrast | SR average | SR contrast | Median Q |',
        '|---|---|---:|---:|---:|---:|---:|---:|---:|']
    for r in s.to_dict('records'):
        report.append('| '+str(r['proxy_scale'])+' | '+r['stratum']+' | '+str(r['n_rows'])+' | '+str(r['n_genes'])+' | '+' | '.join(f'{r[k]:.3f}' for k in [e+'_median' for e in ENDPOINTS]+['median_Q'])+' |')
    if cutoffs:
        pd.DataFrame(cutoffs).to_csv(out/'quartile_cutoffs.tsv',sep='\t',index=False)
        report+=['','SR proxy quartile thresholds: '+', '.join(f'P{r["percentile"]} = {r["proxy_cutoff"]:.8f} ({100*r["proxy_cutoff"]:.4f}%)' for r in cutoffs)+'.']
        print(pd.DataFrame(cutoffs).to_string(index=False))
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.rows,a.audit],dict(exact_fraction=False,scales=[1] if a.quartiles else [1,2],clip=False,empirical_quartiles=a.quartiles,cutoffs=cutoffs),dict(rows=len(m)))
    print(s.to_string(index=False))


if __name__=='__main__':main()
