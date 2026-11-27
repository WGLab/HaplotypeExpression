"""Compare legacy cohort Beta shrinkage with +0.5 on fixed SR/LR strata."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .sr_lr_evaluate import compare, ENDPOINTS
from .gene_evaluate import BINS
from .tables import new_output, provenance


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rows', type=Path, required=True)
    p.add_argument('--prior', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    a=p.parse_args(); out=new_output(a.out)
    prior=pd.read_csv(a.prior).set_index('label').loc['pooled']
    alpha,beta=float(prior.a_hat),float(prior.b_hat)
    rows=pd.read_csv(a.rows,sep='\t')
    rows=rows[~rows.donor_id.eq('GTEX-WY7C')].copy()
    assert not rows.duplicated(['sample_id','gene_id','model']).any()
    # Correct average to total/2; incoming averages are log2(1+CPM).
    for col in ['observed_average','sr_average']:
        rows[col]=np.log2(1+np.expm1(rows[col]*np.log(2))/2)
    arms={'half':(.5,.5),'legacy_beta':(alpha,beta)}
    masks={'all':np.ones(len(rows),dtype=bool)}
    masks.update({'LR_'+b:rows.fraction_bin.eq(b) for b in BINS})
    if 'sr_quartile' in rows:
        masks.update({'SR_'+q:rows.sr_quartile.eq(q) for q in ['Q1','Q2','Q3','Q4']})
    summaries=[]; metrics=[]
    for stratum,mask in masks.items():
        results={}
        for arm,(aa,bb) in arms.items():
            x=rows.loc[mask].copy()
            x['observed_contrast']=np.log2((x.n_H1+aa)/(x.n_H2+bb))
            x['sr_log2_contrast']=np.log2((x.sr_n_H1+aa)/(x.sr_n_H2+bb))
            for model,g in x.groupby('model'):
                results[arm,model]=compare(g)
        for dims in [2,5,10]:
            sets=[set(r.loc[r.paired_all_four & r.n_within_group_dimensions.ge(dims),'gene_id']) for r in results.values()]
            common=set.intersection(*sets)
            for (arm,model),r in results.items():
                v=r[r.gene_id.isin(common)].copy()
                v['arm']=arm;v['model']=model;v['stratum']=stratum;v['min_dimensions']=dims
                metrics.append(v)
                rec=dict(arm=arm,model=model,stratum=stratum,min_dimensions=dims,n_genes=len(v))
                for e in ENDPOINTS:rec[e+'_median']=v[e].median()
                summaries.append(rec)
    s=pd.DataFrame(summaries);s.to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.concat(metrics,ignore_index=True).to_csv(out/'gene_metrics.tsv.gz',sep='\t',index=False)
    provenance(out,[a.rows,a.prior],dict(priors=arms,excluded_donor='GTEX-WY7C',average='log2(1+CPM/2)',centering='gene-tissue mean only',strata='fixed input strata; no prior added to phasability or eligibility',comparison='common genes across both models and both arms',legacy_prior='brain cohort sensitivity, not refitted'),dict(rows=len(rows)))
    print(s[s.min_dimensions.eq(2)].to_string(index=False))


if __name__=='__main__':main()
