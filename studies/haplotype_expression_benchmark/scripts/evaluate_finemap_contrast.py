#!/usr/bin/env python3
"""Model-blind ASE subsets of confirmed fine-mapped eQTL heterozygotes."""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--out',required=True)
a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(a.input,sep='\t');results=[];cases=[];counts=[]
for scope,base in [('single_signal',d[d.single_signal_primary]),('all_high_pip',d)]:
    # Several fine-mapped SNVs must not give one measurement multiple votes.
    base=base.sort_values('pip',ascending=False).drop_duplicates(['sample_id','gene_id']).copy()
    both=base.LR_supported_imbalance & base.SR_supported_imbalance
    counts.append(dict(scope=scope,n=len(base),LR_only=int((base.LR_supported_imbalance & ~base.SR_supported_imbalance).sum()),SR_only=int((base.SR_supported_imbalance & ~base.LR_supported_imbalance).sum()),both_same=int(base.dual_supported_same_direction.sum()),both_opposite=int((both & ~base.dual_supported_same_direction).sum()),neither=int((~base.LR_supported_imbalance & ~base.SR_supported_imbalance).sum())))
    for subset,mask,platform in [('LR_supported',base.LR_supported_imbalance,'LR'),('SR_supported',base.SR_supported_imbalance,'SR'),('dual_same_LR',base.dual_supported_same_direction,'LR'),('dual_same_SR',base.dual_supported_same_direction,'SR')]:
        x=base[mask].copy(); x['scope']=scope;x['subset']=subset;cases.append(x)
        donors=sorted(x.donor_id.unique());rng=np.random.default_rng(20261013)
        weights=rng.multinomial(len(donors),np.ones(len(donors))/len(donors),size=2000)
        for m in ['alphagenome','borzoi','enformer','predixcan']:
            pred=x[m].to_numpy();obs=x[platform+'_p'].to_numpy()-.5
            score=np.where(pred==0,.5,(pred*obs>0).astype(float))
            tmp=pd.DataFrame({'donor_id':x.donor_id.to_numpy(),'score':score}).groupby('donor_id').score.agg(['sum','count']).reindex(donors)
            boot=np.einsum('ij,j->i',weights,tmp['sum'].to_numpy())/np.einsum('ij,j->i',weights,tmp['count'].to_numpy())
            assert np.isfinite(boot).all() and ((boot>=0)&(boot<=1)).all()
            row=dict(scope=scope,subset=subset,platform=platform,model=m,n=len(x),genes=x.gene_id.nunique(),donors=len(donors),direction_accuracy=score.mean(),ci_low=np.quantile(boot,.025),ci_high=np.quantile(boot,.975),predicted_ties=int((pred==0).sum()),median_observed_abs_p=float(np.median(abs(obs))),median_abs_model_contrast=float(np.median(abs(pred))))
            if m!='predixcan':
                amp=abs(x[m+'_implied_p'].to_numpy()-.5)
                row.update(median_model_abs_p=np.median(amp),fraction_model_within_1pp=np.mean(amp<=.01),fraction_model_within_2p5pp=np.mean(amp<=.025),fraction_model_at_least_10pp=np.mean(amp>=.1),n_candidate_outside_input=int((~x[m+'_in_input_window']).sum()))
            results.append(row)
pd.DataFrame(results).to_csv(out/'model_summary.tsv',sep='\t',index=False)
pd.DataFrame(counts).to_csv(out/'measurement_overlap.tsv',sep='\t',index=False)
pd.concat(cases).to_csv(out/'evaluated_rows.tsv.gz',sep='\t',index=False)
(out/'interpretation.json').write_text(json.dumps({'bootstrap':'2000 donor cluster resamples; fixed measurement-selected subsets','seed':20261013,'amplitude':'DNA implied p = logistic2(existing log2 haplotype output ratio); diagnostic, not calibrated allelic read probability','predixcan':'Signed genetic score; no implied p; training overlap unresolved','primary':'Single credible set and single PIP>=0.9 SNV, WGS confirmed heterozygote. Selection independent of model predictions.','all_high_pip':'One vote per sample-gene; highest PIP candidate retained only for table/window annotation.','no_causal_claim':'These are full-haplotype predictions; candidate SNV sensitivity requires ablation.'},indent=2)+'\n')
print(pd.DataFrame(counts).to_string(index=False))
r=pd.DataFrame(results);print(r[r.scope.eq('single_signal')].to_string(index=False))
