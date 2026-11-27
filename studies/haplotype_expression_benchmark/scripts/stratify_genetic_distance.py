#!/usr/bin/env python3
"""Distance strata of all direction-contributing heterozygous high-PIP SNVs."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
r=root/'runs/genetic_direction_2026-10-13'
d=pd.read_csv(root/'runs/finemap_confirmed_2026-10-13/merged_all_candidates.tsv.gz',sep='\t')
h=d[d.status.eq('phased_heterozygous')].copy()
# Actual model anchors must agree before assigning a common distance stratum.
assert (h.alphagenome_tss==h.borzoi_tss).all() and (h.alphagenome_tss==h.enformer_tss).all()
h['distance']=abs(h.pos1-1-h.alphagenome_tss)
a=h.groupby(['sample_id','gene_id']).distance.agg(['min','max']).reset_index()
results=[];counts=[]
for subset in ['LR_validated','SR_validated','both_validated','either_validated']:
 x=pd.read_csv(r/f'common_window_{subset}.tsv.gz',sep='\t').merge(a,on=['sample_id','gene_id'],validate='one_to_one')
 for cutoff in [10000,20000,50000]:
  x['distance_stratum']=np.where(x['max']<=cutoff,'Proximal',np.where(x['min']>cutoff,'Distal','Mixed'))
  if cutoff==20000:x.to_csv(r/f'distance20kb_{subset}.tsv.gz',sep='\t',index=False)
  for stratum in ['Proximal','Distal','Mixed']:
   z=x[x.distance_stratum.eq(stratum)]
   counts.append(dict(subset=subset,cutoff=cutoff,stratum=stratum,n=len(z),genes=z.gene_id.nunique(),donors=z.donor_id.nunique()))
   if z.empty:continue
   for model in ['alphagenome','borzoi','enformer','predixcan']:
    score=np.where(z[model].eq(0),.5,(z[model]*z.genetic_direction>0).astype(float))
    t=pd.DataFrame({'donor':z.donor_id,'score':score}).groupby('donor').score.agg(['sum','count'])
    rng=np.random.default_rng(20261013);w=rng.multinomial(len(t),np.ones(len(t))/len(t),2000)
    b=np.einsum('ij,j->i',w,t['sum'])/np.einsum('ij,j->i',w,t['count'])
    results.append(dict(subset=subset,cutoff=cutoff,stratum=stratum,model=model,n=len(z),genes=z.gene_id.nunique(),accuracy=score.mean(),ci_low=np.quantile(b,.025),ci_high=np.quantile(b,.975)))
pd.DataFrame(results).to_csv(r/'distance_summary.tsv',sep='\t',index=False)
pd.DataFrame(counts).to_csv(r/'distance_counts.tsv',sep='\t',index=False)
print(pd.DataFrame(counts).query('cutoff==20000').to_string(index=False))
print(pd.DataFrame(results).query('cutoff==20000 and subset=="both_validated"').to_string(index=False))
