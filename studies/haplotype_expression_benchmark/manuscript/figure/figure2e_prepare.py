"""Paired three-arm contrast correlations and gene-cluster bootstrap intervals."""
from pathlib import Path
import numpy as np
import pandas as pd
f=Path(__file__).resolve().parent
r=f.parents[1]/'runs/reference_personal_correlation_2026-10-14'
d=pd.read_csv(r/'paired_input.tsv.gz',sep='\t')
# Use the exact matched-control intersection plotted in panel d.
keys=['model','sample_id','gene_id','tissue','reference_query_id']
runs=f.parents[1]/'runs'
t=pd.read_csv(runs/'matched_bgcontrols_2026-10-14/targets.tsv.gz',sep='\t')
b=pd.read_csv(runs/'target_hap_background_2026-10-14/observations.tsv.gz',sep='\t')
matched=t[keys].merge(b[keys],on=keys,validate='one_to_one')
d=matched.merge(d,on=keys,validate='one_to_one')
assert (d.groupby('model').size()==485).all()
rng=np.random.default_rng(20261014);rows=[];differences=[]
arms=['Target + background','Background only','Target only']
for platform in ['SR','LR']:
 for model,z in d.groupby('model'):
  z=z.reset_index(drop=True)
  assert len(z)==485 and not z.duplicated(['sample_id','gene_id']).any()
  y=np.log2((z[platform+'_H1']+.5)/(z[platform+'_H2']+.5)).to_numpy()
  vals=z[['D11','D10','E_ref']].to_numpy()
  assert np.isfinite(vals).all() and np.isfinite(y).all()
  chunks=[g.index.to_numpy() for _,g in z.groupby('gene_id')]
  boot=[]
  for _ in range(2000):
   ix=np.concatenate([chunks[j] for j in rng.integers(len(chunks),size=len(chunks))])
   boot.append([np.corrcoef(vals[ix,j],y[ix])[0,1] for j in range(3)])
  boot=np.array(boot);point=[np.corrcoef(vals[:,j],y)[0,1] for j in range(3)]
  for j,arm in enumerate(arms):
   lo,hi=np.quantile(boot[:,j],[.025,.975]);rows.append(dict(platform=platform,model=model,arm=arm,r=point[j],low=lo,high=hi,n=len(z)))
  for j,k in [(0,1),(0,2),(2,1)]:
   lo,hi=np.quantile(boot[:,j]-boot[:,k],[.025,.975]);differences.append(dict(platform=platform,model=model,comparison=arms[j]+' minus '+arms[k],difference=point[j]-point[k],low=lo,high=hi))
pd.DataFrame(rows).to_csv(f/'figure2e_data.tsv',sep='\t',index=False)
pd.DataFrame(differences).to_csv(f/'figure2e_paired_differences.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).round(4).to_string(index=False))
