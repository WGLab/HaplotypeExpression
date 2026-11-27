"""Recompute Fig2e on Fig2d's exact collection and audit magnitude vs correlation."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
r=root/'runs'; out=r/'fig2e_matched485_2026-10-16'; out.mkdir(exist_ok=True)
keys=['model','sample_id','gene_id','tissue','reference_query_id']
k=pd.read_csv(r/'two_haplotype_background_2026-10-16/observations.tsv.gz',sep='\t')[keys]
allrows=pd.read_csv(r/'reference_personal_correlation_2026-10-14/paired_input.tsv.gz',sep='\t')
d=k.merge(allrows,on=keys,validate='one_to_one'); assert (d.groupby('model').size()==485).all()
assert np.allclose(d.D11,d.E_ref+d.B+d.I)
d.to_csv(out/'observations.tsv.gz',sep='\t',index=False)
rows=[];differences=[];diag=[]
for model,z in d.groupby('model'):
 z=z.reset_index(drop=True)
 vals=z[['E_ref','B','D11']].to_numpy(); arms=['Target only','Background only','Target + background']
 for j,arm in enumerate(arms):
  x=vals[:,j]; diag.append(dict(model=model,arm=arm,n=len(z),median_abs=np.median(abs(x)),mean=x.mean(),sd=x.std(ddof=1),q95_abs=np.quantile(abs(x),.95),max_abs=max(abs(x))))
 groups=[g.index.to_numpy() for _,g in z.groupby('gene_id')]
 rng=np.random.default_rng(20261016)
 indices=[np.concatenate([groups[j] for j in rng.integers(len(groups),size=len(groups))]) for _ in range(2000)]
 for platform in ['SR','LR']:
  y=np.log2((z[platform+'_H1']+.5)/(z[platform+'_H2']+.5)).to_numpy()
  point=np.array([np.corrcoef(vals[:,j],y)[0,1] for j in range(3)])
  boot=np.array([[np.corrcoef(vals[ix,j],y[ix])[0,1] for j in range(3)] for ix in indices])
  for j,arm in enumerate(arms):
   lo,hi=np.quantile(boot[:,j],[.025,.975]); rows.append(dict(model=model,platform=platform,arm=arm,n=len(z),r=point[j],low=lo,high=hi,cov_with_measured=np.cov(vals[:,j],y)[0,1]))
  for j,k2 in [(2,0),(2,1),(0,1)]:
   lo,hi=np.quantile(boot[:,j]-boot[:,k2],[.025,.975]); differences.append(dict(model=model,platform=platform,comparison=arms[j]+' minus '+arms[k2],delta=point[j]-point[k2],low=lo,high=hi))
for name,rs in [('correlations',rows),('paired_differences',differences),('amplitude_diagnostics',diag)]:
 df=pd.DataFrame(rs); df.to_csv(out/(name+'.tsv'),sep='\t',index=False); print('\n'+name+'\n'+df.round(5).to_string(index=False))
(out/'README.txt').write_text('Exact Fig2d collection:485 observations/model. Pearson correlations pool signed contrasts as in Fig2e. Observed log2((H1+.5)/(H2+.5)). 2000 paired gene-cluster bootstrap draws, seed20261016; shared draws across arms/platforms. 95% percentile intervals. No manuscript or figure changes. Amplitude and SD are distinct estimands; decomposition verified D11=E_ref+B+I.\n')
