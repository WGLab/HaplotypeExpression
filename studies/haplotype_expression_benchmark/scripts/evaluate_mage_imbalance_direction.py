"""MAGE supplementary magnitude/direction analysis, mirroring Figure 1d/e."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

S=Path(__file__).resolve().parents[1]
P=S/'results_transfer/2026-10-16_mage_subset200'
O=S/'runs/mage_imbalance_direction_2026-10-16'
O.mkdir(parents=True,exist_ok=True)
models=['alphagenome','borzoi','enformer','predixcan']
keys=['donor_id','gene_id']
l=pd.read_csv(P/'labels_frozen.tsv.gz',sep='\t',usecols=keys+['n_H1','n_H2','phase_status'])
assert not l.duplicated(keys).any()
assert l.phase_status.eq('wgs_aligned').all()
depth=(l.n_H1+l.n_H2).to_numpy()
assert (depth>=20).all()
idx=pd.MultiIndex.from_frame(l[keys])
valid={}; raw={}; signed={}; coverage=[]
for m in models:
 cols=keys+(['S_H1','S_H2','predicted_contrast','status'] if m=='predixcan' else ['prediction_H1','prediction_H2','status'])
 p=pd.read_csv(P/f'pred_{m}.tsv.gz',sep='\t',usecols=cols)
 assert not p.duplicated(keys).any() and len(p)==len(l)
 p=p.set_index(keys).reindex(idx)
 if m=='predixcan':
  x=p.S_H1.to_numpy();y=p.S_H2.to_numpy()
  ok=p.status.eq('complete').to_numpy() & np.isfinite(x)&np.isfinite(y)
  assert np.allclose((x-y)[ok],p.predicted_contrast.to_numpy()[ok])
 else:
  x=p.prediction_H1.to_numpy();y=p.prediction_H2.to_numpy()
  ok=p.status.eq('ok').to_numpy() & np.isfinite(x)&np.isfinite(y)&(x>=0)&(y>=0)
 raw[m]=(x,y);signed[m]=np.sign(x-y);valid[m]=ok
 coverage.append(dict(model=m,complete_rows=int(ok.sum())))
obs_p=l.n_H1.to_numpy()/depth
obs_sign=np.sign(l.n_H1.to_numpy()-l.n_H2.to_numpy())
obs_imb=np.abs(obs_p-.5)
# Amplitude: three DNA models and measurement on exactly the same rows.
amp=np.logical_and.reduce([valid[m] & ((raw[m][0]+raw[m][1])>0) for m in models[:3]])
# Direction: all complete four-model rows; retain constant predictors and exact ties.
direction=np.logical_and.reduce([valid[m] for m in models])
l.loc[amp,keys].to_csv(O/'amplitude_common_keys.tsv.gz',sep='\t',index=False)
l.loc[direction,keys].to_csv(O/'direction_common_keys.tsv.gz',sep='\t',index=False)
summary=[];density=[]
edges=np.linspace(0,.5,2001);centers=(edges[:-1]+edges[1:])/2;step=edges[1]-edges[0]
for name in models[:3]+['measured']:
 if name=='measured':v=obs_imb[amp]
 else:
  x,y=raw[name];v=np.abs(x[amp]/(x[amp]+y[amp])-.5)
 assert np.isfinite(v).all() and (v>=0).all() and (v<=.5).all()
 q1,med,q3=np.quantile(v,[.25,.5,.75]);iqr=q3-q1
 low=v[v>=q1-1.5*iqr].min();high=v[v<=q3+1.5*iqr].max()
 summary.append(dict(source=name,n_rows=len(v),n_genes=l.loc[amp,'gene_id'].nunique(),n_donors=l.loc[amp,'donor_id'].nunique(),mean=v.mean(),median=med,q25=q1,q75=q3,ymin=low,ymax=high,min=v.min(),max=v.max()))
 # Binned Gaussian KDE with reflection at 0 and 0.5; same bandwidth as Fig. 1d.
 h,_=np.histogram(v,bins=edges)
 den=gaussian_filter1d(h.astype(float)/(len(v)*step),sigma=.008/step,mode='reflect',truncate=5)
 assert np.isclose((den*step).sum(),1,atol=1e-8)
 density.append(pd.DataFrame(dict(source=name,imbalance=centers,density=den,scaled_density=den/den.max())))
pd.DataFrame(summary).to_csv(O/'amplitude_summary.tsv',sep='\t',index=False)
pd.concat(density).to_csv(O/'amplitude_density.tsv',sep='\t',index=False)
# Global donor bootstrap weights are reused for all models/bins.
donors=sorted(l.loc[direction,'donor_id'].unique())
rng=np.random.default_rng(20261016)
w=rng.multinomial(len(donors),np.ones(len(donors))/len(donors),size=2000)
np.save(O/'donor_bootstrap_weights.npy',w)
donor_codes=pd.Categorical(l.donor_id,categories=donors).codes
bins=[0,.025,.05,.10,.20,.50]
records=[];boot_records=[]
for j in range(5):
 mask=direction & (obs_imb>bins[j]) & (obs_imb<=bins[j+1])
 codes=donor_codes[mask];n=len(codes)
 assert n>0 and (codes>=0).all()
 counts=np.bincount(codes,minlength=len(donors))
 den=np.einsum('bi,i->b',w,counts)
 assert (den>0).all()
 for m in models:
  sg=signed[m][mask]; truth=obs_sign[mask]
  score=np.where(sg==0,.5,(sg==truth).astype(float))
  sums=np.bincount(codes,weights=score,minlength=len(donors))
  boots=np.einsum('bi,i->b',w,sums)/den
  assert np.isclose(score.mean(),sums.sum()/counts.sum())
  assert np.isclose(boots[0],np.average(score,weights=w[0,codes]))
  lo,hi=np.quantile(boots,[.025,.975])
  records.append(dict(model=m,bin_index=j,imbalance_bin=f'({bins[j]},{bins[j+1]}]',n_rows=n,n_genes=l.loc[mask,'gene_id'].nunique(),n_donors=l.loc[mask,'donor_id'].nunique(),accuracy=score.mean(),ci_low=lo,ci_high=hi,predicted_ties=int((sg==0).sum()),strict_accuracy=float((sg==truth).mean()),median_depth=np.median(depth[mask]),observed_H1_higher_fraction=(truth>0).mean()))
  boot_records.append(pd.DataFrame(dict(model=m,bin_index=j,draw=np.arange(2000),accuracy=boots)))
pd.DataFrame(records).to_csv(O/'direction_summary.tsv',sep='\t',index=False)
pd.concat(boot_records).to_csv(O/'direction_bootstrap.tsv.gz',sep='\t',index=False)
meta=dict(amplitude_rows=int(amp.sum()),amplitude_genes=int(l.loc[amp,'gene_id'].nunique()),direction_rows=int(direction.sum()),direction_genes=int(l.loc[direction,'gene_id'].nunique()),direction_balanced_rows=int((direction & (obs_sign==0)).sum()),donors=len(donors),coverage=coverage,seed=20261016,bootstrap_draws=2000,bin_edges=bins,amplitude_definition='abs(H1/(H1+H2)-0.5), raw reads or raw nonnegative model outputs, no pseudocount. PrediXcan signed scores have no amplitude proportion.',eligibility='Frozen MAGE depth>=20 and source genes>=20 donors. Amplitude: valid positive-total predictions for all three DNA models. Direction: complete predictions for all four models. No additional per-gene donor or nonconstant-correlation selection; contrasts are within individuals.',direction_definition='sign(prediction_H1-prediction_H2) against sign(n_H1-n_H2). Exact measured balances excluded; prediction ties remain with half credit, strict accuracy also exported.',uncertainty='2000 shared donor-cluster resamples; percentile 95% CI conditional on observed genes and fixed bins.',density='Reflected binned Gaussian KDE: bandwidth .008, bin width .00025, reflection on [0,.5], each violin scaled to its own maximum. Box summaries use full unbinned data.',notes=['MAGE short-read data only. Public GTEx v8 EBV lymphocyte PrediXcan weights; no MAGE training.','These within-individual sets differ from Fig. 1c correlation-eligible genes.','Observed imbalance includes read-sampling/technical variation; amplitude difference is not calibrated causal-effect underestimation.'],sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in [P/'labels_frozen.tsv.gz']+[P/f'pred_{m}.tsv.gz' for m in models]})
(O/'run.json').write_text(json.dumps(meta,indent=2)+'\n')
print(pd.DataFrame(summary).to_string(index=False))
print(pd.DataFrame(records).to_string(index=False))
print(json.dumps({k:meta[k] for k in ['amplitude_rows','amplitude_genes','direction_rows','direction_genes','direction_balanced_rows','donors']}))
