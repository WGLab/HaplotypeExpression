"""Paired donor bootstrap of MAGE mean/contrast correlations on fixed common sets."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
from pathlib import Path
import numpy as np
import pandas as pd
S=Path(__file__).resolve().parents[1];P=S/'results_transfer/2026-10-16_mage_subset200';O=S/'runs/mage_subset200_evaluation_2026-10-16'
L=pd.read_csv(P/'labels_frozen.tsv.gz',sep='\t');donors=sorted(L.donor_id.unique());rng=np.random.default_rng(20261016)
w=rng.multinomial(len(donors),np.full(len(donors),1/len(donors)),size=500).T.astype(float)
np.save(O/'bootstrap_donor_weights.npy',w)
L=L.set_index(['gene_id','donor_id'])
records=[]
def mm(x,y):
    # Some local BLAS builds emit spurious floating-point flags. Check values
    # and independently verify a row subset without BLAS on every product.
    assert np.isfinite(x).all() and np.isfinite(y).all()
    with np.errstate(divide='ignore',over='ignore',invalid='ignore'):
        z=x@y
    assert np.isfinite(z).all()
    ix=np.linspace(0,len(x)-1,min(16,len(x)),dtype=int)
    assert np.allclose(z[ix],np.einsum('ij,jk->ik',x[ix],y,optimize=False),rtol=1e-10,atol=1e-10)
    return z
for name,models in [('three_model_common',['alphagenome','borzoi','enformer']),('four_model_common',['alphagenome','borzoi','enformer','predixcan'])]:
 rows=pd.read_csv(O/f'{name}_matched_rows.tsv.gz',sep='\t');rows=rows[rows.gene_retained]
 idx=pd.MultiIndex.from_frame(rows[['gene_id','donor_id']]);labs=L.reindex(idx);genes=sorted(rows.gene_id.unique());gi=pd.Categorical(rows.gene_id,categories=genes).codes;di=pd.Categorical(rows.donor_id,categories=donors).codes
 present=np.zeros((len(genes),len(donors)));present[gi,di]=1
 def dense(v):
  z=np.zeros_like(present);z[gi,di]=v
  z=(z-z.sum(axis=1,keepdims=True)/present.sum(axis=1,keepdims=True))*present
  scale=np.max(abs(z),axis=1,keepdims=True);return z/np.where(scale>0,scale,1)
 ya=dense(np.log2(1+labs.total_cpm.to_numpy()/2));yd=dense(np.log2((labs.n_H1.to_numpy()+.5)/(labs.n_H2.to_numpy()+.5)))
 for m in models:
  p=pd.read_csv(P/f'pred_{m}.tsv.gz',sep='\t',low_memory=False).set_index(['gene_id','donor_id']).reindex(idx)
  if m=='predixcan':a=p.predicted_average.to_numpy();d=p.predicted_contrast.to_numpy()
  else:
   x=p.prediction_H1.to_numpy();y=p.prediction_H2.to_numpy();a=np.log2(1+(x+y)/2);d=np.log2((x+1e-6)/(y+1e-6))
  xa=dense(a);xd=dense(d)
  for start in range(0,500,50):
   weights=w[:,start:start+50];n=mm(present,weights);unique=mm(present,(weights>0).astype(float))
   def corr(x,y):
    sx=mm(x,weights);sy=mm(y,weights);xx=mm(x*x,weights)-sx*sx/n;yy=mm(y*y,weights)-sy*sy/n;xy=mm(x*y,weights)-sx*sy/n
    with np.errstate(invalid='ignore',divide='ignore'):r=np.clip(xy/np.sqrt(xx*yy),-1,1)
    r[(unique<3)|(xx<1e-12)|(yy<1e-12)]=np.nan
    return r
   ra=corr(xa,ya);rd=corr(xd,yd);ok=np.isfinite(ra)&np.isfinite(rd);ra[~ok]=np.nan;rd[~ok]=np.nan
   for j in range(ra.shape[1]):records.append(dict(set=name,model=m,draw=start+j,finite_genes=int(ok[:,j].sum()),mean_delta=float(np.nanmean(rd[:,j]-ra[:,j])),median_mean=float(np.nanmedian(ra[:,j])),median_contrast=float(np.nanmedian(rd[:,j])),difference_of_medians=float(np.nanmedian(rd[:,j])-np.nanmedian(ra[:,j]))))
  print('bootstrap',name,m,flush=True)
d=pd.DataFrame(records);d.to_csv(O/'bootstrap_draws.tsv.gz',sep='\t',index=False)
summary=[]
for (name,m),g in d.groupby(['set','model']):
 r=dict(set=name,model=m,n_bootstrap=500,min_finite_genes=int(g.finite_genes.min()))
 for col in ['mean_delta','median_mean','median_contrast','difference_of_medians']:
  r[col+'_lo'],r[col+'_hi']=np.quantile(g[col],[.025,.975])
 summary.append(r)
pd.DataFrame(summary).to_csv(O/'bootstrap_summary.tsv',sep='\t',index=False)
print(pd.DataFrame(summary).to_string(index=False))
