import os
os.environ['OPENBLAS_NUM_THREADS']='2'
from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from scipy.stats import pearsonr
S=Path(__file__).resolve().parents[1]
P=S/'results_transfer/2026-10-16_mage_subset200'; O=S/'runs/mage_subset200_evaluation_2026-10-16';O.mkdir(exist_ok=True,parents=True)
models=['alphagenome','borzoi','enformer','predixcan']
L=pd.read_csv(P/'labels_frozen.tsv.gz',sep='\t').sort_values(['gene_id','donor_id']).reset_index(drop=True)
assert not L.duplicated(['donor_id','gene_id']).any()
assert (L.n_H1+L.n_H2>=20).all() and L.phase_status.eq('wgs_aligned').all()
a=np.log2(1+L.total_cpm.to_numpy()/2);d=np.log2((L.n_H1.to_numpy()+.5)/(L.n_H2.to_numpy()+.5))
f=(L.n_H1.to_numpy()+.5)/(L.n_H1.to_numpy()+L.n_H2.to_numpy()+1)
h1=np.log2(1+L.total_cpm.to_numpy()*f);h2=np.log2(1+L.total_cpm.to_numpy()*(1-f))
donors=sorted(L.donor_id.unique());dc=pd.Categorical(L.donor_id,categories=donors).codes
sel=np.random.default_rng(20261013).integers(0,2,(len(donors),500))==0
pd.DataFrame(sel.astype(int),index=donors).to_csv(O/'donor_haplotype_choices.tsv.gz',sep='\t')
index=pd.MultiIndex.from_frame(L[['donor_id','gene_id']]);pred={};valid={};coverage=[]
for m in models:
 p=pd.read_csv(P/f'pred_{m}.tsv.gz',sep='\t',low_memory=False)
 assert len(p)==len(L) and not p.duplicated(['donor_id','gene_id']).any()
 p=p.set_index(['donor_id','gene_id']).reindex(index)
 ok=p.status.eq('complete' if m=='predixcan' else 'ok').to_numpy()
 if m=='predixcan':
  x=p.S_H1.to_numpy();y=p.S_H2.to_numpy();av=p.predicted_average.to_numpy();de=p.predicted_contrast.to_numpy()
  assert np.allclose(av[ok],(x[ok]+y[ok])/2) and np.allclose(de[ok],x[ok]-y[ok])
 else:
  x=p.prediction_H1.to_numpy();y=p.prediction_H2.to_numpy()
  assert (x[ok]>=0).all() and (y[ok]>=0).all()
  av=np.log2(1+(x+y)/2);de=np.log2((x+1e-6)/(y+1e-6));x=np.log2(1+x);y=np.log2(1+y)
 pred[m]=(av,de,x,y); valid[m]=ok & np.isfinite(np.stack([av,de,x,y])).all(axis=0)
 coverage.append(dict(model=m,ok_rows=int(valid[m].sum()),status_counts=p.status.value_counts().to_dict()))
print('loaded',flush=True)
summary=[]; audits=[]
def run(name,ms,mask,single):
 rows=np.flatnonzero(mask); sub=L.iloc[rows];counts=sub.groupby('gene_id').size(); gg=counts[counts>=20].index
 rows=rows[sub.gene_id.isin(gg).to_numpy()];sub=L.iloc[rows];genes=sub.gene_id.unique()
 codes=pd.factorize(sub.gene_id,sort=False)[0];starts=np.r_[0,np.flatnonzero(np.diff(codes))+1];n=np.diff(np.r_[starts,len(rows)])
 def center(x):
  out=x-np.add.reduceat(x,starts,axis=0)[codes]/(n[codes] if x.ndim==1 else n[codes,None])
  scale=np.maximum.reduceat(np.abs(x),starts,axis=0)[codes]
  out[np.abs(out)<=64*np.finfo(float).eps*scale]=0
  return out
 def corr(x,y):
  x=center(x);y=center(y)
  with np.errstate(invalid='ignore',divide='ignore'):
   return np.clip(np.add.reduceat(x*y,starts,axis=0)/np.sqrt(np.add.reduceat(x*x,starts,axis=0)*np.add.reduceat(y*y,starts,axis=0)),-1,1)
 results={};keep=np.ones(len(genes),bool)
 for m in ms:
  av,de,x,y=[v[rows] for v in pred[m]]
  ra=corr(av,a[rows]);rd=corr(de,d[rows]);rh=np.empty((len(genes),500)) if single else None
  if single:
   for j in range(0,500,5):
    choose=sel[dc[rows],j:j+5]
    ph=np.where(choose,x[:,None],y[:,None]);oh=np.where(choose,h1[rows,None],h2[rows,None])
    rh[:,j:j+5]=corr(ph,oh)
  # independent numerical check of grouped correlation for a representative nonconstant gene
  ix=np.flatnonzero(np.isfinite(ra)&np.isfinite(rd))[0]; sl=slice(starts[ix],starts[ix]+n[ix])
  assert np.allclose(ra[ix],pearsonr(av[sl],a[rows][sl]).statistic,atol=1e-10)
  keep &= np.isfinite(ra)&np.isfinite(rd)
  if single:keep &=np.isfinite(rh).all(axis=1)
  results[m]=(ra,rd,rh)
  print(name,m,'computed',flush=True)
 pd.DataFrame({'gene_id':genes,'n_donors':n,'retained':keep}).to_csv(O/f'{name}_gene_eligibility.tsv',sep='\t',index=False)
 L.iloc[rows][['gene_id','donor_id','sample_id']].assign(gene_retained=keep[codes]).to_csv(O/f'{name}_matched_rows.tsv.gz',sep='\t',index=False)
 for m,(ra,rd,rh) in results.items():
  g=pd.DataFrame({'gene_id':genes[keep],'n_donors':n[keep],'r_mean':ra[keep],'r_contrast':rd[keep]})
  if single:
   g['r_single_mean_over_draws']=rh[keep].mean(axis=1)
   np.savez_compressed(O/f'{name}_{m}_single.npz',gene_id=genes[keep],r=rh[keep])
  g.to_csv(O/f'{name}_{m}_gene_metrics.tsv.gz',sep='\t',index=False)
  rec=dict(set=name,model=m,n_genes=int(keep.sum()),n_rows=int(n[keep].sum()),donors=int(sub.loc[keep[codes],'donor_id'].nunique()),median_donors=float(np.median(n[keep])),median_r_mean=float(np.median(ra[keep])),median_r_contrast=float(np.median(rd[keep])),mean_delta=float(np.mean(rd[keep]-ra[keep])),fraction_contrast_gt_mean=float(np.mean(rd[keep]>ra[keep])))
  if single:rec['median_r_single']=float(np.median(rh[keep],axis=0).mean())
  summary.append(rec)
 pd.DataFrame(summary).to_csv(O/'summary.tsv',sep='\t',index=False)
for m in models:run('own_'+m,[m],valid[m],False)
run('three_model_common',models[:3],np.logical_and.reduce([valid[m] for m in models[:3]]),True)
run('four_model_common',models,np.logical_and.reduce([valid[m] for m in models]),True)
meta=dict(source_commit='af95438',min_donors=20,seed=20261013,draws=500,coverage=coverage,transforms={'observed_A':'log2(1+total_cpm/2)','observed_D':'log2((n_H1+.5)/(n_H2+.5))','observed_H':'log2(1+total_cpm*(n_H+.5)/(depth+1))','DNA':'A=log2(1+(p1+p2)/2), D=log2((p1+1e-6)/(p2+1e-6)), H=log2(1+pH)','linear':'signed A/H/D unchanged'},notes=['Per-gene Pearson across donors in one cell type, no pooling genes or tissues.','Own-model sets require finite A/D; common sets additionally finite single-haplotype r in every draw and every included model.','500 random hap choices are sensitivity draws, not biological replicates.','Descriptive first pass, no significance tests or bootstrap intervals yet.'],sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in P.glob('*.tsv.gz') if p.name.startswith(('labels_','pred_'))})
(O/'run.json').write_text(json.dumps(meta,indent=2))
print(pd.DataFrame(summary).to_string(index=False),flush=True)
