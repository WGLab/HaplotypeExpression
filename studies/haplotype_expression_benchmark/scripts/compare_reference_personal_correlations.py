"""Paired full-haplotype versus reference-target correlations against RNA."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'runs/reference_personal_correlation_2026-10-14';out.mkdir(exist_ok=True)
p=pd.read_csv(ROOT/'runs/background_2x2_2026-10-14/paired_2x2.tsv.gz',sep='\t')
m=pd.read_csv(ROOT/'runs/genetic_direction_2026-10-13/distance20kb_either_validated.tsv.gz',sep='\t')
keys=['sample_id','gene_id','donor_id','tissue']
assert not m.duplicated(keys).any()
d=p.merge(m[keys+['LR_H1','LR_H2','SR_H1','SR_H2']],on=keys,validate='many_to_one')
assert len(d)==len(p)==2832
rng=np.random.default_rng(20261014)
rows=[];pergene=[]
def corr(x,y):
 return np.corrcoef(x,y)[0,1] if np.std(x)>0 and np.std(y)>0 else np.nan
for platform in ['SR','LR']:
 for model,z0 in d.groupby('model'):
  z=z0.copy();valid=(z[platform+'_H1']+z[platform+'_H2']>0)&z[[platform+'_H1',platform+'_H2']].notna().all(axis=1)
  z=z[valid].copy()
  z['measured_lfc']=np.log2((z[platform+'_H1']+.5)/(z[platform+'_H2']+.5))
  z['measured_p']=z[platform+'_H1']/(z[platform+'_H1']+z[platform+'_H2'])
  z['ref_p']=1/(1+np.exp2(-z.E_ref));z['full_p']=1/(1+np.exp2(-z.D11))
  for scale,cols in [('LFC',['E_ref','D11','measured_lfc']),('proportion',['ref_p','full_p','measured_p'])]:
   for centered in [False,True]:
    x=z.copy()
    if centered:
     group=x.groupby(['gene_id','tissue'])
     x[cols]=x[cols]-group[cols].transform('mean')
     x=x[group.sample_id.transform('size')>=2]
    a,b,y=(x[c].to_numpy() for c in cols)
    r1=corr(a,y);r2=corr(b,y)
    # Cluster bootstrap whole genes, paired across predictions.
    chunks=[v.index.to_numpy() for _,v in x.reset_index(drop=True).groupby('gene_id')]
    delta=[]
    for _ in range(1000):
     ix=np.concatenate([chunks[i] for i in rng.integers(len(chunks),size=len(chunks))])
     delta.append(corr(b[ix],y[ix])-corr(a[ix],y[ix]))
    lo,hi=np.nanquantile(delta,[.025,.975])
    rows.append(dict(platform=platform,model=model,scale=scale,centered_gene_tissue=centered,n=len(x),genes=x.gene_id.nunique(),donors=x.donor_id.nunique(),r_reference=r1,r_personal=r2,delta_personal_minus_reference=r2-r1,delta_ci_low=lo,delta_ci_high=hi))
    if scale=='LFC' and centered:
     for gene,g in x.groupby('gene_id'):
      if len(g)<3 or g.donor_id.nunique()<3 or len(g)-g.tissue.nunique()<2:continue
      rr=corr(g[cols[0]],g[cols[2]]);rp=corr(g[cols[1]],g[cols[2]])
      if np.isfinite(rr) and np.isfinite(rp):pergene.append(dict(platform=platform,model=model,gene_id=gene,n=len(g),donors=g.donor_id.nunique(),r_reference=rr,r_personal=rp))
s=pd.DataFrame(rows);s.to_csv(out/'summary.tsv',sep='\t',index=False)
g=pd.DataFrame(pergene);g.to_csv(out/'per_gene_centered.tsv',sep='\t',index=False)
d.to_csv(out/'paired_input.tsv.gz',sep='\t',index=False)
print(s.round(4).to_string(index=False))
print('Per-gene centered summary:')
print(g.groupby(['platform','model']).agg(genes=('gene_id','size'),median_reference=('r_reference','median'),median_personal=('r_personal','median')).to_string())
(out/'definitions.txt').write_text('944 single-target sample-gene observations, 472 genes, matched across all three models and both input arms. Reference arm retains target on original WGS hap; personal arm is full H1/H2. Observed LFC=log2((H1+0.5)/(H2+0.5)); proportion sensitivity uses raw H1/(H1+H2). No genetic-direction flipping. Pooled correlations across selected observations are not Fig1 per-gene across-donor correlations. Centered analysis subtracts each gene-tissue mean separately from both predictions and label, dropping singleton strata. Bootstrap resamples genes 1000 times, preserving paired arms; does not independently cluster donors. Cohort was selected using genetic direction and RNA support. Per-gene exploratory estimates require >=3 donors and residual df>=2 and remain sparse.\n')
