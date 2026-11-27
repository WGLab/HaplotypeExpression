#!/usr/bin/env python3
"""Re-evaluate fixed validated sets with all directional SNVs in every DNA window."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('--run-dir',required=True);a=p.parse_args();r=Path(a.run_dir)
models=['alphagenome','borzoi','enformer'];rows=[]
for subset in ['LR_validated','SR_validated','both_validated','either_validated']:
 x=pd.read_csv(r/f'amplitude_{subset}.tsv.gz',sep='\t')
 cols=[m+'_all_het_candidates_in_window' for m in models]
 assert x[cols].notna().all().all()
 z=x[x[cols].all(axis=1)].copy()
 z.to_csv(r/f'common_window_{subset}.tsv.gz',sep='\t',index=False)
 for m in models+['predixcan']:
  score=np.where(z[m].eq(0),.5,(z[m]*z.genetic_direction>0).astype(float))
  t=pd.DataFrame({'donor':z.donor_id,'score':score}).groupby('donor').score.agg(['sum','count'])
  rng=np.random.default_rng(20261013);w=rng.multinomial(len(t),np.ones(len(t))/len(t),2000)
  b=np.einsum('ij,j->i',w,t['sum'])/np.einsum('ij,j->i',w,t['count'])
  rows.append(dict(rule='amplitude',subset=subset,model=m,n=len(z),genes=z.gene_id.nunique(),donors=z.donor_id.nunique(),removed=len(x)-len(z),accuracy=score.mean(),ci_low=np.quantile(b,.025),ci_high=np.quantile(b,.975)))
s=pd.DataFrame(rows);s.to_csv(r/'common_window_summary.tsv',sep='\t',index=False);print(s.to_string(index=False))
