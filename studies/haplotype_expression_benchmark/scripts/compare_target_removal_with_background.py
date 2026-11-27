"""Compare full personal contrast and target-removed personal contrast."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parents[1]
out=root/'runs/target_removal_with_background_2026-10-14';out.mkdir(exist_ok=True)
d=pd.read_csv(root/'runs/reference_personal_correlation_2026-10-14/paired_input.tsv.gz',sep='\t')
assert len(d)==2832
assert np.allclose(d.D11-d.D10,d.E_bg)
rng=np.random.default_rng(20261014)
summary=[];corr=[]
for model,z in d.groupby('model'):
 z=z.reset_index(drop=True)
 full=z.D11.to_numpy();removed=z.D10.to_numpy();effect=full-removed
 pfull=1/(1+np.exp2(-full));prem=1/(1+np.exp2(-removed))
 summary.append(dict(model=model,n=len(z),genes=z.gene_id.nunique(),median_abs_full_lfc=np.median(abs(full)),median_abs_removed_lfc=np.median(abs(removed)),median_abs_change_lfc=np.median(abs(effect)),median_abs_change_p=np.median(abs(pfull-prem)),smaller_after_removal_pct=100*np.mean(abs(removed)<abs(full)),flipped_after_removal_pct=100*np.mean(full*removed<0),target_contribution_correct_pct=100*np.mean(effect*z.genetic_direction>0),full_direction_accuracy_pct=100*np.mean(full*z.genetic_direction>0),removed_direction_accuracy_pct=100*np.mean(removed*z.genetic_direction>0)))
 chunks=[g.index.to_numpy() for _,g in z.groupby('gene_id')]
 for platform in ['SR','LR']:
  y=np.log2((z[platform+'_H1']+.5)/(z[platform+'_H2']+.5)).to_numpy()
  rf=np.corrcoef(full,y)[0,1];rr=np.corrcoef(removed,y)[0,1];boot=[]
  for _ in range(2000):
   ix=np.concatenate([chunks[j] for j in rng.integers(len(chunks),size=len(chunks))])
   boot.append(np.corrcoef(full[ix],y[ix])[0,1]-np.corrcoef(removed[ix],y[ix])[0,1])
  lo,hi=np.quantile(boot,[.025,.975])
  corr.append(dict(model=model,platform=platform,n=len(z),r_with_target=rf,r_without_target=rr,delta_with_minus_without=rf-rr,ci_low=lo,ci_high=hi))
s=pd.DataFrame(summary);c=pd.DataFrame(corr)
s.to_csv(out/'effects_summary.tsv',sep='\t',index=False);c.to_csv(out/'correlation_summary.tsv',sep='\t',index=False)
print(s.round(4).to_string(index=False));print(c.round(4).to_string(index=False))
(out/'definitions.txt').write_text('Same 944 single-target observations per model, 472 genes. Both arms retain actual personal background and WGS phase. Full=D11; only high-PIP target ALT reverted to REF=D10. Genetic direction is phase-aware eQTL expectation, not RNA sign. Observed LFC uses log2((H1+0.5)/(H2+0.5)). Pearson correlations pool selected sample-gene observations; they are not Fig1 per-gene correlations. Paired difference intervals: 2000 whole-gene bootstrap draws. Remaining background can include other functional or LD-linked variants; it is not a biological null.\n')
