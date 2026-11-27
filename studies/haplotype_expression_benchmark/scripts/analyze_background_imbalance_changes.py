"""Describe changes from reference-target imbalance to full personal imbalance."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
out=ROOT/'runs/background_imbalance_changes_2026-10-14'
out.mkdir(exist_ok=True)
d=pd.read_csv(ROOT/'runs/background_2x2_2026-10-14/paired_2x2.tsv.gz',sep='\t')
assert np.allclose(d.D11,d.E_ref+d.B+d.I)
assert np.allclose(d.E_bg,d.E_ref+d.I)
t=d.E_ref; h=d.D11
flip=t*h<0
smaller=h.abs()<t.abs()
d['category']=np.select([flip,smaller],['Flipped','Same direction, smaller'],default='Same direction, larger or equal')
d['toward_balance']=smaller
d['opposed_background']=t*d.B<0
d['background_exceeds_target']=d.B.abs()>t.abs()
d['reference_abs_p_deviation']=(1/(1+np.exp2(-t))-.5).abs()
d['personal_abs_p_deviation']=(1/(1+np.exp2(-h))-.5).abs()
rows=[]
for cutoff in [0,.01,.05]:
 for model,z in d[d.E_ref.abs()>cutoff].groupby('model'):
  r=dict(model=model,min_abs_reference_lfc=cutoff,n=len(z),genes=z.gene_id.nunique(),
    same_direction_smaller_pct=100*(z.category=='Same direction, smaller').mean(),
    same_direction_larger_pct=100*(z.category=='Same direction, larger or equal').mean(),
    flipped_pct=100*(z.category=='Flipped').mean(),
    toward_balance_including_flips_pct=100*z.toward_balance.mean(),
    opposite_background_pct=100*z.opposed_background.mean(),
    background_exceeds_target_pct=100*z.background_exceeds_target.mean(),
    median_abs_reference_lfc=z.E_ref.abs().median(),median_abs_personal_lfc=z.D11.abs().median(),
    median_reference_abs_p_deviation=z.reference_abs_p_deviation.median(),median_personal_abs_p_deviation=z.personal_abs_p_deviation.median(),
    reference_direction_accuracy_pct=100*(z.aligned_E_ref>0).mean(),personal_direction_accuracy_pct=100*(z.aligned_D11>0).mean(),
    correct_to_wrong_pct=100*((z.aligned_E_ref>0)&(z.aligned_D11<0)).mean(),
    wrong_to_correct_pct=100*((z.aligned_E_ref<0)&(z.aligned_D11>0)).mean())
  rows.append(r)
s=pd.DataFrame(rows)
s.to_csv(out/'summary.tsv',sep='\t',index=False)
d.to_csv(out/'observations.tsv.gz',sep='\t',index=False)
print(s.round(4).to_string(index=False))
