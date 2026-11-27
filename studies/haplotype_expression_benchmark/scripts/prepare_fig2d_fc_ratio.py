"""Signed expression FC ratios, not ratios of absolute logFC magnitudes."""
from pathlib import Path
import pandas as pd
import numpy as np
S=Path(__file__).resolve().parents[1]; F=S/'manuscript/figure'
p=pd.read_csv(S/'runs/matched_bgcontrols_2026-10-14/pairs.tsv.gz',sep='\t')
b=pd.read_csv(S/'runs/target_vs_aggregate_background_2026-10-14/observations.tsv.gz',sep='\t')
r=pd.read_csv(S/'config/finemap_ablation/reference_target_links.tsv',sep='\t')
k=['model','sample_id','gene_id','tissue','reference_query_id']
p['control_fc']=np.exp2(p.control_lfc)
t=p.groupby(k).agg(target_lfc=('target_lfc','first'),control_fc=('control_fc','median')).reset_index()
z=t.merge(b[k+['E_ref','B','donor_id']],on=k,validate='one_to_one')
z=z.merge(r[['sample_id','gene_id','tissue','reference_query_id','alt_haplotype']],on=k[1:],validate='many_to_one')
assert (z.groupby('model').size()==485).all()
# Aggregate comparison oriented to target carrier, so reference target is ALT/REF in both categories.
sign=np.where(z.alt_haplotype.eq(1),1,-1)
left=z[k].copy();left['comparison']='Individual background variants';left['log2_ratio']=z.target_lfc-np.log2(z.control_fc)
right=z[k].copy();right['comparison']='Combined background variants';right['log2_ratio']=sign*(z.E_ref-z.B)
d=pd.concat([left,right],ignore_index=True);d['ratio']=np.exp2(d.log2_ratio)
d.to_csv(F/'figure2d_data.tsv.gz',sep='\t',index=False)
a=d.groupby(['model','comparison']).agg(n=('ratio','size'),median_fc_ratio=('ratio','median'),median_log2_ratio=('log2_ratio','median'),q25_log2_ratio=('log2_ratio',lambda x:x.quantile(.25)),q75_log2_ratio=('log2_ratio',lambda x:x.quantile(.75))).reset_index()
a.to_csv(F/'figure2d_statistics.tsv',sep='\t',index=False)
print(a.to_string(index=False))
