"""Same-run target/control comparisons; targets equal-weighted, gene-cluster bootstrap."""
from pathlib import Path
import numpy as np
import pandas as pd
S=Path(__file__).resolve().parents[1]
D=S/'results_transfer/2026-10-14_finemap_bgcontrols_pred'
O=S/'runs/matched_bgcontrols_2026-10-14'; O.mkdir(exist_ok=True,parents=True)
p=pd.read_csv(D/'target_and_control_reference_predictions.tsv.gz',sep='\t')
l=pd.read_csv(D/'query_match_links.tsv',sep='\t')
r=pd.read_csv(S/'config/finemap_ablation/reference_target_links.tsv',sep='\t').rename(columns={'variant_id':'target_variant_id'})
keys=['sample_id','donor_id','gene_id','tissue','target_variant_id']
l=l.merge(r[keys+['reference_query_id','afc','pip']],on=keys,validate='many_to_one')
assert len(l)==1349 and p.status.eq('ok').all()
x=l.merge(p[['query_id','model','log2fc','pos1','tss']],left_on='reference_query_id',right_on='query_id',validate='many_to_many').rename(columns={'log2fc':'target_lfc'})
x=x.merge(p[['query_id','model','log2fc']],left_on=['control_query_id','model'],right_on=['query_id','model'],validate='many_to_one',suffixes=('','_control')).rename(columns={'log2fc':'control_lfc'})
x['target_abs']=x.target_lfc.abs(); x['control_abs']=x.control_lfc.abs()
x['win']=(x.target_abs>x.control_abs).astype(float)+.5*(x.target_abs==x.control_abs)
x.to_csv(O/'pairs.tsv.gz',sep='\t',index=False)
gkeys=['model','target_id']+keys
t=x.groupby(gkeys,dropna=False).agg(n_controls=('control_query_id','size'),target_lfc=('target_lfc','first'),target_abs=('target_abs','first'),control_median_abs=('control_abs','median'),control_max_abs=('control_abs','max'),win_fraction=('win','mean'),afc=('afc','first'),pos1=('pos1','first'),tss=('tss','first'),reference_query_id=('reference_query_id','first')).reset_index()
t['ratio']=t.target_abs/t.control_median_abs.replace(0,np.nan)
t['difference']=t.target_abs-t.control_median_abs
t['direction_correct']=(t.target_lfc*t.afc>0).astype(float)+.5*t.target_lfc.eq(0)
t['beats_all']=(t.target_abs>t.control_max_abs).astype(float)
t['distance_group']=np.where(abs(t.pos1-t.tss)<=20000,'proximal','distal')
t.to_csv(O/'targets.tsv.gz',sep='\t',index=False)
rng=np.random.default_rng(20261014)
out=[]
for model,z in t.groupby('model'):
 for group,a in [('overall',z),*list(z.groupby('distance_group'))]:
  clusters=[v.index.to_numpy() for _,v in a.groupby('gene_id')]
  boots=[]
  for _ in range(2000):
   b=a.loc[np.concatenate([clusters[j] for j in rng.integers(len(clusters),size=len(clusters))])]
   boots.append([b.win_fraction.mean(),b.direction_correct.mean(),b.difference.median()])
  ci=np.quantile(boots,[.025,.975],axis=0)
  row=dict(model=model,group=group,n_targets=len(a),n_genes=a.gene_id.nunique(),n_pairs=a.n_controls.sum(),target_median=a.target_abs.median(),control_median=a.control_median_abs.median(),median_paired_ratio=a.ratio.median(),median_paired_difference=a.difference.median(),win_fraction=a.win_fraction.mean(),beats_all=a.beats_all.mean(),direction_accuracy=a.direction_correct.mean(),direction_when_beats_all=a.loc[a.beats_all.eq(1),'direction_correct'].mean(),unique_query_win=a.groupby('reference_query_id').win_fraction.mean().mean())
  for j,name in enumerate(['win','direction','difference']): row[name+'_lo'],row[name+'_hi']=ci[:,j]
  out.append(row)
s=pd.DataFrame(out); s.to_csv(O/'summary.tsv',sep='\t',index=False)
# Use internally consistent CPU 2x2 results only for the mechanistic decomposition.
b=pd.read_csv(S/'runs/background_2x2_2026-10-14/paired_2x2.tsv.gz',sep='\t')
b=b.merge(t[['model','sample_id','gene_id','tissue','reference_query_id','win_fraction']],on=['model','sample_id','gene_id','tissue','reference_query_id'],validate='one_to_one')
b.to_csv(O/'matched_2x2.tsv.gz',sep='\t',index=False)
rows=[]
for model,a in b.groupby('model'):
 ref=a.aligned_E_ref>0; bg=a.aligned_E_bg>0; full=a.aligned_D11>0
 rows.append(dict(model=model,n=len(a),reference_accuracy=ref.mean(),personal_target_accuracy=bg.mean(),full_haplotype_accuracy=full.mean(),reference_wrong=(~ref).sum(),ref_correct_full_wrong=(ref&~full).sum(),ref_correct_target_correct_full_wrong=(ref&bg&~full).sum(),ref_wrong_full_correct=(~ref&full).sum(),median_abs_Eref=a.E_ref.abs().median(),median_abs_Ebg=a.E_bg.abs().median(),median_abs_B=a.B.abs().median(),median_abs_I=a.I.abs().median()))
c=pd.DataFrame(rows); c.to_csv(O/'matched_2x2_summary.tsv',sep='\t',index=False)
print(s.to_string(index=False)); print('\n2X2\n'+c.to_string(index=False))
