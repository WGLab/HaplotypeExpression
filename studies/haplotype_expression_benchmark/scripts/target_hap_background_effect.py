"""Compare target-only effect with target-removed carrier hap versus REF."""
from pathlib import Path
import numpy as np,pandas as pd
root=Path(__file__).resolve().parents[1];out=root/'runs/target_hap_background_2026-10-14';out.mkdir(exist_ok=True)
d=pd.read_csv(root/'runs/background_2x2_2026-10-14/paired_2x2.tsv.gz',sep='\t')
r=pd.read_csv(root/'results_transfer/2026-10-14_finemap_ablation/finemap_ablation_2026-10-14/reference_variant_predictions.tsv.gz',sep='\t')
keys=['model','sample_id','gene_id','tissue','reference_query_id']
z=d.merge(r[['model','gene_id','tissue','reference_query_id','prediction_REF','prediction_ALT','epsilon','prediction_run_id','reference_log2fc']],on=['model','gene_id','tissue','reference_query_id'],validate='many_to_one')
assert len(z)==2832
# Borzoi run IDs encode shard sequence manifests; both arms share the documented CPU route.
assert (z.loc[z.model!='borzoi','prediction_run_id_after']==z.loc[z.model!='borzoi','prediction_run_id']).all()
assert ((z.n_changed_H1+z.n_changed_H2)==1).all()
z['target_hap']=np.where(z.n_changed_H1==1,'H1','H2')
z['carrier_background_prediction']=np.where(z.n_changed_H1==1,z.prediction_H1_after,z.prediction_H2_after)
z['background_lfc']=np.log2((z.carrier_background_prediction+z.epsilon)/(z.prediction_REF+z.epsilon))
z['target_lfc']=z.reference_log2fc
np.testing.assert_allclose(z.target_lfc.abs(),z.E_ref.abs(),atol=1e-12)
z['ratio']=z.target_lfc.abs()/z.background_lfc.abs();z['target_wins']=z.ratio>1
assert np.isfinite(z.ratio).all() and (z.ratio>0).all()
z.to_csv(out/'observations.tsv.gz',sep='\t',index=False)
t=pd.read_csv(root/'runs/matched_bgcontrols_2026-10-14/targets.tsv.gz',sep='\t')
m=z.merge(t[keys+['ratio']],on=keys,validate='one_to_one',suffixes=('','_single'))
assert (m.groupby('model').size()==485).all()
s=m.groupby('model').agg(n=('ratio','size'),median_target_single_ratio=('ratio_single','median'),median_target_background_ratio=('ratio','median'),target_exceeds_background_fraction=('target_wins','mean')).reset_index()
s.to_csv(out/'matched_summary.tsv',sep='\t',index=False);print(s.to_string(index=False))
