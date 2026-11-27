"""Frozen genetics/RNA-supported cohort with donor-held-out linear predictions."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

S=Path(__file__).resolve().parents[1]
out=S/'runs/genetic_direction_heldout_2026-10-14'
out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(S/'runs/genetic_direction_2026-10-13/distance20kb_either_validated.tsv.gz',sep='\t')
p=pd.read_csv(S/'results_transfer/2026-10-14_predixcan_heldout_full/predixcan_heldout_full_2026-10-14/predictions.tsv.gz',sep='\t')
keys=['sample_id','gene_id','donor_id','tissue']
assert len(d)==970 and not d.duplicated(keys).any()
d=d.drop(columns='predixcan').merge(p[keys+['predicted_contrast','qc_status','prediction_run_id']],on=keys,how='left',validate='one_to_one')
assert d.qc_status.notna().all()
valid=d.qc_status.isin(['complete','zero_model'])
d[~valid].to_csv(out/'excluded_predictions.tsv',sep='\t',index=False)
status=d.qc_status.value_counts().to_dict()
d=d[valid].rename(columns={'predicted_contrast':'predixcan'})
models=['alphagenome','borzoi','enformer','predixcan']
assert np.isfinite(d[models]).all().all()
d.to_csv(out/'paired_rows.tsv.gz',sep='\t',index=False)
donors=sorted(d.donor_id.unique())
w=np.random.default_rng(20261013).multinomial(len(donors),np.ones(len(donors))/len(donors),2000)
rows=[]
for stratum in ['Overall','Proximal','Distal','Mixed']:
    z=d if stratum=='Overall' else d[d.distance_stratum==stratum]
    for model in models:
        score=np.where(z[model]==0,.5,(z[model]*z.genetic_direction>0).astype(float))
        t=pd.DataFrame({'donor_id':z.donor_id,'score':score}).groupby('donor_id').score.agg(['sum','count']).reindex(donors,fill_value=0)
        den=w@t['count'].to_numpy();num=w@t['sum'].to_numpy();boot=num[den>0]/den[den>0]
        lo,hi=np.quantile(boot,[.025,.975])
        rows.append(dict(stratum=stratum,model=model,n=len(z),genes=z.gene_id.nunique(),donors=z.donor_id.nunique(),
            accuracy=score.mean(),ci_low=lo,ci_high=hi,predicted_ties=int((z[model]==0).sum()),
            strict_accuracy=(z[model]*z.genetic_direction>0).mean()))
pd.DataFrame(rows).to_csv(out/'distance_summary.tsv',sep='\t',index=False)
# Same frozen observations on both sides of Fig2b; raw proportions, no pseudocount.
magnitudes=[]
for model in models[:3]:
    raw=pd.read_csv(S/f'results_transfer/2026-10-13_model_predictions/model_predictions_2026-10-13/predictions_{model}.tsv.gz',sep='\t')
    z=d.merge(raw[['sample_id','gene_id','prediction_H1','prediction_H2']],on=['sample_id','gene_id'],how='left',validate='one_to_one')
    h=z[['prediction_H1','prediction_H2']]
    assert np.isfinite(h).all().all() and (h>=0).all().all() and (h.sum(axis=1)>0).all()
    np.testing.assert_allclose(np.log2((z.prediction_H1+1e-6)/(z.prediction_H2+1e-6)),z[model],atol=1e-10)
    q=z[keys+['distance_stratum']].copy();q['source']=model
    q['haplotype_proportion']=z.prediction_H1/(z.prediction_H1+z.prediction_H2)
    magnitudes.append(q)
for platform in ['SR','LR']:
    q=d[keys+['distance_stratum']].copy();q['source']=platform
    q['haplotype_proportion']=d[platform+'_H1']/(d[platform+'_H1']+d[platform+'_H2'])
    magnitudes.append(q)
mag=pd.concat(magnitudes,ignore_index=True)
mag['imbalance']=(mag.haplotype_proportion-.5).abs()
assert mag.imbalance.between(0,.5).all()
mag.to_csv(out/'imbalance_rows.tsv.gz',sep='\t',index=False)
mag.groupby(['distance_stratum','source']).imbalance.agg(n='size',median='median',q25=lambda x:x.quantile(.25),q75=lambda x:x.quantile(.75)).to_csv(out/'imbalance_summary.tsv',sep='\t')
(out/'audit.json').write_text(json.dumps(dict(frozen_targets=970,linear_status=status,n_common=len(d),
    model_id='predixcan_heldout',training_exclusion='All 46 roster donors in every tissue',
    tie_policy='0.5 credit; zero models retained',distance_cutoff_bp=20000,
    mixed='Included in Overall, not plotted separately',
    bootstrap='2000 global donor-cluster resamples; seed 20261013',
    dna_predictions='Original frozen full-haplotype predictions; no ablation availability filter'),indent=2)+'\n')
print(pd.DataFrame(rows).to_string(index=False))
