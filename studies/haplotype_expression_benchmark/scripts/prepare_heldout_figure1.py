"""Replace public linear scores with held-out scores, preserving RNA and DNA inputs."""
from pathlib import Path
import json
import shutil
import numpy as np
import pandas as pd

S=Path(__file__).resolve().parents[1]
source=S/'runs/cohort_gene_phasability_2026-10-13'
out=S/'runs/cohort_gene_phasability_heldout_2026-10-14'
out.mkdir(parents=True,exist_ok=True)
for model in ['alphagenome','borzoi','enformer']:
    shutil.copy2(source/f'{model}_paired_rows.tsv.gz',out/f'{model}_paired_rows.tsv.gz')
keys=['sample_id','gene_id','donor_id','tissue']
pred=pd.read_csv(S/'results_transfer/2026-10-14_predixcan_heldout_full/predixcan_heldout_full_2026-10-14/predictions.tsv.gz',sep='\t')
assert not pred.duplicated(keys).any()
usable=pred[pred.qc_status.isin(['complete','zero_model'])].copy()
assert np.isfinite(usable[['predicted_average','predicted_contrast']]).all().all()
np.testing.assert_allclose(usable.predicted_average,(usable.S_H1+usable.S_H2)/2,atol=1e-12)
np.testing.assert_allclose(usable.predicted_contrast,usable.S_H1-usable.S_H2,atol=1e-12)
assert (usable.loc[usable.qc_status=='zero_model',['S_H1','S_H2']]==0).all().all()
base=pd.read_csv(source/'alphagenome_paired_rows.tsv.gz',sep='\t')
base=base.drop(columns=['predicted_average','predicted_contrast','donor_id_pred','tissue_pred'],errors='ignore')
d=base.merge(usable,on=keys,validate='one_to_one')
# Filename is a plot-slot alias only; the model column retains predixcan_heldout.
d.to_csv(out/'predixcan_paired_rows.tsv.gz',sep='\t',index=False)
audit=dict(input_status=pred.qc_status.value_counts().to_dict(),paired_status=d.qc_status.value_counts().to_dict(),
    n_paired_rows=len(d),model_id='predixcan_heldout',
    zero_policy='Retained. Direction ties score 0.5; zero-variance gene correlations undefined and excluded jointly across all models/endpoints.',
    cohort='RNA eligibility inherited from DNA-model paired table, not public PrediXcan availability. DNA-model common intersection applied downstream.')
(out/'replacement_audit.json').write_text(json.dumps(audit,indent=2)+'\n')
print(json.dumps(audit,indent=2))
