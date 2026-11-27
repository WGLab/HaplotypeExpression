"""Recompute <=50%/>50% correlations from paired sample-gene rows, not old r values."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from .cohort_direct_evaluate import corr, read, S

def main():
 source=S/'runs/cohort_four_models_2026-10-13';out=S/'runs/cohort_four_models_two_strata_2026-10-13';out.mkdir(parents=True,exist_ok=True)
 metrics=[];summaries=[]
 for model in ['alphagenome','borzoi','enformer','predixcan']:
  d=read(source/f'{model}_contrast_rows.tsv.gz')
  assert not d.duplicated(['sample_id','gene_id']).any()
  assert (d.n_total>0).all()
  fraction=d.baseline_depth/d.n_total
  assert fraction.between(0,1).all()
  d['stratum']=np.where(fraction<=.5,'<=50%','>50%')
  d[['sample_id','gene_id','stratum']].to_csv(out/f'{model}_row_strata.tsv.gz',sep='\t',index=False)
  for stratum,z in d.groupby('stratum'):
   for method in ['pearson','spearman']:
    a=corr(z,['SR_average','LR_average'],'predicted_average',method=='spearman')
    c=corr(z,['SR','baseline','HP_DEL','LOSO'],'predicted_contrast',method=='spearman')
    common=a[['SR_average','LR_average']].join(c[['SR','baseline','HP_DEL','LOSO']]).dropna().index
    for dims in [2,5,10]:
     genes=a.loc[common].query('dimensions>=@dims').index
     for endpoint,g,cols in [('average',a,['SR_average','LR_average']),('contrast',c,['SR','baseline','HP_DEL','LOSO'])]:
      v=g.loc[genes].copy();v['model']=model;v['endpoint']=endpoint;v['stratum']=stratum;v['method']=method;v['min_dimensions']=dims;metrics.append(v.reset_index())
      for col in cols:summaries.append(dict(model=model,endpoint=endpoint,stratum=stratum,method=method,min_dimensions=dims,measurement=col,n_genes=len(v),median_r=v[col].median(),mean_r=v[col].mean()))
 pd.concat(metrics,ignore_index=True).to_csv(out/'gene_metrics.tsv.gz',sep='\t',index=False)
 pd.DataFrame(summaries).to_csv(out/'summary.tsv',sep='\t',index=False)
 (out/'run.json').write_text(json.dumps(dict(source=str(source),bins=['<=50%','>50%'],fraction='baseline_depth/n_total; exactly 50% is in lower bin',recenter='Recenter raw paired rows within gene x tissue AFTER two-bin selection. No SD scaling.',selection='Preserves previous common all-stage >=20 depth selection; common genes defined for A/D and all platforms/stages. Models retain separate gene sets.',min_dimensions=[2,5,10]),indent=2)+'\n')
 print(pd.DataFrame(summaries).query("method=='pearson' and min_dimensions==2").to_string(index=False))
if __name__=='__main__':main()
