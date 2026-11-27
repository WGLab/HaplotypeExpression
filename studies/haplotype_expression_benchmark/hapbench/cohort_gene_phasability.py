"""Assign one cohort-median baseline phasability stratum per gene; retain all paired donor rows."""
import json
import numpy as np
import pandas as pd
from .cohort_direct_evaluate import corr, read, S

def main():
 root=S/'results_transfer/2026-10-12_cohort_haplotag/cohort_haplotag_eval_2026-10-12'
 source=S/'runs/cohort_four_models_2026-10-13';out=S/'runs/cohort_gene_phasability_2026-10-13';out.mkdir(parents=True,exist_ok=True)
 samples=read(root/'results/per_sample_summary.tsv');samples=samples[~samples.sample_id.str.contains('_rep')&samples.donor_id.ne('GTEX-WY7C')];assert len(samples)==52
 values=[]
 for sample in samples.sample_id:
  d=read(root/'tables'/sample/'gene_counts.tsv.gz');d=d[d.n_total>0].copy();d['fraction']=(d.n_H1+d.n_H2)/d.n_total
  assert d.fraction.between(0,1).all();values.append(d[['gene_id','fraction']])
 bins=pd.concat(values).groupby('gene_id').agg(median_phasability=('fraction','median'),n_expressed_libraries=('fraction','size'))
 bins['stratum']=np.where(bins.median_phasability<=.5,'<=50%','>50%');bins.to_csv(out/'gene_phasability.tsv',sep='\t')
 metrics=[];summary=[]
 for model in ['alphagenome','borzoi','enformer','predixcan']:
  d=read(source/f'{model}_contrast_rows.tsv.gz');d=d.merge(bins.reset_index(),on='gene_id',validate='many_to_one');assert d.groupby('gene_id').stratum.nunique().eq(1).all()
  d.to_csv(out/f'{model}_paired_rows.tsv.gz',sep='\t',index=False)
  for method in ['pearson','spearman']:
   # Calculate on all paired rows: gene-level stratification never changes donor membership.
   a=corr(d,['LR_average','SR_average'],'predicted_average',method=='spearman');c=corr(d,['SR','baseline','HP_DEL','LOSO'],'predicted_contrast',method=='spearman')
   common=a[['LR_average','SR_average']].join(c[['SR','baseline','HP_DEL','LOSO']]).dropna().index
   for dims in [2,5,10]:
    eligible=a.loc[common].query('dimensions>=@dims').index
    for stratum in ['<=50%','>50%']:
     genes=eligible.intersection(bins.index[bins.stratum.eq(stratum)])
     for endpoint,g,cols in [('average',a,['LR_average','SR_average']),('contrast',c,['SR','baseline','HP_DEL','LOSO'])]:
      v=g.loc[genes].copy();v['model']=model;v['endpoint']=endpoint;v['stratum']=stratum;v['method']=method;v['min_dimensions']=dims;v['median_phasability']=bins.loc[genes,'median_phasability'];metrics.append(v.reset_index())
      for col in cols:summary.append(dict(model=model,endpoint=endpoint,stratum=stratum,method=method,min_dimensions=dims,measurement=col,n_genes=len(v),median_r=v[col].median(),mean_r=v[col].mean()))
 m=pd.concat(metrics,ignore_index=True);m.to_csv(out/'gene_metrics.tsv.gz',sep='\t',index=False);pd.DataFrame(summary).to_csv(out/'summary.tsv',sep='\t',index=False)
 previous=read(source/'gene_metrics.tsv.gz');previous=previous[(previous.stratum=='all')&(previous.method=='pearson')&(previous.min_dimensions==2)]
 for model in m.model.unique():
  for ep,cols in [('average',['LR_average','SR_average']),('contrast',['SR','baseline','HP_DEL','LOSO'])]:
   now=m[(m.model==model)&(m.endpoint==ep)&(m.method=='pearson')&(m.min_dimensions==2)].set_index('gene_id');old=previous[(previous.model==model)&(previous.endpoint==ep)].set_index('gene_id')
   assert now.index.is_unique and set(now.index)==set(old.index)
   assert np.allclose(now.loc[old.index,cols],old[cols],atol=1e-12)
 (out/'run.json').write_text(json.dumps(dict(samples=52,grouping='One stratum per gene from median baseline (H1+H2)/total across all non-replicate, non-WY7C cohort libraries with total>0. Include zero-phasability expressing rows; no model/SR/depth selection for grouping.',bins=['median<=0.5','median>0.5'],evaluation='Preserve existing paired A/D/SR/all-LR-stage eligible rows. No donor splitting by phasability; calculate gene x tissue centered correlations with all eligible donors, then group genes.',validation='Every Pearson r and gene set agrees with the original unstratified result. Gene strata disjoint and identical across models/platforms.'),indent=2)+'\n')
 print(pd.DataFrame(summary).query("method=='pearson' and min_dimensions==2").to_string(index=False))
if __name__=='__main__':main()
