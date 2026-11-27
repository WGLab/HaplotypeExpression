"""Cohort correlations; python3 -m hapbench.cohort_direct_evaluate from study root."""
from pathlib import Path
import json
import argparse
import numpy as np
import pandas as pd
from scipy.stats import ttest_rel
from .gene_evaluate import fraction_bin
S=Path(__file__).resolve().parents[1];KEY=['sample_id','gene_id']
def read(p):return pd.read_csv(p,sep='\t',low_memory=False)
def corr(d,cols,pred,rank=False):
 d=d.copy();keys=['gene_id','tissue'];d=d[d.groupby(keys).donor_id.transform('nunique')>=2].copy()
 info=d.groupby('gene_id').agg(n_rows=('sample_id','size'),n_tissues=('tissue','nunique'));info['dimensions']=info.n_rows-info.n_tissues
 for c in cols+[pred]:
  means=d.groupby(keys)[c].transform('mean');tol=64*np.finfo(float).eps*d[c].abs().groupby([d.gene_id,d.tissue]).transform('max')
  d[c]=(d[c]-means).mask((d[c]-means).abs()<=tol,0.)
 if rank:
  for c in cols+[pred]:
   d[c]=d.groupby('gene_id')[c].rank();d[c]-=d.groupby('gene_id')[c].transform('mean')
 for c in cols:
  v=pd.DataFrame({'gene_id':d.gene_id,'xx':d[c]**2,'yy':d[pred]**2,'xy':d[c]*d[pred]}).groupby('gene_id').sum()
  info[c]=(v.xy/np.sqrt(v.xx*v.yy)).clip(-1,1)
 return info

def main():
 parser=argparse.ArgumentParser();parser.add_argument('--predictions',type=Path,default=S/'runs/ag_predixcan_predictions_2026-10-12/predictions.tsv.gz');parser.add_argument('--out',type=Path,default=S/'runs/cohort_direct_evaluation_2026-10-13');args=parser.parse_args()
 out=args.out;out.mkdir(parents=True,exist_ok=True)
 root=S/'results_transfer/2026-10-12_cohort_haplotag/cohort_haplotag_eval_2026-10-12'
 manifest=read(root/'results/per_sample_summary.tsv');manifest=manifest[~manifest.sample_id.str.contains('_rep')&manifest.donor_id.ne('GTEX-WY7C')];assert len(manifest)==52 and manifest.passed.all()
 frames=[]
 for sample in manifest.sample_id:
  p=root/'tables'/sample;b=read(p/'gene_counts.tsv.gz');q=read(p/'marker_qc/gene_counts.tsv.gz')
  assert not b.duplicated(KEY).any();assert b.library_size.nunique()==1 and b.n_total.sum()==b.library_size.iloc[0]
  b['LR_average']=np.log2(1+5e5*b.n_total/b.library_size)
  for stage,label in [('baseline','baseline'),('marker_qc','HP_DEL'),('loso_015','LOSO')]:
   v=q[q.stage==stage].set_index('gene_id');assert v.index.is_unique;v=v.reindex(b.gene_id)
   assert np.array_equal(v.n_total.to_numpy(),b.n_total.to_numpy())
   b[label+'_depth']=(v.n_H1+v.n_H2).to_numpy();b[label]=np.log2((v.n_H1+.5)/(v.n_H2+.5)).to_numpy()
  b['fraction_bin']=fraction_bin(b.baseline_depth/b.n_total.replace(0,np.nan))
  frames.append(b[KEY+['donor_id','tissue','LR_average','n_total','baseline_depth','HP_DEL_depth','LOSO_depth','baseline','HP_DEL','LOSO','fraction_bin']])
 b=pd.concat(frames,ignore_index=True);assert not b.duplicated(['donor_id','tissue','gene_id']).any()
 old=S/'results_transfer/2026-10-12_n54'
 pairs=read(old/'sr_lr_bundle_n54_2026-10-12/sr_lr_allelic_pairs.tsv').rename(columns={'lr_sample_id':'sample_id'})
 mapping=pairs[['sample_id','sr_sample_id']].drop_duplicates();assert mapping.sample_id.is_unique
 totals=read(S/'runs/sr_totals_2026-10-12/sr_total_counts.tsv.gz');totals['SR_average']=np.log2(1+5e5*totals.n_reads_all/totals.library_size)
 b=b.merge(mapping,on='sample_id',how='left',validate='many_to_one').merge(totals[['sr_sample_id','gene_id','SR_average']],on=['sr_sample_id','gene_id'],how='left',validate='many_to_one')
 pairs['SR']=np.log2((pairs.sr_n_H1+.5)/(pairs.sr_n_H2+.5));pairs['sr_eligible']=pairs.sr_qc.eq('ok')&pairs.sr_phase_status.isin(['same','flipped'])&pairs.sr_n_informative.ge(20)
 b=b.merge(pairs[KEY+['SR','sr_eligible']],on=KEY,how='left',validate='one_to_one')
 preds=read(args.predictions);preds=preds[preds.qc_status.eq('complete')];assert not preds.duplicated(KEY+['model']).any()
 records=[];metrics=[];audits=[]
 for model,p in preds.groupby('model'):
  d=b.merge(p[KEY+['donor_id','tissue','predicted_average','predicted_contrast']],on=KEY,validate='one_to_one',suffixes=('','_pred'));assert d.donor_id.eq(d.donor_id_pred).all() and d.tissue.eq(d.tissue_pred).all()
  for endpoint,cols in [('average',['SR_average','LR_average']),('contrast',['SR','baseline','HP_DEL','LOSO'])]:
   x=d[d.sr_eligible.eq(True)&d.baseline_depth.ge(20)&d.HP_DEL_depth.ge(20)&d.LOSO_depth.ge(20)].copy()
   required=['SR_average','LR_average','SR','baseline','HP_DEL','LOSO','predicted_average','predicted_contrast']
   x=x[np.isfinite(x[required]).all(axis=1)];x.to_csv(out/f'{model}_{endpoint}_rows.tsv.gz',sep='\t',index=False)
   audits.append(dict(model=model,endpoint=endpoint,n_rows=len(x),samples=x.sample_id.nunique(),genes=x.gene_id.nunique()))
   for stratum in ['all','<=25%','(25%,50%]','(50%,75%]','>75%']:
    z=x if stratum=='all' else x[x.fraction_bin.eq(stratum)]
    if z.empty:continue
    for method in ['pearson','spearman']:
     ga=corr(z,['SR_average','LR_average'],'predicted_average',method=='spearman')
     gc=corr(z,['SR','baseline','HP_DEL','LOSO'],'predicted_contrast',method=='spearman')
     common=ga[['SR_average','LR_average']].join(gc[['SR','baseline','HP_DEL','LOSO']]).dropna().index
     g=(ga if endpoint=='average' else gc).loc[common]
     for dims in [2,5,10]:
      v=g[g.dimensions>=dims].copy();v['model']=model;v['endpoint']=endpoint;v['stratum']=stratum;v['method']=method;v['min_dimensions']=dims;metrics.append(v.reset_index())
      for col in cols:records.append(dict(model=model,endpoint=endpoint,stratum=stratum,method=method,min_dimensions=dims,measurement=col,n_genes=len(v),n_input_rows=len(z),median_r=v[col].median(),mean_r=v[col].mean(),q25=v[col].quantile(.25),q75=v[col].quantile(.75)))
 summary=pd.DataFrame(records);summary.to_csv(out/'summary.tsv',sep='\t',index=False);pd.concat(metrics,ignore_index=True).to_csv(out/'gene_metrics.tsv.gz',sep='\t',index=False);pd.DataFrame(audits).to_csv(out/'coverage.tsv',sep='\t',index=False)
 paired=[]
 for model in preds.model.unique():
  d=read(out/f'{model}_contrast_rows.tsv.gz').dropna(subset=['LR_average','SR_average'])
  a=corr(d,['LR_average','SR_average'],'predicted_average');c=corr(d,['SR','baseline','HP_DEL','LOSO'],'predicted_contrast');m=a.join(c[['SR','baseline','HP_DEL','LOSO']]).dropna()
  for dims in [2,5,10]:
   v=m[m.dimensions>=dims]
   for label,ac,dc in [('SR','SR_average','SR'),('baseline','LR_average','baseline'),('HP_DEL','LR_average','HP_DEL'),('LOSO','LR_average','LOSO')]:
    test=ttest_rel(v[dc],v[ac]) if len(v)>1 else None
    paired.append(dict(model=model,measurement=label,min_dimensions=dims,n_genes=len(v),median_average=v[ac].median(),median_contrast=v[dc].median(),mean_D_minus_A=(v[dc]-v[ac]).mean(),nominal_paired_p=test.pvalue if test else np.nan))
 pd.DataFrame(paired).to_csv(out/'paired_A_D.tsv',sep='\t',index=False)
 (out/'run.json').write_text(json.dumps(dict(samples=52,excluded='WY7C and _rep libraries',centering='gene x tissue means; no SD scaling; singleton groups excluded',dimensions='rows minus tissue groups; >=2 primary; >=5,>=10 sensitivity',average='log2(1+CPM/2), full library totals; same contrast-qualified rows and common defined genes for A/D and all measurement versions',contrast='log2((H1+0.5)/(H2+0.5)); SR and all LR stages >=20; fixed common rows and defined genes across measurements',strata='baseline LR (H1+H2)/total, fixed across stages',spearman='within-gene ranks of gene-tissue-centered residuals',models=list(preds.model.unique()),prediction_file=str(args.predictions),limitation='Model-specific gene sets; matched A/D rows and genes within each model. Sequence-model coverage still restricted to the prior LA selection.'),indent=2)+'\n')
 print(summary[(summary.stratum=='all')&(summary.min_dimensions==2)].to_string(index=False))
if __name__=='__main__':main()
