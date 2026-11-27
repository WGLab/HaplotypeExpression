"""Compare raw haplotype proportions on the exact common evaluation gene/row sets."""
from pathlib import Path
import numpy as np
import pandas as pd
S=Path(__file__).resolve().parents[1]
KEY=['sample_id','gene_id']
def read(p):return pd.read_csv(p,sep='\t',low_memory=False)
def main():
 source=S/'runs/cohort_four_models_2026-10-13';out=S/'runs/haplotype_proportion_audit_2026-10-13';out.mkdir(parents=True,exist_ok=True)
 metrics=read(source/'gene_metrics.tsv.gz');metrics=metrics[(metrics.stratum=='all')&(metrics.method=='pearson')&(metrics.min_dimensions==2)&(metrics.endpoint=='contrast')]
 lr=read(S/'results_transfer/2026-10-12_cohort_haplotag/cohort_haplotag_eval_2026-10-12/results/candidates_contrast_eligible.tsv.gz');lr['LR_p']=lr.n_H1/(lr.n_H1+lr.n_H2)
 sr=read(S/'results_transfer/2026-10-12_n54/sr_lr_bundle_n54_2026-10-12/sr_lr_allelic_pairs.tsv').rename(columns={'lr_sample_id':'sample_id'});sr['SR_p']=sr.sr_n_H1/(sr.sr_n_H1+sr.sr_n_H2)
 records=[];genes=[];allrows=[]
 for model in ['alphagenome','borzoi','enformer']:
  x=read(source/f'{model}_contrast_rows.tsv.gz');x=x[x.gene_id.isin(metrics[metrics.model==model].gene_id)]
  x=x[x.groupby(['gene_id','tissue']).donor_id.transform('nunique')>=2].copy()
  pred=read(S/f'results_transfer/2026-10-13_model_predictions/model_predictions_2026-10-13/predictions_{model}.tsv.gz');pred['Model_p']=pred.prediction_H1/(pred.prediction_H1+pred.prediction_H2).replace(0,np.nan)
  x=x.merge(lr[KEY+['LR_p']],on=KEY,validate='one_to_one').merge(sr[KEY+['SR_p','sr_n_informative']],on=KEY,validate='one_to_one').merge(pred[KEY+['Model_p']],on=KEY,validate='one_to_one')
  assert x[['LR_p','SR_p','Model_p']].notna().all().all()
  x['model']=model;allrows.append(x)
  for col in ['Model_p','SR_p','LR_p']:
   p=x[col];dev=(p-.5).abs();rec=dict(model=model,measurement=col,n_rows=len(x),n_genes=x.gene_id.nunique(),mean_p=p.mean(),sd_p=p.std(),mean_abs_p_minus_half=dev.mean(),median_abs_p_minus_half=dev.median(),mean_major_hap_fraction=.5+dev.mean(),fraction_within_005=(dev<=.05).mean(),fraction_beyond_010=(dev>.1).mean(),fraction_beyond_020=(dev>.2).mean())
   records.append(rec)
   g=pd.DataFrame({'gene_id':x.gene_id,'p':p,'abs_deviation':dev}).groupby('gene_id').agg(n_rows=('p','size'),mean_p=('p','mean'),mean_abs_deviation=('abs_deviation','mean'));g['model']=model;g['measurement']=col;genes.append(g.reset_index())
  # descriptive joint pattern, thresholds specified explicitly; no correlation inference
  print(model,'model within .05 & SR within .05 & LR beyond .10',int(((x.Model_p-.5).abs().le(.05)&(x.SR_p-.5).abs().le(.05)&(x.LR_p-.5).abs().gt(.1)).sum()),'/',len(x))
 summary=pd.DataFrame(records);summary.to_csv(out/'summary.tsv',sep='\t',index=False);pd.concat(genes).to_csv(out/'per_gene.tsv.gz',sep='\t',index=False);pd.concat(allrows).to_csv(out/'matched_rows.tsv.gz',sep='\t',index=False)
 print(summary.round(5).to_string(index=False))
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 fig,axes=plt.subplots(1,3,figsize=(13,4),sharex=True,sharey=True)
 for ax,(model,x) in zip(axes,pd.concat(allrows).groupby('model',sort=False)):
  for col in ['Model_p','SR_p','LR_p']:
   values=np.sort((x[col]-.5).abs());ax.plot(values,np.arange(1,len(values)+1)/len(values),label=col.replace('_p',''))
  ax.set_title(model);ax.set_xlabel('|H1 proportion - 0.5|');ax.grid(alpha=.2);ax.legend()
 axes[0].set_ylabel('Cumulative fraction of sample-gene rows');fig.tight_layout();fig.savefig(out/'proportion_deviation.pdf');fig.savefig(out/'proportion_deviation.png',dpi=160)
 (out/'README.md').write_text('''# Haplotype proportion audit
Raw p=H1/(H1+H2); no pseudocount, no centering. Sequence-model p is the raw predicted H1 readout divided by H1+H2; it is a model readout share, not a calibrated molecule fraction. PrediXcan signed genetic scores cannot be converted to this proportion.

Use exactly the genes evaluable for both A/D and all SR/LR stages in the all-stratum Pearson >=2 dimensions analysis, and only sample-gene rows in gene-tissue groups with >=2 donors. No new selection on balance. Within each model all three p distributions use identical rows. LR is baseline. SR is WGS-oriented. Different models have different sets.

mean_p is signed and can cancel across effect directions; mean_abs_p_minus_half and mean_major_hap_fraction avoid cancellation. Per-gene summaries are supplied in per_gene.tsv.gz. Depth varies between assays; raw proportion spread includes sampling noise. These descriptive distributions test shrinkage/imbalance scale, not whether that scale alone explains Pearson correlation. A common linear rescaling cannot change Pearson r.
''')
if __name__=='__main__':main()
