"""Render cohort diagnostics from saved summary tables."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 p=Path(__file__).resolve().parents[1]/'runs/cohort_direct_evaluation_2026-10-13';s=pd.read_csv(p/'summary.tsv',sep='\t');s=s[(s.method=='pearson')&(s.min_dimensions==2)]
 strata=['all','<=25%','(25%,50%]','(50%,75%]','>75%']
 fig,axes=plt.subplots(2,2,figsize=(13,8),sharey=True)
 for i,model in enumerate(['alphagenome','predixcan']):
  for j,ep in enumerate(['average','contrast']):
   ax=axes[i,j];d=s[(s.model==model)&(s.endpoint==ep)];cols=['SR_average','LR_average'] if ep=='average' else ['SR','baseline','HP_DEL','LOSO']
   for c in cols:
    v=d[d.measurement==c].set_index('stratum').reindex(strata);ax.plot(range(5),v.median_r,marker='o',label=c.replace('_',' '))
   ns=d.groupby('stratum').n_genes.first();ax.set_xticks(range(5),[f'{x}\nn={ns.get(x,0)}' for x in strata]);ax.axhline(0,color='gray',lw=.6);ax.set_title(f'{model}: {ep}');ax.set_ylabel('Median per-gene Pearson r');ax.legend(fontsize=8)
 fig.suptitle('Gene x tissue mean-centered; fixed baseline LR fraction strata\nAverage and contrast: identical rows and common evaluable genes across SR and all LR stages.');fig.tight_layout();fig.savefig(p/'cohort_correlations.pdf');fig.savefig(p/'cohort_correlations.png',dpi=180)
 summary=s[s.stratum.eq('all')]
 lines=['# Cohort direct-haplotag evaluation, 2026-10-13','',
 '52 non-replicate libraries after WY7C exclusion. Numerical predictions locally available for AlphaGenome (39 matched samples) and PrediXcan (47). Borzoi and Enformer were reported available on server, but numerical scores are not in this transfer. No new predictions were run.', '',
 'Pearson: center each measurement and prediction within gene x tissue, without SD scaling. Exclude singleton donor groups. Correlate centered values within each gene across retained tissues/donors. Primary minimum dimensions = rows minus tissue groups >=2; >=5 and >=10 sensitivities included. Spearman ranks these centered residuals within each gene.', '',
 'Average = log2(1+total/full library*1e6/2), includes unphasable reads in total; evaluated on the same contrast-qualified rows and common defined genes as contrast. Contrast = log2((H1+0.5)/(H2+0.5)). SR remains unchanged. Contrast compares identical sample-gene rows and genes across SR, baseline, HP/DEL and LOSO, each with >=20 assigned reads, valid SR orientation. Filtering effects cannot change the comparison gene set. Baseline phasability fixes strata for every stage. Within each stratum, recenter after selection.', '',
 'Models have different gene/row sets: coefficients below compare measurements within each model, not head-to-head model performance. AG prediction availability remains biased toward the prior LA gene selection. All counts passed unique-key, library-sum and unchanged-total-across-stage checks.','',
 '| Model | Endpoint | Measurement | Genes | Pearson median |','|---|---|---|---:|---:|']
 for r in summary.itertuples():lines.append(f'| {r.model} | {r.endpoint} | {r.measurement} | {r.n_genes} | {r.median_r:.4f} |')
 lines+=['','## Interpretation','','AG average is nearly equal between SR and new LR. AG contrast remains higher for SR. PrediXcan favors SR on both endpoints. HP/DEL and LOSO provide no overall improvement on the available predictions; baseline remains primary. Higher baseline phasability associates with better PrediXcan LR contrast, but AG is not monotonic. The >=5 dimension analysis preserves these main directions.', '',
 'Average and contrast now use identical sample-gene rows and the intersection of genes with all six correlations defined, within each model/stratum. This corrects the earlier endpoint-specific gene selection. paired_A_D.tsv contains corresponding paired comparisons. Nominal paired t-test p-values are exploratory because genes share donors and are not independent biological replicates.','',
 'Files: summary.tsv (all strata, methods and dimension cutoffs); gene_metrics.tsv.gz; coverage.tsv; paired_A_D.tsv; per-model endpoint row tables; run.json; cohort_correlations.pdf/png. Reproduce from study root with python3 -m hapbench.cohort_direct_evaluate; plot with python3 -m hapbench.plot_cohort_direct.']
 (p/'REPORT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
