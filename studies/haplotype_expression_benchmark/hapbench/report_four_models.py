"""Render paired A/D results from the four-model cohort run."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def main():
 p=Path(__file__).resolve().parents[1]/'runs/cohort_four_models_2026-10-13';s=pd.read_csv(p/'summary.tsv',sep='\t');s=s[(s.method=='pearson')&(s.min_dimensions==2)];coverage=pd.read_csv(p/'coverage.tsv',sep='\t')
 models=['alphagenome','borzoi','enformer','predixcan'];strata=['all','<=25%','(25%,50%]','(50%,75%]','>75%']
 fig,axes=plt.subplots(4,2,figsize=(13,14),sharey=True)
 for i,model in enumerate(models):
  for j,endpoint in enumerate(['average','contrast']):
   ax=axes[i,j];d=s[s.model.eq(model)&s.endpoint.eq(endpoint)];cols=['SR_average','LR_average'] if endpoint=='average' else ['SR','baseline','HP_DEL','LOSO']
   for c in cols:
    v=d[d.measurement.eq(c)].set_index('stratum').reindex(strata);ax.plot(range(5),v.median_r,marker='o',label=c.replace('_',' '))
   ns=d.groupby('stratum').n_genes.first();ax.set_xticks(range(5),[f'{v}\nn={ns.get(v,0)}' for v in strata]);ax.set_title(f'{model}: {endpoint}');ax.axhline(0,color='gray',lw=.5);ax.set_ylabel('Median per-gene Pearson r');ax.legend(fontsize=8)
 fig.suptitle('Same A/D rows and evaluable genes within each model and stratum\nGene x tissue centered; baseline LR phasability bins; >=2 within-group dimensions');fig.tight_layout();fig.savefig(p/'correlations.pdf');fig.savefig(p/'correlations.png',dpi=160)
 lines=['# Four-model evaluation, 2026-10-13','', 'Prediction transfer f44225e replaces earlier AG transfer and supplies Borzoi and Enformer. Round 3 new-gene predictions are not included. Exclude WY7C and replicate libraries. SR rules unchanged.','',
 'Each model and stratum uses the SAME sample-gene rows for average and contrast, then the intersection of genes with all six correlations defined: SR/LR average and SR/baseline/HP-DEL/LOSO contrast. Gene sets differ BETWEEN models; this is not a common-four-model comparison.', '',
 'Observed average: log2(1+CPM/2), full library total including unphasable reads. LR marker filters do not change totals. Contrast: log2((H1+0.5)/(H2+0.5)); all four observed contrast versions require depth >=20 and SR valid orientation. Predictions: sequence-model log2(1+mean H1/H2), log2 haplotype ratio with epsilon 1e-6; PrediXcan signed linear score unchanged. Enformer uses CAGE/TSS readout, AG/Borzoi RNA readouts.','',
 'Center within gene x tissue after row/stratum selection; no SD scaling; remove singleton groups. Primary >=2 within-group dimensions; >=5 and >=10 included in summary. Spearman ranks centered residuals within gene. Fractions are baseline LR (H1+H2)/total and remain fixed across filters.','',
 '| Model | Samples with matched rows | Common genes | SR A | LR A | SR D | Baseline D | HP/DEL D | LOSO D |','|---|---:|---:|---:|---:|---:|---:|---:|---:|']
 for model in models:
  d=s[s.model.eq(model)&s.stratum.eq('all')].set_index('measurement');n=int(d.n_genes.iloc[0]);samples=int(coverage[coverage.model.eq(model)].samples.iloc[0]);cols=['SR_average','LR_average','SR','baseline','HP_DEL','LOSO']
  lines.append(f'| {model} | {samples} | {n} | '+' | '.join(f'{d.loc[c,"median_r"]:.3f}' for c in cols)+' |')
 lines+=['','All coefficients are medians of per-gene Pearson r. Tables and PDF contain phasability strata. paired_A_D.tsv contains exploratory paired A/D tests; shared donors and gene dependence limit nominal p-value interpretation. README accompanies the selected genes and complete matching rows, stored in gene_metrics.tsv.gz and per-model endpoint rows.']
 (p/'REPORT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
