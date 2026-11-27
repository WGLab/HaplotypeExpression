"""Per-sample bidirectional coverage; existing SR export is LA-gene restricted."""
from pathlib import Path
import pandas as pd
import numpy as np
S=Path(__file__).resolve().parents[1]
def main():
 root=S/'results_transfer/2026-10-12_cohort_haplotag/cohort_haplotag_eval_2026-10-12';out=S/'runs/phase_coverage_2026-10-13';out.mkdir(parents=True,exist_ok=True)
 summary=pd.read_csv(root/'results/per_sample_summary.tsv',sep='\t');summary=summary[~summary.sample_id.str.contains('_rep')&summary.donor_id.ne('GTEX-WY7C')]
 sr=pd.read_csv(S/'results_transfer/2026-10-12_n54/sr_lr_bundle_n54_2026-10-12/sr_lr_allelic_pairs.tsv',sep='\t').rename(columns={'lr_sample_id':'sample_id'})
 records=[];rows=[]
 for sample in summary.sample_id:
  lr=pd.read_csv(root/'tables'/sample/'gene_counts.tsv.gz',sep='\t');p=sr[sr.sample_id.eq(sample)];assert not lr.gene_id.duplicated().any() and not p.gene_id.duplicated().any()
  x=lr[['gene_id','n_total','n_H1','n_H2']].merge(p[['gene_id','sr_n_informative','sr_phase_status','sr_qc','sr_sample_id']],on='gene_id',how='outer',validate='one_to_one',indicator=True)
  x['lr_depth']=x.n_H1+x.n_H2;x['sample_id']=sample;x['tissue']=summary.set_index('sample_id').loc[sample,'tissue'];x['lr_known']=x.n_total.notna();x['sr_known']=x.sr_n_informative.notna()
  x['comparable']=x.lr_known&x.sr_known;x['lr_eligible']=x.lr_depth.ge(20);x['sr_eligible']=x.sr_n_informative.ge(20);x['sr_oriented']=x.sr_eligible&x.sr_phase_status.isin(['same','flipped'])
  rows.append(x);v=x[x.comparable]
  rec=dict(sample_id=sample,tissue=x.tissue.iloc[0],matched_sr=bool(p.sr_sample_id.notna().any()),LR_full_eligible=int(x.lr_eligible.sum()),LR_eligible_SR_unknown=int((x.lr_eligible&~x.sr_known).sum()),SR_export_eligible=int(x.sr_eligible.sum()),SR_eligible_LR_unknown=int((x.sr_eligible&~x.lr_known).sum()),comparable_genes=len(v),LR_comparable=int(v.lr_eligible.sum()),SR_comparable=int(v.sr_eligible.sum()),both=int((v.lr_eligible&v.sr_eligible).sum()),LR_only=int((v.lr_eligible&~v.sr_eligible).sum()),SR_only=int((~v.lr_eligible&v.sr_eligible).sum()),SR_oriented_comparable=int(v.sr_oriented.sum()),LR_only_vs_oriented=int((v.lr_eligible&~v.sr_oriented).sum()),SR_only_oriented=int((~v.lr_eligible&v.sr_oriented).sum()))
  if not rec['matched_sr']:
   for c in ['SR_export_eligible','SR_eligible_LR_unknown','comparable_genes','LR_comparable','SR_comparable','both','LR_only','SR_only','SR_oriented_comparable','LR_only_vs_oriented','SR_only_oriented']:rec[c]=np.nan
  records.append(rec)
 d=pd.DataFrame(records);d.to_csv(out/'per_sample.tsv',sep='\t',index=False);pd.concat(rows,ignore_index=True).to_csv(out/'gene_rows.tsv.gz',sep='\t',index=False)
 paired=d[d.matched_sr];assert (paired.LR_comparable==paired.both+paired.LR_only).all();assert (paired.SR_comparable==paired.both+paired.SR_only).all()
 print(paired[['LR_comparable','SR_comparable','both','LR_only','SR_only','SR_oriented_comparable','LR_only_vs_oriented','SR_only_oriented']].sum().to_string());print('LR wins',sum(paired.LR_comparable>paired.SR_comparable),'of',len(paired))
 import matplotlib
 matplotlib.use('Agg')
 import matplotlib.pyplot as plt
 v=paired.sort_values(['tissue','sample_id']);y=np.arange(len(v));fig,ax=plt.subplots(figsize=(11,15));ax.barh(y-.19,v.LR_comparable,height=.36,label='LR baseline');ax.barh(y+.19,v.SR_comparable,height=.36,label='SR A+B depth >=20');ax.set_yticks(y,[f'{r.sample_id} | {r.tissue}' for r in v.itertuples()],fontsize=7);ax.invert_yaxis();ax.set_xlabel('Genes with >=20 allele-assigned reads');ax.legend();ax.set_title('Provisional paired coverage: existing SR export / common gene records\nSR export is restricted to old LA gene rows; not whole-transcriptome coverage');fig.tight_layout();fig.savefig(out/'per_sample_coverage.pdf');fig.savefig(out/'per_sample_coverage.png',dpi=150)
 lines=['# Bidirectional phaseable gene coverage (provisional)','','No model prediction requirement or correlation eligibility filter. LR baseline: H1+H2>=20. SR: raw phased A+B>=20, regardless of WGS orientation; oriented coverage reported separately. No minimum on both haplotypes individually. WY7C and replicates excluded.', '', 'CRITICAL: sr_lr_pairs.py left-joins SR to old LA gene rows. Current SR records therefore do not represent all SR genes. Primary paired columns restrict to gene rows with known counts on both assays; no missing record is imputed as zero. These counts cannot establish whole-transcriptome LR coverage superiority. Five unmatched samples have NA SR comparison fields.', '', 'Full LR coverage and LR genes with unknown SR evidence are separate columns. All per-sample counts are in per_sample.tsv. Per-gene audit in gene_rows.tsv.gz. Figure displays the restricted comparison explicitly.','', '| Sample | Tissue | LR paired | SR paired | Both | LR only | SR only |','|---|---|---:|---:|---:|---:|---:|']
 for r in paired.itertuples():lines.append(f'| {r.sample_id} | {r.tissue} | {int(r.LR_comparable)} | {int(r.SR_comparable)} | {int(r.both)} | {int(r.LR_only)} | {int(r.SR_only)} |')
 (out/'REPORT.md').write_text('\n'.join(lines)+'\n')
if __name__=='__main__':main()
