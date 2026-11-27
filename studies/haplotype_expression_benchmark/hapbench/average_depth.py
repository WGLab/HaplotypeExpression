"""Compare SR/LR average prediction versus LR total depth, independently of ASE QC."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .gene_evaluate import gene_metrics, require
from .tables import new_output, provenance


def average_metrics(rows):
    data=rows.copy()
    # Reuse paired centered-correlation engine with LR average and SR average as endpoints.
    data['observed_average']=data.lr_average
    data['observed_contrast']=data.sr_average
    data['predicted_contrast']=data.predicted_average
    data['phasable_frac']=np.nan
    data['phasable_depth']=np.nan
    metrics,_=gene_metrics(data)
    if metrics.empty:return metrics
    return metrics.rename(columns={'r_average':'r_lr_average','r_contrast':'r_sr_average',
                                    'delta_r':'gap_sr_minus_lr'})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bundle',type=Path,required=True)
    p.add_argument('--sr-bundle',type=Path,required=True)
    p.add_argument('--sr-totals',type=Path,required=True)
    p.add_argument('--previous-rows',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    samples=pd.read_csv(a.bundle/'samples.tsv',sep='\t')
    counts=pd.read_csv(a.bundle/'total_counts.tsv',sep='\t')
    predictions=pd.read_csv(a.bundle/'predixcan_predictions.tsv',sep='\t')
    matches=pd.read_csv(a.sr_bundle/'sr_sample_match.tsv',sep='\t')
    sr=pd.read_csv(a.sr_totals,sep='\t',usecols=['sr_sample_id','gene_id','n_reads_all','library_size'])
    require(not predictions.duplicated(['sample_id','gene_id','model']).any(),'Duplicate predictions')
    require(not counts.duplicated(['sample_id','gene_id']).any(),'Duplicate LR counts')
    for frame,key in [(counts,'sample_id'),(sr,'sr_sample_id')]:
        require(np.isfinite(frame[['n_reads_all','library_size']]).all().all(),'Nonfinite counts')
        require((frame.n_reads_all>=0).all() and (frame.library_size>0).all(),'Invalid counts')
        s=frame.groupby(key).agg(n=('library_size','nunique'),lib=('library_size','first'),total=('n_reads_all','sum'))
        require((s.n==1).all() and np.allclose(s.lib,s.total),'Incomplete full-gene library size')
    counts['lr_average']=np.log2(1+1e6*counts.n_reads_all/counts.library_size)
    counts=counts.rename(columns={'n_reads_all':'lr_total'})
    sr['sr_average']=np.log2(1+1e6*sr.n_reads_all/sr.library_size)
    sr=sr.rename(columns={'n_reads_all':'sr_total_read_ends'})
    complete=predictions[predictions.qc_status.eq('complete')].copy()
    require(np.isfinite(complete.predicted_average).all(),'Nonfinite prediction')
    # Full total-expression rows: no LA phase, phasable depth or SR allele-QC selection.
    m=complete.merge(counts[['sample_id','gene_id','lr_total','lr_average']],on=['sample_id','gene_id'],validate='many_to_one')
    m=m.merge(samples[['sample_id','donor_id','tissue']],on='sample_id',suffixes=('','_sample'),validate='many_to_one')
    for col in ['donor_id','tissue']:require((m[col]==m[col+'_sample']).all(),'Sample identity mismatch')
    matches=matches[matches.match_level.isin(['same_aliquot','same_specimen','donor_tissue_only'])]
    m=m.merge(matches[['lr_sample_id','sr_sample_id','match_level']],left_on='sample_id',right_on='lr_sample_id',validate='many_to_one')
    m=m.merge(sr[['sr_sample_id','gene_id','sr_total_read_ends','sr_average']],on=['sr_sample_id','gene_id'],validate='many_to_one')
    require(not m.duplicated(['model','donor_id','tissue','gene_id']).any(),'Replicate rows unresolved')
    previous=pd.read_csv(a.previous_rows,sep='\t',usecols=['model','sample_id','gene_id']).assign(previous_four_endpoint=True)
    m=m.merge(previous,on=['model','sample_id','gene_id'],how='left',validate='one_to_one')
    m['previous_four_endpoint']=m.previous_four_endpoint.eq(True)
    m.to_csv(out/'average_matched_rows.tsv.gz',sep='\t',index=False)
    summaries,all_metrics=[] ,[]
    for cohort,cohort_rows in [('average_only_no_ASE_QC',m),('previous_four_endpoint_rows',m[m.previous_four_endpoint])]:
        for model,rows in cohort_rows.groupby('model'):
            baseline=average_metrics(rows)
            masks={'all':pd.Series(True,index=rows.index)}
            for n in [50,100,200,500,1000]:masks[f'LR_total_ge{n}']=rows.lr_total>=n
            for lo,hi in [(0,50),(50,100),(100,200),(200,500),(500,1000)]:
                masks[f'LR_total_{lo}_to_lt{hi}']=(rows.lr_total>=lo)&(rows.lr_total<hi)
            masks['LR_total_1000_plus']=rows.lr_total>=1000
            for name,mask in masks.items():
                sub=rows[mask];metrics=average_metrics(sub)
                if metrics.empty:continue
                metrics['cohort']=cohort;metrics['model']=model;metrics['depth_subset']=name
                all_metrics.append(metrics)
                for dims in [2,5]:
                    good=metrics[metrics.exclusion_reason.eq('') & (metrics.n_within_group_dimensions>=dims)]
                    same=baseline[baseline.gene_id.isin(good.gene_id)&baseline.exclusion_reason.eq('')]
                    rec=dict(cohort=cohort,model=model,depth_subset=name,min_dimensions=dims,
                             n_rows=len(sub),n_genes=len(good),lr_r_median=good.r_lr_average.median(),
                             sr_r_median=good.r_sr_average.median(),mean_paired_gap_sr_minus_lr=good.gap_sr_minus_lr.mean(),
                             fraction_sr_better=(good.gap_sr_minus_lr>0).mean() if len(good) else np.nan,
                             lr_total_median=sub.lr_total.median(),sr_total_median=sub.sr_total_read_ends.median(),
                             baseline_same_genes_mean_gap=same.gap_sr_minus_lr.mean())
                    summaries.append(rec)
    s=pd.DataFrame(summaries)
    s.to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.concat(all_metrics,ignore_index=True).to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    report=['# Average-only correlation versus LR total depth','',
            'Both platforms use log2(CPM+1) from full-gene library sizes. Predictions are unchanged. '
            'Within each selected row set, center by gene×tissue without SD scaling; require >=2 '
            'within-group dimensions (also report >=5), nonzero variance for both average endpoints. '
            'No contrast correlation enters eligibility.', '',
            'The main cohort includes complete PrediXcan predictions with matched LR/SR total counts, '
            'without phasing or ASE-depth filters. A second cohort restricts to the previous four-endpoint '
            'row set to distinguish changing the cohort from the total-depth sensitivity.', '',
            '| Cohort | LR total threshold | Genes | LR median r | SR median r | Mean paired SR-LR gap |',
            '|---|---|---:|---:|---:|---:|']
    for r in s[(s.min_dimensions==2)&(s.depth_subset.eq('all')|s.depth_subset.str.contains('_ge'))].itertuples():
        report.append(f'| {r.cohort} | {r.depth_subset} | {r.n_genes} | {r.lr_r_median:.3f} | {r.sr_r_median:.3f} | {r.mean_paired_gap_sr_minus_lr:.3f} |')
    report+=['','Higher depth selects more highly expressed genes and changes available donors/tissues. '
             'This is an observational sensitivity, not depth-matched resampling or proof of a depth mechanism. '
             'baseline_same_genes_mean_gap restricts the unfiltered result to each retained gene set; '
             'those baseline correlations use all available rows for those genes. '
             'SR RNASeQC depth counts read ends; LR counts molecules/reads, so their absolute counts '
             'are not equated. All results are descriptive.']
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.bundle/'samples.tsv',a.bundle/'total_counts.tsv',a.bundle/'predixcan_predictions.tsv',
                    a.sr_bundle/'sr_sample_match.tsv',a.sr_totals,a.previous_rows],
               dict(normalization='log2(CPM+1)',depth_thresholds=[50,100,200,500,1000],min_dimensions=[2,5]),
               dict(rows=len(m),samples=m.sample_id.nunique()))
    print(s[(s.min_dimensions==2)&(s.depth_subset.eq('all')|s.depth_subset.str.contains('_ge'))][['cohort','depth_subset','n_rows','n_genes','lr_r_median','sr_r_median','mean_paired_gap_sr_minus_lr']].to_string(index=False))


if __name__=='__main__':main()
