"""Sensitivity to SR population-phase alignment and optional LA-to-WGS scores."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .sr_lr_evaluate import compare, ENDPOINTS
from .correlation_ratios import add_ratios
from .gene_evaluate import BINS, require
from .tables import new_output, provenance


def sr_majority_agreement(values):
    require(((values>=0)&(values<=1)).all(),'Invalid SR same-orientation agreement')
    # Flipped genes have raw agreement near zero but GOOD phase alignment.
    return np.maximum(values,1-values)


def attach_lr_scores(rows, scores):
    keys=['sample_id','gene_id']
    fields=['lr_kept_min_phi','lr_kept_min_anchors','lr_kept_depth','lr_n_H1','lr_n_H2']
    require(not scores.duplicated(keys).any(),'Duplicate LR phase-score keys')
    require(np.isfinite(scores[fields]).all().all(),'Nonfinite LR phase scores')
    require(scores.lr_kept_min_phi.between(0,1).all(),'Invalid LR phi')
    require((scores[fields[1:]]>=0).all().all(),'Negative LR phase support/counts')
    named=scores[keys+fields].rename(columns={'lr_n_H1':'score_n_H1','lr_n_H2':'score_n_H2'})
    result=rows.merge(named,on=keys,how='left',validate='many_to_one')
    has=result.lr_kept_min_phi.notna()
    for left,right in [('n_H1','score_n_H1'),('n_H2','score_n_H2'),('phasable_depth','lr_kept_depth')]:
        require(np.allclose(result.loc[has,left],result.loc[has,right],rtol=1e-8,atol=1e-8),
                f'LR phase scores come from different labels: {left}')
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--rows',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--lr-phase',type=Path,help='Validated lr_gene_phase_scores.tsv from original contributing blocks')
    a=p.parse_args();out=new_output(a.out)
    rows=pd.read_csv(a.rows,sep='\t')
    require(not rows.duplicated(['sample_id','gene_id','model']).any(),'Duplicate model keys')
    if a.lr_phase:
        rows=attach_lr_scores(rows,pd.read_csv(a.lr_phase,sep='\t'))
    rows['sr_majority_agreement']=sr_majority_agreement(rows.sr_phase_agreement)
    require(rows.sr_phase_status.isin(['same','flipped']).all(),'Unexpected unresolved SR phase')
    retained=np.isclose(rows.kept_share,1,rtol=0,atol=1e-10)
    filters={
      'baseline':pd.Series(True,index=rows.index),
      'SR_agreement_ge0.90_anchors_ge2':(rows.sr_majority_agreement>=.90)&(rows.sr_phase_n_anchors>=2),
      'SR_agreement_ge0.95_anchors_ge2':(rows.sr_majority_agreement>=.95)&(rows.sr_phase_n_anchors>=2),
      'SR_agreement_1_anchors_ge2':np.isclose(rows.sr_majority_agreement,1,rtol=0,atol=1e-10)&(rows.sr_phase_n_anchors>=2),
      'SR_agreement_1_anchors_ge5':np.isclose(rows.sr_majority_agreement,1,rtol=0,atol=1e-10)&(rows.sr_phase_n_anchors>=5),
      'LR_all_blocked_reads_retained':retained,
      'SR_agreement_1_anchors_ge5_LR_all_retained':np.isclose(rows.sr_majority_agreement,1,rtol=0,atol=1e-10)&(rows.sr_phase_n_anchors>=5)&retained,
    }
    if a.lr_phase:
        filters['LR_score_available']=rows.lr_kept_min_phi.notna()
        for cutoff in [.9,.95,1.]:
            filters[f'LR_min_phi_ge{cutoff:g}']=(rows.lr_kept_min_phi>=cutoff-1e-12)
            mask=(rows.lr_kept_min_phi>=cutoff-1e-12)&(rows.lr_kept_min_anchors>=2)
            name=f'LR_min_phi_ge{cutoff:g}_anchors_ge2'
            filters[name]=mask
            filters[name+'_SR_agreement_1_anchors_ge5']=mask & filters['SR_agreement_1_anchors_ge5']
    audit=rows[['sample_id','gene_id','model','sr_phase_status','sr_phase_agreement','sr_majority_agreement','sr_phase_n_anchors','kept_share']].copy()
    if a.lr_phase:
        audit['lr_kept_min_phi']=rows.lr_kept_min_phi
        audit['lr_kept_min_anchors']=rows.lr_kept_min_anchors
    for name,mask in filters.items():audit[name]=mask
    audit.to_csv(out/'filter_audit.tsv.gz',sep='\t',index=False)
    metrics,summary=[],[]
    for name,mask in filters.items():
        for model,group in rows[mask].groupby('model'):
            for stratum in ['all']+BINS:
                sub=group if stratum=='all' else group[group.fraction_bin.eq(stratum)]
                result=compare(sub)
                if result.empty:continue
                result=add_ratios(result)
                result['filter']=name;result['model']=model;result['stratum']=stratum
                metrics.append(result)
                valid=result[result.paired_all_four]
                rec=dict(filter=name,model=model,stratum=stratum,n_rows=len(sub),
                         n_samples=sub.sample_id.nunique(),n_genes=len(valid))
                for e in ENDPOINTS:rec[e+'_median']=valid[e].median()
                for e in ['lr_delta_r','sr_delta_r','delta_contrast_lr_minus_sr']:rec[e+'_mean']=valid[e].mean()
                rec['lr_ratio_median']=valid.lr_ratio_A2_over_D2.replace([np.inf,-np.inf],np.nan).median()
                rec['sr_ratio_median']=valid.sr_ratio_A2_over_D2.replace([np.inf,-np.inf],np.nan).median()
                q=valid.sr_ratio_A2_over_D2 / valid.lr_ratio_A2_over_D2
                q=q[np.isfinite(q) & (q>0)]
                rec['n_finite_positive_Q']=len(q)
                rec['Q_SR_over_LR_median']=q.median()
                rec['fraction_Q_gt1']=(q>1).mean() if len(q) else np.nan
                summary.append(rec)
    met=pd.concat(metrics,ignore_index=True);s=pd.DataFrame(summary)
    met.to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    s.to_csv(out/'summary.tsv',sep='\t',index=False)
    report=['# Phase filtering sensitivity','',
            'SR majority agreement = max(raw same-orientation fraction, 1 - that fraction). '
            'This is v8/v9 population-phase gene-span agreement, NOT phASER RNA-phase correctness. '
            'kept_share measures retained blocked-read coverage, NOT alignment agreement. '
            + ('LA-to-WGS scores supplied and counts checked against current labels. '
               'LR filters require the minimum phi and anchor count across all contributing blocks.'
               if a.lr_phase else 'LA-to-WGS scores are absent; no LR phi filtering has been performed.'), '',
            'Every filter recomputes gene×tissue means on the same LR/SR rows, retains genes '
            'with all four correlations defined and >=2 within-group dimensions. Fraction '
            'strata use LR final (H1+H2)/total. Different filters may retain different genes.', '',
            '| Filter | Rows | Genes | LR average | LR contrast | SR average | SR contrast |',
            '|---|---:|---:|---:|---:|---:|---:|']
    for r in s[s.stratum.eq('all')].itertuples(index=False,name=None):
        d=dict(zip(s.columns,r))
        report.append('| '+d['filter']+' | '+str(d['n_rows'])+' | '+str(d['n_genes'])+' | '+' | '.join(f'{d[e+"_median"]:.3f}' for e in ENDPOINTS)+' |')
    report+=['','For true LR phase-score filtering, export the minimum phi_g and minimum anchor '
             'support over blocks contributing to each gene label, plus the block-level table and '
             'run configuration. Filtering by gene-level minimum preserves current labels; dropping '
             'individual blocks requires rebuilding haplotype counts and fractions. No BAM rerun is '
             'needed if the original reconciliation tables still exist.']
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.rows]+([a.lr_phase] if a.lr_phase else []),dict(sr_score='max(p,1-p)',lr_phi_available=bool(a.lr_phase),
                               lr_retention_is_not_phase_score=True,filters=list(filters)),dict(rows=len(rows)))
    print(s[s.stratum.eq('all')][['filter','n_rows','n_genes']+[e+'_median' for e in ENDPOINTS]].to_string(index=False))


if __name__=='__main__':main()
