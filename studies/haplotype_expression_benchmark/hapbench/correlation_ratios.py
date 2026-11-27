"""Descriptive per-gene squared-correlation ratios; not heritability estimates."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .tables import new_output, provenance


def add_ratios(frame):
    out=frame.copy()
    for platform in ['lr','sr']:
        a=out[platform+'_r_average'];d=out[platform+'_r_contrast']
        ok=np.isfinite(a)&np.isfinite(d)
        out[platform+'_both_positive']=ok & (a>0) & (d>0)
        out[platform+'_denominator_abs_lt_0_1']=d.abs()<.1
        out[platform+'_ratio_A2_over_D2']=np.nan
        nonzero=ok & d.ne(0)
        out.loc[nonzero,platform+'_ratio_A2_over_D2']=(a[nonzero]/d[nonzero])**2
        out[platform+'_log2_ratio_A2_over_D2']=np.nan
        logok=nonzero & a.ne(0)
        out.loc[logok,platform+'_log2_ratio_A2_over_D2']=2*(np.log2(a[logok].abs())-np.log2(d[logok].abs()))
        out[platform+'_ratio_status']=np.where(~ok,'undefined_correlation',
            np.where(d.eq(0),'zero_denominator',np.where(a.eq(0),'zero_numerator','finite_nonzero')))
    out['paired_log2_ratio_lr_over_sr']=out.lr_log2_ratio_A2_over_D2-out.sr_log2_ratio_A2_over_D2
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--metrics',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    data=pd.read_csv(a.metrics,sep='\t')
    data=add_ratios(data[data.paired_all_four].copy())
    data.to_csv(out/'gene_ratios.tsv',sep='\t',index=False)
    records=[]
    for (model,stratum),group in data.groupby(['model','stratum'],sort=False):
        masks={'all_paired':pd.Series(True,index=group.index),
               'all_four_r_positive':group.lr_both_positive & group.sr_both_positive,
               'both_abs_rD_ge_0.1':~group.lr_denominator_abs_lt_0_1 & ~group.sr_denominator_abs_lt_0_1,
               'dimensions_ge5':group.n_within_group_dimensions>=5,
               'dimensions_ge10':group.n_within_group_dimensions>=10}
        for subset,mask in masks.items():
            rows=group[mask]
            rec=dict(model=model,stratum=stratum,subset=subset,n_genes=len(rows))
            for platform in ['lr','sr']:
                r=rows[platform+'_ratio_A2_over_D2'];finite=r[np.isfinite(r)]
                rec.update({platform+'_n_finite':len(finite),platform+'_median_ratio':finite.median(),
                            platform+'_ratio_q25':finite.quantile(.25),platform+'_ratio_q75':finite.quantile(.75),
                            platform+'_fraction_ratio_lt1':(finite<1).mean() if len(finite) else np.nan,
                            platform+'_n_both_positive':int(rows[platform+'_both_positive'].sum()),
                            platform+'_n_small_denominator':int(rows[platform+'_denominator_abs_lt_0_1'].sum())})
            diff=rows.paired_log2_ratio_lr_over_sr
            diff=diff[np.isfinite(diff)]
            rec['n_paired_finite_logratios']=len(diff)
            rec['median_paired_log2_lr_over_sr']=diff.median()
            rec['fraction_LR_ratio_lower_than_SR']=(diff<0).mean() if len(diff) else np.nan
            records.append(rec)
    summary=pd.DataFrame(records);summary.to_csv(out/'summary.tsv',sep='\t',index=False)
    report=['# Per-gene correlation ratios','',
            'R = r_average^2 / r_contrast^2, computed separately for every gene and platform. '
            'R < 1 means stronger absolute contrast correlation; squaring removes direction. '
            'Original signed correlations and sign/denominator flags are retained. No epsilon, '
            'clipping or ratio averaging. Zero denominator is undefined; zero numerator gives R=0 '
            'and an undefined log ratio. Finite ratios are summarized by median and IQR.', '',
            'Draft equation: R = (h_A^2 / lambda_D) * kappa, kappa=q_A/q_D. This requires '
            'fixed-gene/fixed-tissue additive-scale components and orthogonal residuals. Our '
            'logCPM/log-ratio endpoints pooled across tissues do not satisfy that identity by '
            'construction. These are descriptive ratios, not estimates of h_A^2, lambda_D or kappa. '
            'SR and LR need not share kappa, so a ratio-of-ratios does not isolate measurement reliability.', '',
            'All-four-positive, absolute-denominator >=0.1, and information-dimension subsets are '
            'diagnostic sensitivities, not post-hoc replacements for the primary set. Their gene '
            'composition differs. Sampling uncertainty of small-donor correlations is substantial.', '',
            '| Stratum | Genes | Median LR R | Median SR R | Fraction LR R < SR R (finite log pairs) |',
            '|---|---:|---:|---:|---:|']
    for r in summary[summary.subset.eq('all_paired')].itertuples():
        report.append(f'| {r.stratum} | {r.n_genes} | {r.lr_median_ratio:.3f} | {r.sr_median_ratio:.3f} | {r.fraction_LR_ratio_lower_than_SR:.1%} |')
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.metrics],dict(ratio='r_average^2/r_contrast^2',epsilon=None,descriptive=True),dict(rows=len(data)))
    print(summary[summary.subset.isin(['all_paired','all_four_r_positive'])][['stratum','subset','n_genes','lr_median_ratio','sr_median_ratio','fraction_LR_ratio_lower_than_SR']].to_string(index=False))


if __name__=='__main__':main()
