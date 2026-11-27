"""Audit phASER fragment / RNASeQC read-end ratios; never call them exact fractions."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .gene_evaluate import fraction_bin, BINS, require
from .tables import new_output, provenance, digest


def proxies(informative, total):
    valid=np.isfinite(informative)&np.isfinite(total)&(informative>=0)&(total>0)
    ratio=(informative/total.where(total>0)).where(valid)
    return pd.DataFrame({'sr_informative_per_read_end_proxy':ratio,
                         'sr_approx_fragment_fraction_2x_proxy':2*ratio,
                         'raw_proxy_gt1':ratio>1,'approx_2x_proxy_gt1':2*ratio>1})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--sr-bundle',type=Path,required=True)
    p.add_argument('--sr-totals',type=Path,required=True)
    p.add_argument('--model-rows',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    for line in (a.sr_bundle/'sha256sums.txt').read_text().splitlines():
        expected,name=line.split(maxsplit=1)
        require(digest(a.sr_bundle/name.strip().lstrip('*'))==expected,'SR bundle checksum mismatch')
    pairs=pd.read_csv(a.sr_bundle/'sr_lr_allelic_pairs.tsv',sep='\t')
    totals=pd.read_csv(a.sr_totals,sep='\t',usecols=['sr_sample_id','gene_id','n_reads_all'])
    require(not pairs.duplicated(['lr_sample_id','gene_id']).any(),'Duplicate pair keys')
    model=pd.read_csv(a.model_rows,sep='\t',usecols=['sample_id','gene_id','model']).rename(columns={'sample_id':'lr_sample_id'})
    keys=model[['lr_sample_id','gene_id']].drop_duplicates().assign(in_model_comparison=True)
    m=pairs.merge(totals,on=['sr_sample_id','gene_id'],how='left',validate='many_to_one')
    m=m.merge(keys,on=['lr_sample_id','gene_id'],how='left',validate='one_to_one')
    m['in_model_comparison']=m.in_model_comparison.eq(True)
    require((m.sr_n_informative.dropna()>=0).all(),'Negative informative count')
    require((m.n_reads_all.dropna()>=0).all(),'Negative gene count')
    known=m.sr_n_A.notna() & m.sr_n_B.notna()
    require(np.allclose((m.sr_n_A+m.sr_n_B)[known],m.sr_n_informative[known]),'SR A+B mismatch')
    # Fractions must not depend on successful SR phase orientation: use raw A+B.
    m['lr_phasable_frac_final']=(m.lr_n_H1+m.lr_n_H2)/m.lr_n_total.where(m.lr_n_total>0)
    m=pd.concat([m,proxies(m.sr_n_informative,m.n_reads_all)],axis=1)
    m['lr_fraction_bin']=fraction_bin(m.lr_phasable_frac_final.clip(0,1))
    m['sr_phasable_frac']=np.nan
    m['sr_nonphasable_fragments']=np.nan
    m['sr_fraction_status']='incompatible_count_units_and_filters'
    m.loc[m.n_reads_all.isna(),'sr_fraction_status']='missing_total'
    m.loc[m.n_reads_all.eq(0),'sr_fraction_status']='zero_total'
    m.loc[m.sr_n_informative.isna(),'sr_fraction_status']='missing_informative_count'
    m.to_csv(out/'fraction_audit.tsv.gz',sep='\t',index=False)
    m[m.raw_proxy_gt1 | m.approx_2x_proxy_gt1 | (m.n_reads_all.eq(0)&m.sr_n_informative.gt(0))].to_csv(out/'incompatible_count_rows.tsv.gz',sep='\t',index=False)
    eligible=m.lr_qc.eq('eligible')
    valid=m.sr_informative_per_read_end_proxy.notna()
    cohorts={'lr_eligible_sr_counts':m[eligible&valid],
             'lr_eligible_sr_depth_ge20':m[eligible&valid&m.sr_n_informative.ge(20)],
             'model_matched':m[m.in_model_comparison&valid]}
    records=[]
    for cohort,frame in cohorts.items():
        for layer in ['all']+BINS:
            s=frame if layer=='all' else frame[frame.lr_fraction_bin==layer]
            rec=dict(cohort=cohort,lr_fraction_bin=layer,n_rows=len(s),n_samples=s.lr_sample_id.nunique(),
                     raw_proxy_gt1=int(s.raw_proxy_gt1.sum()),approx_2x_proxy_gt1=int(s.approx_2x_proxy_gt1.sum()))
            for col in ['lr_phasable_frac_final','sr_informative_per_read_end_proxy',
                        'sr_approx_fragment_fraction_2x_proxy','lr_n_oriented','sr_n_informative','n_reads_all']:
                for q,name in [(.25,'q25'),(.5,'median'),(.75,'q75')]:rec[col+'_'+name]=s[col].quantile(q)
            records.append(rec)
    summary=pd.DataFrame(records);summary.to_csv(out/'summary.tsv',sep='\t',index=False)
    m.groupby(['lr_qc','sr_fraction_status']).size().rename('n_rows').to_csv(out/'attrition.tsv',sep='\t')
    zero=int((eligible&m.n_reads_all.eq(0)&m.sr_n_informative.gt(0)).sum())
    report=['# SR informative fraction audit','',
            'phASER 1.0.1 counts sets of read IDs from SAM QNAME; paired-end mates share QNAME. '
            'RNASeQC v1 counts exon reads per SAM alignment/read end, retaining duplicate flags in separate counters. '
            'The numerator uses WASP-filtered alignments and informative-variant/phase filters; the denominator '
            'uses standard RNASeQC gene quantification. These are not compatible subset counts.', '',
            'Outputs: informative/read-end is a diagnostic ratio. Twice this ratio approximates a fragment '
            'fraction ONLY if exactly two qualifying read ends per gene fragment and compatible filters '
            'and annotation are assumed. Neither assumption is established. Do not clip ratios above one, '
            'subtract counts, interpret 1-ratio as nonphasable fraction, or use these proxies for primary '
            'SR-versus-LR fraction stratification. Exact SR fraction and nonphasable fragments are left missing.', '',
            f'LR-eligible rows with SR total=0 but informative>0: {zero}.', '',
            '| Cohort | Rows | LR fraction median | SR raw proxy median | SR 2x proxy median | raw >1 | 2x >1 |',
            '|---|---:|---:|---:|---:|---:|---:|']
    for r in summary[summary.lr_fraction_bin.eq('all')].itertuples():
        report.append(f'| {r.cohort} | {r.n_rows} | {r.lr_phasable_frac_final_median:.3f} | {r.sr_informative_per_read_end_proxy_median:.3f} | {r.sr_approx_fragment_fraction_2x_proxy_median:.3f} | {r.raw_proxy_gt1} | {r.approx_2x_proxy_gt1} |')
    report+=['','The model-matched cohort is the previous SR/LR comparison key set. The broader cohorts '
             'do not filter SR phase direction, because A+B does not need orientation. All eligible rows '
             'include zero SR informative counts; the >=20 subset has selection bias toward informative genes.', '',
             'Source audit: phASER commit 87fb74feece6f08c1cffab5cff030f54c5baf9b6 (v1.0.1), '
             'phaser/phaser.py and phaser/read_variant_map.py; archived RNASeQC v1.1.9 '
             'https://github.com/francois-a/rnaseqc, src/CountReadMetricsWalker.java and '
             'src/IntronicExpressionReadBlockWalker.java. See SERVER_TASK for matched fragment denominator pilot.']
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.sr_bundle/'sr_lr_allelic_pairs.tsv',a.sr_totals,a.model_rows],
               dict(exact_sr_fraction=False,raw_proxy='phaser_QNAME_count/RNASeQC_read_ends',
                    approximate_proxy='2*raw_proxy',clip=False,subtract=False),dict(rows=len(m)))
    print(summary[summary.lr_fraction_bin.eq('all')][['cohort','n_rows','lr_phasable_frac_final_median','sr_informative_per_read_end_proxy_median','raw_proxy_gt1','approx_2x_proxy_gt1']].to_string(index=False))
    print('Eligible SR total=0 but informative>0:',zero)


if __name__=='__main__':main()
