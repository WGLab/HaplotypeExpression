"""Four-endpoint comparison on identical SR/LR rows and evaluable genes."""
import argparse
import html
from pathlib import Path
import numpy as np
import pandas as pd
from .gene_evaluate import BINS, KEY, gene_metrics, load_bundle, require
from .tables import digest, new_output, provenance


ENDPOINTS = ['lr_r_average','lr_r_contrast','sr_r_average','sr_r_contrast']


def compare(rows):
    lr, _ = gene_metrics(rows)
    sr_rows = rows.copy()
    sr_rows['observed_average'] = sr_rows.sr_average
    sr_rows['observed_contrast'] = sr_rows.sr_log2_contrast
    sr, _ = gene_metrics(sr_rows)
    if lr.empty or sr.empty:
        return pd.DataFrame()
    rename = ['r_average','r_contrast','delta_r','exclusion_reason']
    lr = lr.rename(columns={c:'lr_'+c for c in rename})
    sr = sr[['gene_id']+rename].rename(columns={c:'sr_'+c for c in rename})
    result = lr.merge(sr, on='gene_id', validate='one_to_one')
    result['paired_all_four'] = result.lr_exclusion_reason.eq('') & result.sr_exclusion_reason.eq('')
    result['delta_contrast_lr_minus_sr'] = result.lr_r_contrast - result.sr_r_contrast
    result['delta_average_lr_minus_sr'] = result.lr_r_average - result.sr_r_average
    return result


def figure(summary, path, model='PrediXcan'):
    colors=['#4477AA','#EE7733','#228833','#CC3377']
    parts=['<svg xmlns="http://www.w3.org/2000/svg" width="1150" height="690">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<style>text{font:14px Arial;fill:#253449}</style>',
           f'<text x="25" y="28">{html.escape(model)}: SR / LR on matched rows and genes</text>',
           '<text x="25" y="52">Points: median per-gene correlation; bars: gene distribution IQR (not confidence intervals)</text>']
    x0,scale=700,300
    for i, row in summary.iterrows():
        y0=125+100*i
        parts.append(f'<text x="25" y="{y0+25}">{html.escape(row.stratum)}; n={row.n_genes_paired}</text>')
        parts.append(f'<path d="M {x0} {y0-10} V {y0+66}" stroke="#ddd"/>')
        for j,e in enumerate(ENDPOINTS):
            y=y0+j*17
            mid,lo,hi=(row[e+s] for s in ['_median','_q25','_q75'])
            if not np.isfinite(mid):continue
            parts += [f'<path d="M {x0+lo*scale:.2f} {y} H {x0+hi*scale:.2f}" stroke="{colors[j]}" stroke-width="3"/>',
                      f'<circle cx="{x0+mid*scale:.2f}" cy="{y}" r="4" fill="{colors[j]}"/>']
    for v in [-1,-.5,0,.5,1]:
        parts.append(f'<text x="{x0+v*scale}" y="655">{v}</text>')
    for j,e in enumerate(ENDPOINTS):
        parts.append(f'<text x="{25+j*270}" y="83" style="fill:{colors[j]}">{e.replace("_"," ")}</text>')
    parts.append('</svg>');path.write_text('\n'.join(parts))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--bundle', type=Path, required=True)
    p.add_argument('--sr-bundle', type=Path, required=True)
    p.add_argument('--sr-totals', type=Path, required=True)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--predictions',type=Path,help='Standardized model predictions, overriding bundled PrediXcan')
    a=p.parse_args();out=new_output(a.out)
    for line in (a.sr_bundle/'sha256sums.txt').read_text().splitlines():
        checksum,name=line.split(maxsplit=1)
        require(digest(a.sr_bundle/name.strip().lstrip('*'))==checksum, f'SR checksum mismatch: {name}')
    rows,_,_=load_bundle(a.bundle,a.predictions)
    pairs=pd.read_csv(a.sr_bundle/'sr_lr_allelic_pairs.tsv',sep='\t').rename(columns={'lr_sample_id':'sample_id'})
    require(not pairs.duplicated(KEY).any(),'Duplicate SR pair keys')
    pairmeta=pairs[['sample_id','sr_sample_id','donor_id','tissue','match_level']].drop_duplicates()
    require(not pairmeta.duplicated('sample_id').any(),'Inconsistent sample mapping')
    m=rows.merge(pairs,on=KEY,how='left',validate='many_to_one',suffixes=('','_pair'))
    for c in ['donor_id','tissue']:
        require((m[c]==m[c+'_pair']).all(),f'SR/LR {c} mismatch')
    for left,right in [('n_H1','lr_n_H1'),('n_H2','lr_n_H2'),('n_total','lr_n_total')]:
        require(np.allclose(m[left],m[right],equal_nan=True),f'LR bundles disagree: {left}')
    ok=m.sr_qc.eq('ok') & m.sr_phase_status.isin(['same','flipped'])
    m['pair_status']=np.where(~ok,'sr_'+m.sr_qc.fillna('missing'),
                             np.where(m.sr_n_informative<20,'sr_depth_below_20','paired'))
    m[KEY+['model','sr_sample_id','pair_status']].to_csv(out/'pair_audit.tsv',sep='\t',index=False)
    m=m[m.pair_status.eq('paired')].copy()
    require(np.allclose(m.sr_n_H1+m.sr_n_H2,m.sr_n_informative),'SR count sum mismatch')
    require((m[['sr_n_H1','sr_n_H2']]>=0).all().all(),'Negative SR counts')
    totals=pd.read_csv(a.sr_totals,sep='\t')
    require(not totals.duplicated(['sr_sample_id','gene_id']).any(),'Duplicate SR totals')
    require(np.isfinite(totals[['n_reads_all','library_size']]).all().all(),'Invalid SR totals')
    require((totals.n_reads_all>=0).all() and (totals.library_size>0).all(),'Invalid SR count range')
    libs=totals.groupby('sr_sample_id').agg(n=('library_size','nunique'),size=('library_size','first'),total=('n_reads_all','sum'))
    require((libs.n==1).all() and np.allclose(libs['size'],libs.total),'SR library size is not full gene sum')
    totals['sr_average']=np.log2(1+1e6*totals.n_reads_all/totals.library_size)
    m=m.merge(totals[['sr_sample_id','gene_id','sr_average']],on=['sr_sample_id','gene_id'],how='left',validate='many_to_one')
    missing=m[m.sr_average.isna()]
    missing[KEY+['sr_sample_id','model']].to_csv(out/'missing_sr_totals.tsv',sep='\t',index=False)
    m=m[m.sr_average.notna()].copy()
    m['sr_log2_contrast']=np.log2((m.sr_n_H1+.5)/(m.sr_n_H2+.5))
    # Ignore bundle lr_phasable_frac (older pre-orientation definition).
    # load_bundle computed the user's (H1+H2)/total fraction from the actual LR labels.
    records,summary,sensitivity=[],[],[]
    for model,group in m.groupby('model'):
        for stratum in ['all']+BINS:
            subset=group if stratum=='all' else group[group.fraction_bin==stratum]
            result=compare(subset)
            if result.empty:continue
            result['model']=model; result['stratum']=stratum;records.append(result)
            valid=result[result.paired_all_four]
            rec=dict(model=model,stratum=stratum,n_rows=len(subset),n_genes_paired=len(valid))
            for e in ENDPOINTS:
                rec[e+'_median']=valid[e].median()
                rec[e+'_q25']=valid[e].quantile(.25);rec[e+'_q75']=valid[e].quantile(.75)
            for e in ['lr_delta_r','sr_delta_r','delta_contrast_lr_minus_sr','delta_average_lr_minus_sr']:
                rec[e+'_mean']=valid[e].mean()
            summary.append(rec)
            for threshold in [2,5,10]:
                sub=valid[valid.n_within_group_dimensions>=threshold]
                sensitivity.append(dict(model=model,stratum=stratum,min_dimensions=threshold,
                                        n_genes=len(sub),**{e+'_median':sub[e].median() for e in ENDPOINTS}))
        anchored=compare(group[group.sr_phase_n_anchors>=2])
        if not anchored.empty:
            anchored['model']=model;anchored.to_csv(out/f'{model}_anchors_ge2_metrics.tsv',sep='\t',index=False)
    met=pd.concat(records,ignore_index=True);s=pd.DataFrame(summary)
    met.to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    s.to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.DataFrame(sensitivity).to_csv(out/'information_sensitivity.tsv',sep='\t',index=False)
    m.to_csv(out/'matched_rows.tsv.gz',sep='\t',index=False)
    for model,part in s.groupby('model'):
        figure(part.reset_index(drop=True),out/f'{model}_sr_lr_correlations.svg',model)
    report=['# Matched SR/LR model analysis','',
            'All four correlations use identical rows and the intersection of genes with all four defined correlations. '
            'Mean-center within gene×tissue after fraction selection; no SD scaling. At least two within-group '
            'dimensions, LR and SR allelic depth >=20. Fractions refer to LR final (H1+H2)/total.', '',
            '| Model | Fraction | Genes | LR average | LR contrast | SR average | SR contrast |',
            '|---|---|---:|---:|---:|---:|---:|']
    for r in s.itertuples():
        report.append(f'| {r.model} | {r.stratum} | {r.n_genes_paired} | {r.lr_r_average_median:.3f} | {r.lr_r_contrast_median:.3f} | {r.sr_r_average_median:.3f} | {r.sr_r_contrast_median:.3f} |')
    report+=['','Values are medians across matched genes. Different strata contain different genes. '
             'SR and LR are same specimen but different aliquots. SR v26 and LR v32 are matched by gene ID, '
             'not reconciled exon definitions. SR orientation uses population-phased v8/v9 anchors, '
             'not the missing phASER read-backed VCF; signed comparisons remain provisional. '
             'This SR phasing limitation does not affect total-expression normalization. '
             'Public RNASeQC gene reads (standard alignments) and WASP-corrected allelic counts are distinct readouts. '
             'Correlation differences alone do not establish measurement accuracy. No inferential p-values are claimed.']
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.bundle/'manifest.json',a.predictions or a.bundle/'predixcan_predictions.tsv',
                    a.sr_bundle/'sr_lr_allelic_pairs.tsv',a.sr_totals],
               dict(normalization='log2(1+CPM)',contrast='log2((H1+.5)/(H2+.5))',
                    bins=BINS,min_sr_depth=20,min_dimensions=2,phase='provisional population anchors'),
               dict(matched_rows=len(m),missing_sr_totals=len(missing)))
    print(s[['stratum','n_genes_paired']+[e+'_median' for e in ENDPOINTS]].to_string(index=False))


if __name__=='__main__':main()
