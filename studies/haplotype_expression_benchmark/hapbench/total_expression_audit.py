"""Model-independent paired SR/LR total expression audit without ASE selection."""
import argparse,gzip,re
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from scipy.stats import pearsonr,spearmanr
from .tables import new_output,provenance
from .gene_evaluate import require


def annotations(path):
    names={};exons=defaultdict(list);metadata={}
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            c=line.rstrip().split('\t')
            if c[2] not in ['gene','exon']:continue
            a=dict(re.findall(r'(\w+) "([^"]*)"',c[8]));g=a['gene_id'].split('.')[0]
            names[g]=a.get('gene_name',g)
            if c[2]=='exon':exons[g].append((int(c[3]),int(c[4])))
            else:metadata[g]=a.get('gene_type','')
    rows=[]
    for g,intervals in exons.items():
        length=0;last=-1
        for start,end in sorted(intervals):
            if end>last:length+=end-max(start,last+1)+1;last=end
        rows.append(dict(gene_id=g,gene_name=names[g],gene_type=metadata.get(g,''),exon_union_bp=length))
    return pd.DataFrame(rows)


def gene_correlations(x):
    x=x.copy()
    sizes=x.groupby(['gene_id','tissue']).donor_id.transform('nunique')
    x=x[sizes>=2]
    for c in ['lr_average','sr_average']:
        x[c+'_c']=x[c]-x.groupby(['gene_id','tissue'])[c].transform('mean')
    x['xx']=x.lr_average_c**2;x['yy']=x.sr_average_c**2;x['xy']=x.lr_average_c*x.sr_average_c
    g=x.groupby('gene_id').agg(n_rows=('sample_id','size'),n_tissues=('tissue','nunique'),n_donors=('donor_id','nunique'),xx=('xx','sum'),yy=('yy','sum'),xy=('xy','sum'))
    g['dimensions']=g.n_rows-g.n_tissues
    g['r']=g.xy/np.sqrt(g.xx*g.yy)
    g.loc[(g.xx<=1e-24)|(g.yy<=1e-24),'r']=np.nan
    return g.reset_index()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['lr-totals','sr-totals','matches','gtf','out']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    lr=pd.read_csv(a.lr_totals,sep='\t').rename(columns={'n_reads_all':'lr_total','library_size':'lr_library'})
    sr=pd.read_csv(a.sr_totals,sep='\t',usecols=['sr_sample_id','gene_id','n_reads_all','library_size']).rename(columns={'n_reads_all':'sr_total','library_size':'sr_library'})
    mapping=pd.read_csv(a.matches,sep='\t').rename(columns={'lr_sample_id':'sample_id'})
    mapping=mapping[mapping.match_level.eq('same_specimen')]
    require(not mapping.sample_id.duplicated().any(),'Duplicate sample mapping')
    require(not lr.duplicated(['sample_id','gene_id']).any(),'Duplicate LR count keys')
    require(not sr.duplicated(['sr_sample_id','gene_id']).any(),'Duplicate SR count keys')
    l=lr.merge(mapping,on='sample_id',validate='many_to_one')
    x=l.merge(sr,on=['sr_sample_id','gene_id'],how='left',validate='many_to_one',indicator=True)
    x[x._merge.ne('both')][['sample_id','gene_id','lr_total']].to_csv(out/'unmatched_lr_genes.tsv.gz',sep='\t',index=False)
    x=x[x._merge.eq('both')].drop(columns='_merge')
    for platform in ['lr','sr']:
        x[platform+'_cpm']=1e6*x[platform+'_total']/x[platform+'_library']
        x[platform+'_average']=np.log2(1+x[platform+'_cpm']/2)
    x=x.merge(annotations(a.gtf),on='gene_id',how='left',validate='many_to_one')
    x['log2_cpm_LR_over_SR']=np.log2((x.lr_cpm+.1)/(x.sr_cpm+.1))
    # Diagnostic across-gene comparison only; do not substitute for agreed endpoints.
    x['sr_length_adjusted']=np.log2(1+x.sr_cpm/(x.exon_union_bp/1000)/2)
    masks={'all_shared':pd.Series(True,index=x.index),'both_total_ge20':(x.lr_total>=20)&(x.sr_total>=20),'both_total_ge100':(x.lr_total>=100)&(x.sr_total>=100),'both_total_ge500':(x.lr_total>=500)&(x.sr_total>=500)}
    sample_records=[];gene_records=[];summary=[];tissue_records=[]
    for selection,mask in masks.items():
        z=x[mask]
        for sample,g in z.groupby('sample_id'):
            if len(g)<2:continue
            valid=g.sr_length_adjusted.notna()
            sample_records.append(dict(selection=selection,sample_id=sample,tissue=g.tissue.iloc[0],n_genes=len(g),lr_library=g.lr_library.iloc[0],sr_library=g.sr_library.iloc[0],pearson=pearsonr(g.lr_average,g.sr_average).statistic,spearman=spearmanr(g.lr_average,g.sr_average).statistic,length_adjusted_pearson=pearsonr(g.loc[valid,'lr_average'],g.loc[valid,'sr_length_adjusted']).statistic if valid.sum()>=2 else np.nan))
        metrics=gene_correlations(z);metrics['selection']=selection;gene_records.append(metrics)
        for dimensions in [2,5,10]:
            g=metrics[metrics.dimensions.ge(dimensions)&metrics.r.notna()]
            summary.append(dict(selection=selection,min_dimensions=dimensions,n_genes=len(g),median_r=g.r.median(),q25=g.r.quantile(.25),q75=g.r.quantile(.75),fraction_negative=(g.r<0).mean()))
        if selection=='both_total_ge20':
            for (gene,tissue),g in z.groupby(['gene_id','tissue']):
                if g.donor_id.nunique()<5 or g.lr_average.std()==0 or g.sr_average.std()==0:continue
                tissue_records.append(dict(gene_id=gene,tissue=tissue,n_donors=g.donor_id.nunique(),r=pearsonr(g.lr_average,g.sr_average).statistic))
    samples=pd.DataFrame(sample_records);samples.to_csv(out/'sample_correlations.tsv',sep='\t',index=False)
    genes=pd.concat(gene_records,ignore_index=True).merge(x[['gene_id','gene_name','gene_type']].drop_duplicates(),on='gene_id',validate='many_to_one');genes.to_csv(out/'gene_correlations.tsv',sep='\t',index=False)
    pd.DataFrame(tissue_records).to_csv(out/'gene_tissue_correlations.tsv',sep='\t',index=False)
    pd.DataFrame(summary).to_csv(out/'summary.tsv',sep='\t',index=False)
    high=x[(x.lr_total>=100)&(x.sr_total>=100)].copy()
    bias=high.groupby(['gene_id','gene_name'],dropna=False).agg(n_rows=('sample_id','size'),median_log2_LR_SR=('log2_cpm_LR_over_SR','median'),median_lr_cpm=('lr_cpm','median'),median_sr_cpm=('sr_cpm','median')).reset_index()
    bias=bias[bias.n_rows>=10].sort_values('median_log2_LR_SR');bias.to_csv(out/'recurrent_gene_bias.tsv',sep='\t',index=False)
    high['absolute_difference']=high.log2_cpm_LR_over_SR.abs();high.nlargest(1000,'absolute_difference').to_csv(out/'largest_count_discrepancies.tsv',sep='\t',index=False)
    x.to_csv(out/'paired_totals.tsv.gz',sep='\t',index=False)
    report=['# Model-independent SR/LR total-expression audit','',
      'No model availability, phasing or allelic-depth filter. Join only returned LR gene-count rows to SR by gene ID; missing LR rows are not invented as zero. Same specimen, different aliquots. '
      'Average = log2(1+CPM/2), using each assay full library denominator. Across-gene diagnostics are affected by SR gene-length weighting; a GENCODE v32 exon-union length adjustment is reported separately and does not replace the primary normalization. '
      'Within-gene correlations center each gene-tissue across donors, without SD scaling. Depth filters use TOTAL counts in each assay.','',
      f'Matched samples: {x.sample_id.nunique()}; donors: {x.donor_id.nunique()}; shared rows: {len(x)}.','',
      '| Selection | Minimum dimensions | Genes | Median within-gene SR/LR r |','|---|---:|---:|---:|']
    for r in summary:report.append(f'| {r["selection"]} | {r["min_dimensions"]} | {r["n_genes"]} | {r["median_r"]:.4f} |')
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.lr_totals,a.sr_totals,a.matches,a.gtf],dict(no_ase_filter=True,normalization='log2(1+CPM/2)'),dict(rows=len(x),samples=x.sample_id.nunique()))
    print(pd.DataFrame(summary).to_string(index=False))
    print('\nSAMPLE SUMMARY\n',samples.groupby('selection')[['pearson','spearman','length_adjusted_pearson']].median().to_string())
    print('\nLOWEST SAMPLES\n',samples[samples.selection.eq('both_total_ge20')].nsmallest(6,'pearson').to_string(index=False))
    print('\nHIGH LR BIAS\n',bias.tail(10).to_string(index=False))
    print('\nLOW LR BIAS\n',bias.head(10).to_string(index=False))


if __name__=='__main__':main()
