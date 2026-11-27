"""Inspect large LR imbalance, phase support, blocks and annotated gene overlap."""
import argparse,gzip,re
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd
from .tables import new_output,provenance


def annotation(path):
    genes=[]
    with gzip.open(path,'rt') as f:
        for line in f:
            if line.startswith('#'):continue
            c=line.rstrip().split('\t')
            if c[2]!='gene':continue
            a=dict(re.findall(r'(\w+) "([^"]*)"',c[8]))
            genes.append(dict(gene_id=a['gene_id'].split('.')[0],gene_name=a.get('gene_name',''),chrom=c[0],start=int(c[3]),end=int(c[4]),strand=c[6],gene_type=a.get('gene_type','')))
    overlaps=defaultdict(list)
    for chrom in sorted(set(g['chrom'] for g in genes)):
        active=[]
        for g in sorted((g for g in genes if g['chrom']==chrom),key=lambda g:g['start']):
            active=[h for h in active if h['end']>=g['start']]
            for h in active:
                overlaps[g['gene_id']].append(h['gene_name']);overlaps[h['gene_id']].append(g['gene_name'])
            active.append(g)
    for g in genes:g['overlap_gene_spans']=';'.join(overlaps[g['gene_id']]);g['has_span_overlap']=bool(overlaps[g['gene_id']])
    return pd.DataFrame(genes)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['pairs','phase','labels','blocks','gtf','out']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    x=pd.read_csv(a.pairs,sep='\t',low_memory=False)
    phase=pd.read_csv(a.phase,sep='\t')
    x=x.merge(phase,on=['sample_id','gene_id'],validate='one_to_one')
    labels=pd.read_csv(a.labels,sep='\t',usecols=['sample_id','gene_id','kept_share','n_blocks','n_blocks_ok'])
    x=x.merge(labels,on=['sample_id','gene_id'],validate='one_to_one')
    x=x.merge(annotation(a.gtf),on='gene_id',how='left',validate='many_to_one')
    x['lr_abs']=x.lr_pc05.abs();x['sr_abs']=x.sr_pc05.abs()
    x['excess_abs']=x.lr_abs-x.sr_abs
    x['lr_fraction']=(x.n_H1+x.n_H2)/x.lr_n_total
    x['large_lr']=x.lr_abs>=1
    x['large_lr_sr_balanced']=x.large_lr & x.sr_abs.le(.25)
    x['strong_phase']=(x.lr_kept_min_phi>=.95)&(x.lr_kept_min_anchors>=2)
    x.to_csv(out/'annotated_pairs.tsv.gz',sep='\t',index=False)
    records=[]
    masks={'all':pd.Series(True,index=x.index),'LR_abs_ge1':x.large_lr,'LR_abs_ge1_SR_abs_le025':x.large_lr_sr_balanced,
           'depth_ge100_both':(x.lr_depth>=100)&(x.sr_depth>=100),'depth_ge100_both_strong_phase':(x.lr_depth>=100)&(x.sr_depth>=100)&x.strong_phase}
    for lo,hi in [(20,50),(50,100),(100,200),(200,500),(500,np.inf)]:masks[f'LR_depth_{lo}_{hi}']=(x.lr_depth>=lo-1e-8)&(x.lr_depth<hi)
    for name,mask in masks.items():
        g=x[mask]
        records.append(dict(cohort=name,n_rows=len(g),n_genes=g.gene_id.nunique(),lr_abs_median=g.lr_abs.median(),sr_abs_median=g.sr_abs.median(),lr_depth_median=g.lr_depth.median(),sr_depth_median=g.sr_depth.median(),lr_fraction_median=g.lr_fraction.median(),fraction_span_overlap=g.has_span_overlap.mean(),fraction_one_anchor=(g.lr_kept_min_anchors==1).mean(),fraction_phi_lt095=(g.lr_kept_min_phi<.95).mean(),fraction_multiple_blocks=(g.n_blocks_ok>1).mean(),fraction_large_lr=g.large_lr.mean(),fraction_large_lr_sr_balanced=g.large_lr_sr_balanced.mean()))
    s=pd.DataFrame(records);s.to_csv(out/'summary.tsv',sep='\t',index=False)
    gene=x.groupby(['gene_id','gene_name'],dropna=False).agg(n_rows=('sample_id','size'),n_donors=('donor_id','nunique'),lr_abs_median=('lr_abs','median'),sr_abs_median=('sr_abs','median'),n_large_discordant=('large_lr_sr_balanced','sum'),lr_depth_median=('lr_depth','median'),sr_depth_median=('sr_depth','median'),phi_median=('lr_kept_min_phi','median'),anchors_median=('lr_kept_min_anchors','median'),overlap=('overlap_gene_spans','first')).reset_index()
    gene=gene.sort_values(['n_large_discordant','lr_abs_median'],ascending=False)
    gene.to_csv(out/'gene_summary.tsv',sep='\t',index=False)
    columns=['sample_id','gene_id','gene_name','tissue','n_H1','n_H2','sr_n_H1','sr_n_H2','lr_pc05','sr_pc05','lr_fraction','lr_kept_min_phi','lr_kept_min_anchors','n_blocks_ok','kept_share','overlap_gene_spans']
    top=x[x.large_lr_sr_balanced].sort_values('lr_abs',ascending=False)
    top[columns].to_csv(out/'discordant_cases.tsv',sep='\t',index=False)
    robust=x[x.large_lr_sr_balanced & (x.lr_depth>=100)&(x.sr_depth>=100)&x.strong_phase].sort_values('lr_abs',ascending=False)
    robust[columns].to_csv(out/'high_support_discordant_cases.tsv',sep='\t',index=False)
    blocks=pd.read_csv(a.blocks,sep='\t',low_memory=False)
    blocks['block_gene_id']=blocks.gene_id
    blocks['gene_id']=blocks.gene_id.str.rsplit('::',n=1).str[0]
    selected=pd.concat([top.head(30),robust.head(30)])[['sample_id','gene_id']].drop_duplicates()
    blocks.merge(selected,on=['sample_id','gene_id'],validate='many_to_one').to_csv(out/'case_blocks.tsv',sep='\t',index=False)
    report=['# Large LR imbalance audit','',
      'Large LR: abs(log2((H1+.5)/(H2+.5))) >=1; SR balanced: absolute contrast <=0.25. '
      'These are descriptive thresholds, not significance tests. GENCODE v32 gene-span overlap '
      'includes intronic/nested and opposite-strand overlap; it does not establish read misassignment. '
      'High support requires both depths >=100, every contributing LR block phi>=.95 and anchors>=2.','',
      f'Paired rows: {len(x)}; large LR rows: {int(x.large_lr.sum())}; large LR with balanced SR: {int(x.large_lr_sr_balanced.sum())}; high-support discordant rows: {len(robust)}.','',
      'Full summaries and counts are in summary.tsv, gene_summary.tsv, discordant_cases.tsv, high_support_discordant_cases.tsv and case_blocks.tsv.']
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.pairs,a.phase,a.labels,a.blocks,a.gtf],dict(large_lr=1,sr_balanced=.25,overlap='GENCODE_v32_gene_spans'),dict(rows=len(x),high_support_discordant=len(robust)))
    print(s.to_string(index=False));print('\nRECURRENT GENES\n'+gene.head(12).to_string(index=False));print('\nHIGH SUPPORT CASES\n'+robust[columns].head(12).to_string(index=False));print('\nEXTREME CASES\n'+top[columns].head(8).to_string(index=False))


if __name__=='__main__':main()
