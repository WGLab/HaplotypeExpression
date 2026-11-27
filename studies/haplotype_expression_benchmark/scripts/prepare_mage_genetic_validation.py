"""Freeze MAGE Fig2b validation candidates before genotype/accuracy inspection."""
import os
from pathlib import Path
import sys,json,hashlib
import numpy as np
import pandas as pd
sys.path.insert(0,str(Path(__file__).resolve().parent))
from prepare_haplotype_sequences import gene_models,window_bounds
S=Path(__file__).resolve().parents[1]; O=S/'runs/mage_genetic_validation_2026-10-16';P=S/'results_transfer/2026-10-16_mage_subset200'
keys=['sample_id','donor_id','gene_id']
l=pd.read_csv(P/'labels_frozen.tsv.gz',sep='\t'); assert not l.duplicated(keys).any()
funnel={'labels':len(l)}
for m in ['alphagenome','borzoi','enformer','predixcan']:
 p=pd.read_csv(P/f'pred_{m}.tsv.gz',sep='\t');p=p[p.status.isin(['ok','complete'])].copy()
 if m=='predixcan':p=p.rename(columns={'S_H1':'prediction_H1','S_H2':'prediction_H2'})
 ok=np.isfinite(p.prediction_H1)&np.isfinite(p.prediction_H2)
 if m!='predixcan':ok &= (p.prediction_H1>=0)&(p.prediction_H2>=0)&(p.prediction_H1+p.prediction_H2>0)
 p=p[ok]; cols=keys+['prediction_H1','prediction_H2']+(['window_size'] if m=='alphagenome' else [])
 l=l.merge(p[cols].rename(columns={c:m+'_'+c for c in cols if c not in keys}),on=keys,validate='one_to_one');funnel[m]=len(l)
l.to_csv(O/'common_predictions.tsv.gz',sep='\t',index=False)
c=pd.read_csv(O/'sources/eQTL_finemapping.significantAssociations.MAGE.v1.0.txt.gz',sep='\t')
a=pd.read_csv(O/'sources/eQTL_finemapping.leadVariant_aFCn.MAGE.v1.0.txt.gz',sep='\t')
k=['ensemblID','variant_kgpID','variantCredibleSet']
c=c[c.variantPIP>=.9].merge(a[k+['log2_aFC']],on=k,how='left',validate='one_to_one')
c['gene_id']=c.ensemblID.str.split('.').str[0]
c=c[c.gene_id.isin(l.gene_id)&c.variantRef.str.len().eq(1)&c.variantAlt.str.len().eq(1)&c.variantChrom.isin(['chr'+str(i) for i in range(1,23)])].copy()
c=c.rename(columns={'variantChrom':'chrom','variantPosition':'pos1','variantRef':'ref','variantAlt':'alt','variantPIP':'pip','variantCredibleSet':'cs_id','log2_aFC':'afc','variant_kgpID':'variant_id'})
assert not c.duplicated(['gene_id','variant_id']).any()
gtf=Path(os.environ.get('HAPBENCH_GTF', 'genes.gtf'))
assert hashlib.sha256(gtf.read_bytes()).hexdigest()=='2dc6e7406e883a146c7cc933a2b08c8d0546e7b57e0487a93cbbc1c455868528'
genes=gene_models(gtf,set(c.gene_id),True)
c['tss0']=c.gene_id.map(lambda g:genes[g].tss); c['distance']=abs(c.pos1-1-c.tss0)
for m,size in [('enformer',196608),('borzoi',524288)]:
 c[m+'_in_window']=[window_bounds(genes[g].gene_start,genes[g].gene_end-1,genes[g].strand,size)[0]<=p-1<window_bounds(genes[g].gene_start,genes[g].gene_end-1,genes[g].strand,size)[1] for g,p in zip(c.gene_id,c.pos1)]
c.to_csv(O/'candidate_variants.tsv',sep='\t',index=False)
z=l[keys+['alphagenome_window_size']].merge(c,on='gene_id',validate='many_to_many')
z['alphagenome_in_window']=[window_bounds(genes[g].gene_start,genes[g].gene_end-1,genes[g].strand,int(size))[0]<=p-1<window_bounds(genes[g].gene_start,genes[g].gene_end-1,genes[g].strand,int(size))[1] for g,p,size in zip(z.gene_id,z.pos1,z.alphagenome_window_size)]
z.to_csv(O/'candidate_observations.tsv.gz',sep='\t',index=False)
q=z[['donor_id','chrom','pos1','ref','alt','variant_id']].drop_duplicates(); q.to_csv(O/'wgs_query.tsv',sep='\t',index=False)
funnel.update(candidate_variants=len(c),candidate_genes=c.gene_id.nunique(),genotype_queries=len(q),unique_sites=len(q[['chrom','pos1','ref','alt']].drop_duplicates()))
(O/'preflight.json').write_text(json.dumps(funnel,indent=2));print(funnel)
