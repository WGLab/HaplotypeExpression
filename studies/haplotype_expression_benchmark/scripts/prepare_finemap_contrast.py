#!/usr/bin/env python3
"""Prepare tissue-matched fine-mapping candidates; NOT a heterozygote analysis.
Run with pandas, pyarrow, scipy. WGS genotypes are a mandatory downstream gate.
"""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path
import numpy as np
import pandas as pd


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--susie-dir', required=True)
    p.add_argument('--rows', required=True)
    p.add_argument('--tissue-map', required=True)
    p.add_argument('--gtf', required=True)
    p.add_argument('--out', required=True)
    a = p.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    obs = pd.read_csv(a.rows, sep='\t')
    assert not obs.duplicated(['sample_id', 'gene_id']).any()
    tm = pd.read_csv(a.tissue_map, sep='\t').set_index('tissue').predictdb_tissue
    tss = {}
    with gzip.open(a.gtf, 'rt') as f:
        for line in f:
            if line.startswith('#'): continue
            r = line.rstrip().split('\t')
            if r[2] != 'gene': continue
            gene = re.search(r'gene_id "([^"]+)"', r[8]).group(1).split('.')[0]
            tss[gene] = (r[0], int(r[3]) if r[6] == '+' else int(r[4]), r[6])
    sources, candidates = [], []
    for tissue in sorted(obs.tissue.unique()):
        path = Path(a.susie_dir) / (tm[tissue] + '.v10.eQTLs.SuSiE_summary.parquet')
        d = pd.read_parquet(path)
        sources.append({'path': str(path), 'sha256': hashlib.sha256(path.read_bytes()).hexdigest()})
        d['gene_id'] = d.phenotype_id.str.strip().str.split('.').str[0]
        d['n_credible_sets'] = d.groupby('gene_id').cs_id.transform('nunique')
        d = d[(d.pip >= .9) & d.gene_id.isin(obs.loc[obs.tissue == tissue, 'gene_id'])].copy()
        v = d.variant_id.str.strip().str.split('_', expand=True)
        assert v[4].eq('b38').all()
        d['chrom'], d['pos1'], d['ref'], d['alt'] = v[0], v[1].astype(int), v[2], v[3]
        d = d[d.ref.str.len().eq(1) & d.alt.str.len().eq(1)].copy()
        assert not d.duplicated(['gene_id', 'variant_id']).any()
        d['tissue'] = tissue
        d['n_high_pip_snvs'] = d.groupby('gene_id').variant_id.transform('nunique')
        d['single_signal_primary'] = d.n_credible_sets.eq(1) & d.n_high_pip_snvs.eq(1)
        d['tss1'] = d.gene_id.map(lambda g: tss.get(g, (None, None, None))[1])
        d['tss_chrom_match'] = [tss.get(g, (None,))[0] == c for g,c in zip(d.gene_id,d.chrom)]
        d['distance_bp'] = (d.pos1-d.tss1).abs().where(d.tss_chrom_match)
        d['distance_bin'] = pd.cut(d.distance_bp, [-1,20000,100000,np.inf], labels=['<=20kb','20-100kb','>100kb'])
        candidates.append(d)
    c = pd.concat(candidates, ignore_index=True)
    c.to_csv(out/'candidate_snvs.tsv', sep='\t', index=False)
    rows = obs.merge(c, on=['gene_id','tissue'], how='inner', validate='many_to_many')
    for platform in ['LR','SR']:
        n = rows[platform+'_H1'] + rows[platform+'_H2']; q = rows[platform+'_H1']/n
        z = 1.959963984540054
        mid=(q+z*z/(2*n))/(1+z*z/n)
        half=z*np.sqrt(q*(1-q)/n+z*z/(4*n*n))/(1+z*z/n)
        rows[platform+'_p'] = q
        rows[platform+'_ci_low'],rows[platform+'_ci_high']=mid-half,mid+half
        rows[platform+'_supported_imbalance']=(n>=20)&((q-.5).abs()>=.1)&((mid-half>.5)|(mid+half<.5))
    rows['dual_supported_same_direction'] = rows.LR_supported_imbalance & rows.SR_supported_imbalance & ((rows.LR_p-.5)*(rows.SR_p-.5)>0)
    rows['genotype_status'] = 'PENDING_WGS_NOT_CONFIRMED_HET'
    for m in ['alphagenome','borzoi','enformer']:
        rows[m+'_implied_p'] = 1/(1+2.**(-rows[m]))
    rows.to_csv(out/'candidate_measurements_PENDING_WGS.tsv.gz',sep='\t',index=False)
    keys=['donor_id','chrom','pos1','ref','alt','variant_id']
    rows[keys].drop_duplicates().sort_values(keys).to_csv(out/'wgs_query.tsv',sep='\t',index=False)
    summaries=[]
    for label,x in [('all_high_pip',rows),('single_signal',rows[rows.single_signal_primary])]:
        u=x.drop_duplicates(['sample_id','gene_id'])
        summaries.append(dict(subset=label,n_genes=u.gene_id.nunique(),n_gene_tissues=len(u[['gene_id','tissue']].drop_duplicates()),n_sample_genes=len(u),n_donors=u.donor_id.nunique(),LR_supported=int(u.LR_supported_imbalance.sum()),SR_supported=int(u.SR_supported_imbalance.sum()),dual_supported=int(u.dual_supported_same_direction.sum())))
    pd.DataFrame(summaries).to_csv(out/'preflight_summary.tsv',sep='\t',index=False)
    (out/'run.json').write_text(json.dumps({'args':vars(a),'sources':sources,'input_sha256':{k:hashlib.sha256(Path(getattr(a,k)).read_bytes()).hexdigest() for k in ['rows','tissue_map','gtf']},'pip_min':.9,'imbalance_min':.1,'wilson_ci':.95,'depth_min':20,'status':'WGS heterozygosity and orientation REQUIRED; no model performance inference yet','selection':'Existing four-model common rows; coverage restricted by PrediXcan and legacy depth QC. Expand to DNA-model common rows for definitive analysis.'},indent=2)+'\n')
    print(pd.DataFrame(summaries).to_string(index=False))

if __name__ == '__main__': main()
