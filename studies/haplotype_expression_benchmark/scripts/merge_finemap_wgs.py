#!/usr/bin/env python3
"""Merge returned WGS audit with the fixed local fine-mapping preflight."""
import argparse
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--preflight',required=True);p.add_argument('--wgs-dir',required=True);p.add_argument('--out',required=True)
a=p.parse_args();b=Path(a.wgs_dir);out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
x=pd.read_csv(a.preflight,sep='\t')
g=pd.read_csv(b/'genotypes.tsv',sep='\t')
keys=['donor_id','chrom','pos1','ref','alt','variant_id']
x=x.drop(columns=['genotype_status']).merge(g,on=keys,how='left',validate='many_to_one')
assert x.status.notna().all()
o=pd.read_csv(b/'orientation_audit.tsv',sep='\t').rename(columns={'lr_sample_id':'sample_id'})
k=keys+['gene_id','tissue','sample_id']
x=x.merge(o[k+['direct_frame','sr_frame','sr_phase_status','direct_n_H1','direct_n_H2']],on=k,how='left',validate='one_to_one')
assert x.direct_frame.notna().all()
assert (x.LR_H1==x.direct_n_H1).all() and (x.LR_H2==x.direct_n_H2).all()
w=pd.read_csv(b/'candidate_model_windows.tsv',sep='\t')
k=['gene_id','tissue','variant_id']
c=[v for v in w.columns if any(v.startswith(m+'_') for m in ['alphagenome','borzoi','enformer'])]
x=x.merge(w[k+c],on=k,how='left',validate='many_to_one')
x['phase_eligible']=x.status.eq('phased_heterozygous') & x.direct_frame.eq('v9_GT_order_chromosome_scope') & x.sr_phase_status.isin(['same','flipped'])
x.to_csv(out/'merged_all_candidates.tsv.gz',sep='\t',index=False)
y=x[x.phase_eligible].copy();y.to_csv(out/'confirmed_heterozygotes.tsv.gz',sep='\t',index=False)
rows=[]
for name,z in [('all_high_pip',y),('single_signal',y[y.single_signal_primary])]:
 u=z.drop_duplicates(['sample_id','gene_id'])
 rows.append(dict(subset=name,genes=u.gene_id.nunique(),gene_tissues=len(u[['gene_id','tissue']].drop_duplicates()),sample_genes=len(u),donors=u.donor_id.nunique(),LR_supported=int(u.LR_supported_imbalance.sum()),SR_supported=int(u.SR_supported_imbalance.sum()),dual_supported=int(u.dual_supported_same_direction.sum()),dual_genes=u.loc[u.dual_supported_same_direction,'gene_id'].nunique()))
s=pd.DataFrame(rows);s.to_csv(out/'summary.tsv',sep='\t',index=False);print(s.to_string(index=False))
print('Genotype query status:',g.status.value_counts().to_dict())
print('Candidate observation phase eligibility:',x.phase_eligible.value_counts().to_dict())
