"""MAGE proximal/distal validation with the GTEx Fig2b genetics/RNA criteria."""
from pathlib import Path
import json,hashlib
import numpy as np
import pandas as pd
S=Path(__file__).resolve().parents[1];O=S/'runs/mage_genetic_validation_2026-10-16'
c=pd.read_csv(O/'candidate_observations.tsv.gz',sep='\t');gt=pd.read_csv(O/'genotypes.tsv.gz',sep='\t');pred=pd.read_csv(O/'common_predictions.tsv.gz',sep='\t')
qkeys=['donor_id','chrom','pos1','ref','alt','variant_id'];keys=['donor_id','sample_id','gene_id']
z=c.merge(gt,on=qkeys,validate='many_to_one');assert len(z)==len(c)
records=[]
for key,g in z.groupby(keys,sort=True):
 h=g[g.status.eq('phased_heterozygous')]; r=dict(zip(keys,key));r.update(genetic_direction=0,n_het=len(h))
 if (~g.status.isin(['phased_heterozygous','homozygous'])).any(): status='unresolved_genotype'
 elif h.empty:status='no_heterozygous_target'
 elif (~np.isfinite(h.afc)|h.afc.eq(0)).any():status='missing_afc'
 else:
  signs=np.sign(h.afc)*np.where(h.alt_haplotype.eq(1),1,-1)
  if signs.nunique()!=1:status='conflicting_directions'
  elif not h[['alphagenome_in_window','borzoi_in_window','enformer_in_window']].all().all():status='outside_common_window'
  else:status='eligible';r['genetic_direction']=int(signs.iloc[0])
 r['status']=status;r['target_variants']=';'.join(h.variant_id);r['min_distance']=h.distance.min();r['max_distance']=h.distance.max();records.append(r)
a=pd.DataFrame(records).merge(pred,on=keys,validate='one_to_one')
a['measured_p']=a.n_H1/(a.n_H1+a.n_H2);a['measured_magnitude']=abs(a.measured_p-.5)
a['rna_supported']=(a.n_H1+a.n_H2>=20)&(a.measured_magnitude>=.1)&((a.measured_p-.5)*a.genetic_direction>0)&a.phase_status.eq('wgs_aligned')
a.to_csv(O/'gene_sample_audit.tsv.gz',sep='\t',index=False)
x=a[a.status.eq('eligible')&a.rna_supported].copy()
x['distance_group']=np.where(x.max_distance<=20000,'Proximal',np.where(x.min_distance>20000,'Distal','Mixed'))
x.to_csv(O/'selected_observations.tsv.gz',sep='\t',index=False)
counts=x.groupby('distance_group').agg(n=('gene_id','size'),genes=('gene_id','nunique'),donors=('donor_id','nunique'));counts.to_csv(O/'counts.tsv',sep='\t')
models=['alphagenome','borzoi','enformer','predixcan']; rng=np.random.default_rng(20261016);donors=sorted(x.donor_id.unique());weights=rng.multinomial(len(donors),np.ones(len(donors))/len(donors),2000)
rows=[];amps=[];direction_boot={};magnitude_boot={}
for group,g in x.groupby('distance_group'):
 if group=='Mixed':continue
 for model in models:
  v=g[model+'_prediction_H1']-g[model+'_prediction_H2'];score=np.where(v==0,.5,(v*g.genetic_direction>0).astype(float))
  t=pd.DataFrame({'donor_id':g.donor_id,'score':score}).groupby('donor_id').score.agg(['sum','count']).reindex(donors,fill_value=0)
  num=weights@t['sum'].to_numpy();den=weights@t['count'].to_numpy();boot=num[den>0]/den[den>0]
  direction_boot[(group,model)]=num/np.where(den>0,den,np.nan)
  rows.append(dict(distance_group=group,model=model,n=len(g),genes=g.gene_id.nunique(),donors=g.donor_id.nunique(),accuracy=score.mean(),low=np.quantile(boot,.025),high=np.quantile(boot,.975),ties=int((v==0).sum())))
 for model in models[:3]+['Measured']:
  v=g.measured_magnitude.to_numpy() if model=='Measured' else abs(g[model+'_prediction_H1']/(g[model+'_prediction_H1']+g[model+'_prediction_H2'])-.5).to_numpy()
  # Globally shared donor weights, exact weighted median of retained observations.
  order=np.argsort(v);vv=v[order];di=pd.Index(donors).get_indexer(g.donor_id.to_numpy()[order]);boot=[]
  for w in weights:
   ww=w[di];total=ww.sum()
   if not total:continue
   cs=np.cumsum(ww);i=np.searchsorted(cs,(total-1)//2+1);j=np.searchsorted(cs,total//2+1);boot.append((vv[i]+vv[j])/2)
  magnitude_boot[(group,model)]=np.array(boot)
  amps.append(dict(distance_group=group,model=model,n=len(g),median_magnitude=np.median(v),low=np.quantile(boot,.025),high=np.quantile(boot,.975)))
r=pd.DataFrame(rows);m=pd.DataFrame(amps);r.to_csv(O/'direction_summary.tsv',sep='\t',index=False);m.to_csv(O/'magnitude_summary.tsv',sep='\t',index=False)
differences=[]
for metric,boots,table,col in [('accuracy',direction_boot,r,'accuracy'),('magnitude',magnitude_boot,m,'median_magnitude')]:
 for model in table.model.unique():
  if ('Proximal',model) not in boots or ('Distal',model) not in boots:continue
  delta=boots[('Proximal',model)]-boots[('Distal',model)]
  point=table.set_index(['distance_group','model'])[col]
  differences.append(dict(metric=metric,model=model,proximal_minus_distal=point['Proximal',model]-point['Distal',model],low=np.nanquantile(delta,.025),high=np.nanquantile(delta,.975)))
pd.DataFrame(differences).to_csv(O/'distance_differences.tsv',sep='\t',index=False)
meta=dict(genetics_status=a.status.value_counts().to_dict(),selected=len(x),genes=x.gene_id.nunique(),donors=x.donor_id.nunique(),source='MAGE own SuSiE and lead-variant aFCn, Zenodo10535719',selection='four-model common predictions; PIP>=0.9 SNVs; exact phased het; all het target signs consistent and in all input windows; raw ASE depth>=20, abs(p-.5)>=0.1, genetic/RNA sign agreement',distance='all het targets <=20kb proximal; all >20kb distal; mixed retained separately',bootstrap='2000 globally shared donor-cluster draws; conditional on genes; seed20261016',caveats=['MAGE fine-mapping and ASE derive from overlapping cohort: validation of GTEx result in a separate cohort, not independent genetic evidence within MAGE.','Public MAGE QTL release includes the documented sample-swap issue; benchmark excludes HG00237 and NA11919, but published QTL statistics were not recomputed.','PrediXcan uses GTEx LCL weights, not training on MAGE.'],source_sha256={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in list((O/'sources').glob('*.gz'))+[O/'candidate_observations.tsv.gz',O/'common_predictions.tsv.gz',O/'genotypes.tsv.gz']})
(O/'run.json').write_text(json.dumps(meta,indent=2));print(counts.to_string());print(r.round(4).to_string(index=False));print(m.round(5).to_string(index=False))
