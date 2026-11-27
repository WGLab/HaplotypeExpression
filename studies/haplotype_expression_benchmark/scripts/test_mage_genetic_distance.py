"""Proximal-minus-distal effects with shared donor-cluster bootstrap inference."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

S=Path(__file__).resolve().parents[1]
R=S/'runs/mage_genetic_validation_2026-10-16'
d=pd.read_csv(R/'selected_observations.tsv.gz',sep='\t').rename(columns={'distance_group':'distance_stratum'})
d=d[d.distance_stratum.isin(['Proximal','Distal'])].copy()
keys=['sample_id','gene_id','donor_id','tissue']
for model in ['alphagenome','borzoi','enformer','predixcan']:
 d[model]=d[model+'_prediction_H1']-d[model+'_prediction_H2']
parts=[]
for model in ['alphagenome','borzoi','enformer','SR']:
 z=d[keys+['distance_stratum']].copy();z['source']=model
 z['imbalance']=d.measured_magnitude if model=='SR' else abs(d[model+'_prediction_H1']/(d[model+'_prediction_H1']+d[model+'_prediction_H2'])-.5)
 parts.append(z)
m=pd.concat(parts,ignore_index=True)
assert len(d)==7961 and not d.duplicated(keys).any()
nboot=20000;seed=20261016
donors=sorted(d.donor_id.unique())
w=np.random.default_rng(seed).multinomial(len(donors),np.ones(len(donors))/len(donors),size=nboot)

def boot_mean(v,codes):
 counts=np.bincount(codes,minlength=len(donors))
 sums=np.bincount(codes,weights=v,minlength=len(donors))
 den=np.einsum('bi,i->b',w,counts)
 assert (den>0).all()
 boot=np.einsum('bi,i->b',w,sums)/den
 assert np.isclose(boot[0],np.average(v,weights=w[0,codes]))
 return boot

def boot_median(v,codes):
 order=np.argsort(v);v=v[order];codes=codes[order]
 out=[]
 for start in range(0,nboot,500):
  counts=w[start:start+500,codes]
  cum=counts.cumsum(axis=1);n=cum[:,-1]
  assert (n>0).all()
  low=(n-1)//2+1;high=n//2+1
  il=(cum<low[:,None]).sum(axis=1);ih=(cum<high[:,None]).sum(axis=1)
  out.append((v[il]+v[ih])/2)
 result=np.concatenate(out)
 # Independent direct repeated-sample check.
 for j in [0,123,19999]:
  assert np.isclose(result[j],np.median(np.repeat(v,w[j,codes])))
 return result

records=[];draws=[]
def compare(endpoint,source,z,value,kind):
 estimates=[];boots=[]
 for group in ['Proximal','Distal']:
  g=z[z.distance_stratum.eq(group)]
  v=g[value].to_numpy(float)
  codes=pd.Categorical(g.donor_id,categories=donors).codes
  assert (codes>=0).all()
  estimates.append(float(np.mean(v) if kind=='mean' else np.median(v)))
  boots.append(boot_mean(v,codes) if kind=='mean' else boot_median(v,codes))
 delta=estimates[0]-estimates[1];bd=boots[0]-boots[1]
 # Null-centered bootstrap: compare the centered sampling deviations to the
 # observed effect. This is NOT the fraction of uncentered draws above zero.
 null=bd-delta
 p=(1+np.count_nonzero(np.abs(null)>=abs(delta)))/(nboot+1)
 lo,hi=np.quantile(bd,[.025,.975])
 records.append(dict(endpoint=endpoint,source=source,statistic=kind,n_proximal=6639,n_distal=1322,
   proximal=estimates[0],distal=estimates[1],difference=delta,ci_low=lo,ci_high=hi,p_value=p))
 draws.append(pd.DataFrame(dict(endpoint=endpoint,source=source,draw=np.arange(nboot),difference=bd)))

for model in ['alphagenome','borzoi','enformer','predixcan']:
 z=d.copy()
 z['score']=np.where(z[model].eq(0),.5,(z[model]*z.genetic_direction>0).astype(float))
 compare('direction_accuracy',model,z,'score','mean')
for source in ['alphagenome','borzoi','enformer','SR']:
 z=m[m.source.eq(source)].copy()
 assert len(z)==7961 and set(map(tuple,z[keys].to_numpy()))==set(map(tuple,d[keys].to_numpy()))
 compare('imbalance_magnitude',source,z,'imbalance','median')
r=pd.DataFrame(records)
p=r.p_value.to_numpy();order=np.argsort(p);q=np.empty(len(p))
q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
r['p_adjusted_BH']=q
r['stars']=np.select([q<.0001,q<.001,q<.01,q<.05],['****','***','**','*'],default='ns')
r.to_csv(R/'distance_tests.tsv',sep='\t',index=False)
pd.concat(draws).to_csv(R/'distance_test_bootstrap.tsv.gz',sep='\t',index=False)
(R/'distance_tests.json').write_text(json.dumps(dict(comparison='Proximal minus Distal; mixed excluded',direction='Difference of observation-weighted accuracy; ties get half credit',magnitude='Difference of median raw absolute haplotype imbalance',bootstrap_draws=nboot,seed=seed,clusters='Donors, globally shared across distance strata and endpoints; each resampled donor retains all observations',p_value='Approximate two-sided null-centered cluster-bootstrap p: (1 + count(abs(delta_boot-delta_obs)>=abs(delta_obs)))/(B+1)',multiplicity='BH across eight comparisons: four direction accuracies and four magnitude sources',confidence_intervals='Unadjusted percentile 95% intervals for group differences',scope='Conditional on selected genes and frozen distance assignments; not causal distance effects. Genes recur across donors, so intervals do not generalize over a newly sampled gene set.'),indent=2)+'\n')
print(r.to_string(index=False))
