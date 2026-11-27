#!/usr/bin/env python3
"""Genetics-first haplotype direction; RNA validates, never defines model truth."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True);p.add_argument('--out',required=True)
a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(a.input,sep='\t');audit=[]
for key,g in d.groupby(['sample_id','gene_id'],sort=True):
    r=g.iloc[0].to_dict();h=g[g.status.eq('phased_heterozygous')].copy()
    r['n_het_high_pip_snvs']=len(h);r['n_het_signals']=h.cs_id.nunique();r['genetic_direction']=0
    unknown=~g.status.isin(['phased_heterozygous','homozygous'])
    if unknown.any(): status='missing_genotype'
    elif h.empty: status='no_heterozygous_signal'
    elif (~np.isfinite(h.afc) | h.afc.eq(0)).any(): status='missing_effect_direction'
    else:
        signs=np.sign(h.afc)*np.where(h.alt_haplotype.eq(1),1,-1)
        if len(set(signs))>1: status='conflicting_signal_directions'
        else: status='direction_resolved';r['genetic_direction']=int(signs.iloc[0])
    r['genetic_status']=status
    # Do not sum candidate SNPs or treat two variants in one CS as independent.
    r['signal_variant_ids']=';'.join(h.variant_id.astype(str))
    r['signal_cs_ids']=';'.join(h.cs_id.astype(str))
    r['signal_afcs']=';'.join(h.afc.astype(str))
    r['all_reported_signals_high_pip']=g.cs_id.nunique()==int(g.n_credible_sets.iloc[0])
    for m in ['alphagenome','borzoi','enformer']:
        r[m+'_all_het_candidates_in_window']=bool(h[m+'_in_input_window'].all()) if len(h) else False
    for platform in ['LR','SR']:
        n=r[platform+'_H1']+r[platform+'_H2'];q=r[platform+'_p']
        r[platform+'_amplitude_supported']=bool(n>=20 and abs(q-.5)>=.1 and (platform=='LR' or r['sr_phase_status'] in ['same','flipped']))
        r[platform+'_matches_genetics']=bool((q-.5)*r['genetic_direction']>0)
    audit.append(r)
x=pd.DataFrame(audit);x.to_csv(out/'gene_sample_audit.tsv.gz',sep='\t',index=False)
y=x[x.genetic_status.eq('direction_resolved')].copy()
summary=[];validation=[]
for rule in ['amplitude','wilson']:
    lr=y.LR_amplitude_supported;sr=y.SR_amplitude_supported
    if rule=='wilson': lr=lr & y.LR_supported_imbalance;sr=sr & y.SR_supported_imbalance
    for label,mask in [('LR',lr),('SR',sr),('both',lr&sr)]:
        z=y[mask]
        validation.append(dict(rule=rule,measurement=label,n=len(z),genes=z.gene_id.nunique(),LR_genetic_agreement=z.LR_matches_genetics.mean(),SR_genetic_agreement=z.SR_matches_genetics.mean(),both_genetic_agreement=(z.LR_matches_genetics&z.SR_matches_genetics).mean()))
    masks={'genetics_only':np.ones(len(y),dtype=bool),'LR_validated':lr&y.LR_matches_genetics,'SR_validated':sr&y.SR_matches_genetics,'both_validated':lr&sr&y.LR_matches_genetics&y.SR_matches_genetics,'either_validated':(lr&y.LR_matches_genetics)|(sr&y.SR_matches_genetics)}
    for label,mask in masks.items():
        z=y[mask].copy();z.to_csv(out/f'{rule}_{label}.tsv.gz',sep='\t',index=False)
        for m in ['alphagenome','borzoi','enformer','predixcan']:
            score=np.where(z[m].eq(0),.5,(z[m]*z.genetic_direction>0).astype(float))
            t=pd.DataFrame({'donor':z.donor_id,'score':score}).groupby('donor').score.agg(['sum','count'])
            rng=np.random.default_rng(20261013);w=rng.multinomial(len(t),np.ones(len(t))/len(t),2000)
            b=np.einsum('ij,j->i',w,t['sum'])/np.einsum('ij,j->i',w,t['count'])
            r=dict(rule=rule,subset=label,model=m,n=len(z),genes=z.gene_id.nunique(),donors=z.donor_id.nunique(),multi_signal_rows=int(z.n_het_signals.gt(1).sum()),accuracy=float(score.mean()),ci_low=np.quantile(b,.025),ci_high=np.quantile(b,.975),ties=int(z[m].eq(0).sum()),median_abs_contrast=z[m].abs().median(),median_genetics_oriented_contrast=(z[m]*z.genetic_direction).median())
            if m!='predixcan': r['median_abs_implied_p']=(z[m+'_implied_p']-.5).abs().median()
            summary.append(r)
pd.DataFrame(summary).to_csv(out/'model_summary.tsv',sep='\t',index=False)
pd.DataFrame(validation).to_csv(out/'measurement_validation.tsv',sep='\t',index=False)
x.genetic_status.value_counts().rename_axis('status').to_csv(out/'attrition.tsv',sep='\t')
(out/'definition.json').write_text(json.dumps({'effect_source':'GTEx v10 SuSiE aFC; log2 ALT/REF, verified GTEx FAQ https://www.gtexportal.org/home/faq','genetic_direction':'sign(afc) * (+1 if ALT on WGS H1 else -1); all heterozygous high-PIP candidate directions must agree; homozygotes neutral; missing genotype/effect excluded','scope':'Direction resolved among high-PIP candidates, not proof all causal effects resolved. all_reported_signals_high_pip records coverage.','primary_measurement':'depth>=20 and abs(p-.5)>=0.1; no total expression threshold; validation requires sign agreement with genetics','sensitivity':'Also Wilson 95% interval excludes 0.5','performance':'Compare model contrast sign to genetic direction. PrediXcan has unresolved donor training overlap.','bootstrap':'2000 donor-cluster resamples, fixed selected subsets','selection':'Existing four-model common measurements; excludes missing SR orientation; need broader DNA-model universe later','independence':'GTEx fine mapping and RNA are not independent cohorts; cross-assay support, not independent genetic replication.'},indent=2)+'\n')
print(x.genetic_status.value_counts().to_string());print(pd.DataFrame(validation).to_string(index=False))
s=pd.DataFrame(summary);print(s[s.rule.eq('amplitude')][['subset','model','n','genes','multi_signal_rows','accuracy','ci_low','ci_high']].to_string(index=False))
