"""Compare four models' haplotype-direction accuracy on identical sample-gene keys."""
import json
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

from .cohort_direct_evaluate import S, read


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--source', type=Path, default=S / 'runs/cohort_gene_phasability_2026-10-13')
    parser.add_argument('--out', type=Path, default=S / 'runs/direction_accuracy_2026-10-13')
    parser.add_argument('--heldout', action='store_true')
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    models = ['alphagenome', 'borzoi', 'enformer', 'predixcan']
    keys = ['sample_id', 'gene_id', 'donor_id', 'tissue']
    source = args.source
    common = None
    for model in models:
        d = read(source / f'{model}_paired_rows.tsv.gz')
        assert not d.duplicated(keys).any()
        v = d[keys + ['predicted_contrast']].rename(columns={'predicted_contrast': model})
        common = v if common is None else common.merge(v, on=keys, validate='one_to_one')
    root = S / 'results_transfer/2026-10-12_cohort_haplotag/cohort_haplotag_eval_2026-10-12/tables'
    lr = pd.concat([read(root/sample/'gene_counts.tsv.gz')[['sample_id','gene_id','n_H1','n_H2']]
                    for sample in common.sample_id.unique()], ignore_index=True)
    common = common.merge(lr, on=['sample_id','gene_id'],validate='one_to_one')
    common = common.rename(columns={'n_H1':'LR_H1','n_H2':'LR_H2'})
    sr = read(S/'results_transfer/2026-10-12_n54/sr_lr_bundle_n54_2026-10-12/sr_lr_allelic_pairs.tsv')
    sr = sr.rename(columns={'lr_sample_id':'sample_id','sr_n_H1':'SR_H1','sr_n_H2':'SR_H2'})
    common = common.merge(sr[['sample_id','gene_id','SR_H1','SR_H2']],on=['sample_id','gene_id'],validate='one_to_one')
    assert not common.sample_id.str.contains('_rep').any() and not common.donor_id.eq('GTEX-WY7C').any()
    donors = sorted(common.donor_id.unique())
    donor_index = {v:i for i,v in enumerate(donors)}
    rng = np.random.default_rng(20261013)
    weights = rng.multinomial(len(donors),np.ones(len(donors))/len(donors),size=2000).astype(float)
    edges = [0,.025,.05,.10,.20,.50]
    names = ['(0,0.025]','(0.025,0.05]','(0.05,0.10]','(0.10,0.20]','(0.20,0.50]']
    records, audits, long = [], [], []
    for platform in ['LR','SR']:
        d = common.copy()
        n = d[f'{platform}_H1']+d[f'{platform}_H2']
        assert n.ge(20).all()
        d['depth'] = n
        d['p_H1'] = d[f'{platform}_H1']/n
        d['imbalance'] = (d.p_H1-.5).abs()
        d['observed_sign'] = np.sign(d[f'{platform}_H1']-d[f'{platform}_H2'])
        d['imbalance_bin'] = pd.cut(d.imbalance,edges,labels=names,right=True)
        d['measurement_binomial_p'] = np.minimum(1,2*binom.cdf(np.minimum(d[f'{platform}_H1'],d[f'{platform}_H2']),n,.5))
        audits.append(dict(platform=platform,total_rows=len(d),exact_balanced=int(d.observed_sign.eq(0).sum()),
                           genes=d.gene_id.nunique(),donors=d.donor_id.nunique()))
        d = d[d.observed_sign.ne(0)].copy()
        d['platform'] = platform
        # No centering: this asks which haplotype is higher within each sample.
        for model in models:
            v = d.copy()
            v['model'] = model
            v['predicted_sign'] = np.sign(v[model])
            v['score'] = np.where(v.predicted_sign.eq(0),.5,v.predicted_sign.eq(v.observed_sign).astype(float))
            v['strict_correct'] = v.predicted_sign.eq(v.observed_sign).astype(float)
            long.append(v[keys+['platform','model','depth','p_H1','imbalance','imbalance_bin','observed_sign','predicted_sign','score','measurement_binomial_p']])
            for subset in ['all_nonbalanced','nominal_binomial_p_le_0.05']:
                z = v if subset=='all_nonbalanced' else v[v.measurement_binomial_p.le(.05)]
                groups = [('overall',z)]+[(name,z[z.imbalance_bin.eq(name)]) for name in names]
                for label,u in groups:
                    counts = u.groupby('donor_id').size().reindex(donors,fill_value=0).to_numpy(float)
                    sums = u.groupby('donor_id').score.sum().reindex(donors,fill_value=0).to_numpy(float)
                    den = np.einsum('bi,i->b',weights,counts)
                    num = np.einsum('bi,i->b',weights,sums)
                    boot = num[den>0]/den[den>0]
                    ci = np.quantile(boot,[.025,.975]) if len(boot) else [np.nan,np.nan]
                    true_h1=u.observed_sign.eq(1)
                    balanced_accuracy=(u.loc[true_h1,'score'].mean()+u.loc[~true_h1,'score'].mean())/2
                    records.append(dict(platform=platform,model=model,subset=subset,imbalance_bin=label,
                        n_rows=len(u),n_genes=u.gene_id.nunique(),n_donors=u.donor_id.nunique(),
                        accuracy=u.score.mean(),ci_low=ci[0],ci_high=ci[1],
                        strict_accuracy_ties_wrong=u.strict_correct.mean(),
                        balanced_accuracy=balanced_accuracy,observed_H1_higher_fraction=true_h1.mean(),
                        predicted_ties=int(u.predicted_sign.eq(0).sum()),median_depth=u.depth.median()))
    summary=pd.DataFrame(records)
    summary.to_csv(out/'summary.tsv',sep='\t',index=False)
    pd.DataFrame(audits).to_csv(out/'coverage.tsv',sep='\t',index=False)
    common.to_csv(out/'common_rows.tsv.gz',sep='\t',index=False)
    pd.concat(long).to_csv(out/'direction_rows.tsv.gz',sep='\t',index=False)
    (out/'run.json').write_text(json.dumps(dict(models=models,n_common_rows=len(common),n_common_genes=common.gene_id.nunique(),
        n_donors=len(donors),source=str(source),
        selection='Intersection of four complete-prediction paired-row tables. Original SR and all LR-stage depth eligibility retained. Measurement is baseline LR. No requirement of multiple donors per gene: endpoint is within-sample sign.',
        direction='Raw signed predicted contrast versus sign(H1-H2), without gene/tissue centering. Exact observed balances omitted per platform; exact prediction ties score 0.5 and stay in denominator; strict-ties-wrong also provided.',
        bins=edges,bin_variable='abs(H1/(H1+H2)-0.5), raw counts, no pseudocount. Platform-specific bins, identical four-model keys within each panel/bin.',
        uncertainty='2000 global donor-cluster bootstrap draws; fixed seed 20261013; bin assignments fixed; percentile 95% intervals. Gene generalization not covered by donor-only resampling.',
        sensitivity='Nominal two-sided binomial p<=0.05 is only a read-sampling confidence check, not a biological truth label or multiple-testing-adjusted ASE discovery.',
        limitation='Agreement with measured direction, not known causal truth. Platform-specific bin membership prevents attributing SR/LR accuracy differences solely to platform. Model ties receive half credit. '+('All 46 roster donors excluded from PrediXcan-style training.' if args.heldout else 'PrediXcan public weights may overlap training donors.')
    ),indent=2)+'\n')
    print(summary.query("subset=='all_nonbalanced'")[['platform','model','imbalance_bin','n_rows','accuracy','ci_low','ci_high','predicted_ties']].round(3).to_string(index=False))


if __name__=='__main__':main()
