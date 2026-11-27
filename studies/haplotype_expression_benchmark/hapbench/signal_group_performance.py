"""Exploratory 3x3 measured-signal groups and four-model performance."""
import json
import warnings
import numpy as np
import pandas as pd
from .cohort_direct_evaluate import S, read, corr
from .ratio_bootstrap import correlations


def main():
    out=S/'runs/signal_group_performance_2026-10-13';out.mkdir(parents=True,exist_ok=True)
    root=S/'runs/dual_measure_groups_2026-10-13'
    g=read(root/'gene_groups.tsv')
    g=g[g.n_donors.ge(3)&g.dimensions.ge(2)].copy()
    d=read(root/'paired_measurements.tsv.gz');d=d[d.gene_id.isin(g.gene_id)].copy()
    models=['alphagenome','borzoi','enformer','predixcan'];keys=['sample_id','gene_id','donor_id','tissue']
    for model in models:
        p=read(S/f'runs/cohort_gene_phasability_2026-10-13/{model}_paired_rows.tsv.gz')
        d=d.merge(p[keys+['predicted_average','predicted_contrast']].rename(columns={
            'predicted_average':model+'_A','predicted_contrast':model+'_D'}),on=keys,validate='one_to_one')
    before=len(g)
    # Identical gene sets across all models and both endpoints/platforms.
    finite=set(g.gene_id)
    point={}
    for model in models:
        c=corr(d,['LR_average','SR_average'],model+'_A')
        finite &= set(c.dropna(subset=['LR_average','SR_average']).index)
        point[model]=c
    g=g[g.gene_id.isin(finite)].set_index('gene_id').sort_index()
    d=d[d.gene_id.isin(g.index)].copy()
    assert len(g)>0 and not d.duplicated(keys).any()
    cutoffs={}
    for platform in ['LR','SR']:
        for axis,col in [('between','between_IQR'),('within','within_median')]:
            bins,edges=pd.qcut(g[f'{platform}_{col}'],3,labels=['Low','Middle','High'],retbins=True)
            g[f'{platform}_{axis}_tertile']=bins.astype(str)
            cutoffs[f'{platform}_{axis}']=edges.tolist()
    g.to_csv(out/'gene_groups.tsv',sep='\t')
    donors=sorted(d.donor_id.unique());di={v:i for i,v in enumerate(donors)}
    nboot=500;rng=np.random.default_rng(20261013)
    w=rng.multinomial(len(donors),np.ones(len(donors))/len(donors),size=nboot).astype(float)
    weights=np.vstack([np.ones(len(donors)),w]);boots={};gene_metrics=[]
    d['baseline']=np.log2((d.LR_H1+.5)/(d.LR_H2+.5));d['SR']=np.log2((d.SR_H1+.5)/(d.SR_H2+.5))
    for model in models:
        z=d.copy();z['predicted_average']=z[model+'_A'];z['predicted_contrast']=z[model+'_D']
        arr=[]
        for gene,v in z.groupby('gene_id',sort=True):
            r=correlations(v,weights,di)
            expected=point[model].loc[gene,['LR_average','SR_average']].to_numpy(float)
            assert np.allclose(r[0,:2],expected,atol=1e-9)
            arr.append(r[1:,:2].astype(np.float32))
            for i,platform in enumerate(['LR','SR']):
                obs=np.sign(v[f'{platform}_H1']-v[f'{platform}_H2']);pred=np.sign(v[model+'_D'])
                keep=obs.ne(0);score=np.where(pred.eq(0),.5,pred.eq(obs).astype(float))
                gene_metrics.append(dict(gene_id=gene,model=model,platform=platform,r_average=r[0,i],
                    n_direction_rows=int(keep.sum()),direction_accuracy=np.mean(score[keep]) if keep.any() else np.nan))
        boots[model]=np.stack(arr)
        print(f'{model}: {len(g)} shared genes, bootstrap complete',flush=True)
    gm=pd.DataFrame(gene_metrics);gm.to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    np.savez_compressed(out/'average_correlation_bootstrap.npz',gene_id=g.index.to_numpy(str),**boots)
    summaries=[]
    for platform_i,platform in enumerate(['LR','SR']):
        for b in ['Low','Middle','High']:
            for within in ['Low','Middle','High']:
                mask=g[f'{platform}_between_tertile'].eq(b)&g[f'{platform}_within_tertile'].eq(within)
                genes=g.index[mask];selected=d[d.gene_id.isin(genes)]
                for model in models:
                    v=selected.copy();obs=np.sign(v[f'{platform}_H1']-v[f'{platform}_H2'])
                    v=v[obs.ne(0)].copy();obs=obs[obs.ne(0)];pred=np.sign(v[model+'_D'])
                    v['score']=np.where(pred.eq(0),.5,pred.eq(obs).astype(float))
                    counts=v.groupby('donor_id').size().reindex(donors,fill_value=0).to_numpy(float)
                    scores=v.groupby('donor_id').score.sum().reindex(donors,fill_value=0).to_numpy(float)
                    den=np.einsum('bi,i->b',w,counts);num=np.einsum('bi,i->b',w,scores)
                    direction_boot=num[den>0]/den[den>0]
                    raw=boots[model][mask.to_numpy(),:,platform_i]
                    with warnings.catch_warnings():
                        warnings.simplefilter('ignore',RuntimeWarning)
                        average_boot=np.nanmedian(raw,axis=0)
                    vals=gm[(gm.platform==platform)&(gm.model==model)&gm.gene_id.isin(genes)]
                    for endpoint,value,bootstrap in [('average_correlation',vals.r_average.median(),average_boot),
                                                     ('direction_accuracy',v.score.mean(),direction_boot)]:
                        finite_boot=bootstrap[np.isfinite(bootstrap)]
                        ci=np.quantile(finite_boot,[.025,.975]) if len(finite_boot) else [np.nan,np.nan]
                        summaries.append(dict(platform=platform,model=model,between_group=b,within_group=within,
                            endpoint=endpoint,value=value,ci_low=ci[0],ci_high=ci[1],n_genes=len(genes),
                            n_rows=len(selected),n_direction_rows=len(v),n_donors=selected.donor_id.nunique(),
                            n_boot_valid=len(finite_boot),median_boot_gene_fraction=float(np.median(np.isfinite(raw).mean(axis=0))),
                            median_between_IQR=g.loc[genes,f'{platform}_between_IQR'].median(),
                            median_within_imbalance=g.loc[genes,f'{platform}_within_median'].median(),
                            direction_gene_equal_mean=vals.direction_accuracy.mean()))
    summary=pd.DataFrame(summaries);summary.to_csv(out/'summary.tsv',sep='\t',index=False)
    # Stronger original sample support retained as a sensitivity, without changing bins.
    robust=g[g.n_donors.ge(8)&g.dimensions.ge(5)]
    sens=[]
    for platform in ['LR','SR']:
        for (b,within),u in robust.groupby([f'{platform}_between_tertile',f'{platform}_within_tertile']):
            for model in models:
                v=gm[(gm.platform==platform)&(gm.model==model)&gm.gene_id.isin(u.index)]
                sens.append(dict(platform=platform,model=model,between_group=b,within_group=within,n_genes=len(v),
                    median_average_r=v.r_average.median(),gene_equal_direction_accuracy=v.direction_accuracy.mean()))
    pd.DataFrame(sens).to_csv(out/'stricter_support_sensitivity.tsv',sep='\t',index=False)
    (out/'run.json').write_text(json.dumps(dict(initial_support_eligible_genes=before,n_common_defined_genes=len(g),
        n_rows=len(d),n_donors=len(donors),models=models,cutoffs=cutoffs,
        scope='Existing cross-tissue cohort, NOT expanded muscle. Exact same gene/donor/tissue keys for four models. No SR/LR grouping concordance, confidence or direction agreement requirement. Inherited all-stage depth eligibility unchanged.',
        support='Drop gene x tissue singleton groups; >=3 independent donors and >=2 residual dimensions per gene. Original >=8 donors/>=5 dimensions supplied as sensitivity. Require defined average r across all four models/platforms, not any performance threshold.',
        grouping='Platform-specific tertiles of centered total-expression IQR and raw median abs(hap proportion-0.5); all middle genes retained. Tertiles fixed before examining model performance; no z-scoring, averaging platforms, or ratio.',
        average='Median of per-gene Pearson r, gene x tissue centered on common rows.',
        direction='Pooled within-sample sign agreement in each gene group; observed ties excluded, prediction ties 0.5; gene-equal sensitivity saved. No centering of hap direction.',
        bootstrap='500 globally shared donor-cluster resamples, seed 20261013; gene x tissue recentered each draw. Group membership fixed. Undefined per-gene correlation draws omitted with coverage reported; direction retains all defined signs.',
        interpretation='Exploratory observed-signal groups; low/high are relative ranks, not absence/presence of cis. Same observations used for grouping and scoring, so not independent validation. Platform concordance reflects replicated trend, not independent truth. Sparse correlations and PrediXcan training overlap remain limitations.'
    ),indent=2)+'\n')
    print('Genes:',len(g),'rows:',len(d),'donors:',len(donors))
    print(summary[(summary.between_group=='Low')&(summary.within_group=='High')][['platform','model','endpoint','n_genes','value','ci_low','ci_high']].round(3).to_string(index=False))


if __name__=='__main__':main()
