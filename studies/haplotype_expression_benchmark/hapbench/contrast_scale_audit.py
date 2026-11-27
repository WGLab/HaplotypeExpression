"""Direct SR/LR contrast comparison and matched pseudocount sensitivity."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr
from .sr_lr_evaluate import compare
from .gene_evaluate import require
from .tables import new_output, provenance


def contrasts(x):
    x=x.copy()
    positive=np.ones(len(x),dtype=bool)
    for platform,cols in [('lr',['n_H1','n_H2']),('sr',['sr_n_H1','sr_n_H2'])]:
        a,b=x[cols[0]],x[cols[1]]
        require((a>=0).all() and (b>=0).all(),'Negative haplotype counts')
        ok=(a>0)&(b>0);positive &= ok.to_numpy()
        x[platform+'_depth']=a+b
        x[platform+'_raw']=np.log2(a.where(ok)/b.where(ok))
        x[platform+'_pc05']=np.log2((a+.5)/(b+.5))
        x[platform+'_imbalance']=(a-b)/(a+b)
    x['both_platforms_positive']=positive
    return x


def describe(x,cohort,measure,centered=False):
    cols=['lr_'+measure,'sr_'+measure]
    z=x[np.isfinite(x[cols]).all(axis=1)].copy()
    if centered:
        z=z[z.groupby(['gene_id','tissue']).donor_id.transform('nunique')>=2]
        z[cols]=z[cols]-z.groupby(['gene_id','tissue'])[cols].transform('mean')
    a,b=z[cols[0]],z[cols[1]]
    r=dict(cohort=cohort,measure=measure,centered=centered,n_rows=len(z),
           pearson=pearsonr(a,b).statistic,spearman=spearmanr(a,b).statistic,
           median_abs_difference=(a-b).abs().median(),nonzero_sign_agreement=((a[a.ne(0)&b.ne(0)]*b[a.ne(0)&b.ne(0)])>0).mean())
    for platform,v in [('lr',a),('sr',b)]:
        r.update({platform+'_median':v.median(),platform+'_median_abs':v.abs().median(),platform+'_sd':v.std(),platform+'_q05':v.quantile(.05),platform+'_q95':v.quantile(.95)})
    return r


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--pairs',type=Path,required=True)
    p.add_argument('--model-rows',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    pairs=pd.read_csv(a.pairs,sep='\t',low_memory=False)
    pairs=pairs[pairs.lr_qc.eq('eligible')&pairs.sr_qc.eq('ok')&pairs.sr_n_informative.ge(20)&pairs.sr_phase_status.isin(['same','flipped'])].copy()
    pairs=pairs.rename(columns={'lr_n_H1':'n_H1','lr_n_H2':'n_H2','lr_sample_id':'sample_id'})
    require(not pairs.duplicated(['sample_id','gene_id']).any(),'Duplicate SR/LR pairs')
    x=contrasts(pairs)
    pos=x[x.both_platforms_positive]
    summary=[]
    for name,g in [('all_paired',x),('both_positive',pos)]:
        for measure in ['raw','pc05','imbalance']:
            for centered in [False,True]:summary.append(describe(g,name,measure,centered))
    pd.DataFrame(summary).to_csv(out/'direct_summary.tsv',sep='\t',index=False)
    zero=dict(n_rows=len(x),lr_any_zero=int((x[['n_H1','n_H2']]==0).any(axis=1).sum()),sr_any_zero=int((x[['sr_n_H1','sr_n_H2']]==0).any(axis=1).sum()),both_positive=len(pos))
    scale=[]
    for platform in ['lr','sr']:
        d=(pos[platform+'_pc05']-pos[platform+'_raw']).abs()
        scale.append(dict(platform=platform,n_rows=len(pos),depth_median=x[platform+'_depth'].median(),median_abs_change=d.median(),p95_abs_change=d.quantile(.95),fraction_abs_change_gt01=(d>.1).mean(),fraction_abs_change_gt05=(d>.5).mean()))
    pd.DataFrame(scale).to_csv(out/'pseudocount_changes.tsv',sep='\t',index=False)
    x.to_csv(out/'direct_pairs.tsv.gz',sep='\t',index=False)
    model=contrasts(pd.read_csv(a.model_rows,sep='\t',low_memory=False))
    results=[]
    for model_name,g in model.groupby('model'):
        for selection,sub in [('all',g),('both_positive',g[g.both_platforms_positive])]:
            for label,lr,sr in [('pc05','lr_pc05','sr_pc05'),('raw','lr_raw','sr_raw'),('imbalance','lr_imbalance','sr_imbalance')]:
                if label=='raw' and selection=='all':continue
                v=sub.copy();v['observed_contrast']=v[lr];v['sr_log2_contrast']=v[sr]
                m=compare(v);m['model']=model_name;m['selection']=selection;m['contrast_measure']=label
                results.append(m)
    metrics=pd.concat(results,ignore_index=True)
    # Within each selection retain the same genes across measures AND models.
    records=[]
    for selection,group in metrics.groupby('selection'):
        sets=[set(g.loc[g.paired_all_four,'gene_id']) for _,g in group.groupby(['model','contrast_measure'])]
        shared=set.intersection(*sets)
        for (model_name,measure),g in group.groupby(['model','contrast_measure']):
            v=g[g.gene_id.isin(shared)]
            records.append(dict(selection=selection,model=model_name,contrast_measure=measure,n_genes=len(v),lr_r_contrast_median=v.lr_r_contrast.median(),sr_r_contrast_median=v.sr_r_contrast.median(),mean_SR_minus_LR=(v.sr_r_contrast-v.lr_r_contrast).mean()))
    s=pd.DataFrame(records);s.to_csv(out/'model_sensitivity.tsv',sep='\t',index=False)
    metrics.to_csv(out/'gene_metrics.tsv',sep='\t',index=False)
    report=['# Direct observed SR/LR contrast and pseudocount audit','',
      'Raw = log2(H1/H2); pc05 = log2((H1+0.5)/(H2+0.5)); imbalance = (H1-H2)/(H1+H2). '
      'Zero haplotype counts remain undefined for raw log ratios; never replaced or clipped. '
      'Direct comparison uses all eligible n54 SR/LR pairs with both oriented depths >=20, independent of model availability. '
      'Centered comparisons subtract gene-tissue means after subset selection. '
      'Model sensitivity uses common model rows; both-positive pc05/raw/imbalance share rows and evaluable genes. '
      'Model predictions are unchanged so this isolates the observed-label transformation.','',str(zero),'',
      '| Platform | Median depth | Median absolute change | P95 absolute change | Fraction change >0.1 |',
      '|---|---:|---:|---:|---:|']
    for r in scale:report.append(f'| {r["platform"]} | {r["depth_median"]:.1f} | {r["median_abs_change"]:.4f} | {r["p95_abs_change"]:.4f} | {r["fraction_abs_change_gt01"]:.1%} |')
    report+=['','| Selection | Model | Contrast | Genes | LR correlation | SR correlation | Mean SR−LR |','|---|---|---|---:|---:|---:|---:|']
    for r in s.to_dict('records'):report.append(f'| {r["selection"]} | {r["model"]} | {r["contrast_measure"]} | {r["n_genes"]} | {r["lr_r_contrast_median"]:.4f} | {r["sr_r_contrast_median"]:.4f} | {r["mean_SR_minus_LR"]:.4f} |')
    (out/'REPORT.md').write_text('\n'.join(report)+'\n')
    provenance(out,[a.pairs,a.model_rows],dict(pseudocounts=[0,.5],raw_zero_counts='undefined',model_predictions='unchanged'),zero)
    print(zero);print(pd.DataFrame(summary).to_string(index=False));print(pd.DataFrame(scale).to_string(index=False));print(s.to_string(index=False))


if __name__=='__main__':main()
