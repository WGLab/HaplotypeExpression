"""GTEx stratified LR and unstratified GTEx/MAGE SR on within-cohort common sets."""
from pathlib import Path
import numpy as np
import pandas as pd
F = Path(__file__).resolve().parent
RUNS = F.parents[1] / 'runs'
GTEX = RUNS / 'random_single_haplotype_heldout_2026-10-14'
MAGE = RUNS / 'mage_subset200_evaluation_2026-10-16'
boxes, records = [], []

def append(g, hap, model, platform, stratum, columns):
    assert len(g) == hap.shape[0] and hap.shape[1] == 500
    assert np.isfinite(hap).all()
    for endpoint, column in zip(['Average','Single haplotype','Contrast'], columns):
        v = hap if endpoint == 'Single haplotype' else g[column].to_numpy()[:,None]
        assert np.isfinite(v).all()
        q1, med, q3 = np.quantile(v,[.25,.5,.75],axis=0)
        iqr = q3-q1
        low = np.min(np.where(v>=q1-1.5*iqr,v,np.inf),axis=0)
        high = np.max(np.where(v<=q3+1.5*iqr,v,-np.inf),axis=0)
        boxes.append(dict(model=model,platform=platform,stratum=stratum,endpoint=endpoint,
            n_genes=len(g),ymin=low.mean(),lower=q1.mean(),middle=med.mean(),upper=q3.mean(),ymax=high.mean()))
        for gene, value in zip(g.gene_id,g[column]):
            records.append(dict(gene_id=gene,model=model,platform=platform,stratum=stratum,
                endpoint=endpoint,correlation=value))

d = pd.read_csv(GTEX/'gene_metrics.tsv.gz',sep='\t')
for (model, platform), g in d.groupby(['model','platform'],sort=False):
    with np.load(GTEX/f'{model}_{platform}_haplotype_correlations.npz',allow_pickle=True) as a:
        assert np.array_equal(g.gene_id.to_numpy(),a['gene_id'])
        hap=a['r']
    assert len(g)==2702
    lr_strata = pd.cut(g.median_phasability, [-np.inf,.33,.66,np.inf],
                       labels=['<=33%','33-66%','>66%'], right=True)
    for stratum in (['<=33%','33-66%','>66%'] if platform=='LR' else ['GTEx']):
        mask=lr_strata.eq(stratum).to_numpy() if platform=='LR' else np.ones(len(g),dtype=bool)
        append(g.loc[mask],hap[mask],model,platform,stratum,
               ['r_average','r_haplotype_mean_over_draws','r_contrast'])
for model in ['alphagenome','borzoi','enformer','predixcan']:
    prefix=f'four_model_common_{model}'
    g=pd.read_csv(MAGE/f'{prefix}_gene_metrics.tsv.gz',sep='\t')
    with np.load(MAGE/f'{prefix}_single.npz',allow_pickle=True) as a:
        assert np.array_equal(g.gene_id.to_numpy(),a['gene_id'])
        hap=a['r']
    assert len(g)==1489
    append(g,hap,model,'SR','MAGE',['r_mean','r_single_mean_over_draws','r_contrast'])
pd.DataFrame(boxes).to_csv(F/'figure1bc_boxstats.tsv',sep='\t',index=False)
pd.DataFrame(records).to_csv(F/'figure1bc_data.tsv',sep='\t',index=False)
(F/'figure1bc_caption.txt').write_text('''Panels b/c compare gene-wise Pearson correlations on the common set of four models and three evaluation targets within each cohort. GTEx: 2,702 genes, 32,619 gene-sample rows, 37 donors, 42 tissue samples, eight tissues; correlations follow gene-tissue mean centering. Panel b shows LR stratified by median LR phasable fraction (1,741 genes <=33%; 815 in (33%,66%]; 146 >66%). These are fixed fraction intervals, not equal-count tertiles. Panel c shows unstratified SR for GTEx and MAGE. MAGE: 1,489 genes, 165,445 gene-donor rows, 200 donors; correlations across donors in LCLs, requiring at least 20 eligible donors per gene. Cohorts have separate common sets; GTEx SR retains the GTEx LR/SR intersection, not all available GTEx SR data.
Single-haplotype boxes average the quartiles and Tukey whisker endpoints from 500 shared donor-level random haplotype selections; draws are not pooled as independent genes. Mean and contrast boxes use fixed gene-wise correlations. Outliers are omitted; whiskers are not confidence intervals. Stars: two-sided gene-paired t-tests for haplotype expression mean versus haplotype expression contrast, with BH correction across all 20 tests in b/c. Single-haplotype correlations are not tested. Tests are exploratory because genes share donors. * p<0.05; ** p<0.01; *** p<0.001; **** p<0.0001; ns otherwise. MAGE donor-bootstrap estimates are separately available in runs/mage_subset200_evaluation_2026-10-16/bootstrap_summary.tsv.
GTEx PrediXcan weights exclude all 46 roster donors; MAGE uses public GTEx v8 EBV-transformed lymphocyte weights. No model is trained on MAGE. Endpoint transformations are recorded in the cohort evaluation reports. Reproduce: Rscript figure1bcde.R, then python3 figure1.py.
''')
# Keep panel-specific source exports synchronized with the combined source tables.
for panel, platform in [('b','LR'),('c','SR')]:
    for suffix in ['data','boxstats']:
        table=pd.read_csv(F/f'figure1bc_{suffix}.tsv',sep='\t')
        table.loc[table.platform.eq(platform)].to_csv(F/f'figure1{panel}_{suffix}.tsv',sep='\t',index=False)
    (F/f'figure1{panel}_caption.txt').write_text((F/'figure1bc_caption.txt').read_text())
