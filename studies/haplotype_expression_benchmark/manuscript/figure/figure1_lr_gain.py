"""GTEx LR preview: overall median ratios and stratified median differences.
Single-haplotype medians are averaged across the original 500 donor-level draws.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

out = Path(__file__).resolve().parent
run = out.parents[1] / 'runs/random_single_haplotype_heldout_2026-10-14'
metrics = pd.read_csv(run / 'gene_metrics.tsv.gz', sep='\t')
models = {'alphagenome':'AlphaGenome','borzoi':'Borzoi','enformer':'Enformer','predixcan':'PrediXcan'}
endpoints = [('Single haplotype','Single-haplotype expression','#629D83','o'),
             ('Contrast','Haplotype expression contrast','#D88A3D','s')]
groups = ['<=33%','33-66%','>66%']
rows = []
for model in models:
    g = metrics.loc[(metrics.model == model) & (metrics.platform == 'LR')]
    with np.load(run / f'{model}_LR_haplotype_correlations.npz', allow_pickle=True) as a:
        assert np.array_equal(g.gene_id.to_numpy(), a['gene_id'])
        hap = a['r']
    assert len(g) == 2702 and hap.shape == (2702,500)
    bins = pd.cut(g.median_phasability, [-np.inf,.33,.66,np.inf], labels=groups)
    for group in ['Overall'] + groups:
        mask = np.ones(len(g), dtype=bool) if group == 'Overall' else bins.eq(group).to_numpy()
        baseline = np.median(g.loc[mask,'r_average'])
        assert baseline > 0
        values = {'Single haplotype': np.median(hap[mask],axis=0).mean(),
                  'Contrast': np.median(g.loc[mask,'r_contrast'])}
        for endpoint, val in values.items():
            rows.append(dict(model=model,stratum=group,endpoint=endpoint,n_genes=int(mask.sum()),
                             baseline_median=baseline,target_median=val,
                             fold_change=val/baseline,delta_median=val-baseline))
data = pd.DataFrame(rows)
# Validate the stratified statistics against the currently plotted summaries.
old = pd.read_csv(out/'figure1b_boxstats.tsv',sep='\t')
check = data[data.stratum != 'Overall'].merge(old,on=['model','stratum','endpoint'])
assert np.allclose(check.target_median,check.middle)
data.to_csv(out/'figure1_lr_gain.tsv',sep='\t',index=False)
plt.rcParams.update({'font.family':'Arial','font.size':11,'pdf.fonttype':42})
fig = plt.figure(figsize=(16,4.8))
outer = fig.add_gridspec(1,2,width_ratios=[1,3.5],wspace=.28)
ax = fig.add_subplot(outer[0])
for j,(endpoint,label,color,marker) in enumerate(endpoints):
    vals = data[(data.stratum=='Overall') & (data.endpoint==endpoint)].set_index('model').loc[list(models),'fold_change']
    bars = ax.bar(np.arange(4)+(j-.5)*.32,vals,width=.30,color=color,label=label)
    ax.bar_label(bars,labels=[f'{v:.1f}' for v in vals],padding=5,fontsize=8)
ax.axhline(1,color='#687680',linestyle='--',linewidth=1)
ax.set_xticks(range(4),models.values(),fontsize=9,rotation=35,ha='right')
ax.set_ylabel('Median correlation fold increase')
ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}×'))
ax.set_ylim(0,data.loc[data.stratum=='Overall','fold_change'].max()*1.2)
ax.set_title('GTEx long-read',pad=16,fontsize=12)
ax.text(-.13,1.10,'b',transform=ax.transAxes,fontsize=17,fontweight='bold')
right = outer[1].subgridspec(1,4,wspace=.12)
axes=[]
for i,(model,title) in enumerate(models.items()):
    b = fig.add_subplot(right[i],sharey=axes[0] if axes else None)
    axes.append(b)
    for endpoint,label,color,marker in endpoints:
        vals = data[(data.model==model)&(data.endpoint==endpoint)].set_index('stratum').loc[groups,'delta_median']
        b.plot(range(3),vals,color=color,marker=marker,linewidth=1.8,markersize=5,label=label)
    b.axhline(0,color='#687680',linestyle='--',linewidth=1)
    b.set_title(title,fontsize=11,pad=16,fontweight='bold')
    b.set_xticks(range(3),['≤33%','33–66%','>66%'],fontsize=9)
    b.set_xlim(-.2,2.2)
    b.set_ylim(-.005,.115)
    b.set_yticks([0,.05,.1])
    b.yaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{v:.2f}'))
    if i: b.tick_params(labelleft=False)
axes[0].set_ylabel('Median correlation increase')
# Both LR displays belong to panel b.
for a in [ax]+axes:
    a.spines[['top','right']].set_visible(False)
    a.grid(False)
    a.set_axisbelow(True)
fig.legend(*ax.get_legend_handles_labels(),loc='lower center',ncol=2,frameon=False,bbox_to_anchor=(.5,.015),fontsize=11)
fig.text(.65,.205,'Phasable read percentage',ha='center',fontsize=11)
fig.subplots_adjust(left=.065,right=.985,top=.83,bottom=.30)
for ext in ['pdf','png']:
    fig.savefig(out/f'figure1_lr_gain.{ext}',dpi=200,facecolor='white')
fig.savefig(out/'figure1b.pdf',facecolor='white')
fig.savefig(out/'figure1b.png',dpi=200,facecolor='white')
print('Saved panel b.')
