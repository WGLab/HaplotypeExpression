"""Panel b: three cohort/platform bar charts; panel c: LR stratified lines."""
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, FixedLocator
out=Path(__file__).resolve().parent
lr=pd.read_csv(out/'figure1_lr_gain.tsv',sep='\t')
sr=pd.read_csv(out/'figure1c_fold_increase.tsv',sep='\t')
models=['alphagenome','borzoi','enformer','predixcan']
names=['AlphaGenome','Borzoi','Enformer','PrediXcan']
ends=[('Contrast','Haplotype expression contrast','#D88A3D','s')]
# Pair by gene; single-haplotype values are per-gene means over draws.
from scipy.stats import ttest_rel
raw=pd.read_csv(out/'figure1bc_data.tsv',sep='\t')
raw['dataset']=np.where(raw.platform.eq('LR'),'GTEx long-read',raw.stratum+' short-read')
tests=[]
for (dataset,model),g in raw.groupby(['dataset','model']):
    assert not g.duplicated(['gene_id','endpoint']).any()
    wide=g.pivot(index='gene_id',columns='endpoint',values='correlation')
    assert np.isfinite(wide.to_numpy()).all()
    for endpoint,_,_,_ in ends:
        t=ttest_rel(wide[endpoint],wide['Average'])
        tests.append(dict(dataset=dataset,model=model,endpoint=endpoint,n_genes=len(wide),
                          mean_paired_difference=(wide[endpoint]-wide['Average']).mean(),p_value=t.pvalue))
tests=pd.DataFrame(tests)
assert len(tests)==12
order=np.argsort(tests.p_value.to_numpy())
q=np.minimum.accumulate((tests.p_value.to_numpy()[order]*len(tests)/np.arange(1,len(tests)+1))[::-1])[::-1]
adjusted=np.empty(len(tests)); adjusted[order]=np.minimum(q,1)
tests['p_adjusted_BH']=adjusted
tests['stars']=['****' if p<.0001 else '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else 'ns' for p in adjusted]
tests.to_csv(out/'figure1b_gain_statistics.tsv',sep='\t',index=False)
stars=tests.set_index(['dataset','model','endpoint']).stars
plt.rcParams.update({'font.family':'Arial','font.size':15,'axes.labelsize':16,'xtick.labelsize':14,'ytick.labelsize':14,'axes.linewidth':1.1,'xtick.major.width':1.1,'ytick.major.width':1.1,'pdf.fonttype':42})
fig=plt.figure(figsize=(16,4.5))
outer=fig.add_gridspec(1,2,width_ratios=[1,2],wspace=.85)
ax=fig.add_subplot(outer[0]); axes=[ax]
datasets=['GTEx long-read','GTEx short-read','MAGE short-read']
frames=[lr[lr.stratum=='Overall'],sr[sr.cohort=='GTEx'],sr[sr.cohort=='MAGE']]
cols=['fold_change','fold_increase','fold_increase']
colors=['#6A8CAF','#D99156','#67A58B']
for j,(dataset,df,col,color) in enumerate(zip(datasets,frames,cols,colors)):
    vals=df[df.endpoint=='Contrast'].set_index('model').loc[models,col]
    bars=ax.bar(np.arange(4)+(j-1)*.23,vals-1,bottom=1,width=.22,color=color,label=dataset)
    for bar,model in zip(bars,models):
        mark=stars.loc[(dataset,model,"Contrast")]
        ax.annotate(mark,(bar.get_x()+bar.get_width()/2,bar.get_y()+bar.get_height()),
                    xytext=(0,4),textcoords='offset points',ha='center',va='bottom',
                    color='#C62828' if mark!='ns' else '#202020',fontsize=13)
ax.axhline(1,color='#687680',linestyle='--',linewidth=1)
ax.set_xticks(range(4),names,fontsize=14,rotation=35,ha='right')
ax.set_ylabel('Median correlation\nfold increase (contrast/mean)')
ax.set_yscale('log')
ax.set_ylim(.9,20)
ax.yaxis.set_major_locator(FixedLocator([1,2,4,8,16]))
ax.yaxis.set_minor_locator(FixedLocator([]))
ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}'))
ax.legend(loc='center left',bbox_to_anchor=(1.01,.50),ncol=1,frameon=False,fontsize=14,handlelength=1.2,columnspacing=1.1)
# Panel letters are placed in figure coordinates after layout.
right=outer[1].subgridspec(1,4,wspace=.18)
groups=['<=33%','33-66%','>66%']
for j,(model,name,color) in enumerate(zip(models,names,['#377EB8','#8971AD','#E38B2C','#1B9E8A'])):
    ax=fig.add_subplot(right[j],sharey=axes[1] if j else None); axes.append(ax)
    vals=lr[(lr.model==model)&(lr.endpoint=='Contrast')].set_index('stratum').loc[groups,'delta_median']
    ax.plot(np.arange(3),vals,color=color,marker='o',markersize=5,linewidth=1.8)
    ax.axhline(0,color='#687680',linestyle='--',linewidth=1)
    ax.set_xticks(range(3),['≤33%','33–66%','>66%'],fontsize=12,rotation=25,ha='right')
    ax.set_xlim(-.25,2.25)
    ax.set_ylim(-.004,.115)
    ax.set_yticks([0,.05,.1])
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:.2f}'))
    ax.set_title(name,fontsize=15,pad=12,fontweight='bold')
    if j: ax.tick_params(labelleft=False)
axes[1].set_ylabel('Median correlation increase\n(contrast − mean)')
# Keep the panel letter outside the enlarged y-axis title.
fig.text(.77,.12,'Phasable read percentage',ha='center',fontsize=16)
fig.text(.77,.995,'GTEx long-read',ha='center',va='top',fontsize=16)
for ax in axes: ax.spines[['top','right']].set_visible(False)
fig.subplots_adjust(left=.085,right=.985,top=.85,bottom=.30)
fig.text(.008,.93,'b',fontweight='bold',fontsize=17)
fig.text(axes[1].get_position().x0-.075,.93,'c',fontweight='bold',fontsize=17)
for ext in ['pdf','png']:fig.savefig(out/f'figure1bc_gain.{ext}',dpi=200,facecolor='white')
print('Saved contrast-only b/c in one row.')
