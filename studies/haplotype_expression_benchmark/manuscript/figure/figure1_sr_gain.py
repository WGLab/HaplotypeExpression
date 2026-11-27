"""Panel c: ratios of median SR correlations, with mean-target baseline."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter
out=Path(__file__).resolve().parent
raw=pd.read_csv(out/'figure1c_boxstats.tsv',sep='\t')
models=['alphagenome','borzoi','enformer','predixcan']
names=['AlphaGenome','Borzoi','Enformer','PrediXcan']
plt.rcParams.update({'font.family':'Arial','font.size':11,'pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(16,3.5),sharey=True)
rows=[]
for ax,cohort in zip(axes,['GTEx','MAGE']):
    d=raw[raw.stratum==cohort].pivot(index='model',columns='endpoint',values='middle').loc[models]
    assert (d.Average>0).all()
    for j,(endpoint,color) in enumerate([('Single haplotype','#629D83'),('Contrast','#D88A3D')]):
        vals=d[endpoint]/d.Average
        bars=ax.bar(np.arange(4)+(j-.5)*.3,vals,width=.28,color=color)
        ax.bar_label(bars,labels=[f'{v:.1f}' for v in vals],padding=4,fontsize=10)
        for model in models:
            rows.append(dict(cohort=cohort,model=model,endpoint=endpoint,baseline_median=d.loc[model,'Average'],target_median=d.loc[model,endpoint],fold_increase=vals.loc[model]))
    ax.axhline(1,color='#687680',linestyle='--',linewidth=1)
    ax.set_xticks(range(4),names,fontsize=11)
    ax.set_title(f'{cohort} short-read',fontsize=12,pad=12)
    ax.spines[['top','right']].set_visible(False)
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,_:f'{v:g}×'))
axes[0].set_ylabel('Median correlation fold increase')
axes[0].text(-.13,1.10,'c',transform=axes[0].transAxes,fontsize=17,fontweight='bold')
axes[0].set_ylim(0,max(r['fold_increase'] for r in rows)*1.23)
fig.subplots_adjust(left=.065,right=.985,top=.80,bottom=.18,wspace=.16)
for ext in ['pdf','png']: fig.savefig(out/f'figure1c.{ext}',dpi=200,facecolor='white')
pd.DataFrame(rows).to_csv(out/'figure1c_fold_increase.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).to_string(index=False))
