"""Overall empirical distribution of per-gene R and Q=R_SR/R_LR."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from .tables import new_output, provenance


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--ratios',type=Path,required=True)
    p.add_argument('--model',default='predixcan')
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args();out=new_output(a.out)
    x=pd.read_csv(a.ratios,sep='\t');x=x[x.stratum.eq('all')&x.model.eq(a.model)].copy()
    if x.empty or x.gene_id.duplicated().any():raise ValueError('Expected unique overall genes for one model')
    x['Q_SR_over_LR']=x.sr_ratio_A2_over_D2/x.lr_ratio_A2_over_D2.where(x.lr_ratio_A2_over_D2.ne(0))
    x['log2_Q_SR_over_LR']=-x.paired_log2_ratio_lr_over_sr
    x.to_csv(out/'overall_gene_ratios.tsv',sep='\t',index=False)
    columns={'R_LR':'lr_ratio_A2_over_D2','R_SR':'sr_ratio_A2_over_D2','Q_SR_over_LR':'Q_SR_over_LR'}
    records=[]
    subsets={'all':x,'all_four_positive':x[x.lr_both_positive & x.sr_both_positive],
             'dimensions_ge5':x[x.n_within_group_dimensions>=5],
             'dimensions_ge10':x[x.n_within_group_dimensions>=10]}
    for subset,rows in subsets.items():
        for name,col in columns.items():
            v=rows[col];v=v[np.isfinite(v)]
            records.append(dict(subset=subset,quantity=name,n_finite=len(v),
                **{f'q{int(q*100):02d}':v.quantile(q) for q in [.05,.1,.25,.5,.75,.9,.95]},
                fraction_gt1=(v>1).mean(),fraction_lt1=(v<1).mean()))
    s=pd.DataFrame(records);s.to_csv(out/'distribution_summary.tsv',sep='\t',index=False)
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1100" height="510">',
         '<rect width="100%" height="100%" fill="white"/>',
         '<style>text{font:14px Arial;fill:#243447}</style>',
         '<text x="30" y="30">Per-gene ratio distributions: '+a.model+'</text>',
         '<text x="30" y="54">Empirical CDF; signed correlations retained in tables; logarithmic x-axis</text>']
    for panel,items,title in [(0,[('R_LR','#2277aa'),('R_SR','#dd7733')],'R = r_average² / r_contrast²'),
                              (1,[('Q_SR_over_LR','#338855')],'Q = R_SR / R_LR')]:
        x0=70+panel*530;y0=110;w=450;h=280
        svg.append(f'<text x="{x0}" y="90">{title}</text>')
        svg.append(f'<rect x="{x0}" y="{y0}" width="{w}" height="{h}" fill="#fafbfc" stroke="#bbc5cc"/>')
        for v in [-10,-5,0,5,10]:
            xx=x0+(v+10)/20*w
            svg.append(f'<path d="M {xx} {y0} V {y0+h}" stroke="#dddddd"/>')
            svg.append(f'<text x="{xx-12}" y="{y0+h+24}">2^{v}</text>')
        for fraction in [0,.25,.5,.75,1]:
            yy=y0+(1-fraction)*h
            svg.append(f'<text x="{x0-38}" y="{yy+5}">{fraction:.2f}</text>')
        for j,(name,color) in enumerate(items):
            vals=x[columns[name]];vals=np.sort(np.log2(vals[np.isfinite(vals)&(vals>0)]))
            indices=np.flatnonzero((vals>=-10)&(vals<=10))
            if len(indices)>2000:indices=indices[np.linspace(0,len(indices)-1,2000).astype(int)]
            coords=[f'{x0+(vals[i]+10)/20*w:.2f},{y0+(1-(i+1)/len(vals))*h:.2f}' for i in indices]
            svg.append(f'<polyline points="{" ".join(coords)}" stroke="{color}" fill="none" stroke-width="2"/>')
            svg.append(f'<text x="{x0}" y="{445+j*23}" style="fill:{color}">{name}: n={len(vals)}; outside x-range={int(((vals < -10)|(vals > 10)).sum())}</text>')
    svg.append('</svg>');(out/'ratio_cdf.svg').write_text('\n'.join(svg))
    provenance(out,[a.ratios],dict(model=a.model,stratum='all',Q='R_SR/R_LR',cdf_display_log2_range=[-10,10]),dict(genes=len(x)))
    print(s[s.subset.eq('all')].to_string(index=False))


if __name__=='__main__':main()
