"""Minimal haplotype / variance schematic; assumptions live in the caption."""
from pathlib import Path
import os
os.environ.setdefault('MPLCONFIGDIR', '/tmp/hapbench_mplconfig')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyArrowPatch, Rectangle, FancyBboxPatch

OUT = Path(__file__).resolve().parent
TEXT_SCALE = 1.12
plt.rcParams.update({'font.family':'Arial','pdf.fonttype':42,
                     'ps.fonttype':42,'mathtext.fontset':'custom','mathtext.rm':'Arial','mathtext.it':'Arial:italic','mathtext.bf':'Arial:bold'})
C = dict(ink='#303940',cis='#7562A8',shared='#B37A24',noise='#8A959E',
         average='#387CA3',single='#629D83',contrast='#D88A3D',line='#78858F')
fig,ax=plt.subplots(figsize=(14,2.7))
fig.subplots_adjust(left=.025,right=.975,top=.975,bottom=.025)
ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')

def txt(x,y,s,size=16,color=None,ha='center',weight='normal'):
    return ax.text(x,y,s,fontsize=size*TEXT_SCALE,color=color or C['ink'],ha=ha,va='center',
                   weight=weight,transform=ax.transAxes)

def equation(x,y,parts,size=20):
    artists=[txt(0,y,s,size,c,ha='left') for s,c in parts]
    fig.canvas.draw();renderer=fig.canvas.get_renderer()
    widths=[a.get_window_extent(renderer).width/ax.bbox.width for a in artists]
    left=x-sum(widths)/2
    for a,w in zip(artists,widths):
        a.set_position((left,y));left+=w
    return sum(widths)

fig.text(.008,.95,'a',fontsize=14.875*TEXT_SCALE,fontweight='bold',ha='left',va='top',color='black')
# Donor on the left; all three measures share the right-hand comparison area.
ax.add_patch(FancyBboxPatch((.035,.09),.435,.84,
    boxstyle='round,pad=.012,rounding_size=.018',facecolor='#FCF9F2',
    edgecolor='#E9DDC5',linewidth=1,transform=ax.transAxes))
txt(.135,.86,r'DNA of donor $i$',12,C['shared'])
txt(.345,.86,'Haplotype-resolved gene expression',12)
for x,label,col in [(.046,'Cis effect',C['cis']),(.14,'Individual baseline',C['shared']),(.31,'Measurement noise',C['noise'])]:
    ax.scatter([x],[.22],s=38,color=col,marker='s')
    txt(x+.012,.22,label,12.5,col,ha='left')
# Same gene and variant position on both haplotypes; RNA abundance is schematic.
for h,y,base,n_rna in [(1,.63,'A',3),(2,.39,'G',1)]:
    txt(.047,y,rf'$H_{h}$',14,ha='left')
    ax.plot([.078,.205],[y,y],color=C['line'],lw=2,solid_capstyle='round')
    x=.098
    ax.add_patch(Rectangle((x-.003,y-.029),.006,.058,color=C['cis'],zorder=3))
    txt(x,y+.065,base,10,C['cis'])
    ax.add_patch(Rectangle((.14,y-.036),.06,.072,facecolor='#E3E8EC',
                           edgecolor=C['line'],linewidth=1,zorder=3))
    txt(.17,y,'Gene',9,C['ink'])
    # Wavy RNA molecules above the gene: three versus one, not a fitted ratio.
    rx=np.linspace(.145,.195,120)
    for j in range(n_rna):
        ry=y+.075+j*.035+.009*np.sin(np.linspace(0,5*np.pi,len(rx)))
        ax.plot(rx,ry,color=C['cis'],lw=1.3,solid_capstyle='round')
    if h==1:
        txt(.207,y+.11,'RNA',8.5,C['cis'],ha='left')
    ax.add_patch(FancyArrowPatch((.218,y),(.245,y),arrowstyle='-|>',mutation_scale=11,
        color='#A6AFB6',linewidth=1.2))
    equation(.345,y,[(rf'$C_{{i{h}}}$',C['cis']),(r'$+$',C['ink']),
        (r'$U_i$',C['shared']),(r'$+$',C['ink']),
        (rf'$\epsilon_{{i{h}}}$',C['noise'])],15)
for x in [.675,.835]:
    ax.plot([x,x],[.17,.86],color='#DFE4E8',lw=1)
for x,title,col,definition in [(.594,'Haplotype\nmean',C['average'],r'$(H_1+H_2)/2$'),
    (.755,'Single\nhaplotype',C['single'],r'$H_1\ \mathrm{or}\ H_2$'),
    (.916,'Haplotype\ncontrast',C['contrast'],r'$\log_2(H_1/H_2)$')]:
    txt(x,.77,title,13,col,weight='bold')
    txt(x,.59,definition,18)
    ax.plot([x-.073,x+.073],[.50,.50],color='#DFE4E8',lw=1)
ax.text(.505,.315,'Signal / noise',fontsize=11*TEXT_SCALE,color=C['ink'],
        ha='center',va='center',rotation=90,transform=ax.transAxes)
for x,mult in [(.594,'2'),(.755,''),(.916,None)]:
    numerator=txt(x,.395,r'$\sigma_C^2$',20,C['cis'])
    parts=([(rf'${mult}\sigma_U^2$',C['shared']),(r'$\ +\ $',C['ink'])]
           if mult is not None else [])
    denominator_width=equation(x,.225,parts+[(r'$\sigma_\epsilon^2$',C['noise'])],20)
    numerator_width=numerator.get_window_extent(fig.canvas.get_renderer()).width/ax.bbox.width
    half_width=max(numerator_width,denominator_width)/2+.003
    ax.plot([x-half_width,x+half_width],[.315,.315],color=C['ink'],lw=1)
fig.savefig(OUT/'figure1a.pdf',facecolor='white')
fig.savefig(OUT/'figure1a.png',dpi=250,facecolor='white')
plt.close(fig)
(OUT/'figure1a_caption.txt').write_text(
    'Figure 1A. Haplotype pairing separates cis variation from shared donor background. '
    'Each haplotype carries one illustrated allele at the same variant position upstream of the same gene. '
    'Wavy lines represent RNA molecules; their different numbers indicate schematic expression differences, not a measured ratio. '
    'For donor i (index suppressed on H), H1/H2 denote haplotype expression, not sequence strings. '
    'The donor expression decompositions denote baseline-removed log expression log2(H_h) - mu '
    '= C_ih + U_i + epsilon_ih for a fixed gene and tissue. The fixed gene–tissue '
    'baseline mu is omitted in the figure because it contributes no within-gene/tissue variance. '
    'C_ih is the haplotype cis effect, U_i the individual baseline '
    '(trans/environmental contributions shared by both haplotypes, not cis background DNA variants), and epsilon_ih '
    'measurement noise (finite-read sampling, mapping and haplotype assignment error), also absorbing unshared stochastic residual variation in this schematic. One random hap is selected per donor for H; selection is '
    'shared across genes/tissues/models/platforms within each draw. Average and single-hap '
    'operations are shown before the analysis log transformation; contrast is the log fold change. '
    'The displayed SNR '
    'formulas assume equal haplotype cis variances, zero covariance between the two cis '
    'contributions, independent equal-variance haplotype residuals, and independence of cis, '
    'shared background and residual terms. mu is constant and therefore contributes no '
    'within-gene/tissue variance. For average, log2((H1+H2)/2) is approximated by '
    '(log2(H1)+log2(H2))/2 to first order around balanced haplotypes. This gives schematic '
    'SNRs sigma_C^2/(2*sigma_U^2+sigma_epsilon^2), '
    'sigma_C^2/(sigma_U^2+sigma_epsilon^2), and sigma_C^2/sigma_epsilon^2. '
    'These are illustrative assumptions, not estimated variance components or exact '
    'identities for the empirical endpoints. Shared U cancels from the ideal log ratio; '
    'residual noise remains. Actual RNA analysis uses log2(1+total_CPM/2), '
    'log2(1+allocated_hap_CPM), and log2((n_H1+0.5)/(n_H2+0.5)); pseudocounts are '
    'omitted in the schematic for clarity. PrediXcan retains signed score averages and '
    'differences rather than RNA fold changes. Label SNR alone does not establish model accuracy.\n')
print('Saved figure1a PDF, PNG and caption.')
