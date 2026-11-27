"""Vector schematic defining the actual sequence comparisons in Fig. 2b–d."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
F=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'Arial','font.size':10,'pdf.fonttype':42})
fig=plt.figure(figsize=(16,4.15),facecolor='white');ax=fig.add_axes([0,0,1,1]);ax.set_xlim(0,16);ax.set_ylim(0,4.15);ax.axis('off')
A='#3878B8';B='#D78C35';REF='#AEB7BF';BG='#66717B';RED='#CA3D4F';TEXT='#26333D'
def txt(x,y,t,size=10,color=TEXT,ha='left',weight='normal',va='center'):
 ax.text(x,y,t,fontsize=(size + (1.5 if weight == 'normal' else 0))*1.15,color=color,ha=ha,va=va,fontweight=weight)
def arrow(x1,y1,x2,y2,color='#75828D',lw=1.2):
 ax.add_patch(FancyArrowPatch((x1,y1),(x2,y2),arrowstyle='-|>',mutation_scale=11,linewidth=lw,color=color))
def box(x,y,w,h,fill='#F4F6F8'):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.02,rounding_size=0.10',linewidth=0,facecolor=fill))
def seq(x,y,w,kind,label='',target=False,background=True,control=False):
 color={'A':A,'B':B,'R':BG}[kind];ax.plot([x,x+w],[y,y],color=REF,lw=3,solid_capstyle='round')
 positions=([.09,.26,.61,.83] if kind=='A' else [.16,.39,.71,.94]) if background and kind!='R' else []
 if control:positions=[.67]
 for u in positions:ax.plot([x+w*u]*2,[y-.07,y+.07],color=color,lw=2.5)
 if target:ax.plot([x+w*.47]*2,[y-.11,y+.11],color=RED,lw=3)
 if label:txt(x-.12,y,label,9,ha='right')
def pair(x,y,w,kind='personal',labels=True):
 if kind=='personal':seq(x,y,w,'A','Hap A' if labels else '',True);seq(x,y-.26,w,'B','Hap B' if labels else '')
 if kind=='removed':seq(x,y,w,'A','A − target' if labels else '',False);seq(x,y-.26,w,'B','Hap B' if labels else '')
 if kind=='ref':seq(x,y,w,'R','REF + target' if labels else '',True,False);seq(x,y-.26,w,'R','REF' if labels else '',False,False)
 if kind=='control':seq(x,y,w,'R','REF + control' if labels else '',False,False,True);seq(x,y-.26,w,'R','REF' if labels else '',False,False)
 if kind=='samehap':seq(x,y,w,'A','Hap A' if labels else '',True);seq(x,y-.26,w,'A','A − target' if labels else '',False)

# Compact left-to-right input and b/c/d comparison layout.
txt(.13,3.93,'a',17,weight='bold')
for x in [3.50,5.35,10.55]:ax.plot([x,x],[.28,3.13],color='#D6DDE3',lw=.8)
# Input: target and natural haplotype backgrounds.
txt(1.23,3.03,'PIP ≥ 0.9',10,color=RED,ha='center',weight='bold')
txt(1.23,2.76,'Upregulation',10,color=RED,ha='center')
seq(.48,2.10,1.60,'A','',True);seq(.48,1.68,1.60,'B','')
txt(.48,2.34,'Hap A',10,color=A,weight='bold');txt(.48,1.42,'Hap B',10,color=B,weight='bold')
arrow(1.23,2.61,1.23,2.22,color=RED)
arrow(2.25,1.87,3.25,1.87);txt(2.75,2.18,'DNA model',10,ha='center',weight='bold')
# Two equal-height readout cells, each with the same title/content spacing.
ax.plot([3.62,5.23],[1.705,1.705],color='#D6DDE3',lw=.8)
txt(4.43,2.78,'Direction',11,ha='center',weight='bold')
txt(4.43,1.355,'Imbalance degree',11,ha='center',weight='bold')
txt(3.72,2.30,'Hap A',11,color=A,weight='bold');txt(4.36,2.30,'>',12);txt(4.58,2.30,'Hap B',11,color=B,weight='bold');txt(5.12,2.30,'?',11)
txt(4.20,1.055,'A',12,color=A,ha='center',weight='bold')
ax.plot([3.80,4.60],[.875,.875],color=TEXT,lw=.9)
txt(3.94,.655,'A',12,color=A,ha='center',weight='bold');txt(4.20,.655,'+',11,ha='center');txt(4.46,.655,'B',12,color=B,ha='center',weight='bold')
txt(4.65,.875,'− 0.5',9.5);txt(3.66,.875,'|',24,ha='center');txt(5.22,.875,'|',24,ha='center')
# c: two personal comparisons with one common reference comparison below.
txt(7.98,3.92,'Background contribution',12,ha='center',weight='bold')

txt(7.98,2.82,'Target variant with background',10,ha='center')
txt(6.55,1.48,'Single-haplotype\nbackground',10,ha='center')
txt(9.40,1.48,'Two-haplotype\nbackgrounds',10,ha='center')
pair(5.99,2.36,1.58,'samehap',False);pair(8.38,2.36,1.58,'personal',False)
ax.plot([6.78,7.98,9.17],[1.83,1.54,1.83],color='#A7B0B8',lw=.9)
txt(7.98,1.47,'vs',10,ha='center',va='top')
pair(7.19,.95,1.58,'ref',False)
txt(7.98,.28,'Target variant without background',9.5,ha='center')
# d: a single target comparison above two alternatives.
txt(13.12,3.92,'Target vs background variant effects',12,ha='center',weight='bold')

txt(13.12,2.92,'Target variant effect',10,ha='center')
pair(12.33,2.56,1.58,'ref',False)
txt(13.12,1.94,'vs',10,ha='center')
ax.plot([11.92,13.12,14.38],[1.44,1.75,1.44],color='#A7B0B8',lw=.9)
pair(11.13,1.20,1.58,'control',False);seq(13.59,1.20,1.58,'A',background=True);seq(13.59,.94,1.58,'R',background=False)
txt(11.92,.39,'Individual control\nvariant effect',9.5,ha='center')
txt(14.38,.39,'Single-haplotype\nbackground effect',9.5,ha='center')
# State explicitly that each comparison contrasts two expression contrasts.
txt(7.98,3.48,'(contrast with background\nvs target-only contrast)',11,ha='center')
txt(13.12,3.48,'(target-only contrast\nvs control/background-only contrast)',11,ha='center')
fig.savefig(F/'figure2a.pdf',bbox_inches=None)
fig.savefig(F/'figure2a.png',dpi=200,bbox_inches=None)
(F/'figure2a_caption.txt').write_text('Figure 2a. Sequence comparisons underlying panels b–d. Schematic illustrates a target ALT on Hap A with PIP>=0.9 and an expression-increasing aFC direction supported by RNA imbalance. This is an illustrative sequence configuration, not a selected real-gene result. Actual cohort uses PIP>=0.9 and phase-aware genetic/RNA support. All sequence backbones are gray. Blue/orange background-variant ticks identify Hap A/B, respectively; the red tick is the target. The matched single control is shown in dark gray. Reference has no personal background variants. Each pair of sequence lines defines a predicted expression ratio. The corresponding LFC calculations are defined in panel c/d captions. Panel c left compares the same personal hap with/without the target against REF+target/REF; c right compares full personal Hap A/Hap B against REF+target/REF. Panel d compares absolute reference-target LFC with either matched single-control absolute LFC (median over 1–5 controls in analysis) or absolute LFC of the target-removed carrier haplotype versus REF (illustrated as Hap A background versus REF). The two rows of d are separate comparisons, not sequential operations. Labels A/B are illustrative; numerical analyses retain actual phase.\n')
