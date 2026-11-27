#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
a <- grep('^--file=',commandArgs(),value=TRUE)
f <- dirname(normalizePath(sub('^--file=','',a[[1]])))
d <- read.delim(gzfile(file.path(f,'../../runs/background_2x2_2026-10-14/paired_2x2.tsv.gz')))
stopifnot(all(d$n_edited_snvs==1),all(is.finite(d$E_ref)),all(is.finite(d$D11)))
# Both differences retain actual H1/H2 orientation; neither is absolute-valued.
d$variant_effect_change <- d$E_bg-d$E_ref
d$imbalance_change <- d$D11-d$E_ref
mods <- c('alphagenome','borzoi','enformer'); labels <- c('AlphaGenome','Borzoi','Enformer')
colors <- c(AlphaGenome='#3878B8',Borzoi='#7C6AA6',Enformer='#D78C35')
d$model <- factor(d$model,mods,labels)
make_plot <- function(column,title,tag) {
 ggplot(d,aes(x=model,y=.data[[column]],colour=model,fill=model))+
 geom_hline(yintercept=0,linetype='dashed',colour='#68747D',linewidth=.45)+
 geom_point(position=position_jitter(width=.14,height=0,seed=20261014),size=.9,alpha=.18,stroke=0)+
 geom_boxplot(position=position_dodge(width=.65),width=.5,outlier.shape=NA,alpha=.18,linewidth=.6)+
 scale_colour_manual(values=colors)+scale_fill_manual(values=colors)+
 scale_x_discrete(labels=c('Variant contribution'='Same-background\ncomparison','Haplotype imbalance'='Between-haplotype\ncomparison'))+
 coord_cartesian(ylim=c(-.15,.15))+
 labs(x=NULL,y=expression(paste('Change in log'[2],'FC')),title=title,tag=tag)+
 theme_classic(base_size=15.0,base_family='Arial')+theme(axis.text=element_text(colour='#303940'),axis.text.x=element_text(size=13.8),axis.title.y=element_text(size=15.0),plot.title=element_text(size=16.2,hjust=.5),legend.position='bottom',legend.text=element_text(size=12.5),legend.key.width=grid::unit(.45,'cm'),
       plot.tag=element_text(size=20.0,face='bold'),plot.margin=margin(15,18,14,14))
}
long <- rbind(
 data.frame(model=d$model,change=d$variant_effect_change,measure='Variant contribution'),
 data.frame(model=d$model,change=d$imbalance_change,measure='Haplotype imbalance'))
long$measure <- factor(long$measure,c('Variant contribution','Haplotype imbalance'))
p <- ggplot(long,aes(measure,change,fill=model,colour=model))+
 geom_hline(yintercept=0,linetype='dashed',colour='#68747D',linewidth=.45)+
 geom_point(position=position_jitterdodge(jitter.width=.13,dodge.width=.65,seed=20261014),size=.7,alpha=.15,stroke=0)+
 geom_boxplot(position=position_dodge(width=.65),width=.5,outlier.shape=NA,alpha=.25,linewidth=.6)+
 scale_fill_manual(values=colors)+
 scale_colour_manual(values=colors)+
 scale_y_continuous(breaks=seq(-3,3)*.05,labels=function(x) sprintf("%.2f",x))+
 scale_x_discrete(labels=c('Variant contribution'='Same-background\ncomparison','Haplotype imbalance'='Between-haplotype\ncomparison'))+
 coord_cartesian(ylim=c(-.15,.15))+
 labs(x=NULL,y=expression(atop('Change in predicted',paste('expression contrast (log'[2],'FC)'))),
      title='Background contribution',fill=NULL,colour=NULL,tag='c')+
 annotate('text',family='Arial',x=1.5,y=.135,label='Higher effect with BG',size=4.8,colour='#505A63')+
 annotate('text',family='Arial',x=1.5,y=-.135,label='Higher effect without BG',size=4.8,colour='#505A63')+
 theme_classic(base_size=16.2,base_family='Arial')+
 theme(axis.text=element_text(colour='#303940'),axis.text.x=element_text(size=13.8),
       axis.title.y=element_text(size=16.2,margin=margin(r=10)),
       strip.background=element_rect(fill='#F0F3F5',colour=NA),
       strip.text=element_text(size=16.2,face='bold',margin=margin(8,0,8,0)),
       panel.spacing=grid::unit(1.2,'lines'),
       plot.title=element_text(size=18.8,hjust=.5,margin=margin(b=12)),
       legend.position='bottom',legend.text=element_text(size=12.5),legend.key.width=grid::unit(.45,'cm'),
       plot.tag=element_text(size=20.0,face='bold'),plot.margin=margin(16,20,14,16))
ggsave(file.path(f,'figure2_background_differences.pdf'),p,width=6.8,height=4.8,device=arial_pdf,family='Arial')
ggsave(file.path(f,'figure2_background_differences.png'),p,width=6.8,height=4.8,dpi=240,bg='white')
rows <- list()
for(m in labels)for(col in c('variant_effect_change','imbalance_change')) {
 x <- d[d$model==m,col]
 rows[[length(rows)+1]]<-data.frame(model=m,metric=col,n=length(x),median=median(x),q25=quantile(x,.25),q75=quantile(x,.75),median_absolute_change=median(abs(x)),q95_absolute_change=quantile(abs(x),.95),min=min(x),max=max(x))
}
s <- do.call(rbind,rows);write.table(s,file.path(f,'figure2_background_differences_statistics.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
c <- gzfile(file.path(f,'figure2_background_differences_data.tsv.gz'),'wt');write.table(d,c,sep='\t',quote=FALSE,row.names=FALSE);close(c)
writeLines(c('Background effects on target-variant contribution and final haplotype imbalance.',
'X-axis categories distinguish same-background comparison (target-bearing hap with versus without the target) from between-haplotype comparison (full personal H1 versus H2). The shared reference comparison is REF+variant versus REF. Plotted values are log2 ratios of fold changes relative to that reference comparison, not raw fold changes. Numeric values retain original H1/H2 phase orientation, including targets on H2.',
'Same-background comparison: target contribution on personal background minus target contribution on reference background (E_bg-E_ref). Personal contribution is full personal H1/H2 log2FC minus target-removed personal H1/H2 log2FC. Reference contribution compares reference+target with reference, oriented to actual phase.',
'Between-haplotype comparison: full personal H1/H2 log2FC minus target-only reference H1/H2 log2FC (D11-E_ref). This retains the difference between the two personal backgrounds as well as any change in the target increment. It is not the target-removed background contrast alone.',
'Both groups show signed differences in the same log2FC units; positive means a shift towards H1. H1/H2 labels are arbitrary, so centering around zero alone is not evidence of stability or randomness. Compare spreads and absolute-change summaries. The two categories share a linear y-axis zoomed to -0.15 to 0.15 log2FC. Points outside this display range are not shown. All observations remain in boxplot calculations and exported data; no data trimming is performed. Models are color/dodge groups. Higher effect annotations refer to numerically higher signed phase-oriented LFC with versus without background, not greater absolute effect magnitude.',
'944 single-target gene/donor/tissue observations per model (472 genes, 40 donors), same matched CPU route as original Figure 2c. Boxes: median/IQR; whiskers: most extreme points within 1.5 IQR. Jitter horizontal only. No significance test of mean zero because signed cancellation under arbitrary phase is not the biological question. In the same-background comparison, shared background contributions are controlled by subtraction; in the between-haplotype comparison, the two distinct backgrounds remain. A stable target increment does not imply background-insensitive haplotype imbalance. These calculations do not localize cancellation to the tissue head or establish limited biological/model SNV interactions. No biological-background randomness or prediction accuracy claim follows from these distributions alone.',
'Reproduce: Rscript manuscript/figure/figure2_background_differences.R.'),file.path(f,'figure2_background_differences_caption.txt'))
print(s)
