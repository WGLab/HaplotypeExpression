#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
suppressPackageStartupMessages(library(ggplot2))
a <- grep('^--file=',commandArgs(),value=TRUE)
f <- dirname(normalizePath(sub('^--file=','',a[[1]])))
d <- read.delim(file.path(f,'figure2e_data.tsv'))
d$model <- factor(d$model,c('alphagenome','borzoi','enformer'),c('AlphaGenome','Borzoi','Enformer'))
d$platform <- factor(d$platform,c('SR','LR'),c('SR measurement','LR measurement'))
d$arm <- factor(d$arm,c('Background only','Target only','Target + background'))
p <- ggplot(d,aes(model,r,colour=arm))+
 geom_errorbar(aes(ymin=low,ymax=high),position=position_dodge(width=.58),width=.10,linewidth=.55)+
 geom_point(position=position_dodge(width=.58),size=2.4)+
 facet_grid(.~platform)+
 scale_colour_manual(values=c('Target + background'='#3878B8','Background only'='#8B9298','Target only'='#D78C35'))+
 scale_y_continuous(limits=c(-.1,.45),breaks=seq(-.1,.4,.1))+
 labs(x=NULL,y='Predicted-measured haplotype\ncontrast correlation',colour='Input sequence',tag='f')+
 theme_classic(base_size=15.0,base_family='Arial')+theme(axis.text=element_text(colour='#303940'),axis.text.x=element_text(size=11.2,angle=30,hjust=1),strip.background=element_blank(),strip.text=element_text(size=17.5),legend.position='bottom',legend.text=element_text(size=12.5),plot.tag=element_text(size=20.0,face='bold'),plot.margin=margin(16,16,12,12))+guides(colour=guide_legend(ncol=1,title.position="top",title.hjust=0))
ggsave(file.path(f,'figure2e.pdf'),p,width=5.6,height=4.6,device=arial_pdf,family='Arial')
ggsave(file.path(f,'figure2e.png'),p,width=5.6,height=4.6,dpi=200,bg='white')
writeLines(c('Figure 2f. Correlation with measured haplotype contrast for target + background, background only and target only.',
'All three arms use identical 485 sample-gene observations (271 genes, 40 donors), matching panel d, per model and RNA platform, retaining WGS H1/H2 orientation. Target + background is full personal H1/H2. Background only reverts the high-PIP target ALT to REF while retaining all personal background variants. Target only retains that target on its original haplotype in reference sequence. Pearson correlations pool signed log2FC across selected observations, not per-gene correlations or gene-tissue-centered values. Observed log2FC uses (H1+0.5)/(H2+0.5). Error bars: 95% percentile intervals from 2,000 paired gene-cluster bootstrap draws. The cohort was selected for genetic/RNA support; correlations do not represent all expressed genes. Overlapping individual intervals are not a paired significance test; paired differences are provided in figure2e_paired_differences.tsv. Full versus background-only differences have positive 95% intervals for Enformer on both platforms; the other intervals include zero. Full versus target-only intervals include zero in all six comparisons.'),file.path(f,'figure2e_caption.txt'))
