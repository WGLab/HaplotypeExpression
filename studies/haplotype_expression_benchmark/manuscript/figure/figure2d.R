#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
suppressPackageStartupMessages(library(ggplot2))
a <- grep('^--file=',commandArgs(),value=TRUE)
f <- dirname(normalizePath(sub('^--file=','',a[[1]])))
r <- file.path(f,'../../runs')
t <- read.delim(gzfile(file.path(r,'matched_bgcontrols_2026-10-14/targets.tsv.gz')))
b <- read.delim(gzfile(file.path(r,'target_hap_background_2026-10-14/observations.tsv.gz')))
keys <- c('model','sample_id','gene_id','tissue','reference_query_id')
stopifnot(!anyDuplicated(t[keys]),!anyDuplicated(b[keys]))
z <- merge(t[c(keys,'ratio','win_fraction')],b[c(keys,'ratio','target_wins')],by=keys,suffixes=c('_single','_aggregate'))
stopifnot(all(table(z$model)==485))
d <- rbind(data.frame(z[keys],ratio=z$ratio_single,comparison='Individual background variants'),data.frame(z[keys],ratio=z$ratio_aggregate,comparison='Combined background variants'))
stopifnot(all(is.finite(d$ratio)),all(d$ratio>0))
d$log2_ratio <- log2(d$ratio)
d$model <- factor(d$model,c('alphagenome','borzoi','enformer'),c('AlphaGenome','Borzoi','Enformer'))
d$comparison <- factor(d$comparison,c('Individual background variants','Combined background variants'))
p <- ggplot(d,aes(comparison,log2_ratio,colour=model))+
 geom_hline(yintercept=0,linetype='dashed',colour='#68747D',linewidth=.5)+
 geom_point(position=position_jitterdodge(jitter.width=.15,dodge.width=.65,seed=20261014),alpha=.22,size=1,stroke=0)+
 geom_boxplot(aes(fill=model),position=position_dodge(width=.65),width=.5,outlier.shape=NA,alpha=.2,linewidth=.65)+
 scale_colour_manual(values=c(AlphaGenome='#3878B8',Borzoi='#7C6AA6',Enformer='#D78C35'))+
 scale_fill_manual(values=c(AlphaGenome='#3878B8',Borzoi='#7C6AA6',Enformer='#D78C35'))+
 scale_y_continuous(breaks=c(-12,-8,-4,0,4,8,12),labels=c('1/4096','1/256','1/16','1','16','256','4096'),expand=expansion(mult=c(.04,.04)))+
 labs(x=NULL,y='Predicted expression contrast magnitude\n(target / background)',title='Target vs background\nvariant effects',tag='d',colour=NULL,fill=NULL)+
 scale_x_discrete(labels=c('Individual background variants'='Matched control\nvariants','Combined background variants'='Combined background\nvariants'))+
 annotate('text',family='Arial',x=1.5,y=13,label='Target variant effect larger',size=4.8,colour='#505A63')+
 annotate('text',family='Arial',x=1.5,y=-14.5,label='Non-target variant effect larger',size=4.8,colour='#505A63')+
 theme_classic(base_size=16.2,base_family='Arial')+theme(plot.title=element_text(size=18.8,hjust=.5,margin=margin(b=12)),axis.text=element_text(colour='#303940'),axis.text.x=element_text(size=13.8),axis.title.y=element_text(size=16.2,margin=margin(r=10)),strip.background=element_rect(fill='#F0F3F5',colour=NA),strip.text=element_text(size=15.0,face='bold',margin=margin(8,0,8,0)),panel.spacing=grid::unit(1.2,'lines'),legend.position='bottom',legend.text=element_text(size=12.5),legend.key.width=grid::unit(.45,'cm'),plot.tag=element_text(size=20.0,face='bold'),plot.margin=margin(16,20,14,16))
ggsave(file.path(f,'figure2d.pdf'),p,width=6.8,height=4.8,device=arial_pdf,family='Arial')
ggsave(file.path(f,'figure2d.png'),p,width=6.8,height=4.8,dpi=240,bg='white')
s <- read.delim(file.path(r,'target_hap_background_2026-10-14/matched_summary.tsv'))
write.table(s,file.path(f,'figure2d_statistics.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
con <- gzfile(file.path(f,'figure2d_data.tsv.gz'),'wt');write.table(d,con,sep='\t',quote=FALSE,row.names=FALSE);close(con)
writeLines(c('Figure 2d. Regulatory versus background effect magnitudes.',
'Each effect magnitude is the absolute value of its predicted gene-expression log2FC. The ratio is displayed with logarithmic spacing; tick labels show actual target/background magnitude ratios. Upregulation and downregulation of equal log2FC magnitude are treated equally. The dashed line at ratio 1 indicates equal magnitudes; ratios above 1 indicate a larger regulatory effect, and ratios below 1 indicate a larger background effect.',
'Both categories share 485 single-target observations per model. Individual background: denominator is the median absolute log2FC of 1–5 matched control variants introduced individually on reference. Combined background: denominator is the absolute log2FC of the target-bearing personal haplotype after reverting the target ALT to REF, versus the all-reference sequence. Only the carrier hap is used; the partner hap is not part of this comparison. Numerator and denominator share the reference baseline. This is one target versus multiple background variants, not a matched single-variant selectivity test. Target magnitude comes from the reference single-target prediction.',
'Individual comparisons use internally matched GPU values; combined comparisons use internally matched CPU values. No cross-device subtraction or division. All finite positive ratios are displayed; no trimming or ratio pseudocount. Boxes show median/IQR with 1.5-IQR whiskers on the plotted log scale. Background dominance is a model prediction, not proof that all remaining variants are nonfunctional.',
'Reproduce: Rscript manuscript/figure/figure2d.R. The signed FC-ratio experiment is superseded; do not run prepare_fig2d_fc_ratio.py to regenerate the current panel.'),file.path(f,'figure2d_caption.txt'))
