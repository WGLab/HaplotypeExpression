#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
f <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])))
r <- file.path(f,'../../runs/genetic_direction_heldout_2026-10-14')
stopifnot(system2('python3',shQuote(file.path(f,'../../scripts/test_fig2b_distance.py'))) == 0)
tests <- read.delim(file.path(r,'distance_tests.tsv'))
write.table(tests,file.path(f,'figure2b_statistics.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
d <- read.delim(file.path(r,'distance_summary.tsv'))
stopifnot(nrow(d)==16,all(d$n[d$stratum=='Overall']==967),all(is.finite(d$accuracy)))
write.table(d,file.path(f,'figure2_genetic_validation_accuracy.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
d <- d[d$stratum %in% c('Proximal','Distal'),]
d$model <- factor(d$model,c('alphagenome','borzoi','enformer','predixcan'),c('AlphaGenome','Borzoi','Enformer','PrediXcan'))
d$stratum <- factor(d$stratum,c('Proximal','Distal'))
fill_scale <- function() scale_fill_manual(values=c(Proximal='#397BB5',Distal='#DB9044'),
 labels=c('Proximal (<=20 kb)','Distal (>20 kb)'))
p <- ggplot(d,aes(model,accuracy,fill=stratum))+
 geom_col(position=position_dodge(.66),width=.52)+
 geom_errorbar(aes(ymin=ci_low,ymax=ci_high),position=position_dodge(.66),width=.09,linewidth=.4)+
 geom_hline(yintercept=.5,linetype='dashed',colour='#7B858D',linewidth=.4)+
 scale_y_continuous(limits=c(0,1),breaks=seq(0,1,.25),labels=function(x)paste0(100*x,'%'),expand=expansion(mult=c(0,.025)))+
 fill_scale()+
 labs(x=NULL,y='Haplotype direction\nprediction accuracy',fill=NULL,tag='b',title='GTEx')+
 guides(fill=guide_legend(nrow=1))+
 theme_classic(base_size=15.0,base_family='Arial')+
 theme(legend.position='bottom',legend.text=element_text(size=13.8),
       axis.text=element_text(colour='#303940'),axis.text.x=element_text(size=13.8),
       axis.title.y=element_text(size=16.2),plot.tag=element_text(size=20.0,face='bold'),
       plot.margin=margin(15,18,12,15))
m <- read.delim(gzfile(file.path(r,'imbalance_rows.tsv.gz')))
m <- m[m$distance_stratum %in% c('Proximal','Distal'),]
m$stratum <- factor(m$distance_stratum,c('Proximal','Distal'))
m$source <- factor(m$source,c('alphagenome','borzoi','enformer','SR','LR'),
                  c('AlphaGenome','Borzoi','Enformer','Short-read','Long-read'))
stopifnot(nrow(m)==5*sum(unique(d$n)),all(is.finite(m$imbalance)),all(m$imbalance>=0 & m$imbalance<=.5))
con <- gzfile(file.path(f,'figure2_genetic_validation_imbalance.tsv.gz'),'wt')
write.table(m,con,sep='\t',quote=FALSE,row.names=FALSE)
close(con)
q <- ggplot(m,aes(source,imbalance,fill=stratum))+
 geom_boxplot(position=position_dodge(.66),width=.52,outlier.size=.55,outlier.alpha=.25,linewidth=.35,show.legend=FALSE)+
 fill_scale()+
 scale_y_continuous(limits=c(0,.56),breaks=seq(0,.5,.1),expand=expansion(mult=c(.01,.025)))+
 labs(x=NULL,y=expression(paste('Haplotype imbalance (',abs(p-0.5),')')),fill=NULL)+
 guides(fill=guide_legend(nrow=1))+
 theme_classic(base_size=15.0,base_family='Arial')+
 theme(axis.text=element_text(colour='#303940'),axis.text.x=element_text(size=12.5),
       axis.title.y=element_text(size=16.2),legend.text=element_text(size=13.8),
       plot.margin=margin(15,18,12,15))
# One proximal-versus-distal comparison per source; shared donor bootstrap.
annotate_tests <- function(plot, t, source_order, y, tick, offset) {
 t$x <- match(t$source,source_order)
 t$y <- y
 plot + geom_segment(data=t,aes(x=x-.165,xend=x+.165,y=y,yend=y),inherit.aes=FALSE,linewidth=.35) +
  geom_segment(data=t,aes(x=x-.165,xend=x-.165,y=y-tick,yend=y),inherit.aes=FALSE,linewidth=.35) +
  geom_segment(data=t,aes(x=x+.165,xend=x+.165,y=y-tick,yend=y),inherit.aes=FALSE,linewidth=.35) +
  geom_text(family='Arial',data=t,aes(x=x,y=y+offset,label=stars),inherit.aes=FALSE,size=4.1)
}
p <- annotate_tests(p,tests[tests$endpoint=='direction_accuracy',],
 c('alphagenome','borzoi','enformer','predixcan'),.93,.015,.025)
q <- q + coord_cartesian(ylim=c(0,.56))
q <- annotate_tests(q,tests[tests$endpoint=='imbalance_magnitude',],
 c('alphagenome','borzoi','enformer','SR','LR'),.525,.008,.015)
combined <- (p+q)+plot_layout(widths=c(1,1.2),guides='collect') &
 theme(legend.position='bottom',legend.text=element_text(size=13.8))
ggsave(file.path(f,'figure2_genetic_validation.pdf'),combined,width=12.5,height=4.6,device=arial_pdf,family='Arial')
ggsave(file.path(f,'figure2_genetic_validation.png'),combined,width=12.5,height=4.6,dpi=240,bg='white')
writeLines(c(
'Figure 2b. Haplotype direction prediction accuracy in the genetics/RNA-supported union.',
'Frozen high-PIP gene/tissue variants must be phased heterozygotes with consistent genetic direction, inside every DNA model input window. LR or SR validation requires informative depth >=20, raw |H1 fraction-0.5|>=0.1 and direction agreement with genetic expectation. Model scores do not select observations.',
'Of 970 frozen observations, 3 have incomplete held-out linear predictions and are excluded from ALL four models, leaving 967 observations, 480 genes, 40 donors. PrediXcan-style elastic net is retrained with all 46 roster donors excluded globally from every tissue; it is not the original public PredictDB model.',
'Both panels display only proximal (768 observations; all target variants <=20 kb from TSS) and distal (194 observations; all target variants >20 kb). Five mixed observations are omitted from both panels. Overall results remain in source tables. Gene counts overlap across distance strata.',
'Predicted direction is compared with phased genetic expectation. Exact prediction ties score 0.5 and remain in the denominator. PrediXcan has 167 zero-model observations and 230 total contrast ties; nonzero models may also yield tied donor hap scores. Strict accuracy counting ties wrong and tie counts are retained in source data.',
'Error bars: 95% percentile intervals from 2000 globally shared donor-cluster bootstrap draws, seed 20261013; conditional on selected genes. Dashed line: 50%.',
'Stars compare proximal versus distal accuracy (left) or median imbalance (right). Approximate two-sided null-centered donor-cluster bootstrap tests use 20,000 shared resamples, seed 20261016; BH adjustment across all nine comparisons. * adjusted P<0.05, ** <0.01, *** <0.001, **** <0.0001; ns otherwise. Tests are conditional on selected genes. Full differences, confidence intervals and P values: figure2b_statistics.tsv.',
'Right: absolute deviation of raw H1/(H1+H2) from 0.5, with no pseudocount or centering. All five sources use exactly the same observations as the direction panel within each stratum. DNA proportions use raw nonnegative haplotype readouts, verified against frozen contrasts; SR/LR use raw assigned counts. PrediXcan signed genetic scores have no corresponding proportion and are omitted. Boxes show medians/IQR with 1.5-IQR whiskers; outliers are displayed.',
'Model readout proportions are not calibrated RNA molecule fractions (Enformer uses CAGE, others RNA readouts). This cohort was selected for measured imbalance in at least one platform; distribution differences do not by themselves establish population-wide underestimation or measurement accuracy.',
'Raw DNA predictions remain the frozen original full-haplotype scores; ablation success does not select this cohort. All four models use identical observations within each stratum. This is genetic/RNA-supported validation within GTEx, not an independent-cohort replication.',
'Source: runs/genetic_direction_heldout_2026-10-14. Existing supplementary public-weight figures are historical and were not regenerated by this script.'
),file.path(f,'figure2_genetic_validation_caption.txt'))
cat('Updated Fig2b with held-out linear baseline.\n')
