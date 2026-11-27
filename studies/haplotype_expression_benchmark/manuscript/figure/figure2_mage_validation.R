#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
suppressPackageStartupMessages({library(ggplot2);library(patchwork)})
f <- dirname(normalizePath(sub('^--file=', '', grep('^--file=', commandArgs(), value=TRUE)[1])))
r <- file.path(f,'../../runs/mage_genetic_validation_2026-10-16')
stopifnot(file.exists(file.path(r,'distance_tests.tsv')))
tests <- read.delim(file.path(r,'distance_tests.tsv'))
write.table(tests,file.path(f,'figure2_mage_statistics.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
d <- read.delim(file.path(r,'direction_summary.tsv'))
d$stratum <- d$distance_group; d$ci_low <- d$low; d$ci_high <- d$high
stopifnot(nrow(d)==8,all(is.finite(d$accuracy)))
write.table(d,file.path(f,'figure2_mage_validation_accuracy.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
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
 labs(x=NULL,y='Haplotype direction\nprediction accuracy',fill=NULL,tag='e',title='MAGE')+
 guides(fill=guide_legend(nrow=1))+
 theme_classic(base_size=15.0,base_family='Arial')+
 theme(legend.position='bottom',legend.text=element_text(size=13.8),
       axis.text=element_text(colour='#303940'),axis.text.x=element_text(size=13.8),
       axis.title.y=element_text(size=16.2),plot.tag=element_text(size=20.0,face='bold'),
       plot.margin=margin(15,18,12,15))
z <- read.delim(gzfile(file.path(r,'selected_observations.tsv.gz')))
m <- do.call(rbind,lapply(c('alphagenome','borzoi','enformer','SR'),function(model) {
 value <- if(model=='SR') z$measured_magnitude else abs(z[[paste0(model,'_prediction_H1')]]/(z[[paste0(model,'_prediction_H1')]]+z[[paste0(model,'_prediction_H2')]])-.5)
 data.frame(distance_stratum=z$distance_group,source=model,imbalance=value)
}))
m <- m[m$distance_stratum %in% c('Proximal','Distal'),]
m$stratum <- factor(m$distance_stratum,c('Proximal','Distal'))
m$source <- factor(m$source,c('alphagenome','borzoi','enformer','SR'),
                  c('AlphaGenome','Borzoi','Enformer','Short-read'))
stopifnot(nrow(m)==4*sum(unique(d$n)),all(is.finite(m$imbalance)),all(m$imbalance>=0 & m$imbalance<=.5))
con <- gzfile(file.path(f,'figure2_mage_validation_imbalance.tsv.gz'),'wt')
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
 c('alphagenome','borzoi','enformer','SR'),.525,.008,.015)
combined <- (p+q)+plot_layout(widths=c(1,1.2),guides='collect') &
 theme(legend.position='bottom',legend.text=element_text(size=13.8))
ggsave(file.path(f,'figure2_mage_validation.pdf'),combined,width=12.5,height=4.6,device=arial_pdf,family='Arial')
ggsave(file.path(f,'figure2_mage_validation.png'),combined,width=12.5,height=4.6,dpi=240,bg='white')
writeLines(c('Figure 2e. MAGE validation of proximal/distal variant effect prediction.',
'Common four-model set: 6,639 proximal and 1,322 distal observations; 100 mixed observations excluded. MAGE own SuSiE PIP>=0.9 and phase-oriented aFCn direction, RNA depth>=20 and imbalance>=0.1 consistent with genetic direction. Same model input-window restriction as GTEx.',
'Direction bars: observation-weighted accuracy with ties scoring half; 95% donor-bootstrap intervals (2,000 draws). Magnitude: raw haplotype imbalance boxplots with medians/IQR and 1.5-IQR whiskers; outliers shown. PrediXcan signed scores are omitted from magnitude.',
'Stars: two-sided null-centered donor-cluster bootstrap, 20,000 shared draws; BH across eight comparisons within MAGE. Conditional on observed genes. See figure2_mage_statistics.tsv.'),file.path(f,'figure2_mage_validation_caption.txt'))
