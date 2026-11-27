#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(cowplot)})
arg <- grep('^--file=',commandArgs(),value=TRUE)
figure_dir <- dirname(normalizePath(sub('^--file=','',arg[[1]])))
study_dir <- normalizePath(file.path(figure_dir,'..','..'))
run <- file.path(study_dir,'runs/mage_imbalance_direction_2026-10-16')
a <- read.delim(file.path(run,'amplitude_summary.tsv'))
den <- read.delim(file.path(run,'amplitude_density.tsv'))
d <- read.delim(file.path(run,'direction_summary.tsv'))
mods <- c('alphagenome','borzoi','enformer','predixcan')
labels <- c('AlphaGenome','Borzoi','Enformer','PrediXcan')
colors <- c(alphagenome='#3878B8',borzoi='#7C6AA6',enformer='#D78C35',predixcan='#239283',measured='#5BA5AB')
order_a <- c(mods[1:3],'measured')
a$x <- match(a$source,order_a)
poly <- do.call(rbind,lapply(order_a,function(s) {
 v <- den[den$source==s,];i <- match(s,order_a)
 data.frame(source=s,x=c(i-.32*v$scaled_density,rev(i+.32*v$scaled_density)),
            y=c(v$imbalance,rev(v$imbalance)))
}))
base_theme <- theme_classic(base_size=11)+theme(axis.line=element_line(linewidth=.35),
 axis.ticks=element_line(linewidth=.35),plot.margin=margin(10,14,10,10),
 plot.title=element_text(size=12,hjust=.5),axis.text=element_text(colour='#303940'))
p_a <- ggplot()+geom_polygon(data=poly,aes(x,y,group=source,fill=source),colour='#59616A',linewidth=.3)+
 geom_boxplot(data=a,aes(x=x,group=source,ymin=ymin,lower=q25,middle=median,upper=q75,ymax=ymax),
 stat='identity',width=.09,fill='white',colour='#26323D',linewidth=.35)+
 scale_fill_manual(values=colors)+scale_x_continuous(breaks=1:4,labels=c(labels[1:3],'Measured SR'))+
 scale_y_continuous(limits=c(0,.5),breaks=seq(0,.5,.1),expand=expansion(mult=c(0,.02)))+
 labs(x=NULL,y=expression(paste('Haplotype imbalance (',abs(p-0.5),')')),title='MAGE: imbalance magnitude')+
 base_theme+theme(legend.position='none',axis.text.x=element_text(angle=25,hjust=1))
d$model <- factor(d$model,levels=mods)
p_b <- ggplot(d,aes(bin_index,accuracy,colour=model,group=model))+
 geom_hline(yintercept=.5,linetype='dashed',colour='#9099A1',linewidth=.4)+
 geom_line(linewidth=.7)+geom_errorbar(aes(ymin=ci_low,ymax=ci_high),width=.10,linewidth=.45)+
 geom_point(size=2)+scale_colour_manual(values=colors[mods],labels=labels)+
 scale_x_continuous(breaks=0:4,labels=c('0-2.5%','2.5-5%','5-10%','10-20%','20-50%'))+
 scale_y_continuous(limits=c(.45,1),breaks=seq(.5,1,.1),labels=function(x)paste0(round(100*x),'%'),expand=expansion(mult=c(0,0)))+
 labs(x=expression(paste('Measured haplotype imbalance (',abs(p-0.5),')')),
      y='Haplotype direction prediction accuracy',colour=NULL,title='MAGE: direction accuracy')+
 base_theme+theme(legend.position='bottom')+guides(colour=guide_legend(nrow=1))
combined <- plot_grid(p_a,p_b,nrow=1,rel_widths=c(1,1.35),labels=c('a','b'),label_size=16,
                     align='h',axis='tb')
ggsave(file.path(figure_dir,'figureS1.pdf'),combined,width=12,height=4.8,device=pdf,useDingbats=FALSE)
ggsave(file.path(figure_dir,'figureS1.png'),combined,width=12,height=4.8,dpi=220,bg='white')
cat('Saved figureS1.pdf and figureS1.png\n')
