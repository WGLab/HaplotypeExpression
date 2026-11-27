#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
suppressPackageStartupMessages(library(ggplot2))
arg <- grep('^--file=',commandArgs(),value=TRUE)
figure_dir <- dirname(normalizePath(sub('^--file=','',arg[[1]])))
study_dir <- normalizePath(file.path(figure_dir,'..','..'))
source <- file.path(study_dir,'runs/direction_accuracy_heldout_2026-10-14')
d <- read.delim(file.path(source,'summary.tsv'),check.names=FALSE)
d <- d[d$subset=='all_nonbalanced' & d$imbalance_bin!='overall',]
bins <- c('(0,0.025]','(0.025,0.05]','(0.05,0.10]','(0.10,0.20]','(0.20,0.50]')
d$bin <- factor(d$imbalance_bin,bins)
d$model <- factor(d$model,c('alphagenome','borzoi','enformer','predixcan'),c('AlphaGenome','Borzoi','Enformer','PrediXcan (held-out)'))
d$platform <- factor(d$platform,c('LR','SR'),c('Long-read RNA-seq','Short-read RNA-seq'))
stopifnot(nrow(d)==40,all(is.finite(d$accuracy)),all(d$ci_low<=d$accuracy),all(d$ci_high>=d$accuracy))
stopifnot(all(tapply(d$n_rows,interaction(d$platform,d$bin),function(x)length(unique(x)))==1))
p <- ggplot(d,aes(bin,accuracy,colour=model,group=model)) +
 geom_hline(yintercept=.5,linetype='dashed',colour='#9099A1',linewidth=.4) +
 geom_line(linewidth=.7) +
 geom_errorbar(aes(ymin=ci_low,ymax=ci_high),width=.09,linewidth=.45) +
 geom_point(size=2) +
 facet_wrap(~platform,nrow=1) +
 scale_colour_manual(values=c('AlphaGenome'='#3878B8','Borzoi'='#7C6AA6','Enformer'='#D78C35','PrediXcan (held-out)'='#239283')) +
 scale_y_continuous(limits=c(.45,.8),breaks=seq(.5,.8,.1),labels=function(x)paste0(round(x*100),'%'),expand=expansion(mult=c(0,0))) +
 scale_x_discrete(labels=c('0-2.5%','2.5-5%','5-10%','10-20%','20-50%')) +
 labs(x=expression(paste('Measured haplotype imbalance (',abs(p-0.5),')')),
      y='Haplotype direction\nprediction accuracy',colour=NULL,tag='e') +
 guides(colour=guide_legend(ncol=1)) +
 theme_classic(base_size=14,base_family='Arial') +
 theme(legend.position='right',legend.margin=margin(0,0,0,0),
       strip.background=element_rect(fill='#F0F3F5',colour=NA),
       strip.text=element_text(face='bold',size=14,margin=margin(7,0,7,0)),
       axis.text.x=element_text(size=12,colour='#303940',angle=25,hjust=1),
       panel.spacing=grid::unit(1.2,'lines'),
       plot.title=element_text(size=13,hjust=.5),plot.tag=element_text(size=16,face='bold'),
       axis.title=element_text(size=15),legend.text=element_text(size=13),plot.margin=margin(10,12,10,10))
ggsave(file.path(figure_dir,'figure1e.pdf'),p,width=7.5,height=4.8,device=arial_pdf,family='Arial')
ggsave(file.path(figure_dir,'figure1e.png'),p,width=7.5,height=4.8,dpi=240,bg='white')
write.table(d,file.path(figure_dir,'figure1e_data.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines(c('Figure 1E: haplotype-direction agreement by measured imbalance.',
'Each observation is a donor-gene-tissue row. The four models share identical rows before platform-specific removal of exact observed balance and assignment to raw imbalance bins. This is within-sample haplotype direction, without tissue-mean centering. All available common rows are included, including genes with insufficient donor replication for gene-wise correlation.',
'LR is baseline WGS haplotag; SR counts are oriented to the same WGS frame. Original all-LR-stage depth and SR phase eligibility of the input paired tables are inherited. The binning quantity is abs(H1/(H1+H2)-0.5) without pseudocount. Bin boundaries are right-closed. No model-output amplitude threshold is applied.',
'Model ties receive 0.5 credit and remain in the common denominator; strict accuracy counting ties wrong is available in the analysis summary. Exact measured balance has no direction and is omitted, not forced into H1 or H2. All four models use the same genes/donors within each plotted bin.',
'Intervals are percentile 95% intervals from 2,000 globally shared donor-cluster bootstrap draws (seed 20261013), preserving repeated donor observations across genes/tissues. These are conditional on the observed genes, not uncertainty over new genes.',
'Panels use platform-specific measured imbalance bins and consequently different row membership per bin; this is not a direct platform-accuracy ranking. Agreement with measured direction is not agreement with known causal truth. PrediXcan-style elastic net was retrained excluding all 46 roster donors in every tissue. Zero models remain as prediction ties and receive 0.5 credit.',
'Analysis: python3 -m hapbench.direction_accuracy from the study directory. Plot: Rscript studies/haplotype_expression_benchmark/manuscript/figure/figure1e.R.'),file.path(figure_dir,'figure1e_caption.txt'))
cat('Saved figure1e.pdf and figure1e.png\n')
