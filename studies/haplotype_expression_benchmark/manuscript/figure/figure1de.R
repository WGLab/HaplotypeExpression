#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
# Reproduce: Rscript studies/haplotype_expression_benchmark/manuscript/figure/figure1de.R
suppressPackageStartupMessages(library(ggpubr))
arg <- grep('^--file=',commandArgs(),value=TRUE)
out_dir <- dirname(normalizePath(sub('^--file=','',arg[[1]])))
c_env <- new.env()
d_env <- new.env()
sys.source(file.path(out_dir,'figure1d.R'),envir=c_env)
sys.source(file.path(out_dir,'figure1e.R'),envir=d_env)
c_plot <- c_env$p + labs(tag=NULL,title=NULL) +
  theme(axis.text.x=element_text(size=13,angle=30,hjust=1),
        axis.title.y=element_text(size=15))
d_plot <- d_env$p + labs(tag=NULL)
aligned <- cowplot::align_plots(c_plot,d_plot,align='h',axis='tb')
combined <- ggarrange(plotlist=aligned,ncol=2,nrow=1,
                      widths=c(1,2),labels=c('','e'),
                      font.label=list(size=16,face='bold',family='Arial'),
                      label.x=.008,label.y=.99,hjust=0,vjust=1)
# Add a physical 0.3-inch outer margin without shrinking the panels.
page <- cowplot::ggdraw() +
  cowplot::draw_plot(combined,x=.3/14.6,y=.3/4.8,
                    width=14/14.6,height=4.2/4.8) +
  cowplot::draw_label('d',x=.008,y=.945,hjust=0,vjust=1,
                      fontface='bold',fontfamily='Arial',size=15.5)
ggsave(file.path(out_dir,'figure1de.pdf'),page,width=14.6,height=4.8,
       device=arial_pdf,family='Arial')
ggsave(file.path(out_dir,'figure1de.png'),page,width=14.6,height=4.8,
       dpi=300,bg='white')
cat('Saved figure1de PDF and PNG.\n')
