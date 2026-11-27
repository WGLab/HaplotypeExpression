#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
suppressPackageStartupMessages({library(ggplot2);library(cowplot)})
arg <- grep('^--file=',commandArgs(),value=TRUE)
out_dir <- dirname(normalizePath(sub('^--file=','',arg[[1]])))
b_env<-new.env();c_env<-new.env();d_env<-new.env();e_env<-new.env();f_env<-new.env();mage_env<-new.env()
sys.source(file.path(out_dir,'figure2_genetic_validation.R'),envir=b_env)
sys.source(file.path(out_dir,'figure2_background_differences.R'),envir=c_env)
sys.source(file.path(out_dir,'figure2d.R'),envir=d_env)
sys.source(file.path(out_dir,'figure2e.R'),envir=e_env)
sys.source(file.path(out_dir,'figure2_mage_validation.R'),envir=mage_env)
# Top row: two identically styled cohort validations, each with direction and magnitude.
validation_legend <- get_legend(b_env$p + theme(legend.position='bottom'))
cohort_pair <- function(env) plot_grid(
 env$p+theme(legend.position='none',axis.text.x=element_text(size=12,angle=35,hjust=1)),
 env$q+theme(legend.position='none',axis.text.x=element_text(size=12,angle=35,hjust=1)),
 nrow=1,rel_widths=c(1,1.2),align='h',axis='tb')
top_panels <- plot_grid(cohort_pair(b_env),cohort_pair(mage_env),nrow=1,rel_widths=c(1,1))
top <- plot_grid(top_panels,validation_legend,ncol=1,rel_heights=c(1,.13))
common_legend <- get_legend(c_env$p + theme(legend.position='bottom'))
cd_panels <- plot_grid(c_env$p+theme(legend.position='none'),d_env$p+theme(legend.position='none'),nrow=1,align='h',axis='tb')
cd <- plot_grid(cd_panels,common_legend,ncol=1,rel_heights=c(1,.13))
bottom <- plot_grid(cd,e_env$p,nrow=1,rel_widths=c(2.15,1))
body <- plot_grid(top,bottom,ncol=1,rel_heights=c(4.6,5.1))
page <- ggdraw()+draw_plot(body,x=.015,y=.02,width=.97,height=.96)
ggsave(file.path(out_dir,'figure2bcdef.pdf'),page,width=18,height=11.3,device=arial_pdf,family='Arial')
