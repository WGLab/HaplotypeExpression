#!/usr/bin/env Rscript
source(file.path(dirname(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(), value=TRUE)[1]))), "figure_fonts.R"))
# Reproduce: Rscript studies/haplotype_expression_benchmark/manuscript/figure/figure1d.R
suppressPackageStartupMessages(library(ggplot2))
script_arg <- grep('^--file=', commandArgs(), value=TRUE)
figure_dir <- dirname(normalizePath(sub('^--file=','',script_arg[[1]])))
study_dir <- normalizePath(file.path(figure_dir,'..','..'))
input <- file.path(study_dir,'runs/haplotype_proportion_audit_2026-10-13/matched_rows.tsv.gz')
d <- read.delim(gzfile(input),check.names=FALSE)
stopifnot(!anyDuplicated(d[c('model','sample_id','gene_id')]))
stopifnot(all(is.finite(as.matrix(d[c('Model_p','SR_p','LR_p')]))))
stopifnot(all(as.matrix(d[c('Model_p','SR_p','LR_p')])>=0),
          all(as.matrix(d[c('Model_p','SR_p','LR_p')])<=1))
models <- c('alphagenome','borzoi','enformer')
model_labels <- c('AlphaGenome','Borzoi','Enformer')
# Intersect sample-gene keys across all three models, retaining identical row order.
keys <- lapply(models,function(m) d[d$model==m,c('sample_id','gene_id')])
common <- Reduce(function(a,b) merge(a,b,by=c('sample_id','gene_id')),keys)
stopifnot(nrow(common)>0,!anyDuplicated(common))
matched <- lapply(models,function(m) {
  x <- merge(common,d[d$model==m,],by=c('sample_id','gene_id'),sort=TRUE)
  stopifnot(nrow(x)==nrow(common))
  x
})
# RNA measurements must agree across model-specific copies before deduplicating.
for (x in matched) {
  stopifnot(identical(x[c('sample_id','gene_id')],matched[[1]][c('sample_id','gene_id')]),
            isTRUE(all.equal(x$SR_p,matched[[1]]$SR_p,tolerance=1e-12)),
            isTRUE(all.equal(x$LR_p,matched[[1]]$LR_p,tolerance=1e-12)))
}
make_rows <- function(x,source,column) {
  data.frame(x[c('sample_id','gene_id')],source=source,
             haplotype_proportion=x[[column]],imbalance=abs(x[[column]]-0.5))
}
long <- do.call(rbind,c(
  lapply(seq_along(models),function(i) make_rows(matched[[i]],model_labels[i],'Model_p')),
  list(make_rows(matched[[1]],'Short-read','SR_p'),
       make_rows(matched[[1]],'Long-read','LR_p'))))
long$source <- factor(long$source,c(model_labels,'Short-read','Long-read'))
summary <- do.call(rbind,lapply(split(long,long$source,drop=TRUE),function(x) {
 data.frame(source=x$source[1],n_rows=nrow(x),n_genes=length(unique(x$gene_id)),
            mean=mean(x$imbalance),median=median(x$imbalance),
            q25=unname(quantile(x$imbalance,.25)),q75=unname(quantile(x$imbalance,.75)))
}))
stopifnot(length(unique(summary$n_rows))==1)
write.table(summary,file.path(figure_dir,'figure1d_summary.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
con <- gzfile(file.path(figure_dir,'figure1d_data.tsv.gz'),'wt')
write.table(long,con,sep='\t',quote=FALSE,row.names=FALSE);close(con)
p <- ggplot(long,aes(source,imbalance,fill=source)) +
 geom_violin(width=.55,trim=TRUE,scale='width',bw=.008,bounds=c(0,.5),
             linewidth=.3,colour='#59616A',alpha=1) +
 geom_boxplot(width=.09,outlier.shape=NA,fill='white',colour='#26323D',linewidth=.35) +
 scale_fill_manual(values=c('AlphaGenome'='#3878B8','Borzoi'='#7C6AA6','Enformer'='#D78C35',
                            'Short-read'='#5BA5AB','Long-read'='#8A959E')) +
 scale_y_continuous(breaks=seq(0,.5,.1),limits=c(0,.5),expand=expansion(mult=c(0,.02))) +
 labs(x=NULL,y=expression(paste('Haplotype imbalance (',abs(p-0.5),')')),tag='d') +
 theme_classic(base_size=14,base_family='Arial') +
 theme(legend.position='none',strip.background=element_rect(fill='#F0F3F5',colour=NA),
       strip.text=element_text(size=11,face='bold',margin=margin(6,0,6,0)),
       axis.text.x=element_text(size=13,colour='#303940'),axis.text.y=element_text(size=13),
       axis.line=element_line(linewidth=.3),axis.ticks=element_line(linewidth=.3),
       panel.spacing=grid::unit(.8,'lines'),plot.tag=element_text(size=16,face='bold'),
       plot.title=element_text(size=13,hjust=.5),
       axis.title.y=element_text(size=16),
       plot.margin=margin(10,12,10,10))
ggsave(file.path(figure_dir,'figure1d.pdf'),p,width=6.5,height=4.8,device=arial_pdf,family='Arial')
ggsave(file.path(figure_dir,'figure1d.png'),p,width=6.5,height=4.8,dpi=300,bg='white')
writeLines(c('Figure 1D. Distribution of haplotype imbalance amplitude.',
'Each observation is a sample-gene row. Raw p=H1/(H1+H2), with no pseudocount, centering or shrinkage. Model p is the fraction of the raw predicted haplotype readout, not a calibrated molecule proportion. Enformer uses CAGE/TSS readouts; AlphaGenome and Borzoi use RNA readouts. PrediXcan signed genetic scores cannot be converted to p and are omitted.',
'All five distributions use the same sample-gene intersection across AlphaGenome, Borzoi and Enformer. SR and LR values are verified identical across model-specific copies and each measurement is plotted once. Source data: runs/haplotype_proportion_audit_2026-10-13/matched_rows.tsv.gz. This uses the all-stratum evaluable genes from the four-model paired A/D analysis (minimum two within-group dimensions), with singleton gene-tissue groups excluded. It is unstratified and not restricted to the union of the two separately recentered Figure 1B gene sets. WY7C and replicate libraries excluded. LR is baseline; no HP/DEL or LOSO values plotted.',
'Violin densities are boundary-corrected on [0,0.5], with common bandwidth 0.008, trimmed to observed ranges, and normalized to equal maximum width. Boxes show median/IQR and 1.5-IQR whiskers; outlier dots hidden. Medians and sample-gene counts per source are provided in figure1d_summary.tsv. No significance tests. Distribution width includes biological variation and measurement/sampling noise; greater measured imbalance is not by itself evidence of greater biological accuracy.',
'Reproduce: Rscript studies/haplotype_expression_benchmark/manuscript/figure/figure1d.R'),file.path(figure_dir,'figure1d_caption.txt'))
cat('Saved Figure 1D.\n')
