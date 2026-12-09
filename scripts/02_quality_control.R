# BIOM 5350 final project -- 02: quality control
# Run from repository root after successful 01_preprocessing.R.
# Diagnostic normalization and transformation only; no DE testing or exclusions.

# 1. Dependencies and output paths
if (!file.exists('documentation/implementation_plan.md')) stop('Run from repository root.')
if (!requireNamespace('DESeq2', quietly=TRUE)) stop('DESeq2 is required. Check the CoCalc R environment.')
suppressPackageStartupMessages(library(DESeq2))
out <- 'results/QC'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
ids <- c('GSE123235','GSE242051')
expected <- c(GSE123235=10458L, GSE242051=13628L)

# 2. Validate the saved preprocessing objects and their alignment.
load_validated <- function(id) {
  path <- file.path('results/tables', paste0(id,'_preprocessed.rds'))
  if (!file.exists(path)) stop('Missing preprocessing output: ', path)
  p <- readRDS(path)
  s <- p$selected_counts; f <- p$filtered_counts; m <- p$metadata
  stopifnot(is.matrix(s), is.matrix(f), is.data.frame(m), ncol(s)==8L,
            nrow(m)==8L, nrow(f)==expected[[id]],
            nrow(s)==if (id=='GSE123235') 23334L else 24976L,
            identical(colnames(s),m$sample_id), identical(colnames(f),rownames(m)),
            !anyDuplicated(rownames(s)), all(nzchar(rownames(s))),
            all(is.finite(s)), all(s>=0), all(s==floor(s)),
            identical(f,s[rowSums(s>=10L)>=2L,,drop=FALSE]))
  csv <- read.csv(file.path('metadata',paste0(id,'_samples.csv')),stringsAsFactors=FALSE)
  stopifnot(identical(csv$sample_id,m$sample_id))
  for (field in c('cell_state','biological_replicate','pairing_status',
                  if(id=='GSE123235') 'treatment' else 'genotype')) {
    stopifnot(identical(as.character(csv[[field]]),as.character(m[[field]])))
  }
  stopifnot(all(m$pairing_status=='inferred'))
  p
}

# Plot helper: close graphics device even if plotting fails.
write_png <- function(path, draw, width=1600, height=1100) {
  grDevices::png(path,width=width,height=height,res=150)
  on.exit(grDevices::dev.off())
  draw()
}

qc_one <- function(id) {
  p <- load_validated(id)
  s <- p$selected_counts; f <- p$filtered_counts; m <- p$metadata
  condition <- if(id=='GSE123235') m$treatment else m$genotype
  group <- paste(condition,m$cell_state,sep=' / ')
  group_levels <- unique(group)
  palette <- c('#377eb8','#984ea3','#4daf4a','#e68613')
  cols <- palette[match(group,group_levels)]
  prefix <- file.path(out,id)
  # 3. Library size and gene detection using valid, unfiltered gene rows.
  # A detected gene has at least one read in that sample; not the filter rule.
  metrics <- data.frame(sample_id=m$sample_id,condition=condition,
                        cell_state=m$cell_state,biological_replicate=m$biological_replicate,
                        pairing_status=m$pairing_status,
                        raw_library_size=colSums(s), detected_genes=colSums(s>0),
                        filtered_library_size=colSums(f),filtered_detected_genes=colSums(f>0),
                        row.names=NULL)
  stopifnot(all(metrics$raw_library_size>0))
  plot_bars <- function(values,ylab,title) {
    par(mar=c(12,5,4,1))
    barplot(values,names.arg=m$sample_id,las=2,cex.names=.75,col=cols,
            ylab=ylab,main=title)
    legend('topright',legend=group_levels,fill=palette[seq_along(group_levels)],
           cex=.7,bty='n')
  }
  write_png(paste0(prefix,'_library_size.png'),function()
    plot_bars(metrics$raw_library_size/1e6,'Total counts (millions)',paste(id,'library size')))
  write_png(paste0(prefix,'_gene_detection.png'),function()
    plot_bars(metrics$detected_genes,'Genes with >0 counts',paste(id,'gene detection')))

  # 4. DESeq2 median-of-ratios normalization and blind VST for QC only.
  # Use all eight selected samples; ~1 deliberately ignores condition for QC.
  # This object is NOT a fitted differential expression model.
  dds <- DESeqDataSetFromMatrix(countData=f,colData=m,design=~1)
  dds <- estimateSizeFactors(dds)
  metrics$size_factor <- unname(sizeFactors(dds))
  stopifnot(all(is.finite(metrics$size_factor)),all(metrics$size_factor>0))
  # Full VST avoids the fast vst() function's minimum eligible-gene requirement.
  vsd <- varianceStabilizingTransformation(dds,blind=TRUE)
  v <- assay(vsd)
  stopifnot(identical(colnames(v),m$sample_id),all(is.finite(v)))
  write.csv(metrics,paste0(prefix,'_sample_metrics.csv'),row.names=FALSE)

  # 5. PCA on the 500 most variable VST genes (DESeq2 plotPCA convention).
  variances <- apply(v,1,var)
  top <- head(order(variances,decreasing=TRUE),500L)
  pc <- prcomp(t(v[top,,drop=FALSE]),center=TRUE,scale.=FALSE)
  pct <- 100*pc$sdev^2/sum(pc$sdev^2)
  stopifnot(all(is.finite(pct)))
  pc_table <- data.frame(sample_id=m$sample_id,group=group,
                         biological_replicate=m$biological_replicate,
                         pc$x,row.names=NULL)
  write.csv(pc_table,paste0(prefix,'_PCA_scores.csv'),row.names=FALSE)
  write.csv(data.frame(PC=seq_along(pct),percent_variance=pct),
            paste0(prefix,'_PCA_variance.csv'),row.names=FALSE)
  write_png(paste0(prefix,'_PCA.png'),function() {
    par(mar=c(5,5,4,2))
    x <- pc$x[,1]; y <- pc$x[,2]
    plot(x,y,col=cols,pch=19,cex=1.5,xlim=extendrange(x,f=.18),ylim=extendrange(y,f=.22),
         xlab=sprintf('PC1 (%.1f%%)',pct[1]),ylab=sprintf('PC2 (%.1f%%)',pct[2]),
         main=paste(id,'PCA (blind VST; top 500 genes)'))
    text(x,y,labels=m$biological_replicate,pos=3,cex=.85)
    legend('topright',legend=group_levels,col=palette[seq_along(group_levels)],pch=19,cex=.7,bty='n')
  })

  # 6. Pearson sample correlation on all filtered VST genes, not raw counts.
  # Show matrix in metadata order; no clustering or sample removal.
  cm <- cor(v,method='pearson')
  stopifnot(all(is.finite(cm)),isTRUE(all.equal(cm,t(cm))),all(abs(diag(cm)-1)<1e-8))
  write.csv(cm,paste0(prefix,'_sample_correlations.csv'))
  write_png(paste0(prefix,'_sample_correlations.png'),function() {
    par(mar=c(12,12,4,2))
    n <- ncol(cm); low <- min(cm); lower <- if(low>=1) .99 else low
    image(seq_len(n),seq_len(n),t(cm[n:1,,drop=FALSE]),axes=FALSE,
          xlab='',ylab='',col=colorRampPalette(c('#ffffff','#2166ac'))(100),
          zlim=c(lower,1),main=paste(id,'Pearson correlation (VST)'),asp=1)
    axis(1,at=seq_len(n),labels=colnames(cm),las=2,cex.axis=.65)
    axis(2,at=seq_len(n),labels=rev(rownames(cm)),las=2,cex.axis=.65)
    for(i in seq_len(n)) for(j in seq_len(n)) {
      r <- cm[n-j+1,i]
      text(i,j,sprintf('%.3f',r),cex=.7,col=if(r>(lower+1)/2) 'white' else 'black')
    }
    box()
    mtext(sprintf('Color range: %.3f to 1.000 (within dataset)',lower),side=3,line=.2,cex=.75)
  },width=1800,height=1650)

  # 7. Record diagnostic values for human review. No automatic outlier calls.
  cat('\n',id,': ',nrow(f),' filtered genes; ',ncol(f),' samples\n',sep='')
  print(metrics[,c('sample_id','raw_library_size','detected_genes','size_factor')],row.names=FALSE)
  cat(sprintf('PCA: PC1 %.1f%%; PC2 %.1f%%\n',pct[1],pct[2]))
  cat(sprintf('Off-diagonal Pearson correlation range: %.4f to %.4f\n',
              min(cm[upper.tri(cm)]),max(cm[upper.tri(cm)])))
  invisible(metrics)
}

# Process independently. No comparisons between studies' normalized values.
for(id in ids) qc_one(id)
writeLines(capture.output(sessionInfo()),file.path(out,'QC_sessionInfo.txt'))
cat('\nQC completed. All 16 samples retained. No differential expression performed.\n')
cat('Review plots and tables in results/QC before proceeding to 03_DESeq2.R.\n')
