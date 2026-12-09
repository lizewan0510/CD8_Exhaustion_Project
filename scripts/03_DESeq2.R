# BIOM 5350 -- Stage 03: differential expression and pairing sensitivity
# Run from repository root. Counts are unchanged; QC VST is NOT model input.
if (!file.exists('documentation/implementation_plan.md')) stop('Run from repository root.')
if (!requireNamespace('DESeq2', quietly=TRUE)) stop('DESeq2 is required.')
suppressPackageStartupMessages(library(DESeq2))
out <- 'results/tables'; figs <- 'results/figures'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(figs,recursive=TRUE,showWarnings=FALSE)

# 1. Load preprocessed counts and verify sample assignments and QC metrics.
load_input <- function(id, expected, condition, levels_condition, samples, units) {
  p <- readRDS(file.path(out,paste0(id,'_preprocessed.rds')))
  m <- p$metadata; f <- p$filtered_counts; s <- p$selected_counts
  stopifnot(is.matrix(f), nrow(f)==expected,ncol(f)==8L,
            identical(colnames(f),rownames(m)),identical(colnames(f),m$sample_id),
            identical(as.character(m$sample_id),samples),
            identical(as.character(m[[condition]]),rep(levels_condition,each=4)),
            identical(as.character(m$cell_state),rep(rep(c('Progenitor','Terminal'),each=2),2)),
            identical(as.character(m$biological_replicate),units),
            all(m$pairing_status=='inferred'),all(is.finite(f)),all(f>=0),all(f==floor(f)),
            !anyDuplicated(rownames(f)),all(nzchar(rownames(f))),
            identical(f,s[rowSums(s>=10L)>=2L,,drop=FALSE]))
  csv <- read.csv(file.path('metadata',paste0(id,'_samples.csv')),stringsAsFactors=FALSE)
  for (field in c('sample_id',condition,'cell_state','biological_replicate','pairing_status'))
    stopifnot(identical(as.character(csv[[field]]),as.character(m[[field]])))
  q <- read.csv(file.path('results/QC',paste0(id,'_sample_metrics.csv')),stringsAsFactors=FALSE)
  stopifnot(identical(as.character(q$sample_id),m$sample_id),
            all(q$raw_library_size==colSums(s)),all(q$detected_genes==colSums(s>0)),
            all(is.finite(q$size_factor)),all(q$size_factor>0))
  p
}
a <- load_input('GSE123235',10458L,'treatment',c('Control','Anti_PD1'),
 c('Tumor_C1_tet_Slam','Tumor_C2_tet_Slam','Tumor_C1_tet_Tim3','Tumor_C2_tet_Tim3',
   'Tumor_P1_tet_Slam','Tumor_P2_tet_Slam','Tumor_P1_tet_Tim3','Tumor_P2_tet_Tim3'),
 c('C1','C2','C1','C2','P1','P2','P1','P2'))
b <- load_input('GSE242051',13628L,'genotype',c('WT','DKO'),
 c('WT_PD1pos_1','WT_PD1pos_2','WT_Tim3posPD1pos_1','WT_Tim3posPD1pos_2',
   'DKO_PD1pos_1','DKO_PD1pos_2','DKO_Tim3posPD1pos_1','DKO_Tim3posPD1pos_2'),
 c('WT1','WT2','WT1','WT2','DKO1','DKO2','DKO1','DKO2'))

# 2. Fit one four-sample model. Retain dataset-wide filtered genes, including
# all-zero genes in individual subsets (DESeq2 records these as non-estimable).
# No additional expression filter or fold-change shrinkage is applied here.
fit_one <- function(id, p, subset, variable, numerator, denominator, paired=FALSE) {
  m <- p$metadata[subset,,drop=FALSE]
  f <- p$filtered_counts[,m$sample_id,drop=FALSE]
  stopifnot(nrow(m)==4L,identical(colnames(f),rownames(m)))
  m[[variable]] <- factor(m[[variable]],levels=c(denominator,numerator))
  stopifnot(!anyNA(m[[variable]]),all(table(m[[variable]])==2L))
  m$biological_replicate <- factor(m$biological_replicate)
  if (paired) stopifnot(all(table(m$biological_replicate,m[[variable]])==1L))
  design_formula <- reformulate(c(if(paired) 'biological_replicate',variable))
  mm <- model.matrix(design_formula,m)
  rank <- qr(mm)$rank; rdf <- nrow(mm)-rank
  stopifnot(rank==ncol(mm),rdf==if(paired) 1L else 2L)
  # Verify the last coefficient encodes numerator versus denominator.
  stopifnot(all(mm[,ncol(mm)]==as.integer(m[[variable]]==numerator)))
  message('\n',id,': ',numerator,' vs ',denominator,'; ',deparse(design_formula))
  print(m[,c('sample_id',variable,'biological_replicate')]); print(mm)
  dds <- DESeqDataSetFromMatrix(countData=f,colData=m,design=design_formula)
  dds <- DESeq(dds,test='Wald')
  r <- results(dds,contrast=c(variable,numerator,denominator),alpha=0.05,
               independentFiltering=TRUE,pAdjustMethod='BH')
  z <- data.frame(gene=rownames(r),as.data.frame(r),row.names=NULL)
  stopifnot(identical(z$gene,rownames(f)))
  z$all_zero_subset <- rowSums(f)==0
  z$valid_effect <- is.finite(z$log2FoldChange)
  z$significant <- !is.na(z$padj) & z$padj<0.05
  z$prioritized <- z$significant & z$valid_effect & abs(z$log2FoldChange)>=1
  z$prioritized[is.na(z$prioritized)] <- FALSE
  write.csv(z,file.path(out,paste0(id,'_DESeq2.csv')),row.names=FALSE)
  write.csv(data.frame(sample_id=m$sample_id,mm,check.names=FALSE),
            file.path(out,paste0(id,'_design_matrix.csv')),row.names=FALSE)
  audit <- data.frame(comparison=id,sample_id=m$sample_id,
    biological_replicate=as.character(m$biological_replicate),group=as.character(m[[variable]]),
    numerator=numerator,denominator=denominator,design=paste(deparse(design_formula),collapse=' '),
    size_factor=unname(sizeFactors(dds)),residual_df=rdf)
  stopifnot(all(is.finite(audit$size_factor)),all(audit$size_factor>0))
  summary <- data.frame(comparison=id,genes=nrow(z),all_zero=sum(z$all_zero_subset),
    invalid_effect=sum(!z$valid_effect),missing_pvalue=sum(is.na(z$pvalue)),
    missing_padj=sum(is.na(z$padj)),significant=sum(z$significant),
    prioritized_up=sum(z$prioritized & z$log2FoldChange>0,na.rm=TRUE),
    prioritized_down=sum(z$prioritized & z$log2FoldChange<0,na.rm=TRUE),residual_df=rdf)
  list(results=z,audit=audit,summary=summary)
}

# 3. Six approved primary contrasts and two unpaired sensitivity fits.
ma <- a$metadata; mb <- b$metadata
fits <- list()
fits$C1 <- fit_one('C1',a,ma$treatment=='Control','cell_state','Terminal','Progenitor',TRUE)
fits$C2 <- fit_one('C2',b,mb$genotype=='WT','cell_state','Terminal','Progenitor',TRUE)
fits$C3 <- fit_one('C3',a,ma$cell_state=='Progenitor','treatment','Anti_PD1','Control')
fits$C4 <- fit_one('C4',a,ma$cell_state=='Terminal','treatment','Anti_PD1','Control')
fits$C5 <- fit_one('C5',b,mb$cell_state=='Progenitor','genotype','DKO','WT')
fits$C6 <- fit_one('C6',b,mb$cell_state=='Terminal','genotype','DKO','WT')
fits$C1_unpaired <- fit_one('C1_unpaired',a,ma$treatment=='Control','cell_state','Terminal','Progenitor')
fits$C2_unpaired <- fit_one('C2_unpaired',b,mb$genotype=='WT','cell_state','Terminal','Progenitor')
summary <- do.call(rbind,lapply(fits,function(x)x$summary))
write.csv(summary,file.path(out,'DESeq2_summary.csv'),row.names=FALSE)
write.csv(do.call(rbind,lapply(fits,function(x)x$audit)),file.path(out,'DESeq2_model_audit.csv'),row.names=FALSE)

# 4. Supplementary volcano plots. Missing adjusted p-values are omitted from
# plots, but retained in the tables. The y-axis uses adjusted p-values.
write_png <- function(path,draw) {
  grDevices::png(path,width=1500,height=1100,res=150)
  on.exit(grDevices::dev.off()); draw()
}
for(id in paste0('C',1:6)) {
  z <- fits[[id]]$results
  write_png(file.path(figs,paste0(id,'_volcano.png')),function(){
    ok <- is.finite(z$log2FoldChange)&is.finite(z$padj)
    x <- z$log2FoldChange[ok]; y <- -log10(pmax(z$padj[ok],.Machine$double.xmin))
    if (!length(x)) {plot.new();title(main=paste(id,'No plottable adjusted p-values'));return(invisible(NULL))}
    col <- ifelse(z$prioritized[ok],ifelse(x>0,'#B54545','#3478AE'),'#999999')
    plot(x,y,pch=16,cex=.55,col=col,xlab='log2 fold change',ylab='-log10 adjusted p-value',main=paste(id,'DESeq2'))
    abline(v=c(-1,1),h=-log10(.05),lty=2,col='grey40')
    legend('topright',c('Prioritized up','Prioritized down','Other'),col=c('#B54545','#3478AE','#999999'),pch=16,bty='n',cex=.8)
  })
}

# 5. Compare paired and unpaired estimates descriptively; no gene-level
# correlation p-value is used as proof of agreement. Zero effects are excluded
# from this diagnostic sign comparison and counted separately.
sensitivity <- lapply(c('C1','C2'),function(id){
  x <- fits[[id]]$results; y <- fits[[paste0(id,'_unpaired')]]$results
  stopifnot(identical(x$gene,y$gene))
  z <- data.frame(gene=x$gene,paired_log2FC=x$log2FoldChange,unpaired_log2FC=y$log2FoldChange,
                  paired_padj=x$padj,unpaired_padj=y$padj,
                  paired_prioritized=x$prioritized,unpaired_prioritized=y$prioritized)
  ok <- is.finite(z$paired_log2FC)&is.finite(z$unpaired_log2FC)
  nz <- ok & z$paired_log2FC!=0 & z$unpaired_log2FC!=0
  write.csv(z,file.path(out,paste0(id,'_pairing_sensitivity.csv')),row.names=FALSE)
  rho <- if(sum(ok)>1 && sd(z$paired_log2FC[ok])>0 && sd(z$unpaired_log2FC[ok])>0)
    cor(z$paired_log2FC[ok],z$unpaired_log2FC[ok],method='spearman') else NA_real_
  write_png(file.path(figs,paste0(id,'_pairing_sensitivity.png')),function(){
    if (!any(ok)) {plot.new();title(main=paste(id,'No finite estimates'));return(invisible(NULL))}
    lim <- range(c(z$paired_log2FC[ok],z$unpaired_log2FC[ok])); if(diff(lim)==0) lim <- lim+c(-1,1)
    plot(z$paired_log2FC[ok],z$unpaired_log2FC[ok],pch=16,cex=.5,col='#3478AE',
         xlim=lim,ylim=lim,asp=1,xlab='Paired log2FC',ylab='Unpaired log2FC',main=paste(id,'pairing sensitivity'))
    abline(a=0,b=1,lty=2); abline(h=0,v=0,col='grey70')
    legend('topleft',paste('Spearman rho:',round(rho,3)),bty='n')
  })
  data.frame(comparison=id,finite_pairs=sum(ok),spearman_rho=rho,nonzero_pairs=sum(nz),
             zero_effect_pairs=sum(ok)-sum(nz),same_direction_pct=if(any(nz)) 100*mean(sign(z$paired_log2FC[nz])==sign(z$unpaired_log2FC[nz])) else NA_real_,
             prioritized_both=sum(x$prioritized & y$prioritized))
})
write.csv(do.call(rbind,sensitivity),file.path(out,'DESeq2_pairing_sensitivity_summary.csv'),row.names=FALSE)

# 6. Export marker diagnostics without selecting or rejecting models by expectation.
markers <- c('Tcf7','Slamf6','Il7r','Cxcr5','Pdcd1','Havcr2','Tox','Entpd1','Nr4a1','Nr4a2','Gzmb')
marker_table <- do.call(rbind,lapply(names(fits),function(id){
  z <- fits[[id]]$results; i <- match(markers,z$gene)
  data.frame(comparison=id,gene=markers,present=!is.na(i),log2FoldChange=z$log2FoldChange[i],padj=z$padj[i])
}))
write.csv(marker_table,file.path(out,'DESeq2_marker_diagnostics.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'DESeq2_sessionInfo.txt'))
print(summary,row.names=FALSE)
print(do.call(rbind,sensitivity),row.names=FALSE)
cat('\nDESeq2 completed: six primary models and two sensitivity models. All 16 samples retained across the approved contrasts. No cross-dataset analysis or GSEA performed.\n')
