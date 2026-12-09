# BIOM 5350 -- optional Stage 06: mouse Hallmark pre-ranked GSEA
# Run from repository root. No DE refitting, cross-study pooling or figures.
# A failed/skipped stage is recorded and returns normally; Stage 07 must
# include Panel D only when GSEA_status.csv says success.
run_gsea <- function() {
  out <- 'results/tables'
  if (!file.exists('documentation/implementation_plan.md')) stop('Run from repository root.')
  dir.create(out, recursive=TRUE, showWarnings=FALSE)
  ids <- paste0('C',1:6)
  release <- '2025.1.Mm'
  filename <- paste0('mh.all.v',release,'.symbols.gmt')
  url <- paste0('https://data.broadinstitute.org/gsea-msigdb/msigdb/release/',release,'/',filename)
  gmt <- path.expand(Sys.getenv('GSEA_GMT', file.path('metadata',filename)))
  status_path <- file.path(out,'GSEA_status.csv')
  status <- function(state, detail) write.csv(data.frame(status=state,detail=detail),status_path,row.names=FALSE)
  files <- c(paste0(ids,'_GSEA.csv'),'GSEA_all_results.csv','GSEA_summary.csv',
             'GSEA_gene_set_coverage.csv','GSEA_NES_matrix.csv','GSEA_FDR_matrix.csv',
             'GSEA_provenance.csv','GSEA_sessionInfo.txt')
  status('running','Starting optional GSEA')
  # Remove only this stage's previous outputs to avoid using stale Panel D data.
  unlink(file.path(out,files))
  if (tolower(Sys.getenv('RUN_GSEA','true')) %in% c('false','0','no')) {
    status('skipped','RUN_GSEA disabled'); message('GSEA skipped; core results unchanged.'); return(invisible(FALSE))
  }
  tryCatch({
    # 1. Obtain a pinned mouse-symbol GMT file; msigdbr is not required.
    if (!requireNamespace('fgsea',quietly=TRUE)) stop('fgsea not installed')
    if (basename(gmt)!=filename) stop('Use the pinned GMT filename: ',filename)
    if (!file.exists(gmt)) {
      dir.create(dirname(gmt),recursive=TRUE,showWarnings=FALSE)
      tmp <- tempfile(tmpdir=dirname(gmt)); on.exit(unlink(tmp),add=TRUE)
      rc <- utils::download.file(url,tmp,mode='wb',quiet=TRUE)
      if (rc!=0L || !file.exists(tmp)) stop('GMT download failed; download manually from ',url)
      # Validate the downloaded contents before caching.
      lines <- readLines(tmp,warn=FALSE)
    } else lines <- readLines(gmt,warn=FALSE)
    parts <- strsplit(lines[nzchar(trimws(lines))],'\t',fixed=TRUE)
    if (length(parts)!=50L || any(lengths(parts)<3L)) stop('Expected complete 50-set mouse Hallmark GMT')
    nm <- vapply(parts,`[`,character(1),1L)
    if (anyDuplicated(nm) || !all(startsWith(nm,'HALLMARK_'))) stop('Invalid Hallmark set names')
    pathways <- setNames(lapply(parts,function(p) unique(p[-c(1L,2L)][nzchar(p[-c(1L,2L)])])),nm)
    if (!file.exists(gmt) && !file.rename(tmp,gmt)) stop('Unable to cache GMT')
    # 2. Read primary DESeq2 results and confirm contrast orientation.
    audit <- read.csv(file.path(out,'DESeq2_model_audit.csv'),stringsAsFactors=FALSE)
    num <- c('Terminal','Terminal','Anti_PD1','Anti_PD1','DKO','DKO')
    den <- c('Progenitor','Progenitor','Control','Control','WT','WT')
    n <- c(10458L,13628L,10458L,10458L,13628L,13628L)
    allres <- coverage <- summaries <- vector('list',6L)
    for(i in seq_along(ids)) {
      id <- ids[i]; message('GSEA: ',id)
      a <- audit[audit$comparison==id,,drop=FALSE]
      stopifnot(nrow(a)==4L,all(a$numerator==num[i]),all(a$denominator==den[i]),
                all(a$residual_df==if(i<=2L) 1L else 2L))
      z <- read.csv(file.path(out,paste0(id,'_DESeq2.csv')),stringsAsFactors=FALSE,
                    colClasses=c(gene='character'))
      stopifnot(nrow(z)==n[i],all(c('gene','stat','log2FoldChange') %in% names(z)),
                !anyNA(z$gene),all(nzchar(z$gene)),!anyDuplicated(z$gene),is.numeric(z$stat))
      # 3. Rank all finite signed Wald statistics, including zeros and ties.
      # Use original case-sensitive mouse symbols; no cross-dataset intersection.
      keep <- is.finite(z$stat)
      stopifnot(all(sign(z$stat[keep])==sign(z$log2FoldChange[keep])))
      ord <- order(-z$stat[keep],z$gene[keep],method='radix')
      ranks <- setNames(z$stat[keep][ord],z$gene[keep][ord])
      stopifnot(length(ranks)>500L,any(ranks>0),any(ranks<0))
      # 4. Test the complete collection, auditing overlap and size eligibility.
      overlap <- vapply(pathways,function(p) sum(p %in% names(ranks)),integer(1))
      cov <- data.frame(comparison=id,pathway=names(pathways),original_size=lengths(pathways),
                        matched_size=overlap,eligible=overlap>=15L & overlap<=500L,row.names=NULL)
      if (!any(cov$eligible)) stop('No eligible Hallmark sets for ',id)
      set.seed(5350L+i)
      fit <- fgsea::fgseaMultilevel(pathways=pathways,stats=ranks,minSize=15L,maxSize=500L,
                                    eps=1e-10,scoreType='std',nproc=1L)
      fit <- as.data.frame(fit)
      stopifnot(!anyDuplicated(fit$pathway),setequal(fit$pathway,cov$pathway[cov$eligible]))
      fit$leadingEdge <- vapply(fit$leadingEdge,paste,collapse=';',FUN.VALUE=character(1))
      # Include untested pathways as NA, not zero; preserve fgsea per-contrast BH FDR.
      tab <- merge(cov,fit,by='pathway',all.x=TRUE,sort=FALSE)
      tab <- tab[match(names(pathways),tab$pathway),,drop=FALSE]
      tab$significant <- !is.na(tab$padj) & tab$padj<0.05
      tab$test_status <- ifelse(!tab$eligible,'size_excluded',ifelse(is.finite(tab$NES)&is.finite(tab$padj),'estimated','not_estimable'))
      if (!any(tab$test_status=='estimated')) stop('No estimable enrichment results for ',id)
      allres[[i]] <- tab; coverage[[i]] <- cov
      summaries[[i]] <- data.frame(comparison=id,ranked_genes=length(ranks),nonfinite_stats=sum(!keep),
        zero_stats=sum(ranks==0),tied_entries=sum(duplicated(ranks)|duplicated(ranks,fromLast=TRUE)),
        hallmark_sets=50L,eligible_sets=sum(cov$eligible),estimated_sets=sum(tab$test_status=='estimated'),
        significant_sets=sum(tab$significant),positive_NES_significant=sum(tab$significant & tab$NES>0,na.rm=TRUE),
        negative_NES_significant=sum(tab$significant & tab$NES<0,na.rm=TRUE))
    }
    # 5. Export only after all six comparisons complete; no visualization yet.
    for(i in seq_along(ids)) write.csv(allres[[i]],file.path(out,paste0(ids[i],'_GSEA.csv')),row.names=FALSE)
    write.csv(do.call(rbind,allres),file.path(out,'GSEA_all_results.csv'),row.names=FALSE)
    write.csv(do.call(rbind,coverage),file.path(out,'GSEA_gene_set_coverage.csv'),row.names=FALSE)
    summary <- do.call(rbind,summaries)
    write.csv(summary,file.path(out,'GSEA_summary.csv'),row.names=FALSE)
    for(field in c('NES','padj')) {
      mat <- do.call(cbind,lapply(allres,function(x)x[[field]])); colnames(mat) <- ids
      write.csv(data.frame(pathway=names(pathways),mat),file.path(out,paste0('GSEA_',if(field=='padj') 'FDR' else field,'_matrix.csv')),row.names=FALSE)
    }
    write.csv(data.frame(release=release,collection='MH',source=url,gmt=filename,md5=unname(tools::md5sum(gmt)),
      fgsea_version=as.character(utils::packageVersion('fgsea')),ranking='signed Wald statistic; exact symbols',
      minSize=15,maxSize=500,eps=1e-10,scoreType='std',seed_rule='5350 + comparison index',workers=1,
      fdr='BH within each comparison'),file.path(out,'GSEA_provenance.csv'),row.names=FALSE)
    writeLines(capture.output(sessionInfo()),file.path(out,'GSEA_sessionInfo.txt'))
    status('success','All six comparisons completed; see coverage and test_status for non-estimable sets')
    print(summary); message('Optional GSEA completed. No final visualization performed.'); invisible(TRUE)
  },error=function(e) {
    unlink(file.path(out,files)); status('failed',conditionMessage(e))
    message('Optional GSEA failed: ',conditionMessage(e),'\nCore results unchanged; omit Panel D.'); invisible(FALSE)
  })
}
run_gsea()
