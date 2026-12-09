# BIOM 5350: reproducible entry point. Run with Rscript run_all.R.
# Each stage runs in a separate R process; mandatory stage failures stop the run.
main <- function() {
  args <- commandArgs(trailingOnly=FALSE)
  script_arg <- grep('^--file=', args, value=TRUE)
  if (length(script_arg)!=1L) stop('Invoke using Rscript run_all.R')
  root <- dirname(normalizePath(sub('^--file=', '', script_arg), mustWork=TRUE))
  setwd(root)
  stages <- c('01_preprocessing.R','02_quality_control.R','03_DESeq2.R',
              '04_cross_dataset.R','05_intervention.R','06_GSEA.R','07_visualization.R')
  scripts <- file.path('scripts', stages)
  required <- c(scripts[-6L], 'documentation/implementation_plan.md')
  if (any(!file.exists(required))) stop('Missing repository files: ',paste(required[!file.exists(required)],collapse=', '))
  data_dir <- path.expand(Sys.getenv('PROJECT_DATA_DIR','~/P00_Final_Project_Data'))
  inputs <- file.path(data_dir,c('GSE123235_rawCount_cleaned_merged.txt.gz',
    'GSE123235_normalizedCount_cleaned_merged.txt.gz','GSE123235_series_matrix.txt.gz',
    'GSE242051_mouse_5Seq_TT2.txt.gz','GSE242051_series_matrix.txt.gz'))
  if (any(!file.exists(inputs))) stop('Missing inputs: ',paste(inputs[!file.exists(inputs)],collapse=', '))
  Sys.setenv(PROJECT_DATA_DIR=normalizePath(data_dir,mustWork=TRUE))
  packages <- c('DESeq2','AnnotationDbi','org.Mm.eg.db')
  missing <- packages[!vapply(packages,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop('Install required packages as described in README: ',paste(missing,collapse=', '))
  if (!capabilities('cairo')) stop('Cairo graphics support required by approved Stage 07.')
  for(d in c('metadata','results/tables','results/QC','results/figures','documentation')) {
    dir.create(d,recursive=TRUE,showWarnings=FALSE)
    if(!dir.exists(d)) stop('Cannot create directory: ',d)
  }
  out <- 'results/tables'
  log_path <- file.path(out,'pipeline_status.csv')
  log <- data.frame(stage=character(),status=character(),detail=character())
  record <- function(stage,status,detail='') {
    log <<- rbind(log,data.frame(stage=stage,status=status,detail=detail))
    write.csv(log,log_path,row.names=FALSE)
  }
  write.csv(log,log_path,row.names=FALSE)
  writeLines(c(capture.output(sessionInfo()),'', 'Package versions:',
    vapply(c(packages,'fgsea'),function(p) paste(p,if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else 'not installed'),character(1))),
    'documentation/sessionInfo.txt')
  gsea_status <- file.path(out,'GSEA_status.csv')
  gsea_files <- file.path(out,c(paste0('C',1:6,'_GSEA.csv'),'GSEA_all_results.csv',
    'GSEA_summary.csv','GSEA_gene_set_coverage.csv','GSEA_NES_matrix.csv','GSEA_FDR_matrix.csv',
    'GSEA_provenance.csv','GSEA_sessionInfo.txt','figure_pathway_selection.csv'))
  set_gsea <- function(state,detail) {
    unlink(gsea_files)
    write.csv(data.frame(status=state,detail=detail),gsea_status,row.names=FALSE)
  }
  # Invalidate stale optional results before any stage starts.
  set_gsea('not_run','New pipeline run started')
  unlink(c('results/figures/Figure1.pdf','results/figures/Figure1.png',
           'results/figures/Figure1_caption.txt','results/tables/figure_gene_selection.csv'))
  rscript <- file.path(R.home('bin'),'Rscript')
  run_stage <- function(path) {
    message('\n=== ',path,' ===')
    tryCatch(system2(rscript, args=c('--vanilla',shQuote(path))),
             error=function(e) {message(conditionMessage(e)); 1L})
  }
  for(i in seq_along(scripts)) {
    if(i==6L) {
      disabled <- tolower(Sys.getenv('RUN_GSEA','true')) %in% c('false','0','no')
      if(disabled) {
        set_gsea('skipped','RUN_GSEA disabled')
        record(stages[i],'skipped','RUN_GSEA disabled')
        next
      }
      if(!file.exists(scripts[i])) {
        set_gsea('failed','Optional script missing')
        record(stages[i],'failed_optional','Optional script missing')
        next
      }
      rc <- run_stage(scripts[i])
      s <- tryCatch(read.csv(gsea_status,stringsAsFactors=FALSE),error=function(e) NULL)
      state <- if(!is.null(s) && nrow(s)==1L && 'status' %in% names(s)) s$status[1L] else 'invalid'
      detail <- if(!is.null(s) && nrow(s)==1L && 'detail' %in% names(s)) s$detail[1L] else 'No valid GSEA status'
      expected <- gsea_files[basename(gsea_files)!='figure_pathway_selection.csv']
      if(isTRUE(rc==0L) && identical(state,'success') && all(file.exists(expected))) {
        record(stages[i],'success',detail)
      } else {
        if(isTRUE(rc==0L) && identical(state,'skipped')) {
          set_gsea('skipped',detail); record(stages[i],'skipped',detail)
        } else {
          detail <- paste('Exit:',rc,'; status:',state,';',detail)
          set_gsea('failed',detail); record(stages[i],'failed_optional',detail)
          message('Optional GSEA unavailable; continuing with core panels A-C.')
        }
      }
    } else {
      rc <- run_stage(scripts[i])
      if(!isTRUE(rc==0L)) {
        record(stages[i],'failed',paste('Exit status',rc))
        stop('Mandatory stage failed: ',stages[i],call.=FALSE)
      }
      record(stages[i],'success')
    }
  }
  expected <- c('results/figures/Figure1.pdf','results/figures/Figure1.png',
                'results/figures/Figure1_caption.txt','results/tables/figure_gene_selection.csv')
  if(any(!file.exists(expected)) || any(file.info(expected)$size<=0)) stop('Missing or empty final figure outputs.')
  message('\nPipeline complete. See ',log_path,' and results/figures/Figure1.pdf')
  print(log,row.names=FALSE)
}
main()
