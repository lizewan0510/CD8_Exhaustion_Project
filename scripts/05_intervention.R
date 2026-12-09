# BIOM 5350 -- Stage 05: independent-reference intervention analysis
# Run from repository root after Stage 04. No DE refitting, GSEA or final plots.
# All effects are the original unshrunk DESeq2 Wald estimates.
if (!file.exists('documentation/implementation_plan.md')) stop('Run from repository root.')
out <- 'results/tables'
read_table <- function(name, ids=character()) {
  path <- file.path(out,name)
  if (!file.exists(path)) stop('Missing required input: ',path)
  read.csv(path,stringsAsFactors=FALSE,colClasses=if(length(ids)) setNames(rep('character',length(ids)),ids) else NA)
}

# 1. Validate primary DE results and contrast directions.
read_result <- function(id,n) {
  x <- read_table(paste0(id,'_DESeq2.csv'),'gene')
  stopifnot(nrow(x)==n,all(c('gene','log2FoldChange','padj','prioritized') %in% names(x)),
            !anyNA(x$gene),all(nzchar(x$gene)),!anyDuplicated(x$gene),
            is.numeric(x$log2FoldChange),is.numeric(x$padj),
            all(is.na(x$padj)|(is.finite(x$padj)&x$padj>=0&x$padj<=1)))
  expected <- is.finite(x$log2FoldChange)&!is.na(x$padj)&x$padj<.05&abs(x$log2FoldChange)>=1
  stopifnot(identical(x$prioritized,expected))
  x
}
ids <- paste0('C',1:6)
n <- c(10458L,13628L,10458L,10458L,13628L,13628L)
res <- setNames(lapply(seq_along(ids),function(i) read_result(ids[i],n[i])),ids)
audit <- read_table('DESeq2_model_audit.csv','sample_id')
metaA <- read.csv('metadata/GSE123235_samples.csv',stringsAsFactors=FALSE)
metaB <- read.csv('metadata/GSE242051_samples.csv',stringsAsFactors=FALSE)
check_model <- function(id,meta,subset,variable,num,den,paired=FALSE) {
  d <- audit[audit$comparison==id,,drop=FALSE]
  m <- meta[subset,,drop=FALSE]
  stopifnot(nrow(d)==4L,nrow(m)==4L,!anyDuplicated(d$sample_id),setequal(d$sample_id,m$sample_id),
            all(d$numerator==num),all(d$denominator==den),all(d$residual_df==if(paired) 1L else 2L))
  expected <- if(paired) paste('~biological_replicate +',variable) else paste0('~',variable)
  stopifnot(all(gsub('[[:space:]]','',d$design)==gsub('[[:space:]]','',expected)),
            all(d$group==m[[variable]][match(d$sample_id,m$sample_id)]),
            all(table(d$group)==2L))
  if(paired) stopifnot(all(table(d$biological_replicate,d$group)==1L))
}
check_model('C1',metaA,metaA$treatment=='Control','cell_state','Terminal','Progenitor',TRUE)
check_model('C2',metaB,metaB$genotype=='WT','cell_state','Terminal','Progenitor',TRUE)
check_model('C3',metaA,metaA$cell_state=='Progenitor','treatment','Anti_PD1','Control')
check_model('C4',metaA,metaA$cell_state=='Terminal','treatment','Anti_PD1','Control')
check_model('C5',metaB,metaB$cell_state=='Progenitor','genotype','DKO','WT')
check_model('C6',metaB,metaB$cell_state=='Terminal','genotype','DKO','WT')

# 2. Reuse Stage 04 one-to-one identifier mapping, not its conservation classes.
pairs <- read_table('cross_dataset_gene_mapping.csv',c('gene','gene_C1','gene_C2','match_type'))
stopifnot(all(c('gene','gene_C1','gene_C2','match_type') %in% names(pairs)),nrow(pairs)>1L)
for(k in c('gene','gene_C1','gene_C2')) stopifnot(!anyNA(pairs[[k]]),all(nzchar(pairs[[k]])),!anyDuplicated(pairs[[k]]))
stopifnot(all(pairs$match_type %in% c('exact','annotation')),
          all(pairs$gene_C1[pairs$match_type=='exact']==pairs$gene_C2[pairs$match_type=='exact']))
for(id in ids) {
  side <- if(id %in% c('C1','C3','C4')) 'gene_C1' else 'gene_C2'
  stopifnot(all(pairs[[side]] %in% res[[id]]$gene))
}
# Reference assignments are fixed before any intervention results are evaluated.
config <- data.frame(comparison=c('C3','C4','C5','C6'),reference=c('C2','C2','C1','C1'),
                     intervention=c('Anti_PD1','Anti_PD1','DKO','DKO'),
                     cell_state=c('Progenitor','Terminal','Progenitor','Terminal'),stringsAsFactors=FALSE)

# 3. Join reference and intervention estimates. Reference signature selection
# uses only reference FDR < 0.05 and absolute log2FC >= 1, never intervention FDR.
build_pairs <- function(cfg) {
  id <- cfg$comparison; ref <- cfg$reference
  ref_side <- paste0('gene_',ref)
  int_side <- if(ref=='C2') 'gene_C1' else 'gene_C2'
  stopifnot(!any(audit$sample_id[audit$comparison==id] %in% audit$sample_id[audit$comparison==ref]))
  r <- res[[ref]][match(pairs[[ref_side]],res[[ref]]$gene),,drop=FALSE]
  t <- res[[id]][match(pairs[[int_side]],res[[id]]$gene),,drop=FALSE]
  stopifnot(identical(r$gene,pairs[[ref_side]]),identical(t$gene,pairs[[int_side]]))
  z <- cbind(pairs,data.frame(comparison=id,reference=ref,reference_gene=r$gene,intervention_gene=t$gene,
                            reference_log2FC=r$log2FoldChange,reference_padj=r$padj,
                            intervention_log2FC=t$log2FoldChange,intervention_padj=t$padj))
  z$eligible <- is.finite(z$reference_log2FC)&is.finite(z$intervention_log2FC)
  z$reference_signature <- r$prioritized
  z$signature_eligible <- z$reference_signature & z$eligible
  z$nonzero_pair <- z$eligible & z$reference_log2FC!=0 & z$intervention_log2FC!=0
  z$direction <- 'non_estimable'
  z$direction[z$eligible & !z$nonzero_pair] <- 'zero_effect'
  k <- which(z$nonzero_pair)
  z$direction[k] <- ifelse(sign(z$reference_log2FC[k])!=sign(z$intervention_log2FC[k]),'opposite','same')
  stopifnot(!anyNA(z$reference_signature),all(abs(z$reference_log2FC[z$reference_signature])>=1))
  z
}

# 4. Spearman uses all finite matched pairs, including exact zeros and ties.
# Directional reversal uses ALL eligible reference-signature genes as primary
# denominator (including zero intervention effects, which are not reversals).
# A nonzero-only denominator is also reported transparently as a diagnostic.
pct <- function(a,b) if(b>0L) 100*a/b else NA_real_
summarize <- function(z,cfg,scope) {
  ok <- z$eligible; sig <- z$signature_eligible
  x <- z$reference_log2FC[ok]; y <- z$intervention_log2FC[ok]
  rho <- if(length(x)>1L && length(unique(x))>1L && length(unique(y))>1L) cor(x,y,method='spearman') else NA_real_
  opposite <- sum(sig & z$direction=='opposite')
  same <- sum(sig & z$direction=='same')
  zero <- sum(sig & z$direction=='zero_effect')
  denom <- sum(sig); nz <- sum(sig & z$nonzero_pair)
  stopifnot(denom==opposite+same+zero,nz==opposite+same,
            sum(ok)==sum(z$nonzero_pair)+sum(ok & z$direction=='zero_effect'),
            sum(z$reference_signature)==denom+sum(z$reference_signature & !ok))
  data.frame(comparison=cfg$comparison,reference=cfg$reference,intervention=cfg$intervention,
             cell_state=cfg$cell_state,scope=scope,matched=nrow(z),eligible=sum(ok),
             non_estimable=sum(!ok),nonzero_pairs=sum(z$nonzero_pair),zero_effect_pairs=sum(ok & !z$nonzero_pair),
             spearman_rho=rho,reference_signature_total=sum(res[[cfg$reference]]$prioritized),
             reference_signature_matched=sum(z$reference_signature),
             reference_signature_unmatched=sum(res[[cfg$reference]]$prioritized)-sum(z$reference_signature),
             reference_signature_non_estimable=sum(z$reference_signature & !ok),
             reversal_denominator=denom,reversal_nonzero_denominator=nz,
             reversed=opposite,same_direction=same,zero_effect=zero,
             reversal_pct=pct(opposite,denom),reversal_pct_nonzero=pct(opposite,nz))
}

# 5. Export all pair-level records and reference-signature subsets. Exact-only
# results are a matching sensitivity diagnostic, not a replacement primary test.
all_pairs <- list(); summary_rows <- list()
for(i in seq_len(nrow(config))) {
  cfg <- config[i,,drop=FALSE]; id <- cfg$comparison
  z <- build_pairs(cfg)
  all_pairs[[id]] <- z
  s <- rbind(summarize(z,cfg,'all_matches'),summarize(z[z$match_type=='exact',,drop=FALSE],cfg,'exact_only'))
  stopifnot(all(s$reference_signature_total==s$reference_signature_unmatched+s$reference_signature_matched),
            all(s$reference_signature_unmatched>=0))
  summary_rows[[id]] <- s
  write.csv(z,file.path(out,paste0(id,'_intervention_pairs.csv')),row.names=FALSE)
  write.csv(z[z$reference_signature,,drop=FALSE],file.path(out,paste0(id,'_reference_signature.csv')),row.names=FALSE)
}
summary <- do.call(rbind,summary_rows); rownames(summary) <- NULL
write.csv(summary,file.path(out,'intervention_summary.csv'),row.names=FALSE)
writeLines(capture.output(sessionInfo()),file.path(out,'intervention_sessionInfo.txt'))
print(summary[summary$scope=='all_matches',c('comparison','reference','eligible','spearman_rho','reference_signature_total','reversal_denominator','reversed','same_direction','zero_effect','reversal_pct')],row.names=FALSE)
cat('\nStage 05 complete. No GSEA or final visualization performed.\n')
