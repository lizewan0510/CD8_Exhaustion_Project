# BIOM 5350 -- Stage 04: baseline cross-study conservation only
# Run from repository root after Stage 03. No DE refitting or intervention analysis.
if (!file.exists('documentation/implementation_plan.md')) stop('Run from repository root.')
if (!requireNamespace('org.Mm.eg.db',quietly=TRUE) || !requireNamespace('AnnotationDbi',quietly=TRUE))
  stop('Install org.Mm.eg.db and AnnotationDbi before running Stage 04.')
out <- 'results/tables'; figs <- 'results/figures'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
dir.create(figs,recursive=TRUE,showWarnings=FALSE)

# 1. Validate complete primary paired DE results and audit contrast direction.
read_result <- function(id,n) {
  x <- read.csv(file.path(out,paste0(id,'_DESeq2.csv')),stringsAsFactors=FALSE,
                colClasses=c(gene='character'))
  stopifnot(nrow(x)==n,all(c('gene','log2FoldChange','padj','stat','prioritized') %in% names(x)),
            !anyNA(x$gene),all(nzchar(x$gene)),!anyDuplicated(x$gene),
            is.numeric(x$log2FoldChange),is.numeric(x$padj),
            all(is.na(x$padj) | (is.finite(x$padj)&x$padj>=0&x$padj<=1)))
  expected <- is.finite(x$log2FoldChange)&!is.na(x$padj)&x$padj<.05&abs(x$log2FoldChange)>=1
  stopifnot(identical(x$prioritized,expected))
  x
}
a <- read_result('C1',10458L); b <- read_result('C2',13628L)
audit <- read.csv(file.path(out,'DESeq2_model_audit.csv'),stringsAsFactors=FALSE)
for(id in c('C1','C2')) {
  d <- audit[audit$comparison==id,,drop=FALSE]
  stopifnot(nrow(d)==4L,all(d$numerator=='Terminal'),all(d$denominator=='Progenitor'),
            all(d$residual_df==1),all(grepl('biological_replicate',d$design,fixed=TRUE)),
            all(table(d$biological_replicate,d$group)==1L))
}

# 2. Exact case-sensitive matching first; resolve remaining aliases using mouse annotation.
# Preserve original identifiers; never collapse or sum expression records.
db <- org.Mm.eg.db::org.Mm.eg.db
symbols <- AnnotationDbi::keys(db,keytype='SYMBOL')
aliases <- AnnotationDbi::keys(db,keytype='ALIAS')
all_genes <- unique(c(a$gene,b$gene))
query <- intersect(setdiff(all_genes,symbols),aliases)
lookup <- if(length(query)) suppressMessages(AnnotationDbi::select(db,keys=query,keytype='ALIAS',columns='SYMBOL')) else data.frame(ALIAS=character(),SYMBOL=character())
lookup <- lookup[!is.na(lookup$SYMBOL)&nzchar(lookup$SYMBOL),,drop=FALSE]
by_alias <- split(lookup$SYMBOL,lookup$ALIAS)
annotate <- function(g) {
  candidates <- lapply(g,function(s) if(s %in% symbols) s else unique(by_alias[[s]]))
  n <- lengths(candidates)
  canonical <- vapply(candidates,function(v) if(length(v)==1L) v else NA_character_,character(1))
  data.frame(gene=g,canonical=canonical,annotation=ifelse(n>1,'ambiguous',ifelse(n==0,'unresolved',ifelse(g %in% symbols,'official','alias'))),
             candidates=vapply(candidates,paste,collapse=';',FUN.VALUE=character(1)),stringsAsFactors=FALSE)
}
ma <- annotate(a$gene); mb <- annotate(b$gene)
exact <- intersect(a$gene,b$gene)
# Exact strings may still be usable when absent from the current database, but
# explicitly ambiguous aliases and known duplicate canonical IDs are excluded.
# Reject ambiguous candidates and canonical collisions conservatively.
collision <- function(m) {
  v <- m$canonical; unique(v[!is.na(v)&(duplicated(v)|duplicated(v,fromLast=TRUE))])
}
blocked <- unique(c(collision(ma),collision(mb)))
# A one-to-many alias is never paired; exact unresolved symbols are allowed as
# literal matches, since no alias correction is being asserted for those rows.
allowed <- function(m) m$annotation!='ambiguous' & !(m$canonical %in% blocked)
ma$eligible <- allowed(ma); mb$eligible <- allowed(mb)
ea <- match(exact,ma$gene); eb <- match(exact,mb$gene)
ok <- ma$eligible[ea]&mb$eligible[eb]
exact <- exact[ok]; ea <- ea[ok]; eb <- eb[ok]
key <- ifelse(is.na(ma$canonical[ea]),exact,ma$canonical[ea])
pairs <- data.frame(gene=key,gene_C1=exact,gene_C2=exact,match_type=rep('exact',length(exact)),stringsAsFactors=FALSE)
ua <- ma[ma$eligible & !ma$gene %in% exact & !is.na(ma$canonical),,drop=FALSE]
ub <- mb[mb$eligible & !mb$gene %in% exact & !is.na(mb$canonical),,drop=FALSE]
shared <- sort(setdiff(intersect(ua$canonical,ub$canonical),pairs$gene))
extra <- data.frame(gene=shared,gene_C1=ua$gene[match(shared,ua$canonical)],gene_C2=ub$gene[match(shared,ub$canonical)],match_type=rep('annotation',length(shared)),stringsAsFactors=FALSE)
pairs <- rbind(pairs,extra)
stopifnot(nrow(pairs)>1,!anyDuplicated(pairs$gene),!anyDuplicated(pairs$gene_C1),!anyDuplicated(pairs$gene_C2))
# Audit every input symbol, including genes absent from the other study.
annotate_audit <- function(m,side) {
  i <- match(m$gene,pairs[[paste0('gene_',side)]])
  m$dataset <- side
  m$matched_gene <- pairs$gene[i]
  m$status <- ifelse(!is.na(i),pairs$match_type[i],ifelse(m$annotation=='ambiguous','excluded_ambiguous',ifelse(m$canonical %in% blocked,'excluded_collision',ifelse(m$annotation=='unresolved','unmatched_unresolved','unmatched'))))
  m
}
write.csv(rbind(annotate_audit(ma,'C1'),annotate_audit(mb,'C2')),file.path(out,'cross_dataset_mapping_audit.csv'),row.names=FALSE)
write.csv(pairs,file.path(out,'cross_dataset_gene_mapping.csv'),row.names=FALSE)

# 3. Join original effect estimates; classify using approved thresholds only.
i <- match(pairs$gene_C1,a$gene); j <- match(pairs$gene_C2,b$gene)
z <- cbind(pairs,data.frame(C1_log2FC=a$log2FoldChange[i],C2_log2FC=b$log2FoldChange[j],C1_padj=a$padj[i],C2_padj=b$padj[j]))
z$eligible <- is.finite(z$C1_log2FC)&is.finite(z$C2_log2FC)
z$nonzero_pair <- z$eligible&z$C1_log2FC!=0&z$C2_log2FC!=0
z$same_direction <- NA
z$same_direction[z$nonzero_pair] <- sign(z$C1_log2FC[z$nonzero_pair])==sign(z$C2_log2FC[z$nonzero_pair])
s1 <- !is.na(z$C1_padj)&z$C1_padj<.05; s2 <- !is.na(z$C2_padj)&z$C2_padj<.05
large <- z$eligible&abs(z$C1_log2FC)>=1&abs(z$C2_log2FC)>=1
same <- z$nonzero_pair & !is.na(z$same_direction)&z$same_direction
z$level1 <- large&same&s1&s2
z$level2 <- large&same&xor(s1,s2)
z$classification <- ifelse(!z$eligible,'non_estimable',ifelse(z$level1,'Level 1',ifelse(z$level2,'Level 2',ifelse(z$nonzero_pair&!same,'discordant',ifelse(z$nonzero_pair,'same_direction_other','zero_effect')))))
stopifnot(!any(z$level1&z$level2),all(!is.na(z$classification)))
write.csv(z,file.path(out,'cross_dataset_conservation.csv'),row.names=FALSE)
write.csv(z[z$level1,,drop=FALSE],file.path(out,'conserved_level1.csv'),row.names=FALSE)
write.csv(z[z$level2,,drop=FALSE],file.path(out,'conserved_level2.csv'),row.names=FALSE)

# 4. Genome-wide concordance (Level 3 is an analysis, not a separate gene class).
# Zero effects are reported separately; directional percentage uses nonzero pairs,
# consistent with the Stage 03 sensitivity diagnostic. Also report all-eligible denominator.
summarize <- function(x,label) {
  ok <- x$eligible; nz <- x$nonzero_pair; n <- sum(ok); concordant <- sum(x$same_direction,na.rm=TRUE)
  rho <- if(n>1 && length(unique(x$C1_log2FC[ok]))>1 && length(unique(x$C2_log2FC[ok]))>1) cor(x$C1_log2FC[ok],x$C2_log2FC[ok],method='spearman') else NA_real_
  data.frame(scope=label,matched=nrow(x),eligible=n,nonzero_pairs=sum(nz),zero_effect_pairs=n-sum(nz),same_direction=concordant,opposite_direction=sum(nz)-concordant,
             same_direction_pct=if(any(nz))100*concordant/sum(nz) else NA_real_,same_direction_pct_all_eligible=if(n)100*concordant/n else NA_real_,spearman_rho=rho,level1=sum(x$level1),level2=sum(x$level2))
}
s <- rbind(summarize(z,'all_matches'),summarize(z[z$match_type=='exact',,drop=FALSE],'exact_only'))
stopifnot(all(s$eligible==s$nonzero_pairs+s$zero_effect_pairs),all(s$nonzero_pairs==s$same_direction+s$opposite_direction))
write.csv(s,file.path(out,'cross_dataset_summary.csv'),row.names=FALSE)
# Confirm threshold classification for known markers without changing results.
markers <- c('Tcf7','Slamf6','Il7r','Cxcr5','Pdcd1','Havcr2','Tox','Entpd1','Nr4a1','Nr4a2','Gzmb')
mi <- match(markers,z$gene)
write.csv(cbind(requested_gene=markers,z[mi,,drop=FALSE]),file.path(out,'cross_dataset_marker_diagnostics.csv'),row.names=FALSE)

# 5. Draft Panel A; Panel B selection is deferred until results are reviewed.
plot_concordance <- function() {
  grDevices::png(file.path(figs,'cross_dataset_concordance.png'),width=1500,height=1400,res=180)
  on.exit(grDevices::dev.off())
  ok <- z$eligible; lim <- range(c(z$C1_log2FC[ok],z$C2_log2FC[ok])); if(diff(lim)==0) lim <- lim+c(-1,1)
  col <- ifelse(z$level1,'#B54545',ifelse(z$level2,'#3478AE','#AAAAAA'))
  plot(z$C1_log2FC[ok],z$C2_log2FC[ok],pch=16,cex=.45,col=grDevices::adjustcolor(col[ok],alpha.f=.55),xlim=lim,ylim=lim,asp=1,
       xlab='C1 log2FC: terminal vs progenitor',ylab='C2 log2FC: terminal vs progenitor',main='Baseline exhaustion concordance')
  abline(h=0,v=0,col='grey65'); abline(0,1,lty=2,col='grey40')
  legend('topleft',c(sprintf('Spearman rho = %.3f; n = %d',s$spearman_rho[1],s$eligible[1]),sprintf('Same direction = %.1f%% (nonzero pairs)',s$same_direction_pct[1])),bty='n',cex=.8)
  legend('bottomright',c('Level 1','Level 2','Other'),pch=16,col=c('#B54545','#3478AE','#AAAAAA'),bty='n',cex=.8)
}
if(any(z$eligible)) plot_concordance() else stop('No eligible matched genes.')
writeLines(c(paste('org.Mm.eg.db version:',packageVersion('org.Mm.eg.db')),capture.output(AnnotationDbi::metadata(db)),capture.output(sessionInfo())),file.path(out,'cross_dataset_sessionInfo.txt'))
print(s,row.names=FALSE)
cat('\nStage 04 complete. No intervention analysis or GSEA performed.\n')
