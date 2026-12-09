# BIOM 5350 -- Stage 07: report-ready figure, no new statistical tests
# Run from repository root. Base R only. Read existing results, never refit.
if (!file.exists("documentation/implementation_plan.md")) stop("Run from repository root.")
out <- "results/tables"; figs <- "results/figures"
dir.create(figs, recursive=TRUE, showWarnings=FALSE)
read_tab <- function(name) read.csv(file.path(out,name), stringsAsFactors=FALSE,
                                   check.names=FALSE)
ids <- paste0("C",1:6)
z <- read_tab("cross_dataset_conservation.csv")
s <- read_tab("cross_dataset_summary.csv")
s <- s[s$scope=="all_matches",,drop=FALSE]
v <- read_tab("intervention_summary.csv")
v <- v[v$scope=="all_matches",,drop=FALSE]
v <- v[match(ids[3:6],v$comparison),,drop=FALSE]
stopifnot(nrow(s)==1L,nrow(v)==4L,identical(v$comparison,ids[3:6]),
          identical(v$reference,c("C2","C2","C1","C1")),
          !anyDuplicated(z$gene),!anyNA(z$eligible),!anyNA(z$level1),!anyNA(z$level2))
ok <- z$eligible
stopifnot(sum(ok)==s$eligible, sum(z$level1)==s$level1,sum(z$level2)==s$level2,
          !any(z$level1 & z$level2),
          all(is.finite(z$C1_log2FC[ok])),all(is.finite(z$C2_log2FC[ok])),
          isTRUE(all.equal(cor(z$C1_log2FC[ok],z$C2_log2FC[ok],method="spearman"),
                           s$spearman_rho,tolerance=1e-8)),
          all(v$reversed+v$same_direction+v$zero_effect==v$reversal_denominator),
          all(abs(v$reversal_pct-100*v$reversed/v$reversal_denominator)<1e-7))
# 1. Reproducible display-only selection: top three in each tier/direction,
# ordered by the smaller absolute baseline effect; alphabetical tie breaker.
z$strength <- pmin(abs(z$C1_log2FC),abs(z$C2_log2FC))
pick <- function(level, direction) {
  d <- z[ok & z[[level]] & sign(z$C1_log2FC)==direction,,drop=FALSE]
  d <- d[order(-d$strength,d$gene,method="radix"),,drop=FALSE]
  head(d,3L)
}
genes <- do.call(rbind,list(pick("level1",-1),pick("level1",1),
                            pick("level2",-1),pick("level2",1)))
stopifnot(nrow(genes)>0L)
# Reuse the approved one-to-one mapping for intervention columns; selection
# remains based exclusively on C1/C2. Never substitute zero for missing data.
map <- read_tab("cross_dataset_gene_mapping.csv")
stopifnot(!anyDuplicated(map$gene), !anyDuplicated(map$gene_C1), !anyDuplicated(map$gene_C2))
mi <- match(genes$gene,map$gene)
stopifnot(!anyNA(mi), identical(genes$gene_C1,map$gene_C1[mi]),
          identical(genes$gene_C2,map$gene_C2[mi]))
for (id in ids[3:6]) {
  d <- read_tab(paste0(id,"_DESeq2.csv"))
  stopifnot(all(c("gene","log2FoldChange","padj") %in% names(d)), !anyDuplicated(d$gene))
  side <- if (id %in% c("C3","C4")) "gene_C1" else "gene_C2"
  idx <- match(map[[side]][mi],d$gene)
  genes[[paste0(id,"_log2FC")]] <- d$log2FoldChange[idx]
  genes[[paste0(id,"_padj")]] <- d$padj[idx]
}
write.csv(genes,file.path(out,"figure_gene_selection.csv"),row.names=FALSE)
# 2. Optional Panel D: only current successful GSEA output may be plotted.
# Rank pathways by number of significant contrasts, then maximum absolute
# NES among significant contrasts, then alphabetical pathway name.
# Include all six NES values for selected rows, even nonsignificant ones.
gsea_ok <- FALSE; paths <- NULL; g <- NULL
pathfile <- file.path(out,"figure_pathway_selection.csv")
unlink(pathfile)
if (file.exists(file.path(out,"GSEA_status.csv"))) {
  gsea_ok <- tryCatch({
    st <- read_tab("GSEA_status.csv")
    if (nrow(st)!=1L || !identical(st$status,"success")) FALSE else {
      g <- read_tab("GSEA_all_results.csv")
      stopifnot(nrow(g)==300L, length(unique(g$pathway))==50L,
                setequal(g$comparison,ids),!anyDuplicated(g[c("pathway","comparison")]),
                all(table(g$pathway,g$comparison)==1L))
      g$display_sig <- is.finite(g$padj) & g$padj<.05 & is.finite(g$NES)
      groups <- split(g,g$pathway)
      paths <- do.call(rbind,lapply(groups,function(d) {
        yes <- d$display_sig
        data.frame(pathway=d$pathway[1],n_significant=sum(yes),
                   max_abs_significant_NES=if(any(yes)) max(abs(d$NES[yes])) else NA_real_)
      }))
      paths <- paths[paths$n_significant>0,,drop=FALSE]
      paths <- head(paths[order(-paths$n_significant,-paths$max_abs_significant_NES,
                                paths$pathway,method="radix"),,drop=FALSE],10L)
      if (!nrow(paths)) stop("No significant pathways to display.")
      TRUE
    }
  },error=function(e) {message("Panel D omitted: ",conditionMessage(e)); FALSE})
}
if(gsea_ok) write.csv(paths,pathfile,row.names=FALSE)
# 3. Shared figure style; red = positive effect, blue = negative effect.
blue <- "#28679B"; red <- "#B64545"; gray <- "#B7B7B7"
pal <- grDevices::colorRampPalette(c(blue,"#F7F7F7",red))(201)
effect_color <- function(x, lim) {
  idx <- 1L+round(200*pmax(0,pmin(1,(x+lim)/(2*lim))))
  ans <- rep("#E0E0E0",length(x)); good <- is.finite(x)
  ans[good] <- pal[idx[good]]; ans
}
panel_title <- function(letter, label) title(main=paste(letter,label),adj=0,
                                             line=.45,cex.main=1.05,font.main=2)
# Heatmap with symmetric color limits, missing values gray, stars for FDR.
heat <- function(mat, sig, labels, cols, lim, key, letter, heading, tier=NULL) {
  nr <- nrow(mat); nc <- ncol(mat)
  plot.new()
  plot.window(xlim=c(.5,nc+.5),ylim=c(.5,nr+.5),xaxs="i",yaxs="i")
  for(i in seq_len(nr)) for(j in seq_len(nc)) {
    yy <- nr+1-i; val <- mat[i,j]
    rect(j-.5,yy-.5,j+.5,yy+.5,col=effect_color(val,lim),border="white",lwd=.5)
    if(isTRUE(sig[i,j])) text(j,yy,"*",cex=.95,
       col=if(is.finite(val)&&abs(val)>.62*lim) "white" else "black")
    if(!is.finite(val)) text(j,yy,"NA",cex=.55,col="gray40")
  }
  axis(2,at=rev(seq_len(nr)),labels=labels,las=1,tick=FALSE,cex.axis=.72,line=-.35)
  axis(1,at=seq_len(nc),labels=cols,tick=FALSE,cex.axis=.78,line=-.4)
  if(!is.null(tier)) {
    breaks <- which(tier[-nr]!=tier[-1L])
    if(length(breaks)) abline(h=nr-breaks+.5,col="gray45",lwd=.6)
  }
  box(lwd=.6); panel_title(letter,heading)
  # Compact color key in a separate line below the column labels.
  usr <- par("usr"); x <- seq(usr[1]+.07*diff(usr[1:2]),usr[1]+.48*diff(usr[1:2]),length.out=202)
  yy <- usr[3]-.13*diff(usr[3:4])
  rect(x[-202],yy,x[-1],yy+.035*diff(usr[3:4]),col=pal,border=NA,xpd=NA)
  text(c(x[1],mean(range(x)),tail(x,1)),yy-.035*diff(usr[3:4]),
       labels=c(sprintf("-%g",lim),"0",sprintf("+%g",lim)),cex=.62,xpd=NA)
  text(usr[1]+.55*diff(usr[1:2]),yy+.015*diff(usr[3:4]),key,adj=0,cex=.65,xpd=NA)
}
draw <- function() {
  par(mfrow=c(2,2),oma=c(.2,.2,.2,.2),mgp=c(1.65,.5,0),
      tcl=-.2,cex=.84,las=1,family="sans")
  # A: every eligible gene, highlighted tiers; colors here encode tier, not sign.
  par(mar=c(3.4,3.5,2.3,.8))
  x <- z$C1_log2FC; y <- z$C2_log2FC
  lim <- range(c(x[ok],y[ok]))
  plot(x[ok],y[ok],type="n",xlim=lim,ylim=lim,
       xlab="C1 log2FC",ylab="C2 log2FC",cex.lab=.95)
  abline(h=0,v=0,col="grey75"); abline(0,1,lty=2,col="grey55")
  other <- ok & !z$level1 & !z$level2
  points(x[other],y[other],pch=16,cex=.24,col=adjustcolor(gray,alpha.f=.46))
  points(x[z$level2],y[z$level2],pch=17,cex=.48,col=blue)
  points(x[z$level1],y[z$level1],pch=16,cex=.52,col=red)
  panel_title("A","Baseline concordance")
  legend("topleft",legend=c(sprintf("rho = %.3f; n = %s",s$spearman_rho,format(s$eligible,big.mark=",",trim=TRUE)),
                             sprintf("Same direction: %.1f%%",s$same_direction_pct)),
         bty="n",cex=.75,text.col="black")
  legend("bottomright",c(sprintf("Level 1 (n=%d)",s$level1),sprintf("Level 2 (n=%d)",s$level2),"Other"),pch=c(16,17,16),
         col=c(red,blue,gray),pt.cex=c(.8,.8,.7),bty="n",cex=.72)
  # B: balanced display, not a claim that selected rows are all conserved genes.
  par(mar=c(4.4,6.2,2.3,.8))
  m <- as.matrix(genes[paste0(ids,"_log2FC")])
  q <- as.matrix(genes[paste0(ids,"_padj")])
  b_lim <- ceiling(max(abs(m),na.rm=TRUE))
  labels <- paste0(ifelse(genes$level1,"L1 ","L2 "),genes$gene)
  heat(m,is.finite(q)&q<.05,labels,ids,b_lim,"log2FC; * FDR < .05","B","Conserved gene responses",
       tier=genes$classification)
  # C: full rho scale prevents weak correlations appearing artificially large.
  # Reversal and coverage are shown as text with their actual denominators.
  par(mar=c(3.7,6.0,2.3,.8))
  plot.new(); plot.window(xlim=c(-1,2.15),ylim=c(.4,5.15),xaxs="i",yaxs="i")
  yy <- 4:1
  abline(v=0,col="grey60")
  segments(-1,.55,1,.55,col="grey50")
  axis(1,at=c(-1,-.5,0,.5,1),pos=.55,cex.axis=.72)
  axis(2,at=yy,labels=c("Anti-PD-1 P","Anti-PD-1 T","DKO P","DKO T"),tick=FALSE,las=1,cex.axis=.8,line=-.4)
  for(i in seq_len(4)) {
    r <- v$spearman_rho[i]
    if(is.finite(r)) {
      segments(0,yy[i],r,yy[i],lwd=3,col=if(r<0) blue else red)
      points(r,yy[i],pch=16,cex=.7,col=if(r<0) blue else red)
    }
    text(-.98,yy[i]+.26,sprintf("rho %+.3f",r),adj=0,cex=.69)
    text(1.03,yy[i]+.10,sprintf("%.1f%% (%d/%d)",v$reversal_pct[i],v$reversed[i],v$reversal_denominator[i]),adj=0,cex=.69)
    text(1.03,yy[i]-.18,sprintf("Coverage %d/%d",v$reference_signature_matched[i],v$reference_signature_total[i]),adj=0,cex=.63,col="grey35")
  }
  text(1.03,4.85,"Reversal (%)",adj=0,font=2,cex=.72)
  mtext("Spearman rho",side=1,line=2.2,at=0,cex=.8)
  panel_title("C","Independent-reference shifts")
  # D: same diverging colors, symmetric NES scale; no hiding nonsignificant NES.
  par(mar=c(4.4,7.4,2.3,.8))
  if(gsea_ok) {
    mat <- q <- matrix(NA_real_,nrow(paths),6L)
    for(i in seq_len(nrow(paths))) {
      d <- g[g$pathway==paths$pathway[i],,drop=FALSE]
      d <- d[match(ids,d$comparison),,drop=FALSE]
      mat[i,] <- d$NES; q[i,] <- d$padj
    }
    # Short display labels only; original pathway IDs remain in the audit.
    short <- c(HALLMARK_E2F_TARGETS="E2F targets",
      HALLMARK_TNFA_SIGNALING_VIA_NFKB="TNF\u03b1/NF-\u03baB",
      HALLMARK_MYC_TARGETS_V1="MYC targets V1",
      HALLMARK_G2M_CHECKPOINT="G2M checkpoint",
      HALLMARK_MTORC1_SIGNALING="mTORC1 signaling",
      HALLMARK_IL2_STAT5_SIGNALING="IL-2/STAT5",
      HALLMARK_INTERFERON_GAMMA_RESPONSE="IFN-\u03b3 response",
      HALLMARK_ALLOGRAFT_REJECTION="Allograft rejection",
      HALLMARK_APOPTOSIS="Apoptosis", HALLMARK_GLYCOLYSIS="Glycolysis")
    lab <- tools::toTitleCase(tolower(gsub("_"," ",sub("^HALLMARK_","",paths$pathway))))
    mapped <- unname(short[paths$pathway]); lab[!is.na(mapped)] <- mapped[!is.na(mapped)]
    heat(mat,is.finite(q)&q<.05,lab,ids,ceiling(max(abs(mat),na.rm=TRUE)),
         "NES; * FDR < .05","D","Hallmark enrichment")
  } else {
    plot.new()
    # No substitute results; the empty quadrant explicitly records optional omission.
    text(.5,.55,"Optional GSEA panel omitted",cex=.9)
  }
}
# 4. Vector PDF for the report and 300 dpi PNG for review.
# Device closure is guaranteed if plotting fails.
save_plot <- function(file, format) {
  if(format=="pdf") grDevices::cairo_pdf(file,width=7,height=6.4,family="sans")
  else grDevices::png(file,width=7,height=6.4,units="in",res=300,type="cairo")
  on.exit(grDevices::dev.off(),add=TRUE)
  draw()
}
save_plot(file.path(figs,"Figure1.pdf"),"pdf")
save_plot(file.path(figs,"Figure1.png"),"png")
caption <- paste(
  "Figure 1. Cross-study conservation and intervention-associated modulation of CD8+ T-cell exhaustion.",
  "A: Baseline log2 fold changes (terminal versus progenitor) for all eligible matched genes; dashed line, identity; directional agreement uses nonzero pairs.",
  "B: Up to three genes per evidence tier and baseline direction, ranked by the smaller absolute log2 fold change across studies; ties resolved alphabetically. L1 and L2 denote baseline evidence levels. The same selected genes are displayed across C1–C6 using the approved one-to-one gene mapping; intervention effects do not influence selection. Blue/red indicate negative/positive log2 fold changes; asterisks indicate within-contrast FDR < 0.05. Gray NA denotes unavailable estimates. C1/C2: terminal versus progenitor baseline; C3/C4: anti-PD-1 versus control P/T; C5/C6: DKO versus WT P/T.",
  "C: Genome-wide Spearman correlations against independent references (C2 for C3/C4; C1 for C5/C6); reversal percentages include zero effects in the eligible denominator. Coverage is matched reference genes / original prioritized reference genes. P, progenitor-associated; T, terminal-associated.",
  if(gsea_ok) "D: Up to ten Hallmark sets ranked by number of FDR-significant contrasts, maximum absolute significant NES, then pathway name. All six NES values are shown. Asterisks indicate within-contrast FDR < 0.05; gray NA denotes unavailable values." else "Optional GSEA omitted; core panels remain reproducible."
)
writeLines(caption,file.path(figs,"Figure1_caption.txt"))
writeLines(capture.output(sessionInfo()),file.path(out,"visualization_sessionInfo.txt"))
message("Stage 07 complete: Figure1.pdf, Figure1.png, caption and selection tables. Panel D included: ",gsea_ok)
