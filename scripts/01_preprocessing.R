# BIOM 5350 final project -- 01: preprocessing
# Run from the repository root. No external R packages required.
# Original count values are preserved; pairing and GSE242051 provenance remain provisional.

# 1. Paths and input inventory
 data_dir <- path.expand(Sys.getenv("PROJECT_DATA_DIR", "~/P00_Final_Project_Data"))
files <- c(raw1="GSE123235_rawCount_cleaned_merged.txt.gz",
           normalized1="GSE123235_normalizedCount_cleaned_merged.txt.gz",
           geo1="GSE123235_series_matrix.txt.gz",
           raw2="GSE242051_mouse_5Seq_TT2.txt.gz",
           geo2="GSE242051_series_matrix.txt.gz")
paths <- setNames(file.path(data_dir, files), names(files))
if (any(!file.exists(paths))) stop("Missing input files: ", paste(paths[!file.exists(paths)], collapse="; "))
if (!file.exists("documentation/implementation_plan.md")) stop("Run from repository root containing documentation/implementation_plan.md")
for (d in c("metadata", "results/tables")) dir.create(d, recursive=TRUE, showWarnings=FALSE)

# 2. Import count matrices without changing values or gene symbols.
read_counts <- function(path, expected_genes, expected_samples, allow_summary_row=FALSE) {
  x <- read.delim(gzfile(path), header=TRUE, check.names=FALSE,
                  quote="", comment.char="", colClasses="character", na.strings=NULL)
  genes <- x[[1]]
  if (anyNA(genes) || anyDuplicated(genes)) stop("Invalid gene IDs: ", path)
  if (anyDuplicated(names(x)[-1]) || any(!nzchar(names(x)[-1]))) stop("Invalid sample IDs: ", path)
  m <- as.matrix(x[-1])
  suppressWarnings(storage.mode(m) <- "double")
  rownames(m) <- genes
  if (!identical(dim(m), c(as.integer(expected_genes), as.integer(expected_samples)))) stop("Unexpected matrix dimensions: ", path)
  if (any(!is.finite(m)) || any(m < 0) || any(m != floor(m))) stop("Invalid count values: ", path)
  if (any(m > .Machine$integer.max)) stop("Count exceeds R integer range: ", path)
  storage.mode(m) <- "integer" # exact conversion after integer-value validation; no rounding
  # Only the documented GSE242051 final summary row may be excluded.
  empty <- which(!nzchar(genes))
  excluded <- data.frame(input_row=integer(), gene_id=character(), reason=character(),
                         stringsAsFactors=FALSE)
  if (length(empty)) {
    if (!allow_summary_row || length(empty)!=1L || empty!=nrow(m))
      stop("Unexpected empty gene IDs: ", path)
    if (!all(m[empty, ] == colSums(m[-empty, , drop=FALSE])))
      stop("Unidentified final row does not equal gene-count column sums: ", path)
    excluded <- data.frame(input_row=empty, gene_id=genes[empty],
                           reason="Unidentified final row; equals column sums of identified genes",
                           as.data.frame(m[empty,,drop=FALSE], check.names=FALSE),
                           check.names=FALSE, row.names=NULL)
    m <- m[-empty,,drop=FALSE]
  } else if (allow_summary_row) {
    stop("Expected documented GSE242051 summary row not found: ", path)
  }
  list(counts=m, excluded=excluded, original_rows=expected_genes)
}
input1 <- read_counts(paths[["raw1"]], 23334, 20)
input2 <- read_counts(paths[["raw2"]], 24977, 8, allow_summary_row=TRUE)
raw1 <- input1$counts
raw2 <- input2$counts

# 3. Read GEO metadata fields for direct sample verification.
read_geo <- function(path, expected_n) {
  lines <- readLines(gzfile(path), warn=FALSE)
  fields <- strsplit(lines[startsWith(lines, "!Sample_")], "\t", fixed=TRUE)
  get_field <- function(key, prefix=NULL) {
    hits <- Filter(function(z) z[1] == key, fields)
    if (!is.null(prefix)) hits <- Filter(function(z) startsWith(sub('^"', '', z[2]), prefix), hits)
    if (length(hits) != 1L) stop("Missing or ambiguous GEO field: ", key, " ", prefix)
    v <- sub('"$', '', sub('^"', '', hits[[1]][-1]))
    if (length(v) != expected_n) stop("Unexpected GEO field length: ", key)
    v
  }
  list(title=get_field("!Sample_title"), accession=get_field("!Sample_geo_accession"), field=get_field)
}
g1 <- read_geo(paths[["geo1"]], 54)
g2 <- read_geo(paths[["geo2"]], 8)

# 4. Construct metadata from approved sample assignments, not expression patterns.
m1 <- data.frame(sample_id=c("Tumor_C1_tet_Slam","Tumor_C2_tet_Slam","Tumor_C1_tet_Tim3","Tumor_C2_tet_Tim3",
                             "Tumor_P1_tet_Slam","Tumor_P2_tet_Slam","Tumor_P1_tet_Tim3","Tumor_P2_tet_Tim3"),
                 treatment=rep(c("Control","Anti_PD1"), each=4),
                 cell_state=rep(rep(c("Progenitor","Terminal"), each=2),2),
                 biological_replicate=c("C1","C2","C1","C2","P1","P2","P1","P2"),
                 pairing_status="inferred", stringsAsFactors=FALSE)
m2 <- data.frame(sample_id=c("WT_PD1pos_1","WT_PD1pos_2","WT_Tim3posPD1pos_1","WT_Tim3posPD1pos_2",
                             "DKO_PD1pos_1","DKO_PD1pos_2","DKO_Tim3posPD1pos_1","DKO_Tim3posPD1pos_2"),
                 genotype=rep(c("WT","DKO"), each=4),
                 cell_state=rep(rep(c("Progenitor","Terminal"), each=2),2),
                 biological_replicate=c("WT1","WT2","WT1","WT2","DKO1","DKO2","DKO1","DKO2"),
                 pairing_status="inferred", stringsAsFactors=FALSE)

# 5. Cross-check labels against GEO titles and sample characteristics.
# GSE123235: GEO technical entries map to the already merged count columns.
subtypes <- g1$field("!Sample_characteristics_ch1", "cell subtype:")
merged_names <- sub("_[A-Z][0-9]+_TechRep[0-9]+$", "", g1$title)
stopifnot(setequal(unique(merged_names), colnames(raw1)))
m1$geo_accessions <- vapply(seq_len(nrow(m1)), function(i) {
  idx <- which(merged_names == m1$sample_id[i])
  if (!length(idx)) stop("No GEO match: ", m1$sample_id[i])
  desc <- subtypes[idx]
  treatment <- if (m1$treatment[i]=="Control") "isotype control" else "anti-PD-1"
  state <- if (m1$cell_state[i]=="Progenitor") "Slamf6+Tim-3-" else "Slamf6-Tim-3+"
  replicate <- paste0("biologic replicate #", substring(m1$biological_replicate[i],2))
  stopifnot(all(grepl("siinfekl-tetramer+", tolower(desc), fixed=TRUE)),
            all(grepl(treatment, desc, fixed=TRUE)), all(grepl(state, desc, fixed=TRUE)),
            all(grepl(replicate, desc, fixed=TRUE)))
  paste(g1$accession[idx], collapse=";")
}, character(1))
# GSE242051: verify exact GEO title, genotype and cell phenotype for each sample.
genotypes <- g2$field("!Sample_characteristics_ch1", "genotype:")
cell_types <- g2$field("!Sample_characteristics_ch1", "cell type:")
m2$geo_accessions <- vapply(seq_len(nrow(m2)), function(i) {
  geno <- if (m2$genotype[i]=="WT") "WT" else "Nr4a dKO"
  state <- if (m2$cell_state[i]=="Progenitor") "Tim3-" else "Tim3+"
  rep_no <- sub(".*_", "", m2$sample_id[i])
  title <- paste0("vivo ", geno, " PD1+", state, " CD8 T cell rep", rep_no)
  idx <- which(g2$title == title)
  stopifnot(length(idx)==1L,
            genotypes[idx] == if (geno=="WT") "genotype: WT" else "genotype: NR4aDKO",
            cell_types[idx] == paste0("cell type: CD8+PD1+",state," TIL"))
  g2$accession[idx]
}, character(1))
stopifnot(setequal(m2$sample_id,colnames(raw2)))

# 6. Select, align and filter each dataset independently.
prepare <- function(raw, meta, condition, dataset, original_rows, excluded_rows) {
  stopifnot(!anyDuplicated(meta$sample_id), all(meta$sample_id %in% colnames(raw)),
            all(table(meta[[condition]], meta$cell_state)==2L),
            all(table(meta$biological_replicate,meta$cell_state)==1L))
  selected <- raw[, meta$sample_id, drop=FALSE]
  rownames(meta) <- meta$sample_id
  stopifnot(identical(colnames(selected),rownames(meta)), all(colSums(selected)>0))
  keep <- rowSums(selected >= 10L) >= 2L
  filtered <- selected[keep,,drop=FALSE]
  stopifnot(nrow(filtered)>0, identical(colnames(filtered),rownames(meta)))
  summary <- data.frame(dataset=dataset, original_rows=original_rows, excluded_invalid_id_rows=excluded_rows,
                        valid_genes=nrow(raw), original_samples=ncol(raw),
                        selected_samples=ncol(selected), retained_genes=nrow(filtered),
                        removed_low_expression=sum(!keep))
  stopifnot(original_rows == excluded_rows + nrow(filtered) + sum(!keep))
  list(selected_counts=selected, filtered_counts=filtered, metadata=meta,
       excluded_samples=setdiff(colnames(raw), meta$sample_id), summary=summary)
}
p1 <- prepare(raw1,m1,"treatment","GSE123235",input1$original_rows,nrow(input1$excluded))
p2 <- prepare(raw2,m2,"genotype","GSE242051",input2$original_rows,nrow(input2$excluded))

# 7. Save validated intermediate objects and audit records.
# RDS retains exact identifiers and count values for later R scripts.
for (p in list(p1,p2)) {
  id <- p$summary$dataset
  write.csv(p$metadata, file.path("metadata",paste0(id,"_samples.csv")), row.names=FALSE)
  saveRDS(p, file.path("results/tables",paste0(id,"_preprocessed.rds")))
}
summary <- rbind(p1$summary,p2$summary)
write.csv(summary,"results/tables/preprocessing_summary.csv",row.names=FALSE)
write.csv(data.frame(file=unname(files),md5=unname(tools::md5sum(paths))),
          "results/tables/input_checksums.csv",row.names=FALSE)
write.csv(input2$excluded,"results/tables/GSE242051_excluded_rows.csv",row.names=FALSE)
provenance <- data.frame(sample_id=colnames(raw2),
                         valid_gene_count_sum=colSums(raw2),
                         maximum_valid_gene_count=apply(raw2,2,max),
                         row.names=NULL)
write.csv(provenance,"results/tables/GSE242051_count_provenance.csv",row.names=FALSE)
print(summary,row.names=FALSE)
cat("\nGSE242051 excluded final summary row: 1; verified against column sums.\n")
print(provenance,row.names=FALSE)
cat("\nExcluded GSE123235 samples:\n",paste(p1$excluded_samples,collapse="\n"),"\n")
cat("\nGSE242051 count provenance: provisional; valid-gene sums vary and exceed 1 million; GEO TPM statement unresolved. Original values unchanged.\n")
cat("Pairing status: inferred for both datasets.\n")
cat("Preprocessing completed. No normalization or QC plots performed.\n")
