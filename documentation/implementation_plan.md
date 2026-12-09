# Analytical Implementation Plan

**Course:** BIOM/CIS/MTR 5350 — Final Project (2026)  
**Student:** Zewan Li  
**Project:** Comparative Transcriptomic Analysis of CD8+ T-Cell Exhaustion and Its Modulation by PD-1 Blockade and NR4a1/2 Deletion in the Tumor Microenvironment  
**Date:** December 9, 2026  
**Status:** Approved by the student on December 9, 2026; all eleven analytical decisions confirmed. Repository setup and preprocessing completed in CoCalc, as confirmed by the student on December 9, 2026. QC, differential expression, cross-dataset analysis and intervention results reviewed and approved by the student; optional GSEA completed successfully in CoCalc and reviewed; final visualization regenerated and approved by the student; full clean-clone reproduction passed on December 9, 2026 (student-reported; 8/8 key CSV comparisons matched byte-for-byte); reproducibility verification accepted by the student. Optional GSEA failure and skip handling are implemented but not independently execution-tested. AI chat-history organization remains pending.

## 1. Research question and hypothesis

**Research question:** Which transcriptional signatures are conserved between progenitor-associated and terminally exhausted CD8+ T cells across independent tumor studies, and how are these signatures modulated by anti-PD-1 treatment and NR4a1/2 deletion?

**Hypothesis:** Progenitor-associated and terminally exhausted CD8+ T cells exhibit conserved transcriptional differences. Terminal-associated cells are expected to show increased expression of exhaustion-associated genes and decreased expression of stemness-associated genes. Anti-PD-1 treatment and NR4a1/2 deletion may differentially modulate these signatures, potentially shifting selected transcriptional programs toward a progenitor-associated pattern. These are testable expectations, not predetermined results.

The original single-dataset comparison is expanded into an independent cross-study assessment and intervention analysis. The objective is course-level integrative novelty, not a claim that this comparison has never been published.

### Specific aims

1. Identify conserved exhaustion-associated transcriptional signatures in untreated/control populations.
2. Quantify intervention-associated expression changes separately within each cell state using independent reference signatures.
3. Explore biological pathways underlying these changes through secondary pre-ranked GSEA, after completing the core analysis.

## 2. Datasets and sample selection

Both studies provide mouse bulk RNA-seq data from B16-OVA tumor-associated CD8+ T cells. Their sorting strategies and experimental systems differ; corresponding cell states are biologically related but not assumed identical.

### 2.1 Input files

The student has placed five files in `~/P00_Final_Project_Data/`. The pipeline will read from this configurable directory without modifying the original files. The expected CoCalc filenames are listed below without download-copy suffixes; their presence must be checked before execution.

| File (expected CoCalc filename) | Dimensions / entries | Use |
|---|---|---|
| `GSE123235_rawCount_cleaned_merged.txt.gz` | 23,334 genes × 20 samples | Primary count input |
| `GSE123235_normalizedCount_cleaned_merged.txt.gz` | 13,012 genes × 20 samples | Supplementary reference only; not DESeq2 input |
| `GSE123235_series_matrix.txt.gz` | 54 sequencing entries | Sample and processing metadata |
| `GSE242051_mouse_5Seq_TT2.txt.gz` | 24,977 rows × 8 samples (24,976 genes + 1 summary row) | Provisional count input |
| `GSE242051_series_matrix.txt.gz` | 8 entries | Sample and processing metadata |

### 2.2 GSE123235: anti-PD-1 treatment

Source: [GEO GSE123235](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123235); Miller et al., *Nature Immunology* (2019), [Subsets of exhausted CD8+ T cells differentially mediate tumor control and respond to checkpoint blockade](https://doi.org/10.1038/s41590-019-0312-6).

Primary analysis will include only the eight tumor-antigen-specific tetramer-positive samples, two per condition. The four chronic LCMV samples and eight broader DP tumor samples are excluded to maintain focus on tumor antigen-specific cells and avoid treating potentially non-independent populations as additional replicates. Broader-population sensitivity analysis was discussed as optional, not a required deliverable.

| Condition | Cell state | Exact count-matrix columns | Inferred biological units |
|---|---|---|---|
| Isotype control | Tpex (SLAMF6+ TIM-3−) | `Tumor_C1_tet_Slam`, `Tumor_C2_tet_Slam` | C1, C2 |
| Isotype control | Tex-term (SLAMF6− TIM-3+) | `Tumor_C1_tet_Tim3`, `Tumor_C2_tet_Tim3` | C1, C2 |
| Anti-PD-1 | Tpex | `Tumor_P1_tet_Slam`, `Tumor_P2_tet_Slam` | P1, P2 |
| Anti-PD-1 | Tex-term | `Tumor_P1_tet_Tim3`, `Tumor_P2_tet_Tim3` | P1, P2 |

The original study describes biologically independent pooled samples. GEO metadata explicitly states that technical-replicate counts were averaged and rounded to the nearest integer. The 54 sequencing entries must not be treated as independent replicates. We will use the deposited merged counts unchanged, recognizing that averaged counts are not equivalent to original summed read counts. Pairing of cell states within C1/C2 and P1/P2 is inferred from identifiers, not confirmed by exact mouse-to-pool records.

### 2.3 GSE242051: NR4a1/2 double knockout (DKO)

Source: [GEO GSE242051](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242051); [associated Cell Reports publication (2024)](https://pubmed.ncbi.nlm.nih.gov/38451819/).

All eight samples will be included. The study uses an adoptive transfer system in tumor-bearing recipient mice. The metadata indicates that PD-1+ TIM-3− and PD-1+ TIM-3+ CD8+ TILs were isolated from each implanted mouse on day 10 after transfer. Replicate-number matching is therefore plausible, but explicit individual mouse IDs are unavailable.

| Genotype | Cell state | Exact count-matrix columns | Inferred biological units |
|---|---|---|---|
| WT | Progenitor-associated (PD-1+ TIM-3−) | `WT_PD1pos_1`, `WT_PD1pos_2` | WT1, WT2 |
| WT | Terminal-associated (PD-1+ TIM-3+) | `WT_Tim3posPD1pos_1`, `WT_Tim3posPD1pos_2` | WT1, WT2 |
| DKO | Progenitor-associated | `DKO_PD1pos_1`, `DKO_PD1pos_2` | DKO1, DKO2 |
| DKO | Terminal-associated | `DKO_Tim3posPD1pos_1`, `DKO_Tim3posPD1pos_2` | DKO1, DKO2 |

### 2.4 Count provenance discrepancy

GSE242051 GEO processing metadata describes gene tag numbers used as count data, but its supplementary-file description states that raw reads were TPM-normalized. After excluding the verified unidentified summary row, the 24,976 valid gene rows contain non-negative integers, a maximum gene count of 507,252, and column sums of 1,944,999–13,418,762. The earlier maximum of 13,418,762 and column sums of 3.89–26.84 million included the summary row and are superseded. Valid-gene totals vary and exceed one million, which is inconsistent with ordinary complete-library TPM values. These observations strongly support, but do not prove, the unnormalized-count interpretation.

**Approved decision:** Use DESeq2 provisionally with the supplied matrix unchanged. Do not round, rescale, or otherwise force compatibility. Definitive provenance remains unresolved; seek author clarification or independently verified counts if available. The full original methods have not been independently confirmed in the planning discussion. If the matrix is established to be normalized rather than count data, pause and revisit the method with the student rather than silently substitute an analysis.

## 3. Analytical decision register

The following decisions reflect the student's explicit approvals during the AI-assisted discussion. They are not claims that the pipeline has already been executed.

| Decision | Agreed approach | Rationale |
|---|---|---|
| 1. Sample selection | Eight tetramer-positive GSE123235 samples; all eight GSE242051 samples | Comparable tumor-associated populations; avoid pseudoreplication |
| 2. Biological units | Pair cell-state contrasts within inferred biological units; separate intervention contrasts | Account for likely within-unit dependence |
| 3. Statistical design | Six separate DESeq2 models; unpaired sensitivity analyses for C1/C2 | Avoid confounding treatment with unique mouse/pool identity |
| 4. Preprocessing and QC | At least 10 counts in at least two samples per selected dataset; no PCA-only exclusions | Preserve condition-specific genes while reducing low-count noise |
| 5. Significance | FDR < 0.05, absolute log2FC ≥ 1; three levels of evidence | Balance statistical rigor and limited power |
| 6. Gene matching | Exact case-sensitive mouse symbols, documented alias correction, exclude ambiguous matches | Transparent cross-study alignment |
| 7. Conservation | Compare log2FC, Spearman correlation, directional agreement and prioritized conserved genes | Compare within-study effects rather than expression scales |
| 8. Intervention | Independent reference from the other dataset; Spearman and directional reversal | Avoid shared-control mathematical coupling |
| 9. GSEA | Optional secondary pre-ranked Hallmark GSEA with fgsea | Interpret coordinated gene-level effects |
| 10. Visualization | Main multi-panel figure A–C, add D if GSEA succeeds; QC supplementary | Fit the three-page report and focus on the research question |
| 11. Reproducibility | Modular R scripts, one run_all.R entry point, validation and clean-clone test | Enable end-to-end reproduction by grader |

The student selected R and DESeq2 based on prior course experience and approved provisional use for GSE242051 after discussing the count provenance discrepancy. No additional analytical decisions are established by this consolidation.

## 4. Data preprocessing and quality control

Process each dataset independently; do not merge count matrices or directly batch-correct expression across studies.

1. Read compressed count matrices and metadata; verify dimensions, unique gene identifiers, non-negative integer values and absence of missing entries.
2. Construct sample metadata tables with exact column identifiers, condition, cell state and inferred replicate identifiers. Verify inclusion and exclusion against GEO metadata and align sample order exactly with count columns.
3. Assess library sizes and detected gene counts per sample to flag potential sequencing-depth or composition issues.
4. Independently filter each selected eight-sample matrix: retain genes with at least 10 raw counts in at least two samples. Record numbers retained and removed. This threshold accommodates two replicates per condition and preserves genes expressed primarily in one condition. Low-count genes yield unstable estimates, limited power and unnecessary multiple testing.
5. Use DESeq2 normalization for differences in library size/composition and variance-stabilizing transformation (VST) for PCA and sample correlation heatmaps. Transformed values are for QC/visualization only, not model input.
6. Inspect PCA, correlation, library size and gene detection together. Do not remove samples solely because of PCA separation. Any proposed exclusion requires evidence, documentation and student review.

### 4.1 Approved preprocessing amendment (December 9, 2026)

The original GSE242051 matrix contains one empty gene identifier at row 24,977. Its eight values (7,828,156; 4,801,738; 5,519,221; 1,944,999; 5,489,394; 13,418,762; 5,256,474; 5,609,692) exactly equal the column sums of the 24,976 identified genes. The student approved exclusion of this verified summary row before low-expression filtering, with the original file unchanged. The revised preprocessing script rejects unexpected invalid IDs and separately logs this exclusion in `results/tables/GSE242051_excluded_rows.csv`; corrected count diagnostics are recorded in `results/tables/GSE242051_count_provenance.csv`.

| Accounting | GSE123235 | GSE242051 |
|---|---:|---:|
| Original rows | 23,334 | 24,977 |
| Summary rows excluded | 0 | 1 |
| Valid genes | 23,334 | 24,976 |
| Selected samples | 8 | 8 |
| Low-expression genes removed | 12,876 | 11,348 |
| Retained genes | 10,458 | 13,628 |

The student reported successful execution of `01_preprocessing.R` in CoCalc and verified all eight expected output files. The terminal screenshot shows completion and the eight files; the retained counts were confirmed by the student and independently checked against the uploaded matrices. No other analytical decisions were changed.

The count matrices after filtering are used to construct comparison-specific DESeq2 objects. Record all-zero or otherwise non-estimable genes in each subset; do not impute effect sizes or significance.

## 5. Statistical models and primary contrasts

DESeq2 models counts using a negative binomial framework and estimates dispersion by borrowing information across genes. Each comparison will be fitted independently with its relevant four samples. DESeq2 normalization and dispersion estimation will use the samples in that model. No combined cross-study model or primary interaction model is planned.

| ID | Dataset | Numerator versus denominator | Design formula | n | Residual df |
|---|---|---|---|---:|---:|
| C1 | GSE123235 | Control Tex-term vs control Tpex | `~ biological_replicate + cell_state` | 4 | 1 |
| C2 | GSE242051 | WT TIM-3+ vs WT TIM-3− | `~ biological_replicate + cell_state` | 4 | 1 |
| C3 | GSE123235 | Anti-PD-1 vs control in Tpex | `~ treatment` | 4 | 2 |
| C4 | GSE123235 | Anti-PD-1 vs control in Tex-term | `~ treatment` | 4 | 2 |
| C5 | GSE242051 | DKO vs WT in TIM-3− | `~ genotype` | 4 | 2 |
| C6 | GSE242051 | DKO vs WT in TIM-3+ | `~ genotype` | 4 | 2 |

The paired models control for inferred pool/mouse variation. Treatment/genotype groups are not established as paired across biological units; including a unique unit identifier with intervention would confound the intervention effect. Separate models preserve the intended comparisons but have limited residual degrees of freedom.

For C1 and C2, fit additional unpaired models (`~ cell_state`) using the same four samples and filtering criteria. Compare effect directions and estimates with paired results and document sensitivity to inferred pairing.

### 5.1 Significance and effect size

- Use DESeq2 Wald results and Benjamini–Hochberg adjusted p-values within each contrast.
- Retain default independent filtering when extracting results.
- Define statistically significant genes as FDR < 0.05; prioritize DEGs with absolute log2FC ≥ 1 (at least twofold estimated difference).
- The effect-size cutoff is a prioritization rule, not a formal test that the true effect exceeds twofold.
- Genes with missing adjusted p-values cannot qualify as significant; genes lacking valid effect estimates are excluded from effect-size comparisons.
- Report complete result tables, including effect estimates, Wald statistics, p-values and adjusted p-values. Do not relax cutoffs after inspecting results.

## 6. Gene matching and conservation analysis

Both original matrices use mouse gene symbols with no duplicated row identifiers. Preliminary inspection found 16,422 exact shared symbols before filtering (6,912 unique to GSE123235 and 8,555 unique to GSE242051). The final eligible gene universe will be determined during implementation.

Match exact case-sensitive symbols after independent analysis. Where necessary, verify unmatched symbols against mouse annotations (MGI or org.Mm.eg.db), preserve original identifiers and document one-to-one corrections in a mapping table. Exclude ambiguous or unresolved mappings from direct comparison, including mappings that would create duplicate canonical identifiers. Retain dataset-specific genes in independent DE and pathway analyses; never replace absent genes with zero expression. Annotation resource/version and exact mapping implementation remain to be recorded.

Compare baseline C1 and C2 log2FC (terminal minus progenitor) rather than normalized expression across studies. Within-study relative effects reduce dependence on different sequencing scales, although biological and technical heterogeneity remain.

### 6.1 Three levels of evidence

| Level | Criteria | Interpretation |
|---|---|---|
| 1 | FDR < 0.05 and absolute log2FC ≥ 1 in both baseline contrasts, same direction | High-confidence conserved DEGs under the operational definition |
| 2 | FDR < 0.05 in only one baseline contrast, absolute log2FC ≥ 1 in both, same direction | Candidate conserved genes, not independently statistically validated |
| 3 | All eligible shared genes with valid log2FC regardless of significance | Genome-wide concordance; not a mutually exclusive gene category |

Opposite-direction genes are not classified as conserved Level 1 or 2. The thresholds do not constitute a formal joint FDR guarantee for the selected conserved set.

Calculate Spearman correlation between C1 and C2 effects, report the number of matched eligible genes and the proportion changing in the same direction. A positive correlation suggests agreement in ranked transcriptional effects; near zero suggests limited monotonic agreement; a negative value suggests opposing patterns. Correlation does not establish individual gene conservation. Emphasize effect size over nominal correlation p-values because genes are dependent and biological replication is limited.

## 7. Intervention analysis

Use an independent baseline signature from the other study to avoid correlations arising from shared control samples. Keep the analysis separate for each cell state.

| Intervention contrast | Independent reference |
|---|---|
| C3: Anti-PD-1 in Tpex | C2: WT terminal-associated vs progenitor-associated |
| C4: Anti-PD-1 in Tex-term | C2 |
| C5: DKO in TIM-3− | C1: control Tex-term vs Tpex |
| C6: DKO in TIM-3+ | C1 |

**Primary metric:** Spearman correlation between independent reference log2FC and intervention log2FC across eligible shared genes. Negative correlation indicates effects tending to oppose the terminal-associated signature; positive correlation indicates effects tending to follow it; near-zero correlation indicates limited monotonic association.

**Supplementary metric:** Directional reversal percentage, calculated as 100 × (number of eligible reference-signature genes changing in the opposite direction under intervention / number of eligible reference-signature genes evaluated). Select reference genes solely using the independent baseline contrast's FDR < 0.05 and absolute log2FC ≥ 1 thresholds; do not select them based on intervention significance. Report the denominator. A finite zero intervention effect is included in the primary denominator but not the numerator; a nonzero-only percentage is supplementary. Missing/non-finite effects and unmatched genes are excluded and separately accounted for. This denominator rule was approved by the student. If no eligible reference genes exist, report the metric as unavailable rather than zero.

Interpret these measures descriptively as transcriptional modulation. Opposing a terminal-associated signature does not establish lineage conversion, restored function, clinical benefit or therapeutic superiority. Cross-study differences in correlation coefficients are not a formal head-to-head intervention comparison. Separate state-specific contrasts also do not formally establish an intervention-by-state interaction.

**Verified intervention results and coverage limitation (student-approved):** C3/C4 evaluate 315 of 600 C2 reference genes (52.50%), whereas C5/C6 evaluate 422 of 477 C1 reference genes (88.47%). The unequal coverage (35.97 percentage points) limits comparison of reversal percentages and may introduce selection bias; evaluable genes need not represent the full signature. Spearman correlations for C3–C6 are −0.0280, 0.0329, 0.0166 and 0.0935; directional reversal percentages are 40.63%, 39.68%, 49.29% and 42.18%. Exact-match-only results are similar. These results do not show a substantial genome-wide shift toward the progenitor-associated signature.

## 8. Secondary pre-ranked GSEA

Complete the core analyses before attempting GSEA. If feasible in CoCalc, use `fgsea` with the mouse MSigDB Hallmark gene sets. Rank genes independently for each of C1–C6 using the signed DESeq2 Wald statistic. Test the complete Hallmark collection, not just pathways expected to support the hypothesis. Use valid gene identifiers/statistics and record the gene-set release, package version and settings.

Report normalized enrichment scores (NES) and adjusted p-values, using FDR < 0.05 for pathway significance. Positive NES indicates enrichment toward the upregulated end of the ranking; negative NES indicates enrichment toward the downregulated end. Potential interpretation themes include IL-2/STAT5 signaling, interferon gamma response, TNF/NF-kB signaling, glycolysis, oxidative phosphorylation, hypoxia and apoptosis.

GSEA is secondary and exploratory. It does not remove the limited biological replication or demonstrate functional pathway activity. Stage 06 implementation settings for review: pinned official mouse MH v2025.1.Mm gene-symbol GMT (50 sets), exact case-sensitive symbols, all finite signed Wald statistics including zeros, deterministic symbol order for ties, fgseaMultilevel with minSize 15 and maxSize 500 after overlap, standard two-sided score, eps 1e-10, one worker, fixed seeds 5351–5356 and BH FDR within each contrast. Report coverage and non-estimable sets; no msigdbr dependency. The visualization subset remains to be finalized. GSEA failure must not prevent reproduction of the core figure.

## 9. Visualization and deliverables

The main display item will be one multi-panel figure designed for a three-page report (including figures/tables; references excluded).

| Panel | Output | Priority |
|---|---|---|
| A | C1 versus C2 log2FC scatter plot with Spearman rho, matched gene count and directional agreement | Core |
| B | Log2FC heatmap of prioritized Level 1 and Level 2 conserved genes | Core |
| C | Independent-reference correlations for C3–C6, with directional reversal percentages | Core |
| D | Comparative Hallmark NES heatmap across C1–C6 | Secondary; include if GSEA succeeds and space permits |

Use consistent effect direction, colors, labels and significance annotations. The final heatmap row selection and display layout will be determined transparently after reviewing results, without selecting genes solely to support the hypothesis. If few or no conserved genes meet the thresholds, report that result rather than change the definition to populate a panel.

Supplementary repository outputs: library-size and gene-detection plots, PCA plots, sample correlation heatmaps, six volcano plots, paired/unpaired sensitivity plots, complete DE and GSEA tables (if completed), gene-mapping records, and cross-study/intervention metric tables. All plotted values must originate from pipeline outputs; no manually substituted or simulated results.

Final deliverables are the public cloneable GitHub repository, main figure and supplementary outputs, README, implementation plan, AI prompt/chat history, session information and a concise written report. The report will follow course specifications (maximum three pages, minimum 11-point font and 0.75-inch margins, references outside the limit).

## 10. Repository structure and execution

The approved structure is:

```text
CD8_Exhaustion_Project/
├── README.md
├── run_all.R
├── scripts/
│   ├── 01_preprocessing.R
│   ├── 02_quality_control.R
│   ├── 03_DESeq2.R
│   ├── 04_cross_dataset.R
│   ├── 05_intervention.R
│   ├── 06_GSEA.R
│   └── 07_visualization.R
├── metadata/
│   ├── GSE123235_samples.csv
│   └── GSE242051_samples.csv
├── results/
│   ├── tables/
│   ├── QC/
│   └── figures/
└── documentation/
    ├── implementation_plan.md
    ├── AI_chat_history.pdf
    └── sessionInfo.txt
```

The instructor will clone the repository into the CoCalc home directory, enter the repository directory and execute `Rscript run_all.R`. The entry point has been prepared; end-to-end execution remains to be tested in CoCalc. The entry point will check inputs and dependencies, create output directories, run preprocessing/QC, DESeq2 and sensitivity analyses, cross-study and intervention analyses, optional GSEA, and figure generation in order.

Use repository-relative output paths, configurable input directory (default `~/P00_Final_Project_Data/`), documented package versions, informative errors and fixed random seeds where applicable. Do not require pre-existing R objects or manually generated results. README will include GEO source links, actual file names, dependencies and installation instructions, execution instructions and expected outputs. Data remain in the designated CoCalc directory rather than being duplicated in GitHub. README documents package installation and the RUN_GSEA=false switch. Core failures stop execution; optional GSEA failure is recorded and visualization continues with Panels A–C.

## 11. Verification and acceptance criteria

| Component | Planned verification / acceptance check |
|---|---|
| Input files | Verify file names, dimensions, counts, missingness, uniqueness and checksums; preserve originals |
| Sample metadata | Cross-check exact sample identifiers, condition/state labels, sample counts and matrix-column order against GEO |
| Pairing | Check shared identifiers and within-unit assignments; explicitly label inferred pairings and compare unpaired sensitivity results |
| Models | Confirm factor reference levels, design matrix full rank, residual degrees of freedom, and successful model fitting |
| Contrasts | Verify numerator/denominator and positive/negative log2FC meanings for C1–C6 |
| QC and filtering | Confirm retained-gene counts, investigate anomalous samples, record exclusions only if separately justified |
| DE outputs | Inspect missing values, significant DEG counts, effect sizes and expected markers (e.g., Tcf7, Havcr2, Tox); unexpected findings must not be discarded merely for contradicting expectations |
| Gene matching | Check one-to-one mappings, eligible shared-gene counts and exclusion of ambiguous symbols |
| Conservation | Independently check Spearman and directional agreement calculations and Level 1/2 classification |
| Intervention | Verify C3/C4 use C2 and C5/C6 use C1; check reference selection, reversal denominators and effect directions |
| GSEA | If completed, verify rankings, gene-set versions, NES/FDR and output reproducibility |
| Figure | Trace all panel values to generated tables; verify labels and that the report figure matches pipeline output |
| End-to-end | Run from a fresh GitHub clone in CoCalc without prior results; verify core output generation and record R/package versions |

Implementation should be reviewed step by step by the student, who will understand and be able to explain the code, assumptions, statistical methods and results. The complete AI prompt/chat history and this plan will be included in the repository as required by the course. Changes to agreed analytical decisions must be discussed and documented before implementation or clearly labeled as subsequent amendments.

## 12. Assumptions, limitations and unresolved items

| Item | Status and implications |
|---|---|
| Biological replication | Only two biological units per condition; limited statistical power and dispersion information. Technical replicates cannot increase biological n. |
| Exact pairing | Inferred from identifiers and protocols, not fully confirmed. Paired models primary, unpaired C1/C2 sensitivity models required. |
| GSE123235 counts | Technical-replicate counts averaged and rounded by depositors; count-model assumptions may be imperfect. Use deposited matrix unchanged. |
| GSE242051 provenance | Numerical evidence supports counts rather than TPM, but conflicting GEO description persists. DESeq2 use is provisional. |
| Population equivalence | Different sorting definitions and adoptive transfer context limit strict equivalence of cell states. |
| Study heterogeneity | Independent normalization/effect comparisons reduce scale differences but do not eliminate protocol, biological or batch differences. |
| Bulk RNA-seq | Cannot resolve single-cell heterogeneity or demonstrate lineage conversion, functional recovery or pathway activity. |
| Statistical interpretation | Three-level framework is operational; gene dependence and small n limit inferential claims. GSEA and intervention concordance are exploratory. |
| Intervention comparability | No head-to-head therapeutic efficacy comparison or formal interaction test is planned. |
| Gene mapping and effect estimates | Stage 04 matching was approved; unshrunk DESeq2 estimates are retained. Stage 05 zero-effect denominator rule is approved. Reference signature coverage differs between interventions (52.50% versus 88.47%), limiting direct comparisons. |
| GSEA details | Optional; fgsea is reported installed in CoCalc. Pinned GMT retrieval and all six GSEA comparisons completed in CoCalc, as reported by the student; uploaded result tables independently reviewed. |
| Execution | CoCalc preprocessing, QC, DESeq2, cross-dataset and intervention results were reviewed and approved by the student. Optional GSEA completed successfully. Final figure generation and student approval are complete; full fresh-clone reproduction passed with all seven stages successful, Figure 1 including Panel D, and eight key CSVs matching byte-for-byte, as reported by the student. Optional failure and skip branches remain execution-unverified. |
| Course guidance | This plan follows the available BIOM/CIS/MTR 5350 final project specifications and the eleven student-approved decisions. The student reports that the instructor clarified that Modules 39 and 40 provide guidance for the final project and that reproducing their specific exercises is not required. The module materials themselves were not reviewed. |

## 13. Source records and approval

- BIOM/CIS/MTR 5350 2026 Final Project Specifications, sections I–IV (course document).
- [GSE123235 GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE123235) and uploaded series matrix/count files.
- [Miller et al. (2019)](https://doi.org/10.1038/s41590-019-0312-6).
- [GSE242051 GEO record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE242051) and uploaded series matrix/expression file.
- [GSE242051 associated publication](https://pubmed.ncbi.nlm.nih.gov/38451819/).
- AI-assisted analytical decision discussion (to be retained in `documentation/AI_chat_history.pdf`).

**Approval checkpoint:** All eleven methodological decisions were accepted during discussion. The student reviewed and explicitly approved this consolidated plan on December 9, 2026, and authorized proceeding with GitHub and CoCalc setup one step at a time. Any unresolved implementation settings requiring a methodological choice will be discussed with the student rather than decided retrospectively from the results.

## 14. Stage 06 verification and Stage 07 visualization amendment

The student reported successful GSEA execution and a rerun with identical significant pathway counts. All 300 pathway–comparison records were independently reviewed: 291 size-eligible records were estimated, nine were size-excluded, and 127 were significant at within-comparison FDR < 0.05 (C1–C6: 14, 26, 24, 33, 24, 6). The student reported 18 warnings involving tied Wald statistics (0.20–0.95% as reported by fgsea), potentially overestimated P-values with unavailable log2err, and the P-value estimation floor. The tables contain 26 estimated records with P = 1e-10 and missing log2err. Retain the original signed Wald statistics and eps = 1e-10 as requested. Tied ranks may affect enrichment, and numerical precision below the floor is unresolved; repeated significant counts do not establish robustness to different rankings. GSEA is exploratory and does not directly measure pathway activity.

Stage 07 display-only settings (student requested reproducible selection; display rules approved by the student): Panel A shows all eligible matched genes. Panel B shows up to three genes per Level 1/2 and baseline effect direction, ranked by the smaller absolute log2FC across C1/C2, then alphabetical gene name. Panel C displays independent-reference rho on a full -1 to +1 scale, reversal numerator/denominator and reference coverage. Panel D shows up to ten Hallmark sets ranked by number of significant contrasts, then maximum absolute significant NES, then alphabetical pathway name. All six NES values are shown, including nonsignificant results; missing values are not replaced by zero. Heatmaps use symmetric diverging scales and mark within-contrast FDR < 0.05. Figure dimensions are 7 x 6.4 inches, exported as PDF and 300 dpi PNG. These are display choices only; no statistical thresholds or original outputs are altered. Panel D is conditional on successful GSEA status and valid output. Selection tables and caption are exported. Stage 07 was successfully executed and the revised figure was approved in CoCalc. Full fresh-clone reproduction subsequently passed, as documented in Section 15.


## 15. Final visualization approval and reproducibility handoff

On December 9, 2026, the student approved the final scientific content, selection rules and layout of Figure 1 after successful CoCalc regeneration. Panel A now includes Level 1 (48) and Level 2 (57) counts in its legend. Panel B displays the same twelve selected genes across C1–C6 using the approved one-to-one mapping; neither intervention effects nor their significance influence selection. The selected genes are Dapl1, Nsg2, Fam53b, Havcr2, Adam8, Entpd1, Map7, Treml2, Esm1, Il1r2, Ltb4r1 and Osgin1. Panel C uses Anti-PD-1 P/T and DKO P/T labels, full correlation scale, reversal counts and reference coverage. The student corrected its clipped heading to `Reversal (%)` in CoCalc and regenerated the figure. Panel D uses shortened scientific labels (E2F, MYC, G2M, IL-2/STAT5, TNFα/NF-κB and IFN-γ). All other display rules in Section 14 are retained. The final figure uses Cairo PDF/PNG devices, 7 × 6.4 inches, with 300 dpi PNG. The caption describes all six contrasts, evidence levels, independent references and significance symbols. No statistical analysis was changed.

The reproducibility entry point `run_all.R` executes Stages 01–07 in separate R subprocesses from the repository root, validates mandatory dependencies and input filenames, records stage statuses in `results/tables/pipeline_status.csv`, and records session and package versions in `documentation/sessionInfo.txt`. It clears stale optional outputs before execution; an unsuccessful Stage 06 is recorded rather than blocking Stage 07. Stage 07 uses its existing status check to omit Panel D when GSEA is unavailable. `RUN_GSEA=false` explicitly skips the optional stage. These are orchestration choices, not changes to the analytical models. The README documents input sources, paths, package dependencies, expected outputs and clean-clone verification.

### Completed clean-clone verification — December 9, 2026

The student reported successful execution of `run_all.R` from a fresh GitHub clone in CoCalc. All seven stages reported success, and Figure 1 was regenerated with Panel D included. The student performed byte-for-byte comparisons of eight key CSV files against the original analytical outputs.

| Output category | Comparison result |
|---|---|
| Preprocessing | MATCH |
| Input checksums | MATCH |
| DESeq2 | MATCH |
| Cross-dataset analysis | MATCH |
| Intervention analysis | MATCH |
| GSEA | MATCH |
| Gene selection | MATCH |
| Pathway selection | MATCH |

All eight comparisons passed (8/8). This supports computational reproducibility of the checked outputs in the tested CoCalc environment. The verification record reflects the student's actual reported tests; raw execution logs and exact filenames for all eight comparisons were not supplied for independent inspection. No byte-for-byte identity is claimed for the figure or for unchecked files. Environment and package versions are recorded by the runner; dependencies are not pinned in a lockfile, so reproduction across different environments is not established.

### Optional GSEA failure and skip handling

Failure handling and the `RUN_GSEA=false` skip branch are implemented in the existing pipeline. They are intended to record the optional-stage status, avoid stale optional results and allow Stage 07 to generate the core Panels A–C. Neither deliberate failure handling nor explicit skip handling was independently execution-tested. Successful GSEA execution during the full clean-clone test does not verify these alternative branches.

The student reviewed the final project specifications and confirmed that separate optional GSEA failure and skip tests are not explicitly required for grading. On December 9, 2026, the student accepted the successful full clean-clone test and eight matching CSV comparisons as sufficient reproducibility verification for this project. No additional testing is claimed or required by the agreed project workflow.

**Final reproducibility status:** Full pipeline reproduction verified by the student and accepted. Optional failure and skip paths implemented but execution-unverified. All eleven approved analytical decisions, statistical methods, thresholds, input data and analytical scripts remain unchanged. The actual AI prompt/chat history still needs to be organized and included before final submission; this document does not substitute for that history.
