# ============================================================
# Core isoform-switching analysis
# Arabidopsis thaliana control vs salt stress
# ============================================================

# Required packages
library(IsoformSwitchAnalyzeR)
library(tximport)

cat(
  "IsoformSwitchAnalyzeR version:",
  as.character(packageVersion("IsoformSwitchAnalyzeR")),
  "\n"
)

# ============================================================
# 1. Experimental design and comparison
# ============================================================

myDesign <- read.table(
  "data/design.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

comparisons <- read.table(
  "data/comparisonsToMake.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE
)

# ============================================================
# 2. Import Salmon transcript quantification
# ============================================================

salmon_dir <- "data/salmon_results"

if (!dir.exists(salmon_dir)) {
  
  salmon_archive <- "data/external_predictions/salmon.tar"
  
  if (!file.exists(salmon_archive)) {
    stop("Salmon quantification archive not found.")
  }
  
  utils::untar(
    salmon_archive,
    exdir = "data"
  )
}

files <- list.files(
  salmon_dir,
  pattern = "quant.sf$",
  recursive = TRUE,
  full.names = TRUE
)

names(files) <- basename(dirname(files))

cat(
  "Salmon samples detected:",
  length(files),
  "\n"
)

stopifnot(length(files) == 6)

txi <- tximport::tximport(
  files,
  type = "salmon",
  txOut = TRUE
)

# Convert tximport output to the object structure used below
salmonQuant <- list(
  counts = txi$counts,
  abundance = txi$abundance
)

# ATMG00735.1 is present in the Salmon quantification but absent
# from the transcript annotation used for IsoformSwitchAnalyzeR.
# It is removed to maintain consistency between quantification
# and annotation.

unmatched_isoforms <- "ATMG00735.1"

salmonQuant$counts <- salmonQuant$counts[
  !rownames(salmonQuant$counts) %in% unmatched_isoforms,
  ,
  drop = FALSE
]

salmonQuant$abundance <- salmonQuant$abundance[
  !rownames(salmonQuant$abundance) %in% unmatched_isoforms,
  ,
  drop = FALSE
]

cat(
  "Transcripts retained for IsoformSwitchAnalyzeR:",
  nrow(salmonQuant$counts),
  "\n"
)

# ============================================================
# 3. Construct IsoformSwitchAnalyzeR object
# ============================================================

aSwitchList <- importRdata(
  isoformCountMatrix   = salmonQuant$counts,
  isoformRepExpression = salmonQuant$abundance,
  designMatrix         = myDesign,
  isoformExonAnnoation = "data/output_fixed.gtf",
  isoformNtFasta       = "data/Araport11_cdna_20220914.fa",
  comparisonsToMake    = comparisons,
  showProgress         = TRUE
)

# ============================================================
# 4. Filtering
# ============================================================

aSwitchListFiltered <- preFilter(
  aSwitchList
)

cat(
  "Isoforms after filtering:",
  nrow(aSwitchListFiltered$isoformFeatures),
  "\n"
)

cat(
  "Genes after filtering:",
  length(
    unique(
      aSwitchListFiltered$isoformFeatures$gene_id
    )
  ),
  "\n"
)

# Expected:
# 16,538 isoforms
# 6,258 genes

# ============================================================
# 5. Differential isoform usage
# ============================================================

aSwitchListAnalyzed <- isoformSwitchTestDEXSeq(
  aSwitchListFiltered,
  alpha = 0.05,
  dIFcutoff = 0.10
)

# Significance criteria:
# |dIF| >= 0.10
# isoform-switch q-value < 0.05

# ============================================================
# 6. ORF analysis
# ============================================================

aSwitchListAnalyzed <- analyzeORF(
  aSwitchListAnalyzed
)

# ============================================================
# 7. Alternative-splicing annotation
# ============================================================

aSwitchListAnalyzed <- analyzeAlternativeSplicing(
  aSwitchListAnalyzed,
  quiet = TRUE
)

# ============================================================
# 8. Predicted functional consequences
# ============================================================

# Consequence classes used for the analyses reported
# in Supplementary Figure S2.
#
# removeNonConseqSwitches = FALSE retains isoform-switch
# comparisons even when none of the selected consequences
# is identified.

aSwitchListAnalyzed <- analyzeSwitchConsequences(
  aSwitchListAnalyzed,
  consequencesToAnalyze = c(
    "intron_retention",
    "NMD_status",
    "ORF_length"
  ),
  alpha = 0.05,
  dIFcutoff = 0.10,
  onlySigIsoforms = FALSE,
  removeNonConseqSwitches = FALSE,
  showProgress = TRUE
)

# ============================================================
# 9. Export isoform-switching results
# ============================================================

dir.create(
  "results",
  showWarnings = FALSE,
  recursive = TRUE
)

# Isoform-level table retained after differential
# isoform-usage analysis
isoformTable <- aSwitchListAnalyzed$isoformFeatures

write.table(
  isoformTable,
  file = "results/Isoform_Level_Details.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ------------------------------------------------------------
# Significant isoforms
# ------------------------------------------------------------

significant_isoforms <- isoformTable[
  !is.na(isoformTable$isoform_switch_q_value) &
    isoformTable$isoform_switch_q_value < 0.05 &
    abs(isoformTable$dIF) >= 0.10,
]

cat(
  "Significant switching isoforms:",
  nrow(significant_isoforms),
  "\n"
)

cat(
  "Genes with significant isoform switching:",
  length(
    unique(
      significant_isoforms$gene_id
    )
  ),
  "\n"
)

# Expected:
# Significant switching isoforms: 163
# Genes with significant isoform switching: 122

write.table(
  significant_isoforms,
  file = "results/Significant_Isoform_Switches.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ------------------------------------------------------------
# Isoform-switch summary
# ------------------------------------------------------------

switchSummary <- extractSwitchSummary(
  aSwitchListAnalyzed
)

write.table(
  switchSummary,
  file = "results/Summary_Switch_Counts.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# ============================================================
# 10. Save analysis objects for downstream scripts
# ============================================================

saveRDS(
  aSwitchListFiltered,
  "results/aSwitchListFiltered.rds"
)

saveRDS(
  aSwitchListAnalyzed,
  "results/aSwitchListAnalyzed.rds"
)

# ============================================================
# 11. Record R environment
# ============================================================

capture.output(
  sessionInfo(),
  file = "results/core_analysis_sessionInfo.txt"
)
