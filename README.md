# Salinity-Responsive Isoform Switching in Arabidopsis

This repository contains the R code, analysis inputs, and processed prediction outputs used for the analyses reported in the manuscript:

**Salinity-Responsive Isoform Switching Remodels Transcript and Predicted Protein Properties in Arabidopsis**

The study reanalyzes publicly available RNA-seq data from *Arabidopsis thaliana* Col-0 detached leaves exposed to 100 mM NaCl for 24 h to investigate salinity-responsive isoform switching and its predicted functional consequences.

## Analysis workflow

The analysis is organized into the following scripts:

1. `01_isoform_switching_analysis.R`  
   Imports Salmon transcript-level quantification, constructs the IsoformSwitchAnalyzeR object, performs filtering and DEXSeq-based differential isoform-usage analysis, and identifies significant isoform switches.

2. `02_splicing_consequence_statistics.R`  
   Performs statistical analyses supporting the alternative-splicing and predicted functional-consequence analyses presented in Supplementary Figures S1 and S2.

3. `03_localization_analysis.R`  
   Processes DeepLoc 2.1 predictions and complementary protein-targeting analyses using DeepTMHMM, SignalP 6.0, cNLS Mapper results, and N-terminal sequence features.

4. `04_GO_enrichment.R`  
   Performs Gene Ontology Biological Process enrichment using `clusterProfiler` with the genes retained after IsoformSwitchAnalyzeR filtering as the analysis-specific background population.

5. `05_Pfam_domain_analysis.R`  
   Processes InterProScan 6/Pfam annotations and systematically compares predicted protein-domain composition between control-enriched and salt-enriched isoforms.

6. `06_3did_analysis.R`  
   Performs targeted comparison of predicted domain-mediated interaction repertoires for representative isoform pairs using 3did domain-domain interaction information.

Scripts are intended to be run from the repository root.

## Experimental design

The analysis includes six RNA-seq samples:

- 3 biological replicates under control conditions
- 3 biological replicates following salt treatment

The experimental design and comparison definition used by the analysis are provided in:

- `data/design.tsv`
- `data/comparisonsToMake.txt`

## Significance criteria

Significant isoform switching was defined using:

- |dIF| ≥ 0.10
- isoform-switch FDR < 0.05

where dIF represents the change in isoform fraction between salt-stress and control conditions.

The final analysis identified:

- 122 genes with significant isoform switching
- 163 isoforms with significant differential usage

## Gene Ontology enrichment

Gene Ontology Biological Process enrichment was performed using the R package `clusterProfiler`.

The analysis used:

- Query set: 122 significant isoform-switching genes
- Background population: 6,258 genes retained after IsoformSwitchAnalyzeR filtering
- Multiple-testing correction: Benjamini-Hochberg false discovery rate

No GO Biological Process terms remained significant at FDR < 0.05.

## External prediction analyses

Protein-level analyses used the following prediction resources:

- DeepLoc 2.1
- DeepTMHMM
- SignalP 6.0
- cNLS Mapper
- InterProScan 6 / Pfam
- 3did

Processed prediction outputs used by the downstream R scripts are provided under:

`data/external_predictions/`

This directory contains the processed DeepLoc, DeepTMHMM, SignalP, InterProScan/Pfam, and 3did-derived inputs used in the analyses.

For the 3did analysis, the complete `3did_flat` database is not included because of its large file size. Instead, the repository contains `3did_domain_interactions.tsv`, a compact table of Pfam domain-domain relationships extracted from the 3did flat-file database and used by the analysis script.

cNLS Mapper results for the representative MCM5 isoforms are documented directly in the localization-analysis script.

## Reference and quantification inputs

The repository includes the principal processed inputs required for the core isoform-switching analysis:

- `data/Araport11_cdna_20220914.fa` — Arabidopsis transcript FASTA used for isoform sequence annotation
- `data/output_fixed.gtf` — transcript/exon annotation used by IsoformSwitchAnalyzeR
- `data/design.tsv` — sample design matrix
- `data/comparisonsToMake.txt` — comparison specification
- `data/external_predictions/salmon.tar` — archived Salmon transcript-quantification output used by Script 01

When `data/salmon_results/` is not present, Script 01 extracts the archived Salmon results automatically from `salmon.tar`.

## Repository structure

```text
data/
├── Araport11_cdna_20220914.fa
├── comparisonsToMake.txt
├── design.tsv
├── output_fixed.gtf
└── external_predictions/
    ├── 3did_domain_interactions.tsv
    ├── TMRs.gff3
    ├── iprscan6-R20261103-150425-0263-27161316-p2m.tsv
    ├── iprscan6-R20261103-150523-0372-82358466-p2m.tsv
    ├── iprscan6-R20261103-151213-0963-71188867-p2m.tsv
    ├── prediction_results.txt
    ├── results_6AE8AA0500344A5D3C514F4F.csv
    ├── results_6AE8B0CD00345ED9748748B1.csv
    └── salmon.tar

scripts/
├── 01_isoform_switching_analysis.R
├── 02_splicing_consequence_statistics.R
├── 03_localization_analysis.R
├── 04_GO_enrichment.R
├── 05_Pfam_domain_analysis.R
└── 06_3did_analysis.R

README.md
```

## Reproducibility

R package versions and the computational environment used for the analyses are recorded using `sessionInfo()` within the analysis workflow.

The repository includes the principal analysis inputs and processed external prediction outputs required to reproduce the reported isoform-switching, localization, splicing-consequence, GO-enrichment, Pfam-domain, and targeted 3did analyses.

The expected results from the core isoform-switching analysis include:

- 16,538 isoforms retained after filtering
- 6,258 genes retained after filtering
- 163 significant switching isoforms
- 122 genes with significant isoform switching

## Data availability

The RNA-seq dataset analyzed in this study is publicly available from the original study. No new RNA-seq data were generated for this work.

Raw sequencing reads are not duplicated in this repository. The repository instead provides the analysis code, transcript-level Salmon quantification archive, reference transcript and annotation files used by the workflow, experimental-design files, and processed external prediction outputs required to reproduce the analyses described in the manuscript.

## Contact

Mohammed Albaqami  
Department of Botany and Microbiology  
College of Science, King Saud University  
Riyadh, Saudi Arabia
