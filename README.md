# ATF2 ChIP-seq re-analysis in LoVo colorectal cancer cells

Re-analysis of public ATF2 ChIP-seq data from LoVo colorectal cancer cells, testing whether ATF2-bound promoters are enriched for genes involved in **cell adhesion, cell–cell and cell–matrix contacts, and actin-cytoskeleton dynamics**.

This analysis supports a study on ATF2 in peritoneal metastasis, where ATF2-knockout HT29 cells adhere to the mesothelium and clear it more efficiently. No ATF2 ChIP-seq exists for HT29, so LoVo is used as the closest available colorectal cancer model.

## Key findings

- ATF2-bound promoters are enriched (~1.8–2.1-fold genome-wide) for **focal adhesion, lamellipodium, actin filament binding and regulation of actin polymerization** genes.
- ECM, integrin-signalling and broad cell adhesion/migration terms are **not** enriched.
- The core result survives three robustness checks:
  1. removing ribosomal protein genes,
  2. semantic redundancy reduction of GO terms,
  3. restricting GO annotations to curated, low-throughput evidence. With this filter the actin and lamellipodium terms get *stronger* (fold enrichment 2.3–3.2).
- Genome-wide, ATF2 promoter binding is dominated by DNA-metabolism, chromatin and cell-cycle terms, so the adhesion/actin module is a secondary, hypothesis-driven finding.

## Data

| Item | Value |
|---|---|
| Sample | [GSM1239448](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1239448) (SRA SRX359880), series GSE51142 |
| Source | Yan et al., *Cell* 2013 |
| Cell line | LoVo (colon adenocarcinoma) |
| Antibody | Abcam ab28848 |
| Control | Rabbit IgG |
| Peaks | MACS 1.4.0rc2, 26,213 peaks |

>  **The deposited peak coordinates are hg18 (NCBI36), not hg19 or hg38.** Peaks extend beyond the ends of hg19/hg38 chr19 and chr3. Lift the coordinates over before annotating them.

## Requirements

R (≥ 4.3) with Bioconductor:

```r
install.packages(c("BiocManager", "dplyr", "ggplot2", "msigdbr", "scales"))
BiocManager::install(c(
  "GenomicRanges", "GenomeInfoDb", "rtracklayer", "Biostrings", "ChIPseeker",
  "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db", "GO.db", 
  "AnnotationDbi", "clusterProfiler", "GOSemSim"
))
```

Exact package versions are recorded in `sessionInfo.txt`.

## Input files

1. The MACS peak file from GEO: `GSM1239448_batch4_chrom1_LoVo_ATF2_FailedQC_peaks.txt`
2. The UCSC lift-over chain file:

```bash
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz
gunzip hg18ToHg38.over.chain.gz
```

## Usage

Place both input files in the working directory and run the two following scripts:

This is the script that gives the final tables and figure

```r
Lovo_Cells_ATF2_Final_Analysis.R
```

This script shows the entire thought and iterative process, including exploration and trials to come up with meaningful results

```r
lovo_cells_ATF2_chipseq_Exploratory_Analysis.R
```

## Pipeline

1. **Peak import:** read the MACS table, convert chromosome names to UCSC style, keep chr1–22, X and Y.
2. **Lift-over hg18 → hg38:** convert 1 bp summits (unique mappings only), then rebuild peaks with their original widths.
3. **Annotation:** run `ChIPseeker::annotatePeak` against `TxDb.Hsapiens.UCSC.hg38.knownGene`.
4. **Target genes:** keep peaks within ±1 kb of a TSS. Two sets are defined: all peaks (FDR ≤ 10%, 7,248 genes) and the strict set (FDR ≤ 1%, 2,800 genes).
5. **Enrichment:**
   - pre-specified adhesion/cytoskeleton GO themes (`enricher`),
   - KEGG adhesion pathways (`msigdbr`),
   - genome-wide GO for all ontologies (`enrichGO`, `maxGSSize = 5000`).
6. **Robustness checks:**
   - remove ribosomal protein genes from the target and background lists,
   - reduce semantic redundancy (`clusterProfiler::simplify`, Wang similarity, cutoff 0.7),
   - re-test using curated evidence only, excluding HDA, HTP and IEA annotations.
7. **Figures:** bar plots comparing all annotations with curated-only annotations.

### Why the robustness checks?

Several adhesion GO terms, notably *focal adhesion* and *cadherin binding*, were built partly from high-throughput proteomics of purified adhesion complexes. These studies also annotate abundant co-purifying proteins (ribosomal proteins, translation factors, RNA-binding proteins, chaperones) to the terms. Their genes have highly active promoters that appear in almost any ChIP-seq, so they can create spurious adhesion enrichment. Removing ribosomal genes and re-testing on curated annotations checks that the signal comes from genuine adhesion and cytoskeleton genes.

## Main outputs

| File | Content |
|---|---|
| `go_terms_after_removing_ribosomal_proteins.csv` | Genome-wide GO after ribosomal-gene removal |
| `simplified_go_terms_after_removing_ribosomal_proteins.csv` | Non-redundant significant terms |
| `curated_evidence_all_included.csv` | All-annotation vs curated-evidence comparison |
| `Main_Figure_All_Significant_GOs.pdf` / `.tiff` | Main figure |
| `sessionInfo.txt` | R session and package versions |

## Reference

Yan J, Enge M, Whitington T, *et al.* Transcription factor binding in human cells occurs in dense clusters formed around cohesin anchor sites. Cell 2013;154:801–813.
