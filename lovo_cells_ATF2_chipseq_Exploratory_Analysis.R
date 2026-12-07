library(GenomicRanges)
library(ChIPseeker)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(org.Hs.eg.db)
library(Biostrings)
library(GenomeInfoDb)
library(rtracklayer)
library(clusterProfiler)
library(AnnotationDbi)
library(dplyr)
library(ggplot2)

# Download the liftover data and unzip: Easy to get it from terminal
# https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz

# ------------------------------------------------------------------------------
# Part 1: Download the data and annotate the peaks
# ------------------------------------------------------------------------------
# MACS 1.4: '#' header lines skipped automatically
x <- read.delim("GSM1239448_batch4_chrom1_LoVo_ATF2_FailedQC_peaks.txt", 
                comment.char = "#", check.names = FALSE)

chr <- paste0("chr", x$chr)
chr[chr == "chrMT"] <- "chrM"

peaks <- GRanges(
  seqnames = chr,
  ranges   = IRanges(x$start, x$end),
  summit   = x$start + x$summit,
  score    = x$`-10*log10(pvalue)`,
  fold     = x$fold_enrichment,
  FDR      = x$`FDR(%)`
)

# Keep only standard chromosomes
peaks <- peaks[seqnames(peaks) %in% paste0("chr", c(1:22, "X", "Y"))]
# drop the unused seqlevels
peaks <- GRanges(as.data.frame(peaks))

# LiftOver
ch <- import.chain("hg18ToHg38.over.chain")

# 1 bp summits, carrying score/fold/FDR along
summits <- GRanges(seqnames(peaks), IRanges(peaks$summit, width = 1),
                   score = peaks$score, fold = peaks$fold, FDR = peaks$FDR)

l <- liftOver(summits, ch)
# keep summits that map uniquely
ok <- elementNROWS(l) == 1
summits38 <- unlist(l[ok])
# expect ~0.98+
mean(ok)

# rebuild peak regions: original half-widths around the lifted summit
w <- width(peaks)[ok]
peaks38 <- resize(summits38, width = w, fix = "center")

# Now the annotation
anno <- annotatePeak(peaks38, TxDb = TxDb.Hsapiens.UCSC.hg38.knownGene,
                     tssRegion = c(-3000, 3000), annoDb = "org.Hs.eg.db")

plotAnnoPie(anno)

# ------------------------------------------------------------------------------
# Part 2: Enrichment
# ------------------------------------------------------------------------------
ad <- as.data.frame(anno)

# Target genes: promoter peaks only (±1 kb), optionally stricter peaks
prom_genes <- function(df, fdr_max = 10) {
  df %>% filter(abs(distanceToTSS) <= 1000, FDR <= fdr_max) %>%
    pull(geneId) %>% unique() %>% as.character()
}

# Promoters 1kb flanking the TSS
genes_all <- prom_genes(ad)
length(genes_all)
# 7248
genes_strict <- prom_genes(ad, fdr_max = 1)  # FDR < 1%
length(genes_strict)
# 2800

# Universe: all genes in the TxDb used for annotation
universe <- unique(as.character(keys(TxDb.Hsapiens.UCSC.hg38.knownGene, "GENEID")))

# 3) Hypothesis-driven gene sets (GO terms incl. all child terms)
# The list is preliminary
themes <- list(
  "Cell adhesion & focal adhesion" = c(
    "GO:0007155",  # cell adhesion
    "GO:0005925"), # focal adhesion
  "Cell-cell contacts" = c(
    "GO:0098609",  # cell-cell adhesion
    "GO:0005912",  # adherens junction
    "GO:0070160",  # tight junction
    "GO:0005921",  # gap junction
    "GO:0030057",  # desmosome
    "GO:0007229",  # integrin-mediated signaling pathway
    "GO:0030027",  # lamellipodium
    "GO:0040011"), # locomotion
  "Cell-ECM & ECM organization" = c(
    "GO:0007160",  # cell-matrix adhesion
    "GO:0031589",  # cell-substrate adhesion
    "GO:0030198",  # extracellular matrix organization
    "GO:0031012"), # extracellular matrix
  "Cytoskeleton / actin / force" = c(
    "GO:0030036",  # actin cytoskeleton organization
    "GO:0015629",  # actin cytoskeleton
    "GO:0031032",  # actomyosin structure organization
    "GO:0001725",  # stress fiber
    "GO:0070252",  # actin-mediated cell contraction
    "GO:0030048",  # actin filament-based movement
    "GO:0016477")  # cell migration
)

go_ids <- unique(unlist(themes))

t2g <- AnnotationDbi::select(org.Hs.eg.db, 
                             keys = go_ids, 
                             keytype = "GOALL",
                             columns = "ENTREZID") %>%
  dplyr::select(term = GOALL, gene = ENTREZID) %>% 
  distinct() %>% 
  filter(!is.na(gene))

head(t2g)

t2n <- data.frame(term = go_ids, 
                  name = AnnotationDbi::Term(GO.db::GOTERM[go_ids]))
head(t2n)

theme_of <- stack(themes)
names(theme_of) <- c("term", "theme")
head(theme_of)

# Save it for later
all_gos <- cbind(theme_of, t2n)
write.csv(all_gos, file = "GO_Terms_analyzed.csv")

# Define an enrichment function for the pre-defined gene list
run_themes <- function(genes) {
  e <- enricher(genes, 
                universe = universe, 
                TERM2GENE = t2g, 
                TERM2NAME = t2n,
                pvalueCutoff = 1, 
                qvalueCutoff = 1, 
                minGSSize = 10, 
                maxGSSize = 5000)
  as.data.frame(e) %>% left_join(theme_of, by = c("ID" = "term")) %>%
    dplyr::select(theme, ID, Description, GeneRatio, BgRatio, 
                  pvalue, p.adjust, geneID) %>%
    arrange(theme, p.adjust)
}

# For all the genes
res_all <- run_themes(genes_all)
res_all %>% arrange(p.adjust)
write.csv(res_all, file = "all_promoter_enrichments.csv")

# For more stringent genes
res_strict <- run_themes(genes_strict)
res_strict
write.csv(res_strict, file = "all_promoter_fdr_restricted_enrichment.csv")

# KEGG Enrichment
library(msigdbr)
kegg <- msigdbr(species = "Homo sapiens", collection = "C2", 
                subcollection = "CP:KEGG_LEGACY")
# Select a set of KEGG pathways of interest
keep <- c("KEGG_FOCAL_ADHESION", 
          "KEGG_ADHERENS_JUNCTION", 
          "KEGG_TIGHT_JUNCTION",
          "KEGG_GAP_JUNCTION", 
          "KEGG_ECM_RECEPTOR_INTERACTION",
          "KEGG_REGULATION_OF_ACTIN_CYTOSKELETON", 
          "KEGG_CELL_ADHESION_MOLECULES_CAMS")

k2g <- kegg %>% 
  filter(gs_name %in% keep) %>%
  dplyr::select(gs_name, ncbi_gene) %>% 
  mutate(ncbi_gene = as.character(ncbi_gene))

keg_enrichment <- as.data.frame(enricher(genes_strict, 
                                         universe = universe, 
                                         TERM2GENE = k2g,
                                         pvalueCutoff = 1, 
                                         qvalueCutoff = 1))

keg_enrichment <- keg_enrichment[, c("ID","GeneRatio","BgRatio","pvalue","p.adjust")]
write.csv(keg_enrichment, file = "keg_pathway_enrichment_strict_genes.csv")

# Do the same for all genes (unnecessary)
keg_enrichment_all <- as.data.frame(enricher(genes_all, 
                                             universe = universe, 
                                             TERM2GENE = k2g,
                                             pvalueCutoff = 1, 
                                             qvalueCutoff = 1))

keg_enrichment_all <- keg_enrichment_all[, c("ID","GeneRatio","BgRatio","pvalue","p.adjust")]
write.csv(keg_enrichment_all, file = "keg_pathway_enrichment_all_genes.csv")

# Do a general GO enrichment to see where everything stands
ego_all <- enrichGO(genes_strict, 
                    OrgDb = org.Hs.eg.db, 
                    universe = universe,
                    ont = "ALL", 
                    pvalueCutoff = 1, 
                    qvalueCutoff = 1,
                    minGSSize = 10, 
                    maxGSSize = 5000)

eg <- as.data.frame(ego_all) %>%
  group_by(ONTOLOGY) %>% 
  arrange(pvalue, .by_group = TRUE) %>%
  mutate(rank_in_ont = row_number(), n_terms = n()) %>% 
  ungroup()

write.csv(as.data.frame(eg), file = "all_goterms.csv")

# Check how it looks like
eg %>% filter(ID %in% go_ids) %>% 
  dplyr::select(ONTOLOGY, rank_in_ont, n_terms, Description, p.adjust)

# total terms tested
nrow(eg)

# filter out the terms of interest
my_gos <- eg %>% 
  filter(ID %in% go_ids) %>%
  dplyr::select(ONTOLOGY, rank_in_ont, n_terms, Description, p.adjust) %>% 
  arrange(p.adjust)

# Save them
write.csv(my_gos, file = "go_terms_compared_to_all.csv")

# Capture any other Term that may have not been defined initially
bs <- eg %>% filter(grepl("adhesion|junction|actin|matrix|migration|lamellipod|focal|integrin|desmosom",
                          Description, ignore.case = TRUE))

write.csv(bs, file = "additional_terms_not_captured_in_filtration.csv")

# More terms that have been missed from the initial list (manual checking of the output)
go_ids_v2 <- c(go_ids,
               # Cytoskeletal dynamics / force (lamellipodia and actin turnover drive spreading and clearance)
               "GO:0008064",  # regulation of actin polymerization or depolymerization
               "GO:0007015",  # actin filament organization
               "GO:0097581",  # lamellipodium organization
               "GO:0034314",  # Arp2/3 complex-mediated actin nucleation
               "GO:0030864",  # cortical actin cytoskeleton (CC)
               "GO:0032432",  # actin filament bundle (CC)
               "GO:0051015",  # actin filament binding (MF)
               # Cell-cell contacts
               "GO:0005911",  # cell-cell junction (CC)
               "GO:0045216",  # cell-cell junction organization
               "GO:0044331",  # cell-cell adhesion mediated by cadherin
               "GO:0050839",  # cell adhesion molecule binding (MF)
               # Cell-ECM / spreading
               "GO:0034446",  # substrate adhesion-dependent cell spreading
               "GO:0048041",  # focal adhesion assembly
               "GO:0005178",  # integrin binding (MF)
               "GO:0005201"   # extracellular matrix structural constituent (MF)
)

# Additional GOs including the new terms
additional_gos <- eg %>% 
  filter(ID %in% go_ids_v2) %>%
  dplyr::select(ONTOLOGY, rank_in_ont, n_terms, Description, p.adjust) %>% 
  arrange(p.adjust)

write.csv(additional_gos, file = "all_possible_gos_from_enrichment.csv")

# Some focal adhesion molecules are actually ribosomal, so remove ribosomal proteins
# and rerun the analysis once again from beginning
sym <- mapIds(org.Hs.eg.db, genes_strict, "SYMBOL", "ENTREZID")
genes_noRP <- genes_strict[!grepl("^RP[LS]\\d|^RPLP", sym)]
usym <- mapIds(org.Hs.eg.db, universe, "SYMBOL", "ENTREZID")
universe_noRP <- universe[!grepl("^RP[LS]\\d|^RPLP", usym)]

ego_noRP <- enrichGO(genes_noRP, 
                     OrgDb = org.Hs.eg.db, 
                     universe = universe_noRP,
                     ont = "CC", 
                     pvalueCutoff = 1, 
                     qvalueCutoff = 1,
                     minGSSize = 10, 
                     maxGSSize = 5000)

# Focal Adhesion is still kept (good sign)
as.data.frame(ego_noRP) %>% filter(ID %in% go_ids)
as.data.frame(ego_noRP) %>% filter(ID %in% go_ids_v2)

no_rib <- as.data.frame(ego_noRP) %>% filter(ID %in% go_ids)
write.csv(no_rib, file = "after_ribiosomal_filtering.csv")

no_rib_exp <- as.data.frame(ego_noRP) %>% filter(ID %in% go_ids_v2)
write.csv(no_rib_exp, file = "after_ribiosomal_filtering_expanded.csv")

# Now lets do an unbiased Enrichment for all the terms after ribosomal protein removal
ego_noRP_ALL <- enrichGO(genes_noRP, 
                         OrgDb = org.Hs.eg.db, 
                         universe = universe_noRP,
                         ont = "ALL", 
                         pvalueCutoff = 1, 
                         qvalueCutoff = 1,
                         minGSSize = 10, 
                         maxGSSize = 5000)

# Save it
write.csv(ego_noRP_ALL, file = "go_terms_after_removing_ribosomal_proteins.csv")

as.data.frame(ego_noRP_ALL) %>% filter(ID %in% go_ids_v2) %>% arrange(p.adjust)

# Many of these terms have the same genes, so lets simplify them and keep 
# only terms that pass the p_adjust < 0.05 filter
library(GOSemSim)

# Write a function for simplification for each ontology separately
simplify_by_ont <- function(genes, universe, onts = c("BP", "CC", "MF"),
                            cutoff = 0.7, p_keep = 0.05) {
  res <- lapply(onts, function(o) {
    ego <- enrichGO(genes, 
                    OrgDb = org.Hs.eg.db, 
                    universe = universe, 
                    ont = o,
                    pvalueCutoff = p_keep, 
                    qvalueCutoff = 1,
                    minGSSize = 10, 
                    maxGSSize = 5000)
    if (is.null(ego) || nrow(as.data.frame(ego)) == 0) return(NULL)
    
    # Pre-compute semantic similarity for better efficiency
    sem <- godata(annoDb = "org.Hs.eg.db", ont = o)
    # Now Simplify
    s <- clusterProfiler::simplify(ego, 
                                   cutoff = cutoff, 
                                   by = "p.adjust",
                                   select_fun = min, 
                                   measure = "Wang", 
                                   semData = sem)
    # Convert to data frame for readability
    as.data.frame(s) %>% mutate(ONTOLOGY = o, .before = 1)
  })
  bind_rows(res) %>% arrange(ONTOLOGY, p.adjust)
}

# Run it
ego_simple <- simplify_by_ont(genes_noRP, universe_noRP)

nrow(ego_simple)

# Have a look at it
ego_simple %>%
  dplyr::select(ONTOLOGY, Description, GeneRatio, FoldEnrichment, p.adjust) %>%
  group_by(ONTOLOGY) %>% slice_head(n = 15)

write.csv(ego_simple, file = "simplified_go_terms_after_removing_ribosomal_proteins.csv")

ego_simple %>%
  filter(grepl("adhesion|junction|actin|lamellipod|cytoskelet", 
               Description, ignore.case = TRUE)) %>%
  dplyr::select(ONTOLOGY, Description, FoldEnrichment, p.adjust) %>%
  dplyr::arrange(p.adjust)
# Not clean

# its position in the simplified list
which(ego_simple$Description == "focal adhesion")

# All are significant
ego_simple %>% filter(ID %in% go_ids_v2) %>% arrange(p.adjust)

# Lets change a bit the search terms: This is awesome
ego_simple %>%
  filter(grepl("junction|cadherin|adhesion|\\bactin\\b|cortical|lamellipod|leading edge",
        Description, ignore.case = TRUE)) %>%
  dplyr::select(ONTOLOGY, ID, Description, FoldEnrichment, p.adjust) %>% 
  dplyr::arrange(p.adjust)

# More on cadherin: Remove proteins not based on evidence and see the ratio
cad <- ego_simple %>% filter(ID == "GO:0045296")
cad_genes <- strsplit(cad$geneID, "/")[[1]]
mapIds(org.Hs.eg.db, cad_genes, "SYMBOL", "ENTREZID") |> sort()

# Re-test using only low-throughput and curated evidence: drop HDA, HTP, IEA
ev <- AnnotationDbi::select(org.Hs.eg.db, 
                            keys = "GO:0045296", 
                            keytype = "GOALL",
                            columns = c("ENTREZID", "EVIDENCEALL"))

curated <- unique(ev$ENTREZID[!ev$EVIDENCEALL %in% c("HDA", "HTP", "IEA")])
length(unique(ev$ENTREZID))
length(curated)

phyper(sum(genes_noRP %in% curated) - 1, sum(universe_noRP %in% curated),
       length(universe_noRP) - sum(universe_noRP %in% curated),
       length(genes_noRP), lower.tail = FALSE)

sum(genes_noRP %in% curated) / length(genes_noRP) /
  (sum(universe_noRP %in% curated) / length(universe_noRP))

# Define a function to select genes from curated lists
curated_test <- function(go_id, genes, universe) {
  ev <- AnnotationDbi::select(org.Hs.eg.db, 
                              keys = go_id, 
                              keytype = "GOALL",
                              columns = c("ENTREZID", "EVIDENCEALL"))
  
  cur <- intersect(unique(ev$ENTREZID[!ev$EVIDENCEALL %in% c("HDA", "HTP", "IEA")]), universe)
  k <- sum(genes %in% cur)
  K <- length(cur)
  N <- length(universe)
  n <- length(genes)
  data.frame(ID = go_id, set_size = K, bound = k,
             FE = (k / n) / (K / N),
             pvalue = phyper(k - 1, K, N - K, n, lower.tail = FALSE))
}

do.call(rbind, lapply(c("GO:0005925", "GO:0051015", "GO:0030027", "GO:0008064",
                        "GO:0097581", "GO:0045296"),
                      curated_test, genes = genes_noRP, universe = universe_noRP))


final_ids <- ego_simple %>%
  filter(grepl("junction|cadherin|adhesion|\\bactin\\b|cortical|lamellipod|leading edge", 
               Description, ignore.case = TRUE)) %>%
  dplyr::select(ONTOLOGY, ID, Description, FoldEnrichment, p.adjust) %>% 
  dplyr::arrange(p.adjust) %>%
  dplyr::select(ID) %>%
  pull(ID)

# Option 1: Keep one lamellipodium as reference and ignore the rest
test_ids <- c("GO:0005925", "GO:0051015", "GO:0030027",
              "GO:0008064", "GO:0097581", "GO:0045296")

curated <- bind_rows(lapply(test_ids, 
                            curated_test,
                            genes = genes_noRP, 
                            universe = universe_noRP)) %>%
  mutate(p.adjust = p.adjust(pvalue, method = "BH"), 
         annotation = "Curated evidence only")

full <- as.data.frame(ego_noRP_ALL) %>%
  filter(ID %in% test_ids) %>%
  transmute(ID,
            bound    = Count,
            set_size = as.numeric(sub("/.*", "", BgRatio)),
            FE       = FoldEnrichment,
            pvalue, p.adjust,
            annotation = "All annotations")

curated_df <- bind_rows(full, curated) %>%
  left_join(as.data.frame(ego_noRP_ALL) %>% 
              dplyr::select(ID, Description, ONTOLOGY), by = "ID") %>%
  dplyr::select(annotation, ONTOLOGY, ID, Description, 
                bound, set_size, FE, pvalue, p.adjust) %>%
  arrange(ID, annotation)

write.csv(curated_df, "curated_evidence_check.csv", row.names = FALSE)

# ------------------------------------------------------------------------------
# Plotting for List 1
# ------------------------------------------------------------------------------
plot_cur <- curated_df %>%
  mutate(
    label = paste0(tools::toTitleCase(Description), " (", ONTOLOGY, ")"),
    sig   = ifelse(p.adjust < 0.05, "adj. p < 0.05", "not significant"),
    plab  = paste0("adj. p = ",
                   ifelse(p.adjust < 0.001, formatC(p.adjust, format = "e", digits = 1),
                          formatC(p.adjust, format = "f", digits = 3)),
                   "  (", bound, "/", set_size, ")"),
    annotation = factor(annotation, levels = c("All annotations", "Curated evidence only"))
  )

# term order: most significant (all annotations) on top
lev <- plot_cur %>%
  filter(annotation == "Curated evidence only") %>%
  arrange(p.adjust, desc(FE)) %>%     # FE breaks any ties
  pull(label)
plot_cur$label <- factor(plot_cur$label, levels = rev(lev))

cols <- c("adj. p < 0.05" = "#2F6DB5", "not significant" = "#BDBDBD")

p_cur <- ggplot(plot_cur, aes(x = FE, y = label, fill = sig)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 1, linetype = "dashed", 
             colour = "grey30", linewidth = 0.5) +
  geom_text(aes(x = 0.05, label = plab), hjust = 0, 
            size = 3.1, colour = "white",
            data = ~ subset(.x, FE > 1.6)) +
  geom_text(aes(label = plab), hjust = -0.05, 
            size = 3.1, colour = "grey25",
            data = ~ subset(.x, FE <= 1.6)) +
  facet_wrap(~ annotation, nrow = 1) +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(limits = c(0, 3.6), 
                     breaks = seq(0, 3, 0.5), expand = c(0, 0)) +
  labs(x = "Fold Enrichment vs. Genome", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y          = element_text(face = "bold", size = 12, colour = "black"),
    axis.text.x          = element_text(size = 10, colour = "grey20"),
    axis.title.x         = element_text(size = 12, face = "bold", margin = margin(t = 8)),
    strip.text           = element_text(size = 12, face = "bold"),
    panel.grid.major.y   = element_blank(),
    panel.grid.minor     = element_blank(),
    panel.grid.major.x   = element_line(colour = "grey90", linewidth = 0.4),
    panel.spacing.x      = unit(1.5, "lines"),
    legend.position      = "top",
    legend.justification = "left",
    legend.text          = element_text(size = 11)
  )

p_cur
# ggsave("FigureS_curated_evidence_check.pdf", p_cur, width = 13, height = 4.5, device = cairo_pdf)
# Not nice, hard to observe anything

# Plot with significance annotation and stacked on top
stars <- function(p) cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf),
                         labels = c("***", "**", "*", "ns"), right = FALSE)

plot_cur <- curated_df %>%
  mutate(
    label = paste0(tools::toTitleCase(Description), " (", ONTOLOGY, ")"),
    plab  = paste0(ifelse(p.adjust < 0.001,
                          formatC(p.adjust, format = "e", digits = 1),
                          formatC(p.adjust, format = "f", digits = 3)),
                   " ", stars(p.adjust),
                   "   (", bound, "/", set_size, ")"),
    # within each term, dodge puts the FIRST level at the bottom -> list Curated first
    annotation = factor(annotation, levels = c("Curated evidence only", "All annotations"))
  )

# term order: most significant (all annotations) on top
lev <- plot_cur %>%
  filter(annotation == "Curated evidence only") %>%
  arrange(p.adjust, desc(FE)) %>%     # FE breaks any ties
  pull(label)
plot_cur$label <- factor(plot_cur$label, levels = rev(lev))

ann_cols <- c("All annotations" = "#1F4E89", "Curated evidence only" = "#E08A2C")
dodge <- position_dodge(width = 0.82)

p_cur <- ggplot(plot_cur, aes(x = FE, y = label, fill = annotation, group = annotation)) +
  geom_col(width = 0.78, position = dodge) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey30", linewidth = 0.5) +
  geom_text(aes(label = plab), position = dodge, hjust = -0.06,
            size = 3.4, colour = "grey20") +
  scale_fill_manual(values = ann_cols, name = NULL,
                    breaks = c("All annotations", "Curated evidence only")) +  # legend order
  scale_x_continuous(limits = c(0, 3.9), breaks = seq(0, 3, 0.5), expand = c(0, 0)) +
  scale_y_discrete(labels = scales::label_wrap(37)) +
  labs(x = "Fold Enrichment vs. Genome", y = NULL,
       caption = "adj. p: *** < 0.001, ** < 0.01, * < 0.05, ns = not significant; (bound / annotated genes)") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y          = element_text(face = "bold", size = 12, colour = "black"),
    axis.text.x          = element_text(size = 11, colour = "grey20"),
    axis.title.x         = element_text(size = 12, face = "bold", margin = margin(t = 8)),
    plot.caption         = element_text(size = 9, colour = "grey35", hjust = 0),
    panel.grid.major.y   = element_blank(),
    panel.grid.minor     = element_blank(),
    panel.grid.major.x   = element_line(colour = "grey90", linewidth = 0.4),
    legend.position      = "top",
    legend.justification = "left",
    legend.text          = element_text(size = 11)
  )

p_cur
ggsave("FigureS_curated_evidence_checkv.pdf", p_cur, width = 11, height = 6, device = cairo_pdf)

# ------------------------------------------------------------------------------
# Plot part 2: All significants
# ------------------------------------------------------------------------------
curated <- bind_rows(lapply(final_ids, 
                            curated_test,
                            genes = genes_noRP, 
                            universe = universe_noRP)) %>%
  mutate(p.adjust = p.adjust(pvalue, method = "BH"), 
         annotation = "Curated evidence only")

full <- as.data.frame(ego_noRP_ALL) %>%
  filter(ID %in% final_ids) %>%
  transmute(ID,
            bound    = Count,
            set_size = as.numeric(sub("/.*", "", BgRatio)),
            FE       = FoldEnrichment,
            pvalue, p.adjust,
            annotation = "All annotations")

curated_df <- bind_rows(full, curated) %>%
  left_join(as.data.frame(ego_noRP_ALL) %>% 
              dplyr::select(ID, Description, ONTOLOGY), by = "ID") %>%
  dplyr::select(annotation, ONTOLOGY, ID, Description, 
                bound, set_size, FE, pvalue, p.adjust) %>%
  arrange(ID, annotation)

write.csv(curated_df, "curated_evidence_all_included.csv", row.names = FALSE)

# Plot with significance annotation and stacked on top
stars <- function(p) cut(p, c(-Inf, 0.001, 0.01, 0.05, Inf),
                         labels = c("***", "**", "*", "ns"), right = FALSE)

plot_cur <- curated_df %>%
  mutate(
    label = paste0(tools::toTitleCase(Description), " (", ONTOLOGY, ")"),
    plab  = paste0(ifelse(p.adjust < 0.001,
                          formatC(p.adjust, format = "e", digits = 1),
                          formatC(p.adjust, format = "f", digits = 3)),
                   " ", stars(p.adjust),
                   "   (", bound, "/", set_size, ")"),
    # within each term, dodge puts the FIRST level at the bottom -> list Curated first
    annotation = factor(annotation, levels = c("Curated evidence only", "All annotations"))
  )

# term order: most significant (all annotations) on top
lev <- plot_cur %>%
  filter(annotation == "Curated evidence only") %>%
  arrange(p.adjust, desc(FE)) %>%     # FE breaks any ties
  pull(label)
plot_cur$label <- factor(plot_cur$label, levels = rev(lev))

ann_cols <- c("All annotations" = "#1F4E89", "Curated evidence only" = "#E08A2C")
dodge <- position_dodge(width = 0.82)

p_cur <- ggplot(plot_cur, aes(x = FE, y = label, fill = annotation, group = annotation)) +
  geom_col(width = 0.78, position = dodge) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey30", linewidth = 0.5) +
  # geom_text(aes(label = plab), position = dodge, hjust = -0.06,
  #           size = 3.4, colour = "grey20") +
  # geom_text(aes(x = 0.04, label = plab), position = dodge, hjust = 0,
  #           size = 3.4, colour = "black") +
  geom_text(aes(x = FE, label = plab), position = dodge, hjust = 1.04,
            size = 3.4, colour = "black") +
  scale_fill_manual(values = ann_cols, name = NULL,
                    breaks = c("All annotations", "Curated evidence only")) +  # legend order
  # scale_x_continuous(limits = c(0, 3.4), breaks = seq(0, 3, 0.5), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 4.5), breaks = seq(0, 4.5, 0.5), expand = c(0, 0)) +
  scale_y_discrete(labels = scales::label_wrap(35)) +
  labs(x = "Fold Enrichment vs. Genome", y = NULL,
       caption = "adj. p: *** < 0.001, ** < 0.01, * < 0.05, ns = not significant; (bound / annotated genes)") +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y          = element_text(face = "bold", size = 12, colour = "black"),
    axis.text.x          = element_text(size = 11, colour = "grey20"),
    axis.title.x         = element_text(size = 12, face = "bold", margin = margin(t = 8)),
    plot.caption         = element_text(size = 9, colour = "grey35", hjust = 0),
    panel.grid.major.y   = element_blank(),
    panel.grid.minor     = element_blank(),
    panel.grid.major.x   = element_line(colour = "grey90", linewidth = 0.4),
    legend.position      = "top",
    legend.justification = "left",
    legend.text          = element_text(size = 11)
  )

p_cur
ggsave("Main_Figure_All_Significant_GOs.pdf", p_cur, width = 10.5, 
       height = 6, device = cairo_pdf)

ggsave("Main_Figure_All_Significant_GOs3.tiff", p_cur,
       width = 7.5, height = 4.3, units = "in",
       dpi = 600, device = "tiff", compression = "lzw", 
       bg = "white", scale = 1.4)

ggsave("Main_Figure_All_Significant_GOs3.tiff", p_cur,
       width = 7.5, height = 4.3, units = "in",
       dpi = 600, device = ragg::agg_tiff, compression = "lzw", 
       bg = "white", scale = 1.4)

# ------------------------------------------------------------------------------
# Additional Useless Plots
# ------------------------------------------------------------------------------
# CC terms: from the ribosomal-filtered run
cc <- as.data.frame(ego_noRP) %>%
  filter(ID %in% go_ids) %>%
  transmute(Description, ONTOLOGY = "CC", FE = FoldEnrichment, p.adjust, Count)

bp_ids <- c("GO:0030036", "GO:0008360", "GO:0031032", "GO:0016477",
            "GO:0007155", "GO:0007229", "GO:0030198")

bp <- eg %>%
  filter(ONTOLOGY == "BP", ID %in% bp_ids) %>%
  transmute(Description, ONTOLOGY, FE = FoldEnrichment, p.adjust, Count)

plot_df <- bind_rows(cc, bp) %>%
  mutate(
    label = paste0(tools::toTitleCase(Description), " (", ONTOLOGY, ")"),
    sig   = ifelse(p.adjust < 0.05, "adj. p < 0.05", "not significant"),
    plab  = ifelse(p.adjust < 0.001,
                   formatC(p.adjust, format = "e", digits = 1),
                   formatC(p.adjust, format = "f", digits = 3)),
    plab  = paste0("adj. p = ", plab)
  ) %>%
  arrange(p.adjust) %>%
  mutate(label = factor(label, levels = rev(unique(label))))

cols <- c("adj. p < 0.05" = "#2F6DB5", "not significant" = "#BDBDBD")

p <- ggplot(plot_df, aes(x = FE, y = label, fill = sig)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 1, linetype = "dashed", 
             colour = "grey30", linewidth = 0.5) +
  geom_text(aes(label = plab), hjust = -0.08, 
            size = 3.4, colour = "grey25") +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(limits = c(0, 2.9), breaks = seq(0, 2.5, 0.5),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Fold Enrichment vs. Genome", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y        = element_text(face = "bold", size = 12, colour = "black"),
    axis.text.x        = element_text(size = 11, colour = "grey20"),
    axis.title.x       = element_text(size = 12, 
                                      face = "bold", margin = margin(t = 8)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.4),
    legend.position    = "top",
    legend.justification = "left",
    legend.text        = element_text(size = 11)
  )

p
ggsave("Figure1_ATF2_GO_enrichment.pdf", p, width = 9, height = 6, device = cairo_pdf)


# More complete table
cc <- as.data.frame(ego_noRP_ALL) %>%
  filter(ID %in% go_ids_v2) %>%
  transmute(Description, ONTOLOGY = "CC", FE = FoldEnrichment, p.adjust, Count)

bp <- eg %>%
  filter(ONTOLOGY %in% c("BP", "MF"), ID %in% go_ids_v2) %>%
  transmute(Description, ONTOLOGY, FE = FoldEnrichment, p.adjust, Count)

plot_df <- bind_rows(cc, bp) %>%
  mutate(
    label = paste0(tools::toTitleCase(Description), " (", ONTOLOGY, ")"),
    sig   = ifelse(p.adjust < 0.05, "adj. p < 0.05", "not significant"),
    plab  = ifelse(p.adjust < 0.001,
                   formatC(p.adjust, format = "e", digits = 1),
                   formatC(p.adjust, format = "f", digits = 3)),
    plab  = paste0("adj. p = ", plab)
  ) %>%
  arrange(p.adjust) %>%
  mutate(label = factor(label, levels = rev(unique(label))))

cols <- c("adj. p < 0.05" = "#2F6DB5", "not significant" = "#BDBDBD")

p <- ggplot(plot_df, aes(x = FE, y = label, fill = sig)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey30", linewidth = 0.5) +
  geom_text(aes(label = plab), hjust = -0.08, size = 3.4, colour = "grey25") +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(limits = c(0, 2.9), breaks = seq(0, 2.5, 0.5),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Fold Enrichment vs. Genome", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y        = element_text(face = "bold", size = 12, colour = "black"),
    axis.text.x        = element_text(size = 11, colour = "grey20"),
    axis.title.x       = element_text(size = 12, face = "bold", margin = margin(t = 8)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_line(colour = "grey90", linewidth = 0.4),
    legend.position    = "bottom",
    legend.justification = "left",
    legend.text        = element_text(size = 11)
  )

p
ggsave("Figure2_ATF2_GO_enrichment.pdf", p, width = 10, height = 10, device = cairo_pdf)

# ------------------------------------------------------------------------------
# KEGG Enrichment
# ------------------------------------------------------------------------------
ratio <- function(x) sapply(strsplit(x, "/"), \(v) as.numeric(v[1]) / as.numeric(v[2]))

kegg_df <- keg_enrichment %>%
  mutate(
    FE    = ratio(GeneRatio) / ratio(BgRatio),
    bound = sapply(strsplit(GeneRatio, "/"), `[`, 1),
    total = sapply(strsplit(BgRatio,  "/"), `[`, 1),
    label = ID %>% sub("^KEGG_", "", .) %>% gsub("_", " ", .) %>% tolower() %>%
      tools::toTitleCase() %>%
      sub("Ecm", "ECM", .) %>% sub("Cams", "(CAMs)", .),
    sig   = ifelse(p.adjust < 0.05, "adj. p < 0.05", "not significant"),
    plab  = ifelse(p.adjust < 0.001,
                   formatC(p.adjust, format = "e", digits = 1),
                   formatC(p.adjust, format = "f", digits = 3)),
    plab  = paste0("adj. p = ", plab, "   (", bound, "/", total, " genes)")
  ) %>%
  arrange(p.adjust) %>%
  mutate(label = factor(label, levels = rev(unique(label))))

cols <- c("adj. p < 0.05" = "#2F6DB5", "not significant" = "#BDBDBD")

p_kegg <- ggplot(kegg_df, aes(x = FE, y = label, fill = sig)) +
  geom_col(width = 0.7) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey30", linewidth = 0.5) +
  geom_text(aes(label = plab), hjust = -0.05, size = 3.4, colour = "grey25") +
  scale_fill_manual(values = cols, name = NULL) +
  scale_x_continuous(limits = c(0, 3.4), breaks = seq(0, 2.5, 0.5),
                     expand = expansion(mult = c(0, 0))) +
  labs(x = "Fold enrichment within adhesion pathways", y = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y          = element_text(face = "bold", size = 12, colour = "black"),
    axis.text.x          = element_text(size = 11, colour = "grey20"),
    axis.title.x         = element_text(size = 12, face = "bold", margin = margin(t = 8)),
    panel.grid.major.y   = element_blank(),
    panel.grid.minor     = element_blank(),
    panel.grid.major.x   = element_line(colour = "grey90", linewidth = 0.4),
    legend.position      = "top",
    legend.justification = "left",
    legend.text          = element_text(size = 11)
  )

p_kegg
ggsave("Figure2_ATF2_KEGG_enrichment.pdf", p_kegg, width = 9, height = 4.2, device = cairo_pdf)

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")

# EOF