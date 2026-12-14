# =============================================================================
# 03  STAGE 1 - gene-set setup: MSigDB collections, PG->gene map, Ig filter,
#     coverage diagnostic, gene-level matrix collapse
# -----------------------------------------------------------------------------
# Manuscript: supports 2.4 (pathway analysis) by defining the gene universe used
#             throughout (pathways, pg2gene, gene_expr).
# Inputs    : results/proteomics/stage1_objects.rds  (from 01)
# Outputs   : in-memory objects (pathways, pg2gene, gene_expr) consumed by 04-06;
#             coverage printed to console. Per-contrast fgsea and GSVA
#             exploration live in exploratory/genesets_fgsea_gsva_patterns.R.
# Run       : part of the stage-1 session (after 02).
# =============================================================================

# =============================================================================
# EXPOSIM Stage 1 -- Gene-set / pathway analysis
# Reads stage1_objects.rds and runs, at the GENE-SET level:
#   (A) fgsea per contrast  -- rank-based, limma t-statistics, no cutoff
#   (B) GSVA/ssGSEA per sample -> pathway x sample matrix, then the SAME four
#       limma contrasts on pathway scores (same design/covariates as proteins)
#       + a pathway-level fingerprint heatmap
#
# COLLECTION is a PARAM. DEFAULT = Reactome (C2:CP:REACTOME), which covers the
# plasma proteome (complement, coagulation, lipid transport, acute phase) far
# better than Hallmark. Hallmark coverage of measured plasma proteins is poor
# (~205/4384 overlap in this dataset), so it is offered as a SECONDARY summary
# layer, not the primary analysis. Switch via GSA_PARAMS$msigdb_collection.
#
# Immunoglobulin V/D/J/C genes dominate plasma proteomics and are absent from
# pathway collections; they are filtered before enrichment (param-controlled).
#
# The script PRINTS assay-vs-collection overlap and WARNS if coverage is too
# thin to trust, before running enrichment.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(fgsea)
  library(GSVA)
  library(msigdbr)
  library(pheatmap)
  library(RColorBrewer)
  library(matrixStats)
  library(ggrepel)
})

# =============================================================================
# GSA_PARAMS
# =============================================================================
GSA_PARAMS <- list(
  rds_path = "results/proteomics/stage1_objects.rds",
  out_dir  = "results/proteomics/genesets",
  
  species = "Homo sapiens",
  # ---- COLLECTIONS to run (each gets its own fgsea + ORA + outputs) ----
  # Hallmark = PRIMARY FDR layer (only 50 sets -> survives correction, but poor
  #   plasma coverage ~205/4384). Reactome = NOMINAL/exploratory layer (better
  #   plasma coverage; report raw-p<nominal_p enrichments, labelled exploratory).
  collections = list(
    hallmark = list(collection = "H",  subcollection = NULL),
    reactome = list(collection = "C2", subcollection = "CP:REACTOME")
  ),
  # back-compat single-collection fields (used if collections is NULL):
  msigdb_collection    = "C2",
  msigdb_subcollection = "CP:REACTOME",
  
  # ---- immunoglobulin filtering ----
  filter_ig     = TRUE,
  ig_pattern    = "^IG[HKL][VDJC]|^IGH[ADEGM]$|^IGKC$|^IGLC[0-9]*$|^JCHAIN$",
  
  # ---- coverage guard ----
  min_overlap_warn = 100,   # warn if measured genes overlapping the collection < this
  
  rank_metric    = "t",
  fgsea_min_size = 5,
  fgsea_max_size = 500,
  fgsea_eps      = 0,
  
  gsva_method   = "ssgsea",
  gsva_min_size = 5,
  
  fdr_threshold = 0.1,
  nominal_p     = 0.05,   # raw-p tier reported alongside FDR (exploratory)
  ora_max_input = 500,    # cap on sig-protein input list size for ORA
  # ---- Track 2: per-exposure analyses ----
  t2_min_group_n   = 5,      # min samples per group to keep it in a contrast
  t2_atrisk_cut    = 0.5,    # value >= this = at-risk on that exposure
  t2_floor         = 0.1,    # value < this = unexposed (0); [floor,cut) = low
  # NOTE: exposure_contrasts (which per-exposure contrasts to run) is defined in
  # the main PARAMS section and read via obj$PARAMS in Track 2.
  # ---- per-exposure magnitude comparison sets (effect size, not hit count) ----
  # Same diagnostic as the global one, applied within each exposure. Contrasts
  # not present for an exposure are skipped.
  t2_magnitude_sets = list(
    exposure_effect = c("exp_in_SSc","exp_in_worker","exp_low_in_SSc",
                        "exp_low_in_worker","exp_high_vs_low_SSc","exp_high_vs_low_wrk"),
    disease_effect  = c("disease_in_exp","disease_in_unexp","disease_in_low"),
    vs_control      = c("worker_exp_vs_CTRL","SSc_exp_vs_CTRL","SSc_unexp_vs_CTRL")
  ),
  seed = 42
)
set.seed(GSA_PARAMS$seed)
dir.create(GSA_PARAMS$out_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# LOAD
# =============================================================================
obj <- readRDS(GSA_PARAMS$rds_path)
key <- obj$key; res <- obj$res; m <- obj$m_imp; gene_map <- obj$gene_map
contrast_names <- names(res)

if (!identical(colnames(m), key$run_id)) {
  common <- intersect(colnames(m), key$run_id)
  m <- m[, common]; key <- key[match(common, key$run_id), ]
}

# =============================================================================
# 1. GENE SETS via msigdbr  (handles >=10 vs older arg names)
# =============================================================================
msig <- tryCatch(
  msigdbr(species = GSA_PARAMS$species,
          collection = GSA_PARAMS$msigdb_collection,
          subcollection = GSA_PARAMS$msigdb_subcollection),
  error = function(e)  # fall back to legacy arg names (msigdbr < 10)
    msigdbr(species = GSA_PARAMS$species,
            category = GSA_PARAMS$msigdb_collection,
            subcategory = GSA_PARAMS$msigdb_subcollection)
)
sym_col <- if ("gene_symbol" %in% colnames(msig)) "gene_symbol" else "human_gene_symbol"
pathways <- split(msig[[sym_col]], msig$gs_name)
pathways <- lapply(pathways, unique)
cat(sprintf("Loaded %d gene sets from MSigDB %s / %s\n",
            length(pathways), GSA_PARAMS$msigdb_collection,
            GSA_PARAMS$msigdb_subcollection %||% "(none)"))

# =============================================================================
# 2. PROTEIN GROUP -> GENE SYMBOL MAPPING (+ Ig filter)
# =============================================================================
lead_gene <- function(pg_genes) str_split(pg_genes, ";", simplify = TRUE)[, 1]

pg2gene <- gene_map %>%
  mutate(gene = str_trim(lead_gene(PG.Genes))) %>%
  filter(!is.na(gene), gene != "") %>%
  dplyr::select(PG.ProteinGroups, gene)

n_before <- nrow(pg2gene)
if (GSA_PARAMS$filter_ig) {
  pg2gene <- pg2gene %>% filter(!str_detect(gene, GSA_PARAMS$ig_pattern))
  cat(sprintf("Immunoglobulin filter: removed %d Ig genes (%d -> %d)\n",
              n_before - nrow(pg2gene), n_before, nrow(pg2gene)))
}

# =============================================================================
# 2b. COVERAGE DIAGNOSTIC  -- assay vs collection, BEFORE enrichment
# =============================================================================
collection_genes <- unique(unlist(pathways))
measured_genes   <- unique(pg2gene$gene)
overlap_genes    <- intersect(measured_genes, collection_genes)
cat(sprintf("\n--- COVERAGE ---\n"))
cat(sprintf("Collection genes: %d | measured (non-Ig) genes: %d | overlap: %d (%.1f%% of measured)\n",
            length(collection_genes), length(measured_genes),
            length(overlap_genes),
            100 * length(overlap_genes) / max(1, length(measured_genes))))
# how many sets retain >= min_size of the measured genes (the testable sets)
testable <- sapply(pathways, function(g)
  sum(measured_genes %in% g) >= GSA_PARAMS$fgsea_min_size)
cat(sprintf("Gene sets with >=%d measured genes (testable): %d of %d\n",
            GSA_PARAMS$fgsea_min_size, sum(testable), length(pathways)))
if (length(overlap_genes) < GSA_PARAMS$min_overlap_warn) {
  warning(sprintf(paste0(
    "THIN COVERAGE: only %d measured genes overlap this collection. ",
    "Enrichment will be unreliable. Consider C2:CP:REACTOME or C5:GO:BP, ",
    "which cover the plasma proteome better than Hallmark."),
    length(overlap_genes)))
  cat("\n*** WARNING: thin coverage -- see message above. Results may be unreliable. ***\n")
}

# =============================================================================
# 3. COLLAPSE TO ONE ROW PER GENE (most-variable protein group)
# =============================================================================
m_df <- as.data.frame(m) %>% rownames_to_column("PG.ProteinGroups") %>%
  inner_join(pg2gene, by = "PG.ProteinGroups")
vars <- m_df %>% column_to_rownames("PG.ProteinGroups") %>%
  dplyr::select(-gene) %>% as.matrix() %>% rowVars()
m_df$.rowvar <- vars
gene_mat <- m_df %>% group_by(gene) %>%
  slice_max(.rowvar, n = 1, with_ties = FALSE) %>% ungroup() %>%
  column_to_rownames("PG.ProteinGroups")
gene_expr <- gene_mat %>% dplyr::select(-gene, -.rowvar) %>% as.matrix()
rownames(gene_expr) <- gene_mat$gene
cat(sprintf("Collapsed to %d unique genes for scoring\n", nrow(gene_expr)))
