# =============================================================================
# 02  STAGE 1 - visualization: volcano / per-contrast heatmaps / fingerprint
# -----------------------------------------------------------------------------
# Manuscript: Figure 1 family (volcano plots), supporting heatmaps.
# Inputs    : results/proteomics/stage1_objects.rds  (from 01)
# Outputs   : results/proteomics/figures/
# Run       : independently runnable after 01 (reloads stage1_objects.rds). Also
#             defines helpers (volcano_plot, pg_to_label, zscore_rows) reused by
#             later stage-1 scripts, so keep it in the run_all sequence.
# =============================================================================

# =============================================================================
# EXPOSIM Stage 1 -- Visualization
# Reads stage1_objects.rds (from the QC/diffexp script) and produces:
#   - one EnhancedVolcano per contrast (significance = FDR only)
#   - one heatmap per contrast (all FDR-significant proteins, display-capped)
#   - a fingerprint heatmap (union of FDR-significant proteins, all contrasts)
#
# Standalone on purpose: re-run plots without recomputing limma.
# All knobs are in VIZ_PARAMS below.
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(limma)
  library(EnhancedVolcano)
  library(ggrepel)
  library(pheatmap)
  library(RColorBrewer)
})

# =============================================================================
# VIZ_PARAMS
# =============================================================================
VIZ_PARAMS <- list(
  rds_path     = "results/proteomics/stage1_objects.rds",
  out_dir      = "results/proteomics/figures",
  
  fdr_threshold = 0.10,     # significance gate (matches Stage 1 PARAMS$fdr_threshold)
  fc_guide      = 0.5,      # COSMETIC log2FC guide line only -- NOT a filter
  
  volcano_label_top = 20,   # label this many top proteins by p-value
  heatmap_max_rows  = 100,  # cap DISPLAYED rows per heatmap (full set -> CSV)
  
  # reread genes from the Spectronaut export if the rds lacks a gene map
  proteo_fallback = "spectronaut_report.tsv"
)
dir.create(VIZ_PARAMS$out_dir, recursive = TRUE, showWarnings = FALSE)

# =============================================================================
# LOAD
# =============================================================================
obj  <- readRDS(VIZ_PARAMS$rds_path)
key  <- obj$key
res  <- obj$res          # named list of topTable data.frames, rownames = PG
m    <- obj$m_imp        # normalized + imputed matrix used in the model
contrast_names <- names(res)

# --- gene map: PG.ProteinGroups -> PG.Genes (for readable labels) ---
gene_map <- NULL
if (!is.null(obj$gene_map)) {
  gene_map <- obj$gene_map
} else if (file.exists(VIZ_PARAMS$proteo_fallback)) {
  raw <- readr::read_delim(VIZ_PARAMS$proteo_fallback, delim = "\t",
                           show_col_types = FALSE, guess_max = 100000)
  gene_map <- raw %>% dplyr::select(PG.ProteinGroups, PG.Genes) %>% distinct()
}
# label lookup: gene symbol, falling back to PG id when gene is blank/NA
pg_to_label <- function(pg) {
  if (is.null(gene_map)) return(pg)
  g <- gene_map$PG.Genes[match(pg, gene_map$PG.ProteinGroups)]
  ifelse(is.na(g) | g == "", pg, g)
}

# align matrix columns to key rows (model may have dropped NA-covariate samples)
if (!identical(colnames(m), key$run_id)) {
  common <- intersect(colnames(m), key$run_id)
  m   <- m[, common]
  key <- key[match(common, key$run_id), ]
}

# =============================================================================
# 1. VOLCANO PLOTS (two-tier significance: FDR-sig + nominal-sig + NS)
# Direction-coloured: FDR-sig up/down in strong red/blue, nominal-only (raw
# p<0.05, q>=FDR) in muted red/blue, NS in grey. Two horizontal guides: the
# raw-p line matching q=FDR, and the nominal p=0.05 line. Vertical FC guides are
# cosmetic. Built as a plain ggplot for full control over the tiers.
# =============================================================================
volcano_plot <- function(tt, title, fdr_thr, nominal_p = 0.05,
                         fc_guide = 0.5, label_top = 20, pg_labeller = identity) {
  d <- tibble(
    pg     = rownames(tt),
    label  = pg_labeller(rownames(tt)),
    logFC  = tt$logFC,
    P      = tt$P.Value,
    q      = tt$adj.P.Val,
    neglogP = -log10(tt$P.Value)
  )
  up <- d$logFC > 0
  d$tier <- dplyr::case_when(
    d$q < fdr_thr &  up ~ "FDR up",
    d$q < fdr_thr & !up ~ "FDR down",
    d$P < nominal_p &  up ~ "nominal up",
    d$P < nominal_p & !up ~ "nominal down",
    TRUE ~ "NS"
  )
  pal <- c("FDR up"="#c0392b", "FDR down"="#2471a3",
           "nominal up"="#e8a5a0", "nominal down"="#a9cce3", "NS"="grey80")
  n_fdr <- sum(d$q < fdr_thr, na.rm = TRUE)
  n_nom <- sum(d$P < nominal_p & d$q >= fdr_thr, na.rm = TRUE)
  # raw-p position of the FDR threshold (for the horizontal guide)
  fdr_line <- if (any(d$q < fdr_thr)) max(d$P[d$q < fdr_thr], na.rm = TRUE) else NA_real_
  lab_d <- d[order(d$P), ][seq_len(min(label_top, nrow(d))), ]
  
  ggplot(d, aes(logFC, neglogP, color = tier)) +
    geom_point(size = 1.5, alpha = 0.8) +
    scale_color_manual(values = pal, name = NULL,
                       breaks = c("FDR up","FDR down","nominal up","nominal down","NS")) +
    { if (!is.na(fdr_line))
      geom_hline(yintercept = -log10(fdr_line), linetype = "solid", color = "grey40") } +
    geom_hline(yintercept = -log10(nominal_p), linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = c(-fc_guide, fc_guide), linetype = "dotted", color = "grey70") +
    ggrepel::geom_text_repel(data = lab_d, aes(label = label), size = 2.8,
                             max.overlaps = 20, show.legend = FALSE, color = "black") +
    labs(title = title,
         subtitle = sprintf("%d FDR-sig (q<%.2f)  |  %d nominal-only (p<%.2f)",
                            n_fdr, fdr_thr, n_nom, nominal_p),
         caption = sprintf("solid line q=%.2f; dashed p=%.2f; dotted |log2FC|=%.1f (cosmetic)",
                           fdr_thr, nominal_p, fc_guide),
         x = "log2 fold change", y = "-log10(raw p)") +
    theme_bw() + theme(legend.position = "right")
}

for (cn in contrast_names) {
  p <- volcano_plot(res[[cn]], title = cn, fdr_thr = VIZ_PARAMS$fdr_threshold,
                    nominal_p = 0.05, fc_guide = VIZ_PARAMS$fc_guide,
                    label_top = VIZ_PARAMS$volcano_label_top, pg_labeller = pg_to_label)
  ggsave(file.path(VIZ_PARAMS$out_dir, paste0("volcano_", cn, ".pdf")),
         p, width = 9, height = 7)
}
cat("Wrote volcano plots (two-tier FDR + nominal)\n")

# =============================================================================
# 2. PER-CONTRAST HEATMAPS (top-N proteins by p-value, NOT FDR-gated)
# Every contrast gets a heatmap of its most differential proteins, even when
# nothing survives FDR -- the within-SSc and interaction contrasts have real
# sub-threshold structure worth seeing. The FDR-significant count is reported in
# the title and CSV for context, but is not used to select or gate.
# =============================================================================
ann_col <- data.frame(group = key$group, cohort = key$cohort, plate = key$plate)
rownames(ann_col) <- colnames(m)

zscore_rows <- function(x) t(scale(t(x)))   # per-protein z across samples

for (cn in contrast_names) {
  tt <- res[[cn]]
  n_sig  <- sum(tt$adj.P.Val < VIZ_PARAMS$fdr_threshold, na.rm = TRUE)
  sig_pg <- rownames(tt)[which(tt$adj.P.Val < VIZ_PARAMS$fdr_threshold)]
  
  # record the FDR-significant list when there is one (context, not a gate)
  if (length(sig_pg) >= 1)
    write_csv(rownames_to_column(tt[sig_pg, , drop = FALSE], "PG.ProteinGroups"),
              file.path(VIZ_PARAMS$out_dir, paste0("sig_", cn, ".csv")))
  
  # SELECT top-N by raw p-value over ALL proteins (matches the volcano ordering)
  ord    <- order(tt$P.Value)
  show_pg <- rownames(tt)[ord][seq_len(min(VIZ_PARAMS$heatmap_max_rows, nrow(tt)))]
  show_pg <- intersect(show_pg, rownames(m))   # guard against any id mismatch
  if (length(show_pg) < 2) {
    cat(sprintf("  %s: only %d proteins available -- heatmap skipped\n", cn, length(show_pg)))
    next
  }
  
  hm <- zscore_rows(m[show_pg, , drop = FALSE])
  rownames(hm) <- pg_to_label(show_pg)
  
  pheatmap(
    hm, annotation_col = ann_col,
    show_colnames = FALSE,
    show_rownames = nrow(hm) <= 60,   # labels only when legible
    clustering_distance_cols = "correlation",
    color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    main = sprintf("%s -- top %d by p (%d FDR-sig at q<%.2f)",
                   cn, nrow(hm), n_sig, VIZ_PARAMS$fdr_threshold),
    filename = file.path(VIZ_PARAMS$out_dir, paste0("heatmap_", cn, ".pdf")),
    width = 9, height = 10
  )
  cat(sprintf("  %s: heatmap drawn (top %d shown; %d FDR-sig)\n", cn, nrow(hm), n_sig))
}
cat("Wrote per-contrast heatmaps + significant-protein CSVs\n")

# =============================================================================
# 3. FINGERPRINT HEATMAP (union of FDR-significant proteins across contrasts)
#    z-scored, samples annotated + clustered -> per-group up/down signature
# =============================================================================
union_pg <- unique(unlist(lapply(contrast_names, function(cn) {
  tt <- res[[cn]]; rownames(tt)[tt$adj.P.Val < VIZ_PARAMS$fdr_threshold]
})))
cat(sprintf("Fingerprint: %d proteins in union of FDR-significant sets\n",
            length(union_pg)))

if (length(union_pg) >= 2) {
  fp <- zscore_rows(m[union_pg, , drop = FALSE])
  rownames(fp) <- pg_to_label(union_pg)
  pheatmap(
    fp, annotation_col = ann_col,
    show_colnames = FALSE,
    show_rownames = nrow(fp) <= 80,
    clustering_distance_cols = "correlation",
    clustering_distance_rows = "correlation",
    color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    main = sprintf("Differential fingerprint -- union of FDR-sig (%d proteins)",
                   length(union_pg)),
    filename = file.path(VIZ_PARAMS$out_dir, "fingerprint_union.pdf"),
    width = 10, height = 11
  )
  # column-split view: order samples by group (no col clustering) to read
  # the fingerprint as group blocks
  ord <- order(key$group)
  pheatmap(
    fp[, ord], annotation_col = ann_col,
    cluster_cols = FALSE, show_colnames = FALSE,
    show_rownames = nrow(fp) <= 80,
    color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
    main = "Differential fingerprint -- samples ordered by group",
    filename = file.path(VIZ_PARAMS$out_dir, "fingerprint_bygroup.pdf"),
    width = 10, height = 11
  )
  cat("Wrote fingerprint heatmaps\n")
}

cat("\nAll figures in", VIZ_PARAMS$out_dir, "\n")
