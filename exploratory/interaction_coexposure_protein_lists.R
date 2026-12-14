# =============================================================================
# PROTEIN LISTS: (1) SSc+exposure-interaction exclusive, (2) co-exposure exclusive
# Read from saved limma CSVs so section boundaries do not matter. Nominal p.
# =============================================================================
{
  np <- GSA_PARAMS$nominal_p
  sig_ids <- function(path) {
    if (!file.exists(path)) { cat("  missing:", path, "\n"); return(character(0)) }
    d <- readr::read_csv(path, show_col_types = FALSE)
    d$PG.ProteinGroups[d$P.Value < np]
  }
  lab <- function(ids) if (exists("pg_to_label")) pg_to_label(ids) else ids
  sdir <- "results/proteomics"
  # --- silica as the reference exposure for the interaction list ---
  si <- file.path(sdir, "stage2_crystalline_silica")
  so <- file.path(sdir, "stage2_solvents")
  
  # LIST 1: interaction-exclusive = sig in exp_in_SSc (silica) but NOT in
  # worker_exp_vs_CTRL and NOT in disease_in_unexp.
  l1_in  <- sig_ids(file.path(si, "limma_exp_in_SSc.csv"))
  l1_out <- union(sig_ids(file.path(si, "limma_worker_exp_vs_CTRL.csv")),
                  sig_ids(file.path(si, "limma_disease_in_unexp.csv")))
  list1 <- setdiff(l1_in, l1_out)
  
  # LIST 2: co-exposure-exclusive = sig in both_vs_neither but NOT in
  # silica exp_in_SSc and NOT in solvent exp_in_SSc.
  l2_in  <- sig_ids(file.path(sdir, "coexposure_silica_solvent", "limma_both_vs_neither.csv"))
  l2_out <- union(sig_ids(file.path(si, "limma_exp_in_SSc.csv")),
                  sig_ids(file.path(so, "limma_exp_in_SSc.csv")))
  list2 <- setdiff(l2_in, l2_out)
  
  readr::write_csv(tibble(PG.ProteinGroups = list1, gene = lab(list1)),
                   file.path(sdir, "list1_interaction_exclusive.csv"))
  readr::write_csv(tibble(PG.ProteinGroups = list2, gene = lab(list2)),
                   file.path(sdir, "list2_coexposure_exclusive.csv"))
  cat(sprintf("\nLIST 1 (SSc+exposure interaction-exclusive): %d proteins\n", length(list1)))
  cat(sprintf("LIST 2 (co-exposure-exclusive): %d proteins\n", length(list2)))
  
  # ---- LINK proteins to pathways: membership (primary) + ORA (secondary) ----
  univ_genes <- unique(pg2gene$gene)
  pg2g <- function(ids) unique(pg2gene$gene[match(ids, pg2gene$PG.ProteinGroups)])
  link_membership <- function(ids, tag) {
    genes <- pg2g(ids); genes <- genes[!is.na(genes)]
    if (!length(genes)) { cat(sprintf("  %s: no mapped genes\n", tag)); return(invisible()) }
    rows <- lapply(genes, function(g) {
      inpw <- names(pathways)[sapply(pathways, function(p) g %in% p)]
      tibble(gene = g, n_pathways = length(inpw),
             pathways = if (length(inpw)) paste(inpw, collapse = ";") else NA_character_)
    })
    readr::write_csv(bind_rows(rows), file.path(sdir, paste0(tag, "_pathway_membership.csv")))
    # ORA (secondary, underpowered at small list size)
    if (length(genes) >= 3) {
      fo <- tryCatch(as_tibble(fora(pathways, genes = genes, universe = univ_genes,
                                    minSize = GSA_PARAMS$fgsea_min_size, maxSize = GSA_PARAMS$fgsea_max_size)),
                     error = function(e) NULL)
      if (!is.null(fo) && nrow(fo)) {
        fo %>% mutate(overlapGenes = map_chr(overlapGenes, ~paste(.x, collapse=";"))) %>%
          arrange(padj) %>%
          readr::write_csv(file.path(sdir, paste0(tag, "_ORA.csv")))
        cat(sprintf("  %s: %d genes -> membership + ORA (%d sets, min padj %.3f)\n",
                    tag, length(genes), nrow(fo), min(fo$padj, na.rm = TRUE)))
      }
    } else cat(sprintf("  %s: %d genes -> membership only (too few for ORA)\n", tag, length(genes)))
  }
  link_membership(list1, "list1_interaction_exclusive")
  link_membership(list2, "list2_coexposure_exclusive")
  
  # ---- HEATMAP: pathways (rows) x proteins (cols), cell = protein logFC in its
  # defining contrast (red up / blue down), blank if protein not in that pathway.
  link_heatmap <- function(ids, defining_csv, tag) {
    if (!length(ids) || !file.exists(defining_csv)) {
      cat(sprintf("  %s heatmap: skipped\n", tag)); return(invisible()) }
    d <- readr::read_csv(defining_csv, show_col_types = FALSE)
    lfc  <- d$logFC[match(ids, d$PG.ProteinGroups)]
    gene <- pg2gene$gene[match(ids, pg2gene$PG.ProteinGroups)]  # aligned to ids
    ok <- !is.na(gene) & !is.na(lfc)
    gene <- gene[ok]; lfc <- lfc[ok]
    # collapse duplicate genes (keep max |logFC|)
    if (length(gene)) {
      ord <- order(-abs(lfc)); gene <- gene[ord]; lfc <- lfc[ord]
      dup <- duplicated(gene); gene <- gene[!dup]; lfc <- lfc[!dup]
    }
    if (length(gene) < 2) { cat(sprintf("  %s heatmap: <2 mapped\n", tag)); return(invisible()) }
    pw_hit <- names(pathways)[sapply(pathways, function(p) any(gene %in% p))]
    if (length(pw_hit) < 1) { cat(sprintf("  %s heatmap: no pathways\n", tag)); return(invisible()) }
    M <- matrix(NA_real_, length(pw_hit), length(gene),
                dimnames = list(str_trunc(str_remove(pw_hit,"^HALLMARK_|^REACTOME_|^GOBP_"),50), gene))
    for (i in seq_along(pw_hit)) for (j in seq_along(gene))
      if (gene[j] %in% pathways[[pw_hit[i]]]) M[i, j] <- lfc[j]
    rng <- max(abs(M), na.rm = TRUE)
    pheatmap(M, cluster_rows = FALSE, cluster_cols = FALSE,
             color = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
             breaks = seq(-rng, rng, length.out = 101), na_col = "grey95",
             show_rownames = TRUE, fontsize_row = 7, fontsize_col = 8,
             main = sprintf("%s: protein logFC by pathway", tag),
             filename = file.path(sdir, paste0(tag, "_pathway_logFC_heatmap.pdf")),
             width = max(6, 0.3*ncol(M)+3), height = max(4, 0.22*nrow(M)+1.5))
    cat(sprintf("  %s heatmap: %d pathways x %d proteins\n", tag, nrow(M), ncol(M)))
  }
  link_heatmap(list1, file.path(si, "limma_exp_in_SSc.csv"), "list1_interaction_exclusive")
  link_heatmap(list2, file.path(sdir, "coexposure_silica_solvent", "limma_both_vs_neither.csv"),
               "list2_coexposure_exclusive")
}
