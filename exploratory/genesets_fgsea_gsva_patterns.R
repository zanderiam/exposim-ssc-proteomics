# =============================================================================
# 4. (A) fgsea PER CONTRAST
# =============================================================================
fgsea_all <- list()
for (cn in contrast_names) {
  tt <- res[[cn]] %>% rownames_to_column("PG.ProteinGroups") %>%
    inner_join(pg2gene, by = "PG.ProteinGroups")
  ranks <- tt %>% group_by(gene) %>%
    slice_max(abs(.data[[GSA_PARAMS$rank_metric]]), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    dplyr::select(gene, stat = all_of(GSA_PARAMS$rank_metric)) %>% deframe()
  ranks <- sort(ranks, decreasing = TRUE)
  
  fg <- fgsea(pathways = pathways, stats = ranks,
              minSize = GSA_PARAMS$fgsea_min_size,
              maxSize = GSA_PARAMS$fgsea_max_size,
              eps = GSA_PARAMS$fgsea_eps,
              BPPARAM = BiocParallel::SerialParam()) %>%  # serial: avoids
    # the parallel-worker "serialize/error writing to connection" failure that
    # caused some contrasts to return 0 sets erratically.
    as_tibble() %>% arrange(padj) %>% mutate(contrast = cn)
  fgsea_all[[cn]] <- fg
  fg %>% mutate(leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";"))) %>%
    write_csv(file.path(GSA_PARAMS$out_dir, paste0("fgsea_", cn, ".csv")))
  cat(sprintf("  %s: %d FDR<%.2f | %d nominal p<%.2f (of %d tested)\n",
              cn, sum(fg$padj < GSA_PARAMS$fdr_threshold, na.rm = TRUE),
              GSA_PARAMS$fdr_threshold,
              sum(fg$pval < GSA_PARAMS$nominal_p, na.rm = TRUE),
              GSA_PARAMS$nominal_p, nrow(fg)))
}

fgsea_tab <- bind_rows(fgsea_all)

# ---- FOCUSED fgsea NES heatmap: only the THREE classification contrasts, rows
# grouped by exposure/disease/combination pattern. "exposure" here = any-agent
# (global design uses max exposure across agents), so read it as a coarse view;
# the per-agent clean version is in Track 2.
gc <- c(exp_in_SSc = "SSc_high_vs_SSc_unexp",   # exposure within disease
        disease    = "SSc_unexp_vs_CTRL",        # disease without exposure
        exp_in_wrk = "WDS_high_vs_CTRL")          # exposure without disease
gc <- gc[gc %in% names(fgsea_all)]
if (length(gc) == 3) {
  thr <- GSA_PARAMS$nominal_p
  pull_pw <- function(cn) {
    x <- fgsea_all[[cn]]
    if (is.null(x) || !all(c("pathway","NES","pval","padj") %in% names(x)) || nrow(x) == 0)
      return(tibble(pathway = character(0), NES = numeric(0),
                    pval = numeric(0), padj = numeric(0)))
    dplyr::select(x, pathway, NES, pval, padj)
  }
  cls <- pull_pw(gc[["exp_in_SSc"]]) %>% rename(NES_expSSc=NES, p_expSSc=pval, q_expSSc=padj) %>%
    inner_join(pull_pw(gc[["disease"]])   %>% rename(NES_dis=NES, p_dis=pval, q_dis=padj), "pathway") %>%
    inner_join(pull_pw(gc[["exp_in_wrk"]])%>% rename(NES_wrk=NES, p_wrk=pval, q_wrk=padj), "pathway") %>%
    mutate(sig_expSSc=p_expSSc<thr, sig_dis=p_dis<thr, sig_wrk=p_wrk<thr,
           pattern = dplyr::case_when(
             sig_expSSc & !sig_dis & !sig_wrk                      ~ "exposed-SSc specific",
             sig_expSSc & sig_wrk & sign(NES_expSSc)==sign(NES_wrk) ~ "exposure-specific",
             sig_wrk    & !sig_expSSc & !sig_dis                    ~ "exposure-specific",
             sig_dis    & !sig_expSSc                               ~ "disease-specific",
             sig_dis                                                ~ "disease-associated",
             sig_expSSc | sig_wrk                                   ~ "exposure-associated (partial)",
             TRUE                                                   ~ "ns")) %>%
    filter(pattern != "ns")
  if (nrow(cls) >= 2) {
    ord <- c("exposure-specific","exposed-SSc specific","disease-specific",
             "disease-associated","exposure-associated (partial)")
    cls <- cls %>% mutate(pattern = factor(pattern, levels = ord)) %>%
      arrange(pattern, p_expSSc)
    write_csv(cls %>% dplyr::select(pathway, pattern, NES_expSSc, NES_dis, NES_wrk,
                                    p_expSSc, p_dis, p_wrk),
              file.path(GSA_PARAMS$out_dir, "fgsea_pattern_classification.csv"))
    cls_disp <- head(cls, 40)   # display cap; names stay legible
    nes_mat <- as.matrix(cls_disp[, c("NES_expSSc","NES_dis","NES_wrk")])
    colnames(nes_mat) <- c("exp_in_SSc","disease_in_unexp","worker_exp_vs_CTRL")
    rn <- str_trunc(str_remove(cls_disp$pathway, "^HALLMARK_|^REACTOME_|^GOBP_"), 50)
    rownames(nes_mat) <- make.unique(rn)
    nes_mat[is.na(nes_mat)] <- 0
    fdr <- GSA_PARAMS$fdr_threshold
    star <- matrix("", nrow(nes_mat), 3, dimnames = dimnames(nes_mat))
    star[, 1] <- ifelse(!is.na(cls_disp$q_expSSc) & cls_disp$q_expSSc < fdr, "*", "")
    star[, 2] <- ifelse(!is.na(cls_disp$q_dis)    & cls_disp$q_dis    < fdr, "*", "")
    star[, 3] <- ifelse(!is.na(cls_disp$q_wrk)    & cls_disp$q_wrk    < fdr, "*", "")
    row_ann <- data.frame(pattern = cls_disp$pattern, row.names = rownames(nes_mat))
    ann_colors <- list(pattern = c(
      "exposure-specific"="#27ae60", "exposed-SSc specific"="#e67e22",
      "disease-specific"="#8e44ad", "disease-associated"="#c39bd3",
      "exposure-associated (partial)"="#a9dfbf"))
    rng <- max(abs(nes_mat), na.rm = TRUE)
    pheatmap(nes_mat, cluster_rows = FALSE, cluster_cols = FALSE,
             display_numbers = star, number_color = "black", fontsize_number = 11,
             annotation_row = row_ann, annotation_colors = ann_colors,
             color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
             breaks = seq(-rng, rng, length.out = 101),
             show_rownames = TRUE, fontsize_row = 7, gaps_col = c(1, 2),
             main = sprintf("Pathway pattern (top %d of %d; * FDR<%.2f; exposure=any-agent)",
                            nrow(nes_mat), nrow(cls), fdr),
             filename = file.path(GSA_PARAMS$out_dir, "fgsea_NES_heatmap.pdf"),
             width = 10, height = max(4, 0.26 * nrow(nes_mat) + 1.5))
    cat(sprintf("Wrote focused fgsea pattern heatmap (%d pathways)\n", nrow(nes_mat)))
  } else cat("fgsea pattern heatmap: <2 classified pathways, skipped\n")
} else {
  cat("fgsea pattern heatmap: the 3 classification contrasts not all present, skipped\n")
}
cat("Wrote fgsea tables + NES heatmap\n")

# =============================================================================
# 4b. MULTI-COLLECTION fgsea + ORA + BUBBLE PLOTS
#   - Hallmark (50 sets) = primary FDR layer; Reactome = nominal/exploratory.
#   - ORA (hypergeometric, fgsea::fora) on FDR-significant proteins per contrast,
#     universe = measured genes. Falls back to nominal-sig proteins if no FDR hit.
#   - Bubble plot per collection x contrast: x=NES, y=pathway, size=set size,
#     color=padj, showing pathways down to nominal p.
# This block is self-contained; it does NOT alter the Reactome objects used by
# the GSVA / pathway-limma / concordance flow below.
# =============================================================================
fetch_collection <- function(coll, sub) {
  msig <- tryCatch(
    msigdbr(species = GSA_PARAMS$species, collection = coll, subcollection = sub),
    error = function(e)
      msigdbr(species = GSA_PARAMS$species, category = coll, subcategory = sub))
  sc <- if ("gene_symbol" %in% colnames(msig)) "gene_symbol" else "human_gene_symbol"
  lapply(split(msig[[sc]], msig$gs_name), unique)
}

# ranking + sig-gene helpers reused per contrast
ranks_for <- function(cn) {
  res[[cn]] %>% rownames_to_column("PG.ProteinGroups") %>%
    inner_join(pg2gene, by = "PG.ProteinGroups") %>%
    group_by(gene) %>%
    slice_max(abs(.data[[GSA_PARAMS$rank_metric]]), n = 1, with_ties = FALSE) %>%
    ungroup() %>% dplyr::select(gene, stat = all_of(GSA_PARAMS$rank_metric)) %>%
    deframe() %>% sort(decreasing = TRUE)
}
siggenes_for <- function(cn) {
  tt <- res[[cn]] %>% rownames_to_column("PG.ProteinGroups") %>%
    inner_join(pg2gene, by = "PG.ProteinGroups")
  fdr <- tt %>% filter(adj.P.Val < GSA_PARAMS$fdr_threshold) %>% pull(gene) %>% unique()
  if (length(fdr) >= GSA_PARAMS$fgsea_min_size) return(list(genes = fdr, tier = "FDR"))
  nom <- tt %>% filter(P.Value < GSA_PARAMS$nominal_p) %>% pull(gene) %>% unique()
  list(genes = nom, tier = "nominal")   # fallback when too few FDR hits
}

fgsea_multi <- list(); ora_multi <- list()
for (coll_name in names(GSA_PARAMS$collections)) {
  cc <- GSA_PARAMS$collections[[coll_name]]
  pw <- fetch_collection(cc$collection, cc$subcollection)
  univ <- unique(pg2gene$gene)                       # ORA universe = measured genes
  ov   <- length(intersect(univ, unique(unlist(pw))))
  cat(sprintf("\n[%s] %d sets | measured-gene overlap: %d\n",
              coll_name, length(pw), ov))
  if (ov < GSA_PARAMS$min_overlap_warn)
    cat(sprintf("  *** thin coverage (%d) -- %s results are exploratory ***\n", ov, coll_name))
  
  for (cn in contrast_names) {
    # ---- fgsea ----
    fg <- fgsea(pathways = pw, stats = ranks_for(cn),
                minSize = GSA_PARAMS$fgsea_min_size, maxSize = GSA_PARAMS$fgsea_max_size,
                eps = GSA_PARAMS$fgsea_eps, BPPARAM = BiocParallel::SerialParam()) %>%
      as_tibble() %>% mutate(contrast = cn, collection = coll_name)
    fgsea_multi[[paste(coll_name, cn, sep = "::")]] <- fg
    
    # ---- ORA (hypergeometric) ----
    sg <- siggenes_for(cn)
    if (length(sg$genes) >= 3) {
      fo <- fora(pathways = pw, genes = head(sg$genes, GSA_PARAMS$ora_max_input),
                 universe = univ, minSize = GSA_PARAMS$fgsea_min_size,
                 maxSize = GSA_PARAMS$fgsea_max_size) %>%
        as_tibble() %>% mutate(contrast = cn, collection = coll_name,
                               input_tier = sg$tier, n_input = length(sg$genes))
      ora_multi[[paste(coll_name, cn, sep = "::")]] <- fo
    }
  }
}

# ---- write combined multi-collection tables ----
fgsea_multi_tab <- bind_rows(fgsea_multi) %>%
  mutate(fdr_sig = padj < GSA_PARAMS$fdr_threshold,
         nominal_sig = pval < GSA_PARAMS$nominal_p)
fgsea_multi_tab %>% mutate(leadingEdge = map_chr(leadingEdge, ~paste(.x, collapse=";"))) %>%
  write_csv(file.path(GSA_PARAMS$out_dir, "fgsea_multicollection.csv"))
if (length(ora_multi)) {
  ora_multi_tab <- bind_rows(ora_multi) %>%
    mutate(fdr_sig = padj < GSA_PARAMS$fdr_threshold,
           nominal_sig = pval < GSA_PARAMS$nominal_p)
  ora_multi_tab %>% mutate(overlapGenes = map_chr(overlapGenes, ~paste(.x, collapse=";"))) %>%
    write_csv(file.path(GSA_PARAMS$out_dir, "ora_multicollection.csv"))
}

# ---- per-collection two-tier count summary ----
cat("\n--- fgsea counts by collection (FDR | nominal) ---\n")
print(as.data.frame(fgsea_multi_tab %>% group_by(collection, contrast) %>%
                      summarise(FDR = sum(fdr_sig, na.rm = TRUE),
                                nominal = sum(nominal_sig, na.rm = TRUE), .groups = "drop")),
      row.names = FALSE)

# ---- fgsea vs ORA concordance (both flag the same pathway in a contrast) ----
if (length(ora_multi)) {
  concord <- inner_join(
    fgsea_multi_tab %>% filter(nominal_sig) %>%
      dplyr::select(collection, contrast, pathway, fgsea_NES = NES, fgsea_padj = padj),
    ora_multi_tab %>% filter(nominal_sig) %>%
      dplyr::select(collection, contrast, pathway, ora_padj = padj),
    by = c("collection", "contrast", "pathway"))
  write_csv(concord, file.path(GSA_PARAMS$out_dir, "fgsea_ora_concordance.csv"))
  cat(sprintf("\nfgsea+ORA concordant (nominal) pathway-contrast pairs: %d\n", nrow(concord)))
}

# ---- BUBBLE PLOTS: per collection, 4 contrasts per page (dynamically paged) ----
for (coll_name in names(GSA_PARAMS$collections)) {
  bub <- fgsea_multi_tab %>% filter(collection == coll_name, pval < GSA_PARAMS$nominal_p)
  if (nrow(bub) == 0) { cat(sprintf("bubble[%s]: no nominal sets\n", coll_name)); next }
  bub <- bub %>% group_by(contrast) %>% slice_min(pval, n = 12) %>% ungroup() %>%
    mutate(pathway_short = str_trunc(str_remove(pathway,
                                                "^HALLMARK_|^REACTOME_|^GOBP_"), 42),
           neglog10padj = -log10(padj))
  cons  <- unique(bub$contrast)
  pages <- split(cons, ceiling(seq_along(cons) / 4))   # 4 contrasts per page
  pdf(file.path(GSA_PARAMS$out_dir, paste0("bubble_", coll_name, ".pdf")),
      width = 12, height = 9)
  for (pg in pages) {
    d <- bub %>% filter(contrast %in% pg)
    p_bub <- ggplot(d, aes(NES, reorder(pathway_short, NES),
                           size = size, color = neglog10padj)) +
      geom_point(alpha = 0.85) +
      facet_wrap(~ contrast, ncol = 2, scales = "free_y") +
      scale_color_viridis_c(name = "-log10(padj)") +
      geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
      labs(title = sprintf("%s: enriched pathways (nominal p<%.2f)", coll_name, GSA_PARAMS$nominal_p),
           x = "NES", y = NULL, size = "set size") +
      theme_bw() + theme(axis.text.y = element_text(size = 7),
                         strip.text = element_text(size = 9))
    print(p_bub)
  }
  dev.off()
  cat(sprintf("Wrote bubble_%s.pdf (4 contrasts/page)\n", coll_name))
}
cat("Wrote multi-collection fgsea + ORA + bubble plots\n")


# =============================================================================
# 5. (B) GSVA / ssGSEA PER SAMPLE
# =============================================================================
gsva_par <- if (GSA_PARAMS$gsva_method == "ssgsea") {
  ssgseaParam(gene_expr, pathways, minSize = GSA_PARAMS$gsva_min_size)
} else {
  gsvaParam(gene_expr, pathways, minSize = GSA_PARAMS$gsva_min_size)
}
path_scores <- gsva(gsva_par)
cat(sprintf("GSVA (%s): %d pathways x %d samples\n",
            GSA_PARAMS$gsva_method, nrow(path_scores), ncol(path_scores)))
stopifnot(identical(colnames(path_scores), key$run_id))
write_csv(rownames_to_column(as.data.frame(path_scores), "pathway"),
          file.path(GSA_PARAMS$out_dir, "pathway_scores_per_sample.csv"))

# =============================================================================
# 6. SAME NINE CONTRASTS ON PATHWAY SCORES (mirrors protein-level section 12)
#    Six pairwise (means model) + three factorial marginal effects.
# =============================================================================
P <- obj$PARAMS

# drop_aliased() is defined once in the early helpers block (top of script).

# ---- means model: full pairwise set over the six groups ----
rhs <- c("0", "group", P$default_covariates,
         if (P$include_plate_in_model) "plate" else NULL)
design <- model.matrix(as.formula(paste("~", paste(rhs, collapse = " + "))), data = key)
colnames(design) <- make.names(colnames(design))
design <- drop_aliased(design, "pathway means")
kept <- as.integer(rownames(design))
ps_model <- path_scores[, kept, drop = FALSE]
stopifnot(ncol(ps_model) == nrow(design))

sixg <- intersect(c("CTRL","WDS_low","WDS_high","SSc_unexp","SSc_low","SSc_high"),
                  levels(droplevels(key$group)))
pl_con <- c()
for (i in seq_along(sixg)) for (j in seq_along(sixg)) if (i < j) {
  a <- sixg[j]; b <- sixg[i]
  ca <- paste0("group", make.names(a)); cb <- paste0("group", make.names(b))
  if (ca %in% colnames(design) && cb %in% colnames(design))
    pl_con[paste0(a, "_vs_", b)] <- paste(ca, "-", cb)
}
contrasts_pl <- makeContrasts(contrasts = pl_con, levels = design)
colnames(contrasts_pl) <- names(pl_con)
fitp2 <- eBayes(contrasts.fit(lmFit(ps_model, design), contrasts_pl))
path_res <- lapply(colnames(contrasts_pl),
                   function(cn) topTable(fitp2, coef = cn, number = Inf, adjust.method = "BH"))
names(path_res) <- colnames(contrasts_pl)

# ---- factorial model: disease x exposure-dose + dose-trend interaction ----
key$disease <- factor(ifelse(key$group %in% c("SSc_unexp","SSc_low","SSc_high"),
                             "SSc", "nonSSc"), levels = c("nonSSc","SSc"))
key$dose <- dplyr::case_when(
  key$group %in% c("WDS_high","SSc_high") ~ 2L,
  key$group %in% c("WDS_low","SSc_low")   ~ 1L, TRUE ~ 0L)
rhs_fac <- c("disease", "dose", "disease:dose", P$default_covariates,
             if (P$include_plate_in_model) "plate" else NULL)
design_fac <- model.matrix(as.formula(paste("~", paste(rhs_fac, collapse = " + "))),
                           data = key)
colnames(design_fac) <- make.names(colnames(design_fac))
design_fac <- drop_aliased(design_fac, "pathway factorial")
kept_fac <- as.integer(rownames(design_fac))
ps_fac   <- path_scores[, kept_fac, drop = FALSE]
stopifnot(ncol(ps_fac) == nrow(design_fac))
fitp_fac <- eBayes(lmFit(ps_fac, design_fac))

dcols <- colnames(design_fac)
marg_coefs <- c(
  diseased_vs_healthy = dcols[grepl("^disease", dcols) & !grepl("dose", dcols)][1],
  exposure_dose_trend = dcols[grepl("^dose", dcols) & !grepl("disease", dcols)][1],
  disease_x_exposure  = dcols[grepl("disease", dcols) & grepl("dose", dcols)][1]
)
marg_coefs <- marg_coefs[!is.na(marg_coefs)]
for (nm in names(marg_coefs))
  path_res[[nm]] <- topTable(fitp_fac, coef = marg_coefs[[nm]],
                             number = Inf, adjust.method = "BH")

for (cn in names(path_res))
  write_csv(rownames_to_column(path_res[[cn]], "pathway"),
            file.path(GSA_PARAMS$out_dir, paste0("pathway_limma_", cn, ".csv")))
cat(sprintf("\nPathway-level limma -- sig (q<%.2f) per contrast:\n", GSA_PARAMS$fdr_threshold))
print(sapply(path_res, function(r) sum(r$adj.P.Val < GSA_PARAMS$fdr_threshold)))

# =============================================================================
# 7. PATHWAY FINGERPRINT HEATMAP
# =============================================================================
ann_col <- data.frame(group = key$group, cohort = key$cohort, plate = key$plate)
rownames(ann_col) <- colnames(path_scores)
sig_paths <- unique(unlist(lapply(path_res, function(r)
  rownames(r)[r$adj.P.Val < GSA_PARAMS$fdr_threshold])))
if (length(sig_paths) < 2)
  sig_paths <- names(sort(rowVars(path_scores), decreasing = TRUE))[1:min(30, nrow(path_scores))]
fp <- path_scores[sig_paths, , drop = FALSE]
rownames(fp) <- rownames(fp) %>% str_remove("^HALLMARK_|^REACTOME_|^GOBP_") %>% str_trunc(55)
ord <- order(key$group)
pheatmap(t(scale(t(fp)))[, ord], annotation_col = ann_col,
         cluster_cols = FALSE, show_colnames = FALSE,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
         main = "Pathway fingerprint (samples ordered by group)",
         filename = file.path(GSA_PARAMS$out_dir, "pathway_fingerprint.pdf"),
         width = 10, height = max(4, 0.3 * nrow(fp)))
cat("Wrote pathway fingerprint heatmap\n")

saveRDS(list(GSA_PARAMS = GSA_PARAMS, fgsea = fgsea_all,
             path_scores = path_scores, path_res = path_res,
             coverage = list(measured = length(measured_genes),
                             overlap = length(overlap_genes),
                             testable_sets = sum(testable))),
        file.path(GSA_PARAMS$out_dir, "geneset_objects.rds"))
cat("\nDone. Pathway results in", GSA_PARAMS$out_dir, "\n")

# =============================================================================
# 8. INTEGRATED SUMMARY  -- merge fgsea + pathway-limma, per contrast
#    Append to stage1_geneset_pathway.R after section 7.
#
# Produces, per contrast, one table aligning the two pathway-level tests:
#   fgsea (rank-based on protein t-stats) and pathway-limma (covariate-adjusted
#   GSVA scores). The "concordant" flag = significant in BOTH AND same direction
#   -- these are the findings to build on.
#
# Also builds a cross-contrast matrix that flags the interpretation patterns:
#   disease-associated / exposure-associated / exposure-x-disease interaction.
# =============================================================================

fdr <- GSA_PARAMS$fdr_threshold

# ---- 8a. per-contrast merged tables -------------------------------------------
contrast_names <- intersect(names(fgsea_all), names(path_res))

# --- DIAGNOSTIC: check each contrast's two inputs before the summary loop ---
for (cn in contrast_names) {
  fg_ok <- is.data.frame(fgsea_all[[cn]]) && "pathway" %in% names(fgsea_all[[cn]])
  pl_ok <- is.data.frame(path_res[[cn]])  && nrow(path_res[[cn]]) > 0
  cat(sprintf("%-20s fgsea_ok=%s (%d rows) | path_res_ok=%s (%d rows)\n",
              cn, fg_ok, if (is.data.frame(fgsea_all[[cn]])) nrow(fgsea_all[[cn]]) else 0,
              pl_ok, if (is.data.frame(path_res[[cn]])) nrow(path_res[[cn]]) else 0))
}

summary_tabs <- list()
for (cn in contrast_names) {
  
  fg_in <- fgsea_all[[cn]]
  pl_in <- path_res[[cn]]
  
  # skip contrasts whose inputs are empty/malformed (e.g. fgsea returned 0 rows,
  # or pathway-limma has no rows) -- prevents the missing-`pathway`-column error
  if (!is.data.frame(fg_in) || nrow(fg_in) == 0 || !"pathway" %in% names(fg_in) ||
      !is.data.frame(pl_in) || nrow(pl_in) == 0) {
    cat(sprintf("%s: skipped (empty/malformed fgsea or pathway-limma input)\n", cn))
    next
  }
  
  fg <- fg_in %>%
    transmute(pathway,
              fgsea_NES = NES,
              fgsea_padj = padj,
              fgsea_pval = pval,
              set_size = size,
              leadingEdge_n = lengths(leadingEdge),
              leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse = ";")))
  
  pl <- pl_in %>% rownames_to_column("pathway") %>%
    transmute(pathway,
              gsva_logFC = logFC,        # difference in pathway ACTIVITY score
              gsva_padj  = adj.P.Val)
  
  merged <- full_join(fg, pl, by = "pathway") %>%
    mutate(
      fgsea_sig = !is.na(fgsea_padj) & fgsea_padj < fdr,
      fgsea_nominal = !is.na(fgsea_pval) & fgsea_pval < GSA_PARAMS$nominal_p,
      gsva_sig  = !is.na(gsva_padj)  & gsva_padj  < fdr,
      same_dir  = sign(fgsea_NES) == sign(gsva_logFC),
      concordant = fgsea_sig & gsva_sig & same_dir,
      evidence = dplyr::case_when(
        concordant            ~ "BOTH (concordant)",
        fgsea_sig & gsva_sig  ~ "both sig, OPPOSITE dir",
        fgsea_sig             ~ "fgsea only (FDR)",
        gsva_sig              ~ "gsva only",
        fgsea_nominal         ~ "fgsea nominal only",
        TRUE                  ~ "ns"
      ),
      contrast = cn
    ) %>%
    arrange(desc(concordant), pmin(fgsea_padj, gsva_padj, na.rm = TRUE))
  
  summary_tabs[[cn]] <- merged
  write_csv(merged %>% dplyr::select(-leadingEdge),
            file.path(GSA_PARAMS$out_dir, paste0("summary_", cn, ".csv")))
  write_csv(merged %>% filter(concordant),
            file.path(GSA_PARAMS$out_dir, paste0("summary_", cn, "_concordant.csv")))
  
  cat(sprintf("\n%s: concordant=%d | fgsea-only=%d | gsva-only=%d | opposite-dir=%d\n",
              cn,
              sum(merged$evidence == "BOTH (concordant)"),
              sum(merged$evidence == "fgsea only"),
              sum(merged$evidence == "gsva only"),
              sum(merged$evidence == "both sig, OPPOSITE dir")))
}

# ---- 8b. cross-contrast pattern matrix ---------------------------------------
# Use fgsea NES as the cross-contrast signal (defined for all tested sets).
# A pathway's behaviour across the four contrasts implies its category.
all_tab <- bind_rows(summary_tabs)

# wide: NES per contrast, plus a "significant in this contrast" indicator
nes_wide <- all_tab %>%
  dplyr::select(pathway, contrast, fgsea_NES, fgsea_sig) %>%
  pivot_wider(names_from = contrast,
              values_from = c(fgsea_NES, fgsea_sig))

sig_in <- function(df, cn) {
  col <- paste0("fgsea_sig_", cn)
  if (!col %in% names(df)) return(rep(FALSE, nrow(df)))
  replace_na(df[[col]], FALSE)
}

pattern <- nes_wide %>%
  mutate(
    # disease effect = SSc vs non-diseased at matched exposure level
    sig_dis1 = sig_in(., "SSc_unexp_vs_CTRL"),        # disease, unexposed
    sig_dis2 = sig_in(., "SSc_high_vs_WDS_high"),     # disease, high-exposed
    # exposure effect = high vs unexposed within a disease stratum
    sig_exp1 = sig_in(., "WDS_high_vs_CTRL"),         # exposure, non-diseased
    sig_exp2 = sig_in(., "SSc_high_vs_SSc_unexp"),    # exposure, within SSc
    sig_interaction = sig_in(., "disease_x_exposure"),
    pattern = dplyr::case_when(
      sig_interaction                      ~ "exposure x disease INTERACTION (factorial)",
      sig_exp2 & !sig_exp1                 ~ "exposure x disease interaction (implied)",
      sig_dis1 & sig_dis2                  ~ "disease-associated (robust)",
      sig_exp1 & sig_exp2                  ~ "exposure-associated (robust)",
      sig_dis1 | sig_dis2                  ~ "disease-associated (single contrast)",
      sig_exp1 | sig_exp2                  ~ "exposure-associated (single contrast)",
      TRUE                                 ~ "not significant"
    )
  )

pattern_out <- pattern %>%
  dplyr::select(pathway, pattern, starts_with("fgsea_NES_")) %>%
  arrange(pattern, pathway)
write_csv(pattern_out, file.path(GSA_PARAMS$out_dir, "cross_contrast_patterns.csv"))

cat("\n--- CROSS-CONTRAST PATTERN COUNTS ---\n")
print(pattern %>% dplyr::count(pattern, name = "n_pathways") %>% arrange(desc(n_pathways)))

# highlight the interaction sets explicitly -- the headline for the AOP framing
interaction_sets <- pattern %>%
  filter(grepl("INTERACTION|interaction", pattern)) %>% pull(pathway)
if (length(interaction_sets)) {
  cat("\nExposure x disease interaction pathways (formal or implied):\n")
  cat(paste0("  - ", str_remove(interaction_sets, "^HALLMARK_|^REACTOME_|^GOBP_"),
             collapse = "\n"), "\n")
}

saveRDS(list(summary = summary_tabs, pattern = pattern),
        file.path(GSA_PARAMS$out_dir, "geneset_summary_objects.rds"))
cat("\nWrote summary_<contrast>.csv, *_concordant.csv, cross_contrast_patterns.csv\n")
