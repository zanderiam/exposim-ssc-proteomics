# =============================================================================
# SENSITIVITY (side output): MALES-ONLY re-run of the key contrasts + biplot.
# Runs AFTER the normal analysis, reuses objects already in memory, and writes
# ONLY limma CSVs + biplots to results/proteomics_males_only/. Does NOT touch the
# primary outputs and does NOT run mediator/pathway/enrichment steps.
# Exposed groups are 100% male, so these males-only fits hold sex constant by
# design, separating exposure signal from sex confounding. All controls kept.
# =============================================================================
{
  mo_dir <- "results/proteomics_males_only"
  dir.create(mo_dir, showWarnings = FALSE, recursive = TRUE)
  cat("\n=== SENSITIVITY: males-only key contrasts -> ", mo_dir, " ===\n", sep = "")
  
  # restrict to males; sex becomes constant and is dropped from the model
  male_val  <- toupper(PARAMS$males_only_sex_value)
  is_male   <- toupper(trimws(as.character(key$sex))) == male_val
  mo_covs   <- c("age", "current_smoker")   # sex dropped (constant), cohort dropped (aliases grp)
  
  # males-only single-contrast fit (independent of the global fit_one_contrast
  # toggle state, so it always restricts regardless of PARAMS settings)
  fit_mo <- function(gA, gB) {
    sel <- (key$group %in% c(gA, gB)) & is_male
    if (sum(key$group[sel] == gA) < 2 || sum(key$group[sel] == gB) < 2) {
      cat(sprintf("  [%s vs %s] too few males, skipped\n", gA, gB)); return(NULL) }
    kk <- droplevels(key[sel, ]); kk$grp <- factor(kk$group, levels = c(gB, gA))
    covs <- mo_covs[sapply(mo_covs, function(c)
      c %in% colnames(kk) && length(unique(kk[[c]][!is.na(kk[[c]])])) > 1)]
    des <- model.matrix(as.formula(paste("~", paste(c("0","grp",covs), collapse=" + "))), data = kk)
    colnames(des) <- make.names(colnames(des))
    cA <- paste0("grp", make.names(gA)); cB <- paste0("grp", make.names(gB))
    if (exists("drop_aliased"))
      des <- drop_aliased(des, paste0("[", gA, "_vs_", gB, "]"), protect = c(cA, cB))
    keptc <- as.integer(rownames(des))
    mm <- m_imp[, sel, drop = FALSE][, keptc, drop = FALSE]
    if (!(cA %in% colnames(des) && cB %in% colnames(des)) || ncol(mm) != nrow(des)) {
      cat(sprintf("  [%s vs %s] design not estimable, skipped\n", gA, gB)); return(NULL) }
    con <- makeContrasts(contrasts = paste(cA, "-", cB), levels = des)
    tt <- topTable(eBayes(contrasts.fit(lmFit(mm, des), con)), coef = 1,
                   number = Inf, adjust.method = "BH")
    cat(sprintf("  [%s vs %s] males-only: %d samples (%d %s / %d %s)\n",
                gA, gB, sum(sel), sum(kk$grp==gA), gA, sum(kk$grp==gB), gB))
    tt
  }
  
  # the three key contrast families (global-tag axes)
  D_mo <- fit_mo("SSc_unexp", "CTRL")      # disease vs control
  W_mo <- fit_mo("WDS_high",  "CTRL")      # exposed worker vs control
  A_mo <- fit_mo("SSc_high",  "SSc_unexp") # exposed SSc vs unexposed SSc
  
  # write limma CSVs (with gene symbols) for each
  write_mo <- function(tt, nm) {
    if (is.null(tt)) return(invisible())
    d <- as.data.frame(tt); d$PG.ProteinGroups <- rownames(d)
    d$gene <- if (exists("pg_to_label")) pg_to_label(rownames(d)) else rownames(d)
    readr::write_csv(d, file.path(mo_dir, paste0("limma_", nm, ".csv")))
  }
  write_mo(D_mo, "disease_in_unexp")
  write_mo(W_mo, "worker_exp_vs_CTRL")
  write_mo(A_mo, "exp_in_SSc")
  
  # biplot (mirrors the global biplot: x=exposure, y=disease, category by nominal p)
  if (!is.null(A_mo) && !is.null(D_mo) && !is.null(W_mo)) {
    np <- GSA_PARAMS$nominal_p
    k3 <- Reduce(intersect, list(rownames(A_mo), rownames(D_mo), rownames(W_mo)))
    gl <- if (exists("pg_to_label")) pg_to_label(k3) else k3
    df <- tibble::tibble(pg = k3, gene = gl,
                         lf_exp = A_mo[k3,"logFC"], p_exp = A_mo[k3,"P.Value"],
                         lf_dis = D_mo[k3,"logFC"], p_dis = D_mo[k3,"P.Value"],
                         lf_wrk = W_mo[k3,"logFC"], p_wrk = W_mo[k3,"P.Value"]) %>%
      dplyr::mutate(category = dplyr::case_when(
        p_exp < np & p_dis < np & p_wrk < np   ~ "disease+worker+exposure",
        p_exp < np & p_dis >= np & p_wrk >= np ~ "exposure-only (SSc)",
        p_exp < np & p_dis < np                ~ "disease+exposure",
        p_dis < np & p_wrk < np & p_exp >= np  ~ "disease+worker",
        p_dis < np & p_exp >= np & p_wrk >= np ~ "disease-only",
        p_wrk < np & p_exp >= np & p_dis >= np ~ "worker-exposure-only",
        TRUE                                   ~ "ns"))
    readr::write_csv(df, file.path(mo_dir, "biplot_males_only.csv"))
    pal <- c("disease+worker+exposure"="#000000","exposure-only (SSc)"="#e67e22",
             "disease-only"="#8e44ad","disease+exposure"="#c0392b",
             "worker-exposure-only"="#27ae60","disease+worker"="#d4a017","ns"="grey85")
    lab_d <- df %>% dplyr::filter(category != "ns") %>% dplyr::slice_min(pmin(p_exp, p_dis), n = 25)
    p2d <- ggplot(df, aes(lf_exp, lf_dis, color = category)) +
      geom_hline(yintercept = 0, color = "grey70") + geom_vline(xintercept = 0, color = "grey70") +
      geom_abline(slope = 1, intercept = 0, linetype = 3, color = "grey60") +
      geom_point(alpha = 0.7, size = 1.6) +
      ggrepel::geom_text_repel(data = lab_d, aes(label = gene), size = 2.6,
                               max.overlaps = 18, show.legend = FALSE, color = "black") +
      scale_color_manual(values = pal, name = NULL) +
      labs(title = "Males-only sensitivity biplot",
           subtitle = "nominal p; exposed groups 100% male so sex held constant",
           x = "log2FC exposure (SSc_exp vs SSc_unexp)",
           y = "log2FC disease (SSc_unexp vs CTRL)") + theme_bw()
    ggsave(file.path(mo_dir, "biplot_males_only.pdf"), p2d, width = 9, height = 7)
    cat(sprintf("  males-only biplot: %d shared proteins written\n", nrow(df)))
  } else cat("  males-only biplot skipped (a contrast was missing)\n")
  
  cat("=== SENSITIVITY males-only complete ===\n")
}
