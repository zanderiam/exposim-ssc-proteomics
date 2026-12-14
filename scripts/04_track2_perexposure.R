# =============================================================================
# 04  STAGE 1 - Track 2: per-exposure (silica / solvents) limma + per-exposure
#     fgsea/ORA, plus Track 2b silica x solvent co-exposure (SSc only)
# -----------------------------------------------------------------------------
# Manuscript: 2.2.2 / 3.2-3.4 (per-agent contrasts; co-exposure).
# Inputs    : in-memory objects from 01-03 (res, m, key, pathways, pg2gene,
#             volcano_plot, pg_to_label).
# Outputs   : results/proteomics/stage2_<agent>/ (limma_*, sig_*, volcano_*,
#             heatmap_*, fgsea_*, ora_*), results/proteomics/coexposure_*/,
#             TRACK2_summary.csv. These per-agent limma tables feed 05/06 and the
#             candidate-set scripts (09+).
# Run       : part of the stage-1 session (after 03).
# =============================================================================

# =============================================================================
# TRACK 2 -- PER-EXPOSURE ANALYSES
#   For each deep-dive exposure, build a six-level group (3 exposure levels x
#   disease): unexposed (<floor) / low ([floor,cut)) / at-risk (>=cut), within
#   SSc and within non-diseased. Then run:
#     - four clean pairwise contrasts (low excluded from these):
#         SSc_atrisk vs SSc_unexp    (exposure effect within disease)
#         nond_atrisk vs nond_unexp  (exposure effect in non-diseased)
#         SSc_atrisk vs nond_atrisk  (disease effect among exposed)
#         SSc_unexp vs nond_unexp    (disease effect among unexposed on this agent)
#     - an ordinal dose-trend (unexp<low<atrisk) within each disease stratum,
#       using the low group as the middle dose point.
#   Covariates: age + sex + smoking + cohort (rank-guarded per exposure).
#   Outputs (limma + volcano + heatmap + fgsea + ORA) go to stage2_<exposure>/.
#   Groups with < t2_min_group_n samples are dropped; contrasts needing them skip.
# =============================================================================
t2_params <- if (exists("PARAMS")) PARAMS else obj$PARAMS   # full-run or standalone
t2_exposures <- intersect(names(t2_params$exposure_contrasts), colnames(key))
if (length(t2_exposures) == 0) {
  cat("\nTRACK 2 skipped: exposure_contrasts is empty (default = none).",
      "\n  Add entries to PARAMS$exposure_contrasts to run per-exposure analyses.\n")
} else {
  cat(sprintf("\n=== TRACK 2: per-exposure analyses (%d exposures) ===\n",
              length(t2_exposures)))
  t2_floor <- GSA_PARAMS$t2_floor; t2_cut <- GSA_PARAMS$t2_atrisk_cut
  t2_ming  <- GSA_PARAMS$t2_min_group_n
  
  # per-sample origin class (aligns to m columns via key)
  is_ssc_col  <- key$cohort_specific == t2_params$val_patient
  is_wrk_col  <- key$cohort_specific == t2_params$val_worker
  is_ctrl_col <- key$cohort_specific == t2_params$val_control
  # GLOBALLY unexposed = below floor on ALL agents (not just this one). Used for
  # the clean unexposed reference groups (SSc_unexp, CTRL).
  glob_unexp  <- !(key$at_risk_any %in% TRUE) & !(key$low_any %in% TRUE)
  
  t2_summary <- list()
  for (exp_col in t2_exposures) {
    v <- parse_decimal_comma_strict(key[[exp_col]]); v[is.na(v)] <- 0
    # exposed bands are AGENT-SPECIFIC (this exposure only); unexposed is GLOBAL.
    # An SSc/worker below floor on THIS agent but exposed to OTHERS is neither a
    # clean unexposed reference nor exposed to this agent -> excluded (NA).
    grp <- factor(dplyr::case_when(
      is_ctrl_col                                  ~ "CTRL",           # true controls
      is_ssc_col  & v >= t2_cut                    ~ "SSc_atrisk",
      is_ssc_col  & v >= t2_floor                  ~ "SSc_low",
      is_ssc_col  & glob_unexp                     ~ "SSc_unexp",      # GLOBAL unexposed SSc
      is_wrk_col  & v >= t2_cut                    ~ "worker_atrisk",
      is_wrk_col  & v >= t2_floor                  ~ "worker_low",
      is_wrk_col  & glob_unexp                     ~ "worker_unexp",   # GLOBAL unexposed worker
      TRUE                                          ~ NA_character_     # exposed to OTHER agents only
    ), levels = c("CTRL",
                  "worker_unexp","worker_low","worker_atrisk",
                  "SSc_unexp","SSc_low","SSc_atrisk"))
    gsz <- table(grp)
    cat(sprintf("\n[%s] group sizes: %s\n", exp_col,
                paste(sprintf("%s=%d", names(gsz), gsz), collapse = "  ")))
    
    keep_grp <- names(gsz)[gsz >= t2_ming]
    usable   <- grp %in% keep_grp & !is.na(grp)
    if (sum(usable) < 2 * t2_ming) {
      cat(sprintf("  skipped: too few usable samples after size gate (>=%d)\n", t2_ming))
      next
    }
    
    outdir <- file.path("results/proteomics", paste0("stage2_", exp_col))
    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
    
    kk <- key[usable, ]; gg <- droplevels(grp[usable]); mm <- m[, usable, drop = FALSE]
    kk$t2grp <- gg
    ggk <- gg; mmk <- mm            # for the annotation heatmap (all usable samples)
    
    # ---- pairwise contrasts, restricted to the per-exposure selection, EACH
    #      fit with its own covariate set (Option B, same as global contrasts).
    want <- t2_params$exposure_contrasts[[exp_col]]   # which contrasts to run
    pair_defs <- list(
      # exposure effect within a disease stratum (high vs unexposed)
      exp_in_SSc          = c("SSc_atrisk",    "SSc_unexp"),
      exp_in_worker       = c("worker_atrisk", "worker_unexp"),
      # disease effect at matched exposure level
      disease_in_exp      = c("SSc_atrisk",    "worker_atrisk"),
      disease_in_unexp    = c("SSc_unexp",     "CTRL"),
      # vs true controls (the clean exposed-vs-control comparisons)
      worker_exp_vs_CTRL  = c("worker_atrisk", "CTRL"),   # exposed workers vs control
      SSc_exp_vs_CTRL     = c("SSc_atrisk",    "CTRL"),   # SSc-exposed vs control
      SSc_unexp_vs_CTRL   = c("SSc_unexp",     "CTRL"),
      # minimally-exposed (low = [floor, cut)) comparisons
      exp_low_in_SSc      = c("SSc_low",       "SSc_unexp"),
      exp_high_vs_low_SSc = c("SSc_atrisk",    "SSc_low"),
      exp_low_in_worker   = c("worker_low",    "worker_unexp"),
      exp_high_vs_low_wrk = c("worker_atrisk", "worker_low"),
      disease_in_low      = c("SSc_low",       "worker_low")
    )
    pair_defs <- pair_defs[intersect(names(pair_defs), want)]   # selection filter
    
    # per-contrast covariates: look up by the Track-2 contrast name, else default
    covars_for_t2 <- function(cn) {
      cv <- t2_params$contrast_covariates[[cn]]
      if (is.null(cv)) cv <- t2_params$default_covariates
      cv
    }
    fit_pair <- function(gA, gB, covs, cname = NULL) {
      sel2 <- gg %in% c(gA, gB)
      # males-only sensitivity: restrict this contrast to males if requested
      if (!is.null(cname) && cname %in% PARAMS$males_only_contrasts &&
          "sex" %in% colnames(kk)) {
        male_sel <- toupper(trimws(as.character(kk$sex))) ==
          toupper(PARAMS$males_only_sex_value)
        sel2 <- sel2 & male_sel
        cat(sprintf("    [%s] males-only: %d samples\n", cname, sum(sel2)))
      }
      if (sum(gg[sel2] == gA) < t2_ming || sum(gg[sel2] == gB) < t2_ming) return(NULL)
      kd <- droplevels(kk[sel2, ]); kd$grp <- factor(kd$t2grp, levels = c(gB, gA))
      covs <- covs[sapply(covs, function(c)
        c %in% colnames(kd) && length(unique(kd[[c]][!is.na(kd[[c]])])) > 1)]
      des <- model.matrix(as.formula(paste("~",
                                           paste(c("0", "grp", covs), collapse = " + "))), data = kd)
      colnames(des) <- make.names(colnames(des))
      cA <- paste0("grp", make.names(gA)); cB <- paste0("grp", make.names(gB))
      des <- drop_aliased(des, paste0("T2[", exp_col, ":", gA, "_vs_", gB, "]"),
                          protect = c(cA, cB))
      keptc <- as.integer(rownames(des))
      md <- mm[, sel2, drop = FALSE][, keptc, drop = FALSE]
      if (!(cA %in% colnames(des) && cB %in% colnames(des)) || ncol(md) != nrow(des))
        return(NULL)
      con <- makeContrasts(contrasts = paste(cA, "-", cB), levels = des)
      topTable(eBayes(contrasts.fit(lmFit(md, des), con)),
               coef = 1, number = Inf, adjust.method = "BH")
    }
    
    res_t2 <- list()
    for (nm in names(pair_defs)) {
      gA <- pair_defs[[nm]][1]; gB <- pair_defs[[nm]][2]
      r <- tryCatch(fit_pair(gA, gB, covars_for_t2(nm), nm),
                    error = function(e) NULL)
      if (!is.null(r)) res_t2[[nm]] <- r
    }
    if (length(res_t2) == 0) cat("  no estimable/selected pairwise contrasts\n")
    
    # ---- ordinal dose-trend within each disease stratum (unexp<low<atrisk) ----
    # numeric level score on the SAME retained samples; separate fit so the
    # linear trend coefficient is clean. CTRL is excluded (it is not part of a
    # dose gradient); trends run within SSc and within workers only.
    dose_score <- dplyr::case_when(v[usable] >= t2_cut ~ 2,
                                   v[usable] >= t2_floor ~ 1, TRUE ~ 0)
    for (strat in c("SSc","worker")) {
      if (!paste0("trend_", strat) %in% want) next   # selection filter
      sel <- startsWith(as.character(gg), paste0(strat, "_"))   # excludes CTRL
      if (sum(sel) < 2 * t2_ming || length(unique(dose_score[sel])) < 2) next
      kd <- kk[sel, ]; kd$dose <- dose_score[sel]
      cvd <- covars_for_t2(paste0("trend_", strat))
      cvd <- cvd[sapply(cvd, function(c)
        c %in% colnames(kd) && length(unique(kd[[c]][!is.na(kd[[c]])]))>1)]
      dd  <- model.matrix(as.formula(paste("~ dose +",
                                           paste(c("1",cvd), collapse=" + "))), data = kd)
      colnames(dd) <- make.names(colnames(dd)); dd <- drop_aliased(dd, "trend")
      keptd <- as.integer(rownames(dd))
      ft <- eBayes(lmFit(mm[, sel, drop=FALSE][, keptd, drop=FALSE], dd))
      if ("dose" %in% colnames(dd))
        res_t2[[paste0("trend_", strat)]] <-
        topTable(ft, coef = "dose", number = Inf, adjust.method = "BH")
    }
    
    # ---- write limma tables + significant lists ----
    for (cn in names(res_t2)) {
      write_csv(rownames_to_column(res_t2[[cn]], "PG.ProteinGroups"),
                file.path(outdir, paste0("limma_", cn, ".csv")))
      sigp <- rownames(res_t2[[cn]])[res_t2[[cn]]$adj.P.Val < GSA_PARAMS$fdr_threshold]
      if (length(sigp) >= 1)
        write_csv(rownames_to_column(res_t2[[cn]][sigp,,drop=FALSE],"PG.ProteinGroups"),
                  file.path(outdir, paste0("sig_", cn, ".csv")))
    }
    nsig <- sapply(res_t2, function(r) sum(r$adj.P.Val < GSA_PARAMS$fdr_threshold, na.rm = TRUE))
    nnom <- sapply(res_t2, function(r) sum(r$P.Value  < GSA_PARAMS$nominal_p,   na.rm = TRUE))
    cat("  proteins per contrast (FDR | nominal):",
        paste(sprintf("%s=%d|%d", names(nsig), nsig, nnom), collapse="  "), "\n")
    t2_summary[[exp_col]] <- tibble(contrast = names(nsig),
                                    n_sig = as.integer(nsig),
                                    n_nominal = as.integer(nnom))
    
    # ---- volcano per contrast (two-tier FDR + nominal) ----
    for (cn in names(res_t2)) {
      p <- volcano_plot(res_t2[[cn]], title = paste(exp_col, cn),
                        fdr_thr = GSA_PARAMS$fdr_threshold, nominal_p = GSA_PARAMS$nominal_p,
                        fc_guide = 0.5, label_top = 20, pg_labeller = pg_to_label)
      ggsave(file.path(outdir, paste0("volcano_", cn, ".pdf")), p, width = 9, height = 7)
    }
    
    # ---- heatmap per contrast (>=2 sig) ----
    ann_t2 <- data.frame(group = ggk, cohort = kk$cohort)
    rownames(ann_t2) <- colnames(mmk)
    for (cn in names(res_t2)) {
      sigp <- rownames(res_t2[[cn]])[res_t2[[cn]]$adj.P.Val < GSA_PARAMS$fdr_threshold]
      if (length(sigp) < 2) next
      show <- sigp[order(res_t2[[cn]][sigp,"adj.P.Val"])][seq_len(min(60,length(sigp)))]
      hm <- zscore_rows(mmk[show,,drop=FALSE]); rownames(hm) <- pg_to_label(show)
      pheatmap(hm, annotation_col = ann_t2, show_colnames = FALSE,
               show_rownames = nrow(hm) <= 60,
               color = colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),
               main = sprintf("%s %s -- %d sig", exp_col, cn, length(sigp)),
               filename = file.path(outdir, paste0("heatmap_", cn, ".pdf")),
               width = 9, height = 10)
    }
    
    # ---- fgsea + ORA per contrast (serial; nominal + FDR) ----
    univ <- unique(pg2gene$gene)
    fg_by_con <- list()   # collect NES/padj per contrast for the pattern classifier
    for (cn in names(res_t2)) {
      tt <- res_t2[[cn]] %>% rownames_to_column("PG.ProteinGroups") %>%
        inner_join(pg2gene, by = "PG.ProteinGroups")
      rk <- tt %>% group_by(gene) %>%
        slice_max(abs(.data[[GSA_PARAMS$rank_metric]]), n=1, with_ties=FALSE) %>%
        ungroup() %>% dplyr::select(gene, stat = all_of(GSA_PARAMS$rank_metric)) %>%
        deframe() %>% sort(decreasing = TRUE)
      if (length(rk) < GSA_PARAMS$fgsea_min_size) next
      fg <- fgsea(pathways, rk, minSize=GSA_PARAMS$fgsea_min_size,
                  maxSize=GSA_PARAMS$fgsea_max_size, eps=GSA_PARAMS$fgsea_eps,
                  BPPARAM=BiocParallel::SerialParam()) %>% as_tibble() %>% arrange(padj)
      fg %>% mutate(leadingEdge=map_chr(leadingEdge,~paste(.x,collapse=";"))) %>%
        write_csv(file.path(outdir, paste0("fgsea_", cn, ".csv")))
      fg_by_con[[cn]] <- fg %>% dplyr::select(pathway, NES, padj, pval, size)
      sg <- tt %>% filter(adj.P.Val < GSA_PARAMS$fdr_threshold) %>% pull(gene) %>% unique()
      if (length(sg) < 3)
        sg <- tt %>% filter(P.Value < GSA_PARAMS$nominal_p) %>% pull(gene) %>% unique()
      if (length(sg) >= 3) {
        fora(pathways, genes = head(sg, GSA_PARAMS$ora_max_input), universe = univ,
             minSize=GSA_PARAMS$fgsea_min_size, maxSize=GSA_PARAMS$fgsea_max_size) %>%
          as_tibble() %>%
          mutate(overlapGenes = map_chr(overlapGenes, ~paste(.x, collapse=";"))) %>%
          write_csv(file.path(outdir, paste0("ora_", cn, ".csv")))
      }
    }
    
    # ---- PATHWAY PATTERN CLASSIFIER --------------------------------------
    # Classify each pathway by its pattern across THREE contrasts (nominal p,
    # exploratory). Workers are not true controls, so the exposure-without-disease
    # arm uses worker_exp_vs_CTRL (exposed workers vs true controls).
    #   exp_in_SSc          = exposed SSc vs unexposed SSc  (exposure | disease)
    #   disease_in_unexp    = unexposed SSc vs CTRL         (disease | no exposure)
    #   worker_exp_vs_CTRL  = exposed workers vs CTRL       (exposure | no disease)
    # Categories:
    #   exposure-specific   = sig in exp_in_SSc AND worker_exp_vs_CTRL, same dir
    #                         (moves with exposure whether or not disease present)
    #   disease-specific    = sig in disease_in_unexp (disease drives it w/o exposure)
    #   combination (interaction) = sig in exp_in_SSc but NOT worker_exp_vs_CTRL
    #                         (exposure effect appears only in the diseased)
    classify_patterns <- function(exp_ssc, dis_unexp, wrk_ctrl, tag) {
      ok <- function(x) is.data.frame(x) && nrow(x) > 0 && all(c("pathway","NES","pval") %in% names(x))
      if (!all(sapply(list(exp_ssc, dis_unexp, wrk_ctrl), ok))) return(NULL)
      thr <- GSA_PARAMS$nominal_p
      exp_ssc  %>% dplyr::select(pathway, NES_expSSc = NES, p_expSSc = pval) %>%
        inner_join(dis_unexp %>% dplyr::select(pathway, NES_dis = NES, p_dis = pval), "pathway") %>%
        inner_join(wrk_ctrl  %>% dplyr::select(pathway, NES_wrk = NES, p_wrk = pval), "pathway") %>%
        mutate(
          sig_expSSc = p_expSSc < thr,
          sig_dis    = p_dis    < thr,
          sig_wrk    = p_wrk    < thr,
          pattern = dplyr::case_when(
            sig_expSSc & !sig_dis & !sig_wrk                       ~ "exposed-SSc specific",
            sig_expSSc & sig_wrk & sign(NES_expSSc)==sign(NES_wrk) ~ "exposure-specific",
            sig_wrk    & !sig_expSSc & !sig_dis                    ~ "exposure-specific",
            sig_dis    & !sig_expSSc                               ~ "disease-specific",
            sig_dis                                               ~ "disease-associated",
            sig_expSSc | sig_wrk                                  ~ "exposure-associated (partial)",
            TRUE                                                  ~ "ns"
          ), band = tag) %>%
        filter(pattern != "ns") %>% arrange(pattern, p_expSSc)
    }
    pat_high <- classify_patterns(fg_by_con[["exp_in_SSc"]],
                                  fg_by_con[["disease_in_unexp"]],
                                  fg_by_con[["worker_exp_vs_CTRL"]], "high")
    pat_low  <- classify_patterns(fg_by_con[["exp_low_in_SSc"]],
                                  fg_by_con[["disease_in_unexp"]],
                                  fg_by_con[["worker_exp_vs_CTRL"]], "low")
    pat_all <- bind_rows(pat_high, pat_low)
    if (nrow(pat_all)) {
      write_csv(pat_all, file.path(outdir, "pathway_pattern_classification.csv"))
      cat(sprintf("  pathway patterns (high): %s\n",
                  if (!is.null(pat_high)) paste(names(table(pat_high$pattern)),
                                                table(pat_high$pattern), sep="=", collapse="  ") else "n/a"))
      cat(sprintf("  pathway patterns (low):  %s\n",
                  if (!is.null(pat_low)) paste(names(table(pat_low$pattern)),
                                               table(pat_low$pattern), sep="=", collapse="  ") else "n/a"))
    }
    
    # ---- BUBBLE PLOT: 4 contrasts per page, dynamically sized ----
    if (length(fg_by_con)) {
      bub <- bind_rows(lapply(names(fg_by_con), function(cn)
        fg_by_con[[cn]] %>% filter(pval < GSA_PARAMS$nominal_p) %>%
          slice_min(pval, n = 12) %>% mutate(contrast = cn)))
      if (nrow(bub)) {
        bub <- bub %>% mutate(
          pathway_short = str_trunc(str_remove(pathway, "^HALLMARK_|^REACTOME_|^GOBP_"), 42),
          neglog10padj = -log10(padj))
        cons <- unique(bub$contrast)
        pages <- split(cons, ceiling(seq_along(cons) / 4))   # 4 contrasts per page
        pdf(file.path(outdir, "bubble_pathways.pdf"), width = 12, height = 9)
        for (pg in pages) {
          d <- bub %>% filter(contrast %in% pg)
          p <- ggplot(d, aes(NES, reorder(pathway_short, NES),
                             size = size, color = neglog10padj)) +
            geom_point(alpha = 0.85) +
            facet_wrap(~ contrast, ncol = 2, scales = "free_y") +
            scale_color_viridis_c(name = "-log10(padj)") +
            geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
            labs(title = sprintf("%s: enriched pathways (nominal p<%.2f)", exp_col, GSA_PARAMS$nominal_p),
                 x = "NES", y = NULL, size = "set size") +
            theme_bw() + theme(axis.text.y = element_text(size = 7),
                               strip.text = element_text(size = 9))
          print(p)
        }
        dev.off()
        cat("  wrote bubble_pathways.pdf (4 contrasts/page)\n")
      }
    }
    
    # ---- FOCUSED fgsea NES heatmap: only the THREE classification contrasts,
    # rows grouped by pattern (exposure/disease/combination). Other contrasts
    # remain in the per-contrast CSVs and bubble plots.
    t2_cls_contrasts <- c("exp_in_SSc", "disease_in_unexp", "worker_exp_vs_CTRL")
    have_cls <- intersect(t2_cls_contrasts, names(fg_by_con))
    if (length(have_cls) == 3 && !is.null(pat_high) && nrow(pat_high) >= 2) {
      pm <- pat_high %>% dplyr::select(pathway, pattern, p_expSSc) %>% distinct()
      ord <- c("exposure-specific","exposed-SSc specific","disease-specific",
               "disease-associated","exposure-associated (partial)")
      pm <- pm %>% mutate(pattern = factor(pattern, levels = ord)) %>%
        arrange(pattern, p_expSSc) %>% head(40)   # display cap (full set in CSV)
      nes_cols <- lapply(t2_cls_contrasts, function(cn)
        fg_by_con[[cn]] %>% dplyr::select(pathway, !!cn := NES))
      nes_wide <- Reduce(function(a,b) full_join(a,b,by="pathway"), nes_cols) %>%
        filter(pathway %in% pm$pathway)
      nes_wide <- nes_wide[match(pm$pathway, nes_wide$pathway), ]
      nes_mat <- as.matrix(nes_wide[, t2_cls_contrasts]); nes_mat[is.na(nes_mat)] <- 0
      rn <- str_trunc(str_remove(nes_wide$pathway, "^HALLMARK_|^REACTOME_|^GOBP_"), 50)
      rownames(nes_mat) <- make.unique(rn)
      # FDR star per cell from each contrast's padj
      fdr <- GSA_PARAMS$fdr_threshold
      star <- sapply(t2_cls_contrasts, function(cn) {
        q <- fg_by_con[[cn]]$padj[match(nes_wide$pathway, fg_by_con[[cn]]$pathway)]
        ifelse(!is.na(q) & q < fdr, "*", "")
      })
      dimnames(star) <- dimnames(nes_mat)
      row_ann <- data.frame(pattern = pm$pattern, row.names = rownames(nes_mat))
      ann_colors <- list(pattern = c(
        "exposure-specific"="#27ae60", "exposed-SSc specific"="#e67e22",
        "disease-specific"="#8e44ad", "disease-associated"="#c39bd3",
        "exposure-associated (partial)"="#a9dfbf"))
      rng <- max(abs(nes_mat), na.rm = TRUE)
      ph <- max(4, 0.26 * nrow(nes_mat) + 1.5)
      pheatmap(nes_mat, cluster_rows = FALSE, cluster_cols = FALSE,
               display_numbers = star, number_color = "black", fontsize_number = 11,
               annotation_row = row_ann, annotation_colors = ann_colors, gaps_col = c(1,2),
               color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
               breaks = seq(-rng, rng, length.out = 101),
               show_rownames = TRUE, fontsize_row = 7,
               main = sprintf("%s: pathway pattern (top %d; * FDR<%.2f)", exp_col, nrow(nes_mat), fdr),
               filename = file.path(outdir, "fgsea_NES_heatmap.pdf"),
               width = 10, height = ph)
      cat(sprintf("  wrote fgsea_NES_heatmap.pdf (%d classified pathways x 3 contrasts)\n",
                  nrow(nes_mat)))
    } else {
      cat("  fgsea pattern heatmap skipped (need 3 classification contrasts + >=2 classified pathways)\n")
    }
    # ---- MAGNITUDE COMPARISON (effect size, not hit count), per set ----
    # gg holds this exposure's group factor on the usable samples.
    t2_gsz <- table(gg)
    t2_grp_n <- function(cn) {
      parts <- strsplit(cn, "_vs_")[[1]]   # not all t2 names are A_vs_B; guard
      # map contrast -> its two groups via pair_defs if available
      gp <- pair_defs[[cn]]
      if (is.null(gp)) return(NA_character_)
      paste(sapply(gp, function(g) if (g %in% names(t2_gsz)) as.character(t2_gsz[[g]]) else "?"),
            collapse = "/")
    }
    mag_all <- list()
    for (set_nm in names(GSA_PARAMS$t2_magnitude_sets)) {
      cs <- intersect(GSA_PARAMS$t2_magnitude_sets[[set_nm]], names(res_t2))
      if (length(cs) < 2) next
      cat(sprintf("\n  [%s] magnitude comparison: %s\n", exp_col, set_nm))
      mag <- bind_rows(lapply(cs, function(cn) {
        r <- res_t2[[cn]]
        tibble(set = set_nm, contrast = cn, groups_n = t2_grp_n(cn),
               n_fdr = sum(r$adj.P.Val < GSA_PARAMS$fdr_threshold, na.rm = TRUE),
               rms_logFC = sqrt(mean(r$logFC^2, na.rm = TRUE)),
               med_abs_logFC = median(abs(r$logFC), na.rm = TRUE),
               rms_t = sqrt(mean(r$t^2, na.rm = TRUE)))
      }))
      print(as.data.frame(mag %>% mutate(across(where(is.numeric), ~round(.x,3)))),
            row.names = FALSE)
      mag_all[[set_nm]] <- mag
      common <- Reduce(intersect, lapply(cs, function(cn) rownames(res_t2[[cn]])))
      if (length(common) > 10) {
        lfc <- sapply(cs, function(cn) res_t2[[cn]][common, "logFC"])
        cat("  logFC correlation:\n"); print(round(cor(lfc, use="complete.obs"), 3))
      }
    }
    if (length(mag_all))
      write_csv(bind_rows(mag_all), file.path(outdir, "magnitude_comparison.csv"))
    
    cat(sprintf("  wrote outputs to %s\n", outdir))
  }
  
  # ---- Track 2 master summary: FDR + nominal counts per exposure x contrast ----
  if (length(t2_summary)) {
    t2_tab <- bind_rows(lapply(names(t2_summary), function(e)
      t2_summary[[e]] %>% mutate(exposure = e) %>%
        dplyr::select(exposure, contrast, n_sig, n_nominal)))
    write_csv(t2_tab, file.path("results/proteomics", "TRACK2_summary.csv"))
    cat("\n=== TRACK 2 summary (FDR-sig | nominal proteins per exposure x contrast) ===\n")
    print(as.data.frame(t2_tab), row.names = FALSE)
  }
  cat("\nTRACK 2 complete.\n")
}

# =============================================================================
# TRACK 2b: SILICA x SOLVENT CO-EXPOSURE (SSc patients only)
# Dual-exposure group is 8 patients (all SSc); workers/controls have ~none, so
# this is a WITHIN-SSc, EXPLORATORY analysis only (n per arm ~8-9 -> negligible
# power). Groups: both (silica>=0.5 & solvent>=0.5), silica_only, solvent_only,
# neither (both <0.1). Adjusted for age+sex+smoking.
# =============================================================================
{
  cut <- GSA_PARAMS$t2_atrisk_cut; flo <- GSA_PARAMS$t2_floor
  is_ssc <- key$cohort_specific == PARAMS$val_patient
  vsi <- parse_decimal_comma_strict(key[["crystalline_silica"]]); vsi[is.na(vsi)] <- 0
  vso <- parse_decimal_comma_strict(key[["solvents"]]);           vso[is.na(vso)] <- 0
  cog <- dplyr::case_when(
    !is_ssc                  ~ NA_character_,
    vsi >= cut & vso >= cut  ~ "both",
    vsi >= cut & vso <  flo  ~ "silica_only",
    vso >= cut & vsi <  flo  ~ "solvent_only",
    vsi <  flo & vso <  flo  ~ "neither",
    TRUE                     ~ NA_character_)   # mixed-low excluded
  cog <- factor(cog, levels = c("neither","silica_only","solvent_only","both"))
  cat("\n=== TRACK 2b: silica x solvent co-exposure (SSc only) ===\n")
  print(table(cog, useNA = "no"))
  
  coex_pairs <- list(both_vs_neither      = c("both","neither"),
                     both_vs_silica_only  = c("both","silica_only"),
                     both_vs_solvent_only = c("both","solvent_only"))
  outdir_ce <- file.path("results/proteomics", "coexposure_silica_solvent")
  dir.create(outdir_ce, showWarnings = FALSE, recursive = TRUE)
  covs_ce <- c("age","sex","current_smoker")
  res_ce <- list()
  for (nm in names(coex_pairs)) {
    gA <- coex_pairs[[nm]][1]; gB <- coex_pairs[[nm]][2]
    sel <- which(cog %in% c(gA, gB))
    if (sum(cog[sel] == gA) < 3 || sum(cog[sel] == gB) < 3) {
      cat(sprintf("  %s: too few (%d vs %d) -- skipped\n", nm,
                  sum(cog[sel]==gA), sum(cog[sel]==gB))); next }
    kd <- key[sel, ]; kd$grp <- factor(as.character(cog[sel]), levels = c(gB, gA))
    cvv <- covs_ce[sapply(covs_ce, function(c)
      c %in% colnames(kd) && length(unique(kd[[c]][!is.na(kd[[c]])])) > 1)]
    des <- model.matrix(as.formula(paste("~", paste(c("0","grp",cvv), collapse=" + "))), data = kd)
    colnames(des) <- make.names(colnames(des))
    cA <- paste0("grp", make.names(gA)); cB <- paste0("grp", make.names(gB))
    des <- drop_aliased(des, paste0("[coex:", nm, "]"), protect = c(cA, cB))
    keptc <- as.integer(rownames(des)); md <- m[, sel, drop=FALSE][, keptc, drop=FALSE]
    if (!(cA %in% colnames(des) && cB %in% colnames(des)) || ncol(md) != nrow(des)) {
      cat(sprintf("  %s: not estimable -- skipped\n", nm)); next }
    con <- makeContrasts(contrasts = paste(cA,"-",cB), levels = des)
    f2 <- eBayes(contrasts.fit(lmFit(md, des), con))
    tt <- topTable(f2, coef = 1, number = Inf, adjust.method = "BH")
    res_ce[[nm]] <- tt
    write_csv(rownames_to_column(tt, "PG.ProteinGroups"),
              file.path(outdir_ce, paste0("limma_", nm, ".csv")))
    cat(sprintf("  %s (%d vs %d): %d FDR, %d nominal\n", nm,
                sum(cog[sel]==gA), sum(cog[sel]==gB),
                sum(tt$adj.P.Val < GSA_PARAMS$fdr_threshold, na.rm=TRUE),
                sum(tt$P.Value  < GSA_PARAMS$nominal_p,   na.rm=TRUE)))
    p <- volcano_plot(tt, title = paste("co-exposure:", nm),
                      fdr_thr = GSA_PARAMS$fdr_threshold, nominal_p = GSA_PARAMS$nominal_p,
                      fc_guide = 0.5, label_top = 20, pg_labeller = pg_to_label)
    ggsave(file.path(outdir_ce, paste0("volcano_", nm, ".pdf")), p, width = 9, height = 7)
  }
  cat("  NOTE: n~8 per dual arm -> exploratory only; hypothesis-generating.\n")
}
