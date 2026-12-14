# =============================================================================
# 07  STAGE 1 - export the ML input bundle for the separability analysis (14)
# -----------------------------------------------------------------------------
# Manuscript: 2.3 (exploratory multivariate analysis) - builds its input.
# Inputs    : in-memory fit_fac, marg_coefs, res, key, m_imp, gene_map, pg2gene
#             (produced across 01-06 in the shared session).
# Outputs   : results/proteomics/ml_stage2_input.rds
#             (expr [gene-symbol], meta+disease, raw exposure scores, factorial,
#              per-grouping fdr tables).
# Run       : part of the stage-1 session (after 06). Two blocks: the first writes
#             the PG-level bundle, the second rewrites it at gene-symbol level and
#             adds exposure/meta - both are required (the second reads the first).
# =============================================================================

# =============================================================================
# STAGE 2 ML EXPORT: single RDS with expr / meta / groupings / fdr / factorial
# Self-contained. Runs after all fits exist. m_imp is proteins x samples with
# columns = key$run_id (post-QC: 7 manual outliers + Solvent cohort already
# removed upstream). expr is transposed to samples x proteins.
# =============================================================================
{
  sid <- key$run_id
  expr <- t(m_imp[, sid, drop = FALSE])          # samples x proteins
  rownames(expr) <- sid
  stopifnot(identical(rownames(expr), sid))
  
  meta <- as.data.frame(key[, c("age", "sex", "current_smoker")])
  rownames(meta) <- sid
  meta <- meta[rownames(expr), , drop = FALSE]   # explicit align
  stopifnot(identical(rownames(meta), rownames(expr)))
  
  cut_ml <- PARAMS$at_risk_cutoff; flo_ml <- PARAMS$exposure_floor
  is_ssc_ml <- key$cohort_specific == PARAMS$val_patient
  
  # ---- groupings ----
  g_disease <- factor(ifelse(key$group %in% c("SSc_unexp","SSc_low","SSc_high"),
                             "SSc", "nonSSc"), levels = c("nonSSc","SSc"))
  # Track 1 any-exposure 4-group collapse of the six-group factor
  g_track1 <- factor(dplyr::case_when(
    key$group == "CTRL"                       ~ "CTRL",
    key$group %in% c("WDS_low","WDS_high")    ~ "WDS",
    key$group == "SSc_unexp"                  ~ "SSc_unexp",
    key$group %in% c("SSc_low","SSc_high")    ~ "SSc_exp",
    TRUE                                      ~ NA_character_),
    levels = c("CTRL","WDS","SSc_unexp","SSc_exp"))
  
  # per-agent SSc-arm ordered factor (unexp<low<atrisk). Subjects below floor on
  # THIS agent but exposed to ANOTHER agent -> NA (mirrors Track 2 DE exclusion).
  ml_agents <- names(PARAMS$exposure_contrasts)        # crystalline_silica, solvents
  all_expo <- sapply(PARAMS$exposure_cols, function(cc) {
    if (!cc %in% colnames(key)) return(rep(0, nrow(key)))
    v <- parse_decimal_comma_strict(key[[cc]]); v[is.na(v)] <- 0; v
  })
  glob_unexp_ml <- rowSums(all_expo >= flo_ml) == 0    # below floor on all agents
  make_agent_factor <- function(agent) {
    v <- parse_decimal_comma_strict(key[[agent]]); v[is.na(v)] <- 0
    lv <- dplyr::case_when(
      !is_ssc_ml                    ~ NA_character_,
      v >= cut_ml                   ~ "atrisk",
      v >= flo_ml                   ~ "low",
      glob_unexp_ml                 ~ "unexp",   # globally unexposed only
      TRUE                          ~ NA_character_)  # below floor here, exposed elsewhere
    factor(lv, levels = c("unexp","low","atrisk"), ordered = TRUE)
  }
  groupings <- list(disease_binary = setNames(g_disease, sid),
                    track1_anyexp  = setNames(g_track1,  sid))
  for (ag in ml_agents)
    groupings[[ag]] <- setNames(make_agent_factor(ag), sid)
  
  # ---- fdr tables (rownames = protein IDs, adj.P.Val present) ----
  fdr <- list()
  fdr$disease_binary <- res[["diseased_vs_healthy"]]
  
  # Track 1 omnibus F over the 4 groups (age+sex+current_smoker adjusted)
  sel1 <- which(!is.na(g_track1))
  k1 <- droplevels(g_track1[sel1])
  d1 <- model.matrix(~ 0 + k1 + age + sex + current_smoker, data = key[sel1, ])
  colnames(d1) <- make.names(colnames(d1))
  qr1 <- qr(d1); if (qr1$rank < ncol(d1)) d1 <- d1[, sort(qr1$pivot[seq_len(qr1$rank)]), drop = FALSE]
  gcols <- grep("^k1", colnames(d1), value = TRUE)
  f1 <- eBayes(lmFit(m_imp[, sid[sel1], drop = FALSE], d1))
  # F across the group-level contrasts (differences among the 4 groups)
  L <- makeContrasts(contrasts = paste(gcols[-1], "-", gcols[1]), levels = d1)
  fdr$track1_anyexp <- topTableF(eBayes(contrasts.fit(f1, L)), number = Inf, adjust.method = "BH")
  
  # per-agent atrisk-vs-unexp limma (SSc arm), coef = atrisk - unexp
  for (ag in ml_agents) {
    gf <- groupings[[ag]]; selA <- which(!is.na(gf) & names(gf) %in% sid)
    ga <- droplevels(factor(as.character(gf[selA]), levels = c("unexp","low","atrisk")))
    if (!all(c("unexp","atrisk") %in% levels(ga))) { fdr[[ag]] <- NULL; next }
    kd <- key[match(names(gf)[selA], sid), ]
    kd$grp <- factor(as.character(ga), levels = c("unexp","low","atrisk"))
    dA <- model.matrix(~ 0 + grp + age + sex + current_smoker, data = kd)
    colnames(dA) <- make.names(colnames(dA))
    qrA <- qr(dA); if (qrA$rank < ncol(dA)) dA <- dA[, sort(qrA$pivot[seq_len(qrA$rank)]), drop = FALSE]
    if (!all(c("grpunexp","grpatrisk") %in% colnames(dA))) { fdr[[ag]] <- NULL; next }
    fA <- eBayes(lmFit(m_imp[, names(gf)[selA], drop = FALSE], dA))
    con <- makeContrasts(grpatrisk - grpunexp, levels = dA)
    fdr[[ag]] <- topTable(eBayes(contrasts.fit(fA, con)), coef = 1, number = Inf, adjust.method = "BH")
  }
  
  # ---- factorial data.frame (disease main, dose-trend interaction, exposure main) ----
  ct_dis <- marg_coefs[["diseased_vs_healthy"]]
  ct_int <- marg_coefs[["disease_x_exposure"]]     # disease:dose = DOSE-TREND interaction
  ct_exp <- marg_coefs[["exposure_dose_trend"]]
  td_dis <- topTable(fit_fac, coef = ct_dis, number = Inf, sort.by = "none")
  td_int <- topTable(fit_fac, coef = ct_int, number = Inf, sort.by = "none")
  td_exp <- topTable(fit_fac, coef = ct_exp, number = Inf, sort.by = "none")
  pid <- rownames(td_dis)
  factorial <- data.frame(
    disease_logFC = td_dis[pid, "logFC"],  disease_FDR  = td_dis[pid, "adj.P.Val"],
    inter_logFC   = td_int[pid, "logFC"],  inter_FDR    = td_int[pid, "adj.P.Val"],
    exposure_FDR  = td_exp[pid, "adj.P.Val"],
    row.names = pid)
  
  # ---- align all protein-indexed tables to expr's proteins where possible ----
  prot <- colnames(expr)
  align_prot <- function(tb) { i <- intersect(prot, rownames(tb)); tb[i, , drop = FALSE] }
  fdr <- lapply(fdr, align_prot)
  factorial <- align_prot(factorial)
  
  saveRDS(list(expr = expr, meta = meta, groupings = groupings,
               fdr = fdr, factorial = factorial),
          file.path(PARAMS$out_dir, "ml_stage2_input.rds"))
  cat(sprintf("\nWrote ml_stage2_input.rds: expr %d x %d, %d groupings, %d fdr tables\n",
              nrow(expr), ncol(expr), length(groupings), length(fdr)))
}

# =============================================================================
# STAGE 2 CONTRACT UPDATE: add expr(gene-symbol) / meta+disease / exposure(raw) /
# factorial(gene-symbol) to the existing ml_stage2_input.rds, preserving the rest.
# =============================================================================
{
  rds_path <- file.path(PARAMS$out_dir, "ml_stage2_input.rds")
  obj_ml <- if (file.exists(rds_path)) readRDS(rds_path) else list()
  sid <- key$run_id
  
  # ---- PG -> gene symbol map (pg_to_label, matching limma) ----
  # Drop proteins with no real gene symbol (pg_to_label falls back to the PG
  # accession when the symbol is blank -> detected by comparing to gene_map).
  # Collapse duplicate symbols by keeping the PG with the highest MEAN ABUNDANCE
  # (outcome-agnostic, best for exploratory diffuse-signal analysis).
  pg_all <- rownames(m_imp)
  sym <- pg_to_label(pg_all)                                   # same map as limma
  raw_sym <- gene_map$PG.Genes[match(pg_all, gene_map$PG.ProteinGroups)]
  has_symbol <- !is.na(raw_sym) & raw_sym != ""               # real symbol present
  n_drop_nosym <- sum(!has_symbol)
  pg_all <- pg_all[has_symbol]; sym <- sym[has_symbol]        # drop symbol-less
  mean_ab <- rowMeans(m_imp[pg_all, sid, drop = FALSE], na.rm = TRUE)
  keep_pg <- tapply(seq_along(pg_all), sym, function(ix)
    ix[which.max(mean_ab[ix])])                                # highest mean abundance
  keep_pg <- unlist(keep_pg, use.names = FALSE)
  n_collapsed <- length(pg_all) - length(keep_pg)
  pg_keep <- pg_all[keep_pg]; sym_keep <- sym[keep_pg]
  cat(sprintf("\nPG->symbol: dropped %d with no symbol, collapsed %d duplicate-symbol PGs\n",
              n_drop_nosym, n_collapsed))
  
  # ---- expr: samples x proteins, colnames = gene symbols ----
  expr <- t(m_imp[pg_keep, sid, drop = FALSE])
  rownames(expr) <- sid; colnames(expr) <- sym_keep
  stopifnot(!any(is.na(colnames(expr))), !any(colnames(expr) == ""),
            !any(duplicated(colnames(expr))))
  
  # ---- meta: covariates + disease + cohort columns, aligned ----
  # cohort / cohort_specific are REQUIRED downstream: CONTROL and WORKER are both
  # non-SSc and cannot be separated from exposure values, because an NA in this
  # JEM means "not exposed to that agent", not missing data.
  stopifnot(all(c("cohort","cohort_specific") %in% colnames(key)))
  meta <- as.data.frame(key[, c("age", "sex", "current_smoker", "occupationally_exposed_or_not", "immunosuppressant_use", "corticosteroid_use",
                                "cohort", "cohort_specific")])
  meta$disease <- ifelse(key$cohort_specific == PARAMS$val_patient, "SSc", "nonSSc")
  meta$cohort          <- droplevels(factor(meta$cohort))
  meta$cohort_specific <- factor(meta$cohort_specific,
                                 levels = c(PARAMS$val_patient, PARAMS$val_worker,
                                            PARAMS$val_control))
  rownames(meta) <- sid
  meta <- meta[rownames(expr), , drop = FALSE]
  stopifnot(identical(rownames(meta), rownames(expr)))
  cs_tab <- table(meta$cohort_specific, useNA = "ifany")
  cat("\ncohort_specific in exported meta:\n"); print(cs_tab)
  if (any(cs_tab[c(PARAMS$val_patient, PARAMS$val_worker, PARAMS$val_control)] == 0))
    warning("A cohort_specific level is EMPTY after Solvent exclusion: ",
            paste(names(cs_tab)[cs_tab == 0], collapse = ", "))
  
  # ---- exposure: RAW continuous scores, NA preserved (no zero-fill) ----
  exposure <- as.data.frame(lapply(PARAMS$exposure_cols, function(cc) {
    if (!cc %in% colnames(key)) return(rep(NA_real_, nrow(key)))
    parse_decimal_comma_strict(key[[cc]])       # NA stays NA
  }))
  colnames(exposure) <- PARAMS$exposure_cols
  rownames(exposure) <- sid
  exposure <- exposure[rownames(expr), , drop = FALSE]
  stopifnot(identical(rownames(exposure), rownames(expr)))
  
  # ---- factorial: gene-symbol rownames, aligned to expr columns ----
  ct_dis <- marg_coefs[["diseased_vs_healthy"]]
  ct_int <- marg_coefs[["disease_x_exposure"]]      # disease:dose = dose-trend interaction
  ct_exp <- marg_coefs[["exposure_dose_trend"]]
  td_dis <- topTable(fit_fac, coef = ct_dis, number = Inf, sort.by = "none")
  td_int <- topTable(fit_fac, coef = ct_int, number = Inf, sort.by = "none")
  td_exp <- topTable(fit_fac, coef = ct_exp, number = Inf, sort.by = "none")
  factorial <- data.frame(
    disease_logFC = td_dis[pg_keep, "logFC"], disease_FDR = td_dis[pg_keep, "adj.P.Val"],
    inter_logFC   = td_int[pg_keep, "logFC"], inter_FDR   = td_int[pg_keep, "adj.P.Val"],
    exposure_FDR  = td_exp[pg_keep, "adj.P.Val"],
    row.names = sym_keep)
  factorial <- factorial[colnames(expr), , drop = FALSE]
  
  # ---- hard alignment checks (fail loudly, do not silently drop) ----
  stopifnot(identical(rownames(meta), rownames(expr)),
            identical(rownames(exposure), rownames(expr)),
            identical(rownames(factorial), colnames(expr)))
  
  # ---- fdr list: convert each table's rownames PG -> gene symbol, matching
  # expr/factorial. Drop symbol-less rows; collapse duplicate symbols by HIGHEST
  # MEAN ABUNDANCE (same rule as expr, so every RDS element references the same
  # protein group per gene). ----
  if (!is.null(obj_ml$fdr) && length(obj_ml$fdr)) {
    conv_fdr <- function(tb, nm) {
      pg <- rownames(tb)
      sy <- pg_to_label(pg)
      rs <- gene_map$PG.Genes[match(pg, gene_map$PG.ProteinGroups)]
      keep_sym <- !is.na(rs) & rs != ""            # real symbol present
      n_drop <- sum(!keep_sym)
      tb <- tb[keep_sym, , drop = FALSE]; pg <- pg[keep_sym]; sy <- sy[keep_sym]
      ab <- rowMeans(m_imp[pg, sid, drop = FALSE], na.rm = TRUE)   # mean abundance
      keep_idx <- tapply(seq_along(pg), sy, function(ix) ix[which.max(ab[ix])])
      keep_idx <- unlist(keep_idx, use.names = FALSE)
      n_coll <- length(pg) - length(keep_idx)
      out <- tb[keep_idx, , drop = FALSE]; rownames(out) <- sy[keep_idx]
      stopifnot(!any(is.na(rownames(out))), !any(rownames(out) == ""),
                !any(duplicated(rownames(out))))
      cat(sprintf("  fdr[%s]: %d -> %d rows (dropped %d no-symbol, collapsed %d dup); ex: %s\n",
                  nm, nrow(tb), nrow(out), n_drop, n_coll,
                  paste(head(rownames(out), 5), collapse = ", ")))
      out
    }
    obj_ml$fdr <- setNames(lapply(names(obj_ml$fdr), function(nm)
      conv_fdr(obj_ml$fdr[[nm]], nm)), names(obj_ml$fdr))
  }
  
  obj_ml$expr <- expr; obj_ml$meta <- meta
  obj_ml$exposure <- exposure; obj_ml$factorial <- factorial
  saveRDS(obj_ml, rds_path)
  cat(sprintf("\n=== ml_stage2_input.rds written ===\nsamples: %d   proteins: %d (gene symbols)\n",
              nrow(expr), ncol(expr)))
  cat(sprintf("dropped (no symbol): %d   collapsed (duplicate symbol): %d\n",
              n_drop_nosym, n_collapsed))
  cat("example gene symbols:", paste(head(colnames(expr), 5), collapse = ", "), "\n")
  cat("cohort_specific:\n"); print(table(meta$cohort_specific, useNA = "ifany"))
  cat(sprintf("exposure columns (%d): %s\n", ncol(exposure),
              paste(colnames(exposure), collapse = ", ")))
  cat(sprintf("list elements: %s\n", paste(names(obj_ml), collapse = ", ")))
}
