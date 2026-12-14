# =============================================================================
# 05  STAGE 1 - three-axis biplots + mediator / onset candidate tables
# -----------------------------------------------------------------------------
# Manuscript: 2.2.3 (three-axis biplot categorization for mediator identification).
# Inputs    : in-memory res + the per-agent limma CSVs written by 04
#             (results/proteomics/stage2_<agent>/, coexposure_*/).
# Outputs   : results/proteomics/biplot_<tag>.csv (+ .pdf + 3D html),
#             results/proteomics/mediator_<tag>.csv  (23-column mediator schema),
#             results/proteomics/onset_<tag>.csv.
#             mediator_<tag>.csv is the key hand-off to 09_build_analysis_sets.
# Run       : part of the stage-1 session (after 04).
# =============================================================================

# =============================================================================
# DISEASE vs WORKER BIPLOT (one per definition: global / silica / solvent)
# Axes: x = worker-vs-CTRL logFC, y = disease logFC, z (3D) = exposure-in-SSc.
# Category by nominal p. The ORANGE set "exposure-only (SSc)" is the interaction-
# exclusive set: sig in exp_in_SSc, NOT in worker/WDS-vs-CTRL, NOT in disease.
# =============================================================================
biplot_de <- function(A, D, W, tag, title,
                      x_lab = "log2FC exposure (SSc_exp vs SSc_unexp)",
                      y_lab = "log2FC disease (SSc_unexp vs CTRL)") {
  if (is.null(A) || is.null(D) || is.null(W)) { cat(sprintf("biplot[%s]: missing contrast, skipped\n", tag)); return(invisible()) }
  np <- GSA_PARAMS$nominal_p
  key3 <- Reduce(intersect, list(rownames(A), rownames(D), rownames(W)))
  if (length(key3) < 5) { cat(sprintf("biplot[%s]: too few shared proteins\n", tag)); return(invisible()) }
  gl <- if (exists("pg_to_label")) pg_to_label(key3) else key3
  df <- tibble(pg = key3, gene = gl,
               lf_exp = A[key3,"logFC"], p_exp = A[key3,"P.Value"],
               lf_dis = D[key3,"logFC"], p_dis = D[key3,"P.Value"],
               lf_wrk = W[key3,"logFC"], p_wrk = W[key3,"P.Value"]) %>%
    mutate(category = dplyr::case_when(
      p_exp < np & p_dis < np & p_wrk < np   ~ "disease+worker+exposure",
      p_exp < np & p_dis >= np & p_wrk >= np ~ "exposure-only (SSc)",
      p_exp < np & p_dis < np                ~ "disease+exposure",
      p_dis < np & p_wrk < np & p_exp >= np  ~ "disease+worker",
      p_dis < np & p_exp >= np & p_wrk >= np ~ "disease-only",
      p_wrk < np & p_exp >= np & p_dis >= np ~ "worker-exposure-only",
      TRUE                                   ~ "ns"))
  pal <- c("disease+worker+exposure"="#000000",
           "exposure-only (SSc)"="#e67e22","disease-only"="#8e44ad",
           "disease+exposure"="#c0392b","worker-exposure-only"="#27ae60",
           "disease+worker"="#d4a017","ns"="grey85")
  adjcol <- function(M) if ("adj.P.Val" %in% colnames(M)) M[key3, "adj.P.Val"] else p.adjust(M[key3, "P.Value"], "BH")
  df <- df %>%
    mutate(
      FDR_exp = adjcol(A), FDR_dis = adjcol(D), FDR_wrk = adjcol(W),
      FDR_sig = dplyr::case_when(
        category == "exposure-only (SSc)"     ~ FDR_exp < 0.05,
        category == "disease-only"            ~ FDR_dis < 0.05,
        category == "worker-exposure-only"    ~ FDR_wrk < 0.05,
        category == "disease+exposure"        ~ (FDR_exp < 0.05 | FDR_dis < 0.05),
        category == "disease+worker"          ~ (FDR_dis < 0.05 | FDR_wrk < 0.05),
        category == "disease+worker+exposure" ~ (FDR_exp < 0.05 | FDR_dis < 0.05 | FDR_wrk < 0.05),
        TRUE                                  ~ FALSE))
  # label per category (excluding ns): 10 most significant (smallest defining-axis
  # p) PLUS 5 largest |logFC| on the defining axis, de-duplicated
  defining_p  <- function(cat, pe, pd, pw) dplyr::case_when(
    cat == "exposure-only (SSc)"     ~ pe, cat == "disease-only" ~ pd,
    cat == "worker-exposure-only"    ~ pw, cat == "disease+exposure" ~ pmin(pe, pd),
    cat == "disease+worker"          ~ pmin(pd, pw),
    cat == "disease+worker+exposure" ~ pmin(pe, pd, pw), TRUE ~ NA_real_)
  defining_lf <- function(cat, le, ld, lw) dplyr::case_when(
    cat == "exposure-only (SSc)"     ~ abs(le), cat == "disease-only" ~ abs(ld),
    cat == "worker-exposure-only"    ~ abs(lw), cat == "disease+exposure" ~ pmax(abs(le), abs(ld)),
    cat == "disease+worker"          ~ pmax(abs(ld), abs(lw)),
    cat == "disease+worker+exposure" ~ pmax(abs(le), abs(ld), abs(lw)), TRUE ~ NA_real_)
  df <- df %>% mutate(dp = defining_p(category, p_exp, p_dis, p_wrk),
                      dlf = defining_lf(category, lf_exp, lf_dis, lf_wrk))
  lab_sig <- df %>% filter(category != "ns") %>%
    group_by(category) %>% slice_min(dp, n = 10, with_ties = FALSE) %>% ungroup()
  lab_lf  <- df %>% filter(category != "ns") %>%
    group_by(category) %>% slice_max(dlf, n = 5, with_ties = FALSE) %>% ungroup()
  lab_d <- bind_rows(lab_sig, lab_lf) %>% distinct(pg, .keep_all = TRUE)
  # ---- 2D: x = WORKER logFC, y = DISEASE logFC ----
  p2d <- ggplot(df, aes(lf_wrk, lf_dis, color = category)) +
    geom_hline(yintercept = 0, color = "grey70") + geom_vline(xintercept = 0, color = "grey70") +
    geom_abline(slope = 1, intercept = 0, linetype = 3, color = "grey60") +
    geom_point(aes(size = FDR_sig), alpha = 0.7) +
    scale_size_manual(values = c(`FALSE` = 1.1, `TRUE` = 2.6),
                      labels = c(`FALSE` = "nominal only", `TRUE` = "FDR-significant"), name = NULL) +
    ggrepel::geom_text_repel(data = lab_d, aes(label = gene), size = 2.6,
                             max.overlaps = 18, show.legend = FALSE, color = "black",
                             min.segment.length = 0, segment.color = "grey50", segment.size = 0.3,
                             box.padding = 0.5, point.padding = 0.2) +
    scale_color_manual(values = pal, name = NULL) +
    labs(title = title, subtitle = "based off nominal significance; larger points pass FDR<0.05 on >=1 axis",
         x = "log2FC worker (exposed workers vs CTRL)", y = y_lab) + theme_bw()
  ggsave(file.path("results/proteomics", paste0("biplot_", tag, ".pdf")), p2d, width = 9, height = 7)
  readr::write_csv(df, file.path("results/proteomics", paste0("biplot_", tag, ".csv")))
  df %>% filter(category == "exposure-only (SSc)") %>%
    dplyr::select(pg, gene, lf_exp, p_exp, lf_dis, p_dis, lf_wrk, p_wrk) %>%
    readr::write_csv(file.path("results/proteomics", paste0("biplot_", tag, "_interaction_exclusive.csv")))
  # ---- 3D interactive (z = exposure) ----
  if (requireNamespace("plotly", quietly = TRUE) && requireNamespace("htmlwidgets", quietly = TRUE)) {
    df$category <- factor(df$category, levels = c("disease+worker+exposure","exposure-only (SSc)",
                                                  "disease+exposure","disease+worker","disease-only","worker-exposure-only","ns"))
    pal_dark <- c("disease+worker+exposure"="#000000","exposure-only (SSc)"="#a04000","disease-only"="#5b2c6f",
                  "disease+exposure"="#7b241c","worker-exposure-only"="#145a32",
                  "disease+worker"="#9c7a10","ns"="#8c8c8c")
    fig <- plotly::plot_ly()
    for (cat_i in levels(df$category)) {
      d_nom <- subset(df, category == cat_i & !FDR_sig)
      d_fdr <- subset(df, category == cat_i & FDR_sig)
      if (nrow(d_nom) > 0) {
        fig <- fig %>% plotly::add_trace(data = d_nom, x = ~lf_wrk, y = ~lf_dis, z = ~lf_exp,
                                         type = "scatter3d", mode = "markers", name = cat_i, legendgroup = cat_i,
                                         visible = if (cat_i == "ns") "legendonly" else TRUE,
                                         marker = list(size = 3, opacity = 0.75, color = pal[cat_i]), text = ~gene,
                                         hovertemplate = paste("<b>%{text}</b><br>Category: ", cat_i,
                                                               "<br>Status: nominal only<br>Worker FC: %{x:.2f}<br>Disease FC: %{y:.2f}<br>Exposure FC: %{z:.2f}<br><extra></extra>"))
      }
      if (nrow(d_fdr) > 0) {
        fig <- fig %>% plotly::add_trace(data = d_fdr, x = ~lf_wrk, y = ~lf_dis, z = ~lf_exp,
                                         type = "scatter3d", mode = "markers",
                                         showlegend = (nrow(d_nom) == 0), name = cat_i, legendgroup = cat_i,
                                         visible = if (cat_i == "ns") "legendonly" else TRUE,
                                         marker = list(size = 5, opacity = 1, color = pal_dark[cat_i],
                                                       line = list(color = "black", width = 1)), text = ~gene,
                                         hovertemplate = paste("<b>%{text}</b><br>Category: ", cat_i,
                                                               "<br>Status: FDR significant<br>Worker FC: %{x:.2f}<br>Disease FC: %{y:.2f}<br>Exposure FC: %{z:.2f}<br><extra></extra>"))
      }
    }
    fig <- fig %>% plotly::layout(title = title,
                                  legend = list(orientation = "v", groupclick = "togglegroup"),
                                  scene = list(xaxis = list(title = "worker/WDS vs CTRL"), yaxis = list(title = y_lab),
                                               zaxis = list(title = x_lab)))
    htmlwidgets::saveWidget(fig, file.path(normalizePath("results/proteomics"),
                                           paste0("biplot_", tag, "_3D.html")), selfcontained = FALSE)
  }
  n_orange <- sum(df$category == "exposure-only (SSc)")
  cat(sprintf("biplot[%s]: wrote pdf + csv + 3D; %d interaction-exclusive (orange)\n", tag, n_orange))
}

{
  rd_csv <- function(dir, f) { p <- file.path(dir, f)
  if (file.exists(p)) { d <- as.data.frame(readr::read_csv(p, show_col_types = FALSE))
  rownames(d) <- d$PG.ProteinGroups; d } else NULL }
  biplot_de(res[["SSc_high_vs_SSc_unexp"]], res[["SSc_unexp_vs_CTRL"]], res[["WDS_high_vs_CTRL"]],
            "global", "Overlap of significant proteins across unexposed patients, exposed workers and exposed patients (global, any-agent)",
            x_lab = "log2FC exposure (SSc_high vs SSc_unexp)")
  sidir <- file.path("results/proteomics", "stage2_crystalline_silica")
  biplot_de(rd_csv(sidir,"limma_exp_in_SSc.csv"), rd_csv(sidir,"limma_disease_in_unexp.csv"),
            rd_csv(sidir,"limma_worker_exp_vs_CTRL.csv"), "silica", "Overlap of sig. proteins across unexposed patients, exposed workers and exposed patients (silica)")
  sodir <- file.path("results/proteomics", "stage2_solvents")
  biplot_de(rd_csv(sodir,"limma_exp_in_SSc.csv"), rd_csv(sodir,"limma_disease_in_unexp.csv"),
            rd_csv(sodir,"limma_worker_exp_vs_CTRL.csv"), "solvent", "Overlap of sig. proteins across unexposed patients, exposed workers and exposed patients (solvents)")
  cedir <- file.path("results/proteomics", "coexposure_silica_solvent")
  Bce <- rd_csv(cedir, "limma_both_vs_neither.csv")
  Dce <- rd_csv(sidir, "limma_disease_in_unexp.csv")
  Wsi <- rd_csv(sidir, "limma_worker_exp_vs_CTRL.csv")
  Wso <- rd_csv(sodir, "limma_worker_exp_vs_CTRL.csv")
  if (!is.null(Bce) && !is.null(Dce) && !is.null(Wsi) && !is.null(Wso)) {
    pw <- intersect(rownames(Wsi), rownames(Wso))
    take_si <- Wsi[pw, "P.Value"] <= Wso[pw, "P.Value"]
    Wce <- data.frame(
      logFC   = ifelse(take_si, Wsi[pw, "logFC"],  Wso[pw, "logFC"]),
      P.Value = pmin(Wsi[pw, "P.Value"], Wso[pw, "P.Value"]),
      row.names = pw)
    Wce$adj.P.Val <- p.adjust(Wce$P.Value, method = "BH")
    biplot_de(Bce, Dce, Wce, "coexposure", "Overlap of sig. proteins across unexposed patients, exposed workers and exposed patients (silica AND solvents, SSc)",
              x_lab = "log2FC co-exposure (both vs neither)")
  } else cat("biplot[coexposure]: a required contrast is missing, skipped\n")
}
# =============================================================================
# VOLCANO COMPOSITE (3 panels: disease / worker / exposure) per exposure setting
# y = -log10(raw p). Solid line = FDR 0.1 threshold (largest raw p passing BH);
# dotted line = nominal p 0.05. Points: FDR-sig dark (up=red/down=blue), nominal-
# sig light, else grey. Top significant genes labelled per panel.
# =============================================================================
volcano_composite <- function(D, W, E, tag, title,
                              e_lab = "exposure (SSc_exp vs SSc_unexp)") {
  if (is.null(D) || is.null(W) || is.null(E)) { cat(sprintf("volcano[%s]: missing contrast, skipped\n", tag)); return(invisible()) }
  fdr_line <- function(M) { ok <- !is.na(M$adj.P.Val) & M$adj.P.Val < 0.1
  if (!any(ok)) return(NA_real_); -log10(max(M$P.Value[ok], na.rm = TRUE)) }
  one <- function(M, axis) {
    d <- as.data.frame(M); d$gene <- if (exists("pg_to_label")) pg_to_label(rownames(d)) else rownames(d)
    d$axis <- axis
    d$neglogp <- -log10(d$P.Value)
    d$stat <- dplyr::case_when(
      !is.na(d$adj.P.Val) & d$adj.P.Val < 0.1 & d$logFC > 0 ~ "FDR up",
      !is.na(d$adj.P.Val) & d$adj.P.Val < 0.1 & d$logFC < 0 ~ "FDR down",
      d$P.Value < 0.05 & d$logFC > 0 ~ "nominal up",
      d$P.Value < 0.05 & d$logFC < 0 ~ "nominal down",
      TRUE ~ "ns")
    d$fdr_y <- fdr_line(M)
    d
  }
  dd <- dplyr::bind_rows(one(D, "Disease (SSc vs CTRL)"),
                         one(W, "Worker (exposed vs CTRL)"),
                         one(E, paste0("Exposure: ", e_lab)))
  dd$axis <- factor(dd$axis, levels = c("Disease (SSc vs CTRL)", "Worker (exposed vs CTRL)",
                                        paste0("Exposure: ", e_lab)))
  pal_v <- c("FDR up"="#B2182B","FDR down"="#2166AC","nominal up"="#E8A6A0",
             "nominal down"="#A6C4E0","ns"="grey80")
  lab_v <- dd %>% dplyr::filter(stat != "ns") %>% dplyr::group_by(axis) %>%
    dplyr::slice_min(P.Value, n = 10, with_ties = FALSE) %>% dplyr::ungroup()
  fdr_lines <- dd %>% dplyr::group_by(axis) %>% dplyr::summarise(y = dplyr::first(fdr_y), .groups = "drop")
  # per-panel counts: FDR<0.1 and nominal p<0.05 (nominal counts the nominal-only
  # tier plus the FDR tier, i.e. all with raw p<0.05)
  cnts <- dd %>% dplyr::group_by(axis) %>% dplyr::summarise(
    n_fdr = sum(!is.na(adj.P.Val) & adj.P.Val < 0.1),
    n_nom = sum(P.Value < 0.05, na.rm = TRUE),
    x = min(logFC, na.rm = TRUE), y = max(neglogp, na.rm = TRUE), .groups = "drop") %>%
    dplyr::mutate(lab = sprintf("FDR<0.1: %d\nnominal p<0.05: %d", n_fdr, n_nom))
  p <- ggplot(dd, aes(logFC, neglogp, color = stat)) +
    geom_point(alpha = 0.7, size = 1.2) +
    geom_hline(data = fdr_lines, aes(yintercept = y), linetype = 1, color = "grey30", na.rm = TRUE) +
    geom_hline(yintercept = -log10(0.05), linetype = 3, color = "grey50") +
    geom_vline(xintercept = 0, color = "grey80") +
    geom_text(data = cnts, aes(x = x, y = y, label = lab), inherit.aes = FALSE,
              hjust = 0.1, vjust = 0.5, size = 2.8, color = "grey15") +
    ggrepel::geom_text_repel(data = lab_v, aes(label = gene), size = 2.7, color = "black",
                             max.overlaps = 15, show.legend = FALSE,
                             min.segment.length = 0, segment.color = "grey50", segment.size = 0.3) +
    scale_color_manual(values = pal_v, name = NULL) +
    facet_wrap(~ axis, nrow = 1, scales = "free") +
    labs(title = title, subtitle = "solid line = FDR 0.1; dotted line = nominal p 0.05",
         x = "log2 fold change", y = "-log10(raw p)") +
    theme_bw() + theme(legend.position = "bottom")
  ggsave(file.path("results/proteomics", paste0("volcano_composite_", tag, ".pdf")), p, width = 15, height = 5.5)
  cat(sprintf("volcano[%s]: wrote 3-panel composite\n", tag))
}

{
  sidir_v <- file.path("results/proteomics", "stage2_crystalline_silica")
  sodir_v <- file.path("results/proteomics", "stage2_solvents")
  cedir_v <- file.path("results/proteomics", "coexposure_silica_solvent")
  rdv <- function(dir, f) { p <- file.path(dir, f)
  if (file.exists(p)) { d <- as.data.frame(readr::read_csv(p, show_col_types = FALSE))
  rownames(d) <- d$PG.ProteinGroups; d } else NULL }
  volcano_composite(rdv(sidir_v,"limma_disease_in_unexp.csv"), rdv(sidir_v,"limma_worker_exp_vs_CTRL.csv"),
                    rdv(sidir_v,"limma_exp_in_SSc.csv"), "silica", "Volcano composite (silica)")
  volcano_composite(rdv(sodir_v,"limma_disease_in_unexp.csv"), rdv(sodir_v,"limma_worker_exp_vs_CTRL.csv"),
                    rdv(sodir_v,"limma_exp_in_SSc.csv"), "solvent", "Volcano composite (solvents)")
  Bce_v <- rdv(cedir_v, "limma_both_vs_neither.csv"); Dce_v <- rdv(sidir_v, "limma_disease_in_unexp.csv")
  Wsi_v <- rdv(sidir_v, "limma_worker_exp_vs_CTRL.csv"); Wso_v <- rdv(sodir_v, "limma_worker_exp_vs_CTRL.csv")
  if (!is.null(Bce_v) && !is.null(Dce_v) && !is.null(Wsi_v) && !is.null(Wso_v)) {
    pw_v <- intersect(rownames(Wsi_v), rownames(Wso_v))
    take_v <- Wsi_v[pw_v, "P.Value"] <= Wso_v[pw_v, "P.Value"]
    Wce_v <- data.frame(logFC = ifelse(take_v, Wsi_v[pw_v,"logFC"], Wso_v[pw_v,"logFC"]),
                        P.Value = pmin(Wsi_v[pw_v,"P.Value"], Wso_v[pw_v,"P.Value"]), row.names = pw_v)
    Wce_v$adj.P.Val <- p.adjust(Wce_v$P.Value, method = "BH")
    volcano_composite(Dce_v, Wce_v, Bce_v, "coexposure", "Volcano composite (co-exposure)", e_lab = "both vs neither")
  } else cat("volcano[coexposure]: a required contrast is missing, skipped\n")
}

# =============================================================================
# MEDIATOR + ONSET ANALYSIS (mechanism focus, per biplot tag)
# Reframes the SHARED set (sig in exposure AND disease) as the primary mediator
# pool. A true mediator on exposure->SSc must associate with both. Adds:
#   - mediator_<tag>.csv: shared-set proteins with sign concordance + Spearman
#     dose-response of protein abundance vs JEM score (in SSc patients AND in
#     workers), ranked by concordance then |dose rho|. Dose is a PRIORITISATION
#     signal, not a hard significance filter (per-protein dose is underpowered).
#   - onset_<tag>.csv: disease+worker set (broad onset proxy) with the triple
#     disease+worker+exposure flagged as the stringent subset.
# =============================================================================
{
  agent_for <- list(silica="crystalline_silica", solvent="solvents")
  # ---- curated annotation sets ----
  # platelet secretome + cytoskeleton: QC-ambiguous (pre-analytical platelet
  # activation/contamination confounds these; also real SSc platelet biology --
  # unresolvable here, so down-weight).
  platelet_qc <- c("PF4","PPBP","THBS1","ITGA2B","GP1BA","GP1BB","MMRN1","CAVIN2",
                   "VWF","SELP","TREML1","CLEC1B","GP6","F13A1",
                   "ACTA2","ACTG1","ACTB","ACTN1","MYH9","MYL6","MYL9","TLN1","VCL","ZYX","FLNA",
                   "PFN1","TPM4","TUBA4A","TUBA1B","TUBA1A","TUBA1C","TUBB","CAPZA1","WDR1",
                   "RAP1B","YWHAB","YWHAZ","MYL12A","CLIC1","GSN","AHNAK","TMSB4X")
  # generic acute-phase / non-specific: pass concordance+dose trivially, near-zero
  # mechanistic specificity for exposure->SSc -- down-weight.
  generic_acute <- c("CRP","SAA1","SAA2","SAA4","LBP","HP","HPX","FGA","FGB","FGG",
                     "SERPINA1","SERPINA3","ORM1","ORM2","AHSG","TTR","APOA1","ALB","A2M","CP")
  # ---- specificity derived from ACTUAL pathway gene sets (msigdbr `pathways`),
  # not a hand list -- reproducible and citable. Onset-relevant = inflammasome,
  # IL-1, IFN, TGF-beta/EMT/fibrosis, endothelial/angiogenesis, oxidative stress,
  # complement (terminal/MAC as onset vascular injury). Endpoint = humoral/Ig.
  onset_pw_pat <- paste(c("INFLAMMASOME","INTERLEUKIN_1","IL1","INTERFERON_ALPHA",
                          "INTERFERON_BETA","TYPE_I_INTERFERON","TGF_?BETA","EPITHELIAL_MESENCHYMAL",
                          "FIBRO","COLLAGEN","EXTRACELLULAR_MATRIX","ANGIOGENESIS","ENDOTHELIAL",
                          "VASCULATURE","REACTIVE_OXYGEN","OXIDATIVE_STRESS","COMPLEMENT"), collapse="|")
  endpoint_pw_pat <- paste(c("HUMORAL","IMMUNOGLOBULIN","B_CELL_RECEPTOR",
                             "ADAPTIVE_IMMUNE"), collapse="|")
  genes_in <- function(pat){ hit <- grep(pat, names(pathways), ignore.case=TRUE, value=TRUE)
  if(!length(hit)) character(0) else unique(unlist(pathways[hit], use.names=FALSE)) }
  onset_genes    <- genes_in(onset_pw_pat)
  endpoint_genes <- setdiff(genes_in(endpoint_pw_pat), onset_genes)  # onset wins ties
  tag_specificity <- function(g) dplyr::case_when(
    g %in% generic_acute  ~ "generic-acute-phase",   # explicit non-specific override
    g %in% onset_genes    ~ "onset-mechanistic",
    g %in% endpoint_genes ~ "disease-endpoint",
    TRUE                  ~ "other")
  cat(sprintf("specificity gene sets: %d onset, %d endpoint (from pathway membership)\n",
              length(onset_genes), length(endpoint_genes)))
  # protein abundance matrix (genes as pg_to_label, aligned to key samples)
  sid_all <- key$run_id
  lab_all <- pg_to_label(rownames(m_imp))
  # Spearman dose: protein (by gene) vs JEM score across a sample subset
  # Partial Spearman: protein abundance vs JEM dose, adjusting for age/sex/smoking.
  # Computed as rank-residual correlation (rank-transform, regress out covariates
  # from both protein and JEM, correlate residuals). NA JEM is PRESERVED (subjects
  # with no score are excluded, not zero-filled) so dose is measured only among
  # those with a real exposure value. Underpowered per-protein: a prioritisation
  # signal, not a confirmed dose-response (the ex vivo assay is the real test).
  dose_rho <- function(gene_vec, agent_col, sample_mask) {
    v <- parse_decimal_comma_strict(key[[agent_col]])          # NA preserved
    idx <- which(sample_mask & !is.na(v))                       # only real JEM scores
    cat(sprintf("    dose[%s]: %d subjects with real JEM (of %d in group)\n",
                agent_col, length(idx), sum(sample_mask)))
    if (length(idx) < 8) { cat("    -> <8 with scores, dose skipped\n")
      return(list(rho=rep(NA_real_,length(gene_vec)), p=rep(NA_real_,length(gene_vec)))) }
    jem <- v[idx]
    if (length(unique(jem)) < 3) { cat("    -> <3 distinct dose values, skipped\n")
      return(list(rho=rep(NA_real_,length(gene_vec)), p=rep(NA_real_,length(gene_vec)))) }
    kd <- key[idx, , drop=FALSE]
    age_n <- suppressWarnings(as.numeric(kd$age))
    covs <- data.frame(age=age_n, sex=factor(as.character(kd$sex)),
                       smk=factor(as.character(kd$current_smoker)))
    # keep only covariates that are non-constant AND have no NA (NA covariates
    # would drop subjects via na.exclude and can collapse the residuals)
    covs <- covs[, sapply(covs, function(c) length(unique(c[!is.na(c)]))>1 & !any(is.na(c))), drop=FALSE]
    cat(sprintf("    -> adjusting for: %s\n", if(ncol(covs)) paste(names(covs),collapse=",") else "none (raw)"))
    resid_on_cov <- function(y_r) {
      if (!ncol(covs)) return(y_r - mean(y_r))
      fit <- try(lm(y ~ ., data=cbind(y=y_r, covs)), silent=TRUE)
      if (inherits(fit,"try-error")) return(y_r - mean(y_r))
      as.numeric(residuals(fit))
    }
    jem_res <- resid_on_cov(rank(jem))
    rho<-numeric(length(gene_vec)); pv<-numeric(length(gene_vec))
    for (i in seq_along(gene_vec)) {
      pg <- which(lab_all == gene_vec[i])[1]
      if (is.na(pg)) { rho[i]<-NA; pv[i]<-NA; next }
      ab_res <- resid_on_cov(rank(m_imp[pg, sid_all[idx]]))
      ok <- is.finite(jem_res) & is.finite(ab_res)
      if (sum(ok) < 8) { rho[i]<-NA; pv[i]<-NA; next }
      ct <- suppressWarnings(cor.test(ab_res[ok], jem_res[ok], method="spearman"))
      rho[i]<-unname(ct$estimate); pv[i]<-ct$p.value
    }
    list(rho=rho, p=pv)
  }
  is_ssc <- key$cohort_specific == PARAMS$val_patient
  is_wrk <- key$cohort_specific == PARAMS$val_worker
  
  for (tag in c("global","silica","solvent","coexposure")) {
    bp <- file.path("results/proteomics", paste0("biplot_", tag, ".csv"))
    if (!file.exists(bp)) { cat(sprintf("mediator[%s]: biplot csv missing, skipped\n", tag)); next }
    b <- readr::read_csv(bp, show_col_types = FALSE); stopifnot("gene" %in% names(b))
    
    # ---- per-axis FDR (adj.P.Val) from the SOURCE limma tables, keyed by gene.
    # Nominal p defines membership (above); these columns report whether each
    # gene passes FDR<0.10 on each axis's defining contrast (full-set FDR). ----
    sidir_m <- file.path("results/proteomics","stage2_crystalline_silica")
    sodir_m <- file.path("results/proteomics","stage2_solvents")
    rdm <- function(p){ if(!file.exists(p)) return(NULL)
      d<-as.data.frame(readr::read_csv(p,show_col_types=FALSE)); d$gene<-pg_to_label(d$PG.ProteinGroups); d }
    from_res <- function(cn){ d<-res[[cn]]; if(is.null(d)) return(NULL); d$gene<-pg_to_label(rownames(d)); d }
    fdr_lookup <- function(tb){ if(is.null(tb)) return(function(g) rep(NA_real_,length(g)))
      sm<-function(x){x<-x[!is.na(x)]; if(!length(x)) NA_real_ else min(x)}
      m<-tapply(tb$adj.P.Val, tb$gene, sm); function(g) as.numeric(m[match(g,names(m))]) }
    dis_src <- switch(tag, global=from_res("SSc_unexp_vs_CTRL"),
                      silica=rdm(file.path(sidir_m,"limma_disease_in_unexp.csv")),
                      solvent=rdm(file.path(sodir_m,"limma_disease_in_unexp.csv")),
                      coexposure=rdm(file.path(sidir_m,"limma_disease_in_unexp.csv")))
    exp_src <- switch(tag, global=from_res("SSc_high_vs_SSc_unexp"),
                      silica=rdm(file.path(sidir_m,"limma_exp_in_SSc.csv")),
                      solvent=rdm(file.path(sodir_m,"limma_exp_in_SSc.csv")),
                      coexposure=rdm(file.path("results/proteomics","coexposure_silica_solvent","limma_both_vs_neither.csv")))
    if (tag=="coexposure") {
      wsi<-rdm(file.path(sidir_m,"limma_worker_exp_vs_CTRL.csv")); wso<-rdm(file.path(sodir_m,"limma_worker_exp_vs_CTRL.csv"))
      wrk_src <- if(!is.null(wsi)&&!is.null(wso)) rbind(wsi,wso) else if(!is.null(wsi)) wsi else wso
    } else wrk_src <- switch(tag, global=from_res("WDS_high_vs_CTRL"),
                             silica=rdm(file.path(sidir_m,"limma_worker_exp_vs_CTRL.csv")),
                             solvent=rdm(file.path(sodir_m,"limma_worker_exp_vs_CTRL.csv")))
    dis_fdr_f<-fdr_lookup(dis_src); exp_fdr_f<-fdr_lookup(exp_src); wrk_fdr_f<-fdr_lookup(wrk_src)
    FDRc <- GSA_PARAMS$fdr_threshold
    
    # ---- SHARED set = sig in exposure AND disease (mediator pool) ----
    # SHARED mediator pool = disease-associated AND exposure-associated via
    # EITHER the within-SSc exposure axis OR the (cleaner) worker axis. Captures
    # disease+exposure, disease+worker, and the triple.
    np_ <- GSA_PARAMS$nominal_p
    shared <- b %>% filter(p_dis < np_ & (p_exp < np_ | p_wrk < np_))
    if (nrow(shared) >= 1) {
      ag <- agent_for[[tag]]
      if (is.null(ag)) ag <- "crystalline_silica"   # global/coexposure: use silica JEM as the dose proxy
      dS <- dose_rho(shared$gene, ag, is_ssc)
      dW <- dose_rho(shared$gene, ag, is_wrk)
      med <- shared %>% transmute(
        gene, tag=tag, category,
        exposure_logFC=lf_exp, disease_logFC=lf_dis, worker_logFC=lf_wrk,
        sign_concordant_exp_dis = sign(lf_exp)==sign(lf_dis),   # within-SSc exposure vs disease
        sign_concordant_wrk_dis = sign(lf_wrk)==sign(lf_dis),   # worker exposure vs disease
        dose_rho_SSc=dS$rho, dose_p_SSc=dS$p,
        dose_rho_worker=dW$rho, dose_p_worker=dW$p,
        dose_responsive = !is.na(dS$rho) & abs(dS$rho)>=0.2 & sign(dS$rho)==sign(lf_exp),
        platelet_cytoskeletal_QC = gene %in% platelet_qc,
        specificity = tag_specificity(gene),
        disease_FDR = dis_fdr_f(gene),   exposure_FDR = exp_fdr_f(gene),   worker_FDR = wrk_fdr_f(gene),
        disease_FDR_pass  = !is.na(disease_FDR)  & disease_FDR  < FDRc,
        exposure_FDR_pass = !is.na(exposure_FDR) & exposure_FDR < FDRc,
        worker_FDR_pass   = !is.na(worker_FDR)   & worker_FDR   < FDRc,
        # FDR tier: 2 = disease AND an exposure axis both pass FDR; 1 = any single
        # axis passes; 0 = nominal only. Primary ranking key.
        fdr_tier = dplyr::case_when(
          disease_FDR_pass & (exposure_FDR_pass | worker_FDR_pass) ~ 2L,
          disease_FDR_pass | exposure_FDR_pass | worker_FDR_pass   ~ 1L,
          TRUE                                                     ~ 0L),
        # priority: concordant (either axis) + dose-responsive + onset-mechanistic,
        # penalised for platelet-QC and generic-acute. Higher = stronger candidate.
        mediator_priority =
          (sign_concordant_exp_dis | sign_concordant_wrk_dis) * 1 +
          dose_responsive * 1 +
          (specificity == "onset-mechanistic") * 2 -
          platelet_cytoskeletal_QC * 2 -
          (specificity == "generic-acute-phase") * 1) %>%
        arrange(desc(fdr_tier), desc(mediator_priority), desc(abs(dose_rho_SSc)))
      readr::write_csv(med, file.path("results/proteomics", paste0("mediator_", tag, ".csv")))
      cat(sprintf("mediator[%s]: %d shared | %d exp-dis conc | %d wrk-dis conc | %d dose-resp | %d onset-mech | %d platelet-QC\n", tag,
                  nrow(med), sum(med$sign_concordant_exp_dis, na.rm=TRUE),
                  sum(med$sign_concordant_wrk_dis, na.rm=TRUE), sum(med$dose_responsive, na.rm=TRUE),
                  sum(med$specificity=="onset-mechanistic"), sum(med$platelet_cytoskeletal_QC)))
    } else cat(sprintf("mediator[%s]: no shared proteins\n", tag))
    
    # ---- ONSET set = disease+worker (broad), triple flagged (stringent) ----
    onset <- b %>% filter(category %in% c("disease+worker","disease+worker+exposure")) %>%
      transmute(gene, tag=tag, category,
                exposure_logFC=lf_exp, disease_logFC=lf_dis, worker_logFC=lf_wrk,
                triple_stringent = category=="disease+worker+exposure",
                sign_concordant_wrk_dis = sign(lf_wrk)==sign(lf_dis),
                platelet_cytoskeletal_QC = gene %in% platelet_qc,
                specificity = tag_specificity(gene),
                disease_FDR = dis_fdr_f(gene), worker_FDR = wrk_fdr_f(gene),
                exposure_FDR = exp_fdr_f(gene),
                disease_FDR_pass = !is.na(disease_FDR) & disease_FDR < FDRc,
                worker_FDR_pass  = !is.na(worker_FDR)  & worker_FDR  < FDRc,
                exposure_FDR_pass = !is.na(exposure_FDR) & exposure_FDR < FDRc) %>%
      arrange(desc(specificity=="onset-mechanistic"), desc(triple_stringent),
              platelet_cytoskeletal_QC)
    readr::write_csv(onset, file.path("results/proteomics", paste0("onset_", tag, ".csv")))
    cat(sprintf("  onset[%s]: %d disease+worker (%d triple, %d onset-mech, %d platelet-QC)\n", tag,
                nrow(onset), sum(onset$triple_stringent, na.rm=TRUE),
                sum(onset$specificity=="onset-mechanistic"), sum(onset$platelet_cytoskeletal_QC)))
  }
}
