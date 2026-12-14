# =============================================================================
# AOP SEED LISTS + STRICT SIGNIFICANCE RE-TEST (DE side, per biplot tag)
# Reads existing biplot_<tag>.csv (gene, category, lf_exp/p_exp/lf_dis/p_dis/
# lf_wrk/p_wrk). Self-contained; a missing tag skips with a message.
#   1. aop_seeds_<tag>.csv  -- every gene ranked by |exposure logFC| (effect
#      size, for ex vivo dose-response validation, NOT significance-filtered).
#   2. strict_sig_<tag>.csv -- disease/worker genes re-tested at nominal p<0.01
#      AND FDR<0.05 on their defining axis. FDR is BH recomputed per axis over
#      the biplot's shared-protein subset (NOT the full 458), so it will not
#      exactly match limma adj.P.Val -- flagged here.
# =============================================================================
{
  wrk_corrob_thr <- 0.1   # min |worker logFC| to count as corroborating
  for (tag in c("global","silica","solvent","coexposure")) {
    bp <- file.path("results/proteomics", paste0("biplot_", tag, ".csv"))
    if (!file.exists(bp)) { cat(sprintf("aop/strict[%s]: biplot csv missing, skipped\n", tag)); next }
    b <- readr::read_csv(bp, show_col_types = FALSE)
    stopifnot("gene" %in% names(b))
    
    # ---- 1. AOP seed list: rank by |lf_exp|, effect size not significance ----
    seeds <- b %>% filter(!is.na(lf_exp)) %>%
      transmute(gene, tag = tag,
                exposure_logFC = lf_exp, exposure_p = p_exp,
                exposure_dir = ifelse(lf_exp > 0, "up", "down"),
                worker_logFC = lf_wrk,
                worker_corroborates = !is.na(lf_wrk) &
                  sign(lf_wrk) == sign(lf_exp) & abs(lf_wrk) >= wrk_corrob_thr,
                category) %>%
      arrange(desc(abs(exposure_logFC)))
    readr::write_csv(seeds, file.path("results/proteomics", paste0("aop_seeds_", tag, ".csv")))
    
    # ---- 2. strict re-test: FDR from the SOURCE limma tables (full protein
    #         set, matching limma exactly), not recomputed over the biplot subset.
    #         disease genes on disease axis, worker genes on worker axis;
    #         nominal p<0.01 AND FDR<0.05. ----
    sidir <- file.path("results/proteomics", "stage2_crystalline_silica")
    sodir <- file.path("results/proteomics", "stage2_solvents")
    rdt <- function(p) { if (!file.exists(p)) return(NULL)
      d <- as.data.frame(readr::read_csv(p, show_col_types = FALSE))
      d$gene <- pg_to_label(d$PG.ProteinGroups); d }
    # per-tag source tables for the disease and worker axes
    dis_tab <- switch(tag,
                      global = { d <- res[["SSc_unexp_vs_CTRL"]]; d$gene <- pg_to_label(rownames(d)); d },
                      silica = rdt(file.path(sidir, "limma_disease_in_unexp.csv")),
                      solvent = rdt(file.path(sodir, "limma_disease_in_unexp.csv")),
                      coexposure = rdt(file.path(sidir, "limma_disease_in_unexp.csv")))
    # worker FDR: single table for global/silica/solvent; for coexposure take the
    # smaller FDR across the silica and solvent worker tables (matches the biplot's
    # combined min-p worker axis).
    gene_fdr <- function(tb) if (is.null(tb)) function(g) rep(NA_real_, length(g)) else {
      safemin <- function(x){ x <- x[!is.na(x)]; if(!length(x)) NA_real_ else min(x) }
      m <- tapply(tb$adj.P.Val, tb$gene, safemin)
      function(g) as.numeric(m[match(g, names(m))]) }
    gene_p <- function(tb) if (is.null(tb)) function(g) rep(NA_real_, length(g)) else {
      safemin <- function(x){ x <- x[!is.na(x)]; if(!length(x)) NA_real_ else min(x) }
      m <- tapply(tb$P.Value, tb$gene, safemin)
      function(g) as.numeric(m[match(g, names(m))]) }
    dis_fdr_f <- gene_fdr(dis_tab); dis_p_f <- gene_p(dis_tab)
    if (tag == "coexposure") {
      wsi <- rdt(file.path(sidir, "limma_worker_exp_vs_CTRL.csv"))
      wso <- rdt(file.path(sodir, "limma_worker_exp_vs_CTRL.csv"))
      wboth <- if (!is.null(wsi) && !is.null(wso)) rbind(wsi, wso) else if (!is.null(wsi)) wsi else wso
      wrk_fdr_f <- gene_fdr(wboth); wrk_p_f <- gene_p(wboth)
    } else {
      wtab <- switch(tag,
                     global = { d <- res[["WDS_high_vs_CTRL"]]; d$gene <- pg_to_label(rownames(d)); d },
                     silica = rdt(file.path(sidir, "limma_worker_exp_vs_CTRL.csv")),
                     solvent = rdt(file.path(sodir, "limma_worker_exp_vs_CTRL.csv")))
      wrk_fdr_f <- gene_fdr(wtab); wrk_p_f <- gene_p(wtab)
    }
    b2 <- b %>% mutate(
      disease_p   = dis_p_f(gene),  disease_fdr = dis_fdr_f(gene),
      worker_p    = wrk_p_f(gene),  worker_fdr  = wrk_fdr_f(gene),
      disease_strict = !is.na(disease_p) & disease_p < 0.01 & !is.na(disease_fdr) & disease_fdr < 0.05,
      worker_strict  = !is.na(worker_p)  & worker_p  < 0.01 & !is.na(worker_fdr)  & worker_fdr  < 0.05)
    strict <- b2 %>% filter(disease_strict | worker_strict) %>%
      transmute(gene, tag = tag, category,
                disease_p, disease_fdr, disease_strict,
                worker_p, worker_fdr, worker_strict) %>%
      arrange(pmin(disease_p, worker_p, na.rm = TRUE))
    readr::write_csv(strict, file.path("results/proteomics", paste0("strict_sig_", tag, ".csv")))
    
    cat(sprintf("aop/strict[%s]: %d AOP seeds | top5: %s\n", tag, nrow(seeds),
                paste(head(seeds$gene, 5), collapse = ", ")))
    cat(sprintf("  strict: %d disease-strict, %d worker-strict (FDR from full limma set)\n",
                sum(b2$disease_strict, na.rm = TRUE), sum(b2$worker_strict, na.rm = TRUE)))
  }
}
