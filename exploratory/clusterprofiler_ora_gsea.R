# =============================================================================
# clusterProfiler MODULE (parallel to fgsea): ORA + GSEA over GO-BP / Reactome /
# KEGG, with dotplot / emapplot / cnetplot. Runs on (a) contrast gene sets and
# (b) biplot categories. Nominal input; FDR (p.adjust<0.1) flagged. Self-
# contained, guarded for missing packages and offline KEGG. Skips sets < 8 genes.
#
# DISABLED: candidate-level ORA is handled separately (ora_candidates.R), so this
# module is not needed. Kept intact but not executed via the if (FALSE) guard;
# set to TRUE (or remove the guard) to re-enable.
# =============================================================================
if (FALSE) {
  need <- c("clusterProfiler","ReactomePA","org.Hs.eg.db","enrichplot","DOSE")
  have <- sapply(need, requireNamespace, quietly = TRUE)
  if (!all(have)) {
    cat("clusterProfiler module skipped -- install:\n  BiocManager::install(c(",
        paste(sprintf('"%s"', need[!have]), collapse=", "), "))\n")
  } else {
    suppressPackageStartupMessages({ library(clusterProfiler); library(ReactomePA)
      library(org.Hs.eg.db); library(enrichplot) })
    cp_dir <- file.path("results/proteomics", "clusterProfiler"); dir.create(cp_dir, showWarnings = FALSE)
    FDRc <- 0.1; MING <- 8; NP <- GSA_PARAMS$nominal_p
    sym2entrez <- function(sy) {
      m <- tryCatch(bitr(unique(sy), "SYMBOL", "ENTREZID", org.Hs.eg.db), error = function(e) NULL)
      if (is.null(m)) return(character(0)); m$ENTREZID }
    pg_syms <- function(pgs) {                     # PG ids -> symbols via pg_to_label
      s <- pg_to_label(pgs); s[!is.na(s) & s != ""] }
    save_plots <- function(er, stub) {               # plots only; CSV written by caller
      if (is.null(er) || nrow(as.data.frame(er)) == 0) return(invisible())
      tryCatch(ggsave(file.path(cp_dir, paste0(stub,"_dot.pdf")),
                      enrichplot::dotplot(er, showCategory = 20) + ggtitle(stub), width=9, height=8), error=function(e) NULL)
      erp <- tryCatch(enrichplot::pairwise_termsim(er), error = function(e) NULL)
      if (!is.null(erp)) tryCatch(ggsave(file.path(cp_dir, paste0(stub,"_emap.pdf")),
                                         enrichplot::emapplot(erp, showCategory = 30), width=10, height=9), error=function(e) NULL)
      tryCatch(ggsave(file.path(cp_dir, paste0(stub,"_cnet.pdf")),
                      enrichplot::cnetplot(er, showCategory = 10), width=10, height=9), error=function(e) NULL)
    }
    run_ora <- function(genes_sym, stub) {          # genes_sym = gene SYMBOLS
      genes_sym <- unique(genes_sym[!is.na(genes_sym) & genes_sym != ""])
      if (length(genes_sym) < MING) { cat(sprintf("  ORA %s: %d genes (<%d) skipped\n", stub, length(genes_sym), MING)); return(invisible()) }
      ez <- sym2entrez(genes_sym); if (length(ez) < MING) { cat(sprintf("  ORA %s: <%d mapped\n", stub, MING)); return(invisible()) }
      write_ora <- function(obj, db) {               # always writes a file for db
        f <- file.path(cp_dir, paste0(stub, "_", db, ".csv"))
        if (is.null(obj) || nrow(as.data.frame(obj)) == 0) {
          readr::write_csv(tibble(note = sprintf("no %s enrichment for %s", db, stub)), f)
          cat(sprintf("    %s: empty\n", db)); return(invisible()) }
        d <- as.data.frame(obj); d$FDR_pass <- d$p.adjust < FDRc
        readr::write_csv(d, f); cat(sprintf("    %s: %d terms, %d FDR_pass\n", db, nrow(d), sum(d$FDR_pass, na.rm=TRUE)))
        save_plots(obj, paste0(stub, "_", db))       # plots only for non-empty
      }
      go <- tryCatch(enrichGO(ez, org.Hs.eg.db, ont="BP", pvalueCutoff=NP, qvalueCutoff=1, readable=TRUE), error=function(e) NULL)
      write_ora(go, "GO_BP")
      re <- tryCatch(ReactomePA::enrichPathway(ez, pvalueCutoff=NP, qvalueCutoff=1, readable=TRUE), error=function(e) NULL)
      write_ora(re, "Reactome")
      kg <- tryCatch(enrichKEGG(ez, pvalueCutoff=NP, qvalueCutoff=1), error=function(e) { cat("    KEGG (online) failed\n"); NULL })
      if (!is.null(kg)) kg <- tryCatch(setReadable(kg, org.Hs.eg.db, "ENTREZID"), error=function(e) kg)
      write_ora(kg, "KEGG")
      cat(sprintf("  ORA %s: done (%d genes)\n", stub, length(genes_sym)))
    }
    run_gsea <- function(tt, stub) {                # tt = limma table (rownames PG)
      rk <- tt$logFC; names(rk) <- pg_to_label(rownames(tt))
      rk <- rk[!is.na(names(rk)) & names(rk) != ""]; rk <- sort(rk, decreasing = TRUE)
      ez_map <- tryCatch(bitr(names(rk), "SYMBOL","ENTREZID", org.Hs.eg.db), error=function(e) NULL)
      if (is.null(ez_map)) { cat(sprintf("  GSEA %s: no ENTREZ map\n", stub)); return(invisible()) }
      rk2 <- rk[ez_map$SYMBOL]; names(rk2) <- ez_map$ENTREZID
      rk2 <- sort(rk2[!duplicated(names(rk2))], decreasing=TRUE)
      if (length(rk2) < 10) { cat(sprintf("  GSEA %s: <10 ranked genes\n", stub)); return(invisible()) }
      # pvalueCutoff=1 -> return the FULL table; FDR_pass flags significant rows.
      write_gse <- function(obj, db) {
        f <- file.path(cp_dir, paste0(stub, "_GSEA_", db, ".csv"))
        if (is.null(obj) || nrow(as.data.frame(obj)) == 0) {
          readr::write_csv(tibble(note = sprintf("no %s gene sets returned for %s", db, stub)), f)
          cat(sprintf("    %s: empty\n", db)); return(invisible()) }
        d <- as.data.frame(obj); d$FDR_pass <- d$p.adjust < FDRc
        readr::write_csv(d, f)
        n_fdr <- sum(d$FDR_pass, na.rm = TRUE)
        cat(sprintf("    %s: %d sets, %d FDR_pass\n", db, nrow(d), n_fdr))
        if (nrow(d) > 0) tryCatch(ggsave(file.path(cp_dir, paste0(stub,"_GSEA_",db,"_dot.pdf")),
                                         enrichplot::dotplot(obj, showCategory = 20) + ggtitle(paste(stub, db)),
                                         width=9, height=8), error=function(e) NULL)
      }
      gg <- tryCatch(gseGO(rk2, OrgDb=org.Hs.eg.db, ont="BP", pvalueCutoff=1, verbose=FALSE), error=function(e) NULL)
      if (!is.null(gg)) gg <- tryCatch(setReadable(gg, org.Hs.eg.db, "ENTREZID"), error=function(e) gg)
      write_gse(gg, "GO")
      gr <- tryCatch(ReactomePA::gsePathway(rk2, pvalueCutoff=1, verbose=FALSE), error=function(e) NULL)
      if (!is.null(gr)) gr <- tryCatch(setReadable(gr, org.Hs.eg.db, "ENTREZID"), error=function(e) gr)
      write_gse(gr, "Reactome")
      gk <- tryCatch(gseKEGG(rk2, organism="hsa", pvalueCutoff=1, verbose=FALSE), error=function(e) { cat("    KEGG (online) failed\n"); NULL })
      if (!is.null(gk)) gk <- tryCatch(setReadable(gk, org.Hs.eg.db, "ENTREZID"), error=function(e) gk)
      write_gse(gk, "KEGG")
      cat(sprintf("  GSEA %s: done\n", stub))
    }
    
    rdc <- function(dir,f){ p<-file.path(dir,f); if(file.exists(p)){d<-as.data.frame(readr::read_csv(p,show_col_types=FALSE)); rownames(d)<-d$PG.ProteinGroups; d} else NULL }
    sig_syms <- function(tt){ if(is.null(tt)) return(character(0)); pg_syms(rownames(tt)[which(tt$P.Value < NP)]) }
    sidir <- file.path("results/proteomics","stage2_crystalline_silica")
    sodir <- file.path("results/proteomics","stage2_solvents")
    cedir <- file.path("results/proteomics","coexposure_silica_solvent")
    
    # ---- (a) CONTRAST gene sets (nominal), deduped shared disease contrast ----
    contrast_sets <- list(
      global_expInSSc   = res[["SSc_high_vs_SSc_unexp"]],
      global_WDSvsCTRL  = res[["WDS_high_vs_CTRL"]],
      disease_unexpVsCTRL = res[["SSc_unexp_vs_CTRL"]],       # shared, run once
      silica_expInSSc   = rdc(sidir,"limma_exp_in_SSc.csv"),
      silica_workerVsCTRL = rdc(sidir,"limma_worker_exp_vs_CTRL.csv"),
      solvent_expInSSc  = rdc(sodir,"limma_exp_in_SSc.csv"),
      solvent_workerVsCTRL = rdc(sodir,"limma_worker_exp_vs_CTRL.csv"),
      coexp_bothVsNeither = rdc(cedir,"limma_both_vs_neither.csv"))
    for (nm in names(contrast_sets)) {
      tt <- contrast_sets[[nm]]; if (is.null(tt)) next
      run_ora(sig_syms(tt), paste0("contrast_", nm))
      run_gsea(tt, paste0("contrast_", nm))
    }
    
    # ---- (b) BIPLOT categories (from biplot_<tag>.csv, category column) ----
    for (tag in c("global","silica","solvent","coexposure")) {
      bp <- file.path("results/proteomics", paste0("biplot_", tag, ".csv"))
      if (!file.exists(bp)) next
      b <- readr::read_csv(bp, show_col_types = FALSE)
      for (ct in setdiff(unique(b$category), "ns")) {
        gs <- b$gene[b$category == ct]
        run_ora(gs, paste0("biplot_", tag, "_", gsub("[^A-Za-z0-9]+","_", ct)))
      }
    }
    # ---- (c) INTERACTION GSEA: rank ALL proteins by the factorial disease x
    # exposure-dose interaction coefficient. Full-list GSEA that isolates the
    # interaction signal (the correct way to ask "GSEA on the interaction"),
    # rather than GSEA on a pre-filtered exclusive gene list.
    int_tab <- tryCatch(topTable(fit_fac, coef = marg_coefs[["disease_x_exposure"]],
                                 number = Inf, sort.by = "none"), error = function(e) NULL)
    if (!is.null(int_tab) && "logFC" %in% names(int_tab)) {
      run_gsea(int_tab, "interaction_disease_x_exposure")
    } else cat("interaction GSEA: factorial interaction coef unavailable, skipped\n")
    
    cat("clusterProfiler module complete ->", cp_dir, "\n")
  }
}
