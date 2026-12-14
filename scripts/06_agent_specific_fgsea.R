# =============================================================================
# 06  STAGE 1 - agent-specific fgsea across four collections (GO:BP / KEGG /
#     Reactome / Hallmark) for each agent x axis
# -----------------------------------------------------------------------------
# Manuscript: 2.4.3 (feeds the pathway shift matrix).
# Inputs    : in-memory pg2gene + the per-agent limma CSVs from 04.
# Outputs   : results/proteomics/fgsea_agent_specific/<agent>/
#               fgsea_<agent>_<axis>_<db>.csv
#             (each row carries members_measured / size_measured, used by the
#              shift-matrix scripts to compute Set A/B membership fractions).
# Run       : part of the stage-1 session (after 04). Consumed by 10_pathway_shift_matrix.
# =============================================================================

# =============================================================================
# AGENT-SPECIFIC fgsea across FOUR collections (GO:BP, KEGG, Reactome, Hallmark)
# Side output: for each agent setting (silica, solvent, co-exposure) and each of
# the three axes (disease, worker, exposure), runs fgsea separately on each
# collection. Reads the Track-2 per-agent limma CSVs; ranks genes by the limma
# t-statistic; writes one CSV per (agent, axis, collection). Isolated from the
# primary pathway analysis; does not alter existing outputs.
# =============================================================================
{
  if (!requireNamespace("fgsea", quietly = TRUE) ||
      !requireNamespace("msigdbr", quietly = TRUE)) {
    cat("\nagent-specific fgsea skipped: fgsea/msigdbr not available\n")
  } else {
    suppressPackageStartupMessages({ library(fgsea); library(msigdbr) })
    sp   <- GSA_PARAMS$species
    rk   <- GSA_PARAMS$rank_metric
    o_root <- file.path("results/proteomics", "fgsea_agent_specific")
    dir.create(o_root, showWarnings = FALSE, recursive = TRUE)
    
    # ---- build the four collections (robust to msigdbr arg-name changes) ----
    mdf <- function(coll, sub = NULL) {
      out <- tryCatch(
        if (is.null(sub)) msigdbr(species = sp, collection = coll)
        else msigdbr(species = sp, collection = coll, subcollection = sub),
        error = function(e) tryCatch(
          if (is.null(sub)) msigdbr(species = sp, category = coll)
          else msigdbr(species = sp, category = coll, subcategory = sub),
          error = function(e2) NULL))
      out
    }
    to_list <- function(df) {
      if (is.null(df) || !nrow(df)) return(NULL)
      gs <- intersect(c("gs_name"), names(df))[1]
      sym <- intersect(c("gene_symbol","gene_symbol.x"), names(df))[1]
      if (is.na(gs) || is.na(sym)) return(NULL)
      split(df[[sym]], df[[gs]])
    }
    # KEGG in current MSigDB is under C2:CP:KEGG_MEDICUS (legacy CP:KEGG removed);
    # try MEDICUS, then LEGACY, then plain CP:KEGG for older msigdbr.
    kegg_df <- mdf("C2","CP:KEGG_MEDICUS")
    if (is.null(kegg_df) || !nrow(kegg_df)) kegg_df <- mdf("C2","CP:KEGG_LEGACY")
    if (is.null(kegg_df) || !nrow(kegg_df)) kegg_df <- mdf("C2","CP:KEGG")
    
    colls <- list(
      GO_BP    = to_list(mdf("C5","GO:BP")),
      KEGG     = to_list(kegg_df),
      Reactome = to_list(mdf("C2","CP:REACTOME")),
      Hallmark = to_list(mdf("H"))
    )
    for (nm in names(colls))
      cat(sprintf("  collection %-9s: %s\n", nm,
                  if (is.null(colls[[nm]])) "UNAVAILABLE" else paste0(length(colls[[nm]]), " sets")))
    
    # ---- agent -> axis -> limma CSV path ----
    si <- file.path("results/proteomics","stage2_crystalline_silica")
    so <- file.path("results/proteomics","stage2_solvents")
    ce <- file.path("results/proteomics","coexposure_silica_solvent")
    axis_files <- list(
      silica = list(
        disease  = file.path(si,"limma_disease_in_unexp.csv"),
        worker   = file.path(si,"limma_worker_exp_vs_CTRL.csv"),
        exposure = file.path(si,"limma_exp_in_SSc.csv")),
      solvent = list(
        disease  = file.path(so,"limma_disease_in_unexp.csv"),
        worker   = file.path(so,"limma_worker_exp_vs_CTRL.csv"),
        exposure = file.path(so,"limma_exp_in_SSc.csv")),
      coexposure = list(
        # disease axis shared (silica file); worker axes are the two single-agent
        # worker contrasts; exposure axis is the genuine both-vs-neither contrast
        disease        = file.path(si,"limma_disease_in_unexp.csv"),
        worker_silica  = file.path(si,"limma_worker_exp_vs_CTRL.csv"),
        worker_solvent = file.path(so,"limma_worker_exp_vs_CTRL.csv"),
        exposure       = file.path(ce,"limma_both_vs_neither.csv"))
    )
    
    # rank builder from a limma CSV (t-statistic, one row per gene by |t|).
    # Uses the SAME PG->gene mapping and Ig handling as Track-2: it joins the
    # limma table to pg2gene (built at section 2 with lead_gene() and the
    # filter_ig Ig filter already applied), so the ranked universe here is
    # identical to Track-2's. Any pre-existing "gene" column in the limma file
    # is ignored in favour of the pg2gene join, to guarantee the match.
    ranks_from <- function(path) {
      if (!file.exists(path)) return(NULL)
      d <- tryCatch(readr::read_csv(path, show_col_types = FALSE), error = function(e) NULL)
      if (is.null(d) || !nrow(d)) return(NULL)
      if (!("PG.ProteinGroups" %in% names(d)) || !(rk %in% names(d))) return(NULL)
      d <- d %>%
        dplyr::select(PG.ProteinGroups, dplyr::all_of(rk)) %>%
        inner_join(pg2gene, by = "PG.ProteinGroups")
      d <- d[!is.na(d$gene) & d$gene != "" & is.finite(d[[rk]]), c("gene", rk)]
      if (!nrow(d)) return(NULL)
      d <- d[order(-abs(d[[rk]])), ]
      d <- d[!duplicated(d$gene), ]
      v <- d[[rk]]; names(v) <- d$gene
      sort(v, decreasing = TRUE)
    }
    
    run_one <- function(ranks, gset) {
      if (is.null(ranks) || is.null(gset)) return(NULL)
      tryCatch(
        as_tibble(fgsea(pathways = gset, stats = ranks,
                        minSize = GSA_PARAMS$fgsea_min_size,
                        maxSize = GSA_PARAMS$fgsea_max_size,
                        eps = GSA_PARAMS$fgsea_eps,
                        BPPARAM = BiocParallel::SerialParam())) %>% arrange(padj),
        error = function(e) NULL)
    }
    
    n_written <- 0
    for (agent in names(axis_files)) {
      a_dir <- file.path(o_root, agent); dir.create(a_dir, showWarnings = FALSE, recursive = TRUE)
      for (axis in names(axis_files[[agent]])) {
        ranks <- ranks_from(axis_files[[agent]][[axis]])
        if (is.null(ranks)) { cat(sprintf("  [%s/%s] limma missing or unrankable, skipped\n", agent, axis)); next }
        for (cnm in names(colls)) {
          fg <- run_one(ranks, colls[[cnm]])
          outp <- file.path(a_dir, sprintf("fgsea_%s_%s_%s.csv", agent, axis, cnm))
          if (is.null(fg) || !nrow(fg)) {
            readr::write_csv(tibble(pathway=character(0), note=sprintf("no result (%s)", cnm)), outp)
          } else {
            # measured universe for this agent/axis = the ranked genes fgsea scored.
            # members_measured = each pathway's genes present in that universe
            # (pathway INTERSECT names(ranks)); size_measured = its length and
            # should match fgsea's own `size`. Lets downstream scripts compute
            # Set A / Set B membership fractions without reloading gene sets.
            univ_aa <- names(ranks)
            gset_cn <- colls[[cnm]]
            fg %>% mutate(agent=agent, axis=axis, collection=cnm,
                          leadingEdge = map_chr(leadingEdge, ~ paste(.x, collapse=";")),
                          members_measured = map_chr(pathway, ~ paste(
                            intersect(gset_cn[[.x]], univ_aa), collapse=";")),
                          size_measured = map_int(pathway, ~ length(
                            intersect(gset_cn[[.x]], univ_aa)))) %>%
              readr::write_csv(outp)
            n_written <- n_written + 1
            cat(sprintf("  [%s/%s/%s] %d FDR<%.2f of %d\n", agent, axis, cnm,
                        sum(fg$padj < GSA_PARAMS$fdr_threshold, na.rm=TRUE),
                        GSA_PARAMS$fdr_threshold, nrow(fg)))
          }
        }
      }
    }
    cat(sprintf("\nagent-specific fgsea: wrote %d non-empty result files to %s\n", n_written, o_root))
  }
}
