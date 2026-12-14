# ============================================================================
# ora_candidates.R
# Standalone over-representation analysis (ORA) for curated candidate protein
# lists from the EXPOSIM/SSc plasma proteomics pipeline.
#
# Runs THREE exposure files independently - silica, solvents, coexposure -
# each to its own output subfolder. No pooling, no cross-file dedup.
#
# WHAT THIS IS. ORA (not GSEA) on hand-curated gene lists across GO-BP,
# Reactome, and KEGG. GSEA is wrong here - it needs a ranked full proteome,
# and these are short curated lists.
#
# INTERPRETIVE CAVEATS (read before trusting any output):
# - These are candidates for ex vivo AOP validation, NOT confirmed mediators.
#   The design is cross-sectional prevalent-case and cannot support causal
#   claims. Everything here is "consistent with mediation," nothing more.
# - ORA is direction-blind. It sees set membership only, never logFC or
#   concordance. A pathway can light up powered by direction-discordant genes.
#   That is why this script stratifies each file by sign concordance BEFORE
#   running ORA (tiers below) - so you can see whether an enriched pathway
#   survives when you keep only genes whose exposure and disease directions
#   agree.
# - Empty ORA on a small list means the genes do not over-represent a pathway.
#   It does NOT mean there is no biological signal. The always-write behaviour
#   lets you tell "database returned nothing" apart from "not run."
# - axis_relevance tags pathways by NAME pattern only, with no regard to
#   significance. An onset-mechanistic tag on an FDR-failing row is a string
#   match, not a finding. Read it alongside FDR_pass, never instead of it.
# - Prioritise onset-mechanistic pathways (inflammasome, IL-1, oxidative
#   stress, TGF-beta/fibrosis, endothelial/vascular, type I IFN) over
#   disease-endpoint pathways (complement, humoral/Ig). Onset biology is the
#   AOP-relevant part; endpoint biology mostly marks established disease.
#
# REDUNDANCY COLLAPSE (added):
# - Reactome's nested hierarchy and KEGG can render one signal as several
#   parent/child/sibling terms sharing near-identical genes. Terms are grouped
#   by gene-set Jaccard similarity (JACCARD_CUTOFF) into clusters; the lowest
#   p.adjust term is the representative. Collapse is NON-DESTRUCTIVE: every term
#   is retained as its own row with cluster_id and representative_ID columns, so
#   members remain under their representative rather than disappearing. Dotplots
#   are drawn from representatives only, so the figure matches the collapsed
#   term count while the full grouped table stays in the record.
# - GO-BP is collapsed with clusterProfiler::simplify() (semantic similarity on
#   the GO DAG), which is DESTRUCTIVE: redundant members are dropped, only
#   representatives kept. This asymmetry is accepted because GO-BP is
#   appendix-only. Reactome (main text) and KEGG retain-and-group.
#
# CONCORDANCE TIERS (mediation-strength stratification, mutually exclusive):
#   Tier 1 (strongest): exp_dis == TRUE AND wrk_dis == TRUE
#   Tier 2 (next)     : wrk_dis == TRUE AND exp_dis == FALSE
#   Tier 3 (third)    : exp_dis == TRUE AND wrk_dis == FALSE
#   Genes with both FALSE are direction-discordant and dropped from the tier
#   runs. They still appear in the "all" baseline. Tiers are exclusive: a
#   both-TRUE gene lands only in Tier 1.
#
# Per file, ORA runs over four sets (all, tier1, tier2, tier3) x three
# databases. Every combination always writes a CSV, empty or not. A per-gene
# companion report per file carries exposure_specific, specificity, and
# mediator_priority so you can cross-read pathway axis_relevance against
# protein-level specificity and shared-vs-specific status.
# ============================================================================

# ---------------------------------------------------------------------------
# USER SETTINGS - edit these.
# ---------------------------------------------------------------------------
input_files <- c(
  silica_setA     = "results/sets/silica/setA_mediator_plus_workeronly_silica.csv",
  silica_setB     = "results/sets/silica/setB_disease_only_silica.csv",
  solvent_setA    = "results/sets/solvent/setA_mediator_plus_workeronly_solvent.csv",
  solvent_setB    = "results/sets/solvent/setB_disease_only_solvent.csv",
  coexposure_setA = "results/sets/coexposure/setA_mediator_plus_workeronly_coexposure.csv",
  coexposure_setB = "results/sets/coexposure/setB_disease_only_coexposure.csv"
)
output_root <- "results/ora"

SET_MODE <- TRUE

FILTER_dose_responsive_only <- FALSE
FILTER_drop_platelet_qc     <- FALSE

MIN_GENES_PER_SET <- 8
FDR_CUTOFF        <- 0.25

# Redundancy collapse settings.
JACCARD_CUTOFF       <- 0.5   # Reactome/KEGG grouping; rep = lowest p.adjust
GOBP_SIMPLIFY_CUTOFF <- 0.7   # GO-BP simplify() semantic cutoff

# Immunoglobulin filter. Applied to the candidate gene lists BEFORE mapping and
# enrichment, so the ORA is consistent with the Ig-filtered fgsea/shift-matrix
# universe. Same pattern as the stage-1 pipeline (GSA_PARAMS$ig_pattern): removes
# variable AND constant Ig regions plus JCHAIN. Set FILTER_IG <- FALSE to keep them.
FILTER_IG  <- TRUE
IG_PATTERN <- "^IG[HKL][VDJC]|^IGH[ADEGM]$|^IGKC$|^IGLC[0-9]*$|^JCHAIN$"

COL_gene      <- "gene"
COL_exp_dis   <- "sign_concordant_exp_dis"
COL_wrk_dis   <- "sign_concordant_wrk_dis"
COL_dose_resp <- "dose_responsive"
COL_platelet  <- "platelet_cytoskeletal_QC"
COL_priority  <- "mediator_priority"
COL_specific  <- "specificity"
COL_expspec   <- "exposure_specific"
COL_fullname  <- "full_name"

# ---------------------------------------------------------------------------
# PACKAGES
# ---------------------------------------------------------------------------
required_pkgs <- c("clusterProfiler", "ReactomePA", "org.Hs.eg.db",
                   "enrichplot", "DOSE", "readxl", "patchwork")
missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                      logical(1), quietly = TRUE)]
if (length(missing_pkgs) > 0) {
  stop("Missing packages. Install with:\n",
       "  if (!requireNamespace(\"BiocManager\", quietly = TRUE)) ",
       "install.packages(\"BiocManager\")\n",
       "  BiocManager::install(c(",
       paste(sprintf("\"%s\"", missing_pkgs), collapse = ", "), "))",
       call. = FALSE)
}

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(ReactomePA)
  library(org.Hs.eg.db)
  library(enrichplot)
  library(DOSE)
  library(readxl)
  library(ggplot2)
  library(patchwork)
})

read_candidates <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls")) {
    as.data.frame(readxl::read_excel(path), stringsAsFactors = FALSE,
                  check.names = FALSE)
  } else if (ext %in% c("csv")) {
    read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    stop("Unsupported file type: ", path, call. = FALSE)
  }
}

dir.create(output_root, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# axis_relevance pattern matcher.
# ---------------------------------------------------------------------------
ONSET_PATTERNS <- paste(
  "inflammasome", "nlrp3", "interleukin-1", "il-1", "il1",
  "oxidative", "reactive oxygen", "\\bros\\b",
  "tgf-?beta", "transforming growth factor", "fibrosis", "fibrotic",
  "endotheli", "vascular", "angiogen",
  "type i interferon", "type 1 interferon", "interferon alpha",
  "interferon-alpha", "ifn-?alpha", "ifn type i",
  sep = "|")

ENDPOINT_PATTERNS <- paste(
  "complement",
  "humoral", "immunoglobulin", "\\bantibody\\b", "b cell receptor",
  sep = "|")

tag_axis_relevance <- function(descriptions) {
  d <- tolower(as.character(descriptions))
  onset    <- grepl(ONSET_PATTERNS, d, perl = TRUE)
  endpoint <- grepl(ENDPOINT_PATTERNS, d, perl = TRUE)
  out <- rep("other", length(d))
  out[endpoint] <- "disease-endpoint"
  out[onset]    <- "onset-mechanistic"
  out
}

# ---------------------------------------------------------------------------
# Helpers.
# ---------------------------------------------------------------------------
to_logical <- function(x) {
  if (is.logical(x)) return(x)
  xl <- tolower(trimws(as.character(x)))
  out <- rep(NA, length(xl))
  out[xl %in% c("true", "t", "1", "yes", "y")] <- TRUE
  out[xl %in% c("false", "f", "0", "no", "n")] <- FALSE
  as.logical(out)
}

safe_csv <- function(df, path) {
  tryCatch(write.csv(df, path, row.names = FALSE),
           error = function(e) message("  write failed: ", path, " - ",
                                       conditionMessage(e)))
}

empty_note <- function(db, note)
  data.frame(note = paste0(db, ": ", note), stringsAsFactors = FALSE)

tier_subset <- function(df, tier, has_exp, has_wrk) {
  if (tier == "all") return(df)
  if (!has_exp || !has_wrk) return(df[0, , drop = FALSE])
  e <- df[[COL_exp_dis]]; w <- df[[COL_wrk_dis]]
  e[is.na(e)] <- FALSE;   w[is.na(w)] <- FALSE
  idx <- switch(tier,
                tier1 =  e &  w,
                tier2 =  w & !e,
                tier3 =  e & !w,
                rep(FALSE, nrow(df)))
  df[idx, , drop = FALSE]
}

run_db <- function(db, entrez) {
  tryCatch({
    switch(db,
           "GO-BP" = enrichGO(gene = entrez, OrgDb = org.Hs.eg.db, ont = "BP",
                              keyType = "ENTREZID", pvalueCutoff = 1,
                              qvalueCutoff = 1, readable = TRUE),
           "Reactome" = enrichPathway(gene = entrez, organism = "human",
                                      pvalueCutoff = 1, qvalueCutoff = 1,
                                      readable = TRUE),
           "KEGG" = {
             k <- enrichKEGG(gene = entrez, organism = "hsa",
                             pvalueCutoff = 1, qvalueCutoff = 1)
             if (!is.null(k)) k <- setReadable(k, org.Hs.eg.db, "ENTREZID")
             k
           })
  }, error = function(e) {
    message("  ", db, " failed: ", conditionMessage(e)); NULL
  })
}

# ---------------------------------------------------------------------------
# Redundancy collapse. NON-DESTRUCTIVE Jaccard grouping for Reactome/KEGG.
# ---------------------------------------------------------------------------
jaccard_collapse <- function(df) {
  n <- nrow(df)
  df$cluster_id        <- seq_len(n)
  df$representative_ID <- df$ID
  df$is_representative  <- TRUE
  if (n < 2) return(df)
  
  gene_sets <- strsplit(as.character(df$geneID), "/", fixed = TRUE)
  gene_sets <- lapply(gene_sets, function(g) unique(g[nzchar(g)]))
  
  adj <- matrix(FALSE, n, n)
  for (i in seq_len(n - 1)) for (j in (i + 1):n) {
    a <- gene_sets[[i]]; b <- gene_sets[[j]]
    if (!length(a) || !length(b)) next
    jac <- length(intersect(a, b)) / length(union(a, b))
    if (jac >= JACCARD_CUTOFF) { adj[i, j] <- TRUE; adj[j, i] <- TRUE }
  }
  
  comp <- seq_len(n)
  repeat {
    changed <- FALSE
    for (i in seq_len(n)) {
      nb <- which(adj[i, ])
      if (length(nb)) {
        m <- min(comp[c(i, nb)])
        if (any(comp[c(i, nb)] != m)) { comp[c(i, nb)] <- m; changed <- TRUE }
      }
    }
    if (!changed) break
  }
  
  df$cluster_id <- comp
  for (cl in unique(comp)) {
    idx <- which(comp == cl)
    rep_i <- idx[which.min(df$p.adjust[idx])]
    df$representative_ID[idx] <- df$ID[rep_i]
    df$is_representative[idx] <- FALSE
    df$is_representative[rep_i] <- TRUE
  }
  
  ord <- order(df$p.adjust)
  newid <- setNames(integer(0), character(0)); ctr <- 0L
  for (k in ord) {
    cl <- as.character(df$cluster_id[k])
    if (is.na(newid[cl])) { ctr <- ctr + 1L; newid[cl] <- ctr }
  }
  df$cluster_id <- as.integer(newid[as.character(df$cluster_id)])
  df[order(df$cluster_id, !df$is_representative, df$p.adjust), , drop = FALSE]
}

format_result <- function(res, db) {
  if (is.null(res) || nrow(as.data.frame(res)) == 0) return(NULL)
  df <- as.data.frame(res)
  df$database       <- db
  df$FDR_pass       <- df$p.adjust < FDR_CUTOFF
  df$axis_relevance <- tag_axis_relevance(df$Description)
  
  if (db %in% c("Reactome", "KEGG")) {
    df <- jaccard_collapse(df)
  } else {
    df$cluster_id        <- seq_len(nrow(df))
    df$representative_ID <- df$ID
    df$is_representative  <- TRUE
  }
  
  front <- intersect(c("database", "ID", "Description", "axis_relevance",
                       "FDR_pass", "cluster_id", "representative_ID",
                       "is_representative", "pvalue", "p.adjust", "qvalue",
                       "GeneRatio", "BgRatio", "Count", "geneID"),
                     names(df))
  df[, c(front, setdiff(names(df), front)), drop = FALSE]
}

representatives_only <- function(res, fdf) {
  reps <- fdf$ID[fdf$is_representative]
  res@result <- res@result[res@result$ID %in% reps, , drop = FALSE]
  res
}

make_plots <- function(res, stem, fdf, plot_title = NULL) {
  res_plot <- tryCatch(representatives_only(res, fdf),
                       error = function(e) res)
  n <- nrow(as.data.frame(res_plot))
  if (n == 0) return(invisible(NULL))
  shown <- min(n, 15)
  ttl <- if (is.null(plot_title)) basename(stem) else plot_title
  tryCatch({
    pdf(paste0(stem, "_dotplot.pdf"), width = 9, height = 7)
    print(dotplot(res_plot, showCategory = shown) +
            ggtitle(ttl) +
            theme(axis.text.y = element_text(size = 7),
                  plot.title  = element_text(size = 11, face = "bold")))
    dev.off()
  }, error = function(e) { try(dev.off(), silent = TRUE)
    message("  dotplot failed: ", conditionMessage(e)) })
  if (n >= 2) tryCatch({
    res_sim <- pairwise_termsim(res_plot)
    pdf(paste0(stem, "_emapplot.pdf"), width = 9, height = 7)
    print(emapplot(res_sim, showCategory = shown) + ggtitle(ttl) +
            theme(plot.title = element_text(size = 11, face = "bold")))
    dev.off()
  }, error = function(e) { try(dev.off(), silent = TRUE)
    message("  emapplot failed: ", conditionMessage(e)) })
  tryCatch({
    pdf(paste0(stem, "_cnetplot.pdf"), width = 10, height = 8)
    print(cnetplot(res_plot, showCategory = min(n, 10)) + ggtitle(ttl) +
            theme(plot.title = element_text(size = 11, face = "bold")))
    dev.off()
  }, error = function(e) { try(dev.off(), silent = TRUE)
    message("  cnetplot failed: ", conditionMessage(e)) })
}

# cache for the setA-vs-setB Reactome composite (filled during process_file)
COMPOSITE_CACHE <- new.env(parent = emptyenv())

databases <- c("GO-BP", "Reactome", "KEGG")

# ---------------------------------------------------------------------------
# setA-vs-setB Reactome composite (real enrichResult objects, no recompute).
# One dotplot per set (representatives only), laid side by side with patchwork.
# Panels have independent term lists (setA and setB enrich different pathways),
# but share the colour scale so p.adjust is comparable across panels.
# ---------------------------------------------------------------------------
one_dotplot <- function(cache_entry, panel_title) {
  if (is.null(cache_entry)) return(NULL)
  res <- cache_entry$res; fdf <- cache_entry$fdf
  res_plot <- tryCatch(representatives_only(res, fdf), error = function(e) res)
  if (nrow(as.data.frame(res_plot)) == 0) return(NULL)
  shown <- min(nrow(as.data.frame(res_plot)), 15)
  tryCatch(
    dotplot(res_plot, showCategory = shown) +
      ggtitle(panel_title) +
      theme(axis.text.y = element_text(size = 7),
            plot.title  = element_text(size = 10, face = "bold")),
    error = function(e) { message("  composite panel failed: ",
                                  conditionMessage(e)); NULL })
}

build_composite <- function(agent, entry, out_dir) {
  pA <- one_dotplot(entry$setA, sprintf("%s Set A (candidate)", agent))
  pB <- one_dotplot(entry$setB, sprintf("%s Set B (disease-only)", agent))
  if (is.null(pA) && is.null(pB)) {
    message("  [", agent, "] composite: no FDR-passing Reactome terms in either set."); return(invisible(NULL))
  }
  # if one panel is empty, still emit the other with a note in its subtitle
  if (is.null(pA)) pA <- ggplot() + theme_void() +
    ggtitle(sprintf("%s Set A (candidate)", agent)) +
    labs(subtitle = "no enriched Reactome terms")
  if (is.null(pB)) pB <- ggplot() + theme_void() +
    ggtitle(sprintf("%s Set B (disease-only)", agent)) +
    labs(subtitle = "no enriched Reactome terms")
  comp <- pA + pB +
    plot_annotation(
      title = sprintf("%s - Reactome over-representation: Set A vs Set B", agent),
      subtitle = "representatives only (redundant terms grouped) | independent term lists per panel",
      theme = theme(plot.title = element_text(size = 12, face = "bold")))
  f <- file.path(out_dir, sprintf("composite_%s_Reactome_AvsB.pdf", agent))
  tryCatch({
    ggsave(f, comp, width = 15, height = 7, limitsize = FALSE)
    message("  [", agent, "] composite written: ", f)
  }, error = function(e) message("  [", agent, "] composite save failed: ",
                                 conditionMessage(e)))
  invisible(comp)
}

# ---------------------------------------------------------------------------
# Per-file processing.
# ---------------------------------------------------------------------------
process_file <- function(axis_label, path) {
  cat("\n############################################################\n")
  cat("## FILE: ", axis_label, "  (", path, ")\n", sep = "")
  cat("############################################################\n")
  
  if (!file.exists(path)) {
    message("  FILE NOT FOUND - skipping: ", path)
    return(NULL)
  }
  out_dir <- file.path(output_root, axis_label)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  cand <- read_candidates(path)
  if (!COL_gene %in% names(cand)) {
    message("  gene column '", COL_gene, "' absent - skipping. Columns: ",
            paste(names(cand), collapse = ", "))
    return(NULL)
  }
  
  has_exp  <- COL_exp_dis   %in% names(cand)
  has_wrk  <- COL_wrk_dis   %in% names(cand)
  has_dose <- COL_dose_resp %in% names(cand)
  has_plt  <- COL_platelet  %in% names(cand)
  
  if (has_exp)  cand[[COL_exp_dis]]   <- to_logical(cand[[COL_exp_dis]])
  if (has_wrk)  cand[[COL_wrk_dis]]   <- to_logical(cand[[COL_wrk_dis]])
  if (has_dose) cand[[COL_dose_resp]] <- to_logical(cand[[COL_dose_resp]])
  if (has_plt)  cand[[COL_platelet]]  <- to_logical(cand[[COL_platelet]])
  
  if (FILTER_dose_responsive_only && has_dose) {
    before <- nrow(cand)
    cand <- cand[!is.na(cand[[COL_dose_resp]]) & cand[[COL_dose_resp]], ,
                 drop = FALSE]
    message("  pre-filter dose_responsive: kept ", nrow(cand), " of ", before)
  }
  if (FILTER_drop_platelet_qc && has_plt) {
    before <- nrow(cand)
    cand <- cand[is.na(cand[[COL_platelet]]) | !cand[[COL_platelet]], ,
                 drop = FALSE]
    message("  pre-filter drop platelet QC: kept ", nrow(cand), " of ", before)
  }
  
  cand[[COL_gene]] <- trimws(as.character(cand[[COL_gene]]))
  cand <- cand[!is.na(cand[[COL_gene]]) & nzchar(cand[[COL_gene]]), ,
               drop = FALSE]
  
  # Remove immunoglobulin genes BEFORE any mapping/enrichment, so the ORA runs
  # on the same Ig-filtered gene space as the fgsea/shift-matrix analysis.
  if (FILTER_IG) {
    n_ig <- sum(grepl(IG_PATTERN, cand[[COL_gene]]))
    if (n_ig > 0) {
      cand <- cand[!grepl(IG_PATTERN, cand[[COL_gene]]), , drop = FALSE]
      message(sprintf("  Ig filter: removed %d immunoglobulin gene(s)", n_ig))
    }
  }
  
  carry <- intersect(c(COL_gene, COL_fullname, COL_expspec, COL_specific,
                       COL_priority, COL_exp_dis, COL_wrk_dis,
                       "disease_logFC", "exposure_logFC", "worker_logFC",
                       COL_dose_resp, "fdr_tier"),
                     names(cand))
  gene_report <- cand[!duplicated(cand[[COL_gene]]), carry, drop = FALSE]
  if (COL_priority %in% names(gene_report))
    gene_report <- gene_report[order(-gene_report[[COL_priority]]), ,
                               drop = FALSE]
  safe_csv(gene_report, file.path(out_dir, "gene_report.csv"))
  
  conc_usable <- has_exp && has_wrk &&
    any(!is.na(cand[[COL_exp_dis]])) && any(!is.na(cand[[COL_wrk_dis]]))
  tiers <- if (conc_usable)
    c("all", "tier1", "tier2", "tier3") else "all"
  if (!conc_usable)
    message("  no usable concordance (set has none / all NA) - 'all' only.")
  
  summary_rows <- list()
  
  for (tier in tiers) {
    sub <- tier_subset(cand, tier, has_exp, has_wrk)
    genes_in <- unique(sub[[COL_gene]])
    cat("\n=== ", axis_label, " / ", tier, " ===\n", sep = "")
    cat("  input genes: ", length(genes_in), "\n", sep = "")
    
    mapped <- tryCatch(
      bitr(genes_in, "SYMBOL", "ENTREZID", org.Hs.eg.db),
      error = function(e) { message("  bitr failed: ",
                                    conditionMessage(e)); NULL })
    entrez <- if (!is.null(mapped)) unique(mapped$ENTREZID) else character(0)
    n_mapped  <- length(entrez)
    n_dropped <- if (is.null(mapped)) length(genes_in) else
      length(genes_in) - length(unique(mapped$SYMBOL[!is.na(mapped$SYMBOL)]))
    cat("  mapped: ", n_mapped, "  dropped: ", n_dropped, "\n", sep = "")
    
    too_small <- n_mapped < MIN_GENES_PER_SET
    if (too_small)
      cat("  SKIP enrichment: <", MIN_GENES_PER_SET,
          " mapped genes. Empty-note CSVs still written.\n", sep = "")
    
    for (db in databases) {
      stem <- file.path(out_dir, paste0(tier, "_",
                                        gsub("[^A-Za-z0-9]", "", db)))
      csv_path <- paste0(stem, ".csv")
      
      if (too_small) {
        safe_csv(empty_note(db, paste0("skipped - only ", n_mapped,
                                       " mapped genes (min ", MIN_GENES_PER_SET, ")")), csv_path)
        summary_rows[[length(summary_rows) + 1]] <- data.frame(
          axis = axis_label, tier = tier, database = db,
          n_input = length(genes_in), n_mapped = n_mapped,
          n_dropped = n_dropped, n_terms = 0L, n_clusters = 0L,
          n_fdr_pass = 0L, n_fdr_pass_rep = 0L,
          status = "skipped_small", stringsAsFactors = FALSE)
        next
      }
      
      res <- run_db(db, entrez)
      
      if (db == "GO-BP" && !is.null(res) &&
          nrow(as.data.frame(res)) >= 2) {
        res <- tryCatch(
          clusterProfiler::simplify(res, cutoff = GOBP_SIMPLIFY_CUTOFF,
                                    by = "p.adjust", select_fun = min),
          error = function(e) { message("  GO-BP simplify failed: ",
                                        conditionMessage(e)); res })
      }
      
      fdf <- format_result(res, db)
      
      if (is.null(fdf)) {
        note <- if (is.null(res))
          "not run (call failed - e.g. offline KEGG)" else
            "returned no enriched terms"
        safe_csv(empty_note(db, note), csv_path)
        summary_rows[[length(summary_rows) + 1]] <- data.frame(
          axis = axis_label, tier = tier, database = db,
          n_input = length(genes_in), n_mapped = n_mapped,
          n_dropped = n_dropped, n_terms = 0L, n_clusters = 0L,
          n_fdr_pass = 0L, n_fdr_pass_rep = 0L,
          status = if (is.null(res)) "call_failed" else "empty",
          stringsAsFactors = FALSE)
        cat("  ", db, ": 0 terms\n", sep = "")
      } else {
        safe_csv(fdf, csv_path)
        rep_df <- fdf[fdf$is_representative, , drop = FALSE]
        safe_csv(rep_df, paste0(stem, "_representatives.csv"))
        
        n_terms    <- nrow(fdf)
        n_clust    <- length(unique(fdf$cluster_id))
        n_pass     <- sum(fdf$FDR_pass, na.rm = TRUE)
        n_pass_rep <- sum(rep_df$FDR_pass, na.rm = TRUE)
        plot_title <- sprintf("%s - %s (%s)  |  FDR < %.2g",
                              axis_label, db, tier, FDR_CUTOFF)
        if (n_pass_rep > 0) make_plots(res, stem, fdf, plot_title)
        # cache the Reactome / all-tier result for the setA-vs-setB composite
        # built after the main loop (real enrichResult objects, no recompute).
        # axis_label is like "silica_setA" -> split into agent + arm.
        if (db == "Reactome" && tier == "all") {
          m <- regmatches(axis_label, regexec("^(.*)_(setA|setB)$", axis_label))[[1]]
          if (length(m) == 3) {
            agent <- m[2]; arm <- m[3]
            if (is.null(COMPOSITE_CACHE[[agent]]))
              COMPOSITE_CACHE[[agent]] <- list()
            entry <- COMPOSITE_CACHE[[agent]]
            entry[[arm]] <- list(res = res, fdf = fdf)
            COMPOSITE_CACHE[[agent]] <- entry
          }
        }
        summary_rows[[length(summary_rows) + 1]] <- data.frame(
          axis = axis_label, tier = tier, database = db,
          n_input = length(genes_in), n_mapped = n_mapped,
          n_dropped = n_dropped, n_terms = n_terms, n_clusters = n_clust,
          n_fdr_pass = n_pass, n_fdr_pass_rep = n_pass_rep,
          status = "ok", stringsAsFactors = FALSE)
        cat("  ", db, ": ", n_terms, " terms in ", n_clust,
            " clusters, ", n_pass, " pass FDR (", n_pass_rep,
            " representatives)\n", sep = "")
      }
    }
  }
  
  summary_df <- do.call(rbind, summary_rows)
  safe_csv(summary_df, file.path(out_dir, "run_summary.csv"))
  cat("\n---- ", axis_label, " summary ----\n", sep = "")
  print(summary_df, row.names = FALSE)
  summary_df
}

# ---------------------------------------------------------------------------
# Run all files.
# ---------------------------------------------------------------------------
all_summaries <- list()
for (i in seq_along(input_files))
  all_summaries[[names(input_files)[i]]] <-
  process_file(names(input_files)[i], input_files[[i]])

combined <- do.call(rbind, all_summaries)
if (!is.null(combined))
  safe_csv(combined, file.path(output_root, "run_summary_combined.csv"))

# ---------------------------------------------------------------------------
# setA-vs-setB Reactome composites, one per agent, from the cached objects.
# Written to each agent's setA output folder.
# ---------------------------------------------------------------------------
cat("\n---- building Set A vs Set B Reactome composites ----\n")
for (agent in ls(COMPOSITE_CACHE)) {
  entry <- COMPOSITE_CACHE[[agent]]
  # write into the agent's setA folder if it exists, else the output root
  cand_dir <- file.path(output_root, paste0(agent, "_setA"))
  out_dir  <- if (dir.exists(cand_dir)) cand_dir else output_root
  build_composite(agent, entry, out_dir)
}

cat("\n================ ALL FILES DONE ================\n")
if (!is.null(combined)) print(combined, row.names = FALSE)
cat("\nOutputs under: ", output_root, "/<set>/\n", sep = "")
cat("Per db per tier: <tier>_<db>.csv (full grouped, all terms + cluster cols)\n")
cat("                 <tier>_<db>_representatives.csv (one row per cluster)\n")
cat("Reactome/KEGG: non-destructive Jaccard grouping (members kept under a rep).\n")
cat("GO-BP: destructive simplify() (members dropped) - appendix only.\n")
cat("Dotplots drawn from representatives only, so figure matches collapsed count.\n")
cat("axis_relevance is a NAME match, not significance. Read with FDR_pass.\n")