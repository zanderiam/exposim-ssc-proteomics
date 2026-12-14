# ============================================================================
# pathway_shift_matrix.R
# Pathway-level "shift" matrix from fgsea results: compare enriched pathways
# across the WORKER (exposed vs control) and DISEASE (SSc vs control) contrasts.
#
# Each row = a pathway; two columns = worker, disease. Each cell encodes:
#   - fill colour = NES (direction + strength; red = up / +NES, blue = down)
#   - border      = significance tier (solid q<0.05, dashed q<0.25, none = ns)
#   - a bar / number = gene ratio = leadingEdge size / pathway size
#
# Rows included if q(padj) < Q_ROW in worker OR disease, sorted to surface
# pathways that are significant in both and intensify worker -> disease.
#
# INPUT: fgsea CSVs with columns:
#   pathway, pval, padj, log2err, ES, NES, size, leadingEdge, agent, axis, collection
# leadingEdge is a ';'-separated gene list.
#
# Run per exposure by pointing WORKER_FILES / DISEASE_FILES at that agent's files.
# ============================================================================

suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr); library(ggplot2)
})

# ---------------------------------------------------------------------------
# USER SETTINGS
# ---------------------------------------------------------------------------
# Run for all three exposures. Filenames are assumed to follow the pattern
#   fgsea_<agent>_<axis>_<db>.csv   e.g. fgsea_solvent_worker_Reactome.csv
# If any agent's files are missing, that agent is skipped with a message.
AGENTS      <- c("silica", "solvent", "coexposure")
DATABASES   <- c("Hallmark", "KEGG", "Reactome", "GO_BP")
FGSEA_DIR   <- "results/proteomics/fgsea_agent_specific"  # per-agent fgsea dir (from 06)

# builds the DB_FILES list for a given agent from the naming pattern above
db_files_for <- function(agent) {
  setNames(lapply(DATABASES, function(db) {
    c(worker  = file.path(FGSEA_DIR, agent, sprintf("fgsea_%s_worker_%s.csv",  agent, db)),
      disease = file.path(FGSEA_DIR, agent, sprintf("fgsea_%s_disease_%s.csv", agent, db)))
  }), DATABASES)
}

Q_ROW    <- 0.25    # worker-axis significance threshold (q_worker)
Q_STRONG <- 0.05    # strong-significance tier
TOP_N    <- 20      # worker-ranked FLOOR: always show at least the top TOP_N
# worker pathways; show more if more pass q_worker < Q_ROW
MAX_ROWS <- 60      # hard safety cap on total rows (kept well above TOP_N)
NES_CAP  <- 2.5     # colour scale saturates at |NES| = this
OUT_ROOT <- "results/pathway_matrix"   # one subfolder per agent is created inside

# Redundancy grouping. A collection's nested hierarchy (Reactome) or overlapping
# terms (KEGG, GO-BP) can render one signal as several near-identical rows.
# Pathways are grouped by leading-edge gene overlap and each cluster is reduced
# to a single representative ROW in the figure; grouping is NON-DESTRUCTIVE -
# every pathway is kept in the output CSV with cluster_id / representative_ID /
# is_representative columns, and the figure annotates each representative with
# its member count (e.g. "MAPK signaling (+7)") so a grouped row is visible as
# such. Similarity uses each pathway's OWN leading edge: the union of worker and
# disease LE where both are significant, otherwise the LE of whichever axis it
# is significant on. This collapses redundancy on BOTH axes (a worker-driven
# family and a disease-only family both group), unlike a worker-LE-only basis
# which would leave disease-only families uncollapsed.
GROUP_REDUNDANT <- TRUE
JACCARD_CUTOFF  <- 0.6   # leading-edge sets are smaller/noisier than full
# membership, so a higher cutoff than a full-gene-list
# ORA (0.5) avoids over-merging distinct processes.

dir.create(OUT_ROOT, showWarnings = FALSE)

# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
read_fgsea <- function(path, axis) {
  df <- readr::read_csv(path, show_col_types = FALSE)
  # leadingEdge -> count of genes
  le_count <- vapply(strsplit(as.character(df$leadingEdge), ";"),
                     function(x) length(x[nzchar(x)]), integer(1))
  # measured membership (added in stage 2A): the pathway's genes present in the
  # ranked universe, used downstream to annotate the shift matrix by Set A/B
  # membership instead of leading-edge overlap. Tolerate older files that lack it.
  members_measured <- if ("members_measured" %in% names(df))
    as.character(df$members_measured) else NA_character_
  size_measured <- if ("size_measured" %in% names(df))
    suppressWarnings(as.integer(df$size_measured)) else
      suppressWarnings(as.integer(df$size))
  tibble(
    pathway   = df$pathway,
    axis      = axis,
    NES       = suppressWarnings(as.numeric(df$NES)),
    pval      = suppressWarnings(as.numeric(df$pval)),
    padj      = suppressWarnings(as.numeric(df$padj)),
    size      = suppressWarnings(as.integer(df$size)),
    le        = le_count,
    ratio     = ifelse(df$size > 0, le_count / df$size, NA_real_),
    leadingEdge = as.character(df$leadingEdge),
    members_measured = members_measured,
    size_measured    = size_measured
  )
}

pretty_path <- function(p) {
  p |>
    str_remove("^HALLMARK_|^REACTOME_|^KEGG_|^GOBP_|^GO_BP_") |>
    str_replace_all("_", " ") |>
    str_to_sentence()
}

# ---------------------------------------------------------------------------
# exact-membership redundancy grouping (non-destructive)
#
# Two pathways collapse into one cluster ONLY IF their measured-membership gene
# sets (members_w) are EXACTLY equal - one differing gene keeps them separate.
# This avoids the over-collapse of Jaccard grouping, where a broad parent term
# swallowed its specific children (e.g. a generic "signal transduction" term
# absorbing PI3K/AKT). Broad and narrow terms differ in their measured members,
# so they no longer group.
#
# Only WORKER-SIGNIFICANT pathways (padj_w < Q_ROW) may be absorbed into a
# cluster's collapsed count. A non-significant pathway is never folded behind a
# representative: even if its member set is identical to a significant one, it
# stays as its own separate row and shows its own p/q. So a representative's
# (+k) counts only worker-significant identical-member pathways.
#
# Representative = most worker-significant member of the cluster (lowest padj_w).
# Returns `wide` with cluster_id / representative_ID / is_representative /
# n_members added; no row is dropped.
# ---------------------------------------------------------------------------
group_redundant <- function(wide) {
  n <- nrow(wide)
  wide$cluster_id        <- seq_len(n)
  wide$representative_ID <- wide$pathway
  wide$is_representative  <- TRUE
  wide$n_members          <- 1L
  if (!GROUP_REDUNDANT || n < 2) return(wide)
  
  split_semi <- function(x) {
    s <- strsplit(as.character(x), ";", fixed = TRUE)[[1]]
    unique(s[nzchar(s)])
  }
  # canonical key = sorted measured-membership gene set (worker side).
  # NA / empty membership -> unique key per row so it never groups.
  key <- vapply(seq_len(n), function(i) {
    g <- if (!is.na(wide$members_w[i])) sort(split_semi(wide$members_w[i])) else character(0)
    if (!length(g)) paste0("__none__", i) else paste(g, collapse = "\u0001")
  }, character(1))
  
  # worker-significant flag: only these may be absorbed into a collapsed group
  wsig <- !is.na(wide$padj_w) & wide$padj_w < Q_ROW
  
  comp <- seq_len(n)   # default: each pathway its own cluster
  for (k in unique(key)) {
    idx <- which(key == k)
    if (length(idx) < 2) next
    # among identical-member pathways, only worker-significant ones may merge;
    # non-significant ones stay as their own singleton clusters (Reading 1).
    sig_idx <- idx[wsig[idx]]
    if (length(sig_idx) >= 2) comp[sig_idx] <- min(sig_idx)
    # non-significant idx keep their own comp value (unchanged) -> separate rows
  }
  
  wide$cluster_id <- comp
  for (cl in unique(comp)) {
    idx <- which(comp == cl)
    rep_i <- idx[which.min(wide$padj_w[idx])]   # most worker-significant = representative
    wide$representative_ID[idx] <- wide$pathway[rep_i]
    wide$is_representative[idx] <- FALSE
    wide$is_representative[rep_i] <- TRUE
    wide$n_members[idx] <- length(idx)
  }
  # compact cluster ids ordered by worker significance
  ord <- order(wide$padj_w)
  newid <- setNames(integer(0), character(0)); ctr <- 0L
  for (k in ord) {
    cl <- as.character(wide$cluster_id[k])
    if (is.na(newid[cl])) { ctr <- ctr + 1L; newid[cl] <- ctr }
  }
  wide$cluster_id <- as.integer(newid[as.character(wide$cluster_id)])
  wide
}

build_db <- function(db_name, files) {
  wf <- read_fgsea(files["worker"],  "worker")
  df <- read_fgsea(files["disease"], "disease")
  
  wide <- full_join(
    wf  |> rename(NES_w = NES, pval_w = pval, padj_w = padj, size_w = size, le_w = le, ratio_w = ratio, le_genes_w = leadingEdge, members_w = members_measured, size_meas_w = size_measured),
    df  |> rename(NES_d = NES, pval_d = pval, padj_d = padj, size_d = size, le_d = le, ratio_d = ratio, le_genes_d = leadingEdge, members_d = members_measured, size_meas_d = size_measured),
    by = "pathway"
  ) |>
    # WORKER-DRIVEN: keep pathways significant on the WORKER axis. Rows are
    # selected and ranked by worker padj only; the disease columns are passengers
    # (they show how each worker-selected pathway performs on the disease axis,
    # they never drive inclusion). A pathway with no worker result is dropped.
    dplyr::filter(!is.na(padj_w))
  
  if (nrow(wide) == 0) return(NULL)
  
  wide <- wide |>
    mutate(
      both_sig   = (!is.na(padj_w) & padj_w < Q_ROW) & (!is.na(padj_d) & padj_d < Q_ROW),
      concordant = !is.na(NES_w) & !is.na(NES_d) & (sign(NES_w) == sign(NES_d)),
      intensify  = concordant & (abs(NES_d) > abs(NES_w))
    ) |>
    arrange(padj_w, desc(size_meas_w))   # rank by worker adjusted p, tie-break on measured membership size (larger first)
  
  # group redundant pathways by leading-edge overlap (non-destructive: adds
  # cluster_id / representative_ID / is_representative / n_members, drops nothing).
  # Representative = most worker-significant member of its cluster.
  wide <- group_redundant(wide)
  
  # The FIGURE shows one row per cluster (representatives), selected by WORKER
  # significance: union of (q_worker < Q_ROW) and the top TOP_N by worker padj.
  # TOP_N is a FLOOR - always at least TOP_N rows, more if more pass q_worker.
  reps_all <- wide |> dplyr::filter(is_representative) |> arrange(padj_w, desc(size_meas_w))
  keep_idx <- which( (!is.na(reps_all$padj_w) & reps_all$padj_w < Q_ROW) |
                       (seq_len(nrow(reps_all)) <= TOP_N) )
  reps <- reps_all |> dplyr::slice(keep_idx) |>
    mutate(
      # annotate a grouped representative with its extra member count: "Name (+k)"
      label = ifelse(n_members > 1,
                     sprintf("%s (+%d)", pretty_path(pathway), n_members - 1L),
                     pretty_path(pathway)),
      label = factor(label, levels = rev(unique(label)))  # top row = most worker-significant
    )
  
  # return both: representatives for plotting, full grouped table for the CSV
  list(reps = reps, full = wide)
}

# significance -> border linetype/size
sig_tier <- function(padj) {
  dplyr::case_when(
    is.na(padj)        ~ "none",
    padj < Q_STRONG    ~ "strong",
    padj < Q_ROW       ~ "weak",
    TRUE               ~ "none"
  )
}

# ---------------------------------------------------------------------------
# plot one database as a heatmap-style matrix
# ---------------------------------------------------------------------------
plot_db <- function(reps, full, db_name, agent, out_dir) {
  # ---- write data FIRST, before any plotting ----
  # The CSVs are the important output; a plotting error must never prevent them
  # being written. Both tables come from `full` (all cluster members).
  # full grouped table: every pathway (all cluster members), with grouping columns
  readr::write_csv(full |>
                     dplyr::select(pathway, cluster_id, representative_ID, is_representative,
                                   n_members, both_sig, concordant, intensify,
                                   NES_w, pval_w, padj_w, le_w, size_w, ratio_w, le_genes_w, members_w, size_meas_w,
                                   NES_d, pval_d, padj_d, le_d, size_d, ratio_d, le_genes_d, members_d, size_meas_d),
                   file.path(out_dir, sprintf("pathway_matrix_%s_%s.csv", agent, db_name)))
  # representatives-only table: the rows actually plotted (one per cluster)
  readr::write_csv(full |> dplyr::filter(is_representative) |>
                     dplyr::select(pathway, cluster_id, n_members,
                                   both_sig, concordant, intensify,
                                   NES_w, pval_w, padj_w, le_w, size_w, ratio_w, le_genes_w, members_w, size_meas_w,
                                   NES_d, pval_d, padj_d, le_d, size_d, ratio_d, le_genes_d, members_d, size_meas_d),
                   file.path(out_dir, sprintf("pathway_matrix_%s_%s_representatives.csv", agent, db_name)))
  
  # ---- then attempt the figure; a failure here does not lose the data ----
  plot_ok <- tryCatch({
    # long format: one row per (pathway, contrast). Only representative rows are
    # plotted; `full` (all members) was written to CSV above.
    wide <- reps
    long <- bind_rows(
      wide |> transmute(pathway, label, contrast = "Worker\n(exposed vs ctrl)",
                        NES = NES_w, padj = padj_w, pval = pval_w, le = le_w, size = size_w,
                        n_meas = size_meas_w),
      wide |> transmute(pathway, label, contrast = "Disease\n(SSc vs ctrl)",
                        NES = NES_d, padj = padj_d, pval = pval_d, le = le_d, size = size_d,
                        n_meas = size_meas_d)
    ) |>
      mutate(
        contrast = factor(contrast, levels = c("Worker\n(exposed vs ctrl)", "Disease\n(SSc vs ctrl)")),
        tier     = sig_tier(padj),
        NES_capped = pmax(pmin(NES, NES_CAP), -NES_CAP),
        # protein ratio = measured members / pathway size (fraction of the pathway
        # that was detected in the proteome). Bar width and the cell count both use
        # this, NOT the leading-edge/size gene ratio.
        ratio = ifelse(!is.na(n_meas) & n_meas > 0, le / n_meas, NA_real_),
        # cell shows NES and le/measured (leading-edge members over measured
        # pathway size). Non-FDR-passing pathways additionally show p and q.
        cell_txt = dplyr::case_when(
          is.na(NES) ~ "",
          !is.na(padj) & padj < Q_ROW ~
            sprintf("%s%.2f  %d/%d", ifelse(NES > 0, "+", ""), NES, le, n_meas),
          TRUE ~
            sprintf("%s%.2f  %d/%d  p=%.2g q=%.2g",
                    ifelse(NES > 0, "+", ""), NES, le, n_meas, pval, padj))
      )
    
    p <- ggplot(long, aes(x = contrast, y = label)) +
      # fill = NES direction/strength
      geom_tile(aes(fill = NES_capped), colour = NA, width = 0.96, height = 0.86) +
      # border = significance tier (draw as a second tile outline)
      geom_tile(data = subset(long, tier != "none"),
                aes(linetype = tier), fill = NA, colour = "grey15",
                width = 0.96, height = 0.86, linewidth = 0.5) +
      # protein-ratio bar: thin bar at the bottom of each cell, width ~ members/size
      geom_segment(aes(x = as.numeric(contrast) - 0.46,
                       xend = as.numeric(contrast) - 0.46 + 0.92 * ifelse(is.na(ratio), 0, ratio),
                       y = as.numeric(label) - 0.36, yend = as.numeric(label) - 0.36),
                   colour = "grey25", linewidth = 1.4, alpha = 0.5) +
      # NES + protein count text
      geom_text(aes(label = cell_txt), size = 2.7, lineheight = 0.9, colour = "grey10") +
      scale_fill_gradient2(low = "#2c5f8a", mid = "white", high = "#c0392b",
                           midpoint = 0, limits = c(-NES_CAP, NES_CAP),
                           name = "NES\n(dir & strength)", na.value = "grey92") +
      scale_linetype_manual(values = c(strong = "solid", weak = "dashed", none = "blank"),
                            labels = c(strong = "q<0.05", weak = "q<0.25", none = "n.s."),
                            name = "significance") +
      scale_x_discrete(position = "top") +
      labs(title = sprintf("%s pathway shift matrix - %s", tools::toTitleCase(agent), gsub("_", " ", db_name)),
           subtitle = "fill = NES (red up / blue down) | border = q tier | bar = protein ratio (members/size) | (+k) = k further redundant terms grouped under this row",
           x = NULL, y = NULL) +
      theme_minimal(base_size = 10) +
      theme(
        axis.text.y = element_text(size = 7.5),
        axis.text.x = element_text(size = 9, face = "bold"),
        panel.grid  = element_blank(),
        plot.title  = element_text(face = "bold", size = 12),
        plot.subtitle = element_text(size = 8, colour = "grey40"),
        legend.position = "right"
      )
    
    h <- max(4, 0.24 * nrow(wide) + 2)
    ggsave(file.path(out_dir, sprintf("pathway_matrix_%s_%s.png", agent, db_name)),
           p, width = 10, height = h, dpi = 150, limitsize = FALSE)
    ggsave(file.path(out_dir, sprintf("pathway_matrix_%s_%s.pdf", agent, db_name)),
           p, width = 10, height = h, limitsize = FALSE)
    TRUE
  }, error = function(e) {
    message("  plot failed for ", agent, " / ", db_name, " (data CSVs still written): ",
            conditionMessage(e))
    FALSE
  })
  
  invisible(plot_ok)
}

# ---------------------------------------------------------------------------
# run for every agent, then every database within that agent
# ---------------------------------------------------------------------------
for (agent in AGENTS) {
  message("\n#### AGENT: ", agent, " ####")
  DB_FILES <- db_files_for(agent)
  
  # skip agents whose files are not present (e.g. not yet rerun)
  have_any <- any(vapply(DB_FILES, function(f) all(file.exists(f)), logical(1)))
  if (!have_any) {
    message("  no fgsea files found for '", agent, "' (looked for ",
            file.path(FGSEA_DIR, sprintf("fgsea_%s_<axis>_<db>.csv", agent)), ") - skipping.")
    next
  }
  
  out_dir <- file.path(OUT_ROOT, agent)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  for (db in names(DB_FILES)) {
    files <- DB_FILES[[db]]
    if (!all(file.exists(files))) {
      message("== ", db, ": missing file(s), skipped (",
              paste(basename(files[!file.exists(files)]), collapse = ", "), ")")
      next
    }
    message("== ", db, " ==")
    built <- build_db(db, files)
    if (is.null(built)) { message("  no pathways pass q<", Q_ROW, " in either contrast."); next }
    n_total <- nrow(built$full)
    n_reps  <- nrow(built$reps)
    n_clust <- length(unique(built$full$cluster_id))
    message("  ", n_total, " pathways in ", n_clust, " clusters; ",
            n_reps, " representative rows plotted (capped at ", MAX_ROWS, ").")
    plot_db(built$reps, built$full, db, agent, out_dir)
  }
}

message("\nDone. Outputs under: ", normalizePath(OUT_ROOT), "/<agent>/")
message("  pathway_matrix_<agent>_<db>.png / .pdf                 - the matrix figure (one row per cluster; (+k) = k grouped members)")
message("  pathway_matrix_<agent>_<db>.csv                        - full grouped table (all members, cluster_id/representative_ID/is_representative/n_members)")
message("  pathway_matrix_<agent>_<db>_representatives.csv        - representatives only (the plotted rows)")
message("  Grouping: leading-edge Jaccard >= ", JACCARD_CUTOFF,
        " on the union of worker+disease LE; representative = highest score. Set GROUP_REDUNDANT<-FALSE to disable.")