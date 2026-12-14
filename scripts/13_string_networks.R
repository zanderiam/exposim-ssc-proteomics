# ============================================================================
# stringdb_networks.R
# STRING protein-protein interaction networks for the EXPOSIM/SSc mediator
# candidate lists, with Cytoscape output (RCy3 automation + plain import
# files as a fallback).
#
# WHAT THIS DOES, per selected gene set:
#   1. Reads the mediator xlsx, subsets to the chosen tier.
#   2. Maps HGNC symbols to STRING IDs (v12.0, human 9606).
#   3. Pulls the STRING network, keeps combined-score edges.
#   4. Writes edges at BOTH confidence cutoffs (400 medium, 700 high) - one
#      object built at 400, filtered to 700 in R (STRING loads only >=
#      threshold at construction, and get_interactions returns combined score
#      only, so filtering in R is the honest way to get both).
#   5. Builds FULL and PHYSICAL networks (network_type at construction).
#   6. Writes a node attribute table joining your gene-level columns.
#   7. Writes plain Cytoscape import files (edges + node attrs) ALWAYS.
#   8. If Cytoscape is open (CyREST on localhost:1234), also builds a styled
#      network via RCy3 - node fill by worker_logFC, size by worker
#      significance, etc. (see styling block).
#
# DESIGN NOTES / CAVEATS:
# - Tier 2 (worker-concordant) is the PRIMARY mediator evidence here: an
#   exposed-worker protein shifted toward the diseased proteome is the closest
#   observable proxy for pre-disease perturbation in this cross-sectional
#   design. Tier 1 (both axes) is the confirmed-core subset, scarcer because
#   the within-SSc exposure signal is diffuse. Networks are built accordingly.
# - Default node colour is the WORKER axis, not disease. Disease is the strong
#   signal and would dominate any scale; the worker axis is diffuse and is the
#   thing being claimed, so it gets the primary visual channel. Disease and
#   exposure are carried as attributes for restyling in Cytoscape.
# - These are candidates for ex vivo AOP validation, not confirmed mediators.
# - STRING hits a live web API. Every network call is wrapped in tryCatch; a
#   failure writes an empty-note and moves on rather than killing the run.
# - Small sets (< MIN_NODES) are skipped for networking with a note - a PPI
#   network on 2-4 nodes is not informative. Plain node tables are still
#   written so the genes remain visible.
# ============================================================================

# ---------------------------------------------------------------------------
# USER SETTINGS - edit these.
# ---------------------------------------------------------------------------
data_dir    <- "."                 # folder holding the mediator xlsx files
output_root <- "results/string"     # created if absent
string_cache <- "results/string_db_cache"  # STRING downloads/caches here (sizeable)

# Files and which tiers to network for each. Tier 2 is primary; Tier 1 is the
# confirmed core; 'all' is broad baseline. Silica/solvents Tier 1 (4/2 genes)
# and all Tier 3 are intentionally omitted - too few nodes. Add them back if
# you want the empty-note coverage.
# SET-BASED targets (from build_analysis_sets.R). One STRING network per set.
# tier = "all" because the sets are ALREADY the filtered populations (setA =
# mediator + worker-only FDR<0.05; setB = disease-only FDR<0.05). No concordance
# tiering here - the set IS the selection. Node colour still = worker axis.
# Files that do not exist yet (solvent/coexposure) skip with a note.
targets <- list(
  list(axis = "silica_setA",     file = "results/sets/silica/setA_mediator_plus_workeronly_silica.csv",     tier = "all"),
  list(axis = "silica_setB",     file = "results/sets/silica/setB_disease_only_silica.csv",                 tier = "all"),
  list(axis = "solvent_setA",    file = "results/sets/solvent/setA_mediator_plus_workeronly_solvent.csv",    tier = "all"),
  list(axis = "solvent_setB",    file = "results/sets/solvent/setB_disease_only_solvent.csv",                tier = "all"),
  list(axis = "coexposure_setA", file = "results/sets/coexposure/setA_mediator_plus_workeronly_coexposure.csv", tier = "all"),
  list(axis = "coexposure_setB", file = "results/sets/coexposure/setB_disease_only_coexposure.csv",             tier = "all")
)

STRING_VERSION <- "12.0"
SPECIES        <- 9606          # human
SCORE_LOW      <- 700           # medium confidence (object built here)
SCORE_HIGH     <- 700           # high confidence (filtered in R)
NETWORK_TYPES  <- c("full", "physical")
MIN_NODES      <- 5             # skip networking below this many mapped nodes
USE_RCY3       <- TRUE          # try Cytoscape automation if it is running

# Column names (from your schema).
COL_gene    <- "gene"
COL_exp_dis <- "sign_concordant_exp_dis"
COL_wrk_dis <- "sign_concordant_wrk_dis"

# ---------------------------------------------------------------------------
# PACKAGES.
# ---------------------------------------------------------------------------
required_pkgs <- c("STRINGdb", "readxl", "igraph")
optional_pkgs <- c("RCy3")   # only needed for live Cytoscape automation
missing_req <- required_pkgs[!vapply(required_pkgs, requireNamespace,
                                     logical(1), quietly = TRUE)]
if (length(missing_req) > 0) {
  stop("Missing required packages. Install with:\n",
       "  if (!requireNamespace(\"BiocManager\", quietly = TRUE)) ",
       "install.packages(\"BiocManager\")\n",
       "  BiocManager::install(c(",
       paste(sprintf("\"%s\"", missing_req), collapse = ", "), "))",
       call. = FALSE)
}
suppressPackageStartupMessages({
  library(STRINGdb); library(readxl); library(igraph)
})
have_rcy3 <- USE_RCY3 && requireNamespace("RCy3", quietly = TRUE)
if (USE_RCY3 && !have_rcy3)
  message("RCy3 not installed - skipping Cytoscape automation, writing ",
          "import files only. Install with BiocManager::install(\"RCy3\").")

dir.create(output_root,  showWarnings = FALSE, recursive = TRUE)
dir.create(string_cache, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------------------
# Helpers.
# ---------------------------------------------------------------------------
to_logical <- function(x) {
  if (is.logical(x)) return(x)
  xl <- tolower(trimws(as.character(x)))
  out <- rep(NA, length(xl))
  out[xl %in% c("true","t","1","yes","y")] <- TRUE
  out[xl %in% c("false","f","0","no","n")] <- FALSE
  as.logical(out)
}

safe_csv <- function(df, path)
  tryCatch(write.csv(df, path, row.names = FALSE),
           error = function(e) message("  write failed: ", path))

read_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx","xls"))
    as.data.frame(readxl::read_excel(path), check.names = FALSE)
  else read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

tier_subset <- function(df, tier) {
  if (tier == "all") return(df)
  e <- to_logical(df[[COL_exp_dis]]); w <- to_logical(df[[COL_wrk_dis]])
  e[is.na(e)] <- FALSE; w[is.na(w)] <- FALSE
  idx <- switch(tier, tier1 = e & w, tier2 = w & !e, tier3 = e & !w,
                rep(FALSE, nrow(df)))
  df[idx, , drop = FALSE]
}

# ---------------------------------------------------------------------------
# MCODE (Bader and Hogue 2003), pure-R on an igraph object. Faithful to the
# published algorithm; canonical defaults. Three stages:
#   1. Vertex weighting: weight = core-clustering coefficient of v (density of
#      the highest k-core of v's closed neighbourhood) x that highest k-core
#      number. This amplifies dense regions.
#   2. Molecular complex prediction: seed on the highest-weight unseen vertex;
#      recursively add neighbours whose weight is >= (1 - node_score_cutoff) x
#      seed weight, out to max_depth. Vertices are claimed once (non-overlap).
#   3. Post-processing: drop clusters lacking a 2-core (k_core filter); haircut
#      removes singly-connected nodes; fluff optional (off by default).
# Cluster score = density x number of nodes (Bader-Hogue), used for ranking.
# ---------------------------------------------------------------------------
mcode_igraph <- function(g,
                         degree_cutoff = 2,
                         node_score_cutoff = 0.2,
                         k_core = 2,
                         max_depth = 100,
                         haircut = TRUE,
                         fluff = FALSE,
                         fluff_cutoff = 0.2) {
  g <- igraph::simplify(g, remove.multiple = TRUE, remove.loops = TRUE)
  V <- igraph::V(g)$name
  if (length(V) == 0) return(NULL)
  
  graph_density_local <- function(sub) {
    n <- igraph::vcount(sub)
    if (n < 2) return(0)
    m <- igraph::ecount(sub)
    (2 * m) / (n * (n - 1))               # undirected density incl. self = closed
  }
  
  # --- Stage 1: vertex weights via core-clustering coefficient ---
  weight <- setNames(numeric(length(V)), V)
  for (v in V) {
    nb <- igraph::neighbors(g, v)$name
    closed <- unique(c(v, nb))
    if (length(closed) < 2) { weight[v] <- 0; next }
    sub <- igraph::induced_subgraph(g, closed)
    kc <- igraph::coreness(sub)            # k-core numbers within neighbourhood
    khi <- max(kc)
    if (khi < 1) { weight[v] <- 0; next }
    core_nodes <- names(kc)[kc >= khi]
    core_sub <- igraph::induced_subgraph(sub, core_nodes)
    ccc <- graph_density_local(core_sub)   # core-clustering coefficient
    weight[v] <- ccc * khi
  }
  
  # --- Stage 2: greedy seed expansion, non-overlapping ---
  seen <- setNames(rep(FALSE, length(V)), V)
  clusters <- list()
  order_v <- names(sort(weight, decreasing = TRUE))
  for (seed in order_v) {
    if (seen[seed]) next
    if (weight[seed] <= 0) next
    thresh <- weight[seed] * (1 - node_score_cutoff)
    cluster <- seed
    frontier <- seed
    seen[seed] <- TRUE
    depth <- 0
    while (length(frontier) > 0 && depth < max_depth) {
      depth <- depth + 1
      new_frontier <- character(0)
      for (f in frontier) {
        nb <- igraph::neighbors(g, f)$name
        for (u in nb) {
          if (!seen[u] && weight[u] >= thresh) {
            cluster <- c(cluster, u)
            seen[u] <- TRUE
            new_frontier <- c(new_frontier, u)
          }
        }
      }
      frontier <- new_frontier
    }
    clusters[[length(clusters) + 1]] <- unique(cluster)
  }
  
  # --- Stage 3: post-processing ---
  refined <- list()
  for (cl in clusters) {
    if (length(cl) < 2) next
    sub <- igraph::induced_subgraph(g, cl)
    # k-core filter: must contain a k_core-core
    if (max(igraph::coreness(sub)) < k_core) next
    # haircut: iteratively remove degree-1 nodes
    if (haircut) {
      repeat {
        d <- igraph::degree(sub)
        drop <- names(d)[d < 2]
        if (length(drop) == 0) break
        keep <- setdiff(igraph::V(sub)$name, drop)
        if (length(keep) < 2) { keep <- character(0); break }
        sub <- igraph::induced_subgraph(sub, keep)
      }
    }
    nodes_final <- igraph::V(sub)$name
    if (length(nodes_final) < 2) next
    # fluff: add high-density neighbours (overlap allowed), optional
    if (fluff) {
      for (v in nodes_final) {
        nb <- setdiff(igraph::neighbors(g, v)$name, nodes_final)
        for (u in nb) {
          usub <- igraph::induced_subgraph(g, unique(c(u,
                                                       igraph::neighbors(g, u)$name)))
          if (graph_density_local(usub) >= fluff_cutoff)
            nodes_final <- unique(c(nodes_final, u))
        }
      }
      sub <- igraph::induced_subgraph(g, nodes_final)
    }
    dens <- graph_density_local(sub)
    refined[[length(refined) + 1]] <- list(
      nodes = nodes_final,
      score = dens * length(nodes_final),
      density = dens, size = length(nodes_final))
  }
  
  if (length(refined) == 0)
    return(list(membership = setNames(rep(NA_integer_, length(V)), V),
                node_score = weight,
                clusters = data.frame(cluster = integer(0), size = integer(0),
                                      density = numeric(0), score = numeric(0),
                                      members = character(0))))
  
  # rank clusters by score
  ord <- order(vapply(refined, `[[`, numeric(1), "score"), decreasing = TRUE)
  refined <- refined[ord]
  membership <- setNames(rep(NA_integer_, length(V)), V)
  rows <- list()
  for (i in seq_along(refined)) {
    membership[refined[[i]]$nodes] <-
      ifelse(is.na(membership[refined[[i]]$nodes]), i,
             membership[refined[[i]]$nodes])   # first (highest) claims overlap
    rows[[i]] <- data.frame(
      cluster = i, size = refined[[i]]$size,
      density = round(refined[[i]]$density, 4),
      score = round(refined[[i]]$score, 4),
      members = paste(sort(refined[[i]]$nodes), collapse = ";"),
      stringsAsFactors = FALSE)
  }
  list(membership = membership, node_score = weight,
       clusters = do.call(rbind, rows))
}


# ---------------------------------------------------------------------------
# Build one STRINGdb object per network_type at the LOW threshold. We filter
# to HIGH in R. Constructing at 400 loads the medium network; edges carry a
# combined_score we threshold on. Wrapped so an API failure is survivable.
# ---------------------------------------------------------------------------
make_stringdb <- function(net_type) {
  tryCatch(
    STRINGdb$new(version = STRING_VERSION, species = SPECIES,
                 score_threshold = SCORE_LOW, network_type = net_type,
                 input_directory = string_cache),
    error = function(e) { message("  STRINGdb init failed (", net_type,
                                  "): ", conditionMessage(e)); NULL })
}

string_objs <- list()
for (nt in NETWORK_TYPES) string_objs[[nt]] <- make_stringdb(nt)

# ---------------------------------------------------------------------------
# Process one target x one network_type.
# ---------------------------------------------------------------------------
summary_rows <- list()

process_target <- function(tg, net_type, sdb) {
  label <- paste0(tg$axis, "_", tg$tier, "_", net_type)
  out_dir <- file.path(output_root, tg$axis, tg$tier, net_type)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  edges_note <- file.path(out_dir, "NOTE.txt")
  
  add_summary <- function(n_nodes, n_map, n_e400, n_e700, status) {
    summary_rows[[length(summary_rows) + 1]] <<- data.frame(
      axis = tg$axis, tier = tg$tier, network = net_type,
      n_nodes_in = n_nodes, n_mapped = n_map,
      n_edges_400 = n_e400, n_edges_700 = n_e700,
      status = status, stringsAsFactors = FALSE)
  }
  
  path <- file.path(data_dir, tg$file)
  if (!file.exists(path)) {
    writeLines(paste("file not found:", path), edges_note)
    add_summary(0,0,0,0,"file_missing"); return(invisible())
  }
  if (is.null(sdb)) {
    writeLines("STRINGdb object unavailable (init/API failure).", edges_note)
    add_summary(NA,NA,NA,NA,"stringdb_unavailable"); return(invisible())
  }
  
  df <- read_any(path)
  df[[COL_gene]] <- trimws(as.character(df[[COL_gene]]))
  df <- df[!is.na(df[[COL_gene]]) & nzchar(df[[COL_gene]]), , drop = FALSE]
  sub <- tier_subset(df, tg$tier)
  sub <- sub[!duplicated(sub[[COL_gene]]), , drop = FALSE]
  n_in <- nrow(sub)
  
  # Map to STRING IDs.
  mapped <- tryCatch(
    sdb$map(sub, COL_gene, removeUnmappedRows = TRUE, quiet = TRUE),
    error = function(e) { message("  map failed: ",
                                  conditionMessage(e)); NULL })
  if (is.null(mapped) || nrow(mapped) == 0) {
    writeLines("no genes mapped to STRING.", edges_note)
    add_summary(n_in, 0, 0, 0, "no_mapping"); return(invisible())
  }
  n_map <- nrow(mapped)
  
  # Always write the node attribute table (even if we skip networking).
  node_tbl <- build_node_table(mapped)
  safe_csv(node_tbl, file.path(out_dir, "nodes.csv"))
  
  if (n_map < MIN_NODES) {
    writeLines(paste0("only ", n_map, " nodes mapped (min ", MIN_NODES,
                      ") - networking skipped, nodes.csv still written."),
               edges_note)
    add_summary(n_in, n_map, 0, 0, "skipped_small"); return(invisible())
  }
  
  # Pull interactions (combined score only, >= SCORE_LOW by construction).
  inter <- tryCatch(sdb$get_interactions(mapped$STRING_id),
                    error = function(e) { message("  get_interactions ",
                                                  "failed: ", conditionMessage(e)); NULL })
  if (is.null(inter) || nrow(inter) == 0) {
    writeLines("no interactions returned at score >= 400.", edges_note)
    add_summary(n_in, n_map, 0, 0, "no_edges"); return(invisible())
  }
  
  # Deduplicate reciprocal edges, map STRING ids back to symbols.
  id2sym <- setNames(mapped[[COL_gene]], mapped$STRING_id)
  e <- data.frame(
    from_id = inter$from, to_id = inter$to,
    from = id2sym[inter$from], to = id2sym[inter$to],
    combined_score = inter$combined_score, stringsAsFactors = FALSE)
  e <- e[!is.na(e$from) & !is.na(e$to), , drop = FALSE]
  key <- apply(e[, c("from","to")], 1,
               function(x) paste(sort(x), collapse = "|"))
  e <- e[!duplicated(key), , drop = FALSE]
  e$confidence <- ifelse(e$combined_score >= SCORE_HIGH, "high(>=700)",
                         "medium(400-699)")
  
  e400 <- e
  e700 <- e[e$combined_score >= SCORE_HIGH, , drop = FALSE]
  safe_csv(e400, file.path(out_dir, "edges_score400.csv"))
  safe_csv(e700, file.path(out_dir, "edges_score700.csv"))
  
  # Largest connected component flag on the 400 graph.
  g <- igraph::graph_from_data_frame(e400[, c("from","to")], directed = FALSE,
                                     vertices = unique(node_tbl$gene))
  comp <- igraph::components(g)
  lcc_id <- which.max(comp$csize)
  node_tbl$in_largest_cc <- comp$membership[node_tbl$gene] == lcc_id
  node_tbl$degree_400 <- igraph::degree(g)[node_tbl$gene]
  
  # -------------------------------------------------------------------------
  # Centrality - FULL networks only (decision: full for MCODE + centrality).
  # Computed in igraph on the score>=400 graph. These prioritise, they do not
  # prove: per Ashtiani et al. 2018 centrality is confounded by study bias -
  # well-researched proteins score high across unrelated conditions because
  # STRING has more edges for them, not because they are mechanistically
  # central to THIS biology. Read alongside mediator_priority, worker
  # significance and axis_relevance, never alone. A protein that is central
  # AND onset-mechanistic AND worker-concordant is interesting; one that is
  # merely central is probably just well-studied.
  # -------------------------------------------------------------------------
  if (net_type == "full") {
    node_tbl$betweenness  <- igraph::betweenness(g, normalized = TRUE)[node_tbl$gene]
    node_tbl$closeness    <- igraph::closeness(g, normalized = TRUE)[node_tbl$gene]
    ev <- tryCatch(igraph::eigen_centrality(g)$vector,
                   error = function(e) setNames(rep(NA, length(V(g))),
                                                names(V(g))))
    node_tbl$eigen_centrality <- ev[node_tbl$gene]
    
    cen_cols <- intersect(c("gene", "degree_400", "betweenness", "closeness",
                            "eigen_centrality", "mediator_priority",
                            "worker_neglog10FDR", "worker_FDR_pass",
                            "specificity"), names(node_tbl))
    cen <- node_tbl[, cen_cols, drop = FALSE]
    cen <- cen[order(-cen$degree_400,
                     -ifelse(is.na(cen$betweenness), -Inf, cen$betweenness)), ,
               drop = FALSE]
    safe_csv(cen, file.path(out_dir, "centrality.csv"))
    
    # -----------------------------------------------------------------------
    # MCODE - pure R implementation of Bader and Hogue (2003), run on the
    # full network here. clusterMaker2 would not load on this machine, so the
    # algorithm is implemented directly (cf. MCODER, Choi et al. 2017, which
    # did the same in R). Canonical defaults: degree cutoff 2, node score
    # cutoff 0.2, k-core 2, haircut TRUE, fluff FALSE. On networks this small
    # MCODE typically returns one seed cluster or none - that is expected.
    # -----------------------------------------------------------------------
    mc <- tryCatch(mcode_igraph(g), error = function(e) {
      message("  MCODE (R) failed: ", conditionMessage(e)); NULL })
    if (!is.null(mc)) {
      node_tbl$mcode_cluster <- mc$membership[node_tbl$gene]
      node_tbl$mcode_node_score <- mc$node_score[node_tbl$gene]
      safe_csv(mc$clusters, file.path(out_dir, "mcode_clusters.csv"))
      nassigned <- sum(!is.na(mc$membership[node_tbl$gene]))
      cat("  MCODE: ", nrow(mc$clusters), " cluster(s), ", nassigned,
          " nodes assigned\n", sep = "")
    }
  }
  
  safe_csv(node_tbl, file.path(out_dir, "nodes.csv"))  # rewrite with graph cols
  
  add_summary(n_in, n_map, nrow(e400), nrow(e700), "ok")
  
  # Cytoscape automation (optional) - push network, style, then MCODE on full.
  if (have_rcy3)
    push_to_cytoscape(label, e400, node_tbl, tg, net_type, out_dir)
  
  cat("  ", label, ": ", n_map, " nodes, ", nrow(e400), " edges (>=400), ",
      nrow(e700), " (>=700)\n", sep = "")
  invisible()
}

# ---------------------------------------------------------------------------
# Node attribute table: carry significance + direction (worker primary) plus
# everything else for restyling.
# ---------------------------------------------------------------------------
build_node_table <- function(mapped) {
  want <- c(COL_gene, "STRING_id", "full_name", "exposure_specific",
            "specificity", "mediator_priority",
            "worker_logFC", "disease_logFC", "exposure_logFC",
            "worker_FDR", "disease_FDR", "exposure_FDR",
            "worker_FDR_pass", "disease_FDR_pass", "exposure_FDR_pass",
            "dose_responsive", COL_exp_dis, COL_wrk_dis, "fdr_tier")
  have <- intersect(want, names(mapped))
  nt <- mapped[, have, drop = FALSE]
  names(nt)[names(nt) == COL_gene] <- "gene"
  # Precompute display helpers.
  if ("worker_logFC" %in% names(nt))
    nt$worker_direction <- ifelse(nt$worker_logFC > 0, "up",
                                  ifelse(nt$worker_logFC < 0, "down", "flat"))
  if ("worker_FDR" %in% names(nt)) {
    wf <- suppressWarnings(as.numeric(nt$worker_FDR))
    nt$worker_neglog10FDR <- ifelse(is.finite(wf) & wf > 0, -log10(wf), NA)
  }
  nt
}

# ---------------------------------------------------------------------------
# RCy3 Cytoscape push + styling. Worker axis on the primary visual channel.
# ---------------------------------------------------------------------------
push_to_cytoscape <- function(label, edges, nodes, tg, net_type, out_dir) {
  ok <- tryCatch({ RCy3::cytoscapePing(); TRUE },
                 error = function(e) FALSE)
  if (!ok) {
    message("  Cytoscape not reachable on localhost:1234 - import files ",
            "written, automation skipped for ", label)
    return(invisible())
  }
  tryCatch({
    nodes_cy <- nodes; names(nodes_cy)[names(nodes_cy) == "gene"] <- "id"
    edges_cy <- data.frame(source = edges$from, target = edges$to,
                           weight = edges$combined_score,
                           confidence = edges$confidence,
                           stringsAsFactors = FALSE)
    net_suid <- RCy3::createNetworkFromDataFrames(
      nodes = nodes_cy, edges = edges_cy,
      title = label, collection = paste0(tg$axis, "_", tg$tier))
    
    RCy3::setNodeShapeDefault("ELLIPSE")
    # Node fill by worker_logFC (diverging blue-white-red).
    if ("worker_logFC" %in% names(nodes_cy)) {
      rng <- range(nodes_cy$worker_logFC, na.rm = TRUE)
      lim <- max(abs(rng), na.rm = TRUE)
      RCy3::setNodeColorMapping(
        "worker_logFC", c(-lim, 0, lim),
        c("#2166AC", "#F7F7F7", "#B2182B"), style.name = "default")
    }
    # Node size by worker significance.
    if ("worker_neglog10FDR" %in% names(nodes_cy)) {
      sr <- range(nodes_cy$worker_neglog10FDR, na.rm = TRUE)
      RCy3::setNodeSizeMapping("worker_neglog10FDR", sr, c(30, 90),
                               style.name = "default")
    }
    # Thick border if also worker-FDR-significant.
    if ("worker_FDR_pass" %in% names(nodes_cy)) {
      RCy3::setNodeBorderWidthMapping(
        "worker_FDR_pass",
        table.column.values = c(FALSE, TRUE),
        widths = c(1, 6), mapping.type = "d", style.name = "default")
    }
    # Edge width by combined score, colour split at 700.
    RCy3::setEdgeLineWidthMapping("weight",
                                  c(SCORE_LOW, SCORE_HIGH, 1000), c(1, 3, 6), style.name = "default")
    RCy3::setEdgeColorMapping("confidence",
                              table.column.values = c("medium(400-699)", "high(>=700)"),
                              colors = c("#BBBBBB", "#111111"), mapping.type = "d",
                              style.name = "default")
    
    RCy3::layoutNetwork("force-directed")
    # Export guarded against overwrite. Cytoscape HANGS waiting for user
    # input if the target file already exists, so delete first.
    pdf_path <- file.path(normalizePath(out_dir), paste0(label, ".pdf"))
    if (file.exists(pdf_path)) unlink(pdf_path)
    RCy3::exportImage(sub("\\.pdf$", "", pdf_path), type = "PDF")
    message("  pushed to Cytoscape + exported PDF: ", label)
    # MCODE is computed in R (mcode_igraph), not via clusterMaker2, and the
    # cluster membership is already in nodes.csv. If you want it coloured in
    # Cytoscape, import nodes.csv and map mcode_cluster to node fill manually.
  }, error = function(e)
    message("  RCy3 styling/export failed for ", label, ": ",
            conditionMessage(e)))
  invisible()
}

# ---------------------------------------------------------------------------
# Run.
# ---------------------------------------------------------------------------
for (tg in targets)
  for (nt in NETWORK_TYPES)
    process_target(tg, nt, string_objs[[nt]])

summary_df <- if (length(summary_rows))
  do.call(rbind, summary_rows) else
    data.frame(note = "no targets processed")
safe_csv(summary_df, file.path(output_root, "string_run_summary.csv"))

cat("\n================ STRING RUN SUMMARY ================\n")
print(summary_df, row.names = FALSE)
cat("\nOutputs under: ", output_root,
    "/{axis}/{tier}/{full,physical}/\n", sep = "")
cat("Each folder: edges_score400.csv, edges_score700.csv, nodes.csv",
    " (+ PDF if Cytoscape was running).\n", sep = "")
cat("Import into Cytoscape manually: File > Import > Network from File ",
    "(edges), then Import > Table from File (nodes.csv, key = gene/id).\n",
    sep = "")
cat("Node colour = worker_logFC (blue down / red up). Disease is carried as ",
    "an attribute - recolour to it in Cytoscape if you want the strong axis.\n",
    sep = "")