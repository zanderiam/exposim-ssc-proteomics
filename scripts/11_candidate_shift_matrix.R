# =============================================================================
# Candidate-anchored pathway shift matrix + Set A vs Set B over-representation.
# Reads the pathway shift matrix (results/pathway_matrix/) and the candidate sets
# (results/sets/<agent>/); writes results/candidate_shift_matrix/.
# =============================================================================
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(stringr)
  library(ggplot2); library(purrr); library(msigdbr)
})

AGENTS      <- c("silica", "solvent", "coexposure")
DATABASES   <- c("Hallmark", "KEGG", "Reactome", "GO_BP")
SPECIES     <- "Homo sapiens"
# All per-axis fgsea statistics (NES, pval, padj, size, leading edge) are now
# read once, from the matrix CSV that fgsea_matrix.R writes. There is no
# second, independently-pathed read of the raw fgsea_<agent>_<axis>_<db>.csv
# files here, so the two scripts cannot silently disagree about which run's
# numbers are being reported.
MATRIX_BASE <- "results/pathway_matrix"

SET_FILES <- list(
  silica     = list(A = "results/sets/silica/setA_mediator_plus_workeronly_silica.csv",
                    B = "results/sets/silica/setB_disease_only_silica.csv"),
  solvent    = list(A = "results/sets/solvent/setA_mediator_plus_workeronly_solvent.csv",
                    B = "results/sets/solvent/setB_disease_only_solvent.csv"),
  coexposure = list(A = "results/sets/coexposure/setA_mediator_plus_workeronly_coexposure.csv",
                    B = "results/sets/coexposure/setB_disease_only_coexposure.csv")
)

Q_ROW    <- 0.25
Q_STRONG <- 0.05
TOP_N    <- 20      # worker-ranked FLOOR: always show at least the top TOP_N
# Set A pathways by worker padj; more if more pass q<Q_ROW.
MAX_ROWS <- 60
NES_CAP  <- 2.5
ORA_Q    <- 0.25
ORA_MIN  <- 3
OUT_ROOT <- "results/candidate_shift_matrix"
dir.create(OUT_ROOT, showWarnings = FALSE)

`%||%` <- function(a, b) if (is.null(a)) b else a

mdf <- function(coll, sub = NULL) {
  tryCatch(
    if (is.null(sub)) msigdbr(species = SPECIES, collection = coll)
    else msigdbr(species = SPECIES, collection = coll, subcollection = sub),
    error = function(e) tryCatch(
      if (is.null(sub)) msigdbr(species = SPECIES, category = coll)
      else msigdbr(species = SPECIES, category = coll, subcategory = sub),
      error = function(e2) NULL))
}
to_list <- function(df) {
  if (is.null(df) || !nrow(df)) return(NULL)
  sym <- intersect(c("gene_symbol", "gene_symbol.x"), names(df))[1]
  if (is.na(sym)) return(NULL)
  split(df[[sym]], df[["gs_name"]])
}
message("Building pathway gene sets from msigdbr ...")
kegg_df <- mdf("C2","CP:KEGG_MEDICUS") %||% mdf("C2","CP:KEGG_LEGACY") %||% mdf("C2","CP:KEGG")
COLL <- list(
  GO_BP    = to_list(mdf("C5","GO:BP")),
  KEGG     = to_list(kegg_df),
  Reactome = to_list(mdf("C2","CP:REACTOME")),
  Hallmark = to_list(mdf("H"))
)
COLL_UNIVERSE <- lapply(COLL, function(x) if (is.null(x)) character(0) else unique(unlist(x, use.names = FALSE)))
for (nm in names(COLL))
  message(sprintf("  %-9s: %s", nm, if (is.null(COLL[[nm]])) "UNAVAILABLE" else paste0(length(COLL[[nm]]), " sets")))

split_le <- function(x) strsplit(as.character(x), ";") |> map(~ .x[nzchar(.x)])

pretty_path <- function(p) p |>
  str_remove("^HALLMARK_|^REACTOME_|^KEGG_|^GOBP_|^GO_BP_") |>
  str_replace_all("_", " ") |> str_to_sentence()

read_set <- function(path) {
  if (is.null(path) || !file.exists(path)) return(character(0))
  d <- readr::read_csv(path, show_col_types = FALSE)
  if (!"gene" %in% names(d)) return(character(0))
  g <- unique(as.character(d$gene)); g[!is.na(g) & nzchar(g)]
}

read_matrix <- function(agent, db) {
  adir  <- file.path(MATRIX_BASE, agent)
  # Read the REPRESENTATIVES table (one row per redundancy cluster), not the full
  # grouped table. fgsea_matrix.R groups redundant pathways by leading-edge
  # overlap and writes both files; reading representatives here keeps the
  # collapse intact so the filtered candidate-anchored matrix does not
  # re-expand families (e.g. the 8 MAPK terms) that the matrix figure collapsed.
  # Fall back to the full table, then the legacy name, if representatives are
  # absent (e.g. matrix produced by an older ungrouped run).
  cand1 <- file.path(adir, sprintf("pathway_matrix_%s_%s_representatives.csv", agent, db))
  cand2 <- file.path(adir, sprintf("pathway_matrix_%s_%s.csv", agent, db))
  cand3 <- file.path(adir, sprintf("pathway_matrix_%s.csv", db))
  mpath <- if (file.exists(cand1)) cand1 else
    if (file.exists(cand2)) cand2 else cand3
  if (!file.exists(mpath)) return(NULL)
  m <- readr::read_csv(mpath, show_col_types = FALSE)
  if (!nrow(m)) return(NULL)
  # n_members may be absent on a legacy ungrouped matrix; default to 1 so the
  # downstream (+k) annotation and any member-count logic still work.
  if (!"n_members" %in% names(m)) m$n_members <- 1L
  m
}

# ========================= OPTION 1: worker(SetA) vs disease(SetB) shift =========================
build_shift <- function(agent, db, setA, setB) {
  m <- read_matrix(agent, db); if (is.null(m)) { message("  [", db, "] matrix missing"); return(NULL) }
  # n_A / n_B are MEASURED-MEMBERSHIP overlaps: Set A genes present in the
  # pathway's measured membership on the worker axis, Set B genes present on the
  # disease axis. members_w / members_d come from the fgsea files (stage 2A) and
  # list each pathway's genes detected in the ranked universe. Because every gene
  # in Set A / Set B is already significant by construction, this is a count of
  # significant candidate genes in the pathway, not a leading-edge subset.
  # Falls back to leading edge only if the membership columns are absent.
  if (!is.null(m$members_w) && any(!is.na(m$members_w))) {
    mem_w <- split_le(m$members_w); mem_d <- split_le(m$members_d)
  } else {
    mem_w <- split_le(m$le_genes_w); mem_d <- split_le(m$le_genes_d)
  }
  memb <- purrr::pmap_dfr(list(m$pathway, mem_w, mem_d), function(pw, gw, gd) {
    a <- intersect(gw, setA); b <- intersect(gd, setB)
    if (!length(a)) return(NULL)   # onset focus: rows must contain Set A genes on the worker axis
    tibble(pathway = pw, n_A = length(a), n_B = length(b),
           A_genes = paste(sort(a), collapse = ";"), B_genes = paste(sort(b), collapse = ";"))
  })
  if (!nrow(memb)) return(NULL)
  # NES/pval/padj/size for both axes come from m alone (the matrix CSV) -
  # a single read, so worker and disease statistics can never come from two
  # different fgsea runs. WORKER-DRIVEN: keep pathways with a worker result;
  # the disease columns are passengers showing how each worker-selected pathway
  # performs on the disease axis (Set B count), never an inclusion criterion.
  out <- m |> inner_join(memb, by = "pathway") |>
    dplyr::filter(!is.na(padj_w))
  if (!nrow(out)) return(NULL)
  
  # name-based onset/endpoint tag (annotation only, not used for ranking)
  onset_pat    <- paste(c("INFLAMMAT","INTERLEUKIN_1","\\bIL1\\b","IL_1","NLRP","INFLAMMASOME",
                          "OXIDATIVE","REACTIVE_OXYGEN","PEROXIDE","DETOXIF","TGF","TRANSFORMING_GROWTH",
                          "EPITHELIAL_MESENCHYMAL","MESENCHYMAL","ENDOTHELIAL","ENDOMT",
                          "ANGIOGEN","VASCUL","MICROVASC","FIBRO","COLLAGEN","MATRIX",
                          "COMPLEMENT","INTERFERON","WOUND","COAGULAT","PLATELET"),
                        collapse="|")
  endpoint_pat <- paste(c("HUMORAL","IMMUNOGLOBULIN","B_CELL","ADAPTIVE_IMMUN","ANTIBODY","OPSONI"),
                        collapse="|")
  out <- out |>
    mutate(onset_class = dplyr::case_when(
      grepl(endpoint_pat, pathway, ignore.case = TRUE) &
        !grepl(onset_pat, pathway, ignore.case = TRUE) ~ "endpoint",
      grepl(onset_pat, pathway, ignore.case = TRUE)     ~ "onset",
      TRUE                                              ~ "other")) |>
    # RANK by worker adjusted p (most significant first), then by measured
    # membership size (larger pathways first) as the tie-breaker - the SAME
    # tie-break as fgsea_matrix.R, so both figures order shared pathways
    # identically. (size_meas_w falls back to size_w if absent on older matrices.)
    arrange(padj_w, desc(dplyr::coalesce(size_meas_w, size_w)))
  
  # INCLUSION = union of (q_worker < Q_ROW) and the top TOP_N by the ranking
  # above. TOP_N is a FLOOR: always at least TOP_N rows, more if more pass
  # q_worker < Q_ROW. Rows are already worker-ranked.
  keep_idx <- which( (!is.na(out$padj_w) & out$padj_w < Q_ROW) |
                       (seq_len(nrow(out)) <= TOP_N) )
  out <- out |> dplyr::slice(keep_idx) |>
    mutate(label = ifelse(!is.na(n_members) & n_members > 1,
                          sprintf("%s (+%d)", pretty_path(pathway), n_members - 1L),
                          pretty_path(pathway)),
           label = factor(label, levels = rev(unique(label))))
  out
}

shift_long <- function(wide) {
  tier <- function(q) case_when(is.na(q) ~ "none", q < Q_STRONG ~ "strong", q < Q_ROW ~ "weak", TRUE ~ "none")
  # worker column count = Set A genes; disease column count = Set B genes
  ctxt <- function(NES, ncnt, psize, padj, pval)
    ifelse(is.na(NES), "",
           ifelse(!is.na(padj) & padj < Q_ROW,
                  sprintf("%s%.2f  %d/%d", ifelse(NES > 0, "+", ""), NES, ncnt, psize),
                  sprintf("%s%.2f  %d/%d  p=%.2g q=%.2g", ifelse(NES > 0, "+", ""), NES, ncnt, psize, pval, padj)))
  # ensure measured-size columns exist; fall back to fgsea size for older matrices
  if (!"size_meas_w" %in% names(wide)) wide$size_meas_w <- wide$size_w
  if (!"size_meas_d" %in% names(wide)) wide$size_meas_d <- wide$size_d
  bind_rows(
    wide |> transmute(label, onset_class, axis = "Worker (Set A)",  NES = NES_w, ncnt = n_A, psize = dplyr::coalesce(size_meas_w, size_w), padj = padj_w, pval = pval_w),
    wide |> transmute(label, onset_class, axis = "Disease (Set B)", NES = NES_d, ncnt = n_B, psize = dplyr::coalesce(size_meas_d, size_d), padj = padj_d, pval = pval_d)
  ) |> mutate(axis = factor(axis, levels = c("Worker (Set A)","Disease (Set B)")), tier = tier(padj),
              NES_capped = pmax(pmin(NES, NES_CAP), -NES_CAP),
              dens = ifelse(!is.na(psize) & psize > 0, ncnt / psize, 0),
              txt = ctxt(NES, ncnt, psize, padj, pval))
}

plot_shift <- function(wide, agent, db, out_dir) {
  long <- shift_long(wide); long$xpos <- as.numeric(long$axis)
  lab_df <- wide |> distinct(label, onset_class) |>
    mutate(col = dplyr::case_when(onset_class == "onset" ~ "#B2182B",
                                  onset_class == "endpoint" ~ "#999999",
                                  TRUE ~ "grey25"))
  lab_cols <- lab_df$col[match(levels(long$label), as.character(lab_df$label))]
  p <- ggplot(long, aes(axis, label)) +
    geom_tile(aes(fill = NES_capped), colour = "grey85", width = 0.98, height = 0.94) +
    geom_tile(data = subset(long, tier != "none"), aes(linetype = tier), fill = NA, colour = "black",
              width = 0.98, height = 0.94, linewidth = 0.5) +
    geom_segment(aes(x = xpos - 0.47, xend = xpos - 0.47 + 0.94 * ifelse(is.na(dens), 0, pmin(dens, 1)),
                     y = as.numeric(label) - 0.44, yend = as.numeric(label) - 0.44), colour = "grey20", linewidth = 1.2) +
    geom_text(aes(label = txt), size = 2.6, colour = "grey10") +
    scale_linetype_manual(values = c(strong = "solid", weak = "dashed", none = "blank"), breaks = c("strong","weak"),
                          labels = c(sprintf("pathway q<%.2f", Q_STRONG), sprintf("pathway q<%.2f", Q_ROW)), name = "pathway enrichment") +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-NES_CAP, NES_CAP), name = "NES") +
    labs(title = sprintf("%s - %s: exposure-onset processes (worker Set A) evolving to disease (Set B)", agent, db),
         subtitle = "rows: Set A pathways, onset-mechanistic first (red labels), worker signal prioritised.  worker column primary; disease = corroboration.  cell: NES | set-genes/pathway-size | p,q if q>=0.25.",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text.y = element_text(size = 7, colour = lab_cols), panel.grid = element_blank(),
          plot.title.position = "plot", plot.title = element_text(hjust = 0),
          plot.subtitle = element_text(size = 6), plot.margin = margin(6,6,6,6))
  h <- max(2.4, 0.30 * nlevels(long$label) + 1.2)
  ggsave(file.path(out_dir, sprintf("shift_%s_%s.png", agent, db)), p, width = 10, height = h, dpi = 200, limitsize = FALSE)
  ggsave(file.path(out_dir, sprintf("shift_%s_%s.pdf", agent, db)), p, width = 10, height = h, limitsize = FALSE)
}

# ========================= OPTION 2: A-vs-B enrichment (ORA) =========================
ora <- function(setgenes, gsets, universe) {
  N <- length(universe); k <- length(intersect(setgenes, universe))
  if (!k) return(tibble(pathway = character(0)))
  # Compute a p-value for every pathway that has at least one overlapping
  # gene, so BH correction below runs over the full set actually tested.
  # ORA_MIN is applied AFTER adjustment, as a display filter only - applying
  # it before p.adjust() shrinks the number of comparisons and deflates padj
  # for whatever pathways happen to survive the overlap-count cut.
  rows <- lapply(names(gsets), function(pw) {
    pg <- intersect(gsets[[pw]], universe); mm <- length(pg)
    x <- length(intersect(setgenes, pg))
    if (x < 1) return(NULL)
    p <- phyper(x - 1, mm, N - mm, k, lower.tail = FALSE)
    tibble(pathway = pw, overlap = x, set_size = mm, k = k, pval = p)
  }) |> bind_rows()
  if (!nrow(rows)) return(rows)
  rows |>
    mutate(padj = p.adjust(pval, "BH")) |>
    dplyr::filter(overlap >= ORA_MIN) |>
    arrange(padj)
}

build_avb <- function(agent, db, setA, setB) {
  gsets <- COLL[[db]]; uni <- COLL_UNIVERSE[[db]]
  if (is.null(gsets) || !length(uni)) return(NULL)
  a <- ora(setA, gsets, uni) |> rename(overlap_A = overlap, k_A = k, pval_A = pval, padj_A = padj)
  b <- ora(setB, gsets, uni) |> rename(overlap_B = overlap, k_B = k, pval_B = pval, padj_B = padj)
  j <- full_join(a |> dplyr::select(pathway, set_size_A = set_size, overlap_A, pval_A, padj_A),
                 b |> dplyr::select(pathway, set_size_B = set_size, overlap_B, pval_B, padj_B), by = "pathway")
  if (!nrow(j)) return(NULL)
  j <- j |>
    mutate(set_size = coalesce(set_size_A, set_size_B),
           overlap_A = coalesce(overlap_A, 0L), overlap_B = coalesce(overlap_B, 0L),
           sigA = !is.na(padj_A) & padj_A < ORA_Q, sigB = !is.na(padj_B) & padj_B < ORA_Q) |>
    dplyr::filter(sigA | sigB) |>
    mutate(class = case_when(sigA & !sigB ~ "A-specific", !sigA & sigB ~ "B-specific", TRUE ~ "shared"),
           nlp_A = -log10(pmax(padj_A, 1e-300)), nlp_B = -log10(pmax(padj_B, 1e-300)),
           nlp_A = ifelse(is.na(nlp_A), 0, nlp_A), nlp_B = ifelse(is.na(nlp_B), 0, nlp_B),
           score = pmax(nlp_A, nlp_B)) |>
    group_by(class) |> arrange(desc(score), .by_group = TRUE) |>
    slice_head(n = ceiling(MAX_ROWS / 3)) |> ungroup() |>
    arrange(desc(score)) |>
    mutate(label = pretty_path(pathway), label = factor(label, levels = rev(unique(label))))
  j
}

plot_avb <- function(j, agent, db, out_dir) {
  long <- bind_rows(
    j |> transmute(label, class, set = "Set A", nlp = nlp_A, overlap = overlap_A, set_size, padj = padj_A),
    j |> transmute(label, class, set = "Set B", nlp = nlp_B, overlap = overlap_B, set_size, padj = padj_B)
  ) |> mutate(set = factor(set, levels = c("Set A","Set B")),
              txt = ifelse(overlap > 0, sprintf("%d/%d\nq=%.2g", overlap, set_size, ifelse(is.na(padj), 1, padj)), ""),
              sig = !is.na(padj) & padj < ORA_Q)
  long$xpos <- as.numeric(long$set)
  p <- ggplot(long, aes(set, label)) +
    geom_tile(aes(fill = nlp), colour = "grey85", width = 0.98, height = 0.94) +
    geom_tile(data = subset(long, sig), fill = NA, colour = "black", width = 0.98, height = 0.94, linewidth = 0.5) +
    geom_text(aes(label = txt), size = 2.5, colour = "grey10", lineheight = 0.85) +
    scale_fill_gradient(low = "white", high = "#B2182B", name = "-log10 q") +
    labs(title = sprintf("%s - %s: Set A vs Set B over-representation", agent, db),
         subtitle = "each column = enrichment of that SET in the pathway.  cell: overlap/set-size, q.  border: q<0.25.",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(axis.text.y = element_text(size = 7), panel.grid = element_blank(),
          plot.title.position = "plot", plot.title = element_text(hjust = 0),
          plot.subtitle = element_text(size = 6.5), plot.margin = margin(6,6,6,6))
  h <- max(2.4, 0.30 * nlevels(long$label) + 1.2)
  ggsave(file.path(out_dir, sprintf("AvsB_ORA_%s_%s.png", agent, db)), p, width = 7.5, height = h, dpi = 200, limitsize = FALSE)
  ggsave(file.path(out_dir, sprintf("AvsB_ORA_%s_%s.pdf", agent, db)), p, width = 7.5, height = h, limitsize = FALSE)
}

# ========================= main =========================
for (agent in AGENTS) {
  setA <- read_set(SET_FILES[[agent]]$A); setB <- read_set(SET_FILES[[agent]]$B)
  if (!length(setA) && !length(setB)) { message("[", agent, "] no set genes - skipped"); next }
  message(sprintf("[%s] Set A: %d | Set B: %d", agent, length(setA), length(setB)))
  out1 <- file.path(OUT_ROOT, agent, "option1_shift"); dir.create(out1, showWarnings = FALSE, recursive = TRUE)
  out2 <- file.path(OUT_ROOT, agent, "option2_AvsB"); dir.create(out2, showWarnings = FALSE, recursive = TRUE)
  s1 <- list(); s2 <- list()
  for (db in DATABASES) {
    w <- tryCatch(build_shift(agent, db, setA, setB), error = function(e) { message("  shift[",db,"]: ", conditionMessage(e)); NULL })
    if (!is.null(w)) {
      plot_shift(w, agent, db, out1)
      s1[[db]] <- w |> transmute(collection = db, pathway, onset_class,
                                 NES_worker = NES_w, q_worker = padj_w, p_worker = pval_w, n_setA_worker = n_A,
                                 NES_disease = NES_d, q_disease = padj_d, n_setB_disease = n_B,
                                 worker_to_disease_delta = NES_d - NES_w,
                                 pathway_size_worker = size_w, pathway_size_disease = size_d,
                                 setA_genes = A_genes, setB_genes = B_genes)
    }
    j <- tryCatch(build_avb(agent, db, setA, setB), error = function(e) { message("  AvsB[",db,"]: ", conditionMessage(e)); NULL })
    if (!is.null(j)) {
      plot_avb(j, agent, db, out2)
      s2[[db]] <- j |> transmute(collection = db, pathway, class, set_size,
                                 overlap_A, padj_A, overlap_B, padj_B)
      message(sprintf("  AvsB[%s]: %d (A:%d shared:%d B:%d)", db, nrow(j),
                      sum(j$class=="A-specific"), sum(j$class=="shared"), sum(j$class=="B-specific")))
    }
  }
  if (length(s1)) readr::write_csv(bind_rows(s1), file.path(out1, sprintf("shift_%s_ALL.csv", agent)))
  if (length(s2)) readr::write_csv(bind_rows(s2), file.path(out2, sprintf("AvsB_ORA_%s_ALL.csv", agent)))
}
message("\nDone. option1_shift/ = worker-vs-disease per set; option2_AvsB/ = Set A vs Set B enrichment.")