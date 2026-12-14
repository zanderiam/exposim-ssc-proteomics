# =============================================================================
# run_all.R - orchestrates the EXPOSIM/SSc proteomics + Olink pipeline
# =============================================================================
# Two kinds of step:
#   * Stage 1 (scripts 01-08) is ONE R session. The scripts hand objects to each
#     other in memory, so they are source()d in order in THIS process. Do not run
#     them in separate sessions unless you source 01..0N in order first.
#   * Steps 09-15 were standalone scripts, each with its own library() calls and
#     PARAMS, reading from and writing to disk. They are run here as SEPARATE R
#     processes (via Rscript) so their package namespaces do not collide with
#     Stage 1 or with each other - each in its own process.
#
# Prerequisites:
#   * R packages installed - see R/install_dependencies.R
#   * Input data placed in data/  (see data/README.md). Not shipped with the repo.
#   * Run from the repository root:  Rscript run_all.R
#
# Toggle any stage off by setting its flag to FALSE. Long/networked steps
# (ML, STRING, msigdbr downloads) are flagged so you can run them selectively.
# =============================================================================

RUN <- list(
  stage1_proteomics = TRUE,   # 01-08 (one session): QC -> limma -> biplots/mediators -> exports
  candidate_sets    = TRUE,   # 09 build Set A / Set B
  pathway_matrix    = TRUE,   # 10 pathway shift matrix            (downloads MSigDB)
  candidate_shift   = TRUE,   # 11 candidate-anchored shift + A-vs-B ORA (downloads MSigDB)
  ora_candidates    = TRUE,   # 12 ORA of Set A / Set B            (Bioconductor; KEGG online)
  string_networks   = TRUE,   # 13 STRING PPI networks             (live STRING API)
  ml_separability   = FALSE,  # 14 multivariate ML                 (LONG; opt-in)
  olink             = TRUE    # 15 Olink cytokine arm (independent of the proteomics arm)
)

repo <- normalizePath(".")
S    <- file.path(repo, "scripts")
dir.create(file.path(repo, "results"), showWarnings = FALSE)

run_isolated <- function(path) {
  message("\n==== Rscript ", basename(path), " ====")
  status <- system2("Rscript", shQuote(path))
  if (status != 0L)
    warning("Non-zero exit (", status, ") from ", basename(path), call. = FALSE)
  invisible(status)
}

# ---- Stage 1: single shared session (source in order) -----------------------
if (isTRUE(RUN$stage1_proteomics)) {
  message("\n#### STAGE 1 (proteomics) - single session ####")
  stage1 <- sprintf("%02d", 1:8)
  files  <- list.files(S, pattern = sprintf("^(%s)_.*\\.R$",
                       paste(stage1, collapse = "|")), full.names = TRUE)
  files  <- files[order(basename(files))]
  for (f in files) { message("\n---- source ", basename(f), " ----"); source(f, local = FALSE) }
}

# ---- Downstream standalone steps: isolated processes ------------------------
pick <- function(n) list.files(S, pattern = sprintf("^%02d_.*\\.R$", n), full.names = TRUE)[1]

if (isTRUE(RUN$candidate_sets))  run_isolated(pick(9))
if (isTRUE(RUN$pathway_matrix))  run_isolated(pick(10))
if (isTRUE(RUN$candidate_shift)) run_isolated(pick(11))
if (isTRUE(RUN$ora_candidates))  run_isolated(pick(12))
if (isTRUE(RUN$string_networks)) run_isolated(pick(13))
if (isTRUE(RUN$ml_separability)) run_isolated(pick(14))
if (isTRUE(RUN$olink))           run_isolated(pick(15))

message("\n#### run_all.R finished. Outputs under results/. ####")
