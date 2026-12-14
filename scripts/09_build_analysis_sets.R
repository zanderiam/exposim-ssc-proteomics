# ============================================================================
# build_analysis_sets.R
# Pre-assembly step for the EXPOSIM/SSc prioritisation analysis.
#
# PURPOSE. Assemble, per exposure (silica / solvent / coexposure), two analysis
# sets for downstream ORA and STRING, joining three sources on the protein
# accession (pg / PG.ProteinGroups) so that FDR is taken from the ORIGINAL
# per-axis limma runs and never recomputed on a subset (BH adjustment is only
# valid against the full test count).
#
# SOURCES (per exposure):
#   1. biplot_<agent>.csv      - gene, per-axis logFC, per-axis NOMINAL p, category.
#                                The category vocabulary is the single source of
#                                truth for zone membership.
#   2. limma_worker_..._<agent>.csv - worker-axis limma; adj.P.Val = worker FDR.
#   3. limma_SSc_..._<agent>.csv     - disease-axis limma; adj.P.Val = disease FDR.
#      (disease is the SAME SSc-vs-CTRL contrast for every agent - shared file.)
#   4. mediator_<agent>.xlsx   - mediator pool; carries concordance / specificity /
#                                dose / priority etc. Joined for the extra columns.
#
# SET DEFINITIONS:
#   SET A  (primary; exposure-perturbed universe, for ORA + STRING):
#       = mediator-categorised proteins  (category in the three mediator classes;
#         membership by NOMINAL p, as in the biplot, with per-axis FDR flags carried)
#       UNION worker-exposure-only proteins passing WORKER FDR < 0.05.
#     Rationale: every protein the exposure perturbs on the worker axis, plus the
#     mediation candidates. This is the set whose enriched pathways anchor in-vitro
#     validation. Pooling disease-only here would drown the exposure signal in
#     disease-state biology, so it is kept OUT.
#
#   SET B  (contrast; disease-specific, for a SEPARATE ORA + STRING run):
#       = category == "disease-only" AND disease FDR < 0.05.
#     Rationale: disease biology the exposure does NOT touch - used to argue
#     specificity of Set A, never merged into it.
#
# MEMBERSHIP RULE:
#   - Set A worker-only arm: WORKER FDR < 0.05 (strict; these are the robust
#     exposure-response proteins).
#   - Set A mediator arm: nominal (already curated), FDR flags carried per axis.
#   - Set B: DISEASE FDR < 0.05.
#   The FIGURE downstream uses nominal p for overlap-zone membership and offers an
#   FDR<0.05 toggle; every protein therefore carries BOTH nominal p and true FDR
#   per axis so the toggle acts on real values.
#
# OUTPUT (per agent, under results/sets/<agent>/):
#   setA_mediator_plus_workeronly_<agent>.csv - gene + joined columns + set flags
#   setB_disease_only.csv
#   assembled_full.csv                  - ALL 462 proteins with joined FDRs,
#                                         categories, nominal p, logFCs, and set
#                                         membership flags (this is what the figure
#                                         builder will consume later).
# ============================================================================

suppressPackageStartupMessages({ library(readxl) })

# ---------------------------------------------------------------------------
# USER SETTINGS - one entry per exposure. Disease limma is SHARED (same file).
# ---------------------------------------------------------------------------
DISEASE_LIMMA <- "results/proteomics/limma_SSc_unexp_vs_CTRL.csv"   # shared across all agents

agents <- list(
  silica = list(
    biplot       = "results/proteomics/biplot_silica.csv",
    worker_limma = "results/proteomics/stage2_crystalline_silica/limma_worker_exp_vs_CTRL.csv",
    mediator     = "results/proteomics/mediator_silica.csv"
  )
   ,solvent = list(
     biplot       = "results/proteomics/biplot_solvent.csv",
     worker_limma = "results/proteomics/stage2_solvents/limma_worker_exp_vs_CTRL.csv",
     mediator     = "results/proteomics/mediator_solvent.csv"
   ),
   coexposure = list(
     biplot       = "results/proteomics/biplot_coexposure.csv",
     # Co-exposure has no dedicated worker-exposure contrast (workers are not
     # co-exposed), so the Set A worker-only arm is not well defined here. The
     # silica worker contrast is used as a stand-in; drop or redefine it if the
     # co-exposure worker-only arm is not wanted.
     worker_limma = "results/proteomics/stage2_crystalline_silica/limma_worker_exp_vs_CTRL.csv",
     mediator     = "results/proteomics/mediator_coexposure.csv"
   )
)

output_root <- "results/sets"

FDR_CUTOFF_WORKER  <- 0.05   # Set A worker-only arm
FDR_CUTOFF_DISEASE <- 0.05   # Set B disease-only

MEDIATOR_CATEGORIES <- c("disease+worker", "disease+exposure",
                         "disease+worker+exposure")
WORKER_ONLY_CATEGORY <- "worker-exposure-only"
DISEASE_ONLY_CATEGORY <- "disease-only"

# ---------------------------------------------------------------------------
dir.create(output_root, showWarnings = FALSE, recursive = TRUE)

read_any <- function(path) {
  ext <- tolower(tools::file_ext(path))
  if (ext %in% c("xlsx", "xls"))
    as.data.frame(readxl::read_excel(path), check.names = FALSE)
  else read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}

# disease limma read once (shared)
if (!file.exists(DISEASE_LIMMA))
  stop("Disease limma not found: ", DISEASE_LIMMA, call. = FALSE)
dis_lim <- read.csv(DISEASE_LIMMA, stringsAsFactors = FALSE, check.names = FALSE)
stopifnot("PG.ProteinGroups" %in% names(dis_lim), "adj.P.Val" %in% names(dis_lim))
disease_fdr <- setNames(dis_lim$adj.P.Val, dis_lim$PG.ProteinGroups)
disease_lfc_limma <- setNames(dis_lim$logFC, dis_lim$PG.ProteinGroups)

assemble_agent <- function(agent, cfg) {
  cat("\n#### ", agent, " ####\n", sep = "")
  for (f in c(cfg$biplot, cfg$worker_limma, cfg$mediator))
    if (!file.exists(f)) { message("  MISSING: ", f, " - skipping ", agent);
      return(invisible(NULL)) }
  
  bp  <- read.csv(cfg$biplot, stringsAsFactors = FALSE, check.names = FALSE)
  wl  <- read.csv(cfg$worker_limma, stringsAsFactors = FALSE, check.names = FALSE)
  med <- read_any(cfg$mediator)
  
  stopifnot("pg" %in% names(bp), "gene" %in% names(bp), "category" %in% names(bp))
  stopifnot("PG.ProteinGroups" %in% names(wl), "adj.P.Val" %in% names(wl))
  
  worker_fdr <- setNames(wl$adj.P.Val, wl$PG.ProteinGroups)
  
  # ---- assemble the full joined table (all proteins in the biplot) ----
  bp$worker_FDR  <- worker_fdr[bp$pg]
  bp$disease_FDR <- disease_fdr[bp$pg]
  # carry the worker/disease limma logFC too (authoritative effect sizes)
  bp$worker_logFC_limma  <- setNames(wl$logFC, wl$PG.ProteinGroups)[bp$pg]
  bp$disease_logFC_limma <- disease_lfc_limma[bp$pg]
  
  # report accessions that failed to join (should be none if files align)
  miss_w <- sum(is.na(bp$worker_FDR)); miss_d <- sum(is.na(bp$disease_FDR))
  if (miss_w > 0 || miss_d > 0)
    message("  WARN: ", miss_w, " proteins missing worker FDR, ", miss_d,
            " missing disease FDR (accession mismatch). Flagged, not dropped.")
  
  # per-axis FDR pass flags (true full-proteome BH)
  bp$worker_FDR_pass  <- !is.na(bp$worker_FDR)  & bp$worker_FDR  < FDR_CUTOFF_WORKER
  bp$disease_FDR_pass <- !is.na(bp$disease_FDR) & bp$disease_FDR < FDR_CUTOFF_DISEASE
  
  # ---- set membership flags ----
  bp$is_mediator     <- bp$category %in% MEDIATOR_CATEGORIES
  bp$is_worker_only  <- bp$category == WORKER_ONLY_CATEGORY
  bp$is_disease_only <- bp$category == DISEASE_ONLY_CATEGORY
  
  bp$in_setA <- bp$is_mediator |
    (bp$is_worker_only & bp$worker_FDR_pass)
  bp$in_setB <- bp$is_disease_only & bp$disease_FDR_pass
  
  # NOTE on "disease-only": the biplot category is built on NOMINAL p across all
  # three axes, so "disease-only" ALREADY means disease-significant AND
  # worker-non-significant AND exposure-non-significant. Set B therefore does NOT
  # pull in any worker-nominal-significant protein - those are categorised
  # disease+worker (or worker-only) and land in Set A instead. Set B is the
  # disease-SPECIFIC contrast (disease biology the exposure does not touch), then
  # tightened to disease FDR < 0.05. Assert the exclusivity so a mis-built biplot
  # is caught rather than silently corrupting the contrast:
  if ("p_wrk" %in% names(bp)) {
    leak <- bp$is_disease_only & !is.na(bp$p_wrk) & (bp$p_wrk < 0.05)
    if (any(leak))
      warning(agent, ": ", sum(leak), " 'disease-only' proteins are worker-nominal-",
              "significant (p_wrk<0.05). The biplot category may be mis-built - ",
              "these should be disease+worker, not disease-only. Review before trusting Set B.")
  }
  
  # ---- join mediator-only columns (concordance, specificity, dose, priority) ----
  med_cols <- intersect(c("gene", "sign_concordant_exp_dis",
                          "sign_concordant_wrk_dis", "dose_responsive",
                          "platelet_cytoskeletal_QC", "specificity",
                          "mediator_priority", "fdr_tier",
                          "exposure_FDR", "exposure_FDR_pass"), names(med))
  med_sub <- med[!duplicated(med$gene), med_cols, drop = FALSE]
  assembled <- merge(bp, med_sub, by = "gene", all.x = TRUE, sort = FALSE)
  
  # ---- standardise column names for downstream STRING/ORA compatibility ----
  # STRING build_node_table expects worker_logFC / disease_logFC / exposure_logFC,
  # worker_FDR / disease_FDR / *_FDR_pass, and full_name. Map from biplot names.
  assembled$worker_logFC   <- assembled$lf_wrk
  assembled$disease_logFC  <- assembled$lf_dis
  assembled$exposure_logFC <- assembled$lf_exp
  assembled$worker_p       <- assembled$p_wrk
  assembled$disease_p      <- assembled$p_dis
  assembled$exposure_p     <- assembled$p_exp
  # worker_FDR / disease_FDR already present (from limma join).
  # exposure_FDR / exposure_FDR_pass come from the mediator merge where available.
  if (!"full_name" %in% names(assembled)) assembled$full_name <- assembled$gene
  
  # ---- write outputs ----
  out_dir <- file.path(output_root, agent)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  
  write.csv(assembled, file.path(out_dir, "assembled_full.csv"), row.names = FALSE)
  
  setA <- assembled[assembled$in_setA, , drop = FALSE]
  setB <- assembled[assembled$in_setB, , drop = FALSE]
  write.csv(setA, file.path(out_dir, paste0("setA_mediator_plus_workeronly_", agent, ".csv")),
            row.names = FALSE)
  write.csv(setB, file.path(out_dir, paste0("setB_disease_only_", agent, ".csv")),
            row.names = FALSE)
  
  cat("  assembled: ", nrow(assembled), " proteins\n", sep = "")
  cat("  Set A (mediator + worker-only FDR<", FDR_CUTOFF_WORKER, "): ",
      nrow(setA), " genes",
      "  [mediator ", sum(setA$is_mediator), ", worker-only ",
      sum(setA$is_worker_only), "]\n", sep = "")
  cat("  Set B (disease-only FDR<", FDR_CUTOFF_DISEASE, "): ", nrow(setB),
      " genes\n", sep = "")
  invisible(assembled)
}

for (agent in names(agents))
  assemble_agent(agent, agents[[agent]])

cat("\n================ SETS ASSEMBLED ================\n")
cat("Outputs under: ", output_root, "/<agent>/\n", sep = "")
cat("  setA_mediator_plus_workeronly.csv  -> feed to ORA + STRING (primary)\n")
cat("  setB_disease_only.csv              -> feed to ORA + STRING (contrast)\n")
cat("  assembled_full.csv                 -> all 462 proteins + joined FDRs",
    " (for the prioritisation figure)\n", sep = "")