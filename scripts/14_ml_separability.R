# =============================================================================
# ml_stage2.R  -  Stage 2: exploratory ML for mechanistic hypothesis generation
# Companion to proteomics_stage1_v2.R (EXPOSIM/EXIMIOUS, SSc x occupational exposure)
#
# PURPOSE
#   This is an EXPLORATORY analysis, not a significance test. The goal is to
#   surface proteins and pathways worth following up ex vivo as candidate
#   mechanisms of exposure-associated SSc - not to prove anything at FDR. The DE
#   pipeline already establishes that within-SSc exposure signal is diffuse and
#   does not survive per-protein correction; this pipeline asks the complementary
#   multivariate question (do groups separate in proteomic space, and on which
#   features) and provides gate-independent rankings for candidate selection.
#
# CONTRASTS (built here from raw exposure scores + cohort labels; see the INPUT
# CONTRACT in the load section below for exact column requirements)
#   Exposure axis (disease held constant):
#     SSc_exp_vs_SSc_unexp   - exposed vs unexposed patients, per agent
#     WDS_vs_CTRL            - exposed workers vs controls, per agent
#   Disease reference:
#     SSc_unexp_vs_CTRL      - the positive control (should separate)
#   Cross-stratum (flagged CONFOUNDED, descriptive only):
#     SSc_exp_vs_WDS         - varies disease AND exposure, per agent
#   Agents: any / crystalline_silica / solvents / combined. Each contrast is
#   floor-gated (skipped if the smaller arm < min_class_n_ml) and flagged
#   low_confidence if the smaller arm < low_conf_n.
#
# ARM DEFINITIONS
#   Unexposed arm  = occupationally_exposed_or_not == 0  (study design flag)
#   Exposed arm    = JEM agent score >= 0.5              (at-risk cutoff)
#   Controls       = cohort_specific == "CONTROL"        (label, never inferred)
#   In this JEM, NA means "not exposed to that agent" and is treated as 0.
#
# PER CONTRAST
#   1. Nested CV separability gate (leak-safe residualization fit on train only;
#      adaptive folds for small arms; label-permutation null). This is a group-
#      separability read, never individual prediction. A contrast is GATE FAILED
#      when it does not beat chance - its ML rankings are then not informative.
#   2. Feature ranking: forest SHAP importance + LASSO selection stability, plus a
#      signed per-protein t (exposed vs unexposed). Leads rank by the ML score
#      when the gate passes, and by |signed t| when it fails - so gate-failed
#      contrasts still surface the largest group differences as candidates.
#   3. Group-level tests: sPLS-DA (CV error + permutation null) and PERMANOVA
#      (paired with betadisper to flag dispersion-driven results).
#   4. Pathway layer, matched to the DE GSA_PARAMS: fgsea (Hallmark FDR-primary,
#      Reactome nominal), ORA on stable leads, ssGSEA. Signed t is the ranking.
#   5. DALEX ALE effect profiles (only for gate-passing contrasts).
#   6. Pathway-level classifier: the same gate/SHAP machinery on ssGSEA scores, so
#      a diffuse signal that no single protein carries can surface once aggregated.
#
# BUCKETS (ML-native, assigned AFTER all contrasts from collected SHAP, gate-aware)
#   disease_driven / exposure_driven / shared / background - by which contrasts a
#   protein discriminates. Gate-failed contrasts are excluded from assignment.
#
# COVARIATES: residualize on age + sex + current_smoker only (cohort excluded -
#   near-collinear with disease; treatment covariates excluded as mediators).
#
# OUTPUTS -> PARAMS$out_dir: contrast_summary.csv (start here), leads_<contrast>.csv,
#   pathway_leads_<contrast>.csv, fgsea/ora/ssgsea/effects/splsda_loadings CSVs,
#   figures/, ml_stage2_results.rds.
# =============================================================================

suppressPackageStartupMessages({
  library(glmnet)        # penalized multinomial
  library(ranger)        # random forest (multinomial tasks)
  library(fastshap)      # SHAP
  library(pROC)          # AUC
  library(dplyr)
  have_ordinalNet    <- requireNamespace("ordinalNet",    quietly = TRUE)
  have_ordinalForest <- requireNamespace("ordinalForest", quietly = TRUE)
  have_mixOmics      <- requireNamespace("mixOmics",      quietly = TRUE)  # sPLS-DA
  have_vegan         <- requireNamespace("vegan",         quietly = TRUE)  # PERMANOVA + betadisper
  have_ggplot        <- requireNamespace("ggplot2",       quietly = TRUE)
  have_future        <- requireNamespace("future",        quietly = TRUE) &&
    requireNamespace("furrr",         quietly = TRUE)
  have_fgsea         <- requireNamespace("fgsea",         quietly = TRUE)
  have_msigdbr       <- requireNamespace("msigdbr",       quietly = TRUE)
  have_gsva          <- requireNamespace("GSVA",          quietly = TRUE)  # ssGSEA
  have_progressr     <- requireNamespace("progressr",     quietly = TRUE)  # parallel-safe progress
  have_DALEX         <- requireNamespace("DALEX",         quietly = TRUE)  # ALE/PDP effect profiles
})

# -----------------------------------------------------------------------------
# PARAMS
# -----------------------------------------------------------------------------
PARAMS <- list(
  input_rds        = "results/proteomics/ml_stage2_input.rds",
  
  # CHECKPOINT / RESUME: the ML run saves results to <out_dir>/ml_stage2_results.rds.
  # Set resume_from_rds = TRUE to SKIP the ML entirely and reload that file, then
  # run only the downstream blocks (buckets, biplots, union, clusterProfiler) -
  # so you can iterate on visualisation/enrichment without the multi-hour ML.
  # The input RDS (expr/meta/exposure) is still loaded; contrasts + biplots need it.
  resume_from_rds  = TRUE,
  out_dir          = "results/ml",
  seed             = 20260717,
  
  resid_covars     = c("age", "sex", "current_smoker"),  # cohort deliberately excluded
  
  # Treatment covariates for the _txadj SENSITIVITY twins (within-SSc only).
  # Deliberately NOT in the primary fit: treatment is downstream of disease
  # (mediator/collider on the exposure->disease axis), so adjusting for it in the
  # primary model biases the exposure estimate toward null. The _txadj twin checks
  # robustness of a lead to treatment without letting treatment define the result.
  tx_covars        = c("corticosteroid_use", "immunosuppressant_use"),
  
  min_class_n_ml   = 8,      # ML floor: skip a task whose smallest class is below this
  low_conf_n       = 15,     # contrasts with smaller arm < this run but are flagged low_confidence
  min_per_fold     = 2,      # adaptive CV: reduce folds so each keeps >= this many of the small class
  gate_margin      = 0.02,   # bacc <= chance + this (or perm p >= 0.05) => gate failed
  
  outer_folds      = 5,
  outer_repeats    = 5,
  inner_folds      = 5,
  n_perm           = 200,    # label-permutation null for the gate; 0 to skip
  
  boot_nboot       = 500,    # penalized-selection stability resamples
  lasso_lambda     = "lambda.1se",
  stable_thr       = 0.60,
  
  rf_trees         = 3000,
  ord_forest_sets  = 1000,   # ordinalForest: number of candidate score sets
  shap_nsim        = 100,
  
  shap_top_frac    = 0.25,
  
  # clusterProfiler / biplot enrichment blocks use their OWN FDR threshold (looser,
  # exploratory) - this does NOT affect fgsea or anything else in the pipeline.
  pathway_fdr      = 0.25,
  biplot_top_label = 25,       # top proteins labelled per biplot
  biplot_nominal_p = 0.05,     # nominal-p cut for biplot significance categories
  cp_ora_top_frac  = 0.10,     # ORA gene list = top this frac by |signed t| per contrast
  cp_min_gs        = 8,        # skip gene sets under this many genes
  
  # BIPLOT CROSS-REFERENCE: directory holding the DE-side biplot_<tag>.csv files
  # (from biplot_de). ML biplots are cross-referenced against these by gene symbol.
  limma_biplot_dir = "results/proteomics",
  
  # group-level layer
  splsda_ncomp     = 2,      # sPLS-DA components
  splsda_keepX     = c(25, 25),  # proteins kept per component (sparse selection)
  splsda_folds     = 5,      # perf() CV folds
  splsda_nrepeat   = 20,     # perf() CV repeats
  perm_permanova   = 999,    # PERMANOVA / betadisper permutations
  
  # figures
  make_figures     = TRUE,
  fig_dir          = "figures",
  fig_device       = "pdf",  # "pdf" for publication, "png" for quick viewing
  fig_dpi          = 300,
  fig_n_leads      = 20,     # proteins shown in ranked lead plots
  
  # DALEX effect profiles (only for contrasts clearing the separability gate)
  run_dalex        = TRUE,
  dalex_n_proteins = 6,      # top-SHAP proteins profiled
  dalex_type       = "accumulated",  # "accumulated" (ALE) or "partial" (PDP)
  dalex_grid       = 30,     # grid points per profile
  
  # parallelization across contrasts
  parallel         = TRUE,
  n_workers        = NULL,   # NULL -> detectCores()-1, capped at 6 to limit RAM
  
  # pathway analysis (fgsea/ORA/ssGSEA) - matched to the DE GSA_PARAMS
  run_pathways     = TRUE,
  fgsea_minSize    = 5,        # DE value (not 15); plasma coverage is sparse
  fgsea_maxSize    = 500,
  fgsea_eps        = 0,        # fgseaMultilevel arbitrary precision
  fdr_thr_path     = 0.10,     # Hallmark = primary FDR layer
  nominal_p_path   = 0.05,     # Reactome = nominal/exploratory layer
  min_overlap_warn = 100,      # warn if measured-gene overlap with a collection < this
  filter_ig        = TRUE,     # drop immunoglobulin genes (dominate plasma GSEA)
  ig_pattern       = "^IG[HKL][VDJC]|^IGH[ADEGM]$|^IGKC$|^IGLC[0-9]*$|^JCHAIN$",
  ora_max_input    = 500,      # cap on ORA input list (background = measured proteins)
  run_ssgsea       = TRUE,     # per-sample ssGSEA enrichment (GSVA), matches DE
  
  # PATHWAY-LEVEL CLASSIFIER: parallel track running the same gate/SHAP/stability
  # machinery on ssGSEA pathway scores instead of individual proteins. A diffuse
  # signal spread thinly across many proteins in one gene set becomes a single
  # strong feature here, so this track can detect what the protein track cannot.
  run_pathway_clf  = TRUE,
  pclf_collections = c("Hallmark", "Reactome")
)

set.seed(PARAMS$seed)
dir.create(PARAMS$out_dir, showWarnings = FALSE, recursive = TRUE)
`%||%` <- function(a, b) if (is.null(a)) b else a   # null-coalesce, base-R safe

if (!have_ordinalNet)
  warning("ordinalNet not installed: ordinal tasks will fall back to glmnet multinomial for selection.")
if (!have_ordinalForest)
  warning("ordinalForest not installed: ordinal tasks will fall back to ranger for the forest/SHAP step.")
if (!have_mixOmics)
  warning("mixOmics not installed: sPLS-DA layer skipped. Install via BiocManager::install('mixOmics').")
if (!have_vegan)
  warning("vegan not installed: PERMANOVA/betadisper skipped. install.packages('vegan').")

# -----------------------------------------------------------------------------
# Load + validate
#
# INPUT CONTRACT (raw-column version): the ML builds all contrasts itself from
# raw exposure scores + disease/cohort labels, so the contrast logic is auditable
# here rather than hidden in the export. Export from v2:
#   saveRDS(list(
#     expr   = t(expr_matrix),    # samples x proteins, post-QC, NOT residualized
#     meta   = meta_df,           # rownames=sample IDs; cols: age, sex, current_smoker,
#                                 #   disease (TRUE/FALSE or "SSc"/"nonSSc"),
#                                 #   cohort_specific (PATIENT/WORKER/CONTROL) - REQUIRED:
#                                 #     controls are identified by LABEL, never inferred
#                                 #     from exposure values (NA there means "not exposed")
#                                 #   occupationally_exposed_or_not (1/0) - REQUIRED:
#                                 #     the study design's exposed/unexposed split. Defines
#                                 #     the UNEXPOSED comparator arm (SSc: 40 unexposed).
#                                 #     JEM scores define the AT-RISK exposed arm instead.
#                                 #   cohort (Ssc/Wds/Ctrl/Miner/Porcelain/Rom_Ctrl) -
#                                 #     optional; used only for the per-contrast cohort
#                                 #     composition / batch-confounding diagnostic.
#     exposure = data.frame(      # rownames = sample IDs, one column per raw agent score
#       row.names = <sample IDs>,
#       crystalline_silica = <numeric JEM score>,   # NA = not exposed to this agent (-> 0)
#       solvents           = <numeric JEM score>
#       # add more agents here; they feed the any/combined definitions automatically
#     )
#   ), "ml_stage2_input.rds")
#
# is_SSc partitions patients from non-patients; cohort_specific identifies
# controls; the binary flag defines unexposed; JEM scores define at-risk. The
# contrast-construction block below applies these rules.
# -----------------------------------------------------------------------------
stopifnot(file.exists(PARAMS$input_rds))
inp  <- readRDS(PARAMS$input_rds)
expr <- as.matrix(inp$expr)
meta <- inp$meta
exposure <- inp$exposure

if (is.null(exposure)) stop("input must contain an 'exposure' data.frame of raw agent scores.")
exposure <- as.data.frame(exposure)
if (!"disease" %in% names(meta))
  stop("meta must contain a 'disease' column (TRUE/FALSE or SSc/nonSSc) to stratify contrasts.")

stopifnot(all(rownames(expr) %in% rownames(meta)))
meta <- meta[rownames(expr), , drop = FALSE]
for (cv in PARAMS$resid_covars)
  if (!cv %in% names(meta)) stop("residualization covariate missing from meta: ", cv)

# Impute missing covariates so model.matrix does not silently drop rows (which
# would misalign residualization). Nuisance covariates only, so imputation is
# benign - median for numeric, mode for categorical. Reported for transparency.
for (cv in PARAMS$resid_covars) {
  col <- meta[[cv]]
  na_n <- sum(is.na(col))
  if (na_n == 0) next
  if (is.numeric(col)) {
    fillv <- median(col, na.rm = TRUE)
    meta[[cv]][is.na(col)] <- fillv
    cat(sprintf("Imputed %d missing '%s' with median %.3g.\n", na_n, cv, fillv))
  } else {
    tb <- sort(table(col), decreasing = TRUE)
    fillv <- names(tb)[1]
    meta[[cv]][is.na(col)] <- fillv
    cat(sprintf("Imputed %d missing '%s' with mode '%s'.\n", na_n, cv, fillv))
  }
}

# Treatment covariates (used only in _txadj twins): coerce to factor but do NOT
# impute - missing treatment is dropped per-contrast in the twin, so NAs must
# survive to that point rather than being mode-filled here.
for (cv in intersect(PARAMS$tx_covars, names(meta)))
  meta[[cv]] <- factor(toupper(trimws(as.character(meta[[cv]]))))

# normalize the disease flag to a logical is_SSc
meta$is_SSc <- if (is.logical(meta$disease)) {
  meta$disease
} else {
  d <- tolower(as.character(meta$disease))
  grepl("ssc", d) & !grepl("non", d)
}

# ---- CONTROL identification comes from the COHORT LABEL, not from exposure ----
# v2 derives cohort_specific (PATIENT/WORKER/CONTROL) from the explicit COHORT
# column. Controls are controls because they are labelled so - never because
# their exposure scores look low. In this JEM, NA means "not exposed to this
# agent" (e.g. wood_dust is NA for every worker), so inferring control status
# from exposure values is impossible and was producing empty CTRL arms.
if (!"cohort_specific" %in% names(meta))
  stop("meta must contain 'cohort_specific' (PATIENT/WORKER/CONTROL) exported from v2.\n",
       "  Without it, controls cannot be distinguished from exposed workers.\n",
       "  Add cohort_specific to the ml_stage2_input.rds export.")
cs <- toupper(trimws(as.character(meta$cohort_specific)))
meta$is_CTRL   <- cs == "CONTROL"
meta$is_WORKER <- cs == "WORKER"
cat(sprintf("Cohort labels: PATIENT=%d  WORKER=%d  CONTROL=%d\n",
            sum(cs == "PATIENT", na.rm = TRUE), sum(meta$is_WORKER, na.rm = TRUE),
            sum(meta$is_CTRL, na.rm = TRUE)))

# ---- BINARY EXPOSURE FLAG defines the UNEXPOSED comparator ----
# occupationally_exposed_or_not is the study design's own exposed/unexposed
# split (SSc: 40 unexposed / 37 exposed). It defines who counts as an unexposed
# comparator. The JEM agent scores define who is AT-RISK for a specific agent
# (>= 0.5). The two answer different questions and are used for different arms:
#   unexposed arm  = flag == 0
#   exposed arm    = JEM >= 0.5 on the target agent
# A subject flagged exposed but below 0.5 on every agent belongs to NO arm.
flag_col <- intersect(c("occupationally_exposed_or_not", "exposed_bin", "occupationally_exposed"),
                      names(meta))
if (!length(flag_col))
  stop("meta must contain the binary exposure flag 'occupationally_exposed_or_not'.\n",
       "  It defines the unexposed comparator; JEM scores alone give a stricter,\n",
       "  smaller group that does not match the study design.")
meta$exposed_flag <- suppressWarnings(as.integer(as.character(meta[[flag_col[1]]])))
cat(sprintf("Binary exposure flag ('%s'): exposed=%d  unexposed=%d  NA=%d\n",
            flag_col[1], sum(meta$exposed_flag == 1, na.rm = TRUE),
            sum(meta$exposed_flag == 0, na.rm = TRUE), sum(is.na(meta$exposed_flag))))
cat(sprintf("  within SSc: exposed=%d  unexposed=%d\n",
            sum(meta$exposed_flag == 1 & meta$is_SSc, na.rm = TRUE),
            sum(meta$exposed_flag == 0 & meta$is_SSc, na.rm = TRUE)))

# Align exposure to expr. In this JEM, NA means "not exposed to this agent"
# (e.g. wood_dust is NA for all workers) - it is NOT missing data. So NA is
# treated as 0 throughout. Controls are additionally forced to 0 on every agent
# from their COHORT LABEL, independent of what the exposure table holds.
exposure <- exposure[rownames(expr), , drop = FALSE]
rownames(exposure) <- rownames(expr)
n_na <- sum(is.na(as.matrix(exposure)))
exposure[is.na(exposure)] <- 0
cat(sprintf("Exposure: %d NA cells treated as 0 (JEM encoding: NA = not exposed).\n", n_na))
if (any(meta$is_CTRL)) {
  exposure[meta$is_CTRL, ] <- 0
  cat(sprintf("Forced %d labelled CONTROL subjects to 0 on all agents.\n", sum(meta$is_CTRL)))
}

# syntactic protein names for the modeling engines; map back for all reporting
orig_names <- colnames(expr)
safe_names <- make.names(orig_names, unique = TRUE)
name_map   <- setNames(orig_names, safe_names)   # safe -> original
colnames(expr) <- safe_names
unsanitize <- function(x) ifelse(x %in% names(name_map), name_map[x], x)

cat(sprintf("Loaded %d samples x %d proteins; agents: %s\n",
            nrow(expr), ncol(expr), paste(names(exposure), collapse = ", ")))

# -----------------------------------------------------------------------------
# CONTRAST CONSTRUCTION from raw exposure scores.
#
# Rules:
#   floor  = 0.1  (below this on an agent = unexposed to that agent)
#   atrisk = 0.5  (at/above this = EXPOSED; this is the exposed cutoff)
#   The low band [0.1, 0.5) is DROPPED: those subjects are neither exposed
#     (< 0.5) nor a clean unexposed comparator (>= floor), so they are NA.
#   globally unexposed comparator = below floor 0.1 on ALL agents.
#   Agent "exposed" definitions (all at the 0.5 cutoff):
#     any       : >= 0.5 on ANY agent
#     <agent>   : >= 0.5 on that agent (any-of-target: other-agent status ignored)
#     combined  : >= 0.5 on silica AND >= 0.5 on solvents (dual at-risk)
#   Comparator "unexposed" is ALWAYS globally unexposed (< 0.1 on all agents).
#
# Contrast types:
#   SSc_exp_vs_SSc_unexp  (patients; clean exposure axis)   x each agent
#   WDS_vs_CTRL           (non-patients; clean exposure axis) x each agent
#   SSc_unexp_vs_CTRL     (disease reference; no agent split) once
#   SSc_exp_vs_WDS        (CONFOUNDED cross-stratum; descriptive) x each agent
# -----------------------------------------------------------------------------
FLOOR <- 0.1; ATRISK <- 0.5
agents <- names(exposure)

# NAs were already converted to 0 at load (JEM: NA = not exposed), so these are
# straightforward comparisons. Exposed = at/above the 0.5 cutoff.
ge <- function(v, thr) !is.na(v) & v >= thr
lt_known <- function(v, thr) !is.na(v) & v < thr

exposed_mask <- function(agent) {
  if (agent == "any")
    return(Reduce(`|`, lapply(agents, function(a) ge(exposure[[a]], ATRISK))))
  if (agent == "combined") {
    need <- intersect(c("crystalline_silica","solvents"), agents)
    if (length(need) < 2) return(rep(FALSE, nrow(exposure)))
    return(Reduce(`&`, lapply(need, function(a) ge(exposure[[a]], ATRISK))))
  }
  ge(exposure[[agent]], ATRISK)          # at-risk on target agent (>= 0.5)
}


# Diagnostic: per-agent band counts, split by disease stratum, so it is obvious
# which arm limits each contrast (e.g. large silica-exposed but small globally-
# unexposed comparator). Printed once up front.
cat("\nExposure band breakdown (at-risk >= 0.5, low [0.1,0.5) DROPPED, unexp < 0.1):\n")
for (a in agents) {
  v <- exposure[[a]]
  for (grp in c("PATIENT", "WORKER", "CONTROL")) {
    sel <- switch(grp, PATIENT = meta$is_SSc, WORKER = meta$is_WORKER, CONTROL = meta$is_CTRL)
    atr <- sum(ge(v, ATRISK) & sel, na.rm = TRUE)
    low <- sum(ge(v, FLOOR) & lt_known(v, ATRISK) & sel, na.rm = TRUE)
    une <- sum(lt_known(v, FLOOR) & sel, na.rm = TRUE)
    if (atr + low > 0 || grp == "CONTROL")
      cat(sprintf("  %-45s %-8s at-risk=%d  low(dropped)=%d  unexp=%d\n", a, grp, atr, low, une))
  }
}
cat(sprintf("  SSc unexposed comparator (flag == 0): %d\n",
            sum(!is.na(meta$exposed_flag) & meta$exposed_flag == 0 & meta$is_SSc)))
cat(sprintf("  labelled CONTROL pool: %d\n", sum(meta$is_CTRL, na.rm = TRUE)))
# subjects flagged exposed but below the 0.5 at-risk cutoff on EVERY agent -
# these belong to no arm (not unexposed by design, not at-risk by JEM)
any_atrisk <- Reduce(`|`, lapply(agents, function(a) ge(exposure[[a]], ATRISK)))
orphan <- !is.na(meta$exposed_flag) & meta$exposed_flag == 1 & !any_atrisk
cat(sprintf("  flagged exposed but below %.1f on all agents (in NO arm): SSc=%d  WORKER=%d\n",
            ATRISK, sum(orphan & meta$is_SSc), sum(orphan & meta$is_WORKER)))

# Build a labelled grouping vector (2-level factor, NA = excluded) for one contrast.
make_grouping <- function(ctype, agent) {
  ex  <- exposed_mask(agent)                  # JEM: at-risk (>=0.5) on the agent
  unexp <- !is.na(meta$exposed_flag) & meta$exposed_flag == 0   # design: unexposed
  pos_lvl <- NA; neg_lvl <- NA
  grp <- rep(NA_character_, nrow(expr)); names(grp) <- rownames(expr)
  if (ctype == "SSc_exp_vs_SSc_unexp") {
    grp[meta$is_SSc & ex]    <- "SSc_exp"
    grp[meta$is_SSc & unexp] <- "SSc_unexp"
    pos_lvl <- "SSc_exp"; neg_lvl <- "SSc_unexp"
  } else if (ctype == "WDS_vs_CTRL") {
    # WDS = labelled WORKER at-risk on this agent; CTRL = labelled CONTROL.
    grp[meta$is_WORKER & ex] <- "WDS"
    grp[meta$is_CTRL]        <- "CTRL"
    pos_lvl <- "WDS"; neg_lvl <- "CTRL"
  } else if (ctype == "SSc_unexp_vs_CTRL") {
    grp[meta$is_SSc & unexp] <- "SSc_unexp"
    grp[meta$is_CTRL]        <- "CTRL"
    pos_lvl <- "SSc_unexp"; neg_lvl <- "CTRL"
  } else if (ctype == "SSc_exp_vs_WDS") {
    grp[meta$is_SSc    & ex] <- "SSc_exp"
    grp[meta$is_WORKER & ex] <- "WDS"
    pos_lvl <- "SSc_exp"; neg_lvl <- "WDS"
  }
  list(grp = factor(grp, levels = c(neg_lvl, pos_lvl)), pos = pos_lvl, neg = neg_lvl)
}

# Assemble the registry programmatically.
agent_defs <- c("any", intersect(c("crystalline_silica","solvents"), agents), "combined")
registry <- list()
add_task <- function(label, ctype, agent, confounded = FALSE,
                     covars = PARAMS$resid_covars, txadj = FALSE) {
  g <- make_grouping(ctype, agent)
  # within-disease: both arms share disease state (exposure axis held clean of the
  # disease axis). Recorded per contrast and reported in the summary table.
  within_disease <- ctype %in% c("SSc_exp_vs_SSc_unexp", "WDS_vs_CTRL")
  registry[[length(registry) + 1]] <<- list(
    label = label, type = "binary_contrast", ctype = ctype, agent = agent,
    grouping = g$grp, pos = g$pos, neg = g$neg, confounded = confounded,
    within_disease = within_disease, covars = covars, txadj = txadj)
}
for (a in agent_defs) add_task(sprintf("SSc_exp_vs_SSc_unexp__%s", a), "SSc_exp_vs_SSc_unexp", a)
for (a in agent_defs) add_task(sprintf("WDS_vs_CTRL__%s", a), "WDS_vs_CTRL", a)
add_task("SSc_unexp_vs_CTRL", "SSc_unexp_vs_CTRL", "none")
for (a in agent_defs) add_task(sprintf("SSc_exp_vs_WDS__%s", a), "SSc_exp_vs_WDS", a, confounded = TRUE)

# _txadj SENSITIVITY twins: within-SSc exposure contrasts refit ALSO adjusting
# for treatment. Only SSc_exp_vs_SSc_unexp qualifies (both arms are SSc, so
# treatment is defined for everyone). Treatment covariates are appended to the
# base set; patients missing treatment are dropped from the twin only (handled
# in run_task), leaving the primary fit at full n.
tx_present <- all(PARAMS$tx_covars %in% names(meta))
if (tx_present) {
  for (a in agent_defs)
    add_task(sprintf("SSc_exp_vs_SSc_unexp__%s_txadj", a), "SSc_exp_vs_SSc_unexp", a,
             covars = c(PARAMS$resid_covars, PARAMS$tx_covars), txadj = TRUE)
} else {
  warning("tx_covars (", paste(PARAMS$tx_covars, collapse=", "),
          ") not in meta - _txadj sensitivity twins skipped.")
}

cat(sprintf("Built %d candidate contrasts (floor-gated at run time).\n", length(registry)))

# -----------------------------------------------------------------------------
# Core helpers
# -----------------------------------------------------------------------------

# Leak-safe residualization: fit lm(covars) on TRAIN rows, subtract from both.
residualize_fit_apply <- function(expr_tr, expr_te, meta_tr, meta_te, covars) {
  mm_tr <- model.matrix(~ ., data = meta_tr[, covars, drop = FALSE])
  mm_te <- model.matrix(~ ., data = meta_te[, covars, drop = FALSE])
  common <- intersect(colnames(mm_tr), colnames(mm_te))
  mm_tr <- mm_tr[, common, drop = FALSE]; mm_te <- mm_te[, common, drop = FALSE]
  XtX_inv <- solve(crossprod(mm_tr) + diag(1e-8, ncol(mm_tr)))
  B <- XtX_inv %*% crossprod(mm_tr, expr_tr)
  list(train = expr_tr - mm_tr %*% B, test = expr_te - mm_te %*% B)
}

strat_folds <- function(y, k) {
  idx <- integer(length(y))
  for (lv in levels(factor(y))) {
    who <- which(y == lv)
    idx[who] <- sample(rep(seq_len(k), length.out = length(who)))
  }
  idx
}

balanced_acc <- function(truth, pred, lvls) {
  recalls <- sapply(lvls, function(l) {
    n <- sum(truth == l); if (n == 0) return(NA_real_)
    sum(truth == l & pred == l) / n
  })
  mean(recalls, na.rm = TRUE)
}

# Multinomial: glmnet (selection baseline) + ranger (forest). k_inner allows the
# caller to shrink inner CV folds for small contrasts.
fit_predict_multinom <- function(Xtr, ytr, Xte, k_inner = NULL) {
  ytr <- droplevels(factor(ytr))
  nf <- k_inner %||% PARAMS$inner_folds
  fam <- if (nlevels(ytr) == 2) "binomial" else "multinomial"
  cvfit <- cv.glmnet(Xtr, ytr, family = fam, alpha = 1,
                     nfolds = nf, type.measure = "class")
  pen_pred <- as.character(predict(cvfit, Xte, s = PARAMS$lasso_lambda, type = "class"))
  df_tr <- data.frame(Xtr, .y = ytr, check.names = FALSE)
  rf <- ranger(dependent.variable.name = ".y", data = df_tr,
               num.trees = PARAMS$rf_trees, probability = TRUE)
  prob <- predict(rf, data.frame(Xte, check.names = FALSE))$predictions
  rf_pred <- colnames(prob)[max.col(prob, ties.method = "first")]
  list(pen_pred = pen_pred, forest_pred = rf_pred, prob = prob)
}

# Ordinal: ordinalNet (penalized proportional-odds) + ordinalForest.
# Falls back to multinomial engines if the ordinal packages are absent.
fit_predict_ordinal <- function(Xtr, ytr, Xte, ordered_levels, k_inner = NULL) {
  ytr <- factor(ytr, levels = ordered_levels, ordered = TRUE); ytr <- droplevels(ytr)
  if (have_ordinalNet && nlevels(ytr) >= 2) {
    fit <- tryCatch(ordinalNet::ordinalNet(Xtr, ytr, family = "cumulative",
                                           link = "logit", parallelTerms = TRUE, nonparallelTerms = FALSE),
                    error = function(e) NULL)
    if (!is.null(fit)) {
      pr <- predict(fit, newx = Xte, type = "class")
      pen_pred <- as.character(factor(ordered_levels[as.integer(pr)],
                                      levels = ordered_levels))
    } else pen_pred <- fallback_multinom_pred(Xtr, ytr, Xte, k_inner)
  } else pen_pred <- fallback_multinom_pred(Xtr, ytr, Xte, k_inner)
  
  if (have_ordinalForest && nlevels(ytr) >= 3) {
    df_tr <- data.frame(Xtr, .y = ytr, check.names = FALSE)
    of <- tryCatch(ordinalForest::ordfor(depvar = ".y", data = df_tr,
                                         nsets = PARAMS$ord_forest_sets, ntreeperdiv = 100,
                                         ntreefinal = PARAMS$rf_trees), error = function(e) NULL)
    if (!is.null(of)) {
      forest_pred <- as.character(predict(of, newdata = data.frame(Xte, check.names = FALSE))$ypred)
    } else forest_pred <- fallback_forest_pred(Xtr, ytr, Xte)
  } else forest_pred <- fallback_forest_pred(Xtr, ytr, Xte)
  
  list(pen_pred = pen_pred, forest_pred = forest_pred, prob = NULL)
}

fallback_multinom_pred <- function(Xtr, ytr, Xte, k_inner = NULL) {
  ytr <- droplevels(factor(ytr, ordered = FALSE))
  nf <- k_inner %||% PARAMS$inner_folds
  fam <- if (nlevels(ytr) == 2) "binomial" else "multinomial"
  cvfit <- cv.glmnet(Xtr, ytr, family = fam, alpha = 1,
                     nfolds = nf, type.measure = "class")
  as.character(predict(cvfit, Xte, s = PARAMS$lasso_lambda, type = "class"))
}
fallback_forest_pred <- function(Xtr, ytr, Xte) {
  df_tr <- data.frame(Xtr, .y = droplevels(factor(ytr, ordered = FALSE)), check.names = FALSE)
  rf <- ranger(dependent.variable.name = ".y", data = df_tr,
               num.trees = PARAMS$rf_trees, probability = TRUE)
  prob <- predict(rf, data.frame(Xte, check.names = FALSE))$predictions
  colnames(prob)[max.col(prob, ties.method = "first")]
}

# ---- nested CV (dispatches on task type) ----
nested_cv <- function(expr, meta, y, type, ordered_levels = NULL,
                      covars = PARAMS$resid_covars) {
  lvls <- if (type == "ordinal") ordered_levels else levels(factor(y))
  n <- length(y); acc_pen <- c(); acc_forest <- c()
  # adaptive outer folds: never more folds than the smaller class can fill while
  # keeping >= min_per_fold of it per fold. Caps at PARAMS$outer_folds.
  min_class <- min(table(droplevels(factor(as.character(y)))))
  k_outer <- max(2, min(PARAMS$outer_folds, floor(min_class / PARAMS$min_per_fold)))
  k_inner <- max(2, min(PARAMS$inner_folds, floor((min_class * (k_outer - 1) / k_outer) / PARAMS$min_per_fold)))
  for (rep in seq_len(PARAMS$outer_repeats)) {
    fold <- strat_folds(y, k_outer)
    for (f in seq_len(k_outer)) {
      te <- which(fold == f); tr <- setdiff(seq_len(n), te)
      rz <- residualize_fit_apply(expr[tr, , drop = FALSE], expr[te, , drop = FALSE],
                                  meta[tr, , drop = FALSE], meta[te, , drop = FALSE],
                                  covars)
      fp <- if (type == "ordinal")
        fit_predict_ordinal(rz$train, y[tr], rz$test, ordered_levels, k_inner)
      else fit_predict_multinom(rz$train, y[tr], rz$test, k_inner)
      acc_pen    <- c(acc_pen,    balanced_acc(as.character(y[te]), fp$pen_pred,    lvls))
      acc_forest <- c(acc_forest, balanced_acc(as.character(y[te]), fp$forest_pred, lvls))
    }
  }
  list(pen_bacc = acc_pen, forest_bacc = acc_forest, k_outer = k_outer, k_inner = k_inner)
}

# ---- full-data feature ranking ----

# Penalized-selection stability via bootstrap (glmnet for both task types here;
# ordinalNet bootstrap is prohibitively slow, and glmnet stability is a fair,
# well-understood selector for the ranking step).
selection_stability <- function(X, y, type) {
  yy <- droplevels(factor(y, ordered = FALSE))
  fam <- if (nlevels(yy) == 2) "binomial" else "multinomial"
  # adaptive inner folds for small contrasts (a bootstrap can thin the rarer class)
  min_class <- min(table(yy))
  nf <- max(2, min(PARAMS$inner_folds, floor(min_class / PARAMS$min_per_fold)))
  p <- ncol(X); freq <- setNames(numeric(p), colnames(X))
  for (b in seq_len(PARAMS$boot_nboot)) {
    bi <- sample(seq_len(nrow(X)), replace = TRUE)
    yb <- droplevels(factor(yy[bi]))
    if (nlevels(yb) < nlevels(yy)) next
    cvb <- tryCatch(cv.glmnet(X[bi, , drop = FALSE], yb, family = fam,
                              alpha = 1, nfolds = nf), error = function(e) NULL)
    if (is.null(cvb)) next
    co <- coef(cvb, s = PARAMS$lasso_lambda)
    nz <- if (is.list(co))
      Reduce(union, lapply(co, function(m) rownames(m)[as.vector(m) != 0]))
    else rownames(co)[as.vector(co) != 0]
    nz <- setdiff(nz, "(Intercept)"); freq[nz] <- freq[nz] + 1
  }
  sort(freq / PARAMS$boot_nboot, decreasing = TRUE)
}

# Forest SHAP importance. ordinalForest for ordinal tasks (score-mapped regression
# under the hood), ranger otherwise. Mean|SHAP| averaged across outputs.
forest_shap <- function(X, y, type, ordered_levels = NULL) {
  Xdf <- data.frame(X, check.names = FALSE)
  if (type == "ordinal" && have_ordinalForest) {
    yy <- factor(y, levels = ordered_levels, ordered = TRUE)
    of <- ordinalForest::ordfor(depvar = ".y",
                                data = data.frame(X, .y = yy, check.names = FALSE),
                                nsets = PARAMS$ord_forest_sets, ntreeperdiv = 100,
                                ntreefinal = PARAMS$rf_trees)
    # SHAP on the numeric latent score prediction (ordinal class index)
    pred_score <- function(object, newdata)
      as.numeric(predict(object, newdata = newdata)$ypred)
    sh <- fastshap::explain(of, X = Xdf, pred_wrapper = pred_score,
                            nsim = PARAMS$shap_nsim, adjust = TRUE)
    imp <- colMeans(abs(as.matrix(sh)))
  } else {
    yy <- droplevels(factor(y, ordered = FALSE))
    rf <- ranger(dependent.variable.name = ".y",
                 data = data.frame(X, .y = yy, check.names = FALSE),
                 num.trees = PARAMS$rf_trees, probability = TRUE)
    classes <- levels(yy)
    per_class <- lapply(classes, function(k) {
      pk <- function(object, newdata) predict(object, data = newdata)$predictions[, k]
      colMeans(abs(as.matrix(fastshap::explain(rf, X = Xdf, pred_wrapper = pk,
                                               nsim = PARAMS$shap_nsim, adjust = TRUE))))
    })
    imp <- Reduce(`+`, per_class) / length(per_class)
  }
  sort(imp, decreasing = TRUE)
}

# -----------------------------------------------------------------------------
# ML-native buckets: classify each protein by WHICH CONTRASTS it discriminates,
# using per-contrast SHAP top-quartile membership. Runs AFTER all contrasts, on
# the collected results. Gate-failed contrasts are EXCLUDED (their SHAP ranks
# noise, so they must not feed the exposure bucket). This intentionally has no
# main-effect vs interaction resolution - SHAP cannot separate those.
#
# Axes (from ctype):
#   exposure axis = within-disease contrasts (SSc_exp_vs_SSc_unexp, WDS_vs_CTRL)
#   disease  axis = disease-crossing contrasts (SSc_unexp_vs_CTRL, SSc_exp_vs_WDS)
# A protein is "high" on an axis if it lands in the top shap_top_frac of SHAP in
# at least one non-gate-failed contrast on that axis.
assign_buckets_ml <- function(results, all_proteins, shap_top_frac) {
  exposure_ctypes <- c("SSc_exp_vs_SSc_unexp", "WDS_vs_CTRL")
  disease_ctypes  <- c("SSc_unexp_vs_CTRL", "SSc_exp_vs_WDS")
  
  high_on_axis <- function(ctypes) {
    hits <- character(0); used <- character(0)
    for (r in results) {
      if (is.null(r) || isTRUE(r$skipped) || is.null(r$shap)) next
      if (!r$ctype %in% ctypes) next
      if (isTRUE(r$txadj)) next                     # sensitivity twins: not primary
      if (isTRUE(r$gate_failed)) next               # exclude noise contrasts
      used <- c(used, r$label)
      n_top <- ceiling(shap_top_frac * length(r$shap))
      hits <- union(hits, unsanitize(names(head(r$shap, n_top))))
    }
    list(hits = hits, contrasts_used = used)
  }
  dis <- high_on_axis(disease_ctypes)
  exp <- high_on_axis(exposure_ctypes)
  
  bucket <- setNames(rep("background", length(all_proteins)), all_proteins)
  bucket[all_proteins %in% dis$hits] <- "disease_driven"
  bucket[all_proteins %in% exp$hits] <- "exposure_driven"
  bucket[all_proteins %in% dis$hits & all_proteins %in% exp$hits] <- "shared"
  
  attr_msg <- sprintf(
    "disease axis from {%s}; exposure axis from {%s}",
    paste(dis$contrasts_used, collapse = ", ") %||% "none",
    paste(exp$contrasts_used, collapse = ", ") %||% "none")
  list(table = data.frame(protein = all_proteins, bucket = unname(bucket),
                          row.names = NULL, stringsAsFactors = FALSE),
       provenance = attr_msg,
       disease_contrasts = dis$contrasts_used,
       exposure_contrasts = exp$contrasts_used)
}

# Min-max normalize a vector to 0..1 (NA-safe); used to combine score components.
mm01 <- function(v) {
  v <- as.numeric(v); r <- range(v, na.rm = TRUE)
  if (diff(r) == 0) return(rep(0, length(v)))
  (v - r[1]) / diff(r)
}

# Build the exploratory lead table for a task: per protein, the equal-weight
# combined score of SHAP importance, LASSO selection stability, and |signed t|
# (effect size). Buckets are assigned globally AFTER all contrasts (ML-native)
# and merged into the saved tables later, so no bucket argument is needed here.
exploratory_table <- function(shap_rank, stability, buckets, all_proteins,
                              signed_t = NULL, t_pval = NULL, gate_failed = FALSE) {
  prot <- unsanitize(names(shap_rank))
  shap_v <- as.numeric(shap_rank)
  stab_v <- stability[names(shap_rank)]; stab_v[is.na(stab_v)] <- 0
  
  # effect-size component: |signed t| (exposed vs unexposed), aligned to prot
  st_v <- if (!is.null(signed_t)) as.numeric(signed_t[prot]) else rep(NA_real_, length(prot))
  eff_v <- abs(st_v); eff_v[is.na(eff_v)] <- 0
  
  score <- (mm01(shap_v) + mm01(stab_v) + mm01(eff_v)) / 3
  df <- data.frame(protein = prot, expl_score = round(score, 3),
                   shap = round(shap_v, 4), stability = round(as.numeric(stab_v), 3),
                   row.names = NULL, stringsAsFactors = FALSE)
  
  # Signed effect columns: the exposed-vs-unexposed difference per protein,
  # independent of whether the classifier separates. These stay meaningful when
  # the gate fails and are the appropriate ranking for hypothesis generation -
  # SHAP on a null model ranks variance (immunoglobulins etc), signed t ranks
  # actual group difference.
  if (!is.null(signed_t)) {
    tp <- if (!is.null(t_pval)) as.numeric(t_pval[prot]) else NA
    df$signed_t   <- round(st_v, 3)
    df$t_nominal_p <- signif(tp, 3)
    df$direction  <- ifelse(is.na(st_v), NA, ifelse(st_v > 0, "up in exposed", "down in exposed"))
    df$abs_t_rank <- rank(-abs(st_v), na.last = "keep", ties.method = "min")
  }
  
  if (!is.null(buckets)) df <- merge(df, buckets, by = "protein", all.x = TRUE)
  
  # Ranking: when the classifier separated, the combined ML score is meaningful.
  # When it did not, rank by |signed t| instead so the table still surfaces the
  # proteins with the largest group difference for follow-up.
  if (isTRUE(gate_failed) && !is.null(signed_t) && any(!is.na(df$signed_t))) {
    df <- df[order(-abs(df$signed_t)), ]
    attr(df, "ranked_by") <- "abs_signed_t (gate failed; ML score not informative)"
  } else {
    df <- df[order(-df$expl_score), ]
    attr(df, "ranked_by") <- "expl_score (SHAP + stability + |signed t|)"
  }
  df
}

# -----------------------------------------------------------------------------
# GROUP-LEVEL LAYER: methods that operate on group structure directly, not by
# predicting individual samples. Both are cross-validated / permutation-tested so
# a convincing-looking separation cannot be taken at face value.
# -----------------------------------------------------------------------------

# sPLS-DA: finds sparse latent axes separating the groups; discriminative proteins
# come from the loadings. perf() gives CROSS-VALIDATED classification error against
# which the in-sample separation is checked - the score plot alone overfits any
# groups, including random ones, so we report CV error + a permutation null.
run_splsda <- function(X, y, label) {
  if (!have_mixOmics) return(NULL)
  y <- droplevels(factor(as.character(y)))
  ncomp <- min(PARAMS$splsda_ncomp, nlevels(y) - 1, ncol(X))
  if (ncomp < 1) return(NULL)
  keepX <- rep(PARAMS$splsda_keepX[1], ncomp)
  fit <- tryCatch(mixOmics::splsda(X, y, ncomp = ncomp, keepX = keepX),
                  error = function(e) NULL)
  if (is.null(fit)) return(NULL)
  
  # adaptive perf folds so small contrasts do not break Mfold CV
  min_class <- min(table(y))
  pfolds <- max(2, min(PARAMS$splsda_folds, floor(min_class / PARAMS$min_per_fold)))
  
  # cross-validated error (the honest performance number)
  pf <- tryCatch(mixOmics::perf(fit, validation = "Mfold",
                                folds = pfolds, nrepeat = PARAMS$splsda_nrepeat,
                                progressBar = FALSE),
                 error = function(e) NULL)
  ber <- NA_real_
  if (!is.null(pf)) {
    # balanced error rate at max component, max.dist (mixOmics default reporting)
    er <- tryCatch(pf$error.rate$BER[, "max.dist"], error = function(e) NULL)
    if (!is.null(er)) ber <- as.numeric(er[length(er)])
  }
  
  # permutation null on the CV balanced error rate
  perm_ber <- NA_real_; perm_p <- NA_real_
  if (PARAMS$n_perm > 0) {
    nb <- numeric(min(PARAMS$n_perm, 200))
    for (i in seq_along(nb)) {
      yp <- sample(y)
      fp <- tryCatch(mixOmics::splsda(X, yp, ncomp = ncomp, keepX = keepX),
                     error = function(e) NULL)
      if (is.null(fp)) { nb[i] <- NA; next }
      pp <- tryCatch(mixOmics::perf(fp, validation = "Mfold",
                                    folds = pfolds, nrepeat = 3,
                                    progressBar = FALSE), error = function(e) NULL)
      nb[i] <- if (!is.null(pp))
        tryCatch(as.numeric(pp$error.rate$BER[nrow(pp$error.rate$BER), "max.dist"]),
                 error = function(e) NA) else NA
    }
    perm_ber <- mean(nb, na.rm = TRUE)
    # lower error = better separation; p = P(null error <= observed)
    perm_p <- (sum(nb <= ber, na.rm = TRUE) + 1) / (sum(!is.na(nb)) + 1)
  }
  
  # discriminative proteins from loadings (union across components), mapped to originals
  load_list <- lapply(seq_len(ncomp), function(k) {
    lv <- mixOmics::selectVar(fit, comp = k)$value
    data.frame(protein = unsanitize(rownames(lv)), comp = k,
               loading = lv[, 1], row.names = NULL)
  })
  loadings <- do.call(rbind, load_list)
  loadings <- loadings[order(-abs(loadings$loading)), ]
  
  cat(sprintf("\n  [sPLS-DA] CV balanced error: %.3f | null error: %.3f | perm p: %.3g\n",
              ber, perm_ber, perm_p))
  cat(sprintf("           (chance BER ~ %.3f; lower observed = real separation)\n",
              1 - 1/nlevels(y)))
  cat("           top discriminative proteins:",
      paste(head(loadings$protein, 8), collapse = ", "), "\n")
  list(ber = ber, perm_ber = perm_ber, perm_p = perm_p, loadings = loadings, ncomp = ncomp)
}

# PERMANOVA: omnibus test of whether group centroids differ in multivariate space.
# Paired with betadisper because PERMANOVA confounds centroid-location differences
# (a real signature) with dispersion differences (one group more variable). A
# significant PERMANOVA with a significant betadisper is suspect.
run_permanova <- function(X, y, label) {
  if (!have_vegan) return(NULL)
  y <- droplevels(factor(as.character(y)))
  d <- dist(X, method = "euclidean")
  ad <- tryCatch(vegan::adonis2(d ~ y, permutations = PARAMS$perm_permanova),
                 error = function(e) NULL)
  bd <- tryCatch(vegan::betadisper(d, y), error = function(e) NULL)
  bd_test <- if (!is.null(bd)) tryCatch(vegan::permutest(bd, permutations = PARAMS$perm_permanova),
                                        error = function(e) NULL) else NULL
  r2 <- p_loc <- p_disp <- NA_real_
  if (!is.null(ad)) { r2 <- ad$R2[1]; p_loc <- ad$`Pr(>F)`[1] }
  if (!is.null(bd_test)) p_disp <- bd_test$tab$`Pr(>F)`[1]
  cat(sprintf("\n  [PERMANOVA] centroid diff: R2=%.3f p=%.3g | dispersion p=%.3g %s\n",
              r2, p_loc, p_disp,
              ifelse(!is.na(p_disp) && p_disp < 0.05,
                     "<- dispersion differs: centroid p is confounded, interpret with care",
                     "<- dispersion homogeneous: centroid difference is clean")))
  list(R2 = r2, p_location = p_loc, p_dispersion = p_disp)
}

# -----------------------------------------------------------------------------
# PATHWAY LAYER: signed per-protein statistic on the SAME residualized data the
# ML used, then fgsea against Reactome + Hallmark. The signed t preserves
# direction (which SHAP cannot), so the bubble plots are comparable to the DE
# pipeline's. SHAP is joined as an unsigned side annotation, not the ranking.
#
# GENE SETS: protein IDs are gene symbols, so they map directly. Reactome and
# Hallmark are loaded once (module-level PATHWAYS) to avoid re-fetching per
# contrast and to keep parallel workers from each hitting msigdbr.
# -----------------------------------------------------------------------------

# Signed moderated-t-like statistic per protein for a 2-group residualized set.
# Uses a simple two-sample t (equal groups, residuals already covariate-adjusted);
# returns a named vector of signed t, positive = higher in the "pos" level.
signed_t_stat <- function(rz, y, pos, neg) {
  yy <- as.character(y)
  ip <- yy == pos; ineg <- yy == neg
  if (sum(ip) < 2 || sum(ineg) < 2)
    return(list(t = setNames(rep(NA_real_, ncol(rz)), colnames(rz)),
                p = setNames(rep(NA_real_, ncol(rz)), colnames(rz)),
                logfc = setNames(rep(NA_real_, ncol(rz)), colnames(rz))))
  mp  <- colMeans(rz[ip, , drop = FALSE]);   mn  <- colMeans(rz[ineg, , drop = FALSE])
  vp  <- apply(rz[ip, , drop = FALSE], 2, var); vn <- apply(rz[ineg, , drop = FALSE], 2, var)
  np  <- sum(ip); nn <- sum(ineg)
  se  <- sqrt(vp / np + vn / nn)
  se[se == 0] <- NA
  tt <- (mp - mn) / se                    # signed: + = up in pos
  # abundances are log-scale, so the mean difference IS the log fold-change.
  # This is the pure effect size (no SE), the right quantity for ranking AOP
  # candidates and for a like-for-like union with the limma logFC.
  lfc <- mp - mn
  dfw <- (vp/np + vn/nn)^2 / ((vp/np)^2/(np-1) + (vn/nn)^2/(nn-1))
  pp <- 2 * pt(-abs(tt), df = dfw)
  list(t = tt, p = pp, logfc = lfc)
}

# Load Reactome + Hallmark once. msigdbr gene sets keyed by gene symbol.
# Immunoglobulin genes are dropped from BOTH the gene sets and (at ranking time)
# the ranked vector, because they dominate plasma proteomics GSEA and distort NES.
load_pathways <- function() {
  if (!have_fgsea || !have_msigdbr) return(NULL)
  ig <- PARAMS$ig_pattern
  drop_ig <- function(v) if (isTRUE(PARAMS$filter_ig)) v[!grepl(ig, v)] else v
  grab <- function(cat, sub = NULL) {
    df <- tryCatch(
      if (is.null(sub)) msigdbr::msigdbr(species = "Homo sapiens", collection = cat)
      else msigdbr::msigdbr(species = "Homo sapiens", collection = cat, subcollection = sub),
      error = function(e) NULL)
    if (is.null(df) || !nrow(df)) return(NULL)
    sets <- split(df$gene_symbol, df$gs_name)
    lapply(sets, drop_ig)
  }
  out <- list(Hallmark = grab("H"), Reactome = grab("C2", "CP:REACTOME"))
  out[!vapply(out, is.null, logical(1))]
}

# Coverage guard: how many measured proteins overlap a collection's genes.
pathway_coverage <- function(measured_genes, pathways) {
  vapply(pathways, function(coll) {
    all_g <- unique(unlist(coll))
    length(intersect(measured_genes, all_g))
  }, integer(1))
}

# fgsea for one contrast against all loaded collections. Returns a combined
# data.frame tagged by collection and significance tier (Hallmark = FDR primary,
# Reactome = nominal exploratory), matching the DE pipeline's two-tier reporting.
run_fgsea_contrast <- function(signed_t, pathways) {
  if (!have_fgsea || is.null(pathways)) return(NULL)
  rk <- signed_t[!is.na(signed_t)]
  if (isTRUE(PARAMS$filter_ig)) rk <- rk[!grepl(PARAMS$ig_pattern, names(rk))]
  # collapse duplicate symbols by max abs value (matches DE pipeline)
  if (any(duplicated(names(rk)))) {
    ord <- order(abs(rk), decreasing = TRUE)
    rk <- rk[ord]; rk <- rk[!duplicated(names(rk))]
  }
  rk <- sort(rk, decreasing = TRUE)
  if (length(rk) < PARAMS$fgsea_minSize) return(NULL)
  res <- lapply(names(pathways), function(coll) {
    r <- tryCatch(fgsea::fgsea(pathways = pathways[[coll]], stats = rk,
                               minSize = PARAMS$fgsea_minSize, maxSize = PARAMS$fgsea_maxSize,
                               eps = PARAMS$fgsea_eps), error = function(e) NULL)
    if (is.null(r) || !nrow(r)) return(NULL)
    r$collection <- coll
    # tier: Hallmark judged on padj (FDR primary); Reactome on nominal pval
    r$tier <- if (coll == "Hallmark") "FDR" else "nominal"
    r$sig  <- if (coll == "Hallmark") r$padj < PARAMS$fdr_thr_path
    else r$pval < PARAMS$nominal_p_path
    as.data.frame(r)
  })
  res <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
  if (is.null(res) || !nrow(res)) return(NULL)
  res[order(res$collection, res$padj), ]
}

# ORA (over-representation) on a contrast's stable/lead protein list against each
# collection, using the MEASURED proteins as background (not the whole genome -
# critical for targeted panels). Hypergeometric via fgsea::fora.
run_ora_contrast <- function(lead_genes, measured_genes, pathways) {
  if (!have_fgsea || is.null(pathways) || !length(lead_genes)) return(NULL)
  if (isTRUE(PARAMS$filter_ig)) {
    lead_genes <- lead_genes[!grepl(PARAMS$ig_pattern, lead_genes)]
    measured_genes <- measured_genes[!grepl(PARAMS$ig_pattern, measured_genes)]
  }
  lead_genes <- head(unique(lead_genes), PARAMS$ora_max_input)
  res <- lapply(names(pathways), function(coll) {
    r <- tryCatch(fgsea::fora(pathways = pathways[[coll]], genes = lead_genes,
                              universe = measured_genes,
                              minSize = PARAMS$fgsea_minSize, maxSize = PARAMS$fgsea_maxSize),
                  error = function(e) NULL)
    if (is.null(r) || !nrow(r)) return(NULL)
    r$collection <- coll
    as.data.frame(r)
  })
  res <- do.call(rbind, res[!vapply(res, is.null, logical(1))])
  if (is.null(res) || !nrow(res)) return(NULL)
  res[order(res$padj), ]
}

# ssGSEA: per-sample enrichment score matrix for a contrast's samples, so the
# pathway signal can be inspected at sample resolution (matches DE GSVA). Run on
# the residualized data. Returned as sets x samples; heavy, so only if enabled.
run_ssgsea_contrast <- function(rz, pathways) {
  if (!have_gsva || !isTRUE(PARAMS$run_ssgsea) || is.null(pathways)) return(NULL)
  genes <- unsanitize(colnames(rz))
  m <- t(rz); rownames(m) <- genes            # genes x samples
  if (isTRUE(PARAMS$filter_ig)) m <- m[!grepl(PARAMS$ig_pattern, rownames(m)), , drop = FALSE]
  allsets <- unlist(pathways, recursive = FALSE)
  out <- tryCatch({
    par <- GSVA::ssgseaParam(m, allsets, minSize = PARAMS$fgsea_minSize,
                             maxSize = PARAMS$fgsea_maxSize)
    GSVA::gsva(par)
  }, error = function(e) {
    # fallback for older GSVA API
    tryCatch(GSVA::gsva(m, allsets, method = "ssgsea",
                        min.sz = PARAMS$fgsea_minSize, max.sz = PARAMS$fgsea_maxSize,
                        verbose = FALSE), error = function(e2) NULL)
  })
  out
}

# Bubble plot: top enriched pathways for one contrast, NES on x, -log10 padj as
# size, colour by direction. Matches the DE pipeline's bubble style.
fig_bubble <- function(fg, label) {
  if (!FIG_OK || is.null(fg) || !nrow(fg)) return(NULL)
  tryCatch({
    # keep top pathways per collection so neither collection is crowded out
    fg <- fg[!is.na(fg$padj), ]
    per <- if ("collection" %in% names(fg)) 12 else 20
    sig <- do.call(rbind, lapply(split(fg, fg$collection %||% "all"), function(d)
      head(d[order(d$padj), ], per)))
    if (is.null(sig) || !nrow(sig)) return(NULL)
    # clean names: strip prefix, underscores -> spaces, wrap long labels, truncate
    nm <- gsub("^(HALLMARK_|REACTOME_)", "", sig$pathway)
    nm <- gsub("_", " ", nm)
    nm <- ifelse(nchar(nm) > 55, paste0(substr(nm, 1, 52), "..."), nm)
    nm <- vapply(nm, function(s) paste(strwrap(s, width = 34), collapse = "\n"),
                 character(1))
    sig$plabel <- nm
    sig$plabel <- factor(sig$plabel, levels = rev(sig$plabel[order(sig$NES)]))
    sig$dir <- ifelse(sig$NES > 0, "up in pos", "down in pos")
    p <- ggplot2::ggplot(sig, ggplot2::aes(x = NES, y = plabel,
                                           size = -log10(padj), colour = dir)) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey60", linewidth = 0.3) +
      ggplot2::geom_point(alpha = 0.85) +
      ggplot2::scale_colour_manual(values = c("up in pos" = "#C44E52",
                                              "down in pos" = "#4C72B0"), name = NULL) +
      ggplot2::scale_size_continuous(range = c(2, 7), name = "-log10 padj") +
      ggplot2::labs(title = sprintf("Pathway enrichment: %s", label),
                    subtitle = "fgsea on signed t (residualized). NES sign relative to 'pos' group.",
                    x = "normalized enrichment score", y = NULL) +
      theme_pub(base = 9) +
      ggplot2::theme(axis.text.y = ggplot2::element_text(size = 7, lineheight = 0.85))
    # stack collections vertically (row facets) so long labels get full width
    if ("collection" %in% names(sig))
      p <- p + ggplot2::facet_grid(collection ~ ., scales = "free_y", space = "free_y")
    attr(p, "n_rows") <- nrow(sig)   # carried out for dynamic sizing
    p
  }, error = function(e) { warning("fig_bubble: ", conditionMessage(e)); NULL })
}

# -----------------------------------------------------------------------------
# DALEX effect profiles: ALE (or PDP) curves showing HOW a protein's abundance
# relates to predicted group membership - direction and shape, which SHAP
# importance (a magnitude) cannot give. Run ONLY on contrasts that cleared the
# separability gate: profiling a null model produces well-rendered noise.
# -----------------------------------------------------------------------------
run_dalex_profiles <- function(rz, y, shap_rank, label) {
  if (!have_DALEX || !isTRUE(PARAMS$run_dalex)) return(NULL)
  tryCatch({
    yy <- droplevels(factor(as.character(y)))
    pos <- levels(yy)[nlevels(yy)]                 # profile P(positive class)
    df <- data.frame(rz, check.names = FALSE)
    rf <- ranger(dependent.variable.name = ".y",
                 data = data.frame(df, .y = yy, check.names = FALSE),
                 num.trees = PARAMS$rf_trees, probability = TRUE)
    expl <- DALEX::explain(rf, data = df, y = as.integer(yy == pos),
                           predict_function = function(m, d) predict(m, data = d)$predictions[, pos],
                           label = label, verbose = FALSE)
    vars <- names(head(shap_rank, PARAMS$dalex_n_proteins))
    vars <- intersect(vars, colnames(df))
    if (!length(vars)) return(NULL)
    prof <- DALEX::model_profile(expl, variables = vars,
                                 type = PARAMS$dalex_type, N = NULL, grid_points = PARAMS$dalex_grid)
    out <- prof$agr_profiles
    names(out) <- gsub("^_", "", gsub("_$", "", names(out)))
    out <- as.data.frame(out)
    if ("vname" %in% names(out)) out$vname <- unsanitize(as.character(out$vname))
    cat(sprintf("  DALEX: %s profiles for %d proteins (predicting P(%s))\n",
                PARAMS$dalex_type, length(vars), pos))
    list(profiles = out, positive_class = pos, variables = unsanitize(vars))
  }, error = function(e) { warning("run_dalex_profiles: ", conditionMessage(e)); NULL })
}

# Faceted effect-profile plot: one panel per protein, x = residualized abundance,
# y = predicted probability of the positive class.
fig_dalex <- function(dl, label) {
  if (!FIG_OK || is.null(dl) || is.null(dl$profiles) || !nrow(dl$profiles)) return(NULL)
  tryCatch({
    d <- dl$profiles
    xcol <- if ("x" %in% names(d)) "x" else names(d)[1]
    ycol <- if ("yhat" %in% names(d)) "yhat" else names(d)[2]
    vcol <- if ("vname" %in% names(d)) "vname" else names(d)[3]
    d <- data.frame(x = as.numeric(d[[xcol]]), yhat = as.numeric(d[[ycol]]),
                    vname = as.character(d[[vcol]]), stringsAsFactors = FALSE)
    ggplot2::ggplot(d, ggplot2::aes(x = x, y = yhat)) +
      ggplot2::geom_line(colour = "#4C72B0", linewidth = 0.8) +
      ggplot2::facet_wrap(~ vname, scales = "free_x") +
      ggplot2::labs(
        title = sprintf("Effect profiles: %s", label),
        subtitle = sprintf("%s profiles on residualized abundance. y = predicted P(%s).",
                           ifelse(PARAMS$dalex_type == "accumulated", "ALE", "PDP"),
                           dl$positive_class),
        x = "residualized abundance", y = sprintf("predicted P(%s)", dl$positive_class)) +
      theme_pub(base = 10)
  }, error = function(e) { warning("fig_dalex: ", conditionMessage(e)); NULL })
}

# -----------------------------------------------------------------------------
# FIGURES
# Every plot is wrapped so a plotting failure warns and continues rather than
# discarding an expensive analysis run. Figures are written per task as it
# completes. Deliberate choice: the sPLS-DA sample plot always carries its CV
# error and permutation p in the subtitle, because a separation plot without
# them is the standard way this method misleads.
# -----------------------------------------------------------------------------
FIG_OK <- PARAMS$make_figures && have_ggplot
if (PARAMS$make_figures && !have_ggplot)
  warning("ggplot2 not installed: figures skipped. install.packages('ggplot2')")
if (FIG_OK) dir.create(file.path(PARAMS$out_dir, PARAMS$fig_dir),
                       showWarnings = FALSE, recursive = TRUE)

theme_pub <- function(base = 11) {
  ggplot2::theme_minimal(base_size = base) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.x = ggplot2::element_blank(),
      axis.line = ggplot2::element_line(linewidth = 0.3),
      axis.ticks = ggplot2::element_line(linewidth = 0.3),
      plot.title = ggplot2::element_text(face = "bold", size = base + 1),
      plot.subtitle = ggplot2::element_text(colour = "grey30", size = base - 1),
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom")
}

BUCKET_COLS <- c(disease_driven = "#4C72B0", exposure_driven = "#55A868",
                 shared = "#C44E52", background = "grey80")

save_fig <- function(plot, name, w = 7, h = 5) {
  if (!FIG_OK || is.null(plot)) return(invisible(NULL))
  f <- file.path(PARAMS$out_dir, PARAMS$fig_dir,
                 sprintf("%s.%s", name, PARAMS$fig_device))
  tryCatch({
    ggplot2::ggsave(f, plot, width = w, height = h,
                    dpi = PARAMS$fig_dpi, device = PARAMS$fig_device)
    cat(sprintf("  [fig] %s\n", f))
  }, error = function(e) warning("figure failed (", name, "): ", conditionMessage(e)))
  invisible(NULL)
}

# Ranked lead plot: top proteins by combined score, with the three score
# components shown separately so the reader sees what drives each rank.
fig_leads <- function(expl, label) {
  if (!FIG_OK || is.null(expl) || !nrow(expl)) return(NULL)
  tryCatch({
    d <- head(expl, PARAMS$fig_n_leads)
    d$protein <- factor(d$protein, levels = rev(d$protein))
    eff <- if ("signed_t" %in% names(d)) abs(d$signed_t) else rep(0, nrow(d))
    long <- rbind(
      data.frame(protein = d$protein, component = "SHAP",       value = mm01(d$shap)),
      data.frame(protein = d$protein, component = "Stability",  value = mm01(d$stability)),
      data.frame(protein = d$protein, component = "|signed t|", value = mm01(eff)))
    ggplot2::ggplot(long, ggplot2::aes(x = value, y = protein, colour = component)) +
      ggplot2::geom_point(size = 2.4, alpha = 0.9) +
      ggplot2::scale_colour_manual(values = c("SHAP" = "#4C72B0",
                                              "Stability" = "#55A868", "|signed t|" = "#C44E52"), name = NULL) +
      ggplot2::labs(title = sprintf("Top exploratory leads: %s", label),
                    subtitle = "Score components (SHAP, stability, effect size), min-max scaled. Rank = equal-weight mean.",
                    x = "scaled component value", y = NULL) +
      theme_pub()
  }, error = function(e) { warning("fig_leads: ", conditionMessage(e)); NULL })
}

# Bucket composition: how proteins distribute across signal types.
fig_buckets <- function(buckets) {
  if (!FIG_OK || is.null(buckets)) return(NULL)
  tryCatch({
    tb <- as.data.frame(table(buckets$bucket), stringsAsFactors = FALSE)
    names(tb) <- c("bucket", "n")
    tb <- tb[order(-tb$n), ]
    tb$bucket <- factor(tb$bucket, levels = rev(tb$bucket))
    ggplot2::ggplot(tb, ggplot2::aes(x = n, y = bucket, fill = as.character(bucket))) +
      ggplot2::geom_col(width = 0.65, show.legend = FALSE) +
      ggplot2::geom_text(ggplot2::aes(label = n), hjust = -0.25, size = 3.2) +
      ggplot2::scale_fill_manual(values = BUCKET_COLS) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.12))) +
      ggplot2::labs(title = "Protein signal-type composition",
                    subtitle = "ML-native buckets: which contrasts each protein discriminates (gate-passing only)",
                    x = "proteins", y = NULL) +
      theme_pub()
  }, error = function(e) { warning("fig_buckets: ", conditionMessage(e)); NULL })
}

# sPLS-DA sample plot - ALWAYS annotated with CV error and permutation p.
fig_splsda <- function(splsda_res, rz, y, label) {
  if (!FIG_OK || is.null(splsda_res) || !have_mixOmics) return(NULL)
  tryCatch({
    yy <- droplevels(factor(as.character(y)))
    fit <- mixOmics::splsda(rz, yy, ncomp = max(2, splsda_res$ncomp),
                            keepX = rep(PARAMS$splsda_keepX[1], max(2, splsda_res$ncomp)))
    sc <- as.data.frame(fit$variates$X[, 1:2, drop = FALSE])
    names(sc) <- c("comp1", "comp2"); sc$group <- yy
    ggplot2::ggplot(sc, ggplot2::aes(comp1, comp2, colour = group)) +
      ggplot2::stat_ellipse(level = 0.95, linewidth = 0.4, alpha = 0.7) +
      ggplot2::geom_point(size = 2.2, alpha = 0.85) +
      ggplot2::labs(title = sprintf("sPLS-DA: %s", label),
                    subtitle = sprintf(
                      "CV balanced error %.3f vs null %.3f, perm p = %.3g. Separation here is NOT evidence on its own.",
                      splsda_res$ber, splsda_res$perm_ber, splsda_res$perm_p),
                    x = "component 1", y = "component 2", colour = NULL) +
      theme_pub()
  }, error = function(e) { warning("fig_splsda: ", conditionMessage(e)); NULL })
}

# Cross-task performance summary - the figure carrying the central claim.
fig_performance <- function(results) {
  if (!FIG_OK) return(NULL)
  tryCatch({
    rows <- lapply(results, function(r) {
      if (is.null(r) || isTRUE(r$skipped)) return(NULL)
      data.frame(task = r$label,
                 bacc = mean(r$perf$forest_bacc, na.rm = TRUE),
                 sd   = sd(r$perf$forest_bacc, na.rm = TRUE),
                 chance = 0.5, perm_p = r$perm_p,
                 confounded = isTRUE(r$confounded), stringsAsFactors = FALSE)
    })
    d <- do.call(rbind, rows)
    if (is.null(d) || !nrow(d)) return(NULL)
    d <- d[order(d$bacc), ]
    d$task <- factor(d$task, levels = d$task)
    d$lab <- ifelse(is.na(d$perm_p), "", sprintf("p=%.3g", d$perm_p))
    ggplot2::ggplot(d, ggplot2::aes(x = bacc, y = task)) +
      ggplot2::geom_vline(xintercept = 0.5, colour = "grey60", linetype = 2, linewidth = 0.4) +
      ggplot2::geom_errorbarh(ggplot2::aes(xmin = bacc - sd, xmax = bacc + sd),
                              height = 0.1, linewidth = 0.35, colour = "grey55") +
      ggplot2::geom_point(ggplot2::aes(colour = confounded), size = 3) +
      ggplot2::geom_text(ggplot2::aes(label = lab), hjust = -0.2, size = 2.7, colour = "grey25") +
      ggplot2::scale_colour_manual(values = c("FALSE" = "#4C72B0", "TRUE" = "#DD8452"),
                                   labels = c("FALSE" = "clean contrast", "TRUE" = "confounded (descriptive)"),
                                   name = NULL) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.02, 0.2))) +
      ggplot2::labs(title = "Group separability by contrast",
                    subtitle = "Nested-CV balanced accuracy +/- SD. Dashed = chance (0.5). p = label permutation null.",
                    x = "balanced accuracy", y = NULL) +
      theme_pub()
  }, error = function(e) { warning("fig_performance: ", conditionMessage(e)); NULL })
}

# -----------------------------------------------------------------------------
# PATHWAY-LEVEL CLASSIFIER TRACK
# Same machinery as the protein track (leak-safe residualization, nested CV gate,
# permutation null, SHAP + stability ranking) but with ssGSEA pathway scores as
# features. Run for every contrast so protein and pathway results sit side by
# side: a contrast null at protein level but separating here indicates a diffuse
# signal that only becomes detectable once aggregated into gene sets.
# -----------------------------------------------------------------------------
run_pathway_track <- function(keep, y, M, label, covars = PARAMS$resid_covars) {
  if (is.null(PSCORES) || !isTRUE(PARAMS$run_pathway_clf)) return(NULL)
  tryCatch({
    P <- PSCORES[keep, , drop = FALSE]
    if (ncol(P) < 2) return(NULL)
    perf <- nested_cv(P, M, y, "multinomial", covars = covars)
    bacc <- mean(perf$forest_bacc, na.rm = TRUE)
    pp <- NA_real_
    if (PARAMS$n_perm > 0) {
      nullv <- numeric(PARAMS$n_perm)
      for (i in seq_len(PARAMS$n_perm))
        nullv[i] <- mean(nested_cv(P, M, sample(y), "multinomial", covars = covars)$forest_bacc, na.rm = TRUE)
      pp <- (sum(nullv >= bacc) + 1) / (PARAMS$n_perm + 1)
    }
    gate_fail <- (bacc <= 0.5 + PARAMS$gate_margin) || (!is.na(pp) && pp >= 0.05)
    rzp <- residualize_fit_apply(P, P, M, M, covars)$train
    stabp <- selection_stability(rzp, y, "multinomial")
    shapp <- forest_shap(rzp, y, "multinomial")
    top <- head(names(shapp), 10)
    cat(sprintf("  [PATHWAY TRACK] balanced acc %.3f (chance 0.500)%s | %s\n", bacc,
                ifelse(is.na(pp), "", sprintf(", perm p %.3g", pp)),
                ifelse(gate_fail, "GATE FAILED", "SEPARATES")))
    if (!gate_fail)
      cat(sprintf("    top gene sets: %s\n",
                  paste(gsub("^(HALLMARK\\.|REACTOME\\.)", "", head(top, 5)), collapse = ", ")))
    lead <- data.frame(gene_set = names(shapp), shap = as.numeric(shapp),
                       stability = as.numeric(stabp[names(shapp)]),
                       row.names = NULL, stringsAsFactors = FALSE)
    lead <- lead[order(-lead$shap), ]
    list(bacc = bacc, sd = sd(perf$forest_bacc, na.rm = TRUE), perm_p = pp,
         gate_failed = gate_fail, leads = lead, n_sets = ncol(P))
  }, error = function(e) { warning("run_pathway_track: ", conditionMessage(e)); NULL })
}

# -----------------------------------------------------------------------------
# Task runner
# -----------------------------------------------------------------------------
run_task <- function(spec) {
  g <- spec$grouping                       # factor vector, NA = excluded
  keep <- names(g)[!is.na(g)]
  keep <- intersect(keep, rownames(expr))
  covars <- spec$covars %||% PARAMS$resid_covars
  
  # _txadj twins adjust for treatment; drop patients with missing treatment from
  # the twin only (primary fit keeps full n). Do this before building arms.
  if (isTRUE(spec$txadj)) {
    tx <- PARAMS$tx_covars
    ok <- Reduce(`&`, lapply(tx, function(cl) !is.na(meta[keep, cl]) &
                               trimws(as.character(meta[keep, cl])) != ""))
    dropped <- sum(!ok)
    keep <- keep[ok]
    if (dropped > 0)
      cat(sprintf("\n[%s] dropped %d patient(s) with missing treatment status (txadj only)\n",
                  spec$label, dropped))
  }
  if (!length(keep)) { cat(sprintf("\n[SKIP %s] no samples\n", spec$label)); return(NULL) }
  y <- droplevels(factor(as.character(g[keep]), levels = c(spec$neg, spec$pos)))
  X <- expr[keep, , drop = FALSE]; M <- meta[keep, , drop = FALSE]
  
  csz <- table(y)
  tag <- if (isTRUE(spec$txadj)) "  [_txadj SENSITIVITY: adjusts for treatment]"
  else if (isTRUE(spec$confounded)) "  [CONFOUNDED: varies disease AND exposure - descriptive only]"
  else ""
  cat(sprintf("\n========================================================\nCONTRAST %s%s\n", spec$label, tag))
  cat(sprintf("  %s (agent: %s)  ", spec$ctype, spec$agent))
  cat("class sizes:", paste(sprintf("%s=%d", names(csz), csz), collapse = "  "), "\n")
  
  # Cohort composition per arm: if an arm is dominated by one sub-cohort while
  # the other arm is a different one, apparent separation may be batch/site
  # rather than the contrast of interest. Printed as a confounding check;
  # nothing is adjusted here (cohort is deliberately NOT residualized).
  cohort_confounded <- NA
  if ("cohort" %in% names(M)) {
    ct <- table(droplevels(factor(M$cohort)), y)
    cat("  cohort composition per arm:\n")
    for (r in rownames(ct))
      cat(sprintf("    %-12s %s\n", r,
                  paste(sprintf("%s=%d", colnames(ct), ct[r, ]), collapse = "  ")))
    both <- sum(apply(ct, 1, function(z) all(z > 0)))
    cohort_confounded <- (both == 0)
    if (isTRUE(cohort_confounded))
      cat("    [WARN] no sub-cohort spans both arms - cohort is fully confounded\n",
          "           with this contrast; separation may be batch, not biology.\n", sep = "")
  }
  
  if (length(csz) < 2 || min(csz) < PARAMS$min_class_n_ml) {
    cat(sprintf("  [SKIP] smallest class %d < ML floor %d. Not classifiable defensibly.\n",
                ifelse(length(csz) < 2, 0L, min(csz)), PARAMS$min_class_n_ml))
    return(list(label = spec$label, ctype = spec$ctype, agent = spec$agent,
                skipped = TRUE, class_sizes = csz, confounded = isTRUE(spec$confounded)))
  }
  
  low_conf <- min(csz) < PARAMS$low_conf_n
  if (low_conf)
    cat(sprintf("  [LOW CONFIDENCE] smallest class %d < %d - runs as a weak exploratory lead;\n",
                min(csz), PARAMS$low_conf_n),
        "     wide error bars, SHAP ranking unstable. Interpret cautiously.\n", sep = "")
  
  # 1. nested-CV gate - GROUP SEPARABILITY, not individual prediction.
  cat("\n  --- nested CV (group separability; > chance = groups separate) ---\n")
  perf <- nested_cv(X, M, y, "multinomial", covars = covars)
  if (!is.null(perf$k_outer) && perf$k_outer < PARAMS$outer_folds)
    cat(sprintf("  (adaptive CV: %d outer / %d inner folds for this small contrast)\n",
                perf$k_outer, perf$k_inner))
  summ <- function(v) sprintf("%.3f +/- %.3f", mean(v, na.rm = TRUE), sd(v, na.rm = TRUE))
  cat(sprintf("  penalized balanced acc: %s | forest: %s | chance: 0.500\n",
              summ(perf$pen_bacc), summ(perf$forest_bacc)))
  
  perm_p <- NA_real_
  if (PARAMS$n_perm > 0) {
    obs <- mean(perf$forest_bacc, na.rm = TRUE); nullv <- numeric(PARAMS$n_perm)
    for (p in seq_len(PARAMS$n_perm))
      nullv[p] <- mean(nested_cv(X, M, sample(y), "multinomial", covars = covars)$forest_bacc, na.rm = TRUE)
    perm_p <- (sum(nullv >= obs) + 1) / (PARAMS$n_perm + 1)
    cat(sprintf("  forest permutation p: %.3g (null mean %.3f)\n", perm_p, mean(nullv)))
  }
  
  # gate check: did the classifier separate the groups above chance?
  gate_failed <- (mean(perf$forest_bacc, na.rm = TRUE) <= 0.5 + PARAMS$gate_margin) ||
    (!is.na(perm_p) && perm_p >= 0.05)
  
  # 2. full-data ranking
  rz <- residualize_fit_apply(X, X, M, M, covars)$train
  stab <- selection_stability(rz, y, "multinomial")
  shap <- forest_shap(rz, y, "multinomial")
  stable <- names(stab)[stab >= PARAMS$stable_thr]
  cat(sprintf("  stable-selected (freq>=%.2f): %d | top SHAP: %s\n",
              PARAMS$stable_thr, length(stable),
              paste(unsanitize(head(names(shap), 6)), collapse = ", ")))
  
  # Signed per-protein effect (exposed vs unexposed) on the residualized data.
  # Computed here because it feeds BOTH the leads table (as a gate-independent
  # ranking for hypothesis generation) and fgsea downstream.
  st <- signed_t_stat(rz, y, spec$pos, spec$neg)
  sgnt <- st$t; names(sgnt) <- unsanitize(names(sgnt))
  sgnp <- st$p; names(sgnp) <- unsanitize(names(sgnp))
  sgnlfc <- st$logfc; names(sgnlfc) <- unsanitize(names(sgnlfc))
  n_nom <- sum(sgnp < 0.05, na.rm = TRUE)
  cat(sprintf("  signed-t: %d proteins at nominal p<0.05 (chance ~%.0f of %d)\n",
              n_nom, 0.05 * length(sgnp), length(sgnp)))
  
  # 3. exploratory lead table. Ranked by the ML score when the contrast
  # separated, and by |signed t| when it did not - so gate-failed contrasts
  # still surface the largest group differences for follow-up.
  expl <- exploratory_table(shap, stab, NULL, colnames(expr),
                            signed_t = sgnt, t_pval = sgnp, gate_failed = gate_failed)
  if (gate_failed)
    cat("  *** GATE FAILED: the classifier did not separate these groups, so SHAP\n",
        "     and stability are not informative here. Leads below are ranked by\n",
        "     |signed t| (largest group difference) for hypothesis generation.\n",
        "     Treat as candidates to follow up, not as established effects. ***\n", sep = "")
  cat(sprintf("  exploratory leads (top 12, ranked by %s):\n",
              attr(expl, "ranked_by") %||% "expl_score"))
  show_cols <- intersect(c("protein","signed_t","t_nominal_p","direction",
                           "expl_score","shap","stability"), names(expl))
  print(head(expl[, show_cols], 12), row.names = FALSE)
  
  # 4. group-level layer
  cat("  --- group-level tests (sPLS-DA, PERMANOVA) ---\n")
  splsda <- run_splsda(rz, y, spec$label)
  permanova <- run_permanova(rz, y, spec$label)
  
  # 5. pathway layer: signed t on the residualized data -> fgsea (Reactome+Hallmark).
  # SHAP joined as unsigned side annotation on the leads, direction from t.
  # Plus ORA on the stable-lead list and per-sample ssGSEA, matching DE.
  fgsea_res <- NULL; ora_res <- NULL; ssgsea_res <- NULL
  if (isTRUE(PARAMS$run_pathways) && !is.null(PATHWAYS)) {
    measured <- unsanitize(colnames(rz))
    fgsea_res <- run_fgsea_contrast(sgnt, PATHWAYS)
    if (!is.null(fgsea_res)) {
      nsig <- sum(fgsea_res$sig, na.rm = TRUE)
      cat(sprintf("  fgsea: %d sets tested, %d significant (Hallmark FDR<%.2f / Reactome p<%.2f)\n",
                  nrow(fgsea_res), nsig, PARAMS$fdr_thr_path, PARAMS$nominal_p_path))
    }
    ora_res <- run_ora_contrast(unsanitize(stable), measured, PATHWAYS)
    if (!is.null(ora_res))
      cat(sprintf("  ORA on %d stable leads: %d sets padj<0.05\n",
                  length(stable), sum(ora_res$padj < 0.05, na.rm = TRUE)))
    ssgsea_res <- run_ssgsea_contrast(rz, PATHWAYS)
  }
  
  # 5b. DALEX effect profiles - ONLY if the contrast actually separated.
  # Explaining a null model yields well-rendered noise, so the gate guards it.
  dalex_res <- NULL
  if (!gate_failed) {
    dalex_res <- run_dalex_profiles(rz, y, shap, spec$label)
  } else if (isTRUE(PARAMS$run_dalex) && have_DALEX) {
    cat("  DALEX profiles skipped (gate failed - no real model to explain).\n")
  }
  
  # 5c. PATHWAY-LEVEL CLASSIFIER track (parallel to the protein track above).
  ptrack <- run_pathway_track(keep, y, M, spec$label, covars = covars)
  
  # 6. figures
  if (FIG_OK) {
    save_fig(fig_leads(expl, spec$label), sprintf("leads_%s", spec$label), 7, 6)
    save_fig(fig_splsda(splsda, rz, y, spec$label), sprintf("splsda_%s", spec$label), 6.5, 5.5)
    if (!is.null(dalex_res)) save_fig(fig_dalex(dalex_res, spec$label),
                                      sprintf("effects_%s", spec$label), 8, 5.5)
    if (!is.null(fgsea_res)) {
      bp <- fig_bubble(fgsea_res, spec$label)
      nrw <- if (!is.null(bp)) attr(bp, "n_rows") %||% 20 else 20
      save_fig(bp, sprintf("bubble_%s", spec$label), 8.5, max(5, min(14, nrw * 0.42)))
    }
  }
  
  list(label = spec$label, ctype = spec$ctype, agent = spec$agent,
       confounded = isTRUE(spec$confounded), within_disease = isTRUE(spec$within_disease),
       txadj = isTRUE(spec$txadj), cohort_confounded = cohort_confounded,
       gate_failed = gate_failed, low_confidence = low_conf, skipped = FALSE, class_sizes = csz,
       perf = perf, perm_p = perm_p, stability = stab, shap = shap,
       stable = stable, exploratory = expl, splsda = splsda, permanova = permanova,
       fgsea = fgsea_res, ora = ora_res, ssgsea = ssgsea_res,
       signed_t = sgnt, signed_p = sgnp, signed_logfc = sgnlfc, n_nominal = n_nom,
       dalex = dalex_res, pathway_track = ptrack)
}

# -----------------------------------------------------------------------------
# Run registry
# -----------------------------------------------------------------------------
results <- list()
# Buckets are ML-native and post-hoc now (assigned after the loop from collected
# SHAP + gate status), so nothing to compute here up front.

# Load gene sets once (workers inherit this rather than each calling msigdbr).
PATHWAYS <- NULL
if (isTRUE(PARAMS$run_pathways)) {
  if (have_fgsea && have_msigdbr) {
    cat("\nLoading Reactome + Hallmark gene sets...\n")
    PATHWAYS <- load_pathways()
    cat(sprintf("  loaded: %s\n", paste(sprintf("%s (%d sets)", names(PATHWAYS),
                                                vapply(PATHWAYS, length, integer(1))), collapse = ", ")))
    cov <- pathway_coverage(unsanitize(colnames(expr)), PATHWAYS)
    for (nm in names(cov)) {
      msg <- sprintf("  coverage: %d measured proteins overlap %s", cov[nm], nm)
      if (cov[nm] < PARAMS$min_overlap_warn)
        cat(msg, sprintf("  [LOW: < %d, GSEA underpowered for this collection]\n", PARAMS$min_overlap_warn))
      else cat(msg, "\n")
    }
  } else warning("fgsea/msigdbr not installed: pathway layer skipped. ",
                 "BiocManager::install('fgsea'); install.packages('msigdbr').")
}

# ---- Pathway-score matrix for the PATHWAY-LEVEL CLASSIFIER ----
# Computed ONCE on all samples (ssGSEA is unsupervised - it never sees group
# labels - so using the full matrix is standard practice; the mild leakage is
# that fold-held-out samples contributed to the ranking normalisation).
PSCORES <- NULL
if (!isTRUE(PARAMS$resume_from_rds) &&
    isTRUE(PARAMS$run_pathway_clf) && !is.null(PATHWAYS) && have_gsva) {
  cat("\nComputing ssGSEA pathway scores for the pathway-level classifier...\n")
  sel <- intersect(PARAMS$pclf_collections, names(PATHWAYS))
  allsets <- unlist(PATHWAYS[sel], recursive = FALSE)
  gmat <- t(expr); rownames(gmat) <- unsanitize(rownames(gmat))
  if (isTRUE(PARAMS$filter_ig))
    gmat <- gmat[!grepl(PARAMS$ig_pattern, rownames(gmat)), , drop = FALSE]
  PSCORES <- tryCatch({
    par <- GSVA::ssgseaParam(gmat, allsets, minSize = PARAMS$fgsea_minSize,
                             maxSize = PARAMS$fgsea_maxSize)
    GSVA::gsva(par)
  }, error = function(e) tryCatch(
    GSVA::gsva(gmat, allsets, method = "ssgsea", min.sz = PARAMS$fgsea_minSize,
               max.sz = PARAMS$fgsea_maxSize, verbose = FALSE),
    error = function(e2) { warning("ssGSEA score matrix failed: ", conditionMessage(e2)); NULL }))
  if (!is.null(PSCORES)) {
    PSCORES <- t(PSCORES)                    # samples x pathways
    colnames(PSCORES) <- make.names(colnames(PSCORES), unique = TRUE)
    cat(sprintf("  pathway score matrix: %d samples x %d gene sets\n",
                nrow(PSCORES), ncol(PSCORES)))
  }
} else if (isTRUE(PARAMS$run_pathway_clf) && !have_gsva) {
  warning("GSVA not installed: pathway-level classifier skipped.")
}

# Run contrasts, parallel across contrasts if future/furrr available. Progress is
# reported via progressr when available (parallel-safe); otherwise each contrast
# prints its own wall-clock time as it finishes, with a running ETA.
run_one <- function(spec, idx, total, t_start) {
  t0 <- Sys.time()
  out <- tryCatch(run_task(spec), error = function(e) {
    list(label = spec$label, ctype = spec$ctype, agent = spec$agent,
         skipped = TRUE, error = conditionMessage(e))
  })
  dt <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  elapsed <- as.numeric(difftime(Sys.time(), t_start, units = "mins"))
  eta <- if (idx < total) (elapsed / idx) * (total - idx) else 0
  cat(sprintf("[progress] %d/%d done | %s took %.1f min | elapsed %.1f min | est. remaining %.1f min\n",
              idx, total, spec$label, dt, elapsed, eta))
  out
}

run_all <- function() {
  total <- length(registry); t_start <- Sys.time()
  if (isTRUE(PARAMS$parallel) && have_future && total > 1) {
    nw <- PARAMS$n_workers
    if (is.null(nw)) nw <- max(1, min(6, parallel::detectCores() - 1))
    cat(sprintf("\nRunning %d contrasts in parallel on %d workers...\n", total, nw))
    future::plan(future::multisession, workers = nw)
    on.exit(future::plan(future::sequential), add = TRUE)
    old_opt <- options(future.globals.maxSize = 2 * 1024^3)
    on.exit(options(old_opt), add = TRUE)
    if (have_progressr) {
      progressr::handlers(global = TRUE)
      progressr::with_progress({
        p <- progressr::progressor(steps = total)
        furrr::future_map(registry, function(spec) {
          r <- tryCatch(run_task(spec), error = function(e)
            list(label = spec$label, ctype = spec$ctype, agent = spec$agent,
                 skipped = TRUE, error = conditionMessage(e)))
          p(sprintf("done %s", spec$label))
          r
        }, .options = furrr::furrr_options(seed = TRUE))
      })
    } else {
      cat("(install 'progressr' for a live parallel progress bar; showing completion order)\n")
      furrr::future_map(registry, function(spec)
        tryCatch(run_task(spec), error = function(e)
          list(label = spec$label, ctype = spec$ctype, agent = spec$agent,
               skipped = TRUE, error = conditionMessage(e))),
        .options = furrr::furrr_options(seed = TRUE))
    }
  } else {
    if (isTRUE(PARAMS$parallel) && !have_future)
      warning("future/furrr not installed: running serially. install.packages(c('future','furrr')).")
    cat(sprintf("\nRunning %d contrasts serially (progress + ETA printed per contrast)...\n", total))
    lapply(seq_along(registry), function(i) run_one(registry[[i]], i, total, t_start))
  }
}
resume_path <- file.path(PARAMS$out_dir, "ml_stage2_results.rds")
if (isTRUE(PARAMS$resume_from_rds)) {
  # ---- RESUME: skip the ML, reload saved results ----
  if (!file.exists(resume_path))
    stop("resume_from_rds = TRUE but no checkpoint at ", resume_path,
         "\n  Run once with resume_from_rds = FALSE to create it.")
  cat("\n=== RESUME MODE: loading saved ML results, skipping the ML run ===\n")
  cat("  ", resume_path, "\n", sep = "")
  .ck <- readRDS(resume_path)
  results <- .ck$results
  BUCKETS <- .ck$buckets                     # may be NULL in older checkpoints
  cat(sprintf("  loaded %d contrasts.\n", length(results)))
  
  # Backfill signed_logfc for older checkpoints that predate it. Recomputes the
  # log fold-change per contrast using the SAME registry grouping, arm selection,
  # residualization, and signed_t_stat the full run uses - so values are identical
  # to a native run, no arm-logic duplication. Fast: no CV/SHAP/permutation.
  need_lfc <- any(vapply(results, function(r)
    !is.null(r) && !isTRUE(r$skipped) && is.null(r$signed_logfc), logical(1)))
  if (need_lfc) {
    cat("  backfilling signed_logfc (checkpoint predates it)...\n")
    reg_by_label <- setNames(registry, vapply(registry, function(s) s$label, character(1)))
    for (nm in names(results)) {
      r <- results[[nm]]
      if (is.null(r) || isTRUE(r$skipped) || !is.null(r$signed_logfc)) next
      spec <- reg_by_label[[nm]]; if (is.null(spec)) next
      g <- spec$grouping; keep <- intersect(names(g)[!is.na(g)], rownames(expr))
      covars <- spec$covars %||% PARAMS$resid_covars
      if (isTRUE(spec$txadj)) {
        tx <- PARAMS$tx_covars
        ok <- Reduce(`&`, lapply(tx, function(cl) !is.na(meta[keep, cl]) &
                                   trimws(as.character(meta[keep, cl])) != ""))
        keep <- keep[ok]
      }
      if (!length(keep)) next
      y <- droplevels(factor(as.character(g[keep]), levels = c(spec$neg, spec$pos)))
      X <- expr[keep, , drop = FALSE]; M <- meta[keep, , drop = FALSE]
      rz <- tryCatch(residualize_fit_apply(X, X, M, M, covars)$train, error = function(e) NULL)
      if (is.null(rz)) next
      st <- signed_t_stat(rz, y, spec$pos, spec$neg)
      lfc <- st$logfc; names(lfc) <- unsanitize(names(lfc))
      r$signed_logfc <- lfc
      results[[nm]] <- r
    }
    saveRDS(list(results = results, buckets = BUCKETS, params = PARAMS), resume_path)
    cat("  signed_logfc backfilled and checkpoint re-saved.\n")
  }
  if (is.null(BUCKETS)) {
    BUCKETS <- assign_buckets_ml(results, unsanitize(colnames(expr)), PARAMS$shap_top_frac)
    for (nm in names(results)) {
      r <- results[[nm]]
      if (is.null(r) || isTRUE(r$skipped) || is.null(r$exploratory)) next
      if (!"bucket" %in% names(r$exploratory)) {
        r$exploratory <- merge(r$exploratory, BUCKETS$table, by = "protein", all.x = TRUE)
        r$exploratory <- r$exploratory[order(-r$exploratory$expl_score), ]
        results[[nm]] <- r
      }
    }
  }
} else {
  # ---- FULL RUN: execute the ML ----
  res_list <- run_all()
  names(res_list) <- vapply(registry, function(s) s$label, character(1))
  results <- res_list
  
  # ML-native bucket assignment: post-hoc, from collected SHAP + gate status.
  BUCKETS <- assign_buckets_ml(results, unsanitize(colnames(expr)), PARAMS$shap_top_frac)
  cat("\nML-native bucket assignment (SHAP top-quartile discrimination):\n")
  cat("  ", BUCKETS$provenance, "\n", sep = "")
  print(table(BUCKETS$table$bucket))
  if (!length(BUCKETS$exposure_contrasts))
    cat("  NOTE: no exposure contrast cleared the gate - 'exposure_driven' is empty by construction.\n")
  # merge buckets into each contrast's exploratory table
  for (nm in names(results)) {
    r <- results[[nm]]
    if (is.null(r) || isTRUE(r$skipped) || is.null(r$exploratory)) next
    r$exploratory <- merge(r$exploratory, BUCKETS$table, by = "protein", all.x = TRUE)
    r$exploratory <- r$exploratory[order(-r$exploratory$expl_score), ]
    results[[nm]] <- r
  }
  
  # cross-task figures
  if (FIG_OK) {
    cat("\n--- summary figures ---\n")
    save_fig(fig_performance(results), "summary_performance", 7.5, 4.5)
    save_fig(fig_buckets(BUCKETS$table), "summary_buckets", 6.5, 4)
  }
  
  # checkpoint: save results AND buckets so a resume run needs no recomputation
  saveRDS(list(results = results, buckets = BUCKETS, params = PARAMS), resume_path)
}

# per-contrast lead + loadings CSVs
for (nm in names(results)) {
  r <- results[[nm]]
  if (is.null(r) || isTRUE(r$skipped)) next
  if (!is.null(r$exploratory))
    write.csv(r$exploratory, file.path(PARAMS$out_dir, sprintf("leads_%s.csv", nm)),
              row.names = FALSE)
  if (!is.null(r$splsda) && !is.null(r$splsda$loadings))
    write.csv(r$splsda$loadings, file.path(PARAMS$out_dir, sprintf("splsda_loadings_%s.csv", nm)),
              row.names = FALSE)
  if (!is.null(r$fgsea) && nrow(r$fgsea)) {
    fg <- r$fgsea
    # leadingEdge is a list column; flatten for CSV
    if ("leadingEdge" %in% names(fg))
      fg$leadingEdge <- vapply(fg$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
    write.csv(fg, file.path(PARAMS$out_dir, sprintf("fgsea_%s.csv", nm)), row.names = FALSE)
  }
  if (!is.null(r$ora) && nrow(r$ora)) {
    oa <- r$ora
    if ("overlapGenes" %in% names(oa))
      oa$overlapGenes <- vapply(oa$overlapGenes, function(x) paste(x, collapse = ";"), character(1))
    write.csv(oa, file.path(PARAMS$out_dir, sprintf("ora_%s.csv", nm)), row.names = FALSE)
  }
  if (!is.null(r$dalex) && !is.null(r$dalex$profiles) && nrow(r$dalex$profiles))
    write.csv(r$dalex$profiles, file.path(PARAMS$out_dir, sprintf("effects_%s.csv", nm)),
              row.names = FALSE)
  if (!is.null(r$pathway_track) && !is.null(r$pathway_track$leads))
    write.csv(r$pathway_track$leads,
              file.path(PARAMS$out_dir, sprintf("pathway_leads_%s.csv", nm)), row.names = FALSE)
  if (!is.null(r$ssgsea))
    write.csv(as.data.frame(r$ssgsea), file.path(PARAMS$out_dir, sprintf("ssgsea_%s.csv", nm)),
              row.names = TRUE)
}

# cross-contrast summary: one row per contrast, so all 21 are comparable at a glance
summ_rows <- lapply(results, function(r) {
  if (is.null(r)) return(NULL)
  data.frame(
    contrast = r$label, ctype = r$ctype, agent = r$agent,
    confounded = isTRUE(r$confounded), within_disease = isTRUE(r$within_disease),
    txadj = isTRUE(r$txadj),
    cohort_confounded = if (is.null(r$cohort_confounded)) NA else r$cohort_confounded,
    low_confidence = isTRUE(r$low_confidence),
    gate_failed = isTRUE(r$gate_failed), skipped = isTRUE(r$skipped),
    n_pos = if (length(r$class_sizes) >= 2) as.integer(r$class_sizes[2]) else NA_integer_,
    n_neg = if (length(r$class_sizes) >= 1) as.integer(r$class_sizes[1]) else NA_integer_,
    forest_bacc = if (!is.null(r$perf)) round(mean(r$perf$forest_bacc, na.rm = TRUE), 3) else NA,
    perm_p = if (!is.null(r$perm_p)) signif(r$perm_p, 3) else NA,
    pathway_bacc = if (!is.null(r$pathway_track)) round(r$pathway_track$bacc, 3) else NA,
    pathway_perm_p = if (!is.null(r$pathway_track)) signif(r$pathway_track$perm_p, 3) else NA,
    pathway_gate_failed = if (!is.null(r$pathway_track)) r$pathway_track$gate_failed else NA,
    n_nominal_p05 = if (!is.null(r$n_nominal)) r$n_nominal else NA,
    n_expected_chance = if (!is.null(r$signed_p)) round(0.05 * sum(!is.na(r$signed_p))) else NA,
    splsda_ber = if (!is.null(r$splsda)) round(r$splsda$ber, 3) else NA,
    splsda_p = if (!is.null(r$splsda)) signif(r$splsda$perm_p, 3) else NA,
    permanova_R2 = if (!is.null(r$permanova)) round(r$permanova$R2, 3) else NA,
    permanova_p = if (!is.null(r$permanova)) signif(r$permanova$p_location, 3) else NA,
    dispersion_p = if (!is.null(r$permanova)) signif(r$permanova$p_dispersion, 3) else NA,
    stringsAsFactors = FALSE)
})
summary_tab <- do.call(rbind, summ_rows)
write.csv(summary_tab, file.path(PARAMS$out_dir, "contrast_summary.csv"), row.names = FALSE)
cat("\n=== CROSS-CONTRAST SUMMARY ===\n"); print(summary_tab, row.names = FALSE)

# -----------------------------------------------------------------------------
# CROSS-CONTRAST PROTEIN TABLE: every protein's signed t and nominal p in every
# contrast, side by side, in one sheet. This is the per-protein answer (which
# proteins differ by exposure), independent of any group-separation gate. One
# row per protein; columns t_<contrast> and p_<contrast>. Sorted by the largest
# |signed t| seen in any primary (non-confounded, non-txadj) exposure contrast,
# so the strongest candidates surface first for hypothesis generation.
# -----------------------------------------------------------------------------
prot_rows <- lapply(results, function(r) {
  if (is.null(r) || isTRUE(r$skipped) || is.null(r$signed_t)) return(NULL)
  data.frame(protein = names(r$signed_t),
             t = as.numeric(r$signed_t),
             p = as.numeric(r$signed_p[names(r$signed_t)]),
             contrast = r$label, stringsAsFactors = FALSE)
})
prot_rows <- do.call(rbind, prot_rows)
if (!is.null(prot_rows) && nrow(prot_rows)) {
  all_prot <- sort(unique(prot_rows$protein))
  labels   <- unique(prot_rows$contrast)
  xtab <- data.frame(protein = all_prot, stringsAsFactors = FALSE)
  for (lb in labels) {
    sub <- prot_rows[prot_rows$contrast == lb, ]
    xtab[[paste0("t_", lb)]] <- round(sub$t[match(all_prot, sub$protein)], 3)
    xtab[[paste0("p_", lb)]] <- signif(sub$p[match(all_prot, sub$protein)], 3)
  }
  # rank by the largest |t| across PRIMARY within-SSc exposure contrasts (the ones
  # you care about for exposure hypotheses), falling back to all contrasts.
  primary_lbls <- grep("^SSc_exp_vs_SSc_unexp__(?!.*txadj)", labels, perl = TRUE, value = TRUE)
  rank_cols <- paste0("t_", if (length(primary_lbls)) primary_lbls else labels)
  rank_cols <- intersect(rank_cols, names(xtab))
  max_abs_t <- apply(abs(xtab[, rank_cols, drop = FALSE]), 1, max, na.rm = TRUE)
  max_abs_t[!is.finite(max_abs_t)] <- 0
  xtab <- xtab[order(-max_abs_t), ]
  xtab$max_abs_t_primary <- round(max_abs_t[order(-max_abs_t)], 3)
  write.csv(xtab, file.path(PARAMS$out_dir, "protein_cross_contrast.csv"), row.names = FALSE)
  cat(sprintf("\nWrote protein_cross_contrast.csv (%d proteins x %d contrasts): per-protein\n",
              nrow(xtab), length(labels)))
  cat("  signed t + nominal p in every contrast, ranked by largest |t| in the primary\n")
  cat("  within-SSc exposure contrasts. This is the per-protein candidate list.\n")
}

cat("\nDONE. -> contrast_summary.csv (start here) ; leads_<contrast>.csv ; fgsea_<contrast>.csv ; splsda_loadings_<contrast>.csv ; figures/ (leads, splsda, bubble) ; ml_stage2_results.rds\n")
cat("Read order: (1) contrast_summary - which contrasts cleared the floor and which\n")
cat("separated above chance (forest_bacc, perm_p, splsda_p, permanova_p agreeing).\n")
cat("(2) For separating contrasts, leads_<contrast>.csv (proteins) and bubble_<contrast>\n")
cat("+ fgsea_<contrast>.csv (pathways, ranked by signed t on residualized data).\n")
cat("(3) Confounded SSc_exp_vs_WDS rows vary disease AND exposure - descriptive only.\n")
cat("A clean exposure contrast at chance while the disease reference separates means\n")
cat("exposure signal is sub-individual - the pathway layer is where a diffuse aggregate\n")
cat("signal shows up even when no single protein clears per-contrast significance.\n")
cat("Watch dispersion_p: if significant, that PERMANOVA reflects variance heterogeneity.\n")

# =============================================================================
# POST-HOC VISUALISATION + ENRICHMENT (self-contained; runs after ML + fgsea)
#   1. Disease-vs-exposure biplots (2D pdf/csv) + interactive 3D (plotly), one
#      per exposure agent. Three contrasts per plot: exposure-in-SSc (x),
#      disease (y), worker-exposure (z + exclusion). ORANGE = interaction-
#      exclusive (sig in exposure-in-SSc, not disease, not worker), mirroring
#      the DE-side biplot exactly.
#   2. clusterProfiler ORA + GSEA (GO-BP, Reactome, KEGG), parallel to fgsea.
# All three align proteins by GENE SYMBOL and fail loudly on ID mismatch.
# The enrichment blocks use PARAMS$pathway_fdr (looser, exploratory) - this
# threshold is NOT used anywhere else in the pipeline.
# =============================================================================

# Category palette (matches the DE-side biplot). The ORANGE set is the
# interaction-exclusive one: exposure signal in SSc that is NOT disease and NOT
# the generic worker-exposure response.
CAT_LEVELS <- c("exposure+disease+worker", "exposure-only (SSc)", "disease+exposure",
                "disease+worker", "exposure+worker", "disease-only",
                "worker-exposure-only", "ns")
PAL      <- c("exposure+disease+worker" = "#d81b60", "exposure-only (SSc)" = "#e67e22",
              "disease-only" = "#8e44ad", "disease+exposure" = "#c0392b",
              "disease+worker" = "#16a085", "exposure+worker" = "#f39c12",
              "worker-exposure-only" = "#27ae60", "ns" = "grey85")
PAL_DARK <- c("exposure+disease+worker" = "#880e4f", "exposure-only (SSc)" = "#a04000",
              "disease-only" = "#5b2c6f", "disease+exposure" = "#7b241c",
              "disease+worker" = "#0e6251", "exposure+worker" = "#b9770e",
              "worker-exposure-only" = "#145a32", "ns" = "#8c8c8c")

# pull a contrast's signed-t and signed-p as a 2-col frame keyed by gene symbol
signed_frame <- function(label) {
  r <- results[[label]]
  if (is.null(r) || is.null(r$signed_t)) return(NULL)
  g <- names(r$signed_t)
  keep <- !is.na(g) & !duplicated(g)      # unique symbols only (rownames must be unique)
  g <- g[keep]
  lfc <- if (!is.null(r$signed_logfc)) as.numeric(r$signed_logfc[g]) else rep(NA_real_, length(g))
  data.frame(gene = g, t = as.numeric(r$signed_t[keep]),
             p = as.numeric(r$signed_p[g]), logfc = lfc,
             row.names = g, stringsAsFactors = FALSE)
}

# =============================================================================
# 1+2. DISEASE vs EXPOSURE BIPLOT (2D pdf/csv) + INTERACTIVE 3D (plotly)
#   Three contrasts, exactly mirroring the DE-side logic:
#     A = exposure in SSc   (SSc_exp_vs_SSc_unexp__<agent>)   -> x axis
#     D = disease           (SSc_unexp_vs_CTRL)               -> y axis
#     W = worker exposure   (WDS_vs_CTRL__<agent>)            -> z axis + exclusion
#   ORANGE "exposure-only (SSc)" = sig in A, NOT in D, NOT in W (interaction-
#   exclusive). Category-aware FDR: each category judged on its defining contrast.
#   Uses signed-t (ML) in place of logFC; nominal p in place of limma P.Value.
# =============================================================================
biplot_ml <- function(A, D, W, tag, title,
                      x_lab = "log2FC exposure (SSc_exp vs SSc_unexp)",
                      y_lab = "log2FC disease (SSc_unexp vs CTRL)",
                      z_lab = "log2FC worker (WDS vs CTRL)") {
  if (is.null(A) || is.null(D) || is.null(W)) {
    cat(sprintf("biplot[%s]: missing contrast, skipped\n", tag)); return(invisible())
  }
  np <- PARAMS$biplot_nominal_p
  key3 <- Reduce(intersect, list(rownames(A), rownames(D), rownames(W)))
  if (length(key3) == 0)
    stop(sprintf("biplot[%s]: no shared gene symbols across the three contrasts", tag))
  if (length(key3) < 5) { cat(sprintf("biplot[%s]: too few shared proteins\n", tag)); return(invisible()) }
  
  df <- data.frame(
    gene = key3,
    t_exp = A[key3, "t"], p_exp = A[key3, "p"], lfc_exp = A[key3, "logfc"],
    t_dis = D[key3, "t"], p_dis = D[key3, "p"], lfc_dis = D[key3, "logfc"],
    t_wrk = W[key3, "t"], p_wrk = W[key3, "p"], lfc_wrk = W[key3, "logfc"],
    stringsAsFactors = FALSE)
  # NA p-values (t-test uncomputable: zero variance or arm dropout) must not
  # become an <NA> factor level - that renders as a stray grey point with an
  # empty legend key. Treat any NA on an axis as "not significant on that axis".
  pe <- ifelse(is.na(df$p_exp), 1, df$p_exp)
  pd <- ifelse(is.na(df$p_dis), 1, df$p_dis)
  pw <- ifelse(is.na(df$p_wrk), 1, df$p_wrk)
  df$category <- dplyr::case_when(
    pe < np & pd < np & pw < np    ~ "exposure+disease+worker", # all three axes
    pe < np & pd >= np & pw >= np  ~ "exposure-only (SSc)",      # interaction-exclusive
    pe < np & pd <  np & pw >= np  ~ "disease+exposure",         # exposure AND disease, not worker
    pd < np & pw <  np & pe >= np  ~ "disease+worker",           # disease AND worker, not exp
    pe < np & pw <  np & pd >= np  ~ "exposure+worker",          # exposure AND worker, not disease
    pd < np & pe >= np & pw >= np  ~ "disease-only",             # disease alone
    pw < np & pe >= np & pd >= np  ~ "worker-exposure-only",     # worker alone
    TRUE                           ~ "ns")
  df$category <- factor(df$category, levels = CAT_LEVELS)
  
  # category-aware BH FDR: each category judged on its defining contrast.
  # Categories are set by nominal p (above); FDR<0.1 flags which points are
  # multiple-testing significant (drawn large/dark in the 3D), matching biplot_de.
  df$FDR_exp <- p.adjust(df$p_exp, "BH")
  df$FDR_dis <- p.adjust(df$p_dis, "BH")
  df$FDR_wrk <- p.adjust(df$p_wrk, "BH")
  df$FDR_sig <- dplyr::case_when(
    df$category == "exposure+disease+worker" ~ (df$FDR_exp < 0.1 | df$FDR_dis < 0.1 | df$FDR_wrk < 0.1),
    df$category == "exposure-only (SSc)"  ~ df$FDR_exp < 0.1,
    df$category == "disease-only"         ~ df$FDR_dis < 0.1,
    df$category == "worker-exposure-only" ~ df$FDR_wrk < 0.1,
    df$category == "disease+exposure"     ~ (df$FDR_exp < 0.1 | df$FDR_dis < 0.1),
    df$category == "disease+worker"       ~ (df$FDR_dis < 0.1 | df$FDR_wrk < 0.1),
    df$category == "exposure+worker"      ~ (df$FDR_exp < 0.1 | df$FDR_wrk < 0.1),
    TRUE                                  ~ FALSE)
  
  write.csv(df, file.path(PARAMS$out_dir, sprintf("biplot_%s.csv", tag)), row.names = FALSE)
  write.csv(df[df$category == "exposure-only (SSc)", ],
            file.path(PARAMS$out_dir, sprintf("biplot_%s_interaction_exclusive.csv", tag)),
            row.names = FALSE)
  
  # ---- 2D pdf ----
  if (FIG_OK) {
    lab_d <- df[df$category != "ns", ]
    lab_d <- lab_d[order(pmin(lab_d$p_exp, lab_d$p_dis)), ]
    lab_d <- head(lab_d, PARAMS$biplot_top_label)
    p2d <- ggplot2::ggplot(df, ggplot2::aes(lfc_exp, lfc_dis, color = category)) +
      ggplot2::geom_hline(yintercept = 0, color = "grey70") +
      ggplot2::geom_vline(xintercept = 0, color = "grey70") +
      ggplot2::geom_abline(slope = 1, intercept = 0, linetype = 3, color = "grey60") +
      ggplot2::geom_point(alpha = 0.7, size = 1.6) +
      ggplot2::scale_color_manual(values = PAL, name = NULL, drop = FALSE) +
      ggplot2::guides(color = ggplot2::guide_legend(
        override.aes = list(alpha = 1, size = 3))) +
      ggplot2::labs(title = title,
                    subtitle = sprintf("nominal p<%.2f; orange = sig in exposure-in-SSc only (not disease, not worker)", np),
                    x = x_lab, y = y_lab) +
      theme_pub()
    if (requireNamespace("ggrepel", quietly = TRUE) && nrow(lab_d))
      p2d <- p2d + ggrepel::geom_text_repel(data = lab_d, ggplot2::aes(label = gene),
                                            size = 2.6, max.overlaps = 18, show.legend = FALSE, color = "black")
    save_fig(p2d, sprintf("biplot_%s", tag), 9, 7)
  }
  
  # ---- 3D interactive: FDR points larger/darker/outlined, nominal smaller;
  # per-category legend toggle (groupclick), ns hidden by default. ----
  if (requireNamespace("plotly", quietly = TRUE) && requireNamespace("htmlwidgets", quietly = TRUE)) {
    fig <- plotly::plot_ly()
    for (cat_i in CAT_LEVELS) {
      d_nom <- df[df$category == cat_i & !df$FDR_sig, ]
      d_fdr <- df[df$category == cat_i &  df$FDR_sig, ]
      if (nrow(d_nom) > 0)
        fig <- plotly::add_trace(fig, data = d_nom, x = ~lfc_exp, y = ~lfc_dis, z = ~lfc_wrk,
                                 type = "scatter3d", mode = "markers", name = cat_i, legendgroup = cat_i,
                                 visible = if (cat_i == "ns") "legendonly" else TRUE,
                                 marker = list(size = 3, opacity = 0.75, color = PAL[[cat_i]]), text = ~gene,
                                 hovertemplate = paste0("<b>%{text}</b><br>Category: ", cat_i,
                                                        "<br>Status: nominal only<br>Exposure FC: %{x:.2f}<br>Disease FC: %{y:.2f}<br>Worker FC: %{z:.2f}<extra></extra>"))
      if (nrow(d_fdr) > 0)
        fig <- plotly::add_trace(fig, data = d_fdr, x = ~lfc_exp, y = ~lfc_dis, z = ~lfc_wrk,
                                 type = "scatter3d", mode = "markers", showlegend = FALSE, legendgroup = cat_i,
                                 visible = if (cat_i == "ns") "legendonly" else TRUE,
                                 marker = list(size = 5, opacity = 1, color = PAL_DARK[[cat_i]],
                                               line = list(color = "black", width = 1)), text = ~gene,
                                 hovertemplate = paste0("<b>%{text}</b><br>Category: ", cat_i,
                                                        "<br>Status: FDR significant<br>Exposure FC: %{x:.2f}<br>Disease FC: %{y:.2f}<br>Worker FC: %{z:.2f}<extra></extra>"))
    }
    fig <- plotly::layout(fig, title = title,
                          legend = list(orientation = "v", groupclick = "togglegroup"),
                          scene = list(xaxis = list(title = x_lab), yaxis = list(title = y_lab),
                                       zaxis = list(title = z_lab)))
    tryCatch(htmlwidgets::saveWidget(fig,
                                     file.path(normalizePath(PARAMS$out_dir), sprintf("biplot_%s_3D.html", tag)),
                                     selfcontained = FALSE),
             error = function(e) cat(sprintf("biplot[%s]: saveWidget failed: %s\n", tag, conditionMessage(e))))
  }
  n_orange <- sum(df$category == "exposure-only (SSc)")
  cat(sprintf("biplot[%s]: wrote pdf + csv + 3D; %d interaction-exclusive (orange)\n", tag, n_orange))
}

# Disease axis is shared across all agents. Worker axis is agent-specific.
D_shared <- signed_frame("SSc_unexp_vs_CTRL")
if (is.null(D_shared)) {
  cat("\n[biplot] disease reference (SSc_unexp_vs_CTRL) has no signed-t - biplots skipped.\n")
} else {
  exposure_labels <- grep("^SSc_exp_vs_SSc_unexp__(?!.*txadj)", names(results),
                          perl = TRUE, value = TRUE)
  for (lb in exposure_labels) {
    agent <- sub("^SSc_exp_vs_SSc_unexp__", "", lb)
    A <- signed_frame(lb)
    W <- signed_frame(sprintf("WDS_vs_CTRL__%s", agent))
    if (is.null(W)) {
      # combined agent, or worker contrast skipped: no worker axis/exclusion.
      # Placeholder with p=1 so worker exclusion never fires (mirrors DE co-exposure trick).
      if (!is.null(A)) { W <- A; W$p <- 1; W$t <- 0; W$logfc <- 0 }
    }
    biplot_ml(A, D_shared, W, agent,
              sprintf("Disease vs exposure (%s)", agent),
              x_lab = sprintf("log2FC exposure (%s)", agent))
  }
}

# =============================================================================
# BIPLOT-CATEGORY CROSS-REFERENCE: ML biplot vs limma biplot, same contrast.
# Both sides write biplot_<tag>.csv with (gene, category). This aligns them by
# gene symbol and reports, per gene, the category each method assigned - so you
# see not just IF a gene is flagged but WHICH signal type each method calls it.
# Requires the ML expr to be on gene symbols (re-exported via pg_to_label) so the
# two ID schemes match. Fails loudly if they share no symbols.
# Tag mapping: ML "any"/"crystalline_silica"/"solvents" <-> limma "global"/"silica"/"solvent".
# =============================================================================
{
  tag_map <- c(any = "global", crystalline_silica = "silica",
               solvents = "solvent", combined = "coexposure")
  limma_biplot_dir <- PARAMS$limma_biplot_dir %||% "results/proteomics"
  xref_all <- list()
  for (ml_tag in names(tag_map)) {
    lim_tag <- tag_map[[ml_tag]]
    ml_f  <- file.path(PARAMS$out_dir, sprintf("biplot_%s.csv", ml_tag))
    lim_f <- file.path(limma_biplot_dir, sprintf("biplot_%s.csv", lim_tag))
    if (!file.exists(ml_f))  { cat(sprintf("[xref] ML biplot %s missing, skipped\n", ml_tag)); next }
    if (!file.exists(lim_f)) { cat(sprintf("[xref] limma biplot %s missing, skipped\n", lim_tag)); next }
    
    mlb  <- read.csv(ml_f,  stringsAsFactors = FALSE, check.names = FALSE)
    limb <- read.csv(lim_f, stringsAsFactors = FALSE, check.names = FALSE)
    for (nm in c("gene","category")) {
      if (!nm %in% names(mlb))  stop(sprintf("ML biplot %s missing '%s'", ml_tag, nm))
      if (!nm %in% names(limb)) stop(sprintf("limma biplot %s missing '%s'", lim_tag, nm))
    }
    mlb  <- mlb[!duplicated(mlb$gene), ]
    limb <- limb[!duplicated(limb$gene), ]
    
    shared <- intersect(mlb$gene, limb$gene)
    if (length(shared) == 0)
      stop(sprintf("[xref %s]: ML and limma biplots share no gene symbols - check IDs.\n  ML: %s\n  limma: %s",
                   ml_tag, paste(head(mlb$gene, 3), collapse=", "),
                   paste(head(limb$gene, 3), collapse=", ")))
    if (length(shared) < 0.5 * min(nrow(mlb), nrow(limb)))
      warning(sprintf("[xref %s]: only %d shared symbols - possible ID mismatch", ml_tag, length(shared)))
    
    # carry the ML raw signed-t and p per axis (already in the ML biplot csv) so
    # candidates can be ranked by EFFECT SIZE, not just category. limma side keeps
    # categories (its t/p live in the DE biplot csv under the same column names).
    ml_cols <- intersect(c("gene","category","t_exp","p_exp","lfc_exp","t_dis","p_dis",
                           "lfc_dis","t_wrk","p_wrk","lfc_wrk"), names(mlb))
    lim_cols <- intersect(c("gene","category","lf_exp","p_exp","lf_dis","p_dis","lf_wrk","p_wrk"),
                          names(limb))
    x <- merge(mlb[, ml_cols], limb[, lim_cols],
               by = "gene", suffixes = c("_ML", "_limma"))
    x$agent <- ml_tag
    x$agree <- x$category_ML == x$category_limma
    x$ml_flag    <- x$category_ML    != "ns"
    x$limma_flag <- x$category_limma != "ns"
    x$flagged_by <- dplyr::case_when(
      x$ml_flag & x$limma_flag ~ "both",
      x$ml_flag                ~ "ML only",
      x$limma_flag             ~ "limma only",
      TRUE                     ~ "neither")
    
    write.csv(x, file.path(PARAMS$out_dir, sprintf("xref_%s.csv", ml_tag)), row.names = FALSE)
    flagged <- x[x$flagged_by != "neither", ]
    flagged <- flagged[order(!flagged$agree, factor(flagged$flagged_by,
                                                    levels = c("both","limma only","ML only"))), ]
    write.csv(flagged, file.path(PARAMS$out_dir, sprintf("xref_%s_flagged.csv", ml_tag)),
              row.names = FALSE)
    xref_all[[ml_tag]] <- x
    
    cat(sprintf("\n[xref %s vs %s] %d shared genes | flagged: both=%d limma_only=%d ML_only=%d\n",
                ml_tag, lim_tag, nrow(x),
                sum(x$flagged_by == "both"), sum(x$flagged_by == "limma only"),
                sum(x$flagged_by == "ML only")))
    bb <- x[x$ml_flag & x$limma_flag, ]
    if (nrow(bb)) {
      cat("  category agreement among 'both'-flagged genes:\n")
      print(table(ML = bb$category_ML, limma = bb$category_limma))
    }
    
    # ---- (A) AOP SEED LIST: exposure candidates ranked by EFFECT SIZE ----
    # Ranked by |logFC| on the SSc exposure axis - pure effect size (mean log
    # abundance difference), the right quantity for ex vivo prioritisation and
    # directly comparable to the limma logFC. Worker logFC carried as
    # corroboration; a candidate that also moves in workers is supported.
    lfe <- if ("lfc_exp_ML" %in% names(x)) x$lfc_exp_ML else x$lfc_exp
    pe  <- if ("p_exp_ML" %in% names(x)) x$p_exp_ML else x$p_exp
    lfw <- if ("lfc_wrk_ML" %in% names(x)) x$lfc_wrk_ML else x$lfc_wrk
    if (!is.null(lfe)) {
      seed <- data.frame(
        gene = x$gene, agent = ml_tag,
        exposure_logFC = lfe, exposure_p = pe,
        exposure_dir = ifelse(is.na(lfe), NA, ifelse(lfe > 0, "up in exposed", "down in exposed")),
        worker_logFC = lfw,
        worker_corroborates = !is.na(lfw) & !is.na(lfe) & sign(lfw) == sign(lfe) & abs(lfw) >= 0.1,
        category_ML = x$category_ML, category_limma = x$category_limma,
        cross_method = x$flagged_by, stringsAsFactors = FALSE)
      seed <- seed[!is.na(seed$exposure_logFC), ]
      seed <- seed[order(-abs(seed$exposure_logFC)), ]
      write.csv(seed, file.path(PARAMS$out_dir, sprintf("aop_seeds_%s.csv", ml_tag)), row.names = FALSE)
      cat(sprintf("  AOP seeds: %d genes ranked by |exposure logFC|; top: %s\n",
                  nrow(seed), paste(head(seed$gene, 5), collapse = ", ")))
    }
    
    # ---- (B) STRICT re-test of worker- and disease-specific genes ----
    # Genes the category calls worker- or disease-specific, re-tested at the
    # STRICT bar (nominal p<0.01 AND FDR<0.05) on their defining axis, to see
    # which survive tighter thresholds. Added alongside, not replacing the
    # nominal categories. FDR computed over all shared genes on that axis.
    strict_p <- 0.01; strict_fdr <- 0.05
    pd_ml <- if ("p_dis_ML" %in% names(x)) x$p_dis_ML else x$p_dis
    pw_ml <- if ("p_wrk_ML" %in% names(x)) x$p_wrk_ML else x$p_wrk
    fdr_dis <- p.adjust(pd_ml, "BH"); fdr_wrk <- p.adjust(pw_ml, "BH")
    strict <- data.frame(
      gene = x$gene, agent = ml_tag, category_ML = x$category_ML,
      disease_p = pd_ml, disease_fdr = fdr_dis,
      disease_strict = !is.na(pd_ml) & pd_ml < strict_p & !is.na(fdr_dis) & fdr_dis < strict_fdr,
      worker_p = pw_ml, worker_fdr = fdr_wrk,
      worker_strict = !is.na(pw_ml) & pw_ml < strict_p & !is.na(fdr_wrk) & fdr_wrk < strict_fdr,
      stringsAsFactors = FALSE)
    strict_hits <- strict[strict$disease_strict | strict$worker_strict, ]
    strict_hits <- strict_hits[order(pmin(strict_hits$disease_p, strict_hits$worker_p, na.rm = TRUE)), ]
    write.csv(strict_hits, file.path(PARAMS$out_dir, sprintf("strict_sig_%s.csv", ml_tag)), row.names = FALSE)
    cat(sprintf("  strict re-test (p<%.2f & FDR<%.2f): disease-strict=%d  worker-strict=%d\n",
                strict_p, strict_fdr, sum(strict$disease_strict), sum(strict$worker_strict)))
  }
  if (length(xref_all))
    cat("\n[xref] wrote per agent: xref_<agent>.csv, xref_<agent>_flagged.csv,\n",
        "  aop_seeds_<agent>.csv (effect-ranked exposure candidates),\n",
        "  strict_sig_<agent>.csv (worker/disease genes at p<0.01 & FDR<0.05).\n", sep = "")
}

# =============================================================================
# PATHWAY-LEVEL CROSS-REFERENCE (fgsea): the pathway analogue of the biplot xref.
# fgsea on SSc_exp_vs_SSc_unexp finds exposure-ASSOCIATED pathways, but not
# interaction-EXCLUSIVE ones - a pathway could equally be a generic worker-
# exposure response or disease spillover. This flags each exposure-enriched
# pathway by whether it is ALSO enriched in the worker contrast (WDS_vs_CTRL)
# and the disease contrast (SSc_unexp_vs_CTRL). The exposure-exclusive set -
# enriched in SSc exposure, NOT worker, NOT disease - is the pathway-level
# interaction-exclusive story, the credible support for SSc-specific exposure.
# "enriched" = the fgsea 'sig' flag (Hallmark FDR-primary, Reactome nominal).
# =============================================================================
{
  fgsea_of <- function(label) {
    r <- results[[label]]
    if (is.null(r) || is.null(r$fgsea) || !nrow(r$fgsea)) return(NULL)
    r$fgsea
  }
  dis_fg <- fgsea_of("SSc_unexp_vs_CTRL")
  agent_defs_pw <- c("any", intersect(c("crystalline_silica","solvents"), agents), "combined")
  pw_xref_any <- FALSE
  for (agent in agent_defs_pw) {
    exp_fg <- fgsea_of(sprintf("SSc_exp_vs_SSc_unexp__%s", agent))
    wrk_fg <- fgsea_of(sprintf("WDS_vs_CTRL__%s", agent))
    if (is.null(exp_fg)) next
    pw_xref_any <- TRUE
    
    # enrichment lookups keyed by pathway name (sig = fgsea enrichment flag)
    wrk_sig <- if (is.null(wrk_fg)) character(0) else wrk_fg$pathway[!is.na(wrk_fg$sig) & wrk_fg$sig]
    dis_sig <- if (is.null(dis_fg)) character(0) else dis_fg$pathway[!is.na(dis_fg$sig) & dis_fg$sig]
    nes_lookup <- function(fg) if (is.null(fg)) setNames(numeric(0), character(0))
    else setNames(fg$NES, fg$pathway)
    wrk_nes <- nes_lookup(wrk_fg); dis_nes <- nes_lookup(dis_fg)
    
    ex <- exp_fg[, intersect(c("pathway","collection","tier","NES","pval","padj","sig"), names(exp_fg))]
    ex$in_worker  <- ex$pathway %in% wrk_sig
    ex$in_disease <- ex$pathway %in% dis_sig
    ex$worker_NES  <- wrk_nes[ex$pathway]
    ex$disease_NES <- dis_nes[ex$pathway]
    ex$exposure_class <- dplyr::case_when(
      !ex$sig                        ~ "not exposure-enriched",
      !ex$in_worker & !ex$in_disease ~ "exposure-exclusive (SSc)",
      ex$in_worker & !ex$in_disease ~ "shared with worker",
      !ex$in_worker &  ex$in_disease ~ "shared with disease",
      TRUE                           ~ "shared with both")
    ex$agent <- agent
    ex <- ex[order(factor(ex$exposure_class,
                          levels = c("exposure-exclusive (SSc)","shared with worker",
                                     "shared with disease","shared with both","not exposure-enriched")),
                   ex$padj), ]
    write.csv(ex, file.path(PARAMS$out_dir, sprintf("pathway_xref_%s.csv", agent)), row.names = FALSE)
    excl <- ex[ex$exposure_class == "exposure-exclusive (SSc)", ]
    write.csv(excl, file.path(PARAMS$out_dir, sprintf("pathway_exclusive_%s.csv", agent)),
              row.names = FALSE)
    
    n_enr <- sum(ex$sig, na.rm = TRUE)
    cat(sprintf("\n[pathway xref %s] %d exposure-enriched pathways | exclusive=%d shared_worker=%d shared_disease=%d both=%d\n",
                agent, n_enr,
                sum(ex$exposure_class == "exposure-exclusive (SSc)"),
                sum(ex$exposure_class == "shared with worker"),
                sum(ex$exposure_class == "shared with disease"),
                sum(ex$exposure_class == "shared with both")))
    if (nrow(excl))
      cat(sprintf("  exclusive pathways: %s\n",
                  paste(head(excl$pathway, 5), collapse = "; ")))
    
    # ---- descriptive membership map: which pathways collect the exposure-
    # EXCLUSIVE GENES (the orange biplot set). This is co-occurrence counting,
    # NOT an enrichment test - honest for a small gene set where ORA has no
    # power. Answers "several exclusive genes listing the same pathway": a
    # pathway hit by 3+ orange genes is a coherent lead even if neither the
    # fgsea-exclusive nor the ORA route flagged it.
    orange_f <- file.path(PARAMS$out_dir, sprintf("biplot_%s_interaction_exclusive.csv", agent))
    if (!is.null(PATHWAYS) && file.exists(orange_f)) {
      og <- read.csv(orange_f, stringsAsFactors = FALSE, check.names = FALSE)
      orange_genes <- unique(og$gene[!is.na(og$gene)])
      if (length(orange_genes)) {
        allsets <- unlist(PATHWAYS, recursive = FALSE)   # collection.pathway -> gene vector
        rows <- lapply(names(allsets), function(pw) {
          hit <- intersect(orange_genes, allsets[[pw]])
          if (length(hit) == 0) return(NULL)
          data.frame(pathway = pw, n_exclusive_genes = length(hit),
                     set_size = length(allsets[[pw]]),
                     exclusive_genes = paste(sort(hit), collapse = ";"),
                     stringsAsFactors = FALSE)
        })
        memb <- do.call(rbind, rows[!vapply(rows, is.null, logical(1))])
        if (!is.null(memb) && nrow(memb)) {
          memb <- memb[order(-memb$n_exclusive_genes), ]
          memb$agent <- agent
          write.csv(memb, file.path(PARAMS$out_dir,
                                    sprintf("exclusive_gene_pathways_%s.csv", agent)), row.names = FALSE)
          multi <- memb[memb$n_exclusive_genes >= 2, ]
          cat(sprintf("  exclusive-gene pathway membership: %d pathways touched by %d orange genes; %d pathways shared by >=2\n",
                      nrow(memb), length(orange_genes), nrow(multi)))
          if (nrow(multi))
            cat(sprintf("    shared by multiple: %s\n",
                        paste(head(sprintf("%s (%d)", multi$pathway, multi$n_exclusive_genes), 5),
                              collapse = "; ")))
        }
      }
    }
  }
  if (pw_xref_any)
    cat("\n[pathway xref] wrote pathway_xref_<agent>.csv (all exposure pathways, classified)\n",
        "  + pathway_exclusive_<agent>.csv (SSc-specific exposure pathways: the credible set)\n",
        "  + exclusive_gene_pathways_<agent>.csv (pathways collecting the orange exclusive genes).\n", sep = "")
  else
    cat("\n[pathway xref] no exposure-contrast fgsea available - skipped.\n")
}


# =============================================================================
# 3. clusterProfiler ENRICHMENT (ORA + GSEA; GO-BP, Reactome, KEGG)
#    Parallel to fgsea, does not replace it. GSEA ranked by signed-t; ORA on
#    top |signed-t| proteins per contrast AND on the biplot categories.
# =============================================================================
cp_pkgs <- c("clusterProfiler", "ReactomePA", "org.Hs.eg.db", "enrichplot", "DOSE")
cp_have <- all(vapply(cp_pkgs, requireNamespace, logical(1), quietly = TRUE))
if (!cp_have) {
  miss <- cp_pkgs[!vapply(cp_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  cat("\n[clusterProfiler] missing:", paste(miss, collapse = ", "),
      "\n  BiocManager::install(c(", paste(sprintf('"%s"', miss), collapse = ", "),
      "))\n  clusterProfiler enrichment skipped.\n", sep = "")
} else {
  suppressPackageStartupMessages({
    library(clusterProfiler); library(ReactomePA); library(org.Hs.eg.db)
    library(enrichplot); library(DOSE)
  })
  cp_dir <- file.path(PARAMS$out_dir, "clusterprofiler")
  dir.create(cp_dir, showWarnings = FALSE, recursive = TRUE)
  
  # symbol -> ENTREZ (bitr); report the mapping rate, fail if nothing maps
  sym2entrez <- function(symbols) {
    m <- tryCatch(suppressWarnings(
      clusterProfiler::bitr(symbols, "SYMBOL", "ENTREZID", org.Hs.eg.db::org.Hs.eg.db)),
      error = function(e) NULL)
    stopifnot("bitr mapped zero symbols to ENTREZ - check gene symbols" =
                !is.null(m) && nrow(m) > 0)
    m
  }
  
  save_cp <- function(obj, stem, is_gsea = FALSE) {
    if (is.null(obj) || nrow(as.data.frame(obj)) == 0) return(invisible(NULL))
    df <- as.data.frame(obj)
    df$FDR_pass <- df$p.adjust < 0.10          # fixed 0.10 flag column, always present
    write.csv(df, file.path(cp_dir, sprintf("%s.csv", stem)), row.names = FALSE)
    if (!FIG_OK) return(invisible(NULL))
    tryCatch({
      ggplot2::ggsave(file.path(cp_dir, sprintf("%s_dotplot.pdf", stem)),
                      enrichplot::dotplot(obj, showCategory = 15) + theme_pub(9),
                      width = 8, height = 7)
    }, error = function(e) NULL)
    tryCatch({
      ob2 <- enrichplot::pairwise_termsim(obj)
      ggplot2::ggsave(file.path(cp_dir, sprintf("%s_emap.pdf", stem)),
                      enrichplot::emapplot(ob2, showCategory = 20), width = 9, height = 8)
    }, error = function(e) NULL)
    tryCatch({
      ggplot2::ggsave(file.path(cp_dir, sprintf("%s_cnet.pdf", stem)),
                      enrichplot::cnetplot(obj, showCategory = 8), width = 10, height = 8)
    }, error = function(e) NULL)
  }
  
  run_ora_db <- function(entrez, stem) {
    thr <- PARAMS$pathway_fdr; ms <- PARAMS$cp_min_gs
    tryCatch(save_cp(clusterProfiler::enrichGO(entrez, org.Hs.eg.db::org.Hs.eg.db,
                                               ont = "BP", pvalueCutoff = thr, qvalueCutoff = thr, minGSSize = ms,
                                               readable = TRUE), sprintf("%s_ORA_GOBP", stem)),
             error = function(e) cat("  GO-BP ORA failed:", conditionMessage(e), "\n"))
    tryCatch(save_cp(ReactomePA::enrichPathway(entrez, pvalueCutoff = thr,
                                               qvalueCutoff = thr, minGSSize = ms, readable = TRUE),
                     sprintf("%s_ORA_Reactome", stem)),
             error = function(e) cat("  Reactome ORA failed:", conditionMessage(e), "\n"))
    tryCatch(save_cp(clusterProfiler::enrichKEGG(entrez, organism = "hsa",
                                                 pvalueCutoff = thr, minGSSize = ms), sprintf("%s_ORA_KEGG", stem)),
             error = function(e) cat("  KEGG ORA failed (often offline):", conditionMessage(e), "\n"))
  }
  
  run_gsea_db <- function(ranked, stem) {
    thr <- PARAMS$pathway_fdr; ms <- PARAMS$cp_min_gs
    tryCatch(save_cp(clusterProfiler::gseGO(ranked, OrgDb = org.Hs.eg.db::org.Hs.eg.db,
                                            ont = "BP", pvalueCutoff = thr, minGSSize = ms, verbose = FALSE),
                     sprintf("%s_GSEA_GOBP", stem), is_gsea = TRUE),
             error = function(e) cat("  GO-BP GSEA failed:", conditionMessage(e), "\n"))
    tryCatch(save_cp(ReactomePA::gsePathway(ranked, pvalueCutoff = thr,
                                            minGSSize = ms, verbose = FALSE), sprintf("%s_GSEA_Reactome", stem), is_gsea = TRUE),
             error = function(e) cat("  Reactome GSEA failed:", conditionMessage(e), "\n"))
    tryCatch(save_cp(clusterProfiler::gseKEGG(ranked, organism = "hsa",
                                              pvalueCutoff = thr, minGSSize = ms, verbose = FALSE),
                     sprintf("%s_GSEA_KEGG", stem), is_gsea = TRUE),
             error = function(e) cat("  KEGG GSEA failed (often offline):", conditionMessage(e), "\n"))
  }
  
  # ---- per-contrast ORA (top |signed t|) + GSEA (signed-t ranked) ----
  for (lb in names(results)) {
    r <- results[[lb]]
    if (is.null(r) || isTRUE(r$skipped) || is.null(r$signed_t)) next
    st <- r$signed_t[!is.na(r$signed_t) & !is.na(names(r$signed_t))]
    if (length(st) < 10) next
    cat(sprintf("\n[clusterProfiler] %s\n", lb))
    map <- sym2entrez(names(st))
    id <- setNames(map$ENTREZID, map$SYMBOL)
    
    # GSEA: signed-t ranked, decreasing, ENTREZ-named
    rk <- st[names(st) %in% names(id)]
    ranked <- setNames(as.numeric(rk), id[names(rk)])
    ranked <- sort(ranked[!is.na(names(ranked))], decreasing = TRUE)
    run_gsea_db(ranked, lb)
    
    # ORA: top frac by |signed t|
    n_top <- max(10, ceiling(PARAMS$cp_ora_top_frac * length(st)))
    top_sym <- names(sort(abs(st), decreasing = TRUE))[seq_len(min(n_top, length(st)))]
    ora_entrez <- unique(id[intersect(top_sym, names(id))])
    if (length(ora_entrez) >= PARAMS$cp_min_gs) run_ora_db(ora_entrez, lb)
  }
  
  # ---- ORA on biplot categories (all non-ns categories), per agent ----
  biplot_csvs <- list.files(PARAMS$out_dir,
                            pattern = "^biplot_.*\\.csv$", full.names = TRUE)
  biplot_csvs <- biplot_csvs[!grepl("_interaction_exclusive\\.csv$", biplot_csvs)]
  for (f in biplot_csvs) {
    tag <- sub("\\.csv$", "", sub("^.*biplot_", "", basename(f)))
    bp <- read.csv(f, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"category" %in% names(bp)) next
    for (ct in setdiff(unique(bp$category), "ns")) {
      genes <- bp$gene[bp$category == ct]
      if (length(genes) < PARAMS$cp_min_gs) next
      map <- tryCatch(sym2entrez(genes), error = function(e) NULL)
      if (is.null(map)) next
      run_ora_db(unique(map$ENTREZID),
                 sprintf("biplot_%s_%s", tag, gsub("[^A-Za-z0-9]+", "_", ct)))
    }
  }
  cat(sprintf("\n[clusterProfiler] done -> %s/ (FDR cutoff %.2f; FDR_pass column at 0.10)\n",
              cp_dir, PARAMS$pathway_fdr))
}

# =============================================================================
# MEDIATION-FOCUSED OUTPUTS (self-contained; after ML + fgsea).
# Reframing: mediators of exposure -> SSc live in the SHARED set (associated
# with BOTH exposure and disease). Exposure-exclusive = biomarkers; disease-
# exclusive = SSc biology unrelated to these exposures; shared = where mediators
# must be. These are candidates "consistent with mediation under observational
# assumptions", NOT established mediators - the causal claim rests on ex vivo
# validation. Reads inp$factorial (gene-symbol keyed) and inp$fdr (re-exported
# gene-symbol keyed). Guarded: missing inputs skip with a message.
# =============================================================================
{
  FACT <- if (exists("inp") && !is.null(inp$factorial)) inp$factorial else NULL
  FDRT <- if (exists("inp") && !is.null(inp$fdr)) inp$fdr else NULL
  # EXPLORATORY section - thresholds uniform and loose by design: FDR<0.1
  # everywhere, and nominal p<0.05 where a nominal p exists (fdr task tables).
  # factorial carries only FDR columns, so its membership is FDR<0.1.
  med_fdr      <- 0.10    # FDR bar, used everywhere
  med_dis_fdr  <- 0.10    # disease membership (factorial)
  med_exp_fdr  <- 0.10    # exposure membership (factorial)
  med_task_p   <- 0.05    # nominal p bar for fdr task tables (onset worker assoc)
  
  if (is.null(FACT)) {
    cat("\n[mediation] inp$factorial not found - mediation blocks skipped.\n")
  } else {
    need_cols <- c("disease_logFC","disease_FDR","inter_logFC","inter_FDR","exposure_FDR")
    stopifnot("factorial missing required columns" = all(need_cols %in% names(FACT)))
    fact_genes <- rownames(FACT)
    stopifnot("factorial has no rownames (gene symbols)" = !is.null(fact_genes) && length(fact_genes) > 0)
    
    # -------------------------------------------------------------------------
    # partial Spearman of a protein vs a raw JEM score, adjusting age/sex/smoking.
    # Partial correlation via residualising both sides on the covariates (rank
    # space for Spearman). Returns rho and p, NA if too few complete cases.
    # -------------------------------------------------------------------------
    partial_spearman <- function(y, x, covdf) {
      ok <- stats::complete.cases(y, x, covdf)
      if (sum(ok) < 10) return(c(rho = NA_real_, p = NA_real_, n = sum(ok)))
      y <- y[ok]; x <- x[ok]; cov <- covdf[ok, , drop = FALSE]
      ry <- rank(y); rx <- rank(x)
      mm <- model.matrix(~ ., data = cov)
      resy <- residuals(lm.fit(mm, ry)); resx <- residuals(lm.fit(mm, rx))
      ct <- suppressWarnings(cor.test(resy, resx, method = "pearson"))  # pearson on ranks-residuals = partial spearman
      c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
    }
    
    # covariate frame aligned to expr rows
    covdf_all <- data.frame(
      age = suppressWarnings(as.numeric(meta$age)),
      sex = factor(as.character(meta$sex)),
      smoke = factor(as.character(meta$current_smoker)),
      row.names = rownames(meta), stringsAsFactors = FALSE)
    
    is_pat <- meta$cohort_specific == "PATIENT"
    is_wrk <- meta$cohort_specific == "WORKER"
    
    # dose helper: protein gene -> JEM agent, within a sample subset
    dose_for <- function(gene, agent_col, subset_lgl) {
      if (!gene %in% colnames(expr)) return(c(rho = NA_real_, p = NA_real_, n = 0))
      if (!agent_col %in% colnames(exposure)) return(c(rho = NA_real_, p = NA_real_, n = 0))
      idx <- subset_lgl & !is.na(subset_lgl)
      partial_spearman(expr[idx, gene], exposure[idx, agent_col], covdf_all[idx, , drop = FALSE])
    }
    
    # =======================================================================
    # 1. SHARED-SET MEDIATOR TABLE (per agent).
    # Membership is NOMINAL p from each agent's biplot: p_dis<0.05 AND
    # (p_exp<0.05 OR p_wrk<0.05) - matches the DE side, deliberately permissive
    # (exposure axes are near-null at FDR, an FDR gate would empty the set). FDR
    # reported per axis as flag, never a membership gate. Effect directions and
    # category come from the biplot; dose-response is that agent's JEM score.
    # =======================================================================
    med_nom_p <- 0.05
    agent_tags <- c(any = "any", crystalline_silica = "crystalline_silica",
                    solvents = "solvents")
    # agent -> JEM dose column (any has no single agent -> use stronger of the two)
    agent_dose_col <- c(any = NA, crystalline_silica = "crystalline_silica",
                        solvents = "solvents")
    bp <- NULL   # keep the 'any' biplot for the onset disease call below
    med_all <- list()
    for (tg in names(agent_tags)) {
      bpf <- file.path(PARAMS$out_dir, sprintf("biplot_%s.csv", tg))
      if (!file.exists(bpf)) { cat(sprintf("[mediator] biplot_%s.csv not found - agent skipped\n", tg)); next }
      b <- read.csv(bpf, stringsAsFactors = FALSE, check.names = FALSE)
      for (nm in c("gene","p_exp","p_dis","p_wrk","lfc_exp","lfc_dis","lfc_wrk","category"))
        if (!nm %in% names(b)) stop(sprintf("biplot_%s.csv missing '%s' for mediator", tg, nm))
      b <- b[!duplicated(b$gene), ]
      b$fdr_exp <- p.adjust(b$p_exp, "BH"); b$fdr_dis <- p.adjust(b$p_dis, "BH")
      b$fdr_wrk <- p.adjust(b$p_wrk, "BH")
      rownames(b) <- b$gene
      if (tg == "any") bp <- b
      dis_ok <- !is.na(b$p_dis) & b$p_dis < med_nom_p
      exp_ok <- (!is.na(b$p_exp) & b$p_exp < med_nom_p) | (!is.na(b$p_wrk) & b$p_wrk < med_nom_p)
      genes <- b$gene[dis_ok & exp_ok]
      if (!length(genes)) next
      
      dcol <- agent_dose_col[[tg]]
      rows <- lapply(genes, function(g) {
        br <- b[g, ]
        # dose: this agent's JEM column; for 'any' take the stronger of both
        if (is.na(dcol)) {
          d_si_p <- dose_for(g, "crystalline_silica", is_pat); d_so_p <- dose_for(g, "solvents", is_pat)
          d_si_w <- dose_for(g, "crystalline_silica", is_wrk); d_so_w <- dose_for(g, "solvents", is_wrk)
          pick <- if (all(is.na(c(d_si_p["rho"], d_so_p["rho"])))) "crystalline_silica"
          else c("crystalline_silica","solvents")[which.max(c(abs(d_si_p["rho"]), abs(d_so_p["rho"])))]
          dS <- if (pick == "crystalline_silica") d_si_p else d_so_p
          dW <- if (pick == "crystalline_silica") d_si_w else d_so_w
        } else {
          dS <- dose_for(g, dcol, is_pat); dW <- dose_for(g, dcol, is_wrk)
        }
        rho_s <- unname(dS["rho"])
        data.frame(
          gene = g, tag = tg, category = br$category,
          exposure_logFC = br$lfc_exp, disease_logFC = br$lfc_dis, worker_logFC = br$lfc_wrk,
          sign_concordant_exp_dis = !is.na(br$lfc_exp) & !is.na(br$lfc_dis) & sign(br$lfc_exp) == sign(br$lfc_dis),
          sign_concordant_wrk_dis = !is.na(br$lfc_wrk) & !is.na(br$lfc_dis) & sign(br$lfc_wrk) == sign(br$lfc_dis),
          dose_rho_SSc = rho_s, dose_p_SSc = unname(dS["p"]),
          dose_rho_worker = unname(dW["rho"]), dose_p_worker = unname(dW["p"]),
          dose_responsive = !is.na(rho_s) & abs(rho_s) > 0.2,
          platelet_cytoskeletal_QC = NA,   # filled by annotation block
          specificity = NA_character_,      # filled by annotation block
          disease_FDR = br$fdr_dis, exposure_FDR = br$fdr_exp, worker_FDR = br$fdr_wrk,
          disease_FDR_pass  = !is.na(br$fdr_dis) & br$fdr_dis < med_fdr,
          exposure_FDR_pass = !is.na(br$fdr_exp) & br$fdr_exp < med_fdr,
          worker_FDR_pass   = !is.na(br$fdr_wrk) & br$fdr_wrk < med_fdr,
          stringsAsFactors = FALSE)
      })
      med_all[[tg]] <- do.call(rbind, rows)
    }
    
    if (!length(med_all)) {
      cat("\n[mediator] no shared proteins across agents (nominal p) - table skipped.\n")
    } else {
      med <- do.call(rbind, med_all)
      # column order = requested schema (mediator_priority/fdr_tier added later)
      col_order <- c("gene","tag","category","exposure_logFC","disease_logFC","worker_logFC",
                     "sign_concordant_exp_dis","sign_concordant_wrk_dis","dose_rho_SSc","dose_p_SSc",
                     "dose_rho_worker","dose_p_worker","dose_responsive","platelet_cytoskeletal_QC",
                     "specificity","disease_FDR","exposure_FDR","worker_FDR","disease_FDR_pass",
                     "exposure_FDR_pass","worker_FDR_pass")
      med <- med[, intersect(col_order, names(med))]
      attr(med, "note") <- "per-agent shared set; membership nominal p<0.05 (permissive); FDR per axis is a flag not a gate. candidates consistent with mediation under observational assumptions, not established. worker dose site-confounded."
      write.csv(med, file.path(PARAMS$out_dir, "mediator_ml.csv"), row.names = FALSE)
      cat(sprintf("\n[mediator] per-agent shared set: %d rows across %d agents\n", nrow(med), length(med_all)))
      cat(sprintf("  exp-dis concordant: %d | wrk-dis concordant: %d | dose-responsive: %d\n",
                  sum(med$sign_concordant_exp_dis, na.rm = TRUE),
                  sum(med$sign_concordant_wrk_dis, na.rm = TRUE),
                  sum(med$dose_responsive, na.rm = TRUE)))
      cat("  wrote mediator_ml.csv (annotation block adds specificity/QC/priority/fdr_tier)\n")
    }
    
    # =======================================================================
    # 2. ONSET CANDIDATES: exposure-perturbed in workers AND disease-associated.
    # Worker-exposure association from the re-exported (symbol-keyed) fdr task
    # tables. Onset = pre-disease perturbation proxy (exposed non-diseased
    # workers) that is also disease-associated.
    # =======================================================================
    if (is.null(FDRT)) {
      cat("\n[onset] inp$fdr not found - onset block skipped.\n")
    } else {
      worker_tasks <- intersect(c("crystalline_silica","solvents"), names(FDRT))
      if (!length(worker_tasks)) {
        cat("\n[onset] no crystalline_silica/solvents fdr tables - onset skipped.\n")
      } else {
        # a gene is worker-exposure-associated if sig in ANY agent task table.
        # requires symbol-keyed fdr tables (re-exported); fail loudly if not.
        wk_assoc <- lapply(worker_tasks, function(tk) {
          tab <- FDRT[[tk]]
          if (is.null(rownames(tab)) || !"adj.P.Val" %in% names(tab)) return(NULL)
          hit <- rownames(tab)[!is.na(tab$adj.P.Val) & tab$adj.P.Val < med_fdr &
                                 !is.na(tab$P.Value) & tab$P.Value < med_task_p]
          if (!length(hit)) return(NULL)          # no significant genes in this task
          data.frame(gene = hit, task = tk, stringsAsFactors = FALSE)
        })
        wk_assoc <- do.call(rbind, wk_assoc[!vapply(wk_assoc, is.null, logical(1))])
        if (is.null(wk_assoc) || !nrow(wk_assoc)) {
          cat("\n[onset] no worker-exposure-significant genes at FDR<", med_fdr,
              " in the agent tables (or tables not symbol-keyed) - onset skipped.\n", sep = "")
        } else {
          shared_check <- intersect(unique(wk_assoc$gene), fact_genes)
          if (length(shared_check) < 0.3 * length(unique(wk_assoc$gene)))
            warning("[onset] low overlap between fdr-table genes and factorial genes - are the fdr tables symbol-keyed?")
          
          wk_genes <- unique(wk_assoc$gene)
          # disease-associated for onset: nominal p from biplot if available, else
          # factorial FDR. Onset needs a disease call; use biplot nominal p to
          # match the mediator membership basis when the biplot is present.
          if (!is.null(bp)) {
            dis_genes <- bp$gene[!is.na(bp$p_dis) & bp$p_dis < med_nom_p]
          } else {
            dis_genes <- fact_genes[!is.na(FACT$disease_FDR) & FACT$disease_FDR < med_fdr]
          }
          onset_genes <- intersect(wk_genes, dis_genes)
          if (!length(onset_genes)) {
            cat("\n[onset] no genes both worker-exposure-perturbed AND disease-associated.\n")
          } else {
            onset <- data.frame(gene = onset_genes, stringsAsFactors = FALSE)
            onset$disease_logFC <- FACT[onset$gene, "disease_logFC"]
            onset$disease_FDR   <- FACT[onset$gene, "disease_FDR"]
            onset$exposure_FDR  <- FACT[onset$gene, "exposure_FDR"]
            onset$worker_tasks  <- vapply(onset$gene, function(g)
              paste(sort(wk_assoc$task[wk_assoc$gene == g]), collapse = ";"), character(1))
            # per-category FDR pass flags (factorial FDR for disease/exposure)
            onset$disease_FDR_pass  <- !is.na(onset$disease_FDR)  & onset$disease_FDR  < med_fdr
            onset$exposure_FDR_pass <- !is.na(onset$exposure_FDR) & onset$exposure_FDR < med_fdr
            # worker FDR pass: min adj.P.Val across the gene's significant tasks
            onset$worker_FDR_pass <- vapply(onset$gene, function(g) {
              tks <- wk_assoc$task[wk_assoc$gene == g]
              any(vapply(tks, function(tk) {
                tab <- FDRT[[tk]]
                g %in% rownames(tab) && !is.na(tab[g, "adj.P.Val"]) && tab[g, "adj.P.Val"] < med_fdr
              }, logical(1)))
            }, logical(1))
            # triple-stringent: all three FDR-pass
            onset$triple_stringent <- onset$disease_FDR_pass & onset$exposure_FDR_pass & onset$worker_FDR_pass
            onset$site_confounded <- TRUE
            onset <- onset[order(!onset$triple_stringent, onset$disease_FDR), ]
            attr(onset, "note") <- "membership: worker nominal p<0.05 & FDR<0.1, disease nominal p<0.05. FDR flags reported per category. site-confounded (workers/controls differ by cohort). pre-disease proxy consistent with mediation, not established."
            write.csv(onset, file.path(PARAMS$out_dir, "onset_ml.csv"), row.names = FALSE)
            cat(sprintf("\n[onset] %d onset candidates (worker-exposure-perturbed AND disease-associated)\n", nrow(onset)))
            cat(sprintf("  triple-stringent (all three FDR<%.2f): %d\n", med_fdr, sum(onset$triple_stringent, na.rm = TRUE)))
            cat("  wrote onset_ml.csv (worker columns site-confounded; see note attr)\n")
          }
        }
      }
    }
  }
  
  # =========================================================================
  # 3. PATHWAY ONSET/ENDPOINT ANNOTATION: tag each fgsea pathway by axis.
  # onset = upstream/exposure-initiated; endpoint = established-disease-state.
  # Added to a copy of each contrast's fgsea; written as one combined table.
  # =========================================================================
  onset_pat  <- "inflammasome|nlrp3|il_?1|interleukin_?1|oxidative|reactive_oxygen|tgf|fibrosis|fibrotic|endothel|vascular|angiogen|interferon|type_i_ifn"
  endpoint_pat <- "complement|humoral|immunoglobulin|antibody"
  axis_tag <- function(nm) {
    n <- tolower(nm)
    ifelse(grepl(onset_pat, n), "onset",
           ifelse(grepl(endpoint_pat, n), "endpoint", "other"))
  }
  fg_rows <- list()
  for (nm in names(results)) {
    r <- results[[nm]]
    if (is.null(r) || is.null(r$fgsea) || !nrow(r$fgsea)) next
    fg <- r$fgsea
    fg$axis_relevance <- axis_tag(fg$pathway)
    fg$contrast <- nm
    keep <- intersect(c("contrast","collection","pathway","NES","pval","padj","sig","axis_relevance"), names(fg))
    fg_rows[[nm]] <- fg[, keep]
  }
  if (length(fg_rows)) {
    fg_all <- do.call(rbind, fg_rows)
    write.csv(fg_all, file.path(PARAMS$out_dir, "fgsea_axis_annotated.csv"), row.names = FALSE)
    tb <- table(fg_all$axis_relevance[fg_all$sig %in% TRUE])
    cat("\n[pathway axis] annotated fgsea pathways by onset/endpoint/other.\n")
    cat("  among enriched pathways: onset=", sum(fg_all$sig %in% TRUE & fg_all$axis_relevance == "onset"),
        " endpoint=", sum(fg_all$sig %in% TRUE & fg_all$axis_relevance == "endpoint"),
        " other=", sum(fg_all$sig %in% TRUE & fg_all$axis_relevance == "other"), "\n", sep = "")
    cat("  wrote fgsea_axis_annotated.csv\n")
  } else {
    cat("\n[pathway axis] no fgsea results to annotate - skipped.\n")
  }
}

# =============================================================================
# MEDIATOR / ONSET ANNOTATION + RE-RANKING (self-contained; new columns only).
# Mirrors the DE-side annotation so the two pipelines' candidate lists are
# comparable. Reads mediator_ml.csv / onset_ml.csv, adds annotation columns,
# re-ranks, rewrites. Does not touch the tables' construction.
#
# The raw candidate lists are dominated by two classes that pass concordance and
# dose filters but are not credible exposure->SSc mediators:
#   (1) platelet secretome + cytoskeleton - pre-analytically confounded (platelet
#       activation/contamination during draw/spin moves the whole module in
#       lockstep) AND genuine SSc platelet biology, so unresolvable: DOWN-WEIGHT,
#       do not delete.
#   (2) generic acute-phase reactants - rise in any inflammation, near-zero
#       mechanistic specificity for the exposure->SSc path: down-weight.
# Mechanistically specific onset proteins (endothelial, inflammasome, type I IFN,
# TGF-beta/fibrosis, ECM, terminal complement, macrophage) are pushed up.
# The curated lists are a STARTING annotation, hand-built from onset-relevant
# pathways, NOT exhaustive - "other" is not "uninteresting". All remain
# candidates consistent with mediation under observational assumptions, not
# established mediators.
# =============================================================================
{
  # ONSET / ENDPOINT gene sets derived from ACTUAL MSigDB pathway membership
  # (the PATHWAYS object loaded for fgsea), not a hand list. A protein is
  # onset-mechanistic because it belongs to a named pathway whose set name matches
  # onset-relevant terms - reproducible and citable. Endpoint likewise. This
  # catches proteins a hand list misses (any complement gene via COMPLEMENT, any
  # ECM/collagen gene via matrix terms, etc). The acute-phase panel stays an
  # explicit override - a short, well-defined non-specific list.
  onset_terms    <- "INFLAMMASOME|INTERLEUKIN_1|IL1|IL_1|INTERFERON_ALPHA|INTERFERON_BETA|TYPE_I_INTERFERON|IFN_ALPHA|TGF_?BETA|EPITHELIAL_MESENCHYMAL|FIBROSIS|FIBROTIC|COLLAGEN|EXTRACELLULAR_MATRIX|_ECM_|ANGIOGENESIS|ENDOTHELIAL|VASCULAT|OXIDATIVE_STRESS|REACTIVE_OXYGEN|COMPLEMENT"
  endpoint_terms <- "HUMORAL|IMMUNOGLOBULIN|B_CELL|BCR|ADAPTIVE_IMMUNE|ANTIBODY"
  ACUTE_PHASE <- c("CRP","SAA1","SAA2","SAA4","LBP","HP","HPX","FGA","FGB","FGG",
                   "SERPINA1","SERPINA3","ORM1","ORM2","AHSG","TTR","APOA1","ALB","A2M","CP")
  PLATELET_CYTO <- c("PF4","PPBP","THBS1","ITGA2B","GP1BA","GP1BB","MMRN1","CAVIN2",
                     "VWF","SELP","TREML1","CLEC1B","GP6","F13A1","ACTA2","ACTG1","ACTB","ACTN1",
                     "MYH9","MYL6","MYL9","MYL12A","TLN1","VCL","ZYX","FLNA","PFN1","TPM4","TUBA4A",
                     "TUBA1B","TUBA1A","TUBA1C","TUBB","CAPZA1","WDR1","RAP1B","YWHAB","YWHAZ",
                     "CLIC1","GSN","AHNAK","TMSB4X")
  
  # build onset/endpoint gene unions from pathway membership
  ONSET_MECH <- character(0); ENDPOINT_GENES <- character(0)
  if (exists("PATHWAYS") && !is.null(PATHWAYS)) {
    allsets <- unlist(PATHWAYS, recursive = FALSE)   # collection.setname -> genes
    set_names <- names(allsets)
    onset_sets    <- set_names[grepl(onset_terms, set_names, ignore.case = TRUE)]
    endpoint_sets <- set_names[grepl(endpoint_terms, set_names, ignore.case = TRUE)]
    ONSET_MECH     <- unique(unlist(allsets[onset_sets], use.names = FALSE))
    ENDPOINT_GENES <- unique(unlist(allsets[endpoint_sets], use.names = FALSE))
    cat(sprintf("\n[annotate] pathway-derived specificity: %d onset sets -> %d genes; %d endpoint sets -> %d genes\n",
                length(onset_sets), length(ONSET_MECH), length(endpoint_sets), length(ENDPOINT_GENES)))
    if (length(ONSET_MECH) > 4000)
      cat("  WARNING: onset gene set very large (>4000) - term match may be too broad, consider tightening.\n")
  } else {
    cat("\n[annotate] PATHWAYS not available - specificity falls back to acute-phase override only.\n")
  }
  
  annotate_specificity <- function(genes) {
    # onset-mechanistic wins over endpoint if a gene is in both (onset is the
    # mechanism of interest); acute-phase is a separate axis handled in scoring.
    ifelse(genes %in% ONSET_MECH, "onset-mechanistic",
           ifelse(genes %in% ENDPOINT_GENES, "endpoint",
                  ifelse(genes %in% ACUTE_PHASE, "generic-acute-phase", "other")))
  }
  
  # ---- mediator table ----
  med_path <- file.path(PARAMS$out_dir, "mediator_ml.csv")
  if (!file.exists(med_path)) {
    cat("\n[annotate] mediator_ml.csv not found (shared set was empty) - skipped.\n")
  } else {
    med <- read.csv(med_path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"gene" %in% names(med)) {
      cat("[annotate] mediator_ml.csv has no 'gene' column - skipped.\n")
    } else {
      med$platelet_cytoskeletal_QC <- med$gene %in% PLATELET_CYTO
      med$specificity <- annotate_specificity(med$gene)
      # dose-responsive = existing inline definition (|SSc dose rho| > 0.2)
      # dose-responsive column already computed in the mediator block
      dose_resp <- !is.na(med$dose_responsive) & med$dose_responsive
      # concordance for priority: either axis concordant with disease counts
      conc <- (!is.na(med$sign_concordant_exp_dis) & med$sign_concordant_exp_dis) |
        (!is.na(med$sign_concordant_wrk_dis) & med$sign_concordant_wrk_dis)
      med$mediator_priority <-
        as.integer(conc) * 1L +
        as.integer(dose_resp) * 1L +
        as.integer(med$specificity == "onset-mechanistic") * 2L -
        as.integer(med$platelet_cytoskeletal_QC) * 2L -
        as.integer(med$specificity == "generic-acute-phase") * 1L
      # FDR tier: 2 = disease AND >=1 exposure axis pass FDR; 1 = exactly one axis
      # passes; 0 = nominal only. Uses the per-axis FDR flags already on the table.
      dfp <- if ("disease_FDR_pass"  %in% names(med)) med$disease_FDR_pass  else FALSE
      efp <- if ("exposure_FDR_pass" %in% names(med)) med$exposure_FDR_pass else FALSE
      wfp <- if ("worker_FDR_pass"   %in% names(med)) med$worker_FDR_pass   else FALSE
      n_axis_pass <- as.integer(dfp) + as.integer(efp) + as.integer(wfp)
      med$fdr_tier <- ifelse(dfp & (efp | wfp), 2L, ifelse(n_axis_pass >= 1, 1L, 0L))
      # sort: fdr_tier desc, then mediator_priority desc, then |dose rho| desc
      med <- med[order(-med$fdr_tier, -med$mediator_priority,
                       -abs(replace(med$dose_rho_SSc,
                                    is.na(med$dose_rho_SSc), 0))), ]
      final_order <- c("gene","tag","category","exposure_logFC","disease_logFC","worker_logFC",
                       "sign_concordant_exp_dis","sign_concordant_wrk_dis","dose_rho_SSc","dose_p_SSc",
                       "dose_rho_worker","dose_p_worker","dose_responsive","platelet_cytoskeletal_QC",
                       "specificity","disease_FDR","exposure_FDR","worker_FDR","disease_FDR_pass",
                       "exposure_FDR_pass","worker_FDR_pass","fdr_tier","mediator_priority")
      # exact schema: keep only these columns, in this order, nothing more.
      missing_cols <- setdiff(final_order, names(med))
      if (length(missing_cols))
        stop("mediator table missing expected columns: ", paste(missing_cols, collapse = ", "))
      med <- med[, final_order]
      write.csv(med, med_path, row.names = FALSE)
      cat(sprintf("\n[annotate] mediator_ml.csv re-ranked: %d onset-mechanistic, %d endpoint, %d platelet-QC, %d generic-acute-phase\n",
                  sum(med$specificity == "onset-mechanistic"),
                  sum(med$specificity == "endpoint"),
                  sum(med$platelet_cytoskeletal_QC),
                  sum(med$specificity == "generic-acute-phase")))
      cat(sprintf("  FDR tiers: tier2 (disease+exposure FDR)=%d  tier1 (one axis FDR)=%d  tier0 (nominal only)=%d\n",
                  sum(med$fdr_tier == 2), sum(med$fdr_tier == 1), sum(med$fdr_tier == 0)))
      cat("  top 10 by tier>priority>dose: ",
          paste(head(med$gene, 10), collapse = ", "), "\n", sep = "")
    }
  }
  
  # ---- onset table ----
  onset_path <- file.path(PARAMS$out_dir, "onset_ml.csv")
  if (!file.exists(onset_path)) {
    cat("\n[annotate] onset_ml.csv not found (onset set was empty) - skipped.\n")
  } else {
    onset <- read.csv(onset_path, stringsAsFactors = FALSE, check.names = FALSE)
    if (!"gene" %in% names(onset)) {
      cat("[annotate] onset_ml.csv has no 'gene' column - skipped.\n")
    } else {
      onset$platelet_cytoskeletal_QC <- onset$gene %in% PLATELET_CYTO
      onset$specificity <- annotate_specificity(onset$gene)
      trip <- if ("triple_stringent" %in% names(onset))
        (!is.na(onset$triple_stringent) & onset$triple_stringent) else rep(FALSE, nrow(onset))
      # FDR tier (same scheme as mediator): 2 = disease AND >=1 exposure axis FDR;
      # 1 = exactly one axis passes FDR; 0 = nominal only. Triple-stringent genes
      # are tier 2 by construction.
      odfp <- if ("disease_FDR_pass"  %in% names(onset)) onset$disease_FDR_pass  else FALSE
      oefp <- if ("exposure_FDR_pass" %in% names(onset)) onset$exposure_FDR_pass else FALSE
      owfp <- if ("worker_FDR_pass"   %in% names(onset)) onset$worker_FDR_pass   else FALSE
      o_npass <- as.integer(odfp) + as.integer(oefp) + as.integer(owfp)
      onset$fdr_tier <- ifelse(odfp & (oefp | owfp), 2L, ifelse(o_npass >= 1, 1L, 0L))
      # sort: fdr_tier desc, then onset-mechanistic, then triple-stringent, then
      # de-prioritise platelet-QC.
      onset <- onset[order(-onset$fdr_tier,
                           -(onset$specificity == "onset-mechanistic"),
                           -as.integer(trip),
                           onset$platelet_cytoskeletal_QC), ]
      write.csv(onset, onset_path, row.names = FALSE)
      cat(sprintf("\n[annotate] onset_ml.csv re-ranked: %d onset-mechanistic, %d endpoint, %d platelet-QC, %d generic-acute-phase\n",
                  sum(onset$specificity == "onset-mechanistic"),
                  sum(onset$specificity == "endpoint"),
                  sum(onset$platelet_cytoskeletal_QC),
                  sum(onset$specificity == "generic-acute-phase")))
      cat(sprintf("  FDR tiers: tier2=%d tier1=%d tier0=%d\n",
                  sum(onset$fdr_tier == 2), sum(onset$fdr_tier == 1), sum(onset$fdr_tier == 0)))
      cat("  top 10 (tier>onset-mechanistic>stringent): ",
          paste(head(onset$gene, 10), collapse = ", "), "\n", sep = "")
    }
  }
}