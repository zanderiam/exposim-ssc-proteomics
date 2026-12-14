# =============================================================================
# 01  STAGE 1 - plasma DIA proteome: QC, normalization, imputation, limma DEA
# EXPOSIM/EXIMIOUS - occupational exposure x systemic sclerosis (SSc)
# -----------------------------------------------------------------------------
# Manuscript: Methods 2.1 (exposure classification), 2.2.1 (pre-processing),
#             2.2.2 (differential abundance).
# Inputs    : data/Data_group1.xlsx  (Spectronaut DIA; sheet 1 plate legend,
#                                      sheet 2 PG-level quantities)
#             data/metadata_prot.xlsx (subject metadata + JEM exposure scores)
# Outputs   : results/proteomics/ limma_<contrast>.csv, stage1_objects.rds,
#             QC/exposure diagnostics (P1_*, 0*_*.pdf), Phase-1 tables.
# Run       : first script of the stage-1 session. Run via run_all.R, or source
#             scripts 01-08 in order in a single R session (they share objects).
# =============================================================================

# =============================================================================
# EXPOSIM Stage 1 -- Proteomic QC + preprocessing + differential analysis
# Single end-to-end script.  Spectronaut (DIA, PG-level) -> limma.
#
# PIPELINE ORDER (DIA-appropriate):
#   ingest (xlsx) -> align -> raw-distribution inspection -> per-group
#   missingness filter -> normalize (compare, then apply) -> QC (PCA +
#   clustering + outlier flagging on normalized data) -> kNN impute ->
#   limma 4 contrasts -> export
#
# DESIGN (four-level group):
#   SSc_exp / SSc_unexp  (PATIENT split by OCCUPATIONALLY EXPOSED OR NOT 1/0)
#   WDS (WORKER, exposed) / CTRL (CONTROL, unexposed)
#   Cohort comes from COHORT SPECIFIC (PATIENT/WORKER/CONTROL); the canonical
#   ID tag and the COHORT column are used only as cross-checks.
#
# KEY FACTS BAKED IN:
#   - Metadata header is irregular: real names split across rows 1-2, a Class
#     annotation in row 3, data from row 4. Header is coalesced (row1 wins for
#     real names, else row2; merged banners excluded).
#   - Spectronaut workbook: sheet 1 = plate legend (3 plate blocks), sheet 2 =
#     PG data. Plate map is built from sheet 1; UCL entries + 'missing'/'x'
#     wells are dropped.
#   - Normalization is an EXPLICIT pre-step (lmFit does NOT normalize in the
#     proteomics path). Normalized matrix feeds both QC and the model.
#   - Outliers are FLAGGED only (removal block provided, commented).
#   - DIA missingness is often left-censored (MNAR); kNN assumes ~MCAR. kNN is
#     used per methodology; a QRILC/MinProb (imputeLCMD) re-run is the
#     recommended robustness check.
#
# Edit everything in PARAMS. The body contains no hard-coded numbers.
# Run top to bottom; stop at any failed stopifnot() -- they guard the
# silent-failure points (header parse, sample alignment, group sizes).
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(janitor)
  library(readxl)
  library(limma)
  library(impute)        # impute.knn                          (Bioconductor)
  library(matrixStats)
  library(MASS)          # cov.rob for robust Mahalanobis
  library(pheatmap)
  library(RColorBrewer)
  library(vsn)
  library(variancePartition)
})
# MASS::select masks dplyr::select -> always qualify dplyr::select below.

# =============================================================================
# PARAMS
# =============================================================================
PARAMS <- list(
  
  # ---- inputs ----
  path_proteo_xlsx    = "data/Data_group1.xlsx",
  proteo_legend_sheet = 1,
  proteo_data_sheet   = 2,
  path_meta_xlsx      = "data/metadata_prot.xlsx",
  out_dir             = "results/proteomics",
  seed                = 42,
  
  # ---- metadata header handling ----
  # row-1 strings that are merged-block banners, NOT real column names
  header_banners = c("OCCUPATIONAL EXPOSURE PROFILE", "COVARIATES"),
  meta_data_start_row = 4,   # first data row (after rows 1-2 header, 3 = Class)
  
  # ---- cohort / exposure coding (after clean_names) ----
  col_cohort_specific = "cohort_specific",   # PATIENT / WORKER / CONTROL
  col_exposed         = "occupationally_exposed_or_not",  # 1 / 0
  col_sample_id       = "sample_id",
  col_plate           = "plate",
  val_patient = "PATIENT", val_worker = "WORKER", val_control = "CONTROL",
  
  # ---- COHORT EXCLUSION ----
  # Drop these cohorts (matched to the COHORT column, case-insensitive) entirely
  # at the start, before Phase 1, so they are absent from ALL downstream
  # calculations (tertiles, grouping, contrasts, Track 2). Empty = exclude none.
  # e.g. exclude_cohorts = c("Rom_Ctrl", "Porcelain")
  exclude_cohorts = c("Solvent"),
  # WDS controls (unexposed WDS-cohort samples) are merged into the CTRL cohort
  # label but sit high on platelet/coagulation proteins, biasing the disease
  # contrast. Set TRUE to relabel them "Wds_Ctrl" and drop them from analysis.
  exclude_wds_controls = FALSE,
  # Sensitivity: restrict named contrasts to male subjects only. The exposed
  # groups are 100% male, so exposure/worker contrasts are sex-confounded;
  # running them males-only holds sex constant by design. Empty = off.
  males_only_contrasts = c(),
  males_only_sex_value = "M",
  
  # ---- NA tokens in value cells ----
  na_tokens = c("No Data","data missing","NaN","/","missing data","> ULOQ",
                "#VALUE!","#VALUE","#N/A","#DIV/0!","#REF!","#NAME?"),
  
  # ---- COVARIATES: edit this vector to set the model adjustment set ----
  covariates = c(
    "age",
    "sex"
    , "current_smoker"
    , "cohort"                 # sub-cohort identity (replaces plate as batch term)
    # , "corticosteroid_use"    # dropped: ~all steroid use is in patients -> aliased with disease
    # , "immunosuppressant_use" # dropped: same problem (0.73 imbalance with disease)
  ),
  
  # ---- PER-CONTRAST COVARIATE FORMULAS (Option B) ----
  # Each contrast is fit with its OWN covariate set. Contrasts not listed in
  # contrast_covariates use default_covariates. The rank guard drops any listed
  # covariate that is constant/aliased within that contrast's subset, so lists
  # need not be minimal. corticosteroid_use is only valid WITHIN SSc (it is a
  # disease proxy across disease status), so add it only to within-SSc contrasts.
  default_covariates  = c("age", "sex", "current_smoker", "cohort"),
  contrast_covariates = list(
    # PRIMARY per-contrast overrides. Treatment covariates (corticosteroid_use,
    # immunosuppressant_use) are DELIBERATELY NOT here: they are downstream of
    # disease (mediators/colliders on the exposure->disease axis), so adjusting
    # for them in the primary model biases the exposure estimate toward null.
    # They are applied only in the labelled sensitivity fits (sensitivity_covariates).
    # Within-SSc contrasts keep age+sex+current_smoker (cohort is constant among
    # SSc and drops automatically), matching the default -- so no override needed.
    #
    # vs-CTRL and disease contrasts DROP cohort: there cohort is collinear with
    # the SSc/worker-vs-control grouping (e.g. SSc patients are cohort "Ssc",
    # controls are the control cohorts), so including it aliases with grp. The
    # aliased columns were being resolved path-dependently by drop_aliased,
    # producing different logFCs for the same contrast across fit paths. Dropping
    # cohort here makes the fit estimable and stable.
    disease_in_unexp    = c("age","sex","current_smoker"),
    disease_in_exp      = c("age","sex","current_smoker"),
    disease_in_low      = c("age","sex","current_smoker"),
    worker_exp_vs_CTRL  = c("age","sex","current_smoker"),
    SSc_exp_vs_CTRL     = c("age","sex","current_smoker"),
    SSc_unexp_vs_CTRL   = c("age","sex","current_smoker")
  ),
  
  # ---- SENSITIVITY analysis: refit these contrasts ALSO with extra covariates,
  # written as <contrast>_txadj. Used to check robustness of an exposure effect
  # to treatment, WITHOUT letting treatment define the primary result.
  sensitivity_covariates = list(
    SSc_low_vs_SSc_unexp  = c("age","sex","current_smoker","corticosteroid_use","immunosuppressant_use"),
    SSc_high_vs_SSc_unexp = c("age","sex","current_smoker","corticosteroid_use","immunosuppressant_use"),
    SSc_high_vs_SSc_low   = c("age","sex","current_smoker","corticosteroid_use","immunosuppressant_use"),
    exp_in_SSc            = c("age","sex","current_smoker","corticosteroid_use","immunosuppressant_use"),
    exp_low_in_SSc        = c("age","sex","current_smoker","corticosteroid_use","immunosuppressant_use"),
    exp_high_vs_low_SSc   = c("age","sex","current_smoker","corticosteroid_use","immunosuppressant_use")
  ),
  
  # ---- TRACK 2: per-exposure contrast selection (Reading 1). DEFAULT = NONE:
  # an exposure runs ONLY if listed here, and only the contrasts named.
  # Seven per-exposure groups: CTRL (true controls), worker_unexp/low/atrisk,
  # SSc_unexp/low/atrisk (workers and patients split by THAT exposure's level).
  # Available contrast names:
  #   exp_in_SSc, exp_in_worker          (atrisk >=0.5 vs unexposed <0.1)
  #   disease_in_exp                     (SSc_atrisk vs worker_atrisk)
  #   disease_in_unexp                   (SSc_unexp vs CTRL)
  #   worker_exp_vs_CTRL, SSc_exp_vs_CTRL, SSc_unexp_vs_CTRL  (vs true controls)
  #   exp_low_in_SSc, exp_low_in_worker  (minimal [0.1,0.5) vs unexposed)
  #   exp_high_vs_low_SSc, exp_high_vs_low_wrk  (atrisk vs minimal)
  #   disease_in_low                     (SSc_low vs worker_low)
  #   trend_SSc, trend_worker            (ordinal unexp<low<atrisk dose-trend)
  exposure_contrasts = list(
    crystalline_silica = c("exp_in_SSc", "exp_in_worker", "disease_in_exp",
                           "disease_in_unexp", "worker_exp_vs_CTRL",
                           "SSc_exp_vs_CTRL", "SSc_unexp_vs_CTRL",
                           "exp_low_in_SSc", "exp_high_vs_low_SSc",
                           "exp_low_in_worker", "exp_high_vs_low_wrk",
                           "disease_in_low", "trend_SSc", "trend_worker"),
    solvents           = c("exp_in_SSc", "exp_in_worker", "disease_in_exp",
                           "disease_in_unexp", "worker_exp_vs_CTRL",
                           "SSc_exp_vs_CTRL", "SSc_unexp_vs_CTRL",
                           "exp_low_in_SSc", "exp_high_vs_low_SSc",
                           "exp_low_in_worker", "exp_high_vs_low_wrk",
                           "disease_in_low", "trend_SSc", "trend_worker")
  ),
  
  include_plate_in_model = FALSE,   # plate replaced by cohort
  
  # ---- expected group sizes (NA to skip the hard check) ----
  expect_ssc_exp = NA, expect_ssc_unexp = NA,
  
  # ---- preprocessing ----
  log_transform        = TRUE,
  missing_max_pergroup = 0.35,
  max_sample_missing   = 0.50,   # drop a SAMPLE if > this fraction of proteins missing
  knn_k                = 10,
  
  # ---- normalization ----
  norm_compare = c("none", "median", "quantile", "vsn"),   # add "vsn" if installed
  norm_method  = "vsn",
  
  # ---- outlier detection ----
  n_pcs_outlier   = 3,
  sd_threshold    = 3,
  mahalanobis_q   = 0.975,
  remove_outliers = FALSE,
  # manually-removed run IDs (inspect the PCA first, then list samples to drop).
  # Removed unconditionally, separate from the automatic PCA flagging above.
  manual_outliers = character(0),
  # ---- UMAP (exploratory ordination; fixed, do not tune to taste) ----
  umap_n_pcs       = 20,    # run UMAP on this many leading PCs
  umap_n_neighbors = 15,    # uwot default-ish; larger = more global structure
  umap_min_dist    = 0.1,   # smaller = tighter clusters (visual only)
  
  # ---- differential analysis ----
  fdr_threshold = 0.10,
  vp_factors_categorical   = c("group", "cohort", "sex", "current_smoker", "corticosteroid_use", "immunosuppressant_use"),
  vp_factors_continuous    = c("age", "bmi", "smoking_duration_packyears"),
  covariate_candidates     = c("age","sex","bmi","current_smoker","cohort",
                               "corticosteroid_use","immunosuppressant_use","group","smoking_duration_packyears"),
  imbalance_collinear_warn = 0.80,
  
  # ---- CONTRAST MAGNITUDE COMPARISON: compare effect SIZE (not hit count)
  # across contrasts that share a reference, so power differences from unequal
  # group sizes do not masquerade as biology. Each element is a set of contrasts
  # compared together (RMS logFC, RMS t, pairwise logFC correlation).
  contrast_magnitude_sets = list(
    SSc_exposure_vs_unexp = c("SSc_low_vs_SSc_unexp", "SSc_high_vs_SSc_unexp", "SSc_high_vs_SSc_low"),
    SSc_disease_vs_CTRL   = c("SSc_unexp_vs_CTRL", "SSc_low_vs_CTRL", "SSc_high_vs_CTRL")
  ),
  
  # ---- PHASE 1: exposure characterisation ----
  # FILL IN exposure_cols with the exact clean_names() column names of ALL
  # exposures to characterise (run colnames(meta) after section 3 to get them).
  exposure_cols = c(
    "crystalline_silica", "wood_dust", "solvents", "voc", "svoc",
    "alcohols", "ethers", "glycolethers_pgme_etc",
    "cleaning_products", "particles_not_otherwise_classified_inhalable_fraction",
    "asbestos_fibres","particles_not_otherwise_classified_respirable_fraction",
    "coal_dust", "mineral_oil", "welding_fume"
  ),
  # priority subset for the Track-2 deep dive (must be a subset of exposure_cols)
  exposure_deepdive = c(
    "crystalline_silica", "wood_dust", "solvents", "voc", "svoc",
    "cleaning_products",
    "particles_not_otherwise_classified_inhalable_fraction",
    "particles_not_otherwise_classified_respirable_fraction",
    "asbestos_fibres"
  ),
  exposure_floor         = 0.1,    # JEM minimal rung; values < floor = trace -> 0
  at_risk_cutoff         = 0.5,    # AT-RISK rule: value >= this (JEM low rung). Tertile NOT used.
  high_exposure_quantile = 0.667,  # (retained for the Phase-1 summary table only; not used for at-risk)
  max_zero_fraction      = 0.90    # drop exposure if > this fraction below floor (per population)
)

set.seed(PARAMS$seed)
dir.create(PARAMS$out_dir, showWarnings = FALSE)

# =============================================================================
# HELPERS
# =============================================================================
parse_decimal_comma_strict <- function(x) {
  if (is.numeric(x)) return(x)
  x <- trimws(x); x[x == ""] <- NA
  as.numeric(gsub(",", ".", x))
}

normalize_matrix <- function(m, method) {
  switch(method,
         none     = m,
         median   = {
           med <- apply(m, 2, median, na.rm = TRUE)
           sweep(m, 2, med, "-") + median(med, na.rm = TRUE)
         },
         quantile = limma::normalizeBetweenArrays(m, method = "quantile"),
         vsn      = {
           if (!requireNamespace("vsn", quietly = TRUE))
             stop("vsn requested but not installed")
           suppressMessages(as.matrix(vsn::justvsn(2^m)))   # vsn wants raw intensities
         },
         stop("unknown normalization method: ", method)
  )
}

zscore_rows <- function(x) t(scale(t(x)))

# drop linearly-dependent (aliased) design columns before fitting, e.g. a cohort
# level fully nested in one group. Used by every limma fit (global + Track 2 +
# pathway), so it must be defined early.
drop_aliased <- function(d, label = "", protect = NULL) {
  # Drop linearly-dependent columns, but NEVER drop a protected column (e.g. the
  # group columns of interest). Build the kept set greedily: start from the
  # protected columns, then add each remaining column only if it increases rank.
  # This guarantees protected columns survive and redundant covariates drop.
  prot <- intersect(protect, colnames(d))
  rest <- setdiff(colnames(d), prot)
  keep <- character(0)
  cur_rank <- 0L
  # protected first (kept regardless; if they are themselves collinear, qr still
  # retains the maximal independent subset of them)
  for (cl in c(prot, rest)) {
    trial <- c(keep, cl)
    r <- qr(d[, trial, drop = FALSE])$rank
    if (r > cur_rank || (cl %in% prot && !(cl %in% keep))) {
      # add if it raises rank; force-keep protected columns that are independent
      if (r > cur_rank) { keep <- trial; cur_rank <- r }
    }
  }
  dropped <- setdiff(colnames(d), keep)
  if (length(dropped))
    cat(sprintf("%s design rank-deficient; dropping: %s\n", label,
                paste(dropped, collapse = ", ")))
  d[, keep, drop = FALSE]
}

# tag-dependent canonical ID (UCL dropped)
tag_rules <- tribble(
  ~platemap_tag, ~meta_tag,  ~prefix,
  "SSC",         "SSC",      "KUL_",
  "WDS",         "WDS",      "EXIM_KUL_",
  "CTRL",        "SARCCTRL", "EXIM_KUL_",
  "SARCCTRL",    "SARCCTRL", "EXIM_KUL_"
)
# New cohorts (added data) join by NAME directly (platemap name == meta name),
# not via the KU Leuven zero-padded scheme. Detected by prefix, case-insensitive.
new_cohort_prefixes <- c("SOLVENT", "MINER", "PORCELAIN", "ROM_CTRL")
norm_name <- function(x) gsub("\\s+", "", toupper(trimws(x)))
is_new_cohort <- function(x) {
  xu <- norm_name(x)
  Reduce(`|`, lapply(new_cohort_prefixes, function(p) startsWith(xu, p)),
         init = rep(FALSE, length(xu)))
}
# sub-cohort label (the COHORT covariate) for a normalized name
sub_cohort_of <- function(x) {
  xu <- norm_name(x)
  dplyr::case_when(
    startsWith(xu, "SOLVENT")   ~ "Solvent",
    startsWith(xu, "MINER")     ~ "Miner",
    startsWith(xu, "PORCELAIN") ~ "Porcelain",
    startsWith(xu, "ROM_CTRL")  ~ "Rom_Ctrl",
    TRUE                        ~ NA_character_   # KU Leuven samples handled separately
  )
}
make_key <- function(x) {
  x_raw  <- norm_name(x)
  new_c  <- is_new_cohort(x_raw)
  # KU Leuven branch (existing logic)
  is_ucl <- grepl("UCL", x_raw)
  xk <- gsub("^EXIM_", "", x_raw); xk <- gsub("^KUL_", "", xk)
  num <- suppressWarnings(as.integer(str_extract(xk, "[0-9]+$")))
  tag <- str_extract(xk, "^[A-Z]+")
  idx <- match(tag, tag_rules$platemap_tag)
  out <- ifelse(is.na(idx) | is.na(num), NA_character_,
                sprintf("%s%s_%05d", tag_rules$prefix[idx], tag_rules$meta_tag[idx], num))
  out[is_ucl] <- NA_character_
  # new-cohort branch: canonical key = normalized name (matches meta name)
  out[new_c] <- x_raw[new_c]
  out
}
canon_tag <- function(canon) {
  t <- str_match(canon, "^(?:EXIM_)?KUL_([A-Z]+)_")[, 2]
  ifelse(t == "SSC", "SSC", ifelse(t == "SARCCTRL", "SARCCTRL", t))
}
# group-imbalance for a CATEGORICAL covariate vs the group factor.
# Cramer's V in [0,1]: 0 = perfectly balanced across groups, ->1 = strongly
# associated with group (potential confounder; near 1 = near-collinear).
cramers_v <- function(x, g) {
  tab <- table(x, g)
  if (nrow(tab) < 2 || ncol(tab) < 2) return(NA_real_)
  chi <- suppressWarnings(chisq.test(tab)$statistic)
  n <- sum(tab)
  sqrt(as.numeric(chi) / (n * (min(dim(tab)) - 1)))
}

# group-imbalance for a CONTINUOUS covariate vs the group factor.
# eta^2 in [0,1]: fraction of the covariate's variance explained by group.
# (section 10c takes sqrt(eta^2) so it is on the same 0-1 scale as Cramer's V.)
eta_sq <- function(x, g) {
  ok <- !is.na(x) & !is.na(g)
  if (sum(ok) < 3 || length(unique(g[ok])) < 2) return(NA_real_)
  af <- anova(lm(x[ok] ~ g[ok]))
  ss <- af$`Sum Sq`
  ss[1] / sum(ss)
}
# =============================================================================
# 1. SPECTRONAUT LEGEND (sheet 1) -> long plate map
# =============================================================================
legend_raw <- read_excel(PARAMS$path_proteo_xlsx,
                         sheet = PARAMS$proteo_legend_sheet, col_names = FALSE)

hdr <- tolower(as.character(unlist(legend_raw[1, ])))
sampleno_cols <- which(str_detect(replace_na(hdr, ""), "sample no"))
stopifnot(length(sampleno_cols) == 3)   # expect 3 plate blocks

platemap <- map_dfr(seq_along(sampleno_cols), function(i) {
  c_run <- sampleno_cols[i]
  tibble(
    run_id        = as.character(legend_raw[[c_run]]),
    platemap_name = as.character(legend_raw[[c_run + 1]]),
    plate         = i
  )
}) %>%
  filter(!is.na(run_id), str_detect(run_id, "^AB_\\d+$")) %>%
  filter(!is.na(platemap_name),
         !str_detect(tolower(platemap_name), "missing"),
         tolower(run_id) != "x")

cat(sprintf("Plate map: %d valid wells across %d plates\n",
            nrow(platemap), n_distinct(platemap$plate)))

# =============================================================================
# 2. METADATA (irregular header) -> cleaned table
# =============================================================================
meta_raw <- read_excel(PARAMS$path_meta_xlsx, col_names = FALSE)

row1 <- as.character(unlist(meta_raw[1, ]))
row2 <- as.character(unlist(meta_raw[2, ]))
row3 <- as.character(unlist(meta_raw[3, ]))   # Class annotation

hdr_names <- ifelse(
  !is.na(row1) & !(trimws(row1) %in% PARAMS$header_banners) & trimws(row1) != "",
  row1, row2
)
hdr_names <- make_clean_names(hdr_names)

meta <- meta_raw[-(1:(PARAMS$meta_data_start_row - 1)), ]
colnames(meta) <- hdr_names
meta <- meta %>%
  mutate(across(everything(), ~ na_if(trimws(as.character(.x)), ""))) %>%
  mutate(across(everything(), ~ ifelse(.x %in% PARAMS$na_tokens, NA, .x)))

# sanity: the columns we depend on actually parsed out of the header
needed <- c(PARAMS$col_sample_id, PARAMS$col_cohort_specific,
            PARAMS$col_exposed, "cohort")
missing_cols <- setdiff(needed, colnames(meta))
if (length(missing_cols))
  stop("Header parse missing expected columns: ", paste(missing_cols, collapse = ", "),
       "\n(Expecting a 'cohort' column from your COHORT field.)",
       "\nInspect colnames(meta) and adjust header handling.")

# exposure-column -> class lookup (row 3), kept for Stage 2
exposure_class <- tibble(column = hdr_names, class = row3) %>%
  filter(!is.na(class), class != "", tolower(class) != "class")

# =============================================================================
# 3. TYPE + COVARIATE HARMONISATION
# =============================================================================
meta <- meta %>%
  mutate(
    age = as.numeric(age),
    bmi = parse_decimal_comma_strict(bmi),
    sex = factor(dplyr::na_if(dplyr::na_if(dplyr::na_if(trimws(as.character(sex)), "NA"), "N/A"), "")),
    smoking = dplyr::case_when(
      current_smoker == "Y" | past_smoker == "Y" ~ "Y",
      never_smoker == "Y"                         ~ "N",
      TRUE ~ NA_character_
    ) %>% factor(levels = c("N","Y")),
    current_smoker = factor(toupper(trimws(current_smoker)), levels = c("N","Y")),
    corticosteroid_use    = factor(toupper(trimws(corticosteroid_use_3mo_ago))),
    immunosuppressant_use = factor(toupper(trimws(immunosuppressant_use_3mo_ago))),
    smoking_duration_packyears = as.numeric(smoking_duration_packyears),
    cohort_specific = toupper(trimws(.data[[PARAMS$col_cohort_specific]])),
    exposed_bin = suppressWarnings(as.integer(.data[[PARAMS$col_exposed]]))
  )

# ---- COHORT covariate: read directly from the explicit COHORT column ----
# COHORT = origin (Solvent/Miner/Porcelain/Rom_Ctrl/WDS/SSc/CTRL); FIXED, never
# reassigned. It replaces plate as the batch term. cohort_specific (origin class
# PATIENT/WORKER/CONTROL) is derived from COHORT so it is always consistent.
meta <- meta %>%
  mutate(
    cohort = factor(str_to_title(trimws(as.character(cohort)))),  # normalise
    cohort_norm = toupper(as.character(cohort)),
    cohort_specific = dplyr::case_when(
      cohort_norm == "SSC"                                  ~ PARAMS$val_patient,
      cohort_norm %in% c("SOLVENT","MINER","PORCELAIN","WDS") ~ PARAMS$val_worker,
      cohort_norm %in% c("ROM_CTRL","CTRL")                 ~ PARAMS$val_control,
      TRUE ~ cohort_specific   # fall back to existing value if an unexpected label
    )
  ) %>% dplyr::select(-cohort_norm)

# ---- apply cohort exclusion (drop rows entirely, before Phase 1) ----
if (length(PARAMS$exclude_cohorts) > 0) {
  excl <- toupper(trimws(PARAMS$exclude_cohorts))
  drop_row <- toupper(trimws(as.character(meta$cohort))) %in% excl
  present  <- unique(toupper(trimws(as.character(meta$cohort))))
  not_found <- setdiff(excl, present)
  if (length(not_found))
    warning("exclude_cohorts not present in data (ignored): ",
            paste(not_found, collapse = ", "))
  cat(sprintf("\nExcluding %d sample(s) from cohort(s): %s\n",
              sum(drop_row), paste(PARAMS$exclude_cohorts, collapse = ", ")))
  meta <- meta[!drop_row, , drop = FALSE]
  meta$cohort <- droplevels(meta$cohort)   # remove now-empty excluded level(s)
  # warn if an exclusion emptied an origin class
  for (vc in c(PARAMS$val_patient, PARAMS$val_worker, PARAMS$val_control))
    if (sum(meta$cohort_specific == vc, na.rm = TRUE) == 0)
      warning("Cohort exclusion emptied origin class: ", vc,
              " -- downstream contrasts involving it will be degenerate.")
}

# ---- remove subjects with missing BASE covariates (used in every model) ----
# Base covariates = those applied across ALL subjects. SSc-only covariates
# (corticosteroid_use, immunosuppressant_use) are NOT checked here: workers and
# controls legitimately lack them, and they are handled per-contrast within the
# within-SSc fits. A value counts as missing if it is NA or matches an NA token
# (e.g. "#VALUE!") that survived into the column.
base_covars <- intersect(c("age", "sex", "current_smoker", "cohort"), colnames(meta))
is_missing_cov <- function(x) {
  is.na(x) | (as.character(x) %in% PARAMS$na_tokens) | trimws(as.character(x)) == ""
}
cov_na <- Reduce(`|`, lapply(base_covars, function(cl) is_missing_cov(meta[[cl]])))
if (any(cov_na)) {
  # per-covariate breakdown for the audit print
  brk <- sapply(base_covars, function(cl) sum(is_missing_cov(meta[[cl]])))
  cat(sprintf("\nRemoving %d subject(s) with missing base covariate(s): %s\n",
              sum(cov_na), paste(sprintf("%s=%d", names(brk), brk), collapse = "  ")))
  print(meta[cov_na, c(PARAMS$col_sample_id, base_covars)])
  meta <- meta[!cov_na, , drop = FALSE]
  meta$cohort <- droplevels(meta$cohort)
}

# =============================================================================
# PHASE 1 -- EXPOSURE CHARACTERISATION  (read-only; changes nothing downstream)
#
# Per exposure (pooled, on values >= floor): top-tertile cutoff = "high/at-risk".
# Ordinal level per subject: none(0)/trace(0<x<floor)/low_med(floor<=x<cutoff)/high.
# Per population (PATIENT vs WORKER, SEPARATELY): % below floor, n at-risk, gate.
# Plus at_risk_any (redefined Track-1 "exposed") + co-occurrence (Track 3).
# Skipped automatically if PARAMS$exposure_cols is empty (not yet filled in).
# =============================================================================
if (length(PARAMS$exposure_cols) > 0) {
  
  missing_expo <- setdiff(PARAMS$exposure_cols, colnames(meta))
  if (length(missing_expo))
    stop("exposure_cols not found in meta: ", paste(missing_expo, collapse = ", "),
         "\nCheck names against colnames(meta).")
  
  floor_v   <- PARAMS$exposure_floor
  qhigh     <- PARAMS$high_exposure_quantile
  maxzero   <- PARAMS$max_zero_fraction
  cut_ar    <- PARAMS$at_risk_cutoff        # AT-RISK if value >= this (0.5)
  
  # restrict to REAL sample rows (drop trailing annotation/filler rows that
  # would otherwise be coerced to 0 and contaminate every fraction)
  valid   <- meta$cohort_specific %in%
    c(PARAMS$val_patient, PARAMS$val_worker, PARAMS$val_control)
  meta_p1 <- meta[valid, ]
  
  # numeric exposure matrix (decimal-comma safe), subjects x exposures
  expo <- sapply(PARAMS$exposure_cols, function(cl)
    parse_decimal_comma_strict(meta_p1[[cl]]))
  rownames(expo) <- meta_p1[[PARAMS$col_sample_id]]
  expo[is.na(expo)] <- 0           # JEM: compound not in work history = dose 0
  expo[expo < floor_v] <- 0        # apply floor: sub-0.1 = trace -> treated as 0
  
  is_patient <- meta_p1$cohort_specific == PARAMS$val_patient
  is_worker  <- meta_p1$cohort_specific == PARAMS$val_worker
  # cohort EXPOSED reference sets for the inclusion gate. exposed_bin may be NA
  # for the new cohorts (Solvent/Miner/Porcelain), so treat any worker with the
  # exposed flag OR any nonzero exposure as part of the exposed worker reference.
  eb1 <- meta_p1$exposed_bin %in% 1
  any_expo <- rowSums(expo > 0) > 0
  ssc_exp_rows <- is_patient & (eb1 | any_expo)
  wrk_exp_rows <- is_worker  & (eb1 | any_expo)
  
  # ---- tertile cutoff: POOLED over all individuals with value >= floor.
  #      RETAINED FOR THE SUMMARY TABLE ONLY -- NOT used to define at-risk. ----
  cutoffs <- apply(expo, 2, function(v) {
    meaningful <- v[v >= floor_v]                 # nonzero (>=floor) only
    if (length(meaningful) < 3) return(NA_real_)
    as.numeric(quantile(meaningful, probs = qhigh, na.rm = TRUE))
  })
  
  # ---- AT-RISK per individual per exposure = value >= at_risk_cutoff (0.5) ----
  # (floor already zeroed sub-0.1 values, so they cannot be at-risk)
  high_mat <- sapply(PARAMS$exposure_cols, function(cl) expo[, cl] >= cut_ar)
  rownames(high_mat) <- rownames(expo)
  
  # ---- 2. per-COHORT summary + viability gate ----
  # gate denominator = that cohort's EXPOSED count; below-floor
  # fraction and n-at-risk reported within each exposed-cohort reference set.
  pop_stats <- function(rows) list(
    n_atrisk   = colSums(high_mat[rows, , drop = FALSE]),
    frac_below = colMeans(expo[rows, , drop = FALSE] < floor_v),  # == frac at 0 post-floor
    n          = sum(rows)
  )
  ssc <- pop_stats(ssc_exp_rows); wrk <- pop_stats(wrk_exp_rows)
  cat(sprintf("Exposed reference sets: SSc=%d, WDS=%d (gate denominators)\n",
              ssc$n, wrk$n))
  
  exposure_summary <- tibble(
    exposure        = PARAMS$exposure_cols,
    deepdive        = PARAMS$exposure_cols %in% PARAMS$exposure_deepdive,
    tertile_cutoff  = round(cutoffs, 4),
    n_pooled_ge_floor = colSums(expo >= floor_v),   # how many define the tertile
    ssc_n_atrisk    = ssc$n_atrisk,
    ssc_pct_below   = round(ssc$frac_below, 3),     # within exposed-SSc (denom = ssc$n)
    ssc_gate_pass   = ssc$frac_below <= maxzero,
    wrk_n_atrisk    = wrk$n_atrisk,
    wrk_pct_below   = round(wrk$frac_below, 3),     # within exposed-WDS (denom = wrk$n)
    wrk_gate_pass   = wrk$frac_below <= maxzero
  ) %>%
    mutate(viable_in = dplyr::case_when(
      ssc_gate_pass & wrk_gate_pass ~ "both",
      ssc_gate_pass                 ~ "SSc-only",
      wrk_gate_pass                 ~ "worker-only",
      TRUE                          ~ "neither"
    )) %>%
    arrange(desc(deepdive), viable_in, exposure)
  
  write_csv(exposure_summary, file.path(PARAMS$out_dir, "P1_exposure_summary.csv"))
  cat("\n=== PHASE 1: exposure viability (gate computed within each exposed cohort) ===\n")
  print(as.data.frame(exposure_summary %>% dplyr::select(
    exposure, deepdive, tertile_cutoff, n_pooled_ge_floor,
    ssc_n_atrisk, ssc_gate_pass, wrk_n_atrisk, wrk_gate_pass, viable_in)),
    row.names = FALSE)
  
  # ---- 3. exposure LEVEL flags (redefined Track-1 exposure axis) ----
  # high (at_risk_any): >=1 exposure >= cut (0.5). low_any: not high, but >=1
  # exposure >= floor (expo has sub-floor zeroed, so expo>0 means >=floor).
  # Map onto full meta by sample_id (filler rows -> NA).
  at_risk_any <- rowSums(high_mat) > 0          # named by meta_p1 sample_id
  any_expo    <- rowSums(expo > 0) > 0
  low_any     <- any_expo & !at_risk_any
  meta$at_risk_any <- unname(at_risk_any[
    match(meta[[PARAMS$col_sample_id]], names(at_risk_any))])
  meta$low_any <- unname(low_any[
    match(meta[[PARAMS$col_sample_id]], names(low_any))])
  cat(sprintf(
    "\nexposure levels: %d high (>=%.1f), %d low ([%.1f,%.1f)), %d unexposed\n",
    as.integer(sum(at_risk_any, na.rm = TRUE)),
    cut_ar,
    as.integer(sum(low_any, na.rm = TRUE)),
    floor_v,
    cut_ar,
    as.integer(sum(!at_risk_any & !low_any, na.rm = TRUE))
  ))
  
  # preview the NEW six-level group sizes (computed on meta_p1)
  pv_lvl <- dplyr::case_when(at_risk_any ~ "high", low_any ~ "low", TRUE ~ "unexp")
  preview_group <- dplyr::case_when(
    is_patient ~ paste0("SSc_", pv_lvl),
    is_worker & pv_lvl == "high" ~ "WDS_high",
    is_worker & pv_lvl == "low"  ~ "WDS_low",
    is_worker ~ "CTRL",
    meta_p1$cohort_specific == PARAMS$val_control ~ "CTRL"
  )
  cat("\nPreview six-level group sizes:\n")
  print(table(preview_group, useNA = "ifany"))
  cat("(unexposed workers fold into CTRL; SSc_unexp = SSc with all exposures <floor)\n")
  
  # ---- 4. co-occurrence / burden (Track 3 feasibility) ----
  burden <- rowSums(high_mat)
  cat("\nExposure burden (count of at-risk exposures per subject):\n")
  print(table(burden))
  cooc <- crossprod(high_mat)   # diagonal = n at-risk; off-diagonal = co-at-risk
  write_csv(rownames_to_column(as.data.frame(cooc), "exposure"),
            file.path(PARAMS$out_dir, "P1_cooccurrence_matrix.csv"))
  write_csv(tibble(sample_id = names(burden), n_atrisk_exposures = burden,
                   at_risk_any = at_risk_any),
            file.path(PARAMS$out_dir, "P1_exposure_burden.csv"))
  cat("\nTop co-occurring at-risk exposure PAIRS (n subjects at-risk on both):\n")
  print(as.data.frame(as.table(cooc)) %>%
          filter(as.character(Var1) < as.character(Var2), Freq > 0) %>%
          arrange(desc(Freq)) %>% head(15), row.names = FALSE)
  
  # ---- 5. distribution plots ----
  pdf(file.path(PARAMS$out_dir, "P1_exposure_distributions.pdf"),
      width = 10, height = 7)
  par(mfrow = c(2, 2))
  for (cl in PARAMS$exposure_cols) {
    v <- expo[, cl]; nz <- v[v > 0]
    if (length(nz) < 2) { plot.new(); title(main = paste0(cl, " (nonzero<2)")); next }
    hist(nz, breaks = 30, main = str_trunc(cl, 40),
         xlab = "exposure dose (nonzero)", col = "grey85", border = "white")
    abline(v = floor_v, col = "blue", lty = 2)
    if (!is.na(cutoffs[[cl]])) abline(v = cutoffs[[cl]], col = "red", lwd = 2)
  }
  par(mfrow = c(1, 1)); dev.off()
  cat("\nWrote P1_* outputs (blue=floor, red=top-tertile cutoff).",
      "\nReview before designing Phase 2/3. Nothing downstream changed.\n")
  
} else {
  cat("\nPHASE 1 skipped: PARAMS$exposure_cols is empty -- fill it in to run.\n")
}

# =============================================================================
# 4. CANONICAL ID + TAG, then FOUR-LEVEL GROUP (with cross-checks)
#    Group from at_risk_any (>=0.5 on any exposure, computed in Phase 1).
#    Stratum-preserving reassignment of filter failures:
#      - SSc patient not at-risk -> SSc_unexp (stays diseased, NOT control)
#      - worker not at-risk       -> CTRL
#      - control                  -> CTRL (always)
# =============================================================================
platemap$canon <- make_key(platemap$platemap_name)
meta$canon     <- make_key(meta[[PARAMS$col_sample_id]])
meta$tag       <- canon_tag(meta$canon)

# ---- separate WDS controls (unexposed WDS samples merged into CTRL) ----
# They carry cohort "Ctrl" but canon marks them EXIM_KUL_WDS. Give them their
# own cohort label so they are distinguishable, then optionally exclude.
wds_ctrl_row <- meta$cohort_specific == PARAMS$val_control &
  grepl("WDS", toupper(meta$canon))
if (any(wds_ctrl_row)) {
  lev <- levels(meta$cohort); if (!"Wds_Ctrl" %in% lev) levels(meta$cohort) <- c(lev, "Wds_Ctrl")
  meta$cohort[wds_ctrl_row] <- "Wds_Ctrl"
  cat(sprintf("Relabelled %d WDS controls -> cohort 'Wds_Ctrl'\n", sum(wds_ctrl_row)))
  if (isTRUE(PARAMS$exclude_wds_controls)) {
    meta <- meta[!wds_ctrl_row, , drop = FALSE]
    meta$cohort <- droplevels(meta$cohort)
    cat(sprintf("Excluded %d WDS controls (exclude_wds_controls=TRUE)\n", sum(wds_ctrl_row)))
  }
}

# ---- roster snapshot for the exposure-classification table (section 15) ----
# Taken AFTER cohort exclusion, base-covariate drop and the WDS-control relabel,
# but BEFORE the group-NA drop, the plate-map join and the QC drops (missingness,
# outliers). Section 15 compares it against the final analysed set (key) for
# Total and N dropped per subcohort. A full copy; later subsetting of meta/key
# does not touch it. Subjects already removed for an excluded cohort or missing
# base covariates are NOT in this roster, so Total is "entered grouping", not
# "recruited"; move this snapshot earlier if you need recruited totals.
roster_full <- meta

# at_risk_any / low_any are set in Phase 1 (per real sample). If Phase 1 didn't
# run, fall back to the binary flag so the script still works.
if (!"at_risk_any" %in% colnames(meta)) {
  warning("at_risk_any not found (Phase 1 did not run); falling back to exposed_bin.")
  meta$at_risk_any <- meta$exposed_bin == 1
  meta$low_any     <- FALSE
}

# ---- SIX-LEVEL GROUP: exposure level (unexp / low / high) x disease ----
# level set by MAX exposure across agents: high = any >= cut (0.5),
# low = not high but any >= floor (0.1), unexp = all < floor.
# Unexposed workers fold into CTRL (origin captured by the cohort covariate).
exlevel <- dplyr::case_when(meta$at_risk_any %in% TRUE ~ "high",
                            meta$low_any     %in% TRUE ~ "low",
                            TRUE                        ~ "unexp")
meta <- meta %>%
  mutate(group = factor(dplyr::case_when(
    cohort_specific == PARAMS$val_patient & exlevel == "high" ~ "SSc_high",
    cohort_specific == PARAMS$val_patient & exlevel == "low"  ~ "SSc_low",
    cohort_specific == PARAMS$val_patient                     ~ "SSc_unexp",
    cohort_specific == PARAMS$val_worker  & exlevel == "high" ~ "WDS_high",
    cohort_specific == PARAMS$val_worker  & exlevel == "low"  ~ "WDS_low",
    # worker with max exposure < floor = ambiguous (occupational but no measured
    # exposure). REMOVED from analysis (NA) rather than folded into CTRL, so CTRL
    # stays true controls only, of whom we are certain.
    cohort_specific == PARAMS$val_worker                      ~ NA_character_,
    cohort_specific == PARAMS$val_control                     ~ "CTRL"
  ), levels = c("CTRL", "WDS_low", "WDS_high",
                "SSc_unexp", "SSc_low", "SSc_high")))

n_wrk_dropped <- sum(meta$cohort_specific == PARAMS$val_worker &
                       !(meta$at_risk_any %in% TRUE) & !(meta$low_any %in% TRUE),
                     na.rm = TRUE)
cat(sprintf("\nRemoved %d sub-floor workers (max exposure < %.1f) from analysis;",
            n_wrk_dropped, PARAMS$exposure_floor),
    "CTRL is now true controls only.\n")

cat("\nCross-check COHORT SPECIFIC x ID tag (expect clean diagonal):\n")
print(table(meta$cohort_specific, meta$tag, useNA = "ifany"))
cat("\nCohort (covariate) x analysis group:\n")
print(table(meta$cohort, meta$group, useNA = "ifany"))
cat("\nGroup counts:\n"); print(table(meta$group, useNA = "ifany"))
n_unassigned <- sum(is.na(meta$group))
cat(sprintf("Dropping %d non-sample rows (trailing annotation/summary):\n", n_unassigned))
print(meta %>% filter(is.na(group)) %>% dplyr::select(sample_id), n = Inf)
meta <- meta %>% filter(!is.na(group))
stopifnot(!any(is.na(meta$group)))   # now passes

# =============================================================================
# 5. JOIN + LOCK
# =============================================================================
cat("\nUCL plate runs dropped:",
    sum(grepl("UCL", toupper(platemap$platemap_name))), "\n")
cat("In plate map, no metadata match:\n")
print(setdiff(na.omit(platemap$canon), na.omit(meta$canon)))
cat("In metadata, no run match:\n")
print(setdiff(na.omit(meta$canon), na.omit(platemap$canon)))

key <- platemap %>% filter(!is.na(canon)) %>% inner_join(meta, by = "canon")
stopifnot(!any(duplicated(key$run_id)))
stopifnot(!any(duplicated(key$canon)))
cat(sprintf("\nMatched %d samples\n", nrow(key)))
cat("\nGroup x plate (confound check):\n"); print(table(key$group, key$plate))
key$plate <- factor(key$plate)
# =============================================================================
# 6. PROTEOMICS matrix (sheet 2) + gene map + align to key
# =============================================================================
raw <- read_excel(PARAMS$path_proteo_xlsx, sheet = PARAMS$proteo_data_sheet)
quant_cols <- grep("\\.PG\\.Quantity$", colnames(raw), value = TRUE)
cat(sprintf("\nFound %d PG.Quantity columns\n", length(quant_cols)))

gene_map <- raw %>% dplyr::select(PG.ProteinGroups, PG.Genes) %>% distinct()

expr <- raw %>% dplyr::select(PG.ProteinGroups, all_of(quant_cols)) %>% as.data.frame()
mat  <- as.matrix(expr[, quant_cols]); rownames(mat) <- expr$PG.ProteinGroups
mat[mat %in% c("Filtered","NaN","")] <- NA
suppressWarnings(storage.mode(mat) <- "numeric")
# Column headers are now "[XXX] AB_XXX.wiff.PG.Quantity" (leading bracket prefix
# + .wiff suffix). Extract the AB_<digits> run ID from anywhere in the string. AB_ is a
# placeholder prefix; change it to match your instrument's run-ID scheme.
colnames(mat) <- str_extract(quant_cols, "AB_\\d+")
if (any(is.na(colnames(mat))))
  stop("Could not parse AB_<n> run ID from ", sum(is.na(colnames(mat))),
       " quantity column(s). Example: ", quant_cols[which(is.na(colnames(mat)))[1]])

stopifnot(all(key$run_id %in% colnames(mat)))
mat <- mat[, key$run_id]
stopifnot(identical(colnames(mat), key$run_id))   # column i <-> key row i

# =============================================================================
# 7. RAW DISTRIBUTION INSPECTION (before transform)
# =============================================================================
pdf(file.path(PARAMS$out_dir, "01_raw_distribution.pdf"), width = 10, height = 6)
par(mfrow = c(1, 2))
hist(as.vector(mat), breaks = 100, main = "Raw PG.Quantity", xlab = "intensity")
hist(log2(as.vector(mat)), breaks = 100, main = "log2(PG.Quantity)", xlab = "log2")
par(mfrow = c(1, 1))
boxplot(log2(mat), las = 2, outline = FALSE, cex.axis = 0.4,
        main = "Per-sample log2 intensity (pre-normalization)")
dev.off()
cat("\nWrote 01_raw_distribution.pdf\n")

m <- if (PARAMS$log_transform) log2(mat) else mat

# =============================================================================
# 8. PER-GROUP MISSINGNESS FILTER
# =============================================================================
group <- key$group
frac_missing <- sapply(levels(group), function(g)
  rowMeans(is.na(m[, group == g, drop = FALSE])))
keep <- apply(frac_missing, 1, function(r) all(r <= PARAMS$missing_max_pergroup))
cat(sprintf("\nKeeping %d of %d proteins (<=%.0f%% missing per group)\n",
            sum(keep), length(keep), 100 * PARAMS$missing_max_pergroup))
m_filt <- m[keep, ]

# =============================================================================
# 9. NORMALIZATION -- compare, then apply PARAMS$norm_method
# =============================================================================
pdf(file.path(PARAMS$out_dir, "02_normalization_comparison.pdf"),
    width = 11, height = 4)
for (meth in PARAMS$norm_compare) {
  mm <- tryCatch(normalize_matrix(m_filt, meth), error = function(e) NULL)
  if (is.null(mm)) next
  par(mfrow = c(1, 3))
  boxplot(mm, las = 2, outline = FALSE, cex.axis = 0.4, main = paste0("Boxplots: ", meth))
  rle <- mm - rowMedians(mm, na.rm = TRUE)
  boxplot(rle, las = 2, outline = FALSE, cex.axis = 0.4, main = paste0("RLE: ", meth))
  abline(h = 0, col = "red")
  plot(density(as.vector(mm), na.rm = TRUE), main = paste0("Density: ", meth))
}
par(mfrow = c(1, 1)); dev.off()
cat("\nWrote 02_normalization_comparison.pdf -- pick method, set PARAMS$norm_method\n")

m_norm <- normalize_matrix(m_filt, PARAMS$norm_method)
cat(sprintf("Applied normalization: %s\n", PARAMS$norm_method))

# =============================================================================
# 10. QC ON NORMALIZED DATA: variance partition + PCA + clustering + outliers
# =============================================================================
qc_in <- m_norm[complete.cases(m_norm), , drop = FALSE]

# ---- 10a. PCA (for ordination + outlier scoring) ----
pc <- prcomp(t(qc_in), scale. = TRUE)
ve <- (pc$sdev^2 / sum(pc$sdev^2))

# ---- 10b. VARIANCE PARTITION (variancePartition) -- batch-vs-biology ----
# Justifies the plate (batch) decision. Runs on complete-case normalized data
# (stricter than on imputed values; matches "assess batch before analysis").
# Does NOT select covariates.
vp_terms <- c(sprintf("(1|%s)", PARAMS$vp_factors_categorical),
              PARAMS$vp_factors_continuous)
vp_form  <- as.formula(paste("~", paste(vp_terms, collapse = " + ")))
cat("\nvariancePartition formula:\n"); print(vp_form)

vp_cols     <- c(PARAMS$vp_factors_categorical, PARAMS$vp_factors_continuous)
vp_complete <- complete.cases(key[, vp_cols, drop = FALSE])
if (any(!vp_complete))
  cat(sprintf("variancePartition: %d samples dropped for NA in a VP factor\n",
              sum(!vp_complete)))

vp <- suppressWarnings(variancePartition::fitExtractVarPartModel(
  qc_in[, vp_complete, drop = FALSE], vp_form, key[vp_complete, , drop = FALSE]
))
vp_summary <- sort(colMeans(as.matrix(vp)), decreasing = TRUE)
cat("\nMean variance fraction explained per factor (across proteins):\n")
print(round(vp_summary, 4))
cat(sprintf("--> plate (batch) mean variance fraction: %.3f\n",
            ifelse("plate" %in% names(vp_summary), vp_summary[["plate"]], NA)))

pdf(file.path(PARAMS$out_dir, "05_variance_partition.pdf"), width = 8, height = 6)
print(variancePartition::plotVarPart(vp)); dev.off()
write_csv(rownames_to_column(as.data.frame(vp), "PG.ProteinGroups"),
          file.path(PARAMS$out_dir, "variance_partition_per_protein.csv"))
cat("Wrote 05_variance_partition.pdf + variance_partition_per_protein.csv\n")

# ---- 10c. COVARIATE DIAGNOSTICS: variance fraction + group-imbalance ----
# Informs the PRE-SPECIFIED covariate choice; does not auto-select.
cov_diag <- map_dfr(PARAMS$covariate_candidates, function(cv) {
  if (!cv %in% colnames(key)) return(NULL)
  x <- key[[cv]]; is_cat <- is.factor(x) || is.character(x)
  imb <- if (is_cat) cramers_v(x, key$group) else sqrt(eta_sq(as.numeric(x), key$group))
  vfrac <- if (cv %in% names(vp_summary)) vp_summary[[cv]] else NA_real_
  tibble(covariate = cv, type = if (is_cat) "categorical" else "continuous",
         pct_missing = round(mean(is.na(x)), 3),
         group_imbalance = round(imb, 3), var_fraction = round(vfrac, 4),
         collinear_warn = !is.na(imb) & imb >= PARAMS$imbalance_collinear_warn)
})
cat("\nCovariate diagnostics (inform pre-specification; do NOT auto-select):\n")
print(as.data.frame(cov_diag), row.names = FALSE)
cat("\nReading guide:\n",
    " - group_imbalance ~0    -> balanced (include for power, not bias)\n",
    " - group_imbalance mid   -> genuine confounder; include if pre-specified\n",
    " - collinear_warn = TRUE -> too confounded with group to separate; report as limitation\n",
    " - var_fraction is a TECHNICAL diagnostic, NOT a selection criterion\n", sep = "")
write_csv(cov_diag, file.path(PARAMS$out_dir, "covariate_diagnostics.csv"))

# ---- 10d. OUTLIER FLAGGING (flag only) ----
npc <- min(PARAMS$n_pcs_outlier, ncol(pc$x))
sc  <- pc$x[, 1:npc, drop = FALSE]
sd_flag <- apply(sc, 1, function(s)
  any(abs(s - colMeans(sc)) > PARAMS$sd_threshold * apply(sc, 2, sd)))
rc <- MASS::cov.rob(sc)
mdist <- mahalanobis(sc, center = rc$center, cov = rc$cov)
maha_flag <- mdist > qchisq(PARAMS$mahalanobis_q, df = npc)

outliers <- tibble(
  run_id = colnames(qc_in), canon = key$canon, group = key$group,
  PC1 = sc[, 1], PC2 = if (npc >= 2) sc[, 2] else NA_real_,
  sd_flag = sd_flag, maha_flag = maha_flag, flagged = sd_flag | maha_flag
)
write_csv(outliers, file.path(PARAMS$out_dir, "03_outlier_flags.csv"))
cat(sprintf("\nFlagged %d potential outliers (SD: %d, Mahalanobis: %d) -> 03_outlier_flags.csv\n",
            sum(outliers$flagged), sum(sd_flag), sum(maha_flag)))

# ---- 10e. PCA + CLUSTERING FIGURES ----
pdf(file.path(PARAMS$out_dir, "04_pca_clustering.pdf"), width = 9, height = 8)

# main PCA colored by COHORT (origin/batch), not analysis group -- this is the
# view that reveals cohort/batch structure, which is what you want to inspect
# for confounding before modelling.
pca_col <- droplevels(factor(key$cohort))
plot(sc[, 1], sc[, 2], col = as.integer(pca_col), pch = 19,
     xlab = sprintf("PC1 (%.1f%%)", 100 * ve[1]),
     ylab = sprintf("PC2 (%.1f%%)", 100 * ve[2]),
     main = "PCA by cohort")
if (any(outliers$flagged))
  text(sc[outliers$flagged, 1], sc[outliers$flagged, 2],
       labels = outliers$run_id[outliers$flagged], pos = 3, cex = 0.6, col = "red")
legend("topright", legend = levels(pca_col),
       col = seq_along(levels(pca_col)), pch = 19, cex = 0.7)

# sample-sample correlation, annotated by group + plate
ann_col <- data.frame(group = key$group, cohort = key$cohort, plate = key$plate)
rownames(ann_col) <- colnames(qc_in)
pheatmap(cor(qc_in, use = "pairwise.complete.obs"),
         annotation_col = ann_col, show_rownames = FALSE, show_colnames = FALSE,
         main = "Sample-sample correlation")
dev.off()
cat("Wrote 04_pca_clustering.pdf\n")

# ---- 10e-bis. UMAP (EXPLORATORY, alongside PCA) ----
# UMAP is a non-linear embedding tuned for visual cluster separation. Inter-
# cluster distances and cluster sizes are NOT quantitatively meaningful, and it
# can exaggerate separation -- treat as exploratory only; PCA (10e) is the
# quantitative ordination. Run on leading PCs (denoises + speeds up).
if (requireNamespace("uwot", quietly = TRUE)) {
  n_pc_umap <- min(PARAMS$umap_n_pcs, ncol(pc$x))
  set.seed(PARAMS$seed)
  um <- uwot::umap(pc$x[, seq_len(n_pc_umap), drop = FALSE],
                   n_neighbors = min(PARAMS$umap_n_neighbors, nrow(pc$x) - 1),
                   min_dist    = PARAMS$umap_min_dist,
                   metric      = "euclidean")
  umap_df <- tibble(run_id = colnames(qc_in), cohort = droplevels(factor(key$cohort)),
                    UMAP1 = um[, 1], UMAP2 = um[, 2])
  write_csv(umap_df, file.path(PARAMS$out_dir, "04b_umap_coords.csv"))
  
  p_um <- ggplot(umap_df, aes(UMAP1, UMAP2, color = cohort)) +
    geom_point(size = 2, alpha = 0.85) +
    labs(title = "UMAP by cohort (EXPLORATORY -- distances not quantitative)",
         subtitle = sprintf("on %d PCs | n_neighbors=%d, min_dist=%.2f",
                            n_pc_umap, PARAMS$umap_n_neighbors, PARAMS$umap_min_dist)) +
    theme_bw()
  ggsave(file.path(PARAMS$out_dir, "04b_umap.pdf"), p_um, width = 8, height = 6.5)
  cat("Wrote 04b_umap.pdf (exploratory; PCA remains the quantitative view)\n")
} else {
  cat("uwot not installed -- skipping UMAP. install.packages('uwot') to enable.\n")
}

# --- OPTIONAL outlier removal (flag-only by default) ---
if (PARAMS$remove_outliers) {
  drop <- outliers$run_id[outliers$flagged]
  keep_samp <- !(key$run_id %in% drop)
  key <- key[keep_samp, ]; m_norm <- m_norm[, keep_samp]; group <- key$group
  cat(sprintf("Removed %d outlier samples\n", length(drop)))
}

# ---- MANUAL outlier removal (run unconditionally; inspect PCA, then list IDs) ----
if (length(PARAMS$manual_outliers) > 0) {
  not_found <- setdiff(PARAMS$manual_outliers, key$run_id)
  if (length(not_found))
    warning("manual_outliers not found in data (ignored): ",
            paste(not_found, collapse = ", "))
  drop_m <- key$run_id %in% PARAMS$manual_outliers
  if (any(drop_m)) {
    cat(sprintf("Manually removing %d sample(s): %s\n",
                sum(drop_m), paste(key$run_id[drop_m], collapse = ", ")))
    key <- key[!drop_m, ]; m_norm <- m_norm[, !drop_m]; group <- key$group
  }
}
# =============================================================================
# 11. kNN IMPUTATION
# =============================================================================
# Drop samples too sparse to impute reliably (a column that is mostly missing
# would be almost entirely fabricated by kNN, and impute.knn errors above 80%).
smp_miss <- colMeans(is.na(m_norm))
too_sparse <- smp_miss > PARAMS$max_sample_missing
if (any(too_sparse)) {
  drop_ids <- colnames(m_norm)[too_sparse]
  cat(sprintf("Dropping %d sample(s) with > %.0f%% missing proteins:\n",
              length(drop_ids), 100 * PARAMS$max_sample_missing))
  print(data.frame(run_id = drop_ids,
                   pct_missing = round(100 * smp_miss[too_sparse], 1),
                   cohort = as.character(key$cohort)[match(drop_ids, key$run_id)]))
  m_norm <- m_norm[, !too_sparse, drop = FALSE]
  key    <- key[match(colnames(m_norm), key$run_id), ]; group <- key$group
}
imp <- impute.knn(m_norm, k = PARAMS$knn_k)
m_imp <- imp$data

# =============================================================================
# 12. DIFFERENTIAL ANALYSIS -- limma, per-contrast fitting (Option B)
# =============================================================================
cat("\nPer-contrast covariate model (Option B): each pairwise contrast is fit\n",
    "on its two groups with its own covariate set.\n", sep = "")
for (cv in unique(unlist(c(PARAMS$default_covariates, PARAMS$contrast_covariates)))) {
  if (cv %in% colnames(key) && (is.factor(key[[cv]]) || is.character(key[[cv]]))) {
    cat(sprintf("\ngroup x %s:\n", cv)); print(table(key$group, key[[cv]], useNA = "ifany"))
  }
}

# ---- (A) MEANS MODEL: six pairwise comparisons, EACH fit with its OWN
#         covariate set (Option B). A contrast comparing groups A vs B is fit on
#         just those samples with ~0+group+<covariates for that contrast>, and
#         the A-B difference extracted. Covariates from contrast_covariates[[cn]]
#         or default_covariates; rank guard drops constants/aliased per fit.
# full pairwise set over the six groups (15 contrasts). Named <A>_vs_<B>.
six_groups <- c("CTRL", "WDS_low", "WDS_high", "SSc_unexp", "SSc_low", "SSc_high")
six_groups <- intersect(six_groups, levels(droplevels(key$group)))  # only present
pairwise_defs <- list()
for (i in seq_along(six_groups))
  for (j in seq_along(six_groups))
    if (i < j) {
      a <- six_groups[j]; b <- six_groups[i]   # j>i: name higher-index vs lower
      pairwise_defs[[paste0(a, "_vs_", b)]] <- c(a, b)
    }
cat(sprintf("\nGlobal pairwise contrasts on six-group design: %d\n", length(pairwise_defs)))

covars_for <- function(cn) {
  cv <- PARAMS$contrast_covariates[[cn]]
  if (is.null(cv)) cv <- PARAMS$default_covariates
  cv
}

fit_one_contrast <- function(gA, gB, covs, cname = NULL) {
  sel <- key$group %in% c(gA, gB)
  # males-only sensitivity: restrict named contrasts to males (exposed groups
  # are 100% male, so exposure/worker contrasts are otherwise sex-confounded)
  if (!is.null(cname) && cname %in% PARAMS$males_only_contrasts &&
      "sex" %in% colnames(key)) {
    male_sel <- toupper(trimws(as.character(key$sex))) ==
      toupper(PARAMS$males_only_sex_value)
    sel <- sel & male_sel
    cat(sprintf("    [%s] males-only restriction: %d samples\n", cname, sum(sel)))
  }
  kk  <- droplevels(key[sel, ]); kk$grp <- factor(kk$group, levels = c(gB, gA))
  if (sum(kk$grp == gA) < 2 || sum(kk$grp == gB) < 2) return(NULL)
  # keep only covariates that vary within this pair (drop constants pre-emptively)
  covs <- covs[sapply(covs, function(c)
    c %in% colnames(kk) && length(unique(kk[[c]][!is.na(kk[[c]])])) > 1)]
  rhs <- c("0", "grp", covs)
  des <- model.matrix(as.formula(paste("~", paste(rhs, collapse = " + "))), data = kk)
  colnames(des) <- make.names(colnames(des))
  cA <- paste0("grp", make.names(gA)); cB <- paste0("grp", make.names(gB))
  des <- drop_aliased(des, paste0("[", gA, "_vs_", gB, "]"), protect = c(cA, cB))
  keptc <- as.integer(rownames(des))
  mm <- m_imp[, sel, drop = FALSE][, keptc, drop = FALSE]
  if (ncol(mm) != nrow(des)) return(NULL)
  fit <- lmFit(mm, des)
  if (!(cA %in% colnames(des) && cB %in% colnames(des))) return(NULL)
  con <- makeContrasts(contrasts = paste(cA, "-", cB), levels = des)
  f2  <- eBayes(contrasts.fit(fit, con))
  topTable(f2, coef = 1, number = Inf, adjust.method = "BH")
}

res <- list()
for (cn in names(pairwise_defs)) {
  gg <- pairwise_defs[[cn]]
  r  <- tryCatch(fit_one_contrast(gg[1], gg[2], covars_for(cn), cn),
                 error = function(e) { cat(sprintf("  %s: fit error (%s)\n", cn, conditionMessage(e))); NULL })
  if (!is.null(r)) res[[cn]] <- r
  cat(sprintf("  %s: covars={%s}\n", cn, paste(covars_for(cn), collapse=",")))
}

# ---- SENSITIVITY fits: same contrasts, treatment-adjusted, named <cn>_txadj ----
# Reported separately so treatment adjustment never defines the primary result.
if (length(PARAMS$sensitivity_covariates)) {
  cat("\nSensitivity (treatment-adjusted) refits:\n")
  for (cn in intersect(names(PARAMS$sensitivity_covariates), names(pairwise_defs))) {
    gg <- pairwise_defs[[cn]]
    r  <- tryCatch(fit_one_contrast(gg[1], gg[2], PARAMS$sensitivity_covariates[[cn]], cn),
                   error = function(e) { cat(sprintf("  %s_txadj: fit error (%s)\n", cn, conditionMessage(e))); NULL })
    if (!is.null(r)) res[[paste0(cn, "_txadj")]] <- r
    cat(sprintf("  %s_txadj: covars={%s}\n", cn,
                paste(PARAMS$sensitivity_covariates[[cn]], collapse=",")))
  }
}

# ---- COVARIATE DIAGNOSTIC ----
# For each target contrast, refit under 3 covariate sets and compare. Answers
# whether a null result is over-adjustment (unadjusted has signal, full does
# not), underpowering (little even unadjusted, but nominal-p shows sub-threshold
# signal), or a true null (nothing at any level).
if (length(PARAMS$covariate_diagnostic)) {
  cat("\n=== COVARIATE DIAGNOSTIC (full / age+sex+smoke / unadjusted) ===\n")
  diag_fit <- function(gA, gB, covs) {
    sel <- key$group %in% c(gA, gB)
    kk  <- droplevels(key[sel, ]); kk$grp <- factor(kk$group, levels = c(gB, gA))
    if (length(covs)) covs <- covs[vapply(covs, function(c)
      c %in% colnames(kk) && length(unique(kk[[c]][!is.na(kk[[c]])])) > 1, logical(1))]
    rhs <- c("0", "grp", covs)
    des <- model.matrix(as.formula(paste("~", paste(rhs, collapse = " + "))), data = kk)
    colnames(des) <- make.names(colnames(des))
    cA <- paste0("grp", make.names(gA)); cB <- paste0("grp", make.names(gB))
    des <- drop_aliased(des, "", protect = c(cA, cB))
    keptc <- as.integer(rownames(des)); md <- m_imp[, sel, drop=FALSE][, keptc, drop=FALSE]
    if (!(cA %in% colnames(des) && cB %in% colnames(des)) || ncol(md) != nrow(des)) return(NULL)
    con <- makeContrasts(contrasts = paste(cA, "-", cB), levels = des)
    f2 <- eBayes(contrasts.fit(lmFit(md, des), con))
    tt <- topTable(f2, coef = 1, number = Inf, adjust.method = "BH")
    list(tt = tt, resid_df = f2$df.residual[1] + f2$df.prior)
  }
  diag_rows <- list()
  for (cn in intersect(PARAMS$covariate_diagnostic, names(pairwise_defs))) {
    gg <- pairwise_defs[[cn]]
    sets <- list(
      full        = if (!is.null(PARAMS$sensitivity_covariates[[cn]]))
        PARAMS$sensitivity_covariates[[cn]] else covars_for(cn),
      age_sex_smk = c("age","sex","current_smoker"),
      unadjusted  = character(0)
    )
    fits <- lapply(sets, function(cv) tryCatch(diag_fit(gg[1], gg[2], cv), error=function(e) NULL))
    ref <- fits$unadjusted
    for (nm in names(fits)) {
      f <- fits[[nm]]
      if (is.null(f)) { diag_rows[[paste(cn,nm)]] <- tibble(contrast=cn, model=nm,
                                                            n_fdr=NA, n_nominal=NA, resid_df=NA, logFC_cor_vs_unadj=NA); next }
      lc <- NA_real_
      if (!is.null(ref)) {
        common <- intersect(rownames(f$tt), rownames(ref$tt))
        if (length(common) > 10)
          lc <- cor(f$tt[common,"logFC"], ref$tt[common,"logFC"], use="complete.obs")
      }
      diag_rows[[paste(cn,nm)]] <- tibble(
        contrast = cn, model = nm,
        n_fdr     = sum(f$tt$adj.P.Val < PARAMS$fdr_threshold, na.rm=TRUE),
        n_nominal = sum(f$tt$P.Value  < 0.05, na.rm=TRUE),
        resid_df  = round(f$resid_df, 1),
        logFC_cor_vs_unadj = round(lc, 3))
    }
  }
  diag_tab <- bind_rows(diag_rows)
  print(as.data.frame(diag_tab), row.names = FALSE)
  write_csv(diag_tab, file.path(PARAMS$out_dir, "covariate_diagnostic.csv"))
  cat("Interpretation: unadjusted has signal but full does not -> over-adjustment;",
      "\n  few FDR but many nominal -> underpowering; near-zero everywhere -> true null.\n")
}


# ---- (B) FACTORIAL MODEL: disease x exposure-DOSE, with dose-trend interaction ----
# disease = SSc vs non-SSc. dose = ordinal exposure level (0 unexp, 1 low, 2 high)
# from the six-group factor. Marginal effects sample-size weighted (not averaged).
# disease_x_exposure now tests whether the DOSE-RESPONSE differs by disease
# (the key AOP question), rather than a binary interaction.
key$disease <- factor(ifelse(key$group %in% c("SSc_unexp","SSc_low","SSc_high"),
                             "SSc", "nonSSc"), levels = c("nonSSc","SSc"))
key$dose <- dplyr::case_when(
  key$group %in% c("WDS_high","SSc_high") ~ 2L,
  key$group %in% c("WDS_low","SSc_low")   ~ 1L,
  TRUE                                     ~ 0L)   # CTRL + unexposed

rhs_fac <- c("disease", "dose", "disease:dose", PARAMS$default_covariates,
             if (PARAMS$include_plate_in_model) "plate" else NULL)
form_fac <- as.formula(paste("~", paste(rhs_fac, collapse = " + ")))
cat("\nFactorial model formula:\n"); print(form_fac)

design_fac <- model.matrix(form_fac, data = key)
colnames(design_fac) <- make.names(colnames(design_fac))
qrf <- qr(design_fac)
if (qrf$rank < ncol(design_fac)) {
  keepf <- sort(qrf$pivot[seq_len(qrf$rank)])
  cat(sprintf("Factorial design rank-deficient; dropping: %s\n",
              paste(setdiff(colnames(design_fac), colnames(design_fac)[keepf]),
                    collapse = ", ")))
  design_fac <- design_fac[, keepf, drop = FALSE]
}
kept_fac    <- as.integer(rownames(design_fac))
m_model_fac <- m_imp[, kept_fac, drop = FALSE]
stopifnot(ncol(m_model_fac) == nrow(design_fac))

fit_fac <- eBayes(lmFit(m_model_fac, design_fac))
# identify coefficients robustly (make.names turns ':' into '.')
dcols <- colnames(design_fac)
marg_coefs <- c(
  diseased_vs_healthy = dcols[grepl("^disease", dcols) & !grepl("dose", dcols)][1],
  exposure_dose_trend = dcols[grepl("^dose", dcols) & !grepl("disease", dcols)][1],
  disease_x_exposure  = dcols[grepl("disease", dcols) & grepl("dose", dcols)][1]
)
marg_coefs <- marg_coefs[!is.na(marg_coefs)]
res_marg <- lapply(marg_coefs, function(cf)
  topTable(fit_fac, coef = cf, number = Inf, adjust.method = "BH"))
names(res_marg) <- names(marg_coefs)

# ---- combine pooled + pairwise into one result list for downstream scripts ----
res <- c(res, res_marg[!sapply(res_marg, is.null)])

cat(sprintf("\nSignificant proteins (q<%.2f) per contrast:\n", PARAMS$fdr_threshold))
print(sapply(res, function(r) sum(r$adj.P.Val < PARAMS$fdr_threshold)))

# =============================================================================
# 12c. CONTRAST MAGNITUDE COMPARISON (effect size, NOT hit count)
# Significant-protein counts are dominated by group size, so a larger group
# out-hits a smaller one even at identical effect size. To compare how much the
# proteome actually shifts between contrasts, use size-fair metrics:
#   RMS logFC   = proteome-wide effect magnitude (size-INdependent)
#   RMS t       = same but power-INflated (shown for contrast; larger n -> larger t)
#   logFC corr  = do two contrasts detect the SAME signal (just at diff power)?
# =============================================================================
if (length(PARAMS$contrast_magnitude_sets)) {
  gsz_all <- table(key$group)
  grp_n <- function(cn) {  # infer the two groups from the contrast name
    parts <- strsplit(cn, "_vs_")[[1]]
    paste(sapply(parts, function(g) {
      g2 <- if (g %in% names(gsz_all)) g else NA
      if (is.na(g2)) "?" else as.character(gsz_all[[g2]])
    }), collapse = "/")
  }
  for (set_nm in names(PARAMS$contrast_magnitude_sets)) {
    cs <- intersect(PARAMS$contrast_magnitude_sets[[set_nm]], names(res))
    if (length(cs) < 2) next
    cat(sprintf("\n--- magnitude comparison: %s ---\n", set_nm))
    # per-contrast size-fair magnitude on ALL proteins (no significance filter)
    mag <- bind_rows(lapply(cs, function(cn) {
      r <- res[[cn]]
      tibble(contrast = cn, groups_n = grp_n(cn),
             n_fdr    = sum(r$adj.P.Val < PARAMS$fdr_threshold, na.rm = TRUE),
             rms_logFC = sqrt(mean(r$logFC^2, na.rm = TRUE)),
             med_abs_logFC = median(abs(r$logFC), na.rm = TRUE),
             rms_t     = sqrt(mean(r$t^2, na.rm = TRUE)))
    }))
    print(as.data.frame(mag %>% mutate(across(where(is.numeric), ~round(.x, 3)))),
          row.names = FALSE)
    # pairwise logFC correlation across common proteins
    if (length(cs) >= 2) {
      common <- Reduce(intersect, lapply(cs, function(cn) rownames(res[[cn]])))
      if (length(common) > 10) {
        lfc <- sapply(cs, function(cn) res[[cn]][common, "logFC"])
        cormat <- round(cor(lfc, use = "complete.obs"), 3)
        cat("logFC correlation (same signal at different power if high):\n")
        print(cormat)
      }
    }
  }
  cat("\nRead: similar rms_logFC across a set = similar proteome shift; the",
      "\n  hit-count (n_fdr) differences then reflect GROUP SIZE, not biology.",
      "\n  High logFC correlation = the contrasts detect the same signal.\n")
}

# =============================================================================
# 13. EXPORT  (gene_map + exposure_class included -> viz script self-contained)
# =============================================================================
for (cn in names(res))
  write_csv(rownames_to_column(res[[cn]], "PG.ProteinGroups"),
            file.path(PARAMS$out_dir, paste0("limma_", cn, ".csv")))
write_csv(exposure_class, file.path(PARAMS$out_dir, "exposure_class_lookup.csv"))
saveRDS(list(PARAMS = PARAMS, key = key, m_norm = m_norm, m_imp = m_imp,
             fit_fac = fit_fac, res = res, outliers = outliers,
             marg_coefs = marg_coefs,
             gene_map = gene_map, exposure_class = exposure_class),
        file.path(PARAMS$out_dir, "stage1_objects.rds"))
cat("\nDone. Tables + diagnostics + stage1_objects.rds in", PARAMS$out_dir, "\n")

