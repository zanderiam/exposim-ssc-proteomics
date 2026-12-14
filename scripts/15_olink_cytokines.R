# =============================================================================
# EXPOSIM Olink Stage 1 -- cytokine QC + preprocessing + differential analysis
# Self-contained. Olink (pg/mL) embedded in metadata_prot.xlsx -> limma.
#
# Mirrors proteomics_stage1_v4.R in subject handling and contrast design, but:
#   - NO Spectronaut/plate-map ingestion for the ASSAY values. The 45 Olink
#     cytokines are columns in the metadata, one row per subject, aligned by
#     sample_id. No join. (A Plate ID column IS now read for batch diagnostics.)
#   - Values are ABSOLUTE CONCENTRATIONS (pg/mL): log2(x + pseudocount) ONCE,
#     pseudocount = smallest positive value. log2 is the baseline so limma
#     logFCs read directly as log2 fold-changes. If norm_method = "vsn", vsn's
#     glog2 (base-2 generalized log) REPLACES this log2, so the scale stays
#     base-2 in both branches.
#     NOTE: log2 breaks magnitude-comparability with the natural-log proteomics
#     pipeline. Direction and ranking of logFCs stay comparable; magnitudes
#     differ by a factor of ln2 (~0.69). Nothing here co-plots the two.
#   - MINIMAL preprocessing: missingness filter + light kNN for PCA/limma only.
#     Olink is already normalized, so NO between-sample renormalization by
#     default (norm_method = "none"). Set "vsn" if the mean-SD plot shows
#     heteroscedasticity.
#   - BATCH / PLATE: section 6.5 runs a diagnostic PCA on the plain log2 matrix
#     BEFORE any normalization ("look before anything fancy"), quantifies how
#     much plate drives the top PCs, and cross-tabs plate against cohort to
#     expose confounding. It applies NOTHING -- it writes plots + tables + a
#     printed recommendation, then you set PARAMS$batch_strategy (and, for
#     heteroscedasticity, PARAMS$norm_method = "vsn"), the same inspect-then-set
#     workflow as manual_outliers.
#   - Contrasts: Track-2 style for SILICA and SOLVENTS only, three axes each:
#       worker_exp_vs_CTRL, SSc_unexp_vs_CTRL, exp_in_SSc
#     (no global, no co-exposure). Covariates: age + sex + current_smoker,
#     plus plate when batch_strategy = "plate_covariate" AND plate is estimable
#     in that contrast (rank-guarded; dropped + reported where it is aliased
#     with the contrast groups, i.e. where plate is confounded with cohort).
#   - Biplots (silica, solvent) + Set A / Set B building. NO gene-set enrichment
#     (45 targets cannot support fgsea/ORA meaningfully; and the panel is a
#     curated inflammation set, so pathway enrichment would be circular).
#
# Subject grouping is IDENTICAL to the proteomics: same cohort exclusion
# (Solvent), same base-covariate drop, same floor/at-risk exposure coding, same
# globally-unexposed reference.
#
# Edit everything in PARAMS. Run top to bottom; stop at any failed stopifnot().
# =============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(janitor)
  library(readxl)
  library(limma)
  library(impute)        # impute.knn (Bioconductor)
  library(matrixStats)
  library(MASS)          # cov.rob for robust Mahalanobis
  library(pheatmap)
  library(RColorBrewer)
  library(ggrepel)
})
# MASS::select masks dplyr::select -> always qualify dplyr::select below.

# =============================================================================
# PARAMS
# =============================================================================
PARAMS <- list(
  
  # ---- inputs ----
  path_meta_xlsx = "data/metadata_prot.xlsx",
  out_dir        = "results/olink",
  seed           = 42,
  
  # ---- Olink cytokines (exact metadata header spellings; order irrelevant) ----
  # These are matched case-insensitively against the cleaned metadata columns.
  olink_targets = c(
    "CCL8","CXCL12","OLR1","IL27","CXCL9","TGFA","IL6","TNFSF12","CCL11","HGF",
    "FLT3LG","IL17F","IL7","IL18","CCL13","TNFSF10","CXCL10","IFNG","IL10",
    "CCL19","TNF","IL15","CCL3","CXCL8","MMP12","CSF3","VEGFA","IL17C","EGF",
    "CCL2","IL17A","OSM","CSF1","CCL4","CXCL11","LTA","CCL7","MMP1","IL33",
    "IL2","IL1B","IL4","TSLP","IL13","CSF2"
  ),
  
  # ---- metadata header handling (same irregular layout as proteomics) ----
  header_banners      = c("OCCUPATIONAL EXPOSURE PROFILE", "COVARIATES"),
  meta_data_start_row = 4,   # rows 1-2 = header, 3 = Class, data from 4
  
  # ---- cohort / exposure coding (after clean_names) ----
  col_cohort_specific = "cohort_specific",   # PATIENT / WORKER / CONTROL
  col_exposed         = "occupationally_exposed_or_not",  # 1 / 0
  col_sample_id       = "sample_id",
  val_patient = "PATIENT", val_worker = "WORKER", val_control = "CONTROL",
  
  # ---- COHORT EXCLUSION (identical to proteomics) ----
  exclude_cohorts = c("Solvent"),
  
  # ---- NA tokens in value cells ----
  na_tokens = c("No Data","data missing","NaN","/","missing data","> ULOQ",
                "#VALUE!","#VALUE","#N/A","#DIV/0!","#REF!","#NAME?",""," "),
  
  # ---- covariates (matches proteomics per-contrast model) ----
  covariates = c("age", "sex", "current_smoker"),
  
  # ---- preprocessing ----
  # pseudocount = smallest positive value across the matrix.
  # Per-group filter: a cytokine must be <= missing_max_pergroup missing in
  # EVERY cohort_specific group (PATIENT/WORKER/CONTROL), matching the
  # proteomics per-group logic. Applied once, before normalization.
  missing_max_pergroup   = 0.35,  # drop a CYTOKINE if > this missing in ANY group
  max_sample_missing     = 0.50,  # drop a SAMPLE  if > this fraction missing
  knn_k                  = 10,
  
  # ---- normalization (applied after log2, before QC + limma) ----
  # Olink is delivered pre-normalized, so the DEFAULT is "none" (log2 only).
  # The comparison plot is still written so you can see the alternatives. Set
  # norm_method = "vsn" ONLY if section 6.5's mean-SD plot shows a clear
  # mean-variance trend. vsn is NOT a batch correction -- it answers
  # heteroscedasticity, independently of the plate decision below.
  # NOTE on vsn: vsn does its OWN variance-stabilizing glog2, so it operates on
  # the RAW pg/mL matrix (mat), NOT the already-logged m. normalize_matrix()
  # handles this: for "vsn" it ignores the logged input and reaches for the raw
  # matrix, so vsn REPLACES the section-5 log2 rather than stacking on it.
  norm_compare = c("none", "median", "quantile", "cyclicloess", "vsn"),
  norm_method  = "none",    # "none" = log2 only. Set "vsn" if heteroscedastic.
  
  # ---- PLATE / BATCH handling (NEW) ----
  col_plate = "plate_id",   # cleaned header for "Plate ID"; matched case-insensitively
  # batch_strategy decides plate handling. Inspect the diagnostics written by
  # section 6.5 (05_diagnostic_pca.pdf, 05_pc_variance_by_factor.csv,
  # 05_plate_cohort_crosstab.csv, 05_mean_sd.pdf) THEN set this.
  #   "none"            : log2 only, plate ignored. Use when plate R2 on the top
  #                       PCs is low and samples do not cluster by plate.
  #   "plate_covariate" : add plate to the limma design, rank-guarded PER
  #                       contrast. Where plate is ALIASED with the contrast
  #                       groups (plate confounded with cohort) it is dropped
  #                       and REPORTED, so a cross-cohort contrast simply goes
  #                       unadjusted rather than silently losing signal. Only
  #                       within-cohort contrasts (e.g. exp_in_SSc) are actually
  #                       adjusted when plate is nested in cohort.
  #   "combat"          : sva::ComBat on the matrix before limma, biology
  #                       protected via mod = cohort_specific + covariates.
  #                       AUTO-REFUSED when every plate maps to one
  #                       cohort_specific group (perfect confounding), because
  #                       ComBat would then regress out the disease/worker
  #                       effect itself. Only use when plate spans cohorts.
  batch_strategy = "plate_covariate",
  # diagnostic thresholds -- advisory only, they drive the PRINTED recommendation.
  plate_r2_drives  = 0.10,  # plate R2 on PC1 or PC2 >= this -> plate drives a PC
  plate_r2_severe  = 0.30,  # plate R2 on PC1 >= this -> severe (consider ComBat)
  hetero_cor_vsn   = 0.30,  # Spearman cor(rowMean, rowSD) >= this -> consider VSN
  confound_v_warn  = 0.60,  # Cramer's V(plate, cohort_specific) >= this -> warn
  n_pcs_diag       = 5,     # PCs assessed in the plate-R2 table
  
  # ---- outlier detection (flag only; inspect PCA, then fill manual_outliers) ----
  n_pcs_outlier   = 3,
  sd_threshold    = 3,
  mahalanobis_q   = 0.975,
  remove_outliers = FALSE,           # automatic PCA removal off by default
  manual_outliers = c("EXIM_KUL_WDS_0122","Porcelain_249","Porcelain_221","EXIM_KUL_WDS_0042","EXIM_KUL_SARCCTRL_00021", "Rom_Ctrl_115","EXIM_KUL_WDS_0109", "EXIM_KUL_SARCCTRL_00021","KUL_SSC_00004", "EXIM_KUL_WDS_0116" ),             # inspect 03_outlier_flags.csv, then list ID
  
  # ---- exposure level coding (identical to proteomics Track 2) ----
  exposure_floor = 0.1,    # value < floor = unexposed (0)
  at_risk_cutoff = 0.5,    # value >= cutoff = at-risk / exposed
  # agents to run per-exposure (Track 2). Each gets 3 contrasts.
  exposure_agents = c("crystalline_silica", "solvents"),
  # ALL JEM agents, used only to define the GLOBAL unexposed reference
  # (below floor on every agent). Must match the metadata column names.
  all_exposure_cols = c(
    "crystalline_silica", "wood_dust", "solvents", "voc", "svoc",
    "alcohols", "ethers", "glycolethers_pgme_etc",
    "cleaning_products", "particles_not_otherwise_classified_inhalable_fraction",
    "asbestos_fibres","particles_not_otherwise_classified_respirable_fraction",
    "coal_dust", "mineral_oil", "welding_fume"
  ),
  
  # ---- differential analysis ----
  fdr_threshold = 0.10,
  nominal_p     = 0.05,
  t2_min_group_n = 5,      # min samples per group to keep it in a contrast
  
  # ---- visualization ----
  volcano_label_top = 20,
  fc_guide          = 0.3   # cosmetic log2FC guide line only (NOT a filter)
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

zscore_rows <- function(x) t(scale(t(x)))

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

# Cramer's V between two categorical vectors. Used to quantify plate x cohort
# confounding (1 = perfectly associated, 0 = independent).
cramers_v <- function(x, y) {
  x <- factor(x); y <- factor(y)
  ok <- !is.na(x) & !is.na(y)
  if (sum(ok) < 2) return(NA_real_)
  tbl <- table(droplevels(x[ok]), droplevels(y[ok]))
  if (nrow(tbl) < 2 || ncol(tbl) < 2) return(NA_real_)
  chi <- suppressWarnings(chisq.test(tbl)$statistic)
  n <- sum(tbl); k <- min(nrow(tbl), ncol(tbl))
  as.numeric(sqrt(chi / (n * (k - 1))))
}

# Fraction of each PC's variance explained by a factor (one-way ANOVA R2).
# Returns one R2 per column of `scores`. NA where the factor has <2 usable levels.
pc_r2 <- function(scores, fac) {
  fac <- droplevels(factor(fac))
  apply(scores, 2, function(s) {
    ok <- !is.na(fac) & !is.na(s)
    if (length(unique(fac[ok])) < 2) return(NA_real_)
    summary(lm(s[ok] ~ fac[ok]))$r.squared
  })
}

# between-sample normalization on the log2-concentration matrix (cytokines x
# samples). median = subtract per-sample median, re-centre on the grand median.
# vsn is special: it does its own variance-stabilizing glog2, so it is given the
# RAW (pre-log) matrix via the `raw` argument and its output REPLACES the log2,
# rather than being applied on top of the already-logged values. `raw` must be
# aligned to m (same cytokines x same samples). Rows/cols of raw are subset to
# match m before vsn, so the section-6 filters carry through.
normalize_matrix <- function(m, method, raw = NULL) {
  switch(method,
         none        = m,
         median      = {
           med <- apply(m, 2, median, na.rm = TRUE)
           sweep(m, 2, med, "-") + median(med, na.rm = TRUE)
         },
         quantile    = limma::normalizeBetweenArrays(m, method = "quantile"),
         cyclicloess = limma::normalizeBetweenArrays(m, method = "cyclicloess"),
         vsn         = {
           if (!requireNamespace("vsn", quietly = TRUE))
             stop("vsn requested but not installed (BiocManager::install('vsn'))")
           if (is.null(raw))
             stop("vsn needs the raw (pre-log) matrix; pass raw = <raw matrix>.")
           raw_sub <- raw[rownames(m), colnames(m), drop = FALSE]  # align to m
           suppressMessages(as.matrix(vsn::justvsn(raw_sub)))      # glog2 output
         },
         stop("unknown normalization method: ", method)
  )
}

# drop linearly-dependent (aliased) design columns before fitting, protecting
# the group columns of interest. Identical logic to the proteomics script.
drop_aliased <- function(d, label = "", protect = NULL) {
  prot <- intersect(protect, colnames(d))
  rest <- setdiff(colnames(d), prot)
  keep <- character(0); cur_rank <- 0L
  for (cl in c(prot, rest)) {
    trial <- c(keep, cl)
    r <- qr(d[, trial, drop = FALSE])$rank
    if (r > cur_rank) { keep <- trial; cur_rank <- r }
  }
  dropped <- setdiff(colnames(d), keep)
  if (length(dropped))
    cat(sprintf("%s design rank-deficient; dropping: %s\n", label,
                paste(dropped, collapse = ", ")))
  d[, keep, drop = FALSE]
}

# =============================================================================
# 1. METADATA (irregular header) -> cleaned table
#    Same header coalescing as proteomics: row1 wins for real names else row2,
#    merged banners excluded, row3 = Class, data from meta_data_start_row.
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

# sanity: columns we depend on actually parsed out of the header
needed <- c(PARAMS$col_sample_id, PARAMS$col_cohort_specific,
            PARAMS$col_exposed, "cohort")
missing_cols <- setdiff(needed, colnames(meta))
if (length(missing_cols))
  stop("Header parse missing expected columns: ", paste(missing_cols, collapse = ", "),
       "\nInspect colnames(meta) and adjust header handling.")

# ---- locate + attach PLATE column (carried through every downstream filter) --
plate_col <- {
  cand <- colnames(meta)[tolower(colnames(meta)) == tolower(PARAMS$col_plate)]
  if (!length(cand)) cand <- grep("plate", colnames(meta), ignore.case = TRUE, value = TRUE)
  if (length(cand)) cand[1] else NA_character_
}
if (is.na(plate_col)) {
  warning("No plate column found (looked for '", PARAMS$col_plate,
          "' and any column containing 'plate'). Plate diagnostics + ",
          "batch_strategy are disabled for this run.")
  meta$plate <- factor(rep(NA_character_, nrow(meta)))
} else {
  cat(sprintf("Using plate column: '%s'\n", plate_col))
  meta$plate <- factor(trimws(as.character(meta[[plate_col]])))
}

# =============================================================================
# 2. LOCATE OLINK COLUMNS (case-insensitive match against cleaned header)
# =============================================================================
clean_target <- make_clean_names(PARAMS$olink_targets)          # e.g. CXCL8 -> cxcl8
target_map <- tibble(symbol = PARAMS$olink_targets, clean = clean_target) %>%
  mutate(col = clean[match(clean, colnames(meta))],
         col = colnames(meta)[match(clean, colnames(meta))])
found    <- target_map %>% filter(!is.na(col))
notfound <- target_map %>% filter(is.na(col))
if (nrow(notfound))
  cat(sprintf("Olink targets NOT found in metadata (%d): %s\n",
              nrow(notfound), paste(notfound$symbol, collapse = ", ")))
if (nrow(found) < 2)
  stop("Fewer than 2 Olink target columns located. Check PARAMS$olink_targets ",
       "against colnames(meta).")
cat(sprintf("Located %d of %d Olink cytokines in metadata.\n",
            nrow(found), nrow(target_map)))

# =============================================================================
# 3. TYPE + COVARIATE HARMONISATION  (identical to proteomics)
# =============================================================================
meta <- meta %>%
  mutate(
    age = as.numeric(age),
    bmi = parse_decimal_comma_strict(bmi),
    sex = factor(dplyr::na_if(dplyr::na_if(dplyr::na_if(trimws(as.character(sex)), "NA"), "N/A"), "")),
    current_smoker = factor(toupper(trimws(current_smoker)), levels = c("N","Y")),
    corticosteroid_use    = if ("corticosteroid_use_3mo_ago" %in% names(.))
      factor(toupper(trimws(corticosteroid_use_3mo_ago))) else NA,
    immunosuppressant_use = if ("immunosuppressant_use_3mo_ago" %in% names(.))
      factor(toupper(trimws(immunosuppressant_use_3mo_ago))) else NA,
    cohort_specific = toupper(trimws(.data[[PARAMS$col_cohort_specific]])),
    exposed_bin = suppressWarnings(as.integer(.data[[PARAMS$col_exposed]]))
  )

# ---- COHORT covariate from the explicit COHORT column; derive cohort_specific
meta <- meta %>%
  mutate(
    cohort = factor(str_to_title(trimws(as.character(cohort)))),
    cohort_norm = toupper(as.character(cohort)),
    cohort_specific = dplyr::case_when(
      cohort_norm == "SSC"                                     ~ PARAMS$val_patient,
      cohort_norm %in% c("SOLVENT","MINER","PORCELAIN","WDS")  ~ PARAMS$val_worker,
      cohort_norm %in% c("ROM_CTRL","CTRL")                    ~ PARAMS$val_control,
      TRUE ~ cohort_specific
    )
  ) %>% dplyr::select(-cohort_norm)

# ---- apply cohort exclusion (Solvent) ----
if (length(PARAMS$exclude_cohorts) > 0) {
  excl <- toupper(trimws(PARAMS$exclude_cohorts))
  drop_row <- toupper(trimws(as.character(meta$cohort))) %in% excl
  not_found <- setdiff(excl, unique(toupper(trimws(as.character(meta$cohort)))))
  if (length(not_found))
    warning("exclude_cohorts not present (ignored): ", paste(not_found, collapse = ", "))
  cat(sprintf("\nExcluding %d sample(s) from cohort(s): %s\n",
              sum(drop_row), paste(PARAMS$exclude_cohorts, collapse = ", ")))
  meta <- meta[!drop_row, , drop = FALSE]
  meta$cohort <- droplevels(meta$cohort)
}

# ---- remove subjects with missing BASE covariates (used in every model) ----
base_covars <- intersect(c("age", "sex", "current_smoker"), colnames(meta))
is_missing_cov <- function(x)
  is.na(x) | (as.character(x) %in% PARAMS$na_tokens) | trimws(as.character(x)) == ""
cov_na <- Reduce(`|`, lapply(base_covars, function(cl) is_missing_cov(meta[[cl]])))
if (any(cov_na)) {
  brk <- sapply(base_covars, function(cl) sum(is_missing_cov(meta[[cl]])))
  cat(sprintf("\nRemoving %d subject(s) with missing base covariate(s): %s\n",
              sum(cov_na), paste(sprintf("%s=%d", names(brk), brk), collapse = "  ")))
  meta <- meta[!cov_na, , drop = FALSE]
  meta$cohort <- droplevels(meta$cohort)
}
meta$plate <- droplevels(meta$plate)

# =============================================================================
# 4. EXPOSURE LEVELS (identical coding to proteomics Track 2)
#    at-risk (>=cut) / low ([floor,cut)) / unexp (<floor), per agent.
#    GLOBAL unexposed = below floor on EVERY agent in all_exposure_cols.
# =============================================================================
flo <- PARAMS$exposure_floor; cut <- PARAMS$at_risk_cutoff

agents_present <- intersect(PARAMS$all_exposure_cols, colnames(meta))
missing_agents <- setdiff(PARAMS$all_exposure_cols, colnames(meta))
if (length(missing_agents))
  cat(sprintf("Exposure columns not in metadata (ignored for global-unexp): %s\n",
              paste(missing_agents, collapse = ", ")))

expo_all <- sapply(agents_present, function(cc) {
  v <- parse_decimal_comma_strict(meta[[cc]]); v[is.na(v)] <- 0; v   # JEM NA = dose 0
})
if (is.null(dim(expo_all))) expo_all <- matrix(expo_all, ncol = length(agents_present),
                                               dimnames = list(NULL, agents_present))
meta$glob_unexp <- rowSums(expo_all >= flo) == 0   # below floor on ALL agents

for (ag in intersect(PARAMS$exposure_agents, colnames(meta))) {
  v <- parse_decimal_comma_strict(meta[[ag]]); v[is.na(v)] <- 0
  meta[[paste0(".lvl_", ag)]] <- dplyr::case_when(
    v >= cut            ~ "atrisk",
    v >= flo            ~ "low",
    TRUE                ~ "unexp")
}

cat("\nCohort specific counts:\n"); print(table(meta$cohort_specific, useNA = "ifany"))

# =============================================================================
# 5. OLINK MATRIX: build, log2-transform ONCE (pg/mL -> log2(x + pseudocount))
#    Matrix is cytokines x samples (proteins x samples), to mirror proteomics.
# =============================================================================
olink_df <- sapply(found$col, function(cl) parse_decimal_comma_strict(meta[[cl]]))
if (is.null(dim(olink_df)))
  olink_df <- matrix(olink_df, ncol = nrow(found))
colnames(olink_df) <- found$symbol
rownames(olink_df) <- meta[[PARAMS$col_sample_id]]

# drop rows (subjects) that are entirely NA across all cytokines (no Olink run)
has_any <- rowSums(!is.na(olink_df)) > 0
if (any(!has_any)) {
  cat(sprintf("Dropping %d subject(s) with no Olink measurements at all.\n",
              sum(!has_any)))
  olink_df <- olink_df[has_any, , drop = FALSE]
  meta     <- meta[has_any, , drop = FALSE]
}

mat <- t(olink_df)   # cytokines x samples
stopifnot(identical(colnames(mat), meta[[PARAMS$col_sample_id]]))

# ---- raw distribution inspection (before transform) ----
pdf(file.path(PARAMS$out_dir, "01_raw_distribution.pdf"), width = 10, height = 6)
par(mfrow = c(1, 2))
hist(as.vector(mat), breaks = 60, main = "Raw Olink (pg/mL)", xlab = "concentration")
hist(log2(as.vector(mat) + 1e-6), breaks = 60, main = "log2(pg/mL)", xlab = "log2")
par(mfrow = c(1, 1))
boxplot(log2(mat + 1e-6), las = 2, outline = FALSE, cex.axis = 0.5,
        main = "Per-sample log2 concentration (pre-transform)")
dev.off()
cat("Wrote 01_raw_distribution.pdf\n")

# ---- log2 transform ONCE: pseudocount = smallest positive value ----
pos <- mat[is.finite(mat) & mat > 0]
if (!length(pos)) stop("No positive Olink values found; cannot set pseudocount.")
pseudo <- min(pos, na.rm = TRUE)
cat(sprintf("log2 transform: pseudocount = smallest positive value = %.4g\n", pseudo))
m <- log2(mat + pseudo)   # log2, so limma logFCs read as log2 fold-changes

# =============================================================================
# 6. MISSINGNESS FILTER (per-group on cytokines, then per-sample)
#    Per-group = a cytokine must be <= missing_max_pergroup missing in EVERY
#    cohort_specific group (PATIENT / WORKER / CONTROL), matching the proteomics
#    per-group logic. Applied once on these three coarse, agent-independent
#    groups, so the same cytokine set feeds every contrast.
# =============================================================================
grp_filter <- factor(meta$cohort_specific,
                     levels = c(PARAMS$val_patient, PARAMS$val_worker, PARAMS$val_control))
grp_filter <- droplevels(grp_filter)
frac_missing <- sapply(levels(grp_filter), function(g)
  rowMeans(is.na(m[, grp_filter == g, drop = FALSE])))
keep_prot <- apply(frac_missing, 1, function(r) all(r <= PARAMS$missing_max_pergroup))
cat(sprintf("\nKeeping %d of %d cytokines (<=%.0f%% missing in EVERY group: %s)\n",
            sum(keep_prot), length(keep_prot), 100 * PARAMS$missing_max_pergroup,
            paste(levels(grp_filter), collapse = "/")))
if (any(!keep_prot))
  cat("  dropped:", paste(rownames(m)[!keep_prot], collapse = ", "), "\n")
m <- m[keep_prot, , drop = FALSE]

samp_miss <- colMeans(is.na(m))
keep_samp <- samp_miss <= PARAMS$max_sample_missing
if (any(!keep_samp)) {
  cat(sprintf("Dropping %d sample(s) with > %.0f%% missing cytokines:\n",
              sum(!keep_samp), 100 * PARAMS$max_sample_missing))
  print(rownames(t(m))[!keep_samp])
  m    <- m[, keep_samp, drop = FALSE]
  meta <- meta[keep_samp, , drop = FALSE]
}
stopifnot(identical(colnames(m), meta[[PARAMS$col_sample_id]]))
meta$plate <- droplevels(meta$plate)

# =============================================================================
# 6.5 DIAGNOSTIC PCA + PLATE CONFOUNDING + MEAN-VARIANCE
#     "Look at PCA before doing anything fancy." Runs on the PLAIN log2 matrix,
#     BEFORE any normalization or batch handling, so the strategy is chosen on
#     untouched data. Applies nothing. Writes plots + tables + a printed
#     recommendation; you then set PARAMS$batch_strategy / PARAMS$norm_method.
#
#     The decisive question for this cohort is CONFOUNDING: if plate is nested
#     in cohort, neither a plate covariate nor ComBat can separate plate from
#     the disease/worker signal on a cross-cohort contrast. The cross-tab and
#     Cramer's V below make that explicit so the strategy is chosen honestly.
# =============================================================================
has_plate <- nlevels(droplevels(meta$plate)) > 1

# light impute for the diagnostic ordination only (does not feed anything else)
m_diag <- tryCatch(impute.knn(m, k = PARAMS$knn_k)$data, error = function(e) m)
m_diag <- m_diag[complete.cases(m_diag), , drop = FALSE]

pc_d  <- prcomp(t(m_diag), scale. = TRUE)
ve_d  <- pc_d$sdev^2 / sum(pc_d$sdev^2)
npc_d <- min(PARAMS$n_pcs_diag, ncol(pc_d$x))
sc_d  <- pc_d$x[, 1:npc_d, drop = FALSE]

idx      <- match(rownames(sc_d), meta[[PARAMS$col_sample_id]])
plate_al <- droplevels(meta$plate[idx])
coh_al   <- droplevels(factor(meta$cohort)[idx])
cohs_al  <- droplevels(factor(meta$cohort_specific)[idx])

r2_tab <- tibble(
  PC                 = paste0("PC", 1:npc_d),
  var_explained_pct  = round(100 * ve_d[1:npc_d], 1),
  R2_plate           = round(pc_r2(sc_d, plate_al), 3),
  R2_cohort          = round(pc_r2(sc_d, coh_al), 3),
  R2_cohort_specific = round(pc_r2(sc_d, cohs_al), 3)
)
write_csv(r2_tab, file.path(PARAMS$out_dir, "05_pc_variance_by_factor.csv"))
cat("\n=== PC variance explained by factor (plain log2, pre-normalization) ===\n")
print(as.data.frame(r2_tab), row.names = FALSE)

# ---- plate x cohort confounding ----
if (has_plate) {
  ct <- table(plate = plate_al, cohort_specific = cohs_al)
  write.csv(as.data.frame.matrix(ct),
            file.path(PARAMS$out_dir, "05_plate_cohort_crosstab.csv"))
  cat("\nPlate x cohort_specific cross-tab:\n"); print(ct)
  v_pc <- cramers_v(plate_al, cohs_al)
  # nesting: each plate maps to exactly one cohort_specific => perfect confounding
  per_plate_grps <- tapply(as.character(cohs_al), plate_al,
                           function(z) length(unique(z[!is.na(z)])))
  plate_nested <- all(per_plate_grps <= 1, na.rm = TRUE)
  cat(sprintf("Cramer's V(plate, cohort_specific) = %.3f%s\n", v_pc,
              if (plate_nested) "   [plate NESTED in cohort: perfect confounding]" else ""))
} else {
  v_pc <- NA_real_; plate_nested <- FALSE
  cat("\nNo usable plate variable (<2 levels); plate diagnostics skipped.\n")
}

# ---- PCA plots: cohort vs plate side by side (does plate track cohort?) ----
pdf(file.path(PARAMS$out_dir, "05_diagnostic_pca.pdf"), width = 12, height = 6)
par(mfrow = c(1, 2))
plot(sc_d[, 1], sc_d[, 2], col = as.integer(coh_al), pch = 19,
     xlab = sprintf("PC1 (%.1f%%)", 100 * ve_d[1]),
     ylab = sprintf("PC2 (%.1f%%)", 100 * ve_d[2]),
     main = "Diagnostic PCA by cohort")
legend("topright", legend = levels(coh_al), col = seq_along(levels(coh_al)),
       pch = 19, cex = 0.6)
if (has_plate) {
  plot(sc_d[, 1], sc_d[, 2], col = as.integer(plate_al), pch = 19,
       xlab = sprintf("PC1 (%.1f%%)", 100 * ve_d[1]),
       ylab = sprintf("PC2 (%.1f%%)", 100 * ve_d[2]),
       main = "Diagnostic PCA by plate")
  legend("topright", legend = levels(plate_al), col = seq_along(levels(plate_al)),
         pch = 19, cex = 0.5)
} else {
  plot.new(); title("No plate variable")
}
par(mfrow = c(1, 1)); dev.off()
cat("Wrote 05_diagnostic_pca.pdf\n")

# ---- mean-variance (heteroscedasticity): log2 vs VSN, side by side ----
# Both panels use the SAME cytokines/samples so the comparison is fair. The VSN
# panel is the matrix you would actually analyse if norm_method = "vsn"; compare
# its flatness (and cor) to log2 to decide. This is diagnostic and applies
# nothing -- norm_method still controls what section 6b applies downstream.
hetero_cor <- suppressWarnings(
  cor(rowMeans(m_diag), rowSds(m_diag), method = "spearman", use = "complete.obs"))

m_vsn_diag <- NULL; hetero_cor_vsn <- NA_real_
if (requireNamespace("vsn", quietly = TRUE)) {
  m_vsn_diag <- tryCatch(
    suppressMessages(as.matrix(vsn::justvsn(mat[rownames(m_diag), colnames(m_diag), drop = FALSE]))),
    error = function(e) { cat(sprintf("VSN diagnostic failed: %s\n", conditionMessage(e))); NULL })
  if (!is.null(m_vsn_diag))
    hetero_cor_vsn <- suppressWarnings(
      cor(rowMeans(m_vsn_diag), rowSds(m_vsn_diag), method = "spearman", use = "complete.obs"))
}

pdf(file.path(PARAMS$out_dir, "05_mean_sd.pdf"), width = 11, height = 5)
if (requireNamespace("vsn", quietly = TRUE)) {
  g1 <- vsn::meanSdPlot(m_diag, plot = FALSE)$gg +
    ggtitle(sprintf("mean-SD log2 (cor=%.2f)", hetero_cor))
  if (!is.null(m_vsn_diag)) {
    g2 <- vsn::meanSdPlot(m_vsn_diag, plot = FALSE)$gg +
      ggtitle(sprintf("mean-SD VSN (cor=%.2f)", hetero_cor_vsn))
    if (requireNamespace("gridExtra", quietly = TRUE))
      gridExtra::grid.arrange(g1, g2, ncol = 2) else { print(g1); print(g2) }
  } else print(g1)
} else {
  par(mfrow = c(1, 2))
  plot(rowMeans(m_diag), rowSds(m_diag), pch = 19, cex = 0.6,
       xlab = "row mean (log2)", ylab = "row SD", main = "mean-SD (log2)")
  plot.new(); title("VSN unavailable")
  par(mfrow = c(1, 1))
}
dev.off()
cat(sprintf("Spearman cor(mean, SD): log2 = %.3f | VSN = %s  (flatter/closer-to-0 wins)\n",
            hetero_cor, ifelse(is.na(hetero_cor_vsn), "NA", sprintf("%.3f", hetero_cor_vsn))))

# ---- diagnostic PCA on the VSN matrix (outlier flagging on the analysis scale) ----
if (!is.null(m_vsn_diag)) {
  mv <- m_vsn_diag[complete.cases(m_vsn_diag), , drop = FALSE]
  pc_v <- prcomp(t(mv), scale. = TRUE)
  ve_v <- pc_v$sdev^2 / sum(pc_v$sdev^2)
  npc_v <- min(PARAMS$n_pcs_outlier, ncol(pc_v$x))
  sc_v  <- pc_v$x[, 1:npc_v, drop = FALSE]
  sd_v  <- apply(sc_v, 1, function(s) any(abs(s - colMeans(sc_v)) > PARAMS$sd_threshold * apply(sc_v, 2, sd)))
  rc_v  <- tryCatch(MASS::cov.rob(sc_v), error = function(e) list(center = colMeans(sc_v), cov = cov(sc_v)))
  mh_v  <- mahalanobis(sc_v, center = rc_v$center, cov = rc_v$cov)
  maha_v <- mh_v > qchisq(PARAMS$mahalanobis_q, df = npc_v)
  iv <- match(rownames(sc_v), meta[[PARAMS$col_sample_id]])
  vsn_out <- tibble(sample_id = rownames(sc_v),
                    cohort = as.character(meta$cohort)[iv],
                    plate  = as.character(meta$plate)[iv],
                    PC1 = sc_v[,1], PC2 = if (npc_v >= 2) sc_v[,2] else NA_real_,
                    sd_flag = sd_v, maha_flag = maha_v, flagged = sd_v | maha_v)
  write_csv(vsn_out, file.path(PARAMS$out_dir, "05_vsn_outlier_flags.csv"))
  coh_v <- droplevels(factor(meta$cohort)[iv])
  pdf(file.path(PARAMS$out_dir, "05_vsn_pca.pdf"), width = 9, height = 8)
  plot(sc_v[,1], sc_v[,2], col = as.integer(coh_v), pch = 19,
       xlab = sprintf("PC1 (%.1f%%)", 100*ve_v[1]), ylab = sprintf("PC2 (%.1f%%)", 100*ve_v[2]),
       main = "VSN PCA by cohort (outlier diagnostic)")
  if (any(vsn_out$flagged))
    text(sc_v[vsn_out$flagged,1], sc_v[vsn_out$flagged,2],
         labels = vsn_out$sample_id[vsn_out$flagged], pos = 3, cex = 0.6, col = "red")
  legend("topright", legend = levels(coh_v), col = seq_along(levels(coh_v)), pch = 19, cex = 0.7)
  dev.off()
  cat(sprintf("Wrote 05_vsn_pca.pdf + 05_vsn_outlier_flags.csv (%d flagged on VSN scale)\n",
              sum(vsn_out$flagged)))
}

# ---- printed recommendation (advisory; you set the PARAMs) ----
plate_pc12 <- if (has_plate) max(r2_tab$R2_plate[1:min(2, npc_d)], na.rm = TRUE) else NA_real_
plate_pc1  <- if (has_plate) r2_tab$R2_plate[1] else NA_real_
cat("\n--- RECOMMENDATION (advisory -- edit PARAMS, then rerun) ---\n")
if (!has_plate) {
  cat("* plate: no usable plate variable -> batch_strategy = 'none'.\n")
} else if (isTRUE(plate_pc1 >= PARAMS$plate_r2_severe)) {
  if (plate_nested || isTRUE(v_pc >= PARAMS$confound_v_warn)) {
    cat(sprintf("* plate drives PC1 (R2=%.2f) AND is confounded with cohort (V=%.2f).\n",
                plate_pc1, v_pc))
    cat("  ComBat and a global plate covariate CANNOT separate plate from cohort\n")
    cat("  here -- either would strip the disease/worker effect. Do NOT correct\n")
    cat("  globally. Use batch_strategy = 'plate_covariate': it adjusts ONLY the\n")
    cat("  within-cohort contrasts where plate is estimable (e.g. exp_in_SSc) and\n")
    cat("  reports the cross-cohort ones as unadjusted. Treat those as confounded\n")
    cat("  -- a stated limitation, not something a model fixes.\n")
  } else {
    cat(sprintf("* plate drives PC1 (R2=%.2f), confounding modest (V=%.2f) -> batch_strategy = 'combat'.\n",
                plate_pc1, v_pc))
  }
} else if (isTRUE(plate_pc12 >= PARAMS$plate_r2_drives)) {
  cat(sprintf("* plate drives a top PC (max R2 PC1/2 = %.2f) -> batch_strategy = 'plate_covariate'.\n",
              plate_pc12))
  if (plate_nested || isTRUE(v_pc >= PARAMS$confound_v_warn))
    cat(sprintf("  but plate is confounded with cohort (V=%.2f): the covariate is dropped\n  on cross-cohort contrasts (reported), kept only where estimable.\n", v_pc))
} else {
  cat(sprintf("* plate: low variance (max R2 PC1/2 = %s) and no batch clustering -> batch_strategy = 'none' (log2 only).\n",
              ifelse(is.na(plate_pc12), "NA", sprintf("%.2f", plate_pc12))))
}
if (isTRUE(abs(hetero_cor) >= PARAMS$hetero_cor_vsn)) {
  dir_txt <- if (hetero_cor < 0)
    "SD rises at LOW abundance (log2 over-stabilizing the low end / pseudocount floor)"
  else
    "SD rises at HIGH abundance (right-opening funnel)"
  cat(sprintf("* mean-variance: non-flat (cor=%.2f) -- %s\n  -> try norm_method = 'vsn', then confirm 05_mean_sd.pdf is flatter post-VSN.\n",
              hetero_cor, dir_txt))
} else
  cat(sprintf("* mean-variance: roughly flat (cor=%.2f) -> log2 fine, VSN not needed.\n", hetero_cor))
cat(sprintf("\nCurrent settings: batch_strategy = '%s', norm_method = '%s'.\n",
            PARAMS$batch_strategy, PARAMS$norm_method))
cat("-----------------------------------------------------------\n")

# =============================================================================
# 6b. NORMALIZATION -- compare methods, apply PARAMS$norm_method.
#     Default "none" = log2 only (Olink is pre-normalized). "vsn" replaces the
#     log2 with glog2. Selection metric for the comparison plot = mean
#     inter-sample correlation, computed on complete cases.
# =============================================================================
pdf(file.path(PARAMS$out_dir, "02_normalization_comparison.pdf"), width = 11, height = 4)
norm_scores <- c()
for (meth in PARAMS$norm_compare) {
  mm <- tryCatch(normalize_matrix(m, meth, raw = mat),
                 error = function(e) { cat(sprintf("  normalization '%s' error: %s\n", meth, conditionMessage(e))); NULL })
  if (is.null(mm)) { cat(sprintf("  normalization '%s' failed, skipped\n", meth)); next }
  mm_cc <- mm[complete.cases(mm), , drop = FALSE]
  cmat  <- cor(mm_cc, use = "pairwise.complete.obs")
  norm_scores[meth] <- mean(cmat[upper.tri(cmat)], na.rm = TRUE)
  par(mfrow = c(1, 3))
  boxplot(mm, las = 2, outline = FALSE, cex.axis = 0.45, main = paste0("Boxplots: ", meth))
  rle <- mm - rowMedians(mm, na.rm = TRUE)
  boxplot(rle, las = 2, outline = FALSE, cex.axis = 0.45, main = paste0("RLE: ", meth)); abline(h = 0, col = "red")
  plot(density(as.vector(mm), na.rm = TRUE), main = paste0("Density: ", meth))
}
par(mfrow = c(1, 1)); dev.off()
cat("\nMean inter-sample correlation per method:\n"); print(round(norm_scores, 4))

norm_method <- if (identical(PARAMS$norm_method, "auto")) {
  best <- names(which.max(norm_scores))
  cat(sprintf("Auto-selected normalization (max inter-sample corr): %s\n", best))
  best
} else {
  if (!PARAMS$norm_method %in% names(norm_scores))
    cat(sprintf("NOTE: requested norm_method '%s' not in comparison scores; applying it anyway.\n",
                PARAMS$norm_method))
  cat(sprintf("Using fixed normalization (PARAMS$norm_method): %s\n", PARAMS$norm_method))
  PARAMS$norm_method
}
m <- normalize_matrix(m, norm_method, raw = mat)
cat(sprintf("Applied normalization: %s%s\n", norm_method,
            if (norm_method == "vsn") " (glog2 -- replaces the log2)" else ""))
cat("Wrote 02_normalization_comparison.pdf\n")

# =============================================================================
# 7. QC: PCA + outlier FLAGGING (on complete-case light impute for PCA only)
#    Post-normalization PCA. (Section 6.5 holds the PRE-normalization diagnostic
#    PCA used for the batch decision.)
# =============================================================================
m_qc <- tryCatch(impute.knn(m, k = PARAMS$knn_k)$data, error = function(e) m)
m_qc <- m_qc[complete.cases(m_qc), , drop = FALSE]

pc <- prcomp(t(m_qc), scale. = TRUE)
ve <- pc$sdev^2 / sum(pc$sdev^2)

npc <- min(PARAMS$n_pcs_outlier, ncol(pc$x))
sc  <- pc$x[, 1:npc, drop = FALSE]
sd_flag <- apply(sc, 1, function(s)
  any(abs(s - colMeans(sc)) > PARAMS$sd_threshold * apply(sc, 2, sd)))
rc <- tryCatch(MASS::cov.rob(sc), error = function(e) list(center = colMeans(sc), cov = cov(sc)))
mdist <- mahalanobis(sc, center = rc$center, cov = rc$cov)
maha_flag <- mdist > qchisq(PARAMS$mahalanobis_q, df = npc)

outliers <- tibble(
  sample_id = colnames(m_qc),
  cohort    = as.character(meta$cohort)[match(colnames(m_qc), meta[[PARAMS$col_sample_id]])],
  plate     = as.character(meta$plate)[match(colnames(m_qc), meta[[PARAMS$col_sample_id]])],
  PC1 = sc[, 1], PC2 = if (npc >= 2) sc[, 2] else NA_real_,
  sd_flag = sd_flag, maha_flag = maha_flag, flagged = sd_flag | maha_flag
)
write_csv(outliers, file.path(PARAMS$out_dir, "03_outlier_flags.csv"))
cat(sprintf("\nFlagged %d potential outliers (SD: %d, Mahalanobis: %d) -> 03_outlier_flags.csv\n",
            sum(outliers$flagged), sum(sd_flag), sum(maha_flag)))

pdf(file.path(PARAMS$out_dir, "04_pca.pdf"), width = 9, height = 8)
pca_col <- droplevels(factor(meta$cohort)[match(colnames(m_qc), meta[[PARAMS$col_sample_id]])])
plot(sc[, 1], sc[, 2], col = as.integer(pca_col), pch = 19,
     xlab = sprintf("PC1 (%.1f%%)", 100 * ve[1]),
     ylab = sprintf("PC2 (%.1f%%)", 100 * ve[2]),
     main = "Olink PCA by cohort (post-normalization)")
if (any(outliers$flagged))
  text(sc[outliers$flagged, 1], sc[outliers$flagged, 2],
       labels = outliers$sample_id[outliers$flagged], pos = 3, cex = 0.6, col = "red")
legend("topright", legend = levels(pca_col), col = seq_along(levels(pca_col)),
       pch = 19, cex = 0.7)
dev.off()
cat("Wrote 04_pca.pdf (inspect, then list IDs in PARAMS$manual_outliers)\n")

# ---- optional automatic / manual outlier removal ----
if (PARAMS$remove_outliers && any(outliers$flagged)) {
  drop <- outliers$sample_id[outliers$flagged]
  keepm <- !(meta[[PARAMS$col_sample_id]] %in% drop)
  m <- m[, keepm, drop = FALSE]; meta <- meta[keepm, , drop = FALSE]
  cat(sprintf("Removed %d PCA-flagged outliers\n", length(drop)))
}
if (length(PARAMS$manual_outliers) > 0) {
  not_found <- setdiff(PARAMS$manual_outliers, meta[[PARAMS$col_sample_id]])
  if (length(not_found))
    warning("manual_outliers not found (ignored): ", paste(not_found, collapse = ", "))
  dropm <- meta[[PARAMS$col_sample_id]] %in% PARAMS$manual_outliers
  if (any(dropm)) {
    cat(sprintf("Manually removing %d sample(s): %s\n",
                sum(dropm), paste(meta[[PARAMS$col_sample_id]][dropm], collapse = ", ")))
    m <- m[, !dropm, drop = FALSE]; meta <- meta[!dropm, , drop = FALSE]
  }
}
meta$plate <- droplevels(meta$plate)

# =============================================================================
# 8. kNN IMPUTATION for the model matrix (light; Olink missingness is low)
# =============================================================================
if (any(is.na(m))) {
  imp <- impute.knn(m, k = PARAMS$knn_k)
  m_imp <- imp$data
} else m_imp <- m
stopifnot(identical(colnames(m_imp), meta[[PARAMS$col_sample_id]]))
key <- meta   # name parity with proteomics downstream code

# =============================================================================
# 8b. PLATE / BATCH CORRECTION via ComBat -- only if batch_strategy == "combat".
#     Applied to the imputed matrix BEFORE limma, biology protected by
#     mod = cohort_specific + base covariates. AUTO-REFUSED when every plate
#     maps to a single cohort_specific group (perfect confounding), because
#     ComBat would then remove the disease/worker effect itself. After ComBat,
#     plate is NOT added to the design (it is gone from the data).
# =============================================================================
plate_vec <- droplevels(factor(key$plate))
if (identical(PARAMS$batch_strategy, "combat")) {
  if (nlevels(plate_vec) < 2) {
    cat("batch_strategy = 'combat' but < 2 plate levels present; skipping ComBat.\n")
  } else {
    per_plate_grps <- tapply(as.character(key$cohort_specific), plate_vec,
                             function(z) length(unique(z[!is.na(z)])))
    small_plates <- names(which(table(plate_vec) < 2))
    if (all(per_plate_grps <= 1, na.rm = TRUE)) {
      cat("REFUSING ComBat: every plate maps to a single cohort_specific group\n",
          "(plate nested in cohort). ComBat would regress out the biological\n",
          "effect. No correction applied. Use batch_strategy = 'plate_covariate'\n",
          "for the within-cohort contrasts instead.\n", sep = "")
    } else if (!requireNamespace("sva", quietly = TRUE)) {
      cat("sva not installed (BiocManager::install('sva')); skipping ComBat.\n")
    } else if (length(small_plates)) {
      cat(sprintf("REFUSING ComBat: plate(s) with a single sample (%s); ComBat needs >=2 per batch.\n",
                  paste(small_plates, collapse = ", ")))
    } else {
      mod_dat <- key %>%
        mutate(cohort_specific = factor(cohort_specific), age = as.numeric(age))
      mod_combat <- model.matrix(~ cohort_specific + age + sex + current_smoker, data = mod_dat)
      # guard: mod must not be collinear with batch (partial confounding is ok,
      # perfect is not). If rank(cbind(mod, batch dummies)) == rank(mod), batch
      # is fully explained by biology -> ComBat is pointless/harmful.
      batch_dm <- model.matrix(~ plate_vec)[, -1, drop = FALSE]
      if (qr(cbind(mod_combat, batch_dm))$rank <= qr(mod_combat)$rank) {
        cat("REFUSING ComBat: plate is fully explained by the biological model\n",
            "(perfect confounding). No correction applied.\n", sep = "")
      } else {
        m_imp <- tryCatch({
          cc <- sva::ComBat(dat = m_imp, batch = plate_vec, mod = mod_combat,
                            par.prior = TRUE, prior.plots = FALSE)
          cat(sprintf("ComBat applied across %d plates, biology preserved via mod.\n",
                      nlevels(plate_vec)))
          cc
        }, error = function(e) {
          cat(sprintf("ComBat FAILED (%s); likely residual plate/cohort confounding. Matrix left uncorrected.\n",
                      conditionMessage(e))); m_imp })
      }
    }
  }
}

# ---- decide whether plate enters the limma design (plate_covariate path) ----
use_plate_cov <- identical(PARAMS$batch_strategy, "plate_covariate") &&
  nlevels(droplevels(factor(key$plate))) > 1
if (identical(PARAMS$batch_strategy, "plate_covariate") && !use_plate_cov)
  cat("batch_strategy = 'plate_covariate' but < 2 plate levels present; plate not added.\n")

# =============================================================================
# 9. DIFFERENTIAL ANALYSIS -- Track 2 per agent, three axes each
#    worker_exp_vs_CTRL, SSc_unexp_vs_CTRL, exp_in_SSc
#    Groups: per agent, agent-specific at-risk vs GLOBAL unexposed reference.
#    Covariates: age + sex + current_smoker, plus plate when
#    batch_strategy = "plate_covariate" AND plate is estimable in the contrast
#    (rank-guarded; where plate is aliased with the groups it is dropped and the
#    contrast is reported as plate-unadjusted).
# =============================================================================
is_ssc  <- key$cohort_specific == PARAMS$val_patient
is_wrk  <- key$cohort_specific == PARAMS$val_worker
is_ctrl <- key$cohort_specific == PARAMS$val_control

t2_covars <- PARAMS$covariates
if (use_plate_cov) t2_covars <- c(t2_covars, "plate")
ming      <- PARAMS$t2_min_group_n

fit_pair <- function(mm, kk, grp, gA, gB, covs, label = "") {
  plate_requested <- "plate" %in% covs
  sel <- grp %in% c(gA, gB)
  if (sum(grp[sel] == gA) < ming || sum(grp[sel] == gB) < ming) {
    cat(sprintf("  [%s] %s vs %s: too few (<%d), skipped\n", label, gA, gB, ming)); return(NULL)
  }
  kd <- droplevels(kk[sel, ]); kd$grp <- factor(as.character(grp[sel]), levels = c(gB, gA))
  # plate confounding check: does ANY single plate contain BOTH contrast groups?
  # If none does, plate is NESTED in the group split and CANNOT be adjusted for
  # -- the group effect is inseparable from batch. A pure rank check does NOT
  # catch this: nesting is only rank-deficient by one column, so drop_aliased
  # keeps both grp terms and the contrast looks "estimable" while being an
  # arbitrary reference-plate difference. So we test spanning directly, drop
  # plate when nested (fit the naive model rather than burn df on a confounded
  # term), and flag it.
  plate_status <- NA_character_
  if (plate_requested) {
    kd$plate <- droplevels(factor(kd$plate))
    pg_tab <- table(kd$plate, kd$grp)
    n_span <- sum(rowSums(pg_tab > 0) >= 2)   # plates holding BOTH groups
    if (n_span == 0) { covs <- setdiff(covs, "plate"); plate_status <- "confounded" }
    else plate_status <- paste0("adjusted:", n_span)
  }
  # keep only covariates that are present and non-constant in this subset
  covs <- covs[sapply(covs, function(c)
    c %in% colnames(kd) && length(unique(kd[[c]][!is.na(kd[[c]])])) > 1)]
  des <- model.matrix(as.formula(paste("~", paste(c("0","grp",covs), collapse = " + "))), data = kd)
  colnames(des) <- make.names(colnames(des))
  cA <- paste0("grp", make.names(gA)); cB <- paste0("grp", make.names(gB))
  des <- drop_aliased(des, paste0("[", label, ":", gA, "_vs_", gB, "]"), protect = c(cA, cB))
  if (plate_requested) {
    if (identical(plate_status, "confounded")) {
      cat("    plate covariate: CONFOUNDED -- plate nested within contrast groups\n",
          "      (no single plate holds both); fitted WITHOUT plate. logFC confounded\n",
          "      with batch, NOT plate-adjusted. Report as a limitation.\n", sep = "")
    } else {
      plate_kept <- any(grepl("^plate", colnames(des)))
      n_span <- as.integer(sub("adjusted:", "", plate_status))
      if (plate_kept)
        cat(sprintf("    plate covariate: adjusted (%d plate(s) span both groups)\n", n_span))
      else
        cat("    plate covariate: spanning plates exist but no plate term survived rank guard; UNADJUSTED.\n")
    }
  }
  keptc <- as.integer(rownames(des))
  md <- mm[, sel, drop = FALSE][, keptc, drop = FALSE]
  if (!(cA %in% colnames(des) && cB %in% colnames(des)) || ncol(md) != nrow(des)) {
    cat(sprintf("  [%s] %s vs %s: not estimable, skipped\n", label, gA, gB)); return(NULL)
  }
  con <- makeContrasts(contrasts = paste(cA, "-", cB), levels = des)
  tt <- topTable(eBayes(contrasts.fit(lmFit(md, des), con)),
                 coef = 1, number = Inf, adjust.method = "BH")
  cat(sprintf("  [%s] %s vs %s: %d samples (%d/%d) | %d FDR<%.2f | %d nominal<%.2f\n",
              label, gA, gB, sum(sel), sum(grp[sel] == gA), sum(grp[sel] == gB),
              sum(tt$adj.P.Val < PARAMS$fdr_threshold, na.rm = TRUE), PARAMS$fdr_threshold,
              sum(tt$P.Value  < PARAMS$nominal_p,   na.rm = TRUE), PARAMS$nominal_p))
  tt
}

res_by_agent <- list()
for (ag in PARAMS$exposure_agents) {
  if (!ag %in% colnames(key)) { cat(sprintf("\n[%s] column absent, skipped\n", ag)); next }
  cat(sprintf("\n=== Track 2 agent: %s ===\n", ag))
  v <- parse_decimal_comma_strict(key[[ag]]); v[is.na(v)] <- 0
  
  # agent-specific bands; unexposed reference is GLOBAL (below floor on all agents)
  grp <- factor(dplyr::case_when(
    is_ctrl                              ~ "CTRL",
    is_ssc  & v >= cut                   ~ "SSc_atrisk",
    is_ssc  & v >= flo                   ~ "SSc_low",
    is_ssc  & key$glob_unexp             ~ "SSc_unexp",
    is_wrk  & v >= cut                   ~ "worker_atrisk",
    is_wrk  & v >= flo                   ~ "worker_low",
    is_wrk  & key$glob_unexp             ~ "worker_unexp",
    TRUE                                 ~ NA_character_   # exposed to OTHER agents only
  ), levels = c("CTRL","worker_unexp","worker_low","worker_atrisk",
                "SSc_unexp","SSc_low","SSc_atrisk"))
  cat("group sizes:\n"); print(table(grp, useNA = "ifany"))
  
  outdir <- file.path(PARAMS$out_dir, paste0("stage2_", ag))
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  
  # three requested axes
  pair_defs <- list(
    worker_exp_vs_CTRL = c("worker_atrisk", "CTRL"),       # exposed workers vs control
    SSc_unexp_vs_CTRL  = c("SSc_unexp",     "CTRL"),       # disease without exposure
    exp_in_SSc         = c("SSc_atrisk",    "SSc_unexp")   # exposure within disease
  )
  
  res_t2 <- list()
  for (nm in names(pair_defs)) {
    r <- tryCatch(fit_pair(m_imp, key, grp, pair_defs[[nm]][1], pair_defs[[nm]][2],
                           t2_covars, label = ag),
                  error = function(e) { cat(sprintf("  %s: error (%s)\n", nm, conditionMessage(e))); NULL })
    if (!is.null(r)) res_t2[[nm]] <- r
  }
  res_by_agent[[ag]] <- res_t2
  
  # write limma tables + significant lists (gene column = cytokine symbol)
  for (cn in names(res_t2)) {
    d <- res_t2[[cn]] %>% rownames_to_column("PG.ProteinGroups")
    d$gene <- d$PG.ProteinGroups   # Olink IDs ARE gene symbols
    write_csv(d, file.path(outdir, paste0("limma_", cn, ".csv")))
    sigp <- d$PG.ProteinGroups[d$adj.P.Val < PARAMS$fdr_threshold]
    if (length(sigp) >= 1)
      write_csv(d[d$PG.ProteinGroups %in% sigp, , drop = FALSE],
                file.path(outdir, paste0("sig_", cn, ".csv")))
  }
  cat(sprintf("  wrote limma tables to %s\n", outdir))
}

# =============================================================================
# 10. VOLCANO PLOTS (two-tier FDR + nominal) per contrast
# =============================================================================
volcano_plot <- function(tt, title, fdr_thr = PARAMS$fdr_threshold,
                         nominal_p = PARAMS$nominal_p, fc_guide = PARAMS$fc_guide,
                         label_top = PARAMS$volcano_label_top) {
  d <- tibble(label = rownames(tt), logFC = tt$logFC, P = tt$P.Value,
              q = tt$adj.P.Val, neglogP = -log10(tt$P.Value))
  up <- d$logFC > 0
  d$tier <- dplyr::case_when(
    d$q < fdr_thr &  up ~ "FDR up",   d$q < fdr_thr & !up ~ "FDR down",
    d$P < nominal_p &  up ~ "nominal up", d$P < nominal_p & !up ~ "nominal down",
    TRUE ~ "NS")
  pal <- c("FDR up"="#c0392b","FDR down"="#2471a3","nominal up"="#e8a5a0",
           "nominal down"="#a9cce3","NS"="grey80")
  n_fdr <- sum(d$q < fdr_thr, na.rm = TRUE)
  n_nom <- sum(d$P < nominal_p & d$q >= fdr_thr, na.rm = TRUE)
  fdr_line <- if (any(d$q < fdr_thr)) max(d$P[d$q < fdr_thr], na.rm = TRUE) else NA_real_
  lab_d <- d[order(d$P), ][seq_len(min(label_top, nrow(d))), ]
  ggplot(d, aes(logFC, neglogP, color = tier)) +
    geom_point(size = 2, alpha = 0.85) +
    scale_color_manual(values = pal, name = NULL,
                       breaks = c("FDR up","FDR down","nominal up","nominal down","NS")) +
    { if (!is.na(fdr_line)) geom_hline(yintercept = -log10(fdr_line), color = "grey40") } +
    geom_hline(yintercept = -log10(nominal_p), linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = c(-fc_guide, fc_guide), linetype = "dotted", color = "grey70") +
    ggrepel::geom_text_repel(data = lab_d, aes(label = label), size = 3,
                             max.overlaps = 20, show.legend = FALSE, color = "black") +
    labs(title = title,
         subtitle = sprintf("%d FDR-sig (q<%.2f) | %d nominal-only (p<%.2f)",
                            n_fdr, fdr_thr, n_nom, nominal_p),
         x = "log2 fold change", y = "-log10(raw p)") +
    theme_bw() + theme(legend.position = "right")
}

for (ag in names(res_by_agent)) {
  outdir <- file.path(PARAMS$out_dir, paste0("stage2_", ag))
  for (cn in names(res_by_agent[[ag]])) {
    p <- volcano_plot(res_by_agent[[ag]][[cn]], title = paste(ag, cn))
    ggsave(file.path(outdir, paste0("volcano_", cn, ".pdf")), p, width = 8, height = 6.5)
  }
}
cat("\nWrote volcano plots per contrast\n")

# =============================================================================
# 11. BIPLOT per agent (x = worker logFC, y = disease logFC, category by nominal p)
#     Matches the proteomics biplot schema so set-building reads it unchanged.
#     "exposure-only (SSc)" (orange) = sig in exp_in_SSc, NOT worker, NOT disease.
# =============================================================================
biplot_olink <- function(A, D, W, tag, title) {   # A=exp_in_SSc, D=disease, W=worker
  if (is.null(A) || is.null(D) || is.null(W)) {
    cat(sprintf("biplot[%s]: missing contrast, skipped\n", tag)); return(invisible()) }
  np <- PARAMS$nominal_p
  k3 <- Reduce(intersect, list(rownames(A), rownames(D), rownames(W)))
  if (length(k3) < 3) { cat(sprintf("biplot[%s]: too few shared cytokines\n", tag)); return(invisible()) }
  df <- tibble(pg = k3, gene = k3,
               lf_exp = A[k3,"logFC"], p_exp = A[k3,"P.Value"],
               lf_dis = D[k3,"logFC"], p_dis = D[k3,"P.Value"],
               lf_wrk = W[k3,"logFC"], p_wrk = W[k3,"P.Value"]) %>%
    mutate(category = dplyr::case_when(
      p_exp < np & p_dis < np & p_wrk < np   ~ "disease+worker+exposure",
      p_exp < np & p_dis >= np & p_wrk >= np ~ "exposure-only (SSc)",
      p_exp < np & p_dis < np                ~ "disease+exposure",
      p_dis < np & p_wrk < np & p_exp >= np  ~ "disease+worker",
      p_dis < np & p_exp >= np & p_wrk >= np ~ "disease-only",
      p_wrk < np & p_exp >= np & p_dis >= np ~ "worker-exposure-only",
      TRUE                                   ~ "ns"))
  # carry per-axis FDR too (used by set-building FDR flags)
  adjcol <- function(M) if ("adj.P.Val" %in% colnames(M)) M[k3,"adj.P.Val"] else p.adjust(M[k3,"P.Value"],"BH")
  df <- df %>% mutate(FDR_exp = adjcol(A), FDR_dis = adjcol(D), FDR_wrk = adjcol(W))
  pal <- c("disease+worker+exposure"="#000000","exposure-only (SSc)"="#e67e22",
           "disease-only"="#8e44ad","disease+exposure"="#c0392b",
           "worker-exposure-only"="#27ae60","disease+worker"="#d4a017","ns"="grey85")
  lab_d <- df %>% filter(category != "ns")   # few enough cytokines to label all
  p2d <- ggplot(df, aes(lf_wrk, lf_dis, color = category)) +
    geom_hline(yintercept = 0, color = "grey70") + geom_vline(xintercept = 0, color = "grey70") +
    geom_abline(slope = 1, intercept = 0, linetype = 3, color = "grey60") +
    geom_point(size = 2.4, alpha = 0.8) +
    ggrepel::geom_text_repel(data = lab_d, aes(label = gene), size = 2.8,
                             max.overlaps = 30, show.legend = FALSE, color = "black") +
    scale_color_manual(values = pal, name = NULL) +
    labs(title = title, subtitle = "category by nominal p (p<0.05 on each axis)",
         x = "log2 FC worker (exposed workers vs CTRL)",
         y = "log2 FC disease (SSc_unexp vs CTRL)") + theme_bw()
  ggsave(file.path(PARAMS$out_dir, paste0("biplot_", tag, ".pdf")), p2d, width = 9, height = 7)
  write_csv(df, file.path(PARAMS$out_dir, paste0("biplot_", tag, ".csv")))
  df %>% filter(category == "exposure-only (SSc)") %>%
    write_csv(file.path(PARAMS$out_dir, paste0("biplot_", tag, "_interaction_exclusive.csv")))
  
  # ---- 3D interactive (x=worker, y=disease, z=exposure), FDR-split traces ----
  # FDR_sig flag: passes FDR<0.05 on the axis (or axes) that define the category.
  if (requireNamespace("plotly", quietly = TRUE) &&
      requireNamespace("htmlwidgets", quietly = TRUE)) {
    df3 <- df %>% mutate(
      FDR_sig = dplyr::case_when(
        category == "exposure-only (SSc)"     ~ FDR_exp < 0.05,
        category == "disease-only"            ~ FDR_dis < 0.05,
        category == "worker-exposure-only"    ~ FDR_wrk < 0.05,
        category == "disease+exposure"        ~ (FDR_exp < 0.05 | FDR_dis < 0.05),
        category == "disease+worker"          ~ (FDR_dis < 0.05 | FDR_wrk < 0.05),
        category == "disease+worker+exposure" ~ (FDR_exp < 0.05 | FDR_dis < 0.05 | FDR_wrk < 0.05),
        TRUE                                  ~ FALSE),
      FDR_sig = tidyr::replace_na(FDR_sig, FALSE))
    cat_levels <- c("disease+worker+exposure","exposure-only (SSc)","disease+exposure",
                    "disease+worker","disease-only","worker-exposure-only","ns")
    df3$category <- factor(df3$category, levels = cat_levels)
    pal_dark <- c("disease+worker+exposure"="#000000","exposure-only (SSc)"="#a04000",
                  "disease-only"="#5b2c6f","disease+exposure"="#7b241c",
                  "worker-exposure-only"="#145a32","disease+worker"="#9c7a10","ns"="#8c8c8c")
    fig <- plotly::plot_ly()
    for (ci in levels(df3$category)) {
      d_nom <- subset(df3, category == ci & !FDR_sig)
      d_fdr <- subset(df3, category == ci &  FDR_sig)
      if (nrow(d_nom) > 0)
        fig <- plotly::add_trace(fig, data = d_nom, x = ~lf_wrk, y = ~lf_dis, z = ~lf_exp,
                                 type = "scatter3d", mode = "markers", name = ci, legendgroup = ci,
                                 visible = if (ci == "ns") "legendonly" else TRUE,
                                 marker = list(size = 4, opacity = 0.75, color = pal[ci]), text = ~gene,
                                 hovertemplate = paste0("<b>%{text}</b><br>", ci,
                                                        "<br>nominal only<br>worker FC: %{x:.2f}<br>disease FC: %{y:.2f}<br>exposure FC: %{z:.2f}<extra></extra>"))
      if (nrow(d_fdr) > 0)
        fig <- plotly::add_trace(fig, data = d_fdr, x = ~lf_wrk, y = ~lf_dis, z = ~lf_exp,
                                 type = "scatter3d", mode = "markers", showlegend = (nrow(d_nom) == 0),
                                 name = ci, legendgroup = ci,
                                 visible = if (ci == "ns") "legendonly" else TRUE,
                                 marker = list(size = 7, opacity = 1, color = pal_dark[ci],
                                               line = list(color = "black", width = 1)), text = ~gene,
                                 hovertemplate = paste0("<b>%{text}</b><br>", ci,
                                                        "<br>FDR significant<br>worker FC: %{x:.2f}<br>disease FC: %{y:.2f}<br>exposure FC: %{z:.2f}<extra></extra>"))
    }
    fig <- plotly::layout(fig, title = title,
                          legend = list(groupclick = "togglegroup"),
                          scene = list(xaxis = list(title = "worker (exposed vs CTRL)"),
                                       yaxis = list(title = "disease (SSc_unexp vs CTRL)"),
                                       zaxis = list(title = "exposure (SSc exp vs SSc unexp)")))
    htmlwidgets::saveWidget(fig, file.path(normalizePath(PARAMS$out_dir),
                                           paste0("biplot_", tag, "_3D.html")), selfcontained = FALSE)
    cat(sprintf("biplot[%s]: wrote 3D html\n", tag))
  } else {
    cat(sprintf("biplot[%s]: plotly/htmlwidgets not installed -> 3D skipped\n", tag))
  }
  
  cat(sprintf("biplot[%s]: %d shared cytokines, %d exposure-only (SSc)\n",
              tag, nrow(df), sum(df$category == "exposure-only (SSc)")))
}

tag_for <- c(crystalline_silica = "silica", solvents = "solvent")
for (ag in names(res_by_agent)) {
  r <- res_by_agent[[ag]]
  biplot_olink(r[["exp_in_SSc"]], r[["SSc_unexp_vs_CTRL"]], r[["worker_exp_vs_CTRL"]],
               tag = tag_for[[ag]] %||% ag,
               title = sprintf("Olink: cytokine overlap across disease / worker / exposure (%s)",
                               tag_for[[ag]] %||% ag))
}

# =============================================================================
# 12. SET BUILDING (Set A / Set B), schema matching build_analysis_sets.R output
#     Set A = mediator categories UNION worker-only passing worker FDR<0.05.
#     Set B = disease-only AND disease FDR<0.05.
#     Written per agent to olink_sets_output/<agent>/ so the downstream
#     STRING / figure scripts can read them directly if you want networks later.
# =============================================================================
FDR_A <- 0.05; FDR_B <- 0.05
MEDIATOR_CATEGORIES <- c("disease+worker","disease+exposure","disease+worker+exposure")
for (ag in names(res_by_agent)) {
  tag <- tag_for[[ag]] %||% ag
  bp_path <- file.path(PARAMS$out_dir, paste0("biplot_", tag, ".csv"))
  if (!file.exists(bp_path)) next
  bp <- read_csv(bp_path, show_col_types = FALSE)
  bp$worker_FDR  <- bp$FDR_wrk
  bp$disease_FDR <- bp$FDR_dis
  bp$exposure_FDR <- bp$FDR_exp
  bp$worker_logFC <- bp$lf_wrk; bp$disease_logFC <- bp$lf_dis; bp$exposure_logFC <- bp$lf_exp
  bp$worker_FDR_pass  <- !is.na(bp$worker_FDR)  & bp$worker_FDR  < FDR_A
  bp$disease_FDR_pass <- !is.na(bp$disease_FDR) & bp$disease_FDR < FDR_B
  bp$is_mediator     <- bp$category %in% MEDIATOR_CATEGORIES
  bp$is_worker_only  <- bp$category == "worker-exposure-only"
  bp$is_disease_only <- bp$category == "disease-only"
  bp$in_setA <- bp$is_mediator | (bp$is_worker_only & bp$worker_FDR_pass)
  bp$in_setB <- bp$is_disease_only & bp$disease_FDR_pass
  bp$full_name <- bp$gene
  
  out_dir <- file.path("results/olink_sets", tag)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write_csv(bp, file.path(out_dir, "assembled_full.csv"))
  write_csv(bp[bp$in_setA, , drop = FALSE],
            file.path(out_dir, paste0("setA_mediator_plus_workeronly_", tag, ".csv")))
  write_csv(bp[bp$in_setB, , drop = FALSE],
            file.path(out_dir, paste0("setB_disease_only_", tag, ".csv")))
  cat(sprintf("sets[%s]: Set A = %d (mediator %d, worker-only %d), Set B = %d\n",
              tag, sum(bp$in_setA), sum(bp$is_mediator),
              sum(bp$is_worker_only & bp$worker_FDR_pass), sum(bp$in_setB)))
}

# =============================================================================
# 13. EXPORT bundle
# =============================================================================
saveRDS(list(PARAMS = PARAMS, key = key, m = m, m_imp = m_imp,
             res_by_agent = res_by_agent, outliers = outliers,
             norm_method = norm_method, norm_scores = norm_scores,
             batch_strategy = PARAMS$batch_strategy,
             pc_r2_table = r2_tab, hetero_cor = hetero_cor,
             plate_cohort_cramers_v = v_pc, plate_nested_in_cohort = plate_nested,
             olink_targets_found = found$symbol),
        file.path(PARAMS$out_dir, "olink_stage1_objects.rds"))
cat("\nDone. Tables + biplots + sets + olink_stage1_objects.rds in",
    PARAMS$out_dir, "\n")
cat("NOTE: no fgsea/ORA/pathway-shift -- 45 cytokines cannot support gene-set\n",
    "enrichment, and the panel is a curated inflammation set (circular). Set A/B\n",
    "CSVs are written for STRING networks if you want PPI later.\n", sep = "")

# =============================================================================
# 14. DEMOGRAPHICS TABLE -- N + covariate means per subject category
#     Categories built from the COHORT column, with SSc split into exposed /
#     unexposed by the exposure flags (exposed = at-risk >=0.5 on ANY agent;
#     unexposed = below floor on ALL agents). Table is built on the SAME analysed
#     subjects (post cohort-exclusion, covariate-drop, missingness, outliers),
#     so it describes exactly who entered the models. Means are over non-missing
#     values; counts of non-missing (n_*) are reported so means are read in
#     context. sex summarised as % of a reference level (default "M").
# =============================================================================
{
  sex_ref <- "M"   # sex summarised as % of this level
  
  cohort_u <- toupper(trimws(as.character(key$cohort)))
  
  expo_tab <- sapply(agents_present, function(cc) {
    v <- parse_decimal_comma_strict(key[[cc]]); v[is.na(v)] <- 0; v
  })
  if (is.null(dim(expo_tab)))
    expo_tab <- matrix(expo_tab, ncol = length(agents_present),
                       dimnames = list(NULL, agents_present))
  atrisk_any <- rowSums(expo_tab >= PARAMS$at_risk_cutoff) > 0
  glob_unexp <- rowSums(expo_tab >= PARAMS$exposure_floor) == 0
  
  category <- dplyr::case_when(
    key$cohort_specific == PARAMS$val_patient & atrisk_any  ~ "SSc exposed",
    key$cohort_specific == PARAMS$val_patient & glob_unexp  ~ "SSc unexposed",
    key$cohort_specific == PARAMS$val_patient               ~ "SSc (low/other-agent)",
    cohort_u == "MINER"     ~ "Miners",
    cohort_u == "PORCELAIN" ~ "Porcelain workers",
    cohort_u == "WDS"       ~ "WDS",
    cohort_u == "WDS_CTRL"  ~ "WDS controls",
    cohort_u == "ROM_CTRL"  ~ "Romanian controls",
    cohort_u == "CTRL"      ~ "Controls",
    key$cohort_specific == PARAMS$val_worker  ~ paste0("Worker: ", str_to_title(cohort_u)),
    key$cohort_specific == PARAMS$val_control ~ paste0("Control: ", str_to_title(cohort_u)),
    TRUE ~ paste0("Other: ", str_to_title(cohort_u))
  )
  
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  
  demo_tbl <- tibble(category = category,
                     age = if ("age" %in% colnames(key)) num(key$age) else NA_real_,
                     bmi = if ("bmi" %in% colnames(key)) num(key$bmi) else NA_real_,
                     sex = toupper(trimws(as.character(key$sex))),
                     smk = toupper(trimws(as.character(key$current_smoker)))) %>%
    group_by(category) %>%
    summarise(
      N                 = dplyr::n(),
      age_mean          = round(mean(age, na.rm = TRUE), 1),
      age_sd            = round(sd(age,   na.rm = TRUE), 1),
      n_age             = sum(!is.na(age)),
      sex_ref_level     = sex_ref,
      pct_sex_ref       = round(100 * mean(sex == sex_ref, na.rm = TRUE), 1),
      n_sex             = sum(!is.na(sex) & sex != ""),
      pct_current_smoker = round(100 * mean(smk == "Y", na.rm = TRUE), 1),
      n_smoker          = sum(!is.na(smk) & smk != ""),
      bmi_mean          = round(mean(bmi, na.rm = TRUE), 1),
      n_bmi             = sum(!is.na(bmi)),
      .groups = "drop"
    ) %>%
    arrange(desc(N))
  
  if (!"bmi" %in% PARAMS$covariates && all(is.na(demo_tbl$bmi_mean)))
    demo_tbl <- demo_tbl %>% dplyr::select(-bmi_mean, -n_bmi)
  
  write_csv(demo_tbl, file.path(PARAMS$out_dir, "demographics_by_category.csv"))
  cat("\n=== DEMOGRAPHICS BY CATEGORY (analysed subjects) ===\n")
  print(as.data.frame(demo_tbl), row.names = FALSE)
  cat(sprintf("\nTotal analysed subjects: %d\n", sum(demo_tbl$N)))
  
  requested <- c("Miners","Porcelain workers","WDS","Romanian controls",
                 "WDS controls","Controls","SSc unexposed","SSc exposed")
  absent <- setdiff(requested, demo_tbl$category)
  if (length(absent))
    cat(sprintf("Requested categories not present in the analysed data: %s\n",
                paste(absent, collapse = ", ")))
  cat("Wrote demographics_by_category.csv\n")
}