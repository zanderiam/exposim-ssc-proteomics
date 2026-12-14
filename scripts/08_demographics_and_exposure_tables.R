# =============================================================================
# 08  STAGE 1 - demographics table + exposure-classification table
# -----------------------------------------------------------------------------
# Manuscript: 2.1 / 3.1 (cohort structure and exposure classification).
# Inputs    : in-memory key (+ roster_full) from the stage-1 session.
# Outputs   : results/proteomics/demographics_by_category.csv,
#             results/proteomics/exposure_classification_table.csv
# Run       : last script of the stage-1 session (after 01-07).
# =============================================================================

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
  # proteomics has PARAMS$exposure_cols (no all_exposure_cols / agents_present)
  agents_present <- intersect(PARAMS$exposure_cols, colnames(key))
  if (length(agents_present) == 0)
    warning("No exposure columns found in key; SSc exposed/unexposed split will be unreliable.")
  
  expo_tab <- sapply(agents_present, function(cc) {
    v <- parse_decimal_comma_strict(key[[cc]]); v[is.na(v)] <- 0; v
  })
  if (is.null(dim(expo_tab)))
    expo_tab <- matrix(expo_tab, ncol = length(agents_present),
                       dimnames = list(NULL, agents_present))
  atrisk_any <- rowSums(expo_tab >= PARAMS$at_risk_cutoff) > 0
  glob_unexp <- rowSums(expo_tab >= PARAMS$exposure_floor) == 0
  
  # group-first classification: decide Patient/Worker/Control, THEN label the
  # subcohort. Unlike the Olink data, this script already relabels WDS controls
  # to cohort "Wds_Ctrl" upstream (section 4, via the WDS canonical-ID tag), so
  # the cohort column DOES carry the WDS-control label and is used directly:
  # among controls, cohort containing "WDS" marks a WDS control, "ROM" a Romanian
  # control, the rest normal controls. Worker WDS is also cohort-matched; a
  # Wds_Ctrl subject is cohort_specific==CONTROL so it never enters the worker
  # branch. Patients are two groups (exposed = any dose above floor, low +
  # at-risk; vs globally unexposed).
  is_ctrl_d <- key$cohort_specific == PARAMS$val_control | grepl("CTRL|CONTROL", cohort_u)
  is_pat_d  <- key$cohort_specific == PARAMS$val_patient & !is_ctrl_d
  is_wrk_d  <- key$cohort_specific == PARAMS$val_worker  & !is_ctrl_d
  category <- dplyr::case_when(
    is_pat_d & glob_unexp ~ "SSc unexposed",
    is_pat_d              ~ "SSc exposed",   # low folded into exposed, not separated
    is_wrk_d & cohort_u == "MINER"      ~ "Miners",
    is_wrk_d & cohort_u == "PORCELAIN"  ~ "Porcelain workers",
    is_wrk_d & grepl("WDS", cohort_u)   ~ "WDS workers",
    is_wrk_d                            ~ paste0("Worker: ", str_to_title(cohort_u)),
    is_ctrl_d & grepl("WDS", cohort_u)  ~ "WDS controls",     # cohort "Wds_Ctrl" (relabelled upstream)
    is_ctrl_d & grepl("ROM", cohort_u)  ~ "Romanian controls",
    is_ctrl_d                           ~ "Controls",
    TRUE ~ paste0("Other: ", str_to_title(cohort_u))
  )
  # diagnostic: raw cohort label -> category, so the control split is traceable
  # to the data rather than guessed at.
  cat("\nRaw cohort label -> demographics category (with n):\n")
  map_chk <- as.data.frame(table(cohort_label = cohort_u, category = category))
  map_chk <- map_chk[map_chk$Freq > 0, ]
  print(map_chk[order(map_chk$category), ], row.names = FALSE)
  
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
  
  requested <- c("SSc exposed","SSc unexposed","Miners","Porcelain workers",
                 "WDS workers","WDS controls","Romanian controls","Controls")
  absent <- setdiff(requested, demo_tbl$category)
  if (length(absent))
    cat(sprintf("Requested categories not present in the analysed data: %s\n",
                paste(absent, collapse = ", ")))
  cat("Wrote demographics_by_category.csv\n")
}

# =============================================================================
# 15. EXPOSURE CLASSIFICATION TABLE (per cohort / subcohort)
#     Reproduces the proteomics Table X (Total | bands | N dropped per subcohort):
#       Total | Unexposed | Min/At risk global | Min/At risk silica |
#       Min/At risk solvent | N dropped
#     Total and N dropped come from roster_full (every subject that entered the
#     pipeline after the cohort exclusion, before QC drops); the band columns are
#     counted over the ANALYSED subjects only (those surviving into key), so each
#     analysed row partitions as Unexposed + Min-global + At-global, matching the
#     proteomics layout. Min risk = [0.1, 0.5), at risk = >= 0.5. Workers are
#     scored on ONE designated agent (miners and porcelain = silica, WDS =
#     solvent), so their global column equals that agent and the other agent
#     column is blank. Patients use all JEM agents for the global column and both
#     silica and solvent columns; a co-exposed patient is counted in both agent
#     columns but once in the global column. Controls are unexposed. Zeros blank.
# =============================================================================
{
  flo <- PARAMS$exposure_floor; cut <- PARAMS$at_risk_cutoff
  if (!exists("roster_full")) {   # e.g. if this tail is run after an RDS reload
    warning("roster_full not in scope; using key as the roster, so Total = analysed and N dropped = 0.")
    roster_full <- key
  }
  ragents <- intersect(PARAMS$exposure_cols, colnames(roster_full))
  dose <- sapply(ragents, function(cc) {
    v <- parse_decimal_comma_strict(roster_full[[cc]]); v[is.na(v)] <- 0; v })
  if (is.null(dim(dose)))
    dose <- matrix(dose, ncol = length(ragents), dimnames = list(NULL, ragents))
  
  # bands: min risk = [0.1, 0.5), at risk = >= 0.5 (per agent).
  sil <- if ("crystalline_silica" %in% colnames(dose)) dose[, "crystalline_silica"] else rep(0, nrow(dose))
  sol <- if ("solvents"           %in% colnames(dose)) dose[, "solvents"]           else rep(0, nrow(dose))
  all_risk <- rowSums(dose >= cut) > 0
  all_low  <- rowSums(dose >= flo) > 0
  
  cs <- toupper(trimws(as.character(roster_full$cohort_specific)))
  raw_coh <- toupper(trimws(as.character(roster_full$cohort)))
  is_pat <- cs == PARAMS$val_patient
  is_wrk <- cs == PARAMS$val_worker
  # worker scope is a SINGLE designated agent by subcohort: miners and porcelain
  # are silica only, WDS is solvent only. Patients (and controls) use all agents.
  wrk_sil <- is_wrk & raw_coh %in% c("MINER", "PORCELAIN")
  wrk_sol <- is_wrk & raw_coh == "WDS"
  
  # global bands: workers scored on their one agent, everyone else across all agents
  scoped_risk <- dplyr::case_when(wrk_sil ~ sil >= cut, wrk_sol ~ sol >= cut, TRUE ~ all_risk)
  scoped_low  <- dplyr::case_when(wrk_sil ~ sil >= flo, wrk_sol ~ sol >= flo, TRUE ~ all_low)
  unexp_g   <- !scoped_low
  minrisk_g <- scoped_low & !scoped_risk
  atrisk_g  <- scoped_risk
  
  # agent-specific columns: patients contribute to both; a worker only to its
  # designated agent; controls to neither.
  show_sil <- is_pat | wrk_sil
  show_sol <- is_pat | wrk_sol
  minrisk_si <- show_sil & sil >= flo & sil < cut
  atrisk_si  <- show_sil & sil >= cut
  minrisk_so <- show_sol & sol >= flo & sol < cut
  atrisk_so  <- show_sol & sol >= cut
  
  disp_map <- c(WDS = "WDS", PORCELAIN = "Porcelain", MINER = "Miner",
                CTRL = "CTRL", ROM_CTRL = "Rom_Ctrl", WDS_CTRL = "WDS_Ctrl")
  sub_lab <- unname(disp_map[raw_coh]); miss <- is.na(sub_lab)
  sub_lab[miss] <- str_to_title(tolower(raw_coh[miss]))
  subcohort <- dplyr::case_when(
    cs == PARAMS$val_patient &  unexp_g ~ "SSc_unexp",
    cs == PARAMS$val_patient & !unexp_g ~ "SSc_exp",
    TRUE ~ sub_lab)
  cohort_grp <- dplyr::case_when(
    cs == PARAMS$val_patient ~ "Patient",
    cs == PARAMS$val_worker  ~ "Worker",
    cs == PARAMS$val_control ~ "Control",
    TRUE ~ "Other")
  analysed <- roster_full[[PARAMS$col_sample_id]] %in% key[[PARAMS$col_sample_id]]
  
  expo_tbl <- tibble(
    cohort = cohort_grp, subcohort = subcohort, analysed = analysed,
    unexp_g, minrisk_g, atrisk_g, minrisk_si, atrisk_si, minrisk_so, atrisk_so) %>%
    group_by(cohort, subcohort) %>%
    summarise(
      Total               = dplyr::n(),
      Unexposed           = sum(unexp_g   & analysed),
      `Min risk global`   = sum(minrisk_g & analysed),
      `At risk global`    = sum(atrisk_g  & analysed),
      `Min risk silica`   = sum(minrisk_si & analysed),
      `At risk silica`    = sum(atrisk_si  & analysed),
      `Min risk solvent`  = sum(minrisk_so & analysed),
      `At risk solvent`   = sum(atrisk_so  & analysed),
      `N dropped`         = sum(!analysed),
      .groups = "drop")
  
  # order rows Patient -> Worker -> Control, with a sensible subcohort order
  coh_ord <- c("Patient", "Worker", "Control", "Other")
  sub_ord <- c("SSc_exp","SSc_unexp","WDS","Porcelain","Miner","CTRL","Rom_Ctrl","WDS_Ctrl")
  expo_tbl <- expo_tbl %>%
    mutate(.c = match(cohort, coh_ord),
           .s = match(subcohort, sub_ord), .s = ifelse(is.na(.s), 99, .s)) %>%
    arrange(.c, .s) %>% dplyr::select(-.c, -.s)
  
  write_csv(expo_tbl, file.path(PARAMS$out_dir, "exposure_classification_table.csv"))
  
  # console view with zeros blanked (manuscript layout)
  band_cols <- c("Unexposed","Min risk global","At risk global","Min risk silica",
                 "At risk silica","Min risk solvent","At risk solvent")
  disp <- expo_tbl %>% mutate(across(all_of(band_cols), ~ ifelse(.x == 0, "", as.character(.x))))
  cat("\n=== EXPOSURE CLASSIFICATION TABLE ===\n")
  print(as.data.frame(disp), row.names = FALSE)
  cat(sprintf("\nTotal subjects entering pipeline: %d | analysed: %d | dropped: %d\n",
              sum(expo_tbl$Total), sum(expo_tbl$Total) - sum(expo_tbl$`N dropped`),
              sum(expo_tbl$`N dropped`)))
  cat("Wrote exposure_classification_table.csv (zeros shown blank above; stored as 0 in CSV)\n")
}
