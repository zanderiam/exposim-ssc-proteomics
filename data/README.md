# data/

The pipeline reads two files from this folder. They are human study data and are
**not** included in the repository. Request access from the study authors under
the relevant ethical approval.

## `Data_group1.xlsx` - Spectronaut DIA proteomics export

- **Sheet 1 - plate legend.** Three plate blocks side by side, each led by a
  header cell matching "Sample No". For each block, column = run IDs (`AB_<n>`)
  and the next column = sample names. Wells marked `missing` or `x`, and UCL
  entries, are dropped. Script 01 builds the plate map from this sheet.
- **Sheet 2 - PG-level quantities.** Columns include `PG.ProteinGroups`,
  `PG.Genes`, and one quantity column per run named like
  `[XXX] AB_123.wiff.PG.Quantity`. Script 01 extracts the `AB_<n>` run ID from
  each quantity-column header and aligns to the plate map and metadata.

## `metadata_prot.xlsx` - subject metadata, JEM exposures, Olink panel

Irregular header: real column names split across rows 1-2, a Class annotation in
row 3, data from row 4. Merged-cell banners (`OCCUPATIONAL EXPOSURE PROFILE`,
`COVARIATES`) are excluded during header coalescing. Column names are then
cleaned with `janitor::make_clean_names()`.

Columns the scripts depend on (cleaned names):

- **Identity / grouping:** `sample_id`, `cohort` (Ssc / Wds / Ctrl / Miner /
  Porcelain / Rom_Ctrl / Solvent), `cohort_specific` (PATIENT / WORKER /
  CONTROL), `occupationally_exposed_or_not` (1 / 0).
- **Covariates:** `age`, `sex`, `bmi`, `current_smoker`, `past_smoker`,
  `never_smoker`, `smoking_duration_packyears`, `corticosteroid_use_3mo_ago`,
  `immunosuppressant_use_3mo_ago`. Decimal commas are accepted.
- **Plate (Olink only):** `plate_id` (used for batch diagnostics in script 15).
- **Exposure scores** (numeric; NA means "not exposed to that agent", treated
  as 0): `crystalline_silica`, `wood_dust`, `solvents`, `voc`, `svoc`,
  `alcohols`, `ethers`, `glycolethers_pgme_etc`, `cleaning_products`,
  `particles_not_otherwise_classified_inhalable_fraction`,
  `particles_not_otherwise_classified_respirable_fraction`, `asbestos_fibres`,
  `coal_dust`, `mineral_oil`, `welding_fume`. Exposure bands: unexposed `< 0.1`,
  low `[0.1, 0.5)`, at-risk `>= 0.5`.
- **Olink panel (45 cytokines, pg/mL)**, used only by script 15, e.g. `IL6`,
  `TNF`, `CXCL8`, `VEGFA`, `TGFA`, `IFNG`, ... (full list in script 15's
  `olink_targets`). Matched case-insensitively against the cleaned header.

If a required column is missing, the scripts stop with a message naming it, so
inspect `colnames(meta)` after the header parse if a run fails there.
