# EXPOSIM/SSc plasma proteomics and cytokine pipeline

Analysis code for the EXPOSIM/EXIMIOUS study of occupational crystalline-silica
and organic-solvent exposure as a source of candidate plasma mediators of
systemic sclerosis (SSc). The pipeline runs limma differential abundance across
three axes (disease, worker exposure, within-disease exposure), categorizes
proteins on a three-axis biplot, prioritizes mediator candidates, assembles
candidate analysis sets, and runs pathway-level (fgsea shift matrix, ORA) and
STRING network analyses. A parallel arm analyzes a 45-plex Olink cytokine panel,
and an exploratory machine-learning step probes multivariate group separability.

The design is cross-sectional and prevalent-case. Every output is candidate
generation for ex vivo adverse-outcome-pathway (AOP) validation, not a causal
claim.

## Repository layout

```
exposim-ssc-proteomics/
├── run_all.R                  # orchestrates the whole pipeline
├── R/
│   └── install_dependencies.R # one-shot package installer (CRAN + Bioconductor)
├── scripts/                   # numbered pipeline, run in order
│   ├── 01_stage1_differential_abundance.R
│   ├── 02_stage1_visualization.R
│   ├── 03_genesets_setup.R
│   ├── 04_track2_perexposure.R
│   ├── 05_biplots_and_mediators.R
│   ├── 06_agent_specific_fgsea.R
│   ├── 07_ml_stage2_export.R
│   ├── 08_demographics_and_exposure_tables.R
│   ├── 09_build_analysis_sets.R
│   ├── 10_pathway_shift_matrix.R
│   ├── 11_candidate_shift_matrix.R
│   ├── 12_ora_candidate_sets.R
│   ├── 13_string_networks.R
│   ├── 14_ml_separability.R
│   └── 15_olink_cytokines.R
├── exploratory/               # supplementary analyses outside the main pipeline
├── data/                      # inputs go here (not shipped - human study data)
└── results/                   # all outputs land here (git-ignored)
```

## Pipeline, inputs and outputs

Stage 1 (scripts 01-08) runs as a single R session: the scripts hand objects to
each other in memory. Scripts 09-15 are standalone, each reading from and writing
to `results/`. `run_all.R` sources 01-08 in one process and runs 09-15 as
separate processes.

| Step | Script | Reads | Writes |
|------|--------|-------|--------|
| 01 | stage1_differential_abundance | `data/Data_group1.xlsx`, `data/metadata_prot.xlsx` | `results/proteomics/` limma tables, `stage1_objects.rds` |
| 02 | stage1_visualization | `stage1_objects.rds` | `results/proteomics/figures/` |
| 03 | genesets_setup | `stage1_objects.rds` + MSigDB | in-memory gene universe |
| 04 | track2_perexposure | in-memory 01-03 | `results/proteomics/stage2_<agent>/`, `coexposure_*/` |
| 05 | biplots_and_mediators | in-memory + 04 CSVs | `biplot_<tag>.csv`, `mediator_<tag>.csv`, `onset_<tag>.csv` |
| 06 | agent_specific_fgsea | in-memory + 04 CSVs | `results/proteomics/fgsea_agent_specific/<agent>/` |
| 07 | ml_stage2_export | in-memory 01-06 | `results/proteomics/ml_stage2_input.rds` |
| 08 | demographics_and_exposure_tables | in-memory | demographics + exposure-classification CSVs |
| 09 | build_analysis_sets | `biplot_<tag>.csv`, `mediator_<tag>.csv`, limma tables | `results/sets/<agent>/setA_*`, `setB_*` |
| 10 | pathway_shift_matrix | `fgsea_agent_specific/<agent>/` | `results/pathway_matrix/<agent>/` |
| 11 | candidate_shift_matrix | `pathway_matrix/`, `sets/` | `results/candidate_shift_matrix/` |
| 12 | ora_candidate_sets | `sets/<agent>/` | `results/ora/` |
| 13 | string_networks | `sets/<agent>/` | `results/string/` |
| 14 | ml_separability | `ml_stage2_input.rds` | `results/ml/` |
| 15 | olink_cytokines | `data/metadata_prot.xlsx` | `results/olink/`, `results/olink_sets/` |

The key hand-off is `mediator_<tag>.csv` (step 05), which carries the 23-column
mediator schema into step 09, whose Set A / Set B files feed steps 10-13.

## Running it

1. Install packages: `Rscript R/install_dependencies.R`
2. Put the two input files in `data/` (see `data/README.md`).
3. From the repo root: `Rscript run_all.R`

Toggle stages in the `RUN` list at the top of `run_all.R`. The ML step (14) is
off by default because it is long; the pathway steps (10, 11, 12) download MSigDB
gene sets, and the STRING step (13) calls the live STRING API.

Scripts 01 and 15 write QC and batch diagnostics and print a recommendation. Set
the relevant PARAMS (normalization method, outlier list, batch strategy) from
those diagnostics, then re-run. The run-ID prefix in script 01 is a placeholder
(`AB_`); set it to match the run naming in your own data.

## Exploratory code

`exploratory/` holds analyses outside the main pipeline (GSVA/ssGSEA
pathway-limma, cross-contrast pattern classifiers, pooled-exposure heatmaps, AOP
seed lists, a strict re-test, a males-only sensitivity run, a disabled
clusterProfiler ORA/GSEA block, and interaction/co-exposure protein lists). They
depend on the in-memory Stage 1 session. See `exploratory/README.md`.

## Co-exposure note

Co-exposure has no dedicated worker-exposure contrast, because workers are not
co-exposed. The Set A worker-only arm is therefore not well defined for
co-exposure. Step 09 uses the silica worker contrast as a stand-in so the
pipeline runs end to end, and step 10 skips the co-exposure worker column of the
shift matrix (the worker axis is split into silica and solvent components in step
06). Adjust or drop the co-exposure worker-only arm as the analysis requires.

## Reproducibility

Record your environment after installing packages:
`writeLines(capture.output(sessionInfo()), "R/sessionInfo.txt")` and commit it.
The analysis was run on vsn-normalized data.

## Data availability

The raw inputs (subject-level proteomics and metadata) are human study data and
are not included. See `data/README.md` for the expected files and schema, and
contact the study authors for access under the relevant ethical approval.
