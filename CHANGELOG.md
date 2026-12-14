# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/), and the project aims to follow
semantic versioning.

## [1.0.0] - 2026-12-08

Initial public release accompanying the manuscript.

### Added
- Stage 1 proteomics pipeline (scripts 01-08): QC, vsn normalization, kNN
  imputation, three-axis limma differential abundance, per-exposure Track 2
  analyses, silica x solvent co-exposure, three-axis biplot categorization,
  mediator/onset candidate tables, agent-specific fgsea, the ML input export,
  and the demographics and exposure-classification tables.
- Candidate analysis-set assembly (09) and the pathway and network layer:
  pathway shift matrix (10), candidate-anchored shift matrix with Set A vs Set B
  ORA (11), over-representation analysis of the candidate sets (12), and STRING
  protein-protein interaction networks (13).
- Exploratory multivariate / machine-learning separability analysis (14).
- Olink 45-cytokine arm (15), self-contained and independent of the proteomics
  arm.
- `run_all.R` orchestrator, dependency installer, and documentation.
