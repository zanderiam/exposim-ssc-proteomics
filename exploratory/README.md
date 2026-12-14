# exploratory/

Supplementary analyses that sit outside the main pipeline. They are kept for
completeness and for anyone reproducing the full exploration. None of the
numbered pipeline scripts (01-15) depend on anything here.

Most of these depend on the in-memory Stage 1 session. Source them after the
relevant Stage 1 scripts in the same R session (they use objects such as `res`,
`pathways`, `pg2gene`, `m_imp`, `pg_to_label`), not as isolated processes.

| File | What it is | Source after |
|------|------------|--------------|
| `genesets_fgsea_gsva_patterns.R` | per-contrast fgsea, multi-collection fgsea/ORA bubble plots, GSVA/ssGSEA pathway-limma and fingerprint, fgsea-vs-GSVA summary, cross-contrast pattern classifier | scripts 01-03 |
| `interaction_coexposure_protein_lists.R` | interaction-exclusive and co-exposure-exclusive protein lists with membership/ORA/logFC heatmaps | scripts 01-04 |
| `pooled_exposure_heatmap.R` | pooled silica\|solvent exposure pattern heatmap | scripts 01-04 |
| `aop_seeds_strict_retest.R` | AOP seed lists ranked by \|exposure logFC\| and a strict significance re-test | scripts 01-05 |
| `males_only_sensitivity.R` | males-only re-run of the three key contrasts and biplot | scripts 01-03 |
| `clusterprofiler_ora_gsea.R` | clusterProfiler ORA/GSEA over GO-BP/Reactome/KEGG. Disabled by default behind an `if (FALSE)` guard; candidate ORA is handled by `scripts/12_ora_candidate_sets.R`. Flip to `TRUE` to run | scripts 01-05 |
| `pathway_onset_annotation.R` | appends an onset/endpoint `axis_relevance` column to enrichment CSVs by pathway-name pattern | after the enrichment CSVs exist |
