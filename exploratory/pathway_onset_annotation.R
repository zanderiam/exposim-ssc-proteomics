# =============================================================================
# PATHWAY ONSET/ENDPOINT ANNOTATION
# Tags each enriched pathway (fgsea + clusterProfiler outputs) as onset-relevant
# (upstream: inflammasome, IL-1, oxidative stress, TGF-beta/fibrosis, endothelial,
# type I IFN) vs disease-endpoint (complement, humoral/Ig) vs other. A lens for
# separating exposure-initiated pathogenesis from established-disease biology.
# =============================================================================
{
  onset_pat <- paste(c("NLRP","INFLAMMASOME","INTERLEUKIN_1","IL1","IL_1",
                       "OXIDATIVE","REACTIVE_OXYGEN","TGF_?BETA","TGFB","FIBRO","EPITHELIAL_MESENCHYMAL",
                       "ENDOTHELIAL","VASCULAR","INTERFERON_ALPHA","INTERFERON_BETA","TYPE_I_INTERFERON"),
                     collapse="|")
  endpoint_pat <- paste(c("COMPLEMENT","HUMORAL","IMMUNOGLOBULIN","^GOBP_B_CELL",
                          "OPSONIZATION","PHAGOCYTOSIS_RECOGNITION"), collapse="|")
  tag_axis <- function(nm) dplyr::case_when(
    grepl(onset_pat, nm, ignore.case=TRUE)    ~ "onset",
    grepl(endpoint_pat, nm, ignore.case=TRUE) ~ "endpoint",
    TRUE                                      ~ "other")
  gdir <- "results/proteomics/genesets"; cpdir <- "results/proteomics/clusterProfiler"
  ann_files <- c(list.files(gdir, "^fgsea_.*\\.csv$", full.names=TRUE),
                 list.files(cpdir, "\\.csv$", full.names=TRUE))
  n_done <- 0
  for (f in ann_files) {
    d <- tryCatch(readr::read_csv(f, show_col_types=FALSE), error=function(e) NULL)
    if (is.null(d)) next
    pcol <- intersect(c("pathway","ID","Description"), names(d))[1]
    if (is.na(pcol)) next
    d$axis_relevance <- tag_axis(d[[pcol]])
    readr::write_csv(d, f); n_done <- n_done + 1
  }
  cat(sprintf("\npathway onset/endpoint annotation: tagged %d enrichment files (axis_relevance column)\n", n_done))
}
