# =============================================================================
# POOLED-EXPOSURE PATTERN HEATMAP (higher-powered co-exposure view)
# Exposure axis = SSc exposed to silica OR solvents (>=0.5) vs globally-unexposed
# SSc. Compared against: disease (SSc_unexp vs CTRL), silica workers, solvent
# workers. 4 columns. "exposed-SSc specific" = enriched in pooled exposure but
# NOT in disease and NOT in either worker set.
# =============================================================================
{
  cut <- GSA_PARAMS$t2_atrisk_cut; flo <- GSA_PARAMS$t2_floor
  is_ssc <- key$cohort_specific == PARAMS$val_patient
  vsi <- parse_decimal_comma_strict(key[["crystalline_silica"]]); vsi[is.na(vsi)] <- 0
  vso <- parse_decimal_comma_strict(key[["solvents"]]);           vso[is.na(vso)] <- 0
  glob_unexp <- !(key$at_risk_any %in% TRUE) & !(key$low_any %in% TRUE)
  pooled <- factor(dplyr::case_when(
    is_ssc & (vsi >= cut | vso >= cut) ~ "SSc_exp_pooled",
    is_ssc & glob_unexp                ~ "SSc_unexp",
    TRUE                               ~ NA_character_),
    levels = c("SSc_unexp","SSc_exp_pooled"))
  cat("\n=== POOLED-EXPOSURE pattern heatmap ===\n"); print(table(pooled, useNA="no"))
  
  outdir_pl <- file.path("results/proteomics","coexposure_silica_solvent"); dir.create(outdir_pl, showWarnings=FALSE)
  fit_pooled <- function() {
    sel <- which(!is.na(pooled)); kd <- key[sel,]; kd$grp <- droplevels(pooled[sel])
    if (nlevels(kd$grp) < 2 || min(table(kd$grp)) < 5) return(NULL)
    cv <- intersect(c("age","sex","current_smoker"), colnames(kd))
    cv <- cv[sapply(cv, function(c) length(unique(kd[[c]][!is.na(kd[[c]])]))>1)]
    des <- model.matrix(as.formula(paste("~",paste(c("0","grp",cv),collapse=" + "))), data=kd)
    colnames(des) <- make.names(colnames(des))
    cA<-"grpSSc_exp_pooled"; cB<-"grpSSc_unexp"
    des <- drop_aliased(des, "[pooled]", protect=c(cA,cB))
    keptc<-as.integer(rownames(des)); md<-m_imp[,sel,drop=FALSE][,keptc,drop=FALSE]
    if(!(cA%in%colnames(des)&&cB%in%colnames(des))||ncol(md)!=nrow(des)) return(NULL)
    con<-makeContrasts(contrasts=paste(cA,"-",cB),levels=des)
    topTable(eBayes(contrasts.fit(lmFit(md,des),con)),coef=1,number=Inf,adjust.method="BH")
  }
  tt_pool <- fit_pooled()
  sidir<-file.path("results/proteomics","stage2_crystalline_silica")
  sodir<-file.path("results/proteomics","stage2_solvents")
  rdc<-function(d,f){p<-file.path(d,f); if(file.exists(p)){x<-as.data.frame(readr::read_csv(p,show_col_types=FALSE)); rownames(x)<-x$PG.ProteinGroups; x} else NULL}
  
  fgsea_of <- function(tt){
    if(is.null(tt)) return(NULL)
    d <- tt
    if("PG.ProteinGroups" %in% colnames(d)) d$PG.ProteinGroups <- NULL  # avoid dup on rejoin
    g<-d %>% rownames_to_column("PG.ProteinGroups") %>% inner_join(pg2gene,by="PG.ProteinGroups")
    rk<-g %>% group_by(gene) %>% slice_max(abs(.data[[GSA_PARAMS$rank_metric]]),n=1,with_ties=FALSE) %>%
      ungroup() %>% dplyr::select(gene,stat=all_of(GSA_PARAMS$rank_metric)) %>% deframe() %>% sort(decreasing=TRUE)
    if(length(rk)<GSA_PARAMS$fgsea_min_size) return(NULL)
    fgsea(pathways,rk,minSize=GSA_PARAMS$fgsea_min_size,maxSize=GSA_PARAMS$fgsea_max_size,
          eps=GSA_PARAMS$fgsea_eps,BPPARAM=BiocParallel::SerialParam()) %>% as_tibble()
  }
  cols <- list(pooled_exposure = fgsea_of(tt_pool),
               disease         = fgsea_of(rdc(sidir,"limma_disease_in_unexp.csv")),
               silica_workers  = fgsea_of(rdc(sidir,"limma_worker_exp_vs_CTRL.csv")),
               solvent_workers = fgsea_of(rdc(sodir,"limma_worker_exp_vs_CTRL.csv")),
               silica_inSSc    = fgsea_of(rdc(sidir,"limma_exp_in_SSc.csv")),
               solvent_inSSc   = fgsea_of(rdc(sodir,"limma_exp_in_SSc.csv")))
  if (is.null(cols$pooled_exposure)) { cat("pooled heatmap: pooled contrast failed, skipped\n") } else {
    thr<-GSA_PARAMS$nominal_p; fdr<-GSA_PARAMS$fdr_threshold
    # short tag per column, drives NES_/p_/q_ names and display labels
    tags <- c(pooled_exposure="pool", disease="dis", silica_workers="silwrk",
              solvent_workers="solwrk", silica_inSSc="silssc", solvent_inSSc="solssc")
    labs <- c(pool="pooled_exp", dis="disease", silwrk="silica_wrk", solwrk="solvent_wrk",
              silssc="silica_inSSc", solssc="solvent_inSSc")
    pull<-function(x,pre) if(is.null(x)) NULL else x %>% dplyr::select(pathway,!!paste0("NES_",pre):=NES,!!paste0("p_",pre):=pval,!!paste0("q_",pre):=padj)
    cls <- pull(cols$pooled_exposure, tags[["pooled_exposure"]])
    for(nm in c("disease","silica_workers","solvent_workers","silica_inSSc","solvent_inSSc")){
      pc<-pull(cols[[nm]],tags[[nm]]); if(!is.null(pc)) cls<-inner_join(cls,pc,"pathway")}
    has <- function(t) paste0("p_",t) %in% names(cls)
    sigv <- function(t) if(has(t)) cls[[paste0("p_",t)]] < thr else rep(FALSE,nrow(cls))
    # orange = pooled, NOT disease, NOT either worker set. silica/solvent-in-SSc
    # are shown for context only (do NOT change the orange definition).
    cls <- cls %>% mutate(
      sig_pool=sigv("pool"), sig_dis=sigv("dis"),
      sig_silw=sigv("silwrk"), sig_solw=sigv("solwrk"),
      pattern=dplyr::case_when(
        sig_pool & !sig_dis & !sig_silw & !sig_solw ~ "exposed-SSc specific",
        sig_pool & (sig_silw|sig_solw) & !sig_dis    ~ "exposure-specific",
        sig_dis & !sig_pool                          ~ "disease-specific",
        sig_dis                                      ~ "disease-associated",
        sig_pool                                     ~ "exposure-associated (partial)",
        TRUE                                         ~ "ns")) %>% filter(pattern!="ns")
    if(nrow(cls)>=2){
      ord<-c("exposure-specific","exposed-SSc specific","disease-specific","disease-associated","exposure-associated (partial)")
      cls<-cls %>% mutate(pattern=factor(pattern,levels=ord)) %>% arrange(pattern,p_pool)
      readr::write_csv(cls, file.path(outdir_pl,"pooled_pattern_classification.csv"))
      disp<-head(cls,40)
      col_order <- c("pool","dis","silwrk","solwrk","silssc","solssc")
      nes_present <- paste0("NES_", col_order)[paste0("NES_", col_order) %in% names(disp)]
      nes_mat<-as.matrix(disp[,nes_present]); nes_mat[is.na(nes_mat)]<-0
      tag_present <- sub("^NES_","",nes_present)
      colnames(nes_mat)<-labs[tag_present]
      rn<-str_trunc(str_remove(disp$pathway,"^HALLMARK_|^REACTOME_|^GOBP_"),50); rownames(nes_mat)<-make.unique(rn)
      # FDR star per cell from each column's q value
      star<-sapply(tag_present,function(t){ qc<-paste0("q_",t)
      if(qc%in%names(disp)) ifelse(!is.na(disp[[qc]])&disp[[qc]]<fdr,"*","") else rep("",nrow(disp)) })
      if(is.null(dim(star))) star<-matrix(star,nrow=nrow(nes_mat)); dimnames(star)<-dimnames(nes_mat)
      # FDR star per cell from each column's q value
      fdr<-GSA_PARAMS$fdr_threshold
      row_ann<-data.frame(pattern=disp$pattern,row.names=rownames(nes_mat))
      ann_colors<-list(pattern=c("exposure-specific"="#27ae60","exposed-SSc specific"="#e67e22",
                                 "disease-specific"="#8e44ad","disease-associated"="#c39bd3","exposure-associated (partial)"="#a9dfbf"))
      rng<-max(abs(nes_mat),na.rm=TRUE)
      pheatmap(nes_mat,cluster_rows=FALSE,cluster_cols=FALSE,annotation_row=row_ann,annotation_colors=ann_colors,
               display_numbers=star,number_color="black",fontsize_number=11,
               color=colorRampPalette(rev(brewer.pal(11,"RdBu")))(100),breaks=seq(-rng,rng,length.out=101),
               show_rownames=TRUE,fontsize_row=7,main=sprintf("Pooled silica|solvent exposure in SSc (top %d of %d; * FDR<%.2f)",nrow(nes_mat),nrow(cls),fdr),
               filename=file.path(outdir_pl,"fgsea_NES_heatmap_pooled.pdf"),width=10,height=max(4,0.26*nrow(nes_mat)+1.5))
      cat(sprintf("wrote pooled fgsea heatmap (%d pathways)\n",nrow(nes_mat)))
    } else cat("pooled heatmap: <2 classified pathways\n")
  }
}
