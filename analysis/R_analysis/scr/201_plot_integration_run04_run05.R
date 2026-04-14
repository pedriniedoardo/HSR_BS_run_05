# AIM ---------------------------------------------------------------------
# the aim is to plot the data after integration and post manual cleanup.
# this integration was run by skipping the seurat integration (by merging the matrices) and running Harmony

# libraries ---------------------------------------------------------------
library(harmony)
library(Seurat)
library(dplyr)
library(cowplot)
library(tidyverse)
library(ggrepel)
library(scales)
library(RColorBrewer)
library(SeuratWrappers)
library(dittoSeq)
library(clustree)
library(patchwork)

# # read in the data --------------------------------------------------------
data.combined <- readRDS("../../out/object/200_integrated_run04_run05_BS.rds")
# data.combined@meta.data
Idents(data.combined)<-"expertAnno.l1_old"

# show the UMAP with the former anntoation
DimPlot(data.combined,label = T,raster = T)
DimPlot(data.combined,label = T,raster = T,split.by = "run")

# plots -------------------------------------------------------------------
# plot the tree of the cluster dependencies. this will justify the choice of the resolution, not too granula for the moment.
# library(clustree)
clustree::clustree(data.combined@meta.data[,grep("RNA_snn_res", colnames(data.combined@meta.data))],
                   prefix = "RNA_snn_res.")
ggsave("../../out/plot/201_UMAPCluster_tree.pdf",width = 10,height = 10)

# plot the UMAP with all the resolutions runs
id_resolution <- str_subset(colnames(data.combined@meta.data),pattern = "RNA_snn_res") %>%
  sort()

list_plot <- lapply(id_resolution,function(x){
  plot <- DimPlot(data.combined,
                  reduction = "umap",
                  group.by = x,
                  label = T,
                  raster = T)
  return(plot)
})

wrap_plots(list_plot)
ggsave("../../out/plot/201_UMAPCluster_resolutions.pdf",width = 25,height = 15)

# panel fo marker genes
shortlist_features_list_long2 <- list(
  IMMUNE = c("IGHG1","CD38","CD8A","CD2","SKAP1","LYVE1","CD163","MRC1","LINGO1","HSPA1A","MOBP","CD22","CD83","HIF1A","VEGFA","SOD1","TREM2","CX3CR1","P2RY12","C3","CSF1R", "CD74", "RUNX1","C1QB","PTPRC"),
  OLIGOLINEAGE = c("PLP1","MOG","PPP1R16B","TNS3","HMGB1","CD81","B2M","C1QL1","HLA-A","HLA-C","NLGN4X","OLIG1","OLIG2","CSPG4", "PDGFRA", "SOX6", "SOX10","BCAS1","MBP","MAG"),
  ASTRO = c("AQP4", "GFAP", "CD44", "AQP1", "VIM","APOE", "VCAN", "STAT3", "ABCA1", "TNC", "SDC4","SLC1A2","S100B"),
  NEURONS = c("GAD2", "PVALB", "SV2C", "VIP", "TLE4", "CUX2", "THY1", "SLC17A7", "NRGN", "SATB2", "RORB", "SST", "STX1A", "STX1B", "SYP", "TH", "NEFL","SYT1"),
  NPC = c("NES", "PAX6", "SOX1"),
  CYCLING = c("TOP2A", "CDK1", "CENPF"))

#
test_long01 <- DotPlot(data.combined,
                       features = shortlist_features_list_long2,
                       dot.scale = 8,
                       cluster.idents = T,
                       group.by = "RNA_snn_res.0.1") +
  RotatedAxis() +
  labs(title = "RNA_snn_res.0.1")+
  theme(strip.text = element_text(angle = 90))
ggsave(plot=test_long01,"../../out/plot/201_DotplotLong_sobj_integrated_cleanup_res0.1.pdf",width = 30,height = 5)

test_long04 <- DotPlot(data.combined,
                       features = shortlist_features_list_long2,
                       dot.scale = 8,
                       cluster.idents = T,
                       group.by = "RNA_snn_res.0.7") +
  RotatedAxis() +
  labs(title = "RNA_snn_res.0.7") +
  theme(strip.text = element_text(angle = 90))
ggsave(plot=test_long04,"../../out/plot/201_DotplotLong_sobj_integrated_cleanup_res0.7.pdf",width = 30,height = 7)

# score the signatures, both long and short
data.combined <- Seurat::AddModuleScore(data.combined,
                                        features = shortlist_features_list_long2,
                                        name = "_score_long")

df_rename_long <- data.frame(names = data.combined@meta.data %>%
                               colnames() %>%
                               str_subset("_score_long"),
                             rename = paste0("scoreLong_",names(shortlist_features_list_long2)))

lookup_long <- df_rename_long$names
names(lookup_long) <- df_rename_long$rename

# rename the columns
data.combined@meta.data <- dplyr::rename(data.combined@meta.data,all_of(lookup_long))

# plot the scores from AddModuleScore
list_plot_02_long <- lapply(df_rename_long$rename,function(x){
  plot <- FeaturePlot(data.combined,features = x,order = T,
                      reduction = "umap",
                      raster = T) + scale_color_viridis_c(option = "turbo")
  return(plot)
})

wrap_plots(list_plot_02_long)
ggsave("../../out/plot/201_UMAPCluster_ExpertAnnotaiton_long.pdf",width = 15,height = 10)


# use a similar approach to score potential technical clusters
# plot the scores from AddModuleScore
list_plot_technical <- lapply(c("nFeature_RNA","percent.mt","percent.ribo","percent.globin"),function(x){
  plot <- FeaturePlot(data.combined,features = x,order = T,
                      reduction = "umap",
                      raster = T) + scale_color_viridis_c(option = "turbo")
  return(plot)
})

wrap_plots(list_plot_technical)
ggsave("../../out/plot/201_UMAPCluster_technical.pdf",width = 10,height = 8)

# -------------------------------------------------------------------------
DefaultAssay(data.combined) <- "RNA"
# notice that in this case the data object of the RNA slot is already filled with the normalzied data, therefore in this case (following the Normalize workfloe for the integration) there is no need to run the NormalizeData on the RNA slot of the integrated object
# sobj_total_h@assays$RNA@data[20:50,1:10]
# dim(sobj_total_h@assays$RNA@data)
# 
# # scale the data see the note on evernote on why this can be done also at this point. this is needed because the scale.data is empty
# sobj_total_h@assays$RNA@scale.data
# all.genes <- rownames(sobj_total_h)
# sobj_total_h <- ScaleData(sobj_total_h,vars.to.regress = c("percent.mt","nCount_RNA","S.Score","G2M.Score"))
# # confirm now the slot is loaded
# sobj_total_h@assays$RNA@scale.data[1:10,1:10]

# find markers for every cluster compared to all remaining cells, report only the positive
# ones
Idents(data.combined) <- "RNA_snn_res.0.1"
sobj_total_h.markers <- RunPrestoAll(data.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# save the table of all markers
sobj_total_h.markers %>%
  write_tsv("../../out/table/201_FindAllMarkers_sobj_integrated_cleanup_res0.1.tsv")

# save the top 100
sobj_total_h.markers %>%
  group_by(cluster) %>%
  dplyr::slice(1:100) %>%
  write_tsv("../../out/table/201_FindAllMarkers_sobj_integrated_cleanup_res0.1_top100.tsv")

# sobj_total_h.markers <- read_tsv("../../out/table/FindAllMarkers_harmonySkipIntegration_AllSoupX_01000_06000_15.tsv")


Idents(data.combined) <- "RNA_snn_res.0.7"
sobj_total_h.markers2 <- RunPrestoAll(data.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)

# save the table of all markers
sobj_total_h.markers2 %>%
  write_tsv("../../out/table/201_FindAllMarkers_sobj_integrated_cleanup_res0.7.tsv")

# save the top 100
sobj_total_h.markers2 %>%
  group_by(cluster) %>%
  dplyr::slice(1:100) %>%
  write_tsv("../../out/table/201_FindAllMarkers_sobj_integrated_cleanup_res0.7_top100.tsv")

# custom ------------------------------------------------------------------
# martina asked to plot the data split by condition. make sure to hamonize the name of the treatments
data.combined@meta.data$treat_full %>% table()
data.combined@meta.data$treat_full %>% str_replace(pattern = "_",replacement = ".") %>% table()

# harmonize the treatments
data.combined@meta.data$treat_full_hamonized <- data.combined@meta.data$treat_full %>% str_replace(pattern = "_",replacement = ".")
DimPlot(data.combined,label = F,raster = F,split.by = "treat_full_hamonized",ncol = 3)
ggsave("../../out/plot/201_UMAPtreatFull.pdf",width = 10,height = 12)

# provide the proportions per cell annotation
# proportion of cell per cluster
# group_by(expertAnno.l1, orig.ident) %>%
#   summarise(n = n(), .groups = "drop") %>%  # Summarize with n()
#   complete(expertAnno.l1, orig.ident, fill = list(n = 0))

df_summary <- data.combined@meta.data %>%
  group_by(treat_full_hamonized,expertAnno.l1_old,harmonized_donor2,run) %>%
  summarise(n = n(),.groups = "drop") %>%
  # complete(treat_full_hamonized,expertAnno.l1_old,harmonized_donor2, fill = list(n = 0))
  group_by(treat_full_hamonized,harmonized_donor2,run) %>%
  mutate(tot=sum(n)) %>%
  ungroup() %>%
  mutate(prop=n/tot)
write_tsv(df_summary,"../../out/table/201_summary_prop.tsv")

# define a convenient palette of colors
show_col(hue_pal()(10))
RColorBrewer::display.brewer.all()
col_pal <- RColorBrewer::brewer.pal(name = "Paired",n = 6)
# col_pal <- c("#E6E6E6","#ffff09","#c1ce08","#446d05","#053c03","#4D4D4D","#06a8ce","#033b6d","#ff0ed7","#9a0404")
show_col(col_pal)

df_summary %>%
  # mutate(ID = factor(ID)) %>%
  # mutate(treat = factor(treat,levels = c("Young","Adult","Old"))) %>%
  ggplot(aes(x=treat_full_hamonized,y=prop))+
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.1,height = 0),aes(col = harmonized_donor2))+
  # geom_col()+
  theme_bw()+
  facet_wrap(~expertAnno.l1_old,scales = "free") +
  scale_color_manual(values = col_pal) +
  theme(strip.background = element_blank(),axis.text.x = element_text(hjust = 1,angle = 45))
ggsave("../../out/plot/201_summary_prop.pdf",width = 10,height = 9)

# # main umap
# plot03 <- DimPlot(data.combined, reduction = "umap", group.by = "RNA_snn_res.0.5",label = T,raster = T)
# ggsave(plot=plot03,"../../out/plot/12_UMAPCluster_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 5)
# 
# plot03a <- DimPlot(data.combined, reduction = "umap", group.by = "RNA_snn_res.0.5",label = T,raster = T,split.by = "ID",ncol = 3)
# ggsave(plot=plot03a,"../../out/plot/12_UMAPClusterSplit_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 13,height = 12)
# 
# # main umap cell cycle
# plot04 <- DimPlot(data.combined, reduction = "umap", group.by = "Phase",raster = T)
# ggsave(plot=plot04,"../../out/plot/12_UMAPPhase_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 5,height = 4)
# 
# # split by sample
# df_meta <- data.combined@meta.data %>%
#   rownames_to_column("barcode")
# df_UMAP <- data.combined@reductions$umap@cell.embeddings %>%
#   data.frame() %>%
#   rownames_to_column("barcode")
# 
# data2 <- left_join(df_UMAP,df_meta,"barcode")
# data2_avg <- data2 %>% group_by(RNA_snn_res.0.5) %>% dplyr::select(UMAP_1, UMAP_2) %>% summarize_all(mean)
# 
# # single plot
# plot05 <- data2 %>%
#   mutate(orig.ident = factor(orig.ident)) %>%
#   # arrange(signature_score1) %>%
#   # mutate(gene = "Ptx3") %>%
#   ggplot() + 
#   geom_point(aes(x=UMAP_1,y=UMAP_2,col=RNA_snn_res.0.5),alpha=0.5,size=0.1)+
#   geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = RNA_snn_res.0.5)) +
#   guides(colour = guide_legend(override.aes = list(size=5,alpha=1),ncol=2))+
#   theme(strip.background = element_blank(), 
#         panel.border = element_rect(colour = "black", fill = NA))+
#   theme_bw()
# # ggsave(plot=plot05,"../../out/plot/UMAPClusterggplot_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 4)
# # ggsave(plot=plot05,"../../out/plot/UMAPClusterggplot_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 6,height = 4)
# 
# # save the same with theme cowplot
# plot05_alt <- data2 %>%
#   mutate(orig.ident = factor(orig.ident)) %>%
#   # arrange(signature_score1) %>%
#   # mutate(gene = "Ptx3") %>%
#   ggplot() + 
#   geom_point(aes(x=UMAP_1,y=UMAP_2,col=RNA_snn_res.0.5),alpha=0.5,size=0.1)+
#   geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = RNA_snn_res.0.5)) +
#   guides(colour = guide_legend(override.aes = list(size=5,alpha=1),ncol=2))+
#   theme(strip.background = element_blank(), 
#         panel.border = element_rect(colour = "black", fill = NA))+
#   theme_cowplot()
# # ggsave(plot=plot05_alt,"../../out/plot/UMAPClusterggplot2_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 4)
# # ggsave(plot=plot05_alt,"../../out/plot/UMAPClusterggplot2_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 6,height = 4)
# 
# # single plot
# plot051 <- data2 %>%
#   mutate(orig.ident = factor(orig.ident)) %>%
#   arrange(percent.ribo) %>%
#   # mutate(gene = "Ptx3") %>%
#   ggplot() + 
#   geom_point(aes(x=UMAP_1,y=UMAP_2,col=percent.ribo),alpha=0.5,size=0.1)+
#   geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = RNA_snn_res.0.5)) +
#   scale_color_viridis_c(option = "turbo")+
#   theme_bw()+
#   theme(strip.background = element_blank(), 
#         panel.border = element_rect(colour = "black", fill = NA))
# ggsave(plot = plot051,"../../out/plot/12_UMAPRibo_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 4)
# ggsave(plot = plot051,"../../out/plot/12_UMAPRibo_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 6,height = 4)
# 
# # single plot
# plot052 <- data2 %>%
#   mutate(orig.ident = factor(orig.ident)) %>%
#   arrange(percent.mt) %>%
#   # mutate(gene = "Ptx3") %>%
#   ggplot() + 
#   geom_point(aes(x=UMAP_1,y=UMAP_2,col=percent.mt),alpha=0.5,size=0.1)+
#   geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = RNA_snn_res.0.5)) +
#   scale_color_viridis_c(option = "turbo")+
#   theme_bw()+
#   theme(strip.background = element_blank(), 
#         panel.border = element_rect(colour = "black", fill = NA))
# ggsave(plot = plot052,"../../out/plot/12_UMAPMito_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 4)
# ggsave(plot = plot052,"../../out/plot/12_UMAPMito_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 6,height = 4)
# 
# # single plot
# plot053 <- data2 %>%
#   mutate(orig.ident = factor(orig.ident)) %>%
#   arrange(nCount_RNA) %>%
#   # mutate(gene = "Ptx3") %>%
#   ggplot() + 
#   geom_point(aes(x=UMAP_1,y=UMAP_2,col=nCount_RNA),alpha=0.5,size=0.1)+
#   geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = RNA_snn_res.0.5)) +
#   scale_color_viridis_c(option = "turbo")+
#   theme_bw()+
#   theme(strip.background = element_blank(), 
#         panel.border = element_rect(colour = "black", fill = NA))
# ggsave(plot = plot053,"../../out/plot/12_UMAPnCount_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 6,height = 4)
# ggsave(plot = plot053,"../../out/plot/12_UMAPnCount_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 6,height = 4)
# 
# # split by sample
# plot06 <- data2 %>%
#   mutate(orig.ident = factor(orig.ident)) %>%
#   # arrange(signature_score1) %>%
#   # mutate(gene = "Ptx3") %>%
#   ggplot() + 
#   geom_point(aes(x=UMAP_1,y=UMAP_2,col=RNA_snn_res.0.5),alpha=0.5,size=0.1)+
#   geom_text_repel(data = data2_avg,aes(x = UMAP_1, y = UMAP_2,label = RNA_snn_res.0.5)) +
#   facet_wrap(~ID,ncol=3)+
#   guides(colour = guide_legend(override.aes = list(size=5,alpha=1),ncol=2))+
#   theme_bw()+
#   theme(strip.background = element_blank(), 
#         panel.border = element_rect(colour = "black", fill = NA))
# ggsave(plot=plot06,"../../out/plot/12_UMAPClusterSplit_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 13,height = 12)
# ggsave(plot=plot06,"../../out/plot/12_UMAPClusterSplit_harmonySkipIntegration_AllSoupX_01000_06000_15.png",width = 13,height = 12)
# 
# # proportion of cell per cluster
# df_summary <- df_meta %>%
#   group_by(ID,RNA_snn_res.0.5) %>%
#   summarise(n = n()) %>%
#   group_by(ID) %>%
#   mutate(tot=sum(n)) %>%
#   ungroup() %>%
#   mutate(prop=n/tot)
# write_tsv(df_summary,"../../out/table/12_summary_harmonySkipIntegration_AllSoupX_01000_06000_15.tsv")
# 
# # define a convenient palette of colors
# show_col(hue_pal()(7))
# RColorBrewer::display.brewer.all()
# col_pal <- RColorBrewer::brewer.pal(name = "Paired",n = 7)
# # col_pal <- c("#E6E6E6","#ffff09","#c1ce08","#446d05","#053c03","#4D4D4D","#06a8ce","#033b6d","#ff0ed7","#9a0404")
# show_col(col_pal)
# 
# plot07 <- df_summary %>%
#   mutate(ID = factor(ID)) %>%
#   # mutate(treat = factor(treat,levels = c("Young","Adult","Old"))) %>%
#   ggplot(aes(x=RNA_snn_res.0.5,y=prop,fill=ID))+geom_col()+theme_bw()+
#   scale_fill_manual(values = col_pal)
# ggsave(plot=plot07,"../../out/plot/12_summary_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 7,height = 4)
# 
# plot08 <- df_summary %>%
#   mutate(ID = factor(ID)) %>%
#   ggplot(aes(x=RNA_snn_res.0.5,y=prop,fill=ID))+geom_col(position = "dodge")+theme_bw()+scale_fill_manual(values = col_pal)
# ggsave(plot=plot08,"../../out/plot/12_summaryDodge_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 8,height = 4)
# 
# # # add the grouping variable
# # read_csv("LUT_sample.csv") %>%
# #   left_join(df_summary,by = c("sample"="orig.sample")) %>%
# #   mutate(treat = factor(treat,levels = c("Young","Adult","Old"))) %>%
# #   ggplot(aes(x=RNA_snn_res.0.5,y=prop,fill=treat))+
# #   geom_boxplot(outlier.shape = NA)+
# #   geom_point(position=position_jitterdodge(dodge.width=0.9,jitter.width = 0.2))+
# #   theme_bw()+scale_y_log10()
# # ggsave("images/fixed_threshold_doubletSinglet//summary_group_data.combined_NOT_annotated_norm_fix_regress_CC_resolution_log_DoubletSinglet.pdf",width = 8,height = 4)
# 
# # read_csv("LUT_sample.csv") %>%
# #   left_join(df_summary,by = c("sample"="orig.sample")) %>%
# #   mutate(treat = factor(treat,levels = c("Young","Adult","Old"))) %>%
# #   ggplot(aes(x=RNA_snn_res.0.5,y=prop,fill=treat))+
# #   geom_boxplot(outlier.shape = NA)+
# #   geom_point(position=position_jitterdodge(dodge.width=0.9,jitter.width = 0.2))+
# #   theme_bw()
# # ggsave("images/fixed_threshold_doubletSinglet/summary_group_data.combined_NOT_annotated_norm_fix_regress_CC_resolution_lin_DoubletSinglet.pdf",width = 8,height = 4)
# shortlist_features_list <- list(
#   IMMUNE = c("AIF1","TYROBP","FTL","HLA-DRA","TREM2","CX3CR1","C3","CSF1R", "CD74", "RUNX1","C1QB","PTPRC"),
#   OLIGOLINEAGE = c("CSPG4","OLIG1","OLIG2", "PDGFRA", "SOX6", "PLP1","SOX10","BCAS1","MBP","MAG"),
#   ASTRO = c("AQP4", "GFAP", "VIM","SLC1A2","S100B"),
#   # Neu = c("SYT1")
#   NEURONS = c("GAD2", "TLE4", "CUX2","SYP", "NEFL","SYT1"),
#   NPC = c("NES", "PAX6", "SOX1"),
#   CYCLING = c("TOP2A", "CDK1", "CENPF")
# )
# 
# # martina asked to remove FTL
# shortlist_features_list2 <- list(
#   IMMUNE = c("AIF1","TYROBP","HLA-DRA","TREM2","CX3CR1","C3","CSF1R", "CD74", "RUNX1","C1QB","PTPRC"),
#   OLIGOLINEAGE = c("CSPG4","OLIG1","OLIG2", "PDGFRA", "SOX6", "PLP1","SOX10","BCAS1","MBP","MAG"),
#   ASTRO = c("AQP4", "GFAP", "VIM","SLC1A2","S100B"),
#   # Neu = c("SYT1")
#   NEURONS = c("GAD2", "TLE4", "CUX2","SYP", "NEFL","SYT1"),
#   NPC = c("NES", "PAX6", "SOX1"),
#   CYCLING = c("TOP2A", "CDK1", "CENPF")
# )
# 
# shortlist_features_list_long <- list(
#   IMMUNE = c("IGHG1","CD38","CD8A","CD2","SKAP1","LYVE1","CD163","MRC1","LINGO1","HSPA1A","MOBP","CD22","CD83","HIF1A","VEGFA","SOD1","TREM2","CX3CR1","P2RY12","C3","CSF1R", "CD74", "RUNX1","C1QB","PTPRC"),
#   OLIGOLINEAGE = c("PLP1","MOG","PPP1R16B","TNS3","HMGB1","CD81","B2M","C1QL1","HLA-A","HLA-C","NLGN4X","OLIG1","OLIG2","CSPG4", "PDGFRA", "SOX6", "SOX10","BCAS1","MBP","MAG"),
#   ASTRO = c("AQP4", "GFAP", "CD44", "AQP1", "VIM","APOE", "VCAN", "STAT3", "ABCA1", "TNC", "SDC4","SLC1A2","S100B"),
#   NEURONS = c("GAD2", "PVALB", "SV2C", "VIP", "TLE4", "CUX2", "THY1", "SLC17A7", "NRGN", "SATB2", "RORB", "SST", "STX1A", "STX1B", "SYP", "TH", "NEFL","SYT1"),
#   NPC = c("NES", "PAX6", "SOX1"),
#   CYCLING = c("TOP2A", "CDK1", "CENPF"),
#   ENDO = c("VWF","CDH5","TEK","PECAM1","FLT1","KDR","NOS3","MCAM","MMRN1","CLDN5","BMX","ANGPT2","GJA4","TIE1","ROBO4","ECSCR"),
#   PERICYTE = c("PDGFRB","DES","ACTA2","ANPEP","RGS5","ABCC9","KCNJ8","CD248","DLK1","NT5E","ANGPT1"))
# 
# # plot the shortlisted feature per cluster
# # notice that this is done only on the subset of the young (control) cells
# test_short <- DotPlot(data.combined, features = shortlist_features_list, dot.scale = 8,cluster.idents = T) +
#   RotatedAxis()
# ggsave(plot = test_short,"../../out/plot/12_Dotplot_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 13,height = 5)
# 
# test_short2 <- DotPlot(data.combined, features = shortlist_features_list2, dot.scale = 8,cluster.idents = T) +
#   RotatedAxis()
# ggsave(plot = test_short2,"../../out/plot/12_Dotplot2_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 13,height = 5)
# 
# test_long <- DotPlot(data.combined, features = shortlist_features_list_long, dot.scale = 8,cluster.idents = T) +
#   RotatedAxis()
# ggsave(plot=test_long,"../../out/plot/12_DotplotLong_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 25,height = 5)
# 
# df_meta %>%
#   group_by(ID) %>%
#   summarise(n=n())
# 
# # Identify conserved cell type markers ------------------------------------
# # data
# DefaultAssay(data.combined) <- "RNA"
# # notice that in this case the data object of the RNA slot is already filled with the normalzied data, therefore in this case (following the Normalize workfloe for the integration) there is no need to run the NormalizeData on the RNA slot of the integrated object
# # sobj_total_h@assays$RNA@data[20:50,1:10]
# # dim(sobj_total_h@assays$RNA@data)
# # 
# # # scale the data see the note on evernote on why this can be done also at this point. this is needed because the scale.data is empty
# # sobj_total_h@assays$RNA@scale.data
# # all.genes <- rownames(sobj_total_h)
# # sobj_total_h <- ScaleData(sobj_total_h,vars.to.regress = c("percent.mt","nCount_RNA","S.Score","G2M.Score"))
# # # confirm now the slot is loaded
# # sobj_total_h@assays$RNA@scale.data[1:10,1:10]
# 
# # find markers for every cluster compared to all remaining cells, report only the positive
# # ones
# sobj_total_h.markers <- RunPrestoAll(data.combined, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
# 
# # save the table of all markers
# sobj_total_h.markers %>%
#   write_tsv("../../out/table/12_FindAllMarkers_harmonySkipIntegration_AllSoupX_01000_06000_15.tsv")
# 
# # pick the top 100 markers per cluster
# sobj_total_h.markers %>%
#   group_by(cluster) %>%
#   dplyr::slice(1:100) %>%
#   write_tsv("../../out/table/12_FindAllMarkers_harmonySkipIntegration_AllSoupX_01000_06000_15_top100.tsv")
# 
# sobj_total_h.markers %>%
#   group_by(cluster) %>%
#   dplyr::slice(1:100) %>%
#   filter(str_detect(gene,pattern = "^MT-",negate=T)) %>%
#   filter(str_detect(gene,pattern = "^RP[SL][[:digit:]]|^RPLP[[:digit:]]|^RPSA",negate=T)) %>%
#   filter(str_detect(gene,pattern = "^HB[^(P)]",negate=T)) %>%
#   write_tsv("../../out/table/12_FindAllMarkers_harmonySkipIntegration_AllSoupX_01000_06000_15_top100_noRIBOandMT.tsv")
# 
# # sobj_total_h.markers <- read_tsv("../../out/table/FindAllMarkers_harmonySkipIntegration_AllSoupX_01000_06000_15.tsv")
# 
# # try plotting the top markers
# top_specific_markers <- sobj_total_h.markers %>%
#   # filter ribosomal and mt genes
#   filter(str_detect(gene,pattern = "^MT-",negate=T)) %>%
#   filter(str_detect(gene,pattern = "^RP[SL][[:digit:]]|^RPLP[[:digit:]]|^RPSA",negate=T)) %>%
#   filter(str_detect(gene,pattern = "^HB[^(P)]",negate=T)) %>%
#   group_by(cluster) %>%
#   top_n(3, avg_log2FC)
# 
# # And generate e.g. a dotplot:
# dittoSeq::dittoDotPlot(data.combined,
#                        vars = unique(top_specific_markers$gene), 
#                        group.by = "RNA_snn_res.0.5")+scale_color_viridis_c(option = "turbo",name="relative \nexpression")
# ggsave("../../out/plot/12_Ditto_harmonySkipIntegration_AllSoupX_01000_06000_15.pdf",width = 15,height = 5)
# 
# # draft annotation --------------------------------------------------------
# # Add the cell_id based on expert base annotaiton
# data.combined@meta.data <- data.combined@meta.data %>%
#   mutate(cell_id = case_when(RNA_snn_res.0.5 %in% c(6,2,13)~"ASTRO",
#                              RNA_snn_res.0.5 %in% c(3,5,7,8,10,11)~"NEU",
#                              RNA_snn_res.0.5 %in% c(1)~"OPC",
#                              RNA_snn_res.0.5 %in% c(12)~"PROG",
#                              RNA_snn_res.0.5 %in% c(4)~"OLIGO",
#                              RNA_snn_res.0.5 %in% c(9)~"MG",
#                              RNA_snn_res.0.5 %in% c(0)~"GLIA_IMM"))
# 
# # plot the two UMAPs before integration
# p12 <- DimPlot(object = data.combined, group.by = "cell_id", label = T,raster = T) + NoLegend()
# ggsave(plot=p12,"../../out/plot/12_UMAPCluster_harmonySkipIntegration_AllSoupX_01000_06000_15_annotation.pdf",width = 6,height = 5)
# 
# # confirm the annotation
# Idents(data.combined) <- "cell_id"
# test_short2 <- DotPlot(data.combined, features = shortlist_features_list, dot.scale = 8,cluster.idents = T) +
#   RotatedAxis()
# ggsave(plot = test_short2,"../../out/plot/12_Dotplot_harmonySkipIntegration_AllSoupX_01000_06000_15_annotation.pdf",width = 13,height = 5)
# 
# # proportion of cell per cellid
# df_summary_cellid <- data.combined@meta.data %>%
#   group_by(ID,cell_id) %>%
#   summarise(n = n()) %>%
#   group_by(ID) %>%
#   mutate(tot=sum(n)) %>%
#   ungroup() %>%
#   mutate(prop=n/tot)
# write_tsv(df_summary_cellid,"../../out/table/12_summary_harmonySkipIntegration_AllSoupX_01000_06000_15_cellid.tsv")
# 
# # define a convenient palette of colors
# show_col(hue_pal()(7))
# RColorBrewer::display.brewer.all()
# col_pal <- RColorBrewer::brewer.pal(name = "Paired",n = 7)
# # col_pal <- c("#E6E6E6","#ffff09","#c1ce08","#446d05","#053c03","#4D4D4D","#06a8ce","#033b6d","#ff0ed7","#9a0404")
# show_col(col_pal)
# 
# plot072 <- df_summary_cellid %>%
#   mutate(ID = factor(ID)) %>%
#   # mutate(treat = factor(treat,levels = c("Young","Adult","Old"))) %>%
#   ggplot(aes(x=cell_id,y=prop,fill=ID))+geom_col()+theme_bw()+
#   scale_fill_manual(values = col_pal)+
#   theme(axis.text.x = element_text(hjust = 1,angle = 45))
# ggsave(plot=plot072,"../../out/plot/12_summary_harmonySkipIntegration_AllSoupX_01000_06000_15_cellid.pdf",width = 7,height = 4)
# 
# plot082 <- df_summary_cellid %>%
#   mutate(ID = factor(ID)) %>%
#   ggplot(aes(x=cell_id,y=prop,fill=ID))+geom_col(position = "dodge")+theme_bw()+scale_fill_manual(values = col_pal)+
#   theme(axis.text.x = element_text(hjust = 1,angle = 45))
# ggsave(plot=plot082,"../../out/plot/12_summaryDodge_harmonySkipIntegration_AllSoupX_01000_06000_15_cellid.pdf",width = 8,height = 4)
# 
# # save the object ---------------------------------------------------------
# # save the object with the final annotation
# saveRDS(data.combined,"../../out/object/12_sobj_filter_harmony_manualAnnotation.rds")
# 
