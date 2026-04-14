# AIM ---------------------------------------------------------------------
# compare the subclustering with the original object

# LIBRARIES ---------------------------------------------------------------
library(scater)
library(Seurat)
library(tidyverse)
library(robustbase)
# library(SeuratData)
library(patchwork)
library(harmony)
library(ggrepel)
library(ComplexHeatmap)

# read in the data --------------------------------------------------------
# read in the cells from run 02
# remove the cells from the TBHP samples
sobj_run03 <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_batch_2023/out/object/sobj_processed_donor.rds") %>%
  subset(subset = treat != "TBHP")
DimPlot(sobj_run03,raster = T,group.by = "expertAnno.l1")

# read in the subcluster
sobj_MG <- readRDS("../../out/object/110_MG_subcluster_HarmonySample_clean.rds")
DimPlot(sobj_MG,group.by = "RNA_snn_res.0.2")

# wrangling ---------------------------------------------------------------
# add the rename cluster Id from the res 0.3 to the original object
meta_test_subcluster <- sobj_MG@meta.data %>%
  filter(run == "run_03") %>%
  dplyr::select(clu_MG_sub = RNA_snn_res.0.2,barcode)

# add the annotation from the cubsluster to the original object
sobj_run03@meta.data$test_cluster <- sobj_run03@meta.data %>%
  left_join(meta_test_subcluster,by = c("full_barcode" = "barcode")) %>%
  mutate(test_cluster = case_when(is.na(clu_MG_sub) & expertAnno.l1 != "MG"~expertAnno.l1,
                                  is.na(clu_MG_sub) & expertAnno.l1 == "MG"~"MG_cleaned",
                                  T~clu_MG_sub)) %>%
  pull(test_cluster)

# make the plotting
shortlist_features_list_long <- list(
  IMMUNE = c("LYVE1","CD163","MRC1","LINGO1","HSPA1A","MOBP","CD22","CD83","HIF1A","VEGFA","SOD1","TREM2","CX3CR1","P2RY12","C3","CSF1R", "CD74", "RUNX1","C1QB","PTPRC","AIF1","HLA-DRA","TYROBP"),
  OLIGOLINEAGE = c("PLP1","MOG","PPP1R16B","TNS3","HMGB1","CD81","B2M","C1QL1","HLA-A","HLA-C","NLGN4X","OLIG1","OLIG2","CSPG4", "PDGFRA", "SOX6", "SOX10", "MBP","MAG"),
  ASTRO = c("AQP4", "GFAP", "CD44", "AQP1", "VIM","APOE", "VCAN", "STAT3", "ABCA1", "TNC", "SDC4","SLC1A2","S100B"),
  NEURONS = c("GAD2", "PVALB", "SV2C", "VIP", "TLE4", "CUX2", "THY1", "SLC17A7", "NRGN", "SATB2", "RORB", "SST", "STX1A", "STX1B", "SYP", "TH", "NEFL","SYT1")
)

# plot the shortlisted feature per cluster
# notice that this is done only on the subset of the young (control) cells
# source image
test_long_run03 <- DotPlot(sobj_run03,
                           features = shortlist_features_list_long,
                           dot.scale = 8,
                           cluster.idents = T,
                           group.by = "expertAnno.l1") +
  RotatedAxis() +
  labs(title = "full run 03 expertAnno.l1")+
  theme(strip.text = element_text(angle = 90))

# generate the ggplot object
# force the order suggested by matrina
df_test_run03 <- lapply(shortlist_features_list_long,function(x){
  test_long_run03$data %>% 
    filter(features.plot %in% x)
}) %>% 
  bind_rows(.id = "cell_type")

# plot mapping radius
test_long_run03_alt <- df_test_run03 %>%
  # force the order
  mutate(id = factor(id,levels = c("MG","NEU","ASTRO","OLIGO","OPC","GLIA_IMM","PROG"))) %>% 
  mutate(cell_type = factor(cell_type,levels = c("IMMUNE","NEURONS","ASTRO","OLIGOLINEAGE"))) %>% 
  ggplot(aes(x = features.plot,y = id)) +
  geom_point(aes(size = pct.exp, col = avg.exp.scaled))+
  scale_radius(range = c(0, 8)) +
  facet_grid(~cell_type,scales = "free",space = "free")+
  theme_cowplot()+
  theme(strip.background = element_blank(),axis.text.x = element_text(hjust = 1,angle = 90),strip.text = element_text(hjust = 0,angle = 90))+
  scale_color_gradient(low = "lightgrey",high = "blue")

#
test_long_subMG <- DotPlot(sobj_MG,
                           features = shortlist_features_list_long,
                           dot.scale = 8,
                           cluster.idents = T,
                           group.by = "RNA_snn_res.0.2") +
  RotatedAxis() +
  labs(title = "MG subset res 0.2")+
  theme(strip.text = element_text(angle = 90))

# generate the ggplot object
# force the order suggested by matrina
df_test_subMG <- lapply(shortlist_features_list_long,function(x){
  test_long_subMG$data %>% 
    filter(features.plot %in% x)
}) %>% 
  bind_rows(.id = "cell_type")

# plot mapping radius
test_long_subMG_alt <- df_test_subMG %>%
  # force the order
  # mutate(id = factor(id,levels = c("MG","NEU","ASTRO","OLIGO","OPC","GLIA_IMM","PROG"))) %>% 
  mutate(cell_type = factor(cell_type,levels = c("IMMUNE","NEURONS","ASTRO","OLIGOLINEAGE"))) %>% 
  ggplot(aes(x = features.plot,y = id)) +
  geom_point(aes(size = pct.exp, col = avg.exp.scaled))+
  scale_radius(range = c(0, 8)) +
  facet_grid(~cell_type,scales = "free",space = "free")+
  theme_cowplot()+
  theme(strip.background = element_blank(),axis.text.x = element_text(hjust = 1,angle = 90),strip.text = element_text(hjust = 0,angle = 90))+
  scale_color_gradient(low = "lightgrey",high = "blue")

#
test_long_run032 <- DotPlot(sobj_run03,
                            features = shortlist_features_list_long,
                            dot.scale = 8,
                            cluster.idents = T,
                            group.by = "test_cluster") +
  RotatedAxis() +
  labs(title = "run 03 with MG subcluster clean1")+
  theme(strip.text = element_text(angle = 90))

# generate the ggplot object
# force the order suggested by matrina
df_test_run032 <- lapply(shortlist_features_list_long,function(x){
  test_long_run032$data %>% 
    filter(features.plot %in% x)
}) %>% 
  bind_rows(.id = "cell_type")

# plot mapping radius
test_long_run032_alt <- df_test_run032 %>%
  # force the order
  mutate(id = factor(id,levels = c("0","2","1","4","3","5","MG_cleaned","NEU","ASTRO","OLIGO","OPC","GLIA_IMM","PROG"))) %>% 
  mutate(cell_type = factor(cell_type,levels = c("IMMUNE","NEURONS","ASTRO","OLIGOLINEAGE"))) %>% 
  ggplot(aes(x = features.plot,y = id)) +
  geom_point(aes(size = pct.exp, col = avg.exp.scaled))+
  scale_radius(range = c(0, 8)) +
  facet_grid(~cell_type,scales = "free",space = "free")+
  theme_cowplot()+
  theme(strip.background = element_blank(),axis.text.x = element_text(hjust = 1,angle = 90),strip.text = element_text(hjust = 0,angle = 90))+
  scale_color_gradient(low = "lightgrey",high = "blue")

ggsave(plot = (test_long_run03_alt / test_long_subMG_alt / test_long_run032_alt),"../../out/plot/114_DotplotLong.pdf",width = 20,height = 18)
