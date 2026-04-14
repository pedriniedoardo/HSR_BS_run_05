# AIM ---------------------------------------------------------------------
# the aim of the script is to count the senescent cells according to the SIT algorithm

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(scales)
library(ggrepel)
library(cowplot)

# read the data -----------------------------------------------------------
# read in the dataset
data.combined <- readRDS("../../out/object/100_MG_subcluster_HarmonySample.rds")
DimPlot(data.combined,label = T,raster = T,group.by = "RNA_snn_res.0.2")
DimPlot(data.combined,label = T,raster = T,group.by = "RNA_snn_res.0.2",split.by = "treat")

# pull the annotation derived from the SIT algorithm (generated from 00_test_SIT.R)
df_SIT <- read_tsv("../../out/table/100_meta_sobj_processed_SIT.tsv")

# merge the data
# add also the coordinates for the UMAP
meta_full <- data.combined@meta.data %>%
  rownames_to_column("rowname") %>%
  left_join(df_SIT %>%
              dplyr::select("rowname",
                            "KEGG_CELL_CYCLE","Cell_cycle_arrest_signatureK","REACTOME_CELL_CYCLE","Cell_cycle_arrest_signatureR","WP_CELL_CYCLE","Cell_cycle_arrest_signatureWP",
                            "Senescence_scoreK",
                            "Senescence_scoreWP",
                            "Senescence_scoreR",
                            "Senescence_scoreKQUANTILE",
                            "Senescence_scoreRQUANTILE",
                            "Senescence_scoreWPQUANTILE",
                            "SENEQUANTILE"),by = "rowname") %>%
  left_join(data.combined@reductions$umap@cell.embeddings %>%
              data.frame() %>%
              rownames_to_column("rowname"),by = "rowname")

# summarise the full metadata
dim(meta_full)
dim(data.combined)

meta_full %>%
  group_by(SENEQUANTILE) %>%
  summarise(n = n()) %>%
  mutate(tot = sum(n)) %>%
  mutate(prop = n/tot)

# per treatment
meta_full %>%
  group_by(treat,SENEQUANTILE) %>%
  summarise(n = n()) %>%
  mutate(tot = sum(n)) %>%
  mutate(prop = n/tot)

# use the sema criterion used with the senmayo approach
# test_summary_cellID <- df_modules_cellID %>% 
#   filter(signature %in% x) %>% 
#   left_join(df_90_cellID2,c("expertAnno.l1","signature")) %>% 
#   mutate(sen = case_when(signature_score1>thr~1,
#                          T~0)) %>% 
#   group_by(signature,orig.ident,origin,disease,expertAnno.l1,sen) %>% 
#   summarise(n = n()) %>% 
#   ungroup() %>% 
#   group_by(signature,orig.ident,origin,disease,expertAnno.l1) %>% 
#   mutate(tot = sum(n)) %>% 
#   ungroup() %>% 
#   mutate(prop = n/tot)

# fill with 0 for the combination without senescent cells
# in this case there is only one donor
enumeration_cellID_ref <- crossing(treat = unique(meta_full$treat),
                                   clone = unique(meta_full$clone),
                                   seurat_clusters = unique(meta_full$RNA_snn_res.0.2),
                                   SENEQUANTILE = unique(meta_full$SENEQUANTILE))

enumeration_cellID <- meta_full %>%
  group_by(treat,clone, seurat_clusters = RNA_snn_res.0.2,SENEQUANTILE) %>%
  summarise(n = n())

enumeration_cellID_full <- left_join(enumeration_cellID_ref,enumeration_cellID,by = c("treat","clone","seurat_clusters","SENEQUANTILE")) %>%
  # fill the NA with 0
  mutate(n = case_when(is.na(n)~0,
                       T~n)) |> 
  group_by(treat,clone,seurat_clusters) %>%
  mutate(tot = sum(n)) %>%
  ungroup() %>%
  mutate(prop = n/tot) %>%
  # mutate(pathology_class = factor(pathology_class,levels = c("CX_Ctrl","CX_Demye","CX_Mye","WM_Ctrl","WM_NAWM","WM_CI","WM_CA","WM_Core"))) %>%
  mutate(signature ="SIT")

enumeration_cellID_full %>% 
  write_tsv("../../out/table/100_enumeration_SIT_donor_full_seuratClusters.tsv")

# plot the data to show the proportions of senescent cells per condition
# remove the uassigned
enumeration_cellID_full %>%
  # filter(expertAnno.l1 %in% c(3,5,11)) %>%
  filter(SENEQUANTILE == "YES",
         !clone %in% c("unassigned")) %>% 
  # filter(signature %in% c("CLASSICAL_SASP","Induces","Inhibits","SAEPHIA_CURATED_SASP","senmayo")) %>% 
  # ggplot(aes(x=pathology_class,y=prop,col=origin,label=orig.ident)) +
  ggplot(aes(x=treat,y=prop)) +
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),shape=1) +
  # geom_text_repel()+
  # facet_grid(signature~expertAnno.l1,scales = "free")+
  facet_wrap(signature~seurat_clusters,scales = "free")+
  theme_bw()+
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(angle = 0))+
  # geom_hline(yintercept = 0.1,linetype="dotted",col="black")+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))
ggsave("../../out/plot/100_enumeration_SIT.pdf",width = 12,height =8)

# -------------------------------------------------------------------------
enumeration_cellID_ref2 <- crossing(treat = unique(meta_full$treat),
                                    clone = unique(meta_full$clone),
                                    SENEQUANTILE = unique(meta_full$SENEQUANTILE))

enumeration_cellID2 <- meta_full %>%
  group_by(treat, clone,SENEQUANTILE) %>%
  summarise(n = n())

enumeration_cellID_full2 <- left_join(enumeration_cellID_ref2,enumeration_cellID2,by = c("treat","clone","SENEQUANTILE")) %>%
  # fill the NA with 0
  mutate(n = case_when(is.na(n)~0,
                       T~n)) |> 
  group_by(treat,clone) %>%
  mutate(tot = sum(n)) %>%
  ungroup() %>%
  mutate(prop = n/tot) %>%
  # mutate(pathology_class = factor(pathology_class,levels = c("CX_Ctrl","CX_Demye","CX_Mye","WM_Ctrl","WM_NAWM","WM_CI","WM_CA","WM_Core"))) %>%
  mutate(signature ="SIT")

enumeration_cellID_full2 %>% 
  write_tsv("../../out/table/100_enumeration_SIT_donor_full_clone.tsv")

# plot the data to show the proportions of senescent cells per condition
# remove the uassigned
enumeration_cellID_full2 %>%
  # filter(expertAnno.l1 %in% c(3,5,11)) %>%
  filter(SENEQUANTILE == "YES",
         !clone %in% c("unassigned")) %>% 
  # filter(signature %in% c("CLASSICAL_SASP","Induces","Inhibits","SAEPHIA_CURATED_SASP","senmayo")) %>% 
  # ggplot(aes(x=pathology_class,y=prop,col=origin,label=orig.ident)) +
  ggplot(aes(x=treat,y=prop)) +
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),shape=1) +
  # geom_text_repel()+
  # facet_grid(signature~expertAnno.l1,scales = "free")+
  facet_wrap(~signature,scales = "free")+
  theme_bw()+
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(angle = 0))+
  # geom_hline(yintercept = 0.1,linetype="dotted",col="black")+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))
ggsave("../../out/plot/100_enumeration_SIT_clone.pdf",width = 6,height =4)

# try plot UMAPs for SIT --------------------------------------------------
meta_full %>%
  arrange(SENEQUANTILE) %>%
  # mutate(pathology_class = factor(pathology_class,levels = c("CX_Ctrl","CX_Demye","CX_Mye","WM_Ctrl","WM_NAWM","WM_CI","WM_CA","WM_Core"))) %>%
  ggplot(aes(x=UMAP_1,y=UMAP_2,col=SENEQUANTILE))+
  geom_point(alpha=0.1,size=0.1)+scale_color_manual(values = c("gray","red"))+
  facet_grid(SENEQUANTILE~treat)+
  theme_void() +
  guides(color = guide_legend(override.aes = list(size=1,alpha=1)))+
  theme(strip.background = element_blank())
ggsave(paste0("../../out/plot/100_sobj_processed_SIT_split.pdf"),width = 16,height = 2)

# # balance the number of cells per sample
# # what is the minimum nuber of cells per pathology
# meta_full %>% group_by(treat) %>% summarise(n = n())
# 
# set.seed(2144)
# meta_full %>%
#   group_by(treat) %>%
#   sample_n(57) %>%
#   arrange(SENEQUANTILE) %>%
#   # mutate(pathology_class = factor(pathology_class,levels = c("CX_Ctrl","CX_Demye","CX_Mye","WM_Ctrl","WM_NAWM","WM_CI","WM_CA","WM_Core"))) %>%
#   ggplot(aes(x=UMAP_1,y=UMAP_2,col=SENEQUANTILE))+
#   geom_point(alpha=0.2,size=0.1)+scale_color_manual(values = c("gray","red"))+
#   facet_grid(SENEQUANTILE~treat)+
#   theme_void() +
#   guides(color = guide_legend(override.aes = list(size=1,alpha=1)))+
#   theme(strip.background = element_blank())
# ggsave("../../out/plot/UMAP_SIT_donor_full_capped_seuratCluster.pdf",width = 16,height = 4)

meta_full %>%
  filter(treat %in% c("CSF.MS","CSF.MS_TOLE")) %>%
  ggplot(aes(x=UMAP_1,y=UMAP_2,col=SENEQUANTILE))+
  geom_point(alpha=0.5,size=0.1)+scale_color_manual(values = c("gray","red"))+
  facet_grid(treat~run)+
  theme_void() +
  guides(color = guide_legend(override.aes = list(size=1,alpha=1)))+
  theme(strip.background = element_blank())
