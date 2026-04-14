# AIM ---------------------------------------------------------------------
# remove the cells from the problematic clusters, cluster 10 and 14.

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
# read in the original dataset from the last version round of the analysis
sobj_ref <- readRDS("../../out/object/data.combined_harmonySkipIntegration_AllSoupX_01000_06000_15.rds")

# filtering barcodes ------------------------------------------------------
# confirm the identity of the barcodes to be removed
DimPlot(sobj_ref,raster = T,label = T,group.by = "seurat_clusters")

# Martina decided to remove all the barcodes associated to the cluster 0 from RNA_snn_res.0.2
df_whitelist <- sobj_ref@meta.data %>%
  filter(seurat_clusters %in% c("10","14")) %>%
  rownames_to_column()

# number of cells to remove
dim(df_whitelist)

# save the table
df_whitelist %>%
  write_tsv("../../out/table/11_whitelist.tsv")

# cells to be removed
length(unique(c(df_whitelist$rowname)))
# dim(whitelist_ref)[1]+dim(whitelist_NEU)[1]+dim(whitelist_OLIGO)[1]

# cells to retain after filtering
dim(sobj_ref)[2] - length(unique(c(df_whitelist$rowname)))

# perform the filtering
# add the metadata for the filteirng
meta_ref <- sobj_ref@meta.data %>%
  rownames_to_column()

# pull the barcodes from the whitelist and add the whitelist column to the metadata
# length(whitelist_NEU$rowname)
# sum(meta_ref$rowname %in% whitelist_NEU$rowname)

# length(whitelist_ref$rowname)
# sum(meta_ref$rowname %in% whitelist_ref$rowname)

# define the filtering variable
meta_ref_full <- meta_ref %>%
  mutate(whitelist = case_when(rowname %in% c(df_whitelist$rowname)~0,
                               T~1))

# add the withelist ot the meta
sobj_ref$whitelist <- meta_ref_full$whitelist

# sanity check
sum(sobj_ref$whitelist)
dim(sobj_ref)[2] - length(unique(c(df_whitelist$rowname)))

# perform the filtering
sobj_filter <- subset(sobj_ref,subset = whitelist == 1)

# sanity check
dim(sobj_filter)[2]
dim(sobj_ref)[2] - length(unique(c(df_whitelist$rowname)))

DimPlot(sobj_filter,raster = T,label = T,group.by = "seurat_clusters")

# save the cleaned object -------------------------------------------------
saveRDS(sobj_filter,"../../out/object/11_sobj_filter.rds")

