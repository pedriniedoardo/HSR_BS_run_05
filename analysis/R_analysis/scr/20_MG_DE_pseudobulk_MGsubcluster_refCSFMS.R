# AIM ---------------------------------------------------------------------
# run the usual pseudobulk pipeline after having cleaned the samples for problematic clusters
# after chatting with Martina, we have decided to remove cluster 0 and 5 from res0.4 From the panel

# libraries ---------------------------------------------------------------
library(Seurat)
library(tidyverse)
library(scales)
library(ggrepel)
library(cowplot)
library(DESeq2)
library(RNAseqQC)
library(limma)
library(ashr)
library(magick)
library(UpSetR)
library(ComplexHeatmap)
library(pals)

# read in the final object ------------------------------------------------
#
scobj_all <- readRDS("../../out/object/12_sobj_filter_harmony_manualAnnotation.rds")

# plot the two UMAPs before integration
DimPlot(scobj_all,label = T,raster = T,group.by = "RNA_snn_res.0.4")
DimPlot(scobj_all,label = T,raster = T,group.by = "cell_id")

# wrangling ---------------------------------------------------------------
# explore the full meta
scobj_all@meta.data

# fix the name of the cell_id to avoid problems during the splitting process
scobj_all@meta.data$cell_id <- scobj_all@meta.data$cell_id %>%
  str_replace_all(pattern = "_","\\.")
scobj_all@meta.data$treat <- scobj_all@meta.data$treat %>%
  str_replace_all(pattern = "_","\\.")

# fix some of the column of the metadata to have a better separator
scobj_all@meta.data$id_donor_sample <- "CTRL4"

# filter the object
scobj_filter <- subset(scobj_all,subset = cell_id %in% c("MG"))

# check the expression of some contaminants
GOI <- c("SEMA5A","ROBO2","SEMA5B","ROBO1")
GOI <- c("CD86","CD40","SAMD9L","IFITM2","TNFAIP2")

test_all <- AverageExpression(scobj_all,features = GOI,group.by = c("id_donor_sample","treat", "cell_id")) %>%
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # remove the unassigned donors
  dplyr::select(-contains("unassigned")) %>% 
  pivot_longer(names_to = "sample",values_to = "avg",-gene)

table(test_all$sample)

p1 <- test_all %>%
  separate(sample,into = c("treat", "cell_id"),remove = F,sep = "_") %>%
  mutate(treat = str_remove_all(treat,pattern = "RNA.")) %>%
  filter(treat %in% c("BASELINE","CSF.MS","CSF.MS.TOLE")) %>%
  ggplot(aes(x=cell_id,y=avg,col=treat)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitterdodge(jitter.width = 0.1,dodge.width = 0.8),shape = 1) +
  facet_wrap(~gene,scales = "free",nrow = 1) +
  theme_cowplot() +
  theme(strip.background = element_blank())+
  ggtitle("Before filtering")

p2 <- test_all %>%
  separate(sample,into = c("treat", "cell_id"),remove = F,sep = "_") %>%
  mutate(treat = str_remove_all(treat,pattern = "RNA.")) %>%
  filter(treat %in% c("BASELINE","CSF.MS","CSF.MS.TOLE")) %>%
  ggplot(aes(x=treat,y=avg)) +
  geom_boxplot(outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.2),shape = 1) +
  facet_wrap(~gene,scales = "free",nrow = 1) +
  theme_cowplot() +
  theme(strip.background = element_blank(),axis.text.x = element_text(hjust = 1,angle = 45))+
  ggtitle("Before filtering")

p1/p2

# aggregate the expression per sample per treatment, donor and cell type
cts_sample_all <- AggregateExpression(object = scobj_filter,
                                      group.by = c("id_donor_sample","treat"),
                                      assays = 'RNA',
                                      slot = "counts",
                                      return.seurat = FALSE)

# MG processing -----------------------------------------------------------
# focus on the immune cells
# 1. Get counts matrix
counts_MG <- cts_sample_all$RNA %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # remove the unassigned donors
  dplyr::select(-contains("unassigned")) %>% 
  column_to_rownames("gene")

# 2. generate sample level metadata
colData_MG <- data.frame(samples = colnames(counts_MG)) %>%
  mutate(id_sample_short = "CTRL4") %>%
  separate(samples,into = c("treat"),remove = F,sep = "_") %>%
  mutate(treat_full = factor(treat,levels = c("BASELINE","CSF.MS","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.TOLE","CSF.MS.RAPA")))

# perform DESeq2 ----------------------------------------------------------
# build the model
treat_full <- colData_MG$treat_full
design_MG <- model.matrix(~ treat_full)
colnames(design_MG)[1] <- c("intercept")

# save the disign
saveRDS(design_MG,"../../out/object/20_design_MG_refBASELINE_MGsubslcuter.rds")

# Create DESeq2 object   
dds_MG <- DESeqDataSetFromMatrix(countData = counts_MG,
                                 colData = colData_MG,
                                 design = design_MG)

# filter
# filter at least 10 read per gene per sample
keep_MG <- edgeR::filterByExpr(counts(dds_MG), group = colData_MG$treat_full)
# keep_MG <- rowSums(counts(dds_MG)) >=10
dds_MG_filter <- dds_MG[keep_MG,]

dim(dds_MG)
dim(dds_MG_filter)

# scale the data
# with no replicates I have to set blind as T
vds_MG_filter <- vst(dds_MG_filter, blind = T)

# save the filtered object
saveRDS(dds_MG_filter,"../../out/object/20_dds_pseudobulk_MG_refBASELINE_MGsubcluster.rds")
saveRDS(vds_MG_filter,"../../out/object/20_vds_pseudobulk_MG_refBASELINE_MGsubcluster.rds")

# clustering samples ------------------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/20_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_MGsubcluster.pdf",width = 12,height = 8)
set.seed(26)
hm_MG <- plot_sample_clustering(vds_MG_filter,
                                anno_vars = c("treat_full"),
                                distance = "euclidean")
draw(hm_MG,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 30), "mm"))
dev.off()

# PCA ---------------------------------------------------------------------
plot_vsd_MG <- plotPCA(vds_MG_filter,
                       intgroup = c("id_sample_short","treat_full")) +
  theme_bw()

plot_vsd_MG$data %>%
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_full,shape=id_sample_short)) +
  geom_point(size =3,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])
ggsave("../../out/plot/20_PCA_pseudobulk_MG_refBASELINE_MGsubcluster.pdf",width = 8,height = 6)
