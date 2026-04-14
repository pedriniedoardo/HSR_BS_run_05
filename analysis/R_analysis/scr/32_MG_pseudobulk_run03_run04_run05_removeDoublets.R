# AIM ---------------------------------------------------------------------
# rerun the full pseudobulk analysis with a focus on the removal of doublets
# remove the TBHP condition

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
library(scales)
library(patchwork)
library(enrichR)

# produce the table for the different runs --------------------------------
# read in run 05
scobj_run05 <- readRDS("../../out/object/12_sobj_filter_harmony_manualAnnotation.rds")

# plot the two UMAPs before integration
DimPlot(scobj_run05,label = T,raster = T,group.by = "cell_id")

# fix the name of the cell_id to avoid problems during the splitting process
scobj_run05@meta.data$expertAnno.l1 <- scobj_run05@meta.data$cell_id %>%
  str_replace_all(pattern = "_","\\.")
scobj_run05@meta.data$treat_full <- scobj_run05@meta.data$treat %>%
  str_replace_all(pattern = "_","\\.")

# fix some of the column of the metadata to have a better separator
scobj_run05@meta.data$id_donor_sample <- "CTRL4"
scobj_run05@meta.data$harmonized_donor2 <- "CTRL4"
scobj_run05@meta.data$run <- "run05"

# aggregate the expression per sample per treatment, donor and cell type
cts_sample_all_run05 <- AggregateExpression(object = scobj_run05,
                                            group.by = c("id_donor_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),
                                            assays = 'RNA',
                                            slot = "counts",
                                            return.seurat = FALSE)

# remove the sc object not needed anymore
remove(scobj_run05)
gc()

# read in run 04
scobj_run04 <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_run_04/out/object/sobj_processed_donor.rds")
DimPlot(scobj_run04,label = T,raster = T,group.by = "seurat_clusters")
DimPlot(scobj_run04,label = T,raster = T,group.by = "expertAnno.l1")
DimPlot(scobj_run04,label = T,raster = T,group.by = "treat_full")

# wrangling
# explore the full meta
scobj_run04@meta.data

# fix some of the column of the metadata to have a better separator
scobj_run04@meta.data$id_donor_sample <- str_replace_all(scobj_run04@meta.data$id_donor_sample,pattern = "_","\\.")
scobj_run04@meta.data$treat_full <- str_replace_all(scobj_run04@meta.data$treat_full,pattern = "_","\\.")
scobj_run04@meta.data$run <- "run04"

# aggregate the expression per sample per treatment, donor and cell type
cts_sample_all_run04 <- AggregateExpression(object = scobj_run04,
                                            group.by = c("id_donor_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),
                                            assays = 'RNA',
                                            slot = "counts",
                                            return.seurat = FALSE)
# remove the sc object not needed anymore
remove(scobj_run04)
gc()

# read in run 03
scobj_run03 <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_batch_2023/out/object/sobj_processed_donor.rds")
DimPlot(scobj_run03,label = T,raster = T,group.by = "seurat_clusters")
DimPlot(scobj_run03,label = T,raster = T,group.by = "expertAnno.l1")
DimPlot(scobj_run03,label = T,raster = T,group.by = "treat_full")

# wrangling
# explore the full meta
scobj_run03@meta.data

# fix some of the column of the metadata to have a better separator
scobj_run03@meta.data$run <- "run03"

# aggregate the expression per sample per treatment, donor and cell type
cts_sample_all_run03 <- AggregateExpression(object = scobj_run03,
                                            group.by = c("id_sample_short","harmonized_donor2","treat_full", "expertAnno.l1","run"),
                                            assays = 'RNA',
                                            slot = "counts",
                                            return.seurat = FALSE)

# remove the sc object not needed anymore
remove(scobj_run03)
gc()

# MG processing -----------------------------------------------------------
# focus on the immune cells
# 1. Get counts matrix
counts_MG_run03 <- cts_sample_all_run03$RNA %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # pull only the MG cells
  dplyr::select("gene",contains("MG")) %>% 
  # remove the unassigned donors
  dplyr::select(-contains(c("unassigned","doublet","TBHP"))) %>% 
  column_to_rownames("gene")
# add the label to track the run
colnames(counts_MG_run03) <- paste0(colnames(counts_MG_run03),"_run03")

counts_MG_run04 <- cts_sample_all_run04$RNA %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # pull only the MG cells
  dplyr::select("gene",contains("MG")) %>% 
  # remove the unassigned donors
  dplyr::select(-contains(c("unassigned","doublet"))) %>% 
  column_to_rownames("gene")
# add the label to track the run
colnames(counts_MG_run04) <- paste0(colnames(counts_MG_run04),"_run04")

counts_MG_run05 <- cts_sample_all_run05$RNA %>% 
  data.frame() %>% 
  rownames_to_column("gene") %>% 
  # pull only the MG cells
  dplyr::select("gene",contains("MG")) %>% 
  # remove the unassigned donors
  dplyr::select(-contains(c("unassigned","doublet"))) %>% 
  column_to_rownames("gene")
# add the label to track the run
colnames(counts_MG_run05) <- paste0("CTRL4",str_sub(colnames(counts_MG_run05),start = 1,end = -4),"_CTRL4_",colnames(counts_MG_run05),"_run05")

# join the two tables make an inner join to so drop the non common genes
counts_MG_full <- inner_join(counts_MG_run03 %>%
                               rownames_to_column("gene"),
                             counts_MG_run04 %>%
                               rownames_to_column("gene"),by = "gene") %>%
  inner_join(counts_MG_run05 %>%
               rownames_to_column("gene"),by = "gene") %>%
  column_to_rownames("gene")

# compare the dimensions
dim(counts_MG_run03)
dim(counts_MG_run04)
dim(counts_MG_run05)
dim(counts_MG_full)

# 2. generate sample level metadata
colData_MG_full <- data.frame(samples = colnames(counts_MG_full)) %>%
  separate(samples,into = c("id_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),remove = F,sep = "_") %>%
  mutate(treat_full = factor(treat_full) %>%
           fct_relevel("BASELINE"))

# perform DESeq2 ----------------------------------------------------------
# build the model
treat_full <- colData_MG_full$treat_full
batch <- colData_MG_full$run
design_MG <- model.matrix(~ batch + treat_full)
colnames(design_MG)[1] <- c("intercept")
# save the disign
saveRDS(design_MG,"../../out/object/32_design_MG_refBASELINE_run03_run04_run05_DoubletsRemove.rds")

# Create DESeq2 object   
dds_MG <- DESeqDataSetFromMatrix(countData = counts_MG_full,
                                 colData = colData_MG_full,
                                 design = design_MG)

# filter
# filter at least 10 read per gene per sample
keep_MG <- edgeR::filterByExpr(counts(dds_MG), group = colData_MG_full$treat_full)
# keep_MG <- rowSums(counts(dds_MG)) >=10
dds_MG_filter <- dds_MG[keep_MG,]

dim(dds_MG)
dim(dds_MG_filter)

# scale the data
vds_MG_filter <- vst(dds_MG_filter, blind = F)

saveRDS(dds_MG_filter,"../../out/object/32_dds_MG_filter.rds")
saveRDS(vds_MG_filter,"../../out/object/32_vds_MG_filter.rds")

# clustering samples ------------------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/32_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubletsRemove.pdf",width = 20,height = 12)
set.seed(26)
hm_MG <- plot_sample_clustering(vds_MG_filter,
                                anno_vars = c("treat_full","harmonized_donor2","run"),
                                distance = "euclidean")
draw(hm_MG,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 40), "mm"))
dev.off()

# PCA ---------------------------------------------------------------------
plot_vsd_MG <- plotPCA(vds_MG_filter,
                       intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

# fix the labels according to martina indication
df_plot_PCA <- plot_vsd_MG$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))
# fix the colors
# set the costum colors
myColors <- alphabet(length(unique(df_plot_PCA$treat_martina)))
names(myColors) <- unique(df_plot_PCA$treat_martina)
show_col(myColors)
custom_scale_color <- scale_color_manual(values = myColors)

# df_LUT_color <- data.frame(color_id,treat_martina = unique(df_plot_PCA$treat_martina))
# 
# df_plot_PCA_full <- left_join(df_plot_PCA,df_LUT_color,by = "treat_martina")

df_plot_PCA %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2]) +
  custom_scale_color

# all sample no batch correction
p1 <- df_plot_PCA %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2]) +
  custom_scale_color +
  ggtitle("All")

# make one with only the stimuli
# CSF.MS.ALA  CSF.MS.DAS  CSF.MS.IBU CSF.MS.RAPA CSF.MS.TOLE IgG.TOLE      myelin 
p2 <- df_plot_PCA %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","Fe","IgG","myelin")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("Stimuli")

# make one CSF and drugs
# Fe    myelin 
p3 <- df_plot_PCA %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","IgG","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.RAPA","CSF.MS.TOLE","IgG.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG$labels[1]) + xlab(plot_vsd_MG$labels[2])+
  custom_scale_color +
  ggtitle("Drug")

# plot the panel
p1 + p2 + p3 + plot_annotation("No batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemove.pdf",width = 21,height = 6)

# try to remove the batch
vds_MG_filter_batch <- vds_MG_filter

mat <- assay(vds_MG_filter)
mat_batch <- limma::removeBatchEffect(mat, vds_MG_filter$run)
assay(vds_MG_filter_batch) <- mat_batch

saveRDS(vds_MG_filter_batch,"../../out/object/32_vds_MG_filter_batch.rds")

# plotPCA(vsd)

plot_vsd_MG_batch <- plotPCA(vds_MG_filter_batch,
                             intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

df_plot_PCA_batch <- plot_vsd_MG_batch$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))

df_plot_PCA_batch %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2]) +
  custom_scale_color

# all sample no batch correction
p11 <- df_plot_PCA_batch %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2]) +
  custom_scale_color +
  ggtitle("All")

# make one with only the stimuli
p21 <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","Fe","IgG","myelin")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("Stimuli")

# make one CSF and drugs
p31 <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","IgG","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.RAPA","CSF.MS.TOLE","IgG.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("Drug")

# plot the panel
p11 + p21 + p31 + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemoveBatchCorrection.pdf",width = 21,height = 6)

# martina asked to produce another plot
pSTIMULI <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI")

pSTIMULI_DRUG <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.RAPA","CSF.MS.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI AND DRUGS")

# plot the panel
pSTIMULI + pSTIMULI_DRUG + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemoveBatchCorrection_Martina.pdf",width = 14,height = 6)

# split by run this panel
df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.RAPA","CSF.MS.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  facet_wrap(~run) +
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI AND DRUGS")+
  theme(strip.background = element_blank())

# martina sked to remove the TOLE samples from run 04
# martina asked to produce another plot
pSTIMULI2 <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI")

pSTIMULI_DRUG2 <- df_plot_PCA_batch %>%
  filter(!(treat_full == "CSF.MS.TOLE" & run == "run04")) %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.RAPA","CSF.MS.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI AND DRUGS")

# plot the panel
pSTIMULI2 + pSTIMULI_DRUG2 + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemoveBatchCorrection_Martina2.pdf",width = 14,height = 6)

# test minimal sample list 01 ---------------------------------------------
LUT_sample <- df_plot_PCA_batch %>%
  filter(!(treat_full == "CSF.MS.TOLE" & run == "run04")) %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.RAPA","CSF.MS.TOLE"))

# join the two tables make an inner join to so drop the non common genes
counts_MG_full_minimal <- inner_join(counts_MG_run03 %>%
                                       rownames_to_column("gene"),
                                     counts_MG_run04 %>%
                                       rownames_to_column("gene"),by = "gene") %>%
  inner_join(counts_MG_run05 %>%
               rownames_to_column("gene"),by = "gene") %>%
  column_to_rownames("gene") %>%
  dplyr::select(LUT_sample$name)

# compare the dimensions
dim(counts_MG_full_minimal)

# 2. generate sample level metadata
colData_MG_full_minimal <- data.frame(samples = colnames(counts_MG_full_minimal)) %>%
  separate(samples,into = c("id_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),remove = F,sep = "_") %>%
  mutate(treat_full = factor(treat_full) %>%
           fct_relevel("BASELINE"))

# perform DESeq2 minimal 01 -----------------------------------------------
# build the model
treat_full_minimal <- colData_MG_full_minimal$treat_full
batch_minimal <- colData_MG_full_minimal$run
design_MG_minimal <- model.matrix(~ batch_minimal + treat_full_minimal)
colnames(design_MG_minimal)[1] <- c("intercept")
# save the disign
saveRDS(design_MG_minimal,"../../out/object/32_design_MG_refBASELINE_run03_run04_run05_DoubletsRemove_minimal.rds")

# Create DESeq2 object   
dds_MG_minimal <- DESeqDataSetFromMatrix(countData = counts_MG_full_minimal,
                                         colData = colData_MG_full_minimal,
                                         design = design_MG_minimal)

# filter
# filter at least 10 read per gene per sample
keep_MG_minimal <- edgeR::filterByExpr(counts(dds_MG_minimal), group = colData_MG_full_minimal$treat_full)
# keep_MG <- rowSums(counts(dds_MG)) >=10
dds_MG_filter_minimal <- dds_MG_minimal[keep_MG_minimal,]

dim(dds_MG_minimal)
dim(dds_MG_filter_minimal)

# scale the data
vds_MG_filter_minimal <- vst(dds_MG_filter_minimal, blind = F)

saveRDS(dds_MG_filter_minimal,"../../out/object/32_dds_MG_filter_minimal.rds")
saveRDS(vds_MG_filter_minimal,"../../out/object/32_vds_MG_filter_minimal.rds")

# clustering samples minimal 01 -------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/32_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubletsRemove_minimal.pdf",width = 20,height = 12)
set.seed(26)
hm_MG_minimal <- plot_sample_clustering(vds_MG_filter_minimal,
                                        anno_vars = c("treat_full","harmonized_donor2","run"),
                                        distance = "euclidean")
draw(hm_MG_minimal,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 40), "mm"))
dev.off()

# PCA minimal 01 ----------------------------------------------------------
plot_vsd_MG_minimal <- plotPCA(vds_MG_filter_minimal,
                               intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

# fix the labels according to martina indication
df_plot_PCA_minimal <- plot_vsd_MG_minimal$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))
# fix the colors
# set the costum colors
myColors_minimal <- alphabet(length(unique(df_plot_PCA_minimal$treat_martina)))
names(myColors_minimal) <- unique(df_plot_PCA_minimal$treat_martina)
show_col(myColors_minimal)
custom_scale_color_minimal <- scale_color_manual(values = myColors_minimal)

# df_LUT_color <- data.frame(color_id,treat_martina = unique(df_plot_PCA$treat_martina))
# 
# df_plot_PCA_full <- left_join(df_plot_PCA,df_LUT_color,by = "treat_martina")

df_plot_PCA_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_minimal$labels[1]) + xlab(plot_vsd_MG_minimal$labels[2]) +
  custom_scale_color

# try to remove the batch
vds_MG_filter_batch_minimal <- vds_MG_filter_minimal

mat_minimal <- assay(vds_MG_filter_minimal)
mat_batch_minimal <- limma::removeBatchEffect(mat_minimal, vds_MG_filter_minimal$run)
assay(vds_MG_filter_batch_minimal) <- mat_batch_minimal

saveRDS(vds_MG_filter_batch_minimal,"../../out/object/32_vds_MG_filter_batch_minimal.rds")

# plotPCA(vsd)

plot_vsd_MG_batch_minimal <- plotPCA(vds_MG_filter_batch_minimal,
                                     intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

df_plot_PCA_batch_minimal <- plot_vsd_MG_batch_minimal$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))

df_plot_PCA_batch_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2]) +
  custom_scale_color

# martina asked to produce another plot
pSTIMULI_minimal <- df_plot_PCA_batch_minimal %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI")

pSTIMULI_DRUG_minimal <- df_plot_PCA_batch_minimal %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS.ALA","CSF.MS.DAS","CSF.MS.IBU","CSF.MS.RAPA","CSF.MS.TOLE")) %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2])+
  custom_scale_color +
  ggtitle("STIMULI AND DRUGS")

# plot the panel
pSTIMULI_minimal + pSTIMULI_DRUG_minimal + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemoveBatchCorrection_Martina_minimal.pdf",width = 14,height = 6)

# explore the loadings minimal 01 -----------------------------------------
# replicate the plotting output using prcomp
# extrac the matrix from the object
object <- assay(vds_MG_filter_batch_minimal)

# calculate the variance for each gene 
rv <- rowVars(object) 

# select the ntop genes by variance 
select <- order(rv, decreasing=TRUE)[seq_len(min(500, length(rv)))] 

# perform a PCA on the data in assay(x) for the selected genes 
pca <- prcomp(t(object[select,])) 

# the contribution to the total variance for each component 
percentVar <- pca$sdev^2 / sum( pca$sdev^2 ) 

# confirm the plotting
pca$x %>% 
  data.frame() %>% 
  ggplot(aes(x=PC1,y=PC2))+geom_point()

# extract the loadings
df_loadings <- pca$rotation %>%
  data.frame() %>%
  rownames_to_column("features")

# pull the top 50 genes per direction
PC1_pos <- df_loadings %>%
  select(features,PC1) %>%
  slice_max(PC1,n=50)

PC1_neg <- df_loadings %>%
  select(features,PC1) %>%
  slice_min(PC1,n=50)

PC2_pos <- df_loadings %>%
  select(features,PC2) %>%
  slice_max(PC2,n=50)

PC2_neg <- df_loadings %>%
  select(features,PC2) %>%
  slice_min(PC2,n=50)

# plot the range of genes used to explore the loadings
df_loadings %>%
  select(features,PC1) %>%
  arrange(PC1) %>%
  ggplot(aes(x=PC1))+geom_histogram()+theme_bw()+labs(title = "loadings PC1") +
  geom_vline(xintercept = c(max(PC1_neg$PC1),min(PC1_pos$PC1)),col="red",linetype="dashed") +
  annotate("rect", xmin = -Inf, xmax = max(PC1_neg$PC1), ymin=0, ymax=Inf, alpha=0.1, fill="red")+
  annotate("rect", xmax = Inf, xmin = min(PC1_pos$PC1), ymin=0, ymax=Inf, alpha=0.1, fill="red")
ggsave("../../out/plot/32_histogram_loadings_PC1.pdf",width = 5,height = 3)

df_loadings %>%
  select(features,PC2) %>%
  arrange(PC2) %>%
  ggplot(aes(x=PC2))+geom_histogram()+theme_bw()+labs(title = "loadings PC1") +
  geom_vline(xintercept = c(max(PC2_neg$PC2),min(PC2_pos$PC2)),col="red",linetype="dashed") +
  annotate("rect", xmin = -Inf, xmax = max(PC2_neg$PC2), ymin=0, ymax=Inf, alpha=0.1, fill="red")+
  annotate("rect", xmax = Inf, xmin = min(PC2_pos$PC2), ymin=0, ymax=Inf, alpha=0.1, fill="red")
ggsave("../../out/plot/32_histogram_loadings_PC2.pdf",width = 5,height = 3)

# run enrichR on the two lists of genes
# EnrichR loadings minimal 01 ---------------------------------------------
dbs <- listEnrichrDbs()
# filter fo the db of interest
dbs %>%
  filter(str_detect(libraryName,pattern = "Atlas"))

dbs %>%
  filter(str_detect(libraryName,pattern = "Cell"))

dbs_db <- c("KEGG_2021_Human","MSigDB_Hallmark_2020","Reactome_2016","GO_Biological_Process_2023")

# query
list_genes_PC1 <- list(PC1_pos = PC1_pos$features,
                       PC1_neg = PC1_neg$features)

list_genes_PC2 <- list(PC2_pos = PC2_pos$features,
                       PC2_neg = PC2_neg$features)

# x <- list_res_tot_UP_filter$`DeMye_vs_Norm|clust_5`
list_enrichr_PC1 <- lapply(list_genes_PC1,function(x){
  genes <- x
  # out_enrich <- enrichr(genes, dbs_db,background = background,include_overlap=T)
  out_enrich <- enrichr(genes, dbs_db)
  
  # filter out the annotations without an output
  filter_out <- lapply(out_enrich,function(x){dim(x)[1]}) %>%
    unlist()
  
  out_enrich[filter_out>0] %>%
    bind_rows(.id = "annotation")
}) %>%
  bind_rows(.id = "comparison")

list_enrichr_PC2 <- lapply(list_genes_PC2,function(x){
  genes <- x
  # out_enrich <- enrichr(genes, dbs_db,background = background,include_overlap=T)
  out_enrich <- enrichr(genes, dbs_db)
  
  # filter out the annotations without an output
  filter_out <- lapply(out_enrich,function(x){dim(x)[1]}) %>%
    unlist()
  
  out_enrich[filter_out>0] %>%
    bind_rows(.id = "annotation")
}) %>%
  bind_rows(.id = "comparison")

list_enrichr_PC1 %>%
  write_tsv("../../out/table/32_enrichR_loadings_PC1.tsv")

list_enrichr_PC2 %>%
  write_tsv("../../out/table/32_enrichR_loadings_PC2.tsv")

plot_list_PC1 <- list_enrichr_PC1 %>%
  split(f = .$comparison)

plot_list_PC2 <- list_enrichr_PC2 %>%
  split(f = .$comparison)

# library(scales)
list_plot_PC1 <- pmap(list(plot_list_PC1,
                           names(plot_list_PC1)), function(x,y){
  x %>%
    group_by(annotation) %>%
    arrange(P.value) %>%
    dplyr::slice(1:10) %>%
    mutate(Term = str_sub(Term,start = 1,end = 30)) %>%
    mutate(Term = fct_reorder(Term, Combined.Score,.desc = F)) %>%
    # ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
    ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
    scale_color_gradientn(colors = c("red","blue"),
                          values = rescale(c(0,1)),
                          limits = c(0,0.2))+
    theme(strip.background = element_blank(),
          panel.border = element_rect(colour = "black", fill = NA))+
    ggtitle(y)
  # scale_color_gradient(low = "red",high = "blue")
  
  #ggsave(paste0("image/enrichR_out_",y,".pdf"),width = 7,height = 15)
})

wrap_plots(list_plot_PC1,nrow = 1)
ggsave("../../out/plot/32_enrichR_loadings_PC1.pdf",width = 12,height = 12,limitsize = FALSE)


list_plot_PC2 <- pmap(list(plot_list_PC2,
                           names(plot_list_PC2)), function(x,y){
                             x %>%
                               group_by(annotation) %>%
                               arrange(P.value) %>%
                               dplyr::slice(1:10) %>%
                               mutate(Term = str_sub(Term,start = 1,end = 30)) %>%
                               mutate(Term = fct_reorder(Term, Combined.Score,.desc = F)) %>%
                               # ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
                               ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
                               scale_color_gradientn(colors = c("red","blue"),
                                                     values = rescale(c(0,1)),
                                                     limits = c(0,0.2))+
                               theme(strip.background = element_blank(),
                                     panel.border = element_rect(colour = "black", fill = NA))+
                               ggtitle(y)
                             # scale_color_gradient(low = "red",high = "blue")
                             
                             #ggsave(paste0("image/enrichR_out_",y,".pdf"),width = 7,height = 15)
                           })

wrap_plots(list_plot_PC2,nrow = 1)
ggsave("../../out/plot/32_enrichR_loadings_PC2.pdf",width = 12,height = 12,limitsize = FALSE)

# test minimal sample list 02 ---------------------------------------------
LUT_sample <- df_plot_PCA_batch %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","IgG"))

# join the two tables make an inner join to so drop the non common genes
counts_MG_full_minimal <- inner_join(counts_MG_run03 %>%
                                       rownames_to_column("gene"),
                                     counts_MG_run04 %>%
                                       rownames_to_column("gene"),by = "gene") %>%
  inner_join(counts_MG_run05 %>%
               rownames_to_column("gene"),by = "gene") %>%
  column_to_rownames("gene") %>%
  dplyr::select(LUT_sample$name)

# compare the dimensions
dim(counts_MG_full_minimal)

# 2. generate sample level metadata
colData_MG_full_minimal <- data.frame(samples = colnames(counts_MG_full_minimal)) %>%
  separate(samples,into = c("id_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),remove = F,sep = "_") %>%
  mutate(treat_full = factor(treat_full) %>%
           fct_relevel("BASELINE"))

# perform DESeq2 minimal 02 -----------------------------------------------
# build the model
treat_full_minimal <- colData_MG_full_minimal$treat_full
batch_minimal <- colData_MG_full_minimal$run
design_MG_minimal <- model.matrix(~ batch_minimal + treat_full_minimal)
colnames(design_MG_minimal)[1] <- c("intercept")
# save the disign
saveRDS(design_MG_minimal,"../../out/object/32_design_MG_refBASELINE_run03_run04_run05_DoubletsRemove_minimal02.rds")

# Create DESeq2 object   
dds_MG_minimal <- DESeqDataSetFromMatrix(countData = counts_MG_full_minimal,
                                         colData = colData_MG_full_minimal,
                                         design = design_MG_minimal)

# filter
# filter at least 10 read per gene per sample
keep_MG_minimal <- edgeR::filterByExpr(counts(dds_MG_minimal), group = colData_MG_full_minimal$treat_full)
# keep_MG <- rowSums(counts(dds_MG)) >=10
dds_MG_filter_minimal <- dds_MG_minimal[keep_MG_minimal,]

dim(dds_MG_minimal)
dim(dds_MG_filter_minimal)

# scale the data
vds_MG_filter_minimal <- vst(dds_MG_filter_minimal, blind = F)

saveRDS(dds_MG_filter_minimal,"../../out/object/32_dds_MG_filter_minimal02.rds")
saveRDS(vds_MG_filter_minimal,"../../out/object/32_vds_MG_filter_minimal02.rds")

# clustering samples minimal 02 -------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/32_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubletsRemove_minimal02.pdf",width = 20,height = 12)
set.seed(26)
hm_MG_minimal <- plot_sample_clustering(vds_MG_filter_minimal,
                                        anno_vars = c("treat_full","harmonized_donor2","run"),
                                        distance = "euclidean")
draw(hm_MG_minimal,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 40), "mm"))
dev.off()

# PCA minimal 02 ----------------------------------------------------------
plot_vsd_MG_minimal <- plotPCA(vds_MG_filter_minimal,
                               intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

# fix the labels according to martina indication
df_plot_PCA_minimal <- plot_vsd_MG_minimal$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))
# fix the colors
# set the costum colors
myColors_minimal <- alphabet(length(unique(df_plot_PCA_minimal$treat_martina)))
names(myColors_minimal) <- unique(df_plot_PCA_minimal$treat_martina)
show_col(myColors_minimal)
custom_scale_color_minimal <- scale_color_manual(values = myColors_minimal)

# df_LUT_color <- data.frame(color_id,treat_martina = unique(df_plot_PCA$treat_martina))
# 
# df_plot_PCA_full <- left_join(df_plot_PCA,df_LUT_color,by = "treat_martina")

df_plot_PCA_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_minimal$labels[1]) + xlab(plot_vsd_MG_minimal$labels[2]) +
  # custom_scale_color
  custom_scale_color_minimal

# try to remove the batch
vds_MG_filter_batch_minimal <- vds_MG_filter_minimal

mat_minimal <- assay(vds_MG_filter_minimal)
mat_batch_minimal <- limma::removeBatchEffect(mat_minimal, vds_MG_filter_minimal$run)
assay(vds_MG_filter_batch_minimal) <- mat_batch_minimal

saveRDS(vds_MG_filter_batch_minimal,"../../out/object/32_vds_MG_filter_batch_minimal02.rds")

# plotPCA(vsd)

plot_vsd_MG_batch_minimal <- plotPCA(vds_MG_filter_batch_minimal,
                                     intgroup = c("treat_full","harmonized_donor2","run")) +
  theme_bw()

df_plot_PCA_batch_minimal <- plot_vsd_MG_batch_minimal$data %>%
  mutate(treat_martina = case_when(treat_full %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat_full %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat_full %in% c("CYTOlow","cytokine") ~ "cytokine",
                                   T ~ treat_full))

df_plot_PCA_batch_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2]) +
  # custom_scale_color
  custom_scale_color_minimal

# martina asked to produce another plot
pSTIMULI_minimal <- df_plot_PCA_batch_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2])+
  # custom_scale_color +
  custom_scale_color_minimal +
  ggtitle("STIMULI")

# highlith the run variable
pSTIMULI_minimal2 <- df_plot_PCA_batch_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_bw() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2])+
  # custom_scale_color +
  custom_scale_color_minimal +
  ggtitle("STIMULI")

# plot the panel
pSTIMULI_minimal + pSTIMULI_minimal2 + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemoveBatchCorrection_Martina_minimal02.pdf",width = 14,height = 6)


# remove grid -------------------------------------------------------------
pSTIMULI_minimal <- df_plot_PCA_batch_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_cowplot() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2])+
  # custom_scale_color +
  custom_scale_color_minimal +
  ggtitle("STIMULI")

# highlith the run variable
pSTIMULI_minimal2 <- df_plot_PCA_batch_minimal %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,shape=run)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  theme_cowplot() + ylab(plot_vsd_MG_batch_minimal$labels[1]) + xlab(plot_vsd_MG_batch_minimal$labels[2])+
  # custom_scale_color +
  custom_scale_color_minimal +
  ggtitle("STIMULI")
pSTIMULI_minimal + pSTIMULI_minimal2 + plot_annotation("batch correction")
ggsave("../../out/plot/32_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemoveBatchCorrection_Martina_minimal03.pdf",width = 14,height = 6)

# -------------------------------------------------------------------------



# Regarding the apparent batch in the cytokine samples, remember that run 03 had a high cytokine concentration, whereas run 04 had a smaller concentration (check with Martina and Francesca for the details).
df_plot_PCA_batch_minimal %>%
  filter(treat_martina == "cytokine")

# print the total counts per sample
counts(dds_MG_filter_minimal) %>%
  colSums() %>%
  as.data.frame() %>%
  setNames("tot_count") %>%
  rownames_to_column("samples") %>%
  left_join(colData_MG_full_minimal,by = "samples") %>%
  ggplot(aes(x=samples,y=tot_count)) + geom_col() + theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))

# explore the loadings minimal 02 ------------------------------------------
# replicate the plotting output using prcomp
# extrac the matrix from the object
object <- assay(vds_MG_filter_batch_minimal)

# calculate the variance for each gene 
rv <- rowVars(object) 

# select the ntop genes by variance 
select <- order(rv, decreasing=TRUE)[seq_len(min(500, length(rv)))] 

# perform a PCA on the data in assay(x) for the selected genes 
pca <- prcomp(t(object[select,])) 

# the contribution to the total variance for each component 
percentVar <- pca$sdev^2 / sum( pca$sdev^2 ) 

# confirm the plotting
pca$x %>% 
  data.frame() %>% 
  ggplot(aes(x=PC1,y=PC2))+geom_point()

# extract the loadings
df_loadings <- pca$rotation %>%
  data.frame() %>%
  rownames_to_column("features")

# pull the top 50 genes per direction
PC1_pos <- df_loadings %>%
  select(features,PC1) %>%
  slice_max(PC1,n=50)

PC1_neg <- df_loadings %>%
  select(features,PC1) %>%
  slice_min(PC1,n=50)

PC2_pos <- df_loadings %>%
  select(features,PC2) %>%
  slice_max(PC2,n=50)

PC2_neg <- df_loadings %>%
  select(features,PC2) %>%
  slice_min(PC2,n=50)

# save the genes and loadings in a table
df_PCs <- list(PC1_pos = PC1_pos,
     PC1_neg = PC1_neg,
     PC2_pos = PC2_pos,
     PC2_neg = PC2_neg) %>%
  bind_rows(.id = "PC_group")

df_PCs %>%
  write_tsv("../../out/table/32_df_topPCs_minimal_02.tsv")

# plot the range of genes used to explore the loadings
df_loadings %>%
  select(features,PC1) %>%
  arrange(PC1) %>%
  ggplot(aes(x=PC1))+geom_histogram()+theme_bw()+labs(title = "loadings PC1") +
  geom_vline(xintercept = c(max(PC1_neg$PC1),min(PC1_pos$PC1)),col="red",linetype="dashed") +
  annotate("rect", xmin = -Inf, xmax = max(PC1_neg$PC1), ymin=0, ymax=Inf, alpha=0.1, fill="red")+
  annotate("rect", xmax = Inf, xmin = min(PC1_pos$PC1), ymin=0, ymax=Inf, alpha=0.1, fill="red")
ggsave("../../out/plot/32_histogram_loadings_PC1_minmal_02.pdf",width = 5,height = 3)

df_loadings %>%
  select(features,PC2) %>%
  arrange(PC2) %>%
  ggplot(aes(x=PC2))+geom_histogram()+theme_bw()+labs(title = "loadings PC1") +
  geom_vline(xintercept = c(max(PC2_neg$PC2),min(PC2_pos$PC2)),col="red",linetype="dashed") +
  annotate("rect", xmin = -Inf, xmax = max(PC2_neg$PC2), ymin=0, ymax=Inf, alpha=0.1, fill="red")+
  annotate("rect", xmax = Inf, xmin = min(PC2_pos$PC2), ymin=0, ymax=Inf, alpha=0.1, fill="red")
ggsave("../../out/plot/32_histogram_loadings_PC2_minimal_02.pdf",width = 5,height = 3)

# EnrichR loadings minimal 02 ---------------------------------------------
# run enrichR on the two lists of genes
dbs <- listEnrichrDbs()
# filter fo the db of interest
dbs %>%
  filter(str_detect(libraryName,pattern = "Atlas"))

dbs %>%
  filter(str_detect(libraryName,pattern = "Cell"))

dbs_db <- c("KEGG_2021_Human","MSigDB_Hallmark_2020","Reactome_2016","GO_Biological_Process_2023")

# query
list_genes_PC1 <- list(PC1_pos = PC1_pos$features,
                       PC1_neg = PC1_neg$features)

list_genes_PC2 <- list(PC2_pos = PC2_pos$features,
                       PC2_neg = PC2_neg$features)

# x <- list_res_tot_UP_filter$`DeMye_vs_Norm|clust_5`
list_enrichr_PC1 <- lapply(list_genes_PC1,function(x){
  genes <- x
  # out_enrich <- enrichr(genes, dbs_db,background = background,include_overlap=T)
  out_enrich <- enrichr(genes, dbs_db)
  
  # filter out the annotations without an output
  filter_out <- lapply(out_enrich,function(x){dim(x)[1]}) %>%
    unlist()
  
  out_enrich[filter_out>0] %>%
    bind_rows(.id = "annotation")
}) %>%
  bind_rows(.id = "comparison")

list_enrichr_PC2 <- lapply(list_genes_PC2,function(x){
  genes <- x
  # out_enrich <- enrichr(genes, dbs_db,background = background,include_overlap=T)
  out_enrich <- enrichr(genes, dbs_db)
  
  # filter out the annotations without an output
  filter_out <- lapply(out_enrich,function(x){dim(x)[1]}) %>%
    unlist()
  
  out_enrich[filter_out>0] %>%
    bind_rows(.id = "annotation")
}) %>%
  bind_rows(.id = "comparison")

list_enrichr_PC1 %>%
  write_tsv("../../out/table/32_enrichR_loadings_PC1_minimal_02.tsv")

list_enrichr_PC2 %>%
  write_tsv("../../out/table/32_enrichR_loadings_PC2_minimal_02.tsv")

plot_list_PC1 <- list_enrichr_PC1 %>%
  split(f = .$comparison)

plot_list_PC2 <- list_enrichr_PC2 %>%
  split(f = .$comparison)

# library(scales)
list_plot_PC1 <- pmap(list(plot_list_PC1,
                           names(plot_list_PC1)), function(x,y){
                             x %>%
                               group_by(annotation) %>%
                               arrange(P.value) %>%
                               dplyr::slice(1:10) %>%
                               mutate(Term = str_sub(Term,start = 1,end = 30)) %>%
                               mutate(Term = fct_reorder(Term, Combined.Score,.desc = F)) %>%
                               # ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
                               ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
                               scale_color_gradientn(colors = c("red","blue"),
                                                     values = rescale(c(0,1)),
                                                     limits = c(0,0.2))+
                               theme(strip.background = element_blank(),
                                     panel.border = element_rect(colour = "black", fill = NA))+
                               ggtitle(y)
                             # scale_color_gradient(low = "red",high = "blue")
                             
                             #ggsave(paste0("image/enrichR_out_",y,".pdf"),width = 7,height = 15)
                           })

wrap_plots(list_plot_PC1,nrow = 1)
ggsave("../../out/plot/32_enrichR_loadings_PC1_minimal_02.pdf",width = 12,height = 12,limitsize = FALSE)


list_plot_PC2 <- pmap(list(plot_list_PC2,
                           names(plot_list_PC2)), function(x,y){
                             x %>%
                               group_by(annotation) %>%
                               arrange(P.value) %>%
                               dplyr::slice(1:10) %>%
                               mutate(Term = str_sub(Term,start = 1,end = 30)) %>%
                               mutate(Term = fct_reorder(Term, Combined.Score,.desc = F)) %>%
                               # ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
                               ggplot(aes(y=Term,x=Combined.Score,size = Odds.Ratio,col = Adjusted.P.value)) + geom_point() + facet_wrap(~annotation,scales = "free",ncol = 1)+theme_bw() +
                               scale_color_gradientn(colors = c("red","blue"),
                                                     values = rescale(c(0,1)),
                                                     limits = c(0,0.2))+
                               theme(strip.background = element_blank(),
                                     panel.border = element_rect(colour = "black", fill = NA))+
                               ggtitle(y)
                             # scale_color_gradient(low = "red",high = "blue")
                             
                             #ggsave(paste0("image/enrichR_out_",y,".pdf"),width = 7,height = 15)
                           })

wrap_plots(list_plot_PC2,nrow = 1)
ggsave("../../out/plot/32_enrichR_loadings_PC2_minimal_02.pdf",width = 12,height = 12,limitsize = FALSE)
