# AIM ---------------------------------------------------------------------
# rerun PCA analysis on the cleaned object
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

# produce the table for run 04 --------------------------------------------
# read in the cleaned object
sobj <- readRDS("../../out/object/110_MG_subcluster_HarmonySample_clean.rds")
DimPlot(sobj,group.by = "RNA_snn_res.0.2")

# add a better id to identify the sample
sobj@meta.data

# create the greouping variable to run the summarization
sobj@meta.data$group <- paste(sobj@meta.data$dataset,sobj@meta.data$clone,sobj@meta.data$treat,sobj@meta.data$run,sep = "|")
  
# aggregate the expression per sample per treatment, donor and cell type. notice the in thie case all the cells are already all MG
cts_sample_all <- AggregateExpression(object = sobj,
                                      group.by = c("group"),
                                      assays = 'RNA',
                                      slot = "counts",
                                      return.seurat = FALSE)

# remove the sc object not needed anymore
# remove(sobj)
gc()

# MG processing -----------------------------------------------------------
# focus on the immune cells
# 1. Get counts matrix
counts_MG <- cts_sample_all$RNA %>% 
  # use this to avoind changing the spacer of the value in the column name
  as.data.frame() %>% 
  rownames_to_column("gene") %>% 
  # pull only the MG cells
  # dplyr::select("gene",contains("MG")) %>% 
  # remove the unassigned donors
  dplyr::select(-contains(c("unassigned","doublet","TBHP"))) %>% 
  column_to_rownames("gene")

# compare the dimensions
dim(counts_MG)

# test_01 <- data.frame(samples = colnames(counts_MG))
# test_02 <- data.frame(samples = colnames(counts_MG))

# 2. generate sample level metadata
colData_MG <- data.frame(samples = colnames(counts_MG)) %>%
  separate(samples,into = c("dataset","clone","treat","run"),remove = F,sep = "\\|") %>%
  mutate(treat = factor(treat) %>%
           fct_relevel("BASELINE"))

# perform DESeq2 ----------------------------------------------------------
# build the model
treat_full <- colData_MG$treat
batch <- colData_MG$run
design_MG <- model.matrix(~ batch + treat_full)
colnames(design_MG)[1] <- c("intercept")
# save the disign
saveRDS(design_MG,"../../out/object/112_design_MG_refBASELINE_run02_run03_run04_run05_clean.rds")

# Create DESeq2 object   
dds_MG <- DESeqDataSetFromMatrix(countData = counts_MG,
                                 colData = colData_MG,
                                 design = design_MG)

# filter
# filter at least 10 read per gene per sample
keep_MG <- edgeR::filterByExpr(counts(dds_MG), group = colData_MG$treat)
# keep_MG <- rowSums(counts(dds_MG)) >=10
dds_MG_filter <- dds_MG[keep_MG,]

dim(dds_MG)
dim(dds_MG_filter)

# scale the data
vds_MG_filter <- vst(dds_MG_filter, blind = F)

saveRDS(dds_MG_filter,"../../out/object/112_dds_MG_filter.rds")
saveRDS(vds_MG_filter,"../../out/object/112_vds_MG_filter.rds")

# clustering samples ------------------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/112_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run02_run03_run04_run05_clean.pdf",width = 20,height = 12)
set.seed(26)
hm_MG <- plot_sample_clustering(vds_MG_filter,
                                anno_vars = c("treat","clone","run"),
                                distance = "euclidean")
draw(hm_MG,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 40), "mm"))
dev.off()

# PCA ---------------------------------------------------------------------
plot_vsd_MG <- plotPCA(vds_MG_filter,
                       intgroup = c("dataset","treat","clone","run")) +
  theme_bw()

# fix the labels according to martina indication
df_plot_PCA <- plot_vsd_MG$data %>%
  mutate(treat_martina = case_when(treat %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat %in% c("CYTOlow","CYTOhigh","cytokine") ~ "cytokine",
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
ggsave("../../out/plot/112_PCA_pseudobulk_MG_refBASELINE_run02_run03_run04_run05_clean.pdf",width = 21,height = 6)

# try to remove the batch
vds_MG_filter_batch <- vds_MG_filter

mat <- assay(vds_MG_filter)
mat_batch <- limma::removeBatchEffect(mat, vds_MG_filter$run)
assay(vds_MG_filter_batch) <- mat_batch

saveRDS(vds_MG_filter_batch,"../../out/object/112_vds_MG_filter_batch.rds")

# plotPCA(vsd)

plot_vsd_MG_batch <- plotPCA(vds_MG_filter_batch,
                             intgroup = c("dataset","treat","clone","run")) +
  theme_bw()

df_plot_PCA_batch <- plot_vsd_MG_batch$data %>%
  mutate(treat_martina = case_when(treat %in% c("CSF.MS.24h","CSF.MS.48h","CSF.MS") ~ "CSF.MS",
                                   treat %in% c("CSF.ctrl.24h") ~ "CSF.CTRL",
                                   treat %in% c("CYTOlow","CYTOhigh","cytokine") ~ "cytokine",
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
ggsave("../../out/plot/112_PCA_pseudobulk_MG_refBASELINE_run02_run03_run04_run05_DoubelRemoveBatchCorrection_clean.pdf",width = 21,height = 6)

# check the sample from run 02
df_plot_PCA_batch %>%
  filter(run == "run_02") %>%
  # make CSF.MS a single category
  # ggplot(aes(x=PC1,y=PC2,col=condition,label=clone,shape=gender_update)) +
  ggplot(aes(x=PC1,y=PC2,col=treat_martina,label = dataset)) +
  geom_point(size =4,alpha=0.6) +
  # ggrepel::geom_text_repel(show.legend = F)+
  scale_x_continuous(expand = expansion(mult = 0.1))+
  ggrepel::geom_label_repel() +
  theme_bw() + ylab(plot_vsd_MG_batch$labels[1]) + xlab(plot_vsd_MG_batch$labels[2])+
  custom_scale_color +
  ggtitle("Stimuli")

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
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS_ALA","CSF.MS_DAS","CSF.MS_IBU","CSF.MS_RAPA","CSF.MS_TOLE")) %>%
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
ggsave("../../out/plot/112_PCA_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubelRemoveBatchCorrection_clean_Martina.pdf",width = 14,height = 6)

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
  # filter(!(treat == "CSF.MS_TOLE" & run == "run_04")) %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS_ALA","CSF.MS_DAS","CSF.MS_IBU","CSF.MS_RAPA","CSF.MS_TOLE")) %>%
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
ggsave("../../out/plot/112_PCA_pseudobulk_MG_refBASELINE_run02_run03_run04_run05_DoubelRemoveBatchCorrection_clean_Martina2.pdf",width = 14,height = 6)

# test minimal sample list ------------------------------------------------
LUT_sample <- df_plot_PCA_batch %>%
  # filter(!(treat_full == "CSF.MS_TOLE" & run == "run04")) %>%
  filter(treat_martina %in% c("BASELINE","CSF.CTRL","CSF.MS","cytokine","CSF.MS_ALA","CSF.MS_DAS","CSF.MS_IBU","CSF.MS_RAPA","CSF.MS_TOLE"))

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

# perform DESeq2 ----------------------------------------------------------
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

# clustering samples ------------------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/32_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubletsRemove_minimal.pdf",width = 20,height = 12)
set.seed(26)
hm_MG_minimal <- plot_sample_clustering(vds_MG_filter_minimal,
                                        anno_vars = c("treat_full","harmonized_donor2","run"),
                                        distance = "euclidean")
draw(hm_MG_minimal,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 40), "mm"))
dev.off()

# PCA ---------------------------------------------------------------------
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


# test minimal sample run 02 ----------------------------------------------
LUT_sample2 <- df_plot_PCA_batch %>%
  # filter(!(treat_full == "CSF.MS_TOLE" & run == "run04")) %>%
  filter(run %in% c("run_02"))

# join the two tables make an inner join to so drop the non common genes
counts_MG_full_minimal2 <- counts_MG %>%
  dplyr::select(LUT_sample2$name)

# compare the dimensions
dim(counts_MG_full_minimal2)

# 2. generate sample level metadata
colData_MG_full_minimal2 <- data.frame(samples = colnames(counts_MG_full_minimal2)) %>%
  separate(samples,into = c("id_sample","harmonized_donor2","treat_full", "expertAnno.l1","run"),remove = F,sep = "_") %>%
  mutate(treat_full = factor(treat_full) %>%
           fct_relevel("BASELINE"))

# perform DESeq2 ----------------------------------------------------------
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

# clustering samples ------------------------------------------------------
# set seed to control random annotation colors
pdf("../../out/plot/32_heatmap_SampleCluster_pseudobulk_MG_refBASELINE_run03_run04_run05_DoubletsRemove_minimal.pdf",width = 20,height = 12)
set.seed(26)
hm_MG_minimal <- plot_sample_clustering(vds_MG_filter_minimal,
                                        anno_vars = c("treat_full","harmonized_donor2","run"),
                                        distance = "euclidean")
draw(hm_MG_minimal,heatmap_legend_side = "left",annotation_legend_side = "left",padding = unit(c(2, 2, 2, 40), "mm"))
dev.off()

# PCA ---------------------------------------------------------------------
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



# explore the leading -----------------------------------------------------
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
# DB selection ------------------------------------------------------------
dbs <- listEnrichrDbs()
# filter fo the db of interest
dbs %>%
  filter(str_detect(libraryName,pattern = "Atlas"))

dbs %>%
  filter(str_detect(libraryName,pattern = "Cell"))

dbs_db <- c("KEGG_2021_Human","MSigDB_Hallmark_2020","Reactome_2016","GO_Biological_Process_2023")

# query -------------------------------------------------------------------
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
