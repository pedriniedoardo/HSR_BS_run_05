# AIM ---------------------------------------------------------------------
# check the expression of a couple of genes in a specific subset of cells from the run 02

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
library(cowplot)

# read in the data --------------------------------------------------------
# read in the cells from run 02
sobj_run02 <- readRDS("../../data/sobj_run02_subset_NOT_annotated_norm_fix_DoubletSinglet_harmonyMartina.rds")

# add the general gene annotation decided by martina
ref_meta <- sobj_run02@meta.data %>%
  rownames_to_column("barcode") %>% 
  mutate(cellID = case_when(seurat_clusters %in% c(16)~"OLIGO",
                            seurat_clusters %in% c(2)~"OPC",
                            seurat_clusters %in% c(4,6,9)~"ASTRO",
                            seurat_clusters %in% c(7)~"CYCLING",
                            seurat_clusters %in% c(12,13)~"iMIC",
                            seurat_clusters %in% c(0,1,3,5,10,11,15)~"NEU",
                            seurat_clusters %in% c(8,14)~"GLIA"))

# add the annotation back to the main object
sobj_run02$cellID <- ref_meta$cellID

# subset only the MG cells
# DimPlot(sobj_run02)
DimPlot(sobj_run02,group.by = "cellID",label = T)
DimPlot(sobj_run02,split.by = "treat")
DimPlot(sobj_run02,split.by = "orig.ident")

# the sample using the gibco protocol are the following: CTRL8_WT_CSF CTRL8_WT_CTRL.
sobj_run02_subset <- subset(sobj_run02,subset = orig.ident %in% c("CTRL8_WT_CSF","CTRL8_WT_CTRL"))
DimPlot(sobj_run02_subset,group.by = "cellID",label = T)
DimPlot(sobj_run02,split.by = "treat")

# calculate the average expression by sample and cell type
sobj_run02_subset$group <- paste0(sobj_run02_subset$treat,"-",sobj_run02_subset$cellID,"-",sobj_run02_subset$clone)
# data.combined$group2 <- paste0(data.combined$orig.ident,".",data.combined$treat,".",data.combined$cell_type2)
Idents(sobj_run02_subset) <- "group"
DefaultAssay(sobj_run02_subset) <- "RNA"

average_GOI <- AverageExpression(sobj_run02_subset,features = GOI,group.by = c("group"))

# wrangling ---------------------------------------------------------------
GOI <- c("TACR1","HRH3")

# generate the table for the plots ----------------------------------------
# get the metadata from the other object
meta <- sobj_run02_subset@meta.data %>%
  rownames_to_column(var = "barcodes")

# extrac the expression value
df_exp <- FetchData(sobj_run02_subset, vars = GOI,slot = "data") |> 
  rownames_to_column("barcodes") |> 
  pivot_longer(names_to = "gene",values_to = "exp",-barcodes) |> 
  # try to min/max normalize the count varaible per gene in order to rescale the difference in terms of expression
  group_by(gene) %>%
  # threshold of positiveness is based on the distriubtion of the expression of the signal in tihs case
  mutate(exp_min_max = ((exp - min(exp))/(max(exp)-min(exp))),
         exp_cat = case_when(exp > 0~"pos",
                             T~"neg")) %>%
  ungroup() %>%
  mutate(exp_fix = exp + rnorm(nrow(.))/100000)

# get the coordinates
UMAP1_df <- sobj_run02_subset@reductions$umap@cell.embeddings %>%
  data.frame() %>%
  rownames_to_column(var = "barcodes")

# generate the dataset for mapping the data in the umamp
dim(UMAP1_df)
dim(df_exp)
dim(meta)

df_tot <- reduce(list(meta,UMAP1_df,df_exp),left_join, by="barcodes")
df_tot_avg <- df_tot %>% group_by(cellID) %>% dplyr::select(UMAP_1, UMAP_2) %>% summarize_all(mean)

dim(df_tot)


head(sobj_run02_subset@meta.data)
table(sobj_run02_subset$ID)

# expression distribution -------------------------------------------------
# crop the 0 expressing cells
df_exp %>%
  ggplot(aes(x=exp))+geom_histogram()+facet_grid(~gene)+theme_bw()+scale_x_log10()+geom_vline(xintercept = 1,col="red",linetype="dotted")+theme(strip.background = element_blank())

# keep the 0 expressing cells
df_exp %>%
  ggplot(aes(x=exp))+geom_histogram()+facet_wrap(~gene)+theme_bw()+
  # scale_x_log10()+
  geom_vline(xintercept = 2.5,col="red",linetype="dotted")+theme(strip.background = element_blank())

# library(scales)
# show_col(c("#4662D7FF","#FABA39FF","#7A0403FF"))

# plotting expression -----------------------------------------------------
# by counts
df_tot %>%
  # filter(NMDA_time%in%c("NMDA_00","NMDA_03","NMDA_06","NMDA_12","NMDA_24")) %>%
  mutate(exp_cat = factor(exp_cat,levels = c("neg","pos"))) %>%
  arrange(exp_cat) %>%
  ggplot(aes(x = UMAP_1, y = UMAP_2,col = exp)) + geom_point(alpha = 0.5,size = 0.2) +
  facet_wrap(gene~treat) +
  theme_cowplot() +
  scale_color_gradient(low = "gray",high = "blue") +
  # theme(strip.background = element_blank(),
  #       panel.border = element_rect(colour = "black", fill = NA))
  theme(strip.background = element_blank())
ggsave("../../out/plot/00_UMAPggplot_annotationConfident_svetlana_count.pdf",width = 10,height = 9)

# do the same using Seurat
FeaturePlot(sobj_run02_subset,features = GOI,split.by = "treat",raster = T,order = T)
# ggsave("../../out/plot/00_UMAPSeurat_annotationConfident_svetlana_count.pdf",width = 10,height = 9)

df_tot %>%
  # filter(NMDA_time%in%c("NMDA_00","NMDA_03","NMDA_06","NMDA_12","NMDA_24")) %>%
  mutate(exp_cat = factor(exp_cat,levels = c("neg","pos"))) %>%
  arrange(exp_cat) %>%
  ggplot(aes(x = UMAP_1, y = UMAP_2,col = exp)) + geom_point(alpha = 0.5,size = 0.2) +
  facet_wrap(~gene) +
  theme_cowplot() +
  scale_color_gradient(low = "gray",high = "blue") +
  # theme(strip.background = element_blank(),
  #       panel.border = element_rect(colour = "black", fill = NA))
  theme(strip.background = element_blank())
ggsave("../../out/plot/00_UMAPggplot_annotationConfident_svetlana_count2.pdf",width = 7,height = 3)

# do the same using Seurat
FeaturePlot(sobj_run02_subset,features = GOI,raster = T,order = T)
# ggsave("../../out/plot/06_UMAPSeurat_annotationConfident_GLP1R_count.pdf",width = 6,height = 5)

# plot the category. being 0 or non zero per cell
df_tot %>%
  # filter(NMDA_time%in%c("NMDA_00","NMDA_03","NMDA_06","NMDA_12","NMDA_24","NMDA_36")) %>%
  mutate(exp_cat = factor(exp_cat,levels = c("neg","pos"))) %>%
  arrange(exp_cat) %>%
  ggplot(aes(x = UMAP_1, y = UMAP_2,col = exp_cat)) + geom_point(alpha = 0.5,size = 0.05) +
  # facet_wrap(gene~NMDA_time,nrow = 2) +
  # facet_rep_wrap(gene~treat,repeat.tick.labels = "all",nrow=3)+
  facet_wrap(gene~treat)+
  guides(colour = guide_legend(override.aes = list(size=5))) +
  theme_cowplot() +
  scale_color_manual(values = c("gray","blue")) +
  # theme(strip.background = element_blank(),
  #       panel.border = element_rect(colour = "black", fill = NA))
  theme(strip.background = element_blank())
ggsave("../../out/plot/00_UMAPggplot_annotationConfident_svetlana_proppos.pdf",width = 10,height = 9)

df_tot %>%
  # filter(NMDA_time%in%c("NMDA_00","NMDA_03","NMDA_06","NMDA_12","NMDA_24","NMDA_36")) %>%
  mutate(exp_cat = factor(exp_cat,levels = c("neg","pos"))) %>%
  arrange(exp_cat) %>%
  ggplot(aes(x = UMAP_1, y = UMAP_2,col = exp_cat)) + geom_point(alpha = 0.5,size = 0.05) +
  # facet_wrap(gene~NMDA_time,nrow = 2) +
  # facet_rep_wrap(gene~treat,repeat.tick.labels = "all",nrow=3)+
  facet_wrap(~gene)+
  guides(colour = guide_legend(override.aes = list(size=5))) +
  theme_cowplot() +
  scale_color_manual(values = c("gray","blue")) +
  # theme(strip.background = element_blank(),
  #       panel.border = element_rect(colour = "black", fill = NA))
  theme(strip.background = element_blank())
ggsave("../../out/plot/00_UMAPggplot_annotationConfident_svetlana_proppos2.pdf",width = 7,height = 3)

# violin plot for GOI expression use macro categories
df_tot %>%
  # filter(NMDA_time%in%c("NMDA_00","NMDA_03","NMDA_06","NMDA_12","NMDA_24","NMDA_36")) %>%
  # this is the processing shown in the violinplot function
  # mutate(exp_fix = exp + rnorm(nrow(.))/100000) %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat,y=exp_fix)) + 
  geom_violin(scale = "width")+
  geom_point(position=position_jitter(width = 0.2),alpha=0.01) +
  facet_wrap(~cellID) +
  theme_bw() +
  theme(axis.text.x = element_text(hjust = 1,angle = 90)) +
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))
ggsave("../../out/plot/00_violin_annotationConfident_svetlana.pdf",width = 6,height = 6)

# try to depict the average expression there is roughly one sample per condition
df_avg <- average_GOI$RNA %>%
  data.frame() %>%
  rownames_to_column("gene") %>%
  mutate(gene = GOI) |> 
  pivot_longer(names_to = "group",values_to = "avg_exp",-gene) %>%
  filter(!str_detect(group,pattern="doublet|unassigned")) |> 
  mutate(treat = str_extract(group,pattern = c("CSF|CTRL"))) |> 
  mutate(donor = str_extract(group,pattern = c("CTRL8"))) |> 
  mutate(cellID = str_remove_all(group,pattern = c("CSF.|CTRL.|.CTRL8"))) |> 
  # add a more general treat annotation
  mutate(treat = case_when(treat%in%c("CSF.MS.24h","CSF.MS.48h")~"CSF.MS",
                           treat%in%c("CSF.ctrl.24h")~"CSF.ctrl",
                           T~treat))

# plot the average expresison by cell annotation
df_avg |>
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=cellID,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(~gene,scales = "free")
ggsave("../../out/plot/00_avgExp_cellID_annotationConfident_svetlana.pdf",width = 6,height = 3)

# do the same as above but spliut by condition
df_avg |>
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+
  theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(~gene,scales = "free")
ggsave("../../out/plot/00_avgExp_Treat_annotationConfident_svetlana.pdf",width = 6,height = 3)

# plot splitting by treat full
df_avg |>
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~cellID,scales = "free")
ggsave("../../out/plot/00_avgExp_cellIDTreat_annotationConfident_svetlana.pdf",width = 6,height = 4)
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave("../../out/plot/06_dotplot_annotationConfident_GLP1R_expressionAvg_treatFull.pdf",width = 9,height = 9)

# plot splitting by treat
df_avg |>
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_wrap(~cellID,scales = "free")
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")

# try to keep the same scale
# calculate the median per annotation
df_avg_summary <- df_avg %>%
  group_by(gene,cellID) %>%
  summarise(med = median(avg_exp)) %>%
  ungroup() %>%
  mutate(cellID = fct_reorder(cellID,desc(med)))

df_avg %>%
  mutate(cellID = factor(cellID,levels = levels(df_avg_summary$cellID))) %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=treat,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  geom_hline(data = df_avg_summary,aes(yintercept = med),col="red",linetype="dashed") +
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~cellID)
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave("../../out/plot/06_dotplot_annotationConfident_GLP1R_expressionAvg_treat_scale.pdf",width = 14,height = 3)

# group the expression by donor id
df_avg %>%
  mutate(cellID = factor(cellID,levels = levels(df_avg_summary$cellID))) %>%
  # ggplot(aes(x=NMDA_time,y=count)) + 
  ggplot(aes(x=cellID,y=avg_exp))+
  geom_boxplot(outlier.shape = NA)+
  geom_point(position = position_jitter(width = 0.1),alpha = 0.6)+
  # geom_hline(data = df_avg_summary,aes(yintercept = med),col="red",linetype="dashed") +
  # geom_col()+
  # facet_wrap(~cell_type2,scales = "free")+
  theme_bw()+theme(axis.text.x = element_text(hjust = 1,angle = 90))+
  theme(strip.background = element_blank(),
        panel.border = element_rect(colour = "black", fill = NA))+
  facet_grid(gene~donor)
# scale_fill_viridis_c(option = "plasma",name="log10 number \nof cells")
# ggsave("../../out/plot/06_dotplot_annotationConfident_GLP1R_expressionAvg_donor_scale.pdf",width = 9,height = 3)
