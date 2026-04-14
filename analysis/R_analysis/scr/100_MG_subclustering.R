# AIM ---------------------------------------------------------------------
# try to run the subclustering of the MG clusters all the BS runs.
# the idea is to see if we can pop out potentially contaminants from the main bulk of cells.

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
sobj_run02 <- readRDS("../../data/data.combined_NOT_annotated_norm_fix_DoubletSinglet_harmonyMartina.rds")

# subset only the MG cells
# DimPlot(sobj_run02)
DimPlot(sobj_run02,split.by = "treat")
DimPlot(sobj_run02,split.by = "orig.ident")
# sobj_run02@meta.data
# do not include the samples from Martina's first run
sobj_run02_MG <- subset(sobj_run02,subset = seurat_clusters %in% c(12,13) & orig.ident %in% c("CTRL4_SOX10_CTRL","CTRL8_SOX10_CSF","CTRL8_SOX10_CTRL","pool_MOCK_CTRL","RR25_SOX10_CSF"))
# DimPlot(sobj_run02_MG)
remove(sobj_run02)
gc()

table(sobj_run02_MG$sample)

# fix the meta before the merging
meta_run02 <- sobj_run02_MG@meta.data %>%
  rownames_to_column() %>%
  mutate(barcode = rowname) %>%
  mutate(run = "run_02") %>%
  dplyr::select(rowname,barcode,orig.ident,run,clone,doxy,treat) %>%
  # fix the naming of the treatment
  mutate(treat = case_when(treat == "CTRL" ~ "BASELINE",
                           treat == "CSF" ~ "CSF.MS")) %>%
  column_to_rownames()
#     
lapply(meta_run02[,-1],table)

# update the meta
sobj_run02_MG@meta.data <- meta_run02

# read in the cells from run 03
sobj_run03 <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_batch_2023/out/object/sobj_processed_donor.rds")

# subset only the MG cells
# in this case remove also the cells from TBHP condition
# DimPlot(sobj_run03,raster=T,group.by = "expertAnno.l1")
# sobj_run03@meta.data
sobj_run03_MG <- subset(sobj_run03,subset = expertAnno.l1 %in% c("MG") & treat %in% c("BASELINE","CSF.ctrl","CSF.MS","cytokine","Fe","myelin"))
remove(sobj_run03)
gc()

# fix the meta before the merging
meta_run03 <- sobj_run03_MG@meta.data %>%
  rownames_to_column() %>%
  mutate(barcode = rowname) %>%
  mutate(run = "run_03") %>%
  mutate(treat = case_when(treat == "cytokine"~"CYTOhigh",
                           T~treat)) %>%
  dplyr::select(rowname,barcode,orig.ident,run,clone=harmonized_donor2,doxy,treat) %>%
  column_to_rownames()

#     
lapply(meta_run03[,-1],table)

# update the meta
sobj_run03_MG@meta.data <- meta_run03

# read in the cells from run 04
sobj_run04 <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_run_04/out/object/sobj_processed_donor.rds")

# subset only the MG cells
# DimPlot(sobj_run04,raster=T,group.by = "expertAnno.l1")
# sobj_run04@meta.data
sobj_run04_MG <- subset(sobj_run04,subset = expertAnno.l1 %in% c("MG"))
remove(sobj_run04)
gc()

# fix the meta before the merging
meta_run04 <- sobj_run04_MG@meta.data %>%
  rownames_to_column() %>%
  mutate(barcode = rowname) %>%
  mutate(run = "run_04") %>%
  mutate(doxy = case_when(doxy == "doxy"~"SOX10",
                          T~"MOCK")) %>%
  dplyr::select(rowname,barcode,orig.ident,run,clone = harmonized_donor2,doxy,treat) %>%
  column_to_rownames()
#     
lapply(meta_run04[,-1],table)

# update the meta
sobj_run04_MG@meta.data <- meta_run04

# read in the cells from run 04
sobj_run05 <- readRDS("/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_run_05/out/object/12_sobj_filter_harmony_manualAnnotation.rds")

# subset only the MG cells
# DimPlot(sobj_run05,raster=T,group.by = "cell_id")
# sobj_run05@meta.data
sobj_run05_MG <- subset(sobj_run05,subset = cell_id %in% c("MG"))
remove(sobj_run05)
gc()

# fix the meta before the merging
meta_run05 <- sobj_run05_MG@meta.data %>%
  rownames_to_column() %>%
  mutate(barcode = rowname) %>%
  mutate(run = "run_05") %>%
  mutate(doxy = case_when(doxy == "doxy"~"SOX10",
                          T~"MOCK")) %>%
  mutate(clone = "CTRL4") %>%
  dplyr::select(rowname,barcode,orig.ident = dataset,run,clone,doxy,treat) %>%
  column_to_rownames()
#     
lapply(meta_run05[,-1],table)

# update the meta
sobj_run05_MG@meta.data <- meta_run05

# wrangling ---------------------------------------------------------------
# merge the individual objetcs to create a single count matrix
data.list <- list(MG_run02 = sobj_run02_MG,
                  MG_run03 = sobj_run03_MG,
                  MG_run04 = sobj_run04_MG,
                  MG_run05 = sobj_run05_MG)

data.list.id <- str_remove_all(names(data.list),pattern = ".rds")
data.combined.all <- merge(data.list[[1]], y = data.list[-1], add.cell.ids = data.list.id, project = "BS_MG")

# check the size of the dataset
data.combined.all

# confirm the total number of cells
lapply(data.list,function(x){
  dim(x@assays$RNA@counts)[2]
}) %>%
  unlist() %>%
  sum()

# after fixing the metadata in each individula object we can rely on the tatal metadata obtained from the merging
data.combined.all@meta.data

# show the breakdown per run
data.combined.all@meta.data %>%
  group_by(run) %>%
  summarise(n = n())

data.combined.all@meta.data %>%
  group_by(treat) %>%
  summarise(n = n())

data.combined.all@meta.data %>%
  group_by(doxy) %>%
  summarise(n = n())

# notice it is critacal that all matrices have the same dimension
# I need to create a single object to add the cell cycle scoring and other metadata. I decided not to trimm further the dataset for genes content
sobj_total <- CreateSeuratObject(counts = data.combined.all@assays$RNA@counts,
                                 project = "BS_MG",
                                 meta.data = data.combined.all@meta.data,
                                 min.cells = 0, min.features = 0) %>%
  # normalize before the cell cycle assignament
  Seurat::NormalizeData(verbose = T)

# after creating the object I do not need the list and the merged matrix, free up some space
remove("data.combined.all","data.list","data.list.id","meta_run02","meta_run03","meta_run04","meta_run05","sobj_run02_MG","sobj_run03_MG","sobj_run04_MG","sobj_run05_MG")
gc()

# add the cell cycle analysis
DefaultAssay(sobj_total) <- "RNA"
s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes
sobj_total <- CellCycleScoring(sobj_total, s.features = s.genes, g2m.features = g2m.genes)
sobj_total$percent.mt <- PercentageFeatureSet(sobj_total, pattern = "^MT-")
sobj_total$percent.ribo <- PercentageFeatureSet(sobj_total, pattern = "^RP[SL][[:digit:]]|^RPLP[[:digit:]]|^RPSA")
sobj_total$percent.globin <- Seurat::PercentageFeatureSet(sobj_total,pattern = "^HB[^(P)]")

# check the scale matrix
sobj_total@assays$RNA@scale.data
# pull all the genes to scale
# all.genes <- rownames(sobj_total)

# rescale the data for regressing out the sources of variation do not scale all the genes. if needed I can scale them before the heatmap call. for speeding up the computation I will keep 
sobj_total <- sobj_total %>%
  FindVariableFeatures(selection.method = "vst", nfeatures = 4000) %>%
  # I can scale the missing features afterwards now focus on the highly variable one for speed purposes
  ScaleData(vars.to.regress = c("percent.mt","nCount_RNA","S.Score","G2M.Score"), verbose = T) %>% 
  # run this if you want to scale all the variables
  # ScaleData(vars.to.regress = c("percent.mt.harmony","nCount_RNA.harmony","S.Score.harmony","G2M.Score.harmony"), verbose = T,features = all.genes) %>% 
  RunPCA(npcs = 30, verbose = T) %>% 
  RunUMAP(reduction = "pca", dims = 1:30,return.model = TRUE) %>%
  FindNeighbors(reduction = "pca", dims = 1:30) %>%
  FindClusters(resolution = seq(0.1, 1, by = 0.1)) %>%
  identity()

# check the status of dataset preintegration
DimPlot(sobj_total,group.by = "run",raster = T)

# Run Harmony -------------------------------------------------------------
# The simplest way to run Harmony is to pass the Seurat object and specify which variable(s) to integrate out. RunHarmony returns a Seurat object, updated with the corrected Harmony coordinates. Let's set plot_convergence to TRUE, so we can make sure that the Harmony objective function gets better with each round.
sobj_total_h <- sobj_total %>%
  RunHarmony("orig.ident", plot_convergence = TRUE)

# Downstream analysis -----------------------------------------------------
# Many downstream analyses are performed on low dimensional embeddings, not gene expression. To use the corrected Harmony embeddings rather than PCs, set reduction = 'harmony'. For example, let's perform the UMAP and Nearest Neighbor analyses using the Harmony embeddings.
sobj_total_h <- sobj_total_h %>%
  RunUMAP(reduction = "harmony", dims = 1:30,return.model = TRUE) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30) %>% 
  FindClusters(resolution = seq(0.1, 1, by = 0.1)) %>%
  # FindClusters(resolution = 0.5) %>%
  identity()

# verify that all the relevant slots are filled
sobj_total_h@assays$RNA@counts[1:20,1:10]
sobj_total_h@assays$RNA@data[1:20,1:10]
sobj_total_h@assays$RNA@scale.data[1:20,1:10]

dim(sobj_total_h@assays$RNA@counts)
dim(sobj_total_h@assays$RNA@data)
dim(sobj_total_h@assays$RNA@scale.data)

# DimPlot(sobj_total_h,group.by = "run",raster = T)
# DimPlot(sobj_total_h,split.by = "run",raster = T)
# DimPlot(sobj_total_h,group.by = "seurat_clusters_refCXWM",raster = T)
# DimPlot(sobj_total_h,split.by = "ID",raster = F,ncol = 4)

# sobj_total_h <- readRDS("../../out/object/data.combined_harmonySkipIntegration_AllSoupX_01000_6000_15.rds")
saveRDS(sobj_total_h,"../../out/object/100_MG_subcluster_HarmonySample.rds")


# Run Harmony test run ----------------------------------------------------
# The simplest way to run Harmony is to pass the Seurat object and specify which variable(s) to integrate out. RunHarmony returns a Seurat object, updated with the corrected Harmony coordinates. Let's set plot_convergence to TRUE, so we can make sure that the Harmony objective function gets better with each round.
sobj_total_h2 <- sobj_total %>%
  RunHarmony("run", plot_convergence = TRUE)

# Downstream analysis -----------------------------------------------------
# Many downstream analyses are performed on low dimensional embeddings, not gene expression. To use the corrected Harmony embeddings rather than PCs, set reduction = 'harmony'. For example, let's perform the UMAP and Nearest Neighbor analyses using the Harmony embeddings.
sobj_total_h2 <- sobj_total_h2 %>%
  RunUMAP(reduction = "harmony", dims = 1:30,return.model = TRUE) %>% 
  FindNeighbors(reduction = "harmony", dims = 1:30) %>% 
  FindClusters(resolution = seq(0.1, 1, by = 0.1)) %>%
  # FindClusters(resolution = 0.5) %>%
  identity()

# verify that all the relevant slots are filled
sobj_total_h2@assays$RNA@counts[1:20,1:10]
sobj_total_h2@assays$RNA@data[1:20,1:10]
sobj_total_h2@assays$RNA@scale.data[1:20,1:10]

dim(sobj_total_h2@assays$RNA@counts)
dim(sobj_total_h2@assays$RNA@data)
dim(sobj_total_h2@assays$RNA@scale.data)

# DimPlot(sobj_total_h,group.by = "run",raster = T)
# DimPlot(sobj_total_h,split.by = "run",raster = T)
# DimPlot(sobj_total_h,group.by = "seurat_clusters_refCXWM",raster = T)
# DimPlot(sobj_total_h,split.by = "ID",raster = F,ncol = 4)

# sobj_total_h <- readRDS("../../out/object/data.combined_harmonySkipIntegration_AllSoupX_01000_6000_15.rds")
saveRDS(sobj_total_h2,"../../out/object/100_MG_subcluster_HarmonyRun.rds")
