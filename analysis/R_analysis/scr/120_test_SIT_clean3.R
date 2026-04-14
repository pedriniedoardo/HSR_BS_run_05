##########################################################
############## SENESCENCE INDEX TOOL (SIT) ###############
##########################################################

# libraries ---------------------------------------------------------------
library(tidyverse)
library(Seurat)
library(homologene)
library(RColorBrewer)
library(scales)
library(msigdbr)
library(clusterProfiler)
library(GSVA)
library(limma)
library(cowplot)

# library(org.Mm.eg.db)

# read in the data --------------------------------------------------------
# Seurat.object_all <- readRDS("../../out/object/data.combined_harmonySkipIntegration_AllSoupX_01000_06000_15.rds")
Seurat.object <- readRDS("../../out/object/120_MG_subcluster_HarmonySample_clean3.rds")

# make it slimmer to speed up the computation
# Seurat.object <- subset(Seurat.object_all,subset = ID == "RR16_BASELINE_0h")
DimPlot(Seurat.object,raster = T)

# run the sample scoring approach -----------------------------------------

########## SENESCENCE SIGNATURE ######
# reference markers from the authors
senescence_marker_mouse <- c("Cdkn2a","Cdkn1a",  "Serpine1" ,"Cdkn1b", "Cdkn2d", "Cdkn2b")

# convert the human gene neames
df2 <- homologene(senescence_marker_mouse, inTax = 10090, outTax = 9606) %>% 
  setNames(c("mouse_gene","human_gene","mouse_ID","human_ID"))
df2 
senescence_marker <- df2$human_gene

VlnPlot(Seurat.object, senescence_marker)

# add the score fo the subset of markers
Seurat.object <- AddModuleScore(Seurat.object, features = list(senescence_marker))
Seurat.object@meta.data

# change the name of the AddModuleScore to Senescence_signature
Seurat.object$Cluster1-> Seurat.object$Senescence_signature
Seurat.object@meta.data

# library(scales)
FeaturePlot(Seurat.object, features = "Senescence_signature",raster=T,order = T)+
  scale_color_gradientn(colours =  rev(brewer.pal(n = 11, name = "RdBu")), 
                        values = rescale(c(min(Seurat.object$Senescence_signature),0,max(Seurat.object$Senescence_signature))),guide = "colorbar", limits = c(min(Seurat.object$Senescence_signature), max(Seurat.object$Senescence_signature)))


########## CELL CYCLE SIGNATURE ######
# get the specific pathways
# get a shortlist of the terms
m_df <- msigdbr(species = "Homo sapiens",category = "C2")

# filter only the terms fo interest and pull the genes
GSred <- m_df %>% 
  filter(gs_name %in% c("KEGG_CELL_CYCLE","REACTOME_CELL_CYCLE" ,"WP_CELL_CYCLE")) %>% 
  split(f = .$gs_name) %>% 
  map(function(x){
    x %>% 
      pull(gene_symbol)
  })

# -------------------------------------------------------------------------
# this is too mem intensive
# exprdf <- as.matrix(Seurat.object@assays$RNA@data)
# gsvascore1 <- GSVA::gsva(expr = exprdf, GSred[1],  mx.diff=T, method="ssgsea", parallel.sz=24)

# test use less cores to reduce RAM memory
gsvascore <- GSVA::gsva(expr = Seurat.object@assays$RNA@data, GSred,  mx.diff=T, method="ssgsea", parallel.sz=8)
# free the memory
gc()
gsvascore <- normalizeQuantiles(gsvascore)
# save the object
saveRDS(gsvascore,"../../out/object/120_gsvascore_clean3.rds")
# gsvascore <- readRDS("../../out/object/gsvascore.rds")

str(gsvascore)


colsnew <- c((brewer.pal(n = 9, name = "PiYG")))
colsnew[5] <- "#f7f4b0"

# Kegg signature, add the scores to the object
Seurat.object$KEGG_CELL_CYCLE <- gsvascore["KEGG_CELL_CYCLE", colnames(Seurat.object)]
Seurat.object$Cell_cycle_arrest_signatureK <- (-(Seurat.object$KEGG_CELL_CYCLE))
FeaturePlot(Seurat.object, features = "Cell_cycle_arrest_signatureK",raster = T,order = T)+
  scale_color_gradientn(colours =  colsnew,
                        guide = "colorbar",
                        limits = c(min(Seurat.object$Cell_cycle_arrest_signatureK), max(Seurat.object$Cell_cycle_arrest_signatureK)))

# Reactome signature add the scores to the object
Seurat.object$REACTOME_CELL_CYCLE <- gsvascore["REACTOME_CELL_CYCLE", colnames(Seurat.object)]
Seurat.object$Cell_cycle_arrest_signatureR <- -(Seurat.object$REACTOME_CELL_CYCLE)
FeaturePlot(Seurat.object, features = "Cell_cycle_arrest_signatureR",raster = T,order = T)+
  scale_color_gradientn(colours =  colsnew,
                        guide = "colorbar",
                        limits = c(min(Seurat.object$Cell_cycle_arrest_signatureR), max(Seurat.object$Cell_cycle_arrest_signatureR)))

# WP signature add the scores to the object
Seurat.object$WP_CELL_CYCLE <- gsvascore["WP_CELL_CYCLE", colnames(Seurat.object)]
Seurat.object$Cell_cycle_arrest_signatureWP <- -(Seurat.object$WP_CELL_CYCLE)
FeaturePlot(Seurat.object, features = "Cell_cycle_arrest_signatureWP",raster = T,order = T)+
  scale_color_gradientn(colours =  colsnew,
                        guide = "colorbar",
                        limits = c(min(Seurat.object$Cell_cycle_arrest_signatureWP), max(Seurat.object$Cell_cycle_arrest_signatureWP)))

########  SENESCENCE SCORE ########
senenorm <- scales::rescale(x=Seurat.object$Senescence_signature, c(0,1))
keggnorm <- scales::rescale(x=Seurat.object$Cell_cycle_arrest_signatureK, c(0,1))
reactomenorm <- scales::rescale(x=Seurat.object$Cell_cycle_arrest_signatureR, c(0,1))
wpnorm <- scales::rescale(x=Seurat.object$Cell_cycle_arrest_signatureWP, c(0,1))

colors <- rainbow(16, start=0.1, end=0.9)

Seurat.object$Senescence_scoreK <- senenorm+keggnorm
FeaturePlot(Seurat.object, features =  "Senescence_scoreK",raster = T,order = T)+ 
  scale_color_gradientn(colours =  colors)

Seurat.object$Senescence_scoreWP <- senenorm+wpnorm
FeaturePlot(Seurat.object, features =  "Senescence_scoreWP",raster = T,order = T)+ 
  scale_color_gradientn(colours =  colors)

Seurat.object$Senescence_scoreR <- senenorm+reactomenorm
FeaturePlot(Seurat.object, features =  "Senescence_scoreR",raster = T,order = T)+ 
  scale_color_gradientn(colours =  colors)

##########  Identification of senescent cells
quantile <- cbind(as.character(cut(as.numeric(as.character(Seurat.object$Senescence_scoreK)),as.numeric(quantile(Seurat.object$Senescence_scoreK)))),
                  as.character(cut(as.numeric(as.character(Seurat.object$Senescence_scoreR)),as.numeric(quantile(Seurat.object$Senescence_scoreR)))),
                  as.character(cut(as.numeric(as.character(Seurat.object$Senescence_scoreWP)),as.numeric(quantile(Seurat.object$Senescence_scoreWP)))))

# rename the levels of the quantiles using the level nomenclature
df_quantiles <- lapply(1:ncol(quantile),function(x){
  data.frame(x = factor(quantile[,x],labels = c("quantile1","quantile2","quantile3","quantile4")))
}) %>% 
  bind_cols() %>% 
  # rename the columns
  setNames(c("Senescence_scoreKQUANTILE", "Senescence_scoreRQUANTILE", "Senescence_scoreWPQUANTILE")) %>% 
  # add the quantiles
  mutate(barcode = colnames(Seurat.object))

# ref metadata
df_meta_ref <- Seurat.object@meta.data

# merge the metadata
df_meta_full <- df_meta_ref %>% 
  dplyr::rename(barcode_id = barcode) %>%
  rownames_to_column("barcode") %>% 
  # add the quantile information
  left_join(df_quantiles,by = "barcode") %>% 
  # add the criterion of selection for the senescent cells. all the cells should be in the top quantiles for all the signatures
  mutate(SENEQUANTILE = case_when(Senescence_scoreKQUANTILE == "quantile4" &
                                    Senescence_scoreRQUANTILE == "quantile4" &
                                    Senescence_scoreWPQUANTILE == "quantile4" ~ "YES",
                                  T ~ "NO"))

# check
df_meta_full %>% 
  ggplot(aes(x=1,y=Senescence_scoreK))+
  geom_boxplot()+
  geom_point(aes(col=Senescence_scoreKQUANTILE),position=position_jitter(width = 0.2),alpha=0.5)

# update the metadata in the seurat object
Seurat.object@meta.data <- df_meta_full %>% 
  column_to_rownames("barcode")

# plotting
DimPlot(Seurat.object, group.by = "SENEQUANTILE",cols= c("NO"="#F15A2B" , "YES"="#1D75BC"),raster = T,order = T)+ ggtitle("SENESCENCE_QUANTIFICATION: quantile")
DimPlot(Seurat.object, group.by = "SENEQUANTILE",cols= c("NO"="#F15A2B" , "YES"="#1D75BC"),split.by = "SENEQUANTILE",raster = T,order = T)+ ggtitle("SENESCENCE_QUANTIFICATION: quantile")

VlnPlot(Seurat.object, features = c("Senescence_signature", "Senescence_scoreR", "Senescence_scoreK", "Senescence_scoreWP"), 
        ncol = 2, group.by = "SENEQUANTILE",cols= c("NO"="#F15A2B" , "YES"="#1D75BC"),raster = T)

# extract the metadata to be more flexible with the plotting
# save the current meta add also the coordinates of the UMAP
df_umap <- Seurat.object@reductions$umap@cell.embeddings %>% 
  data.frame() %>% 
  rownames_to_column()

df_meta <- Seurat.object@meta.data %>% 
  data.frame() %>% 
  rownames_to_column()

df_meta_full <- left_join(df_umap,df_meta,"rowname")

# save the full table of metadata
df_meta_full %>%
  write_tsv("../../out/table/120_meta_sobj_processed_clean3_SIT.tsv")

# full map
df_meta_full %>%
  arrange(SENEQUANTILE) %>% 
  ggplot(aes(x=UMAP_1,y=UMAP_2,col=SENEQUANTILE))+geom_point(size = 0.1,alpha=0.5)+theme_cowplot()+
  scale_color_manual(values = c("NO"="#F15A2B" , "YES"="#1D75BC"))+
  guides(colour = guide_legend(override.aes = list(size=5,alpha=1)))
ggsave("../../out/plot/120_sobj_processed_clean3_SIT.pdf",height = 4,width = 5)
ggsave("../../out/plot/120_sobj_processed_clean3_SIT.png",height = 4,width = 5)

# split the map by both pathology condition and being senescence or not
df_meta_full %>%
  arrange(SENEQUANTILE) %>% 
  ggplot(aes(x=UMAP_1,y=UMAP_2,col=SENEQUANTILE))+geom_point(size = 0.1,alpha=0.5)+theme_cowplot()+
  scale_color_manual(values = c("NO"="#F15A2B" , "YES"="#1D75BC"))+
  guides(colour = guide_legend(override.aes = list(size=5,alpha=1))) +
  facet_grid(SENEQUANTILE~treat) + theme(strip.background = element_blank())
ggsave("../../out/plot/120_sobj_processed_clean3_SIT_split.pdf",height = 8,width = 41)
ggsave("../../out/plot/120_sobj_processed_clean3_SIT_split.png",height = 8,width = 41)
