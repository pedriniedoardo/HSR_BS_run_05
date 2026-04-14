# AIM ---------------------------------------------------------------------
# the aim of this script is to:
# 1. transfer the minimal number of files from the source directory to the project folder.
# 2. run SoupX and generate the cleaned raw matrices.

# libraries ---------------------------------------------------------------
library(tidyverse)
library(SoupX)
library(DropletUtils)

# transfer the count data to the project folder for simplicity ------------
# # define all the samples
# sample_id <- dir("/beegfs/scratch/ric.absinta/ric.absinta/analysis/BS_run05/cellranger7/output/") %>%
#   str_subset(pattern = "\\.",negate = T) %>%
#   str_subset(pattern = "multiqc_data|web_summaries",negate = T)
# 
# # crate the destination folders
# # crossing(sample_id = sample_id,
# #          folder = c("raw_feature_bc_matrix","filtered_feature_bc_matrix","analysis")) %>%
# #   pmap(function(sample_id,folder){
# #     dir.create(path = paste0("../../data/cellranger7_out/",sample_id,"/",folder),recursive = T)
# #     })
# sample_id %>%
#   map(function(sample_id){
#     dir.create(path = paste0("../../data/cellranger7_out/",sample_id),recursive = T)
#   })
# 
# # location of the original count matrices
# LUT_sample <- data.frame(source = "/beegfs/scratch/ric.absinta/ric.absinta/analysis/BS_run05/cellranger7/output/",
#                            destination = "/beegfs/scratch/ric.cosr/pedrini.edoardo/scRNAseq_Brainsphere_Absinta/BS_run_05/data/cellranger7_out",
#                            sample_id = sample_id) %>%
#   mutate(source_folder = paste0(source,sample_id,"/outs"))
# 
# # build the table to transfer the main folders
# LUT_transfer_folder <- LUT_sample %>%
#   group_by(source_folder) %>%
#   mutate(source_file = map(source_folder,function(x){
#     dir(x) %>% str_subset(pattern = "raw_feature_bc_matrix|filtered_feature_bc_matrix|analysis") %>%
#       str_subset(pattern = "\\.h5",negate = T)
#   })) %>%
#   unnest(source_file) %>%
#   mutate(source_file_full = paste0(source_folder,"/",source_file)) %>%
#   mutate(destination_file_full = paste0(destination,"/",sample_id,"/",source_file))
# 
# # copy the files from source to destination
# LUT_transfer_folder %>%
#   split(f = .$destination_file_full) %>%
#   lapply(function(x){
#     R.utils::copyDirectory(from = x$source_file_full,
#                            to = x$destination_file_full)
#   })
# 
# # copy and tranfer individual files
# dir("/beegfs/scratch/ric.absinta/ric.absinta/analysis/BS_run05/cellranger7/output/Sample_W8_CSF/outs/")
# LUT_transfer_file <- LUT_sample %>%
#   group_by(source_folder) %>%
#   mutate(source_file = map(source_folder,function(x){
#     dir(x) %>% str_subset(pattern = "metrics_summary.csv") %>%
#       str_subset(pattern = "\\.h5",negate = T)
#   })) %>%
#   unnest(source_file) %>%
#   mutate(source_file_full = paste0(source_folder,"/",source_file)) %>%
#   mutate(destination_file_full = paste0(destination,"/",sample_id,"/",source_file))
# 
# file.copy(from = LUT_transfer_file$source_file_full,to = LUT_transfer_file$destination_file_full,overwrite = T)

# run the soupx processing ------------------------------------------------
id_sample <- dir("../../data/cellranger7_out/")

# do the preprocessing over all the dataset and save the output matrices
# x <- "W8_CSF"
# file <- paste0("../../raw_data/cellranger/",x,"/outs/")
# test <- load10X(dataDir = file)

# total
# "W8_CSF"
# "W8_CSF_alfa_lipoic_acid"
# "W8_CSF_dasatinib"
# "W8_CSF_ibudilast"
# "W8_CSF_tolebrutinib"
# "W8_IgG"
# "W8_IgG_tolebrutinib"
# "W8_low_cytokines"
# "W8_untreated"

# works
# "W8_CSF"
# "W8_CSF_alfa_lipoic_acid"
# "W8_CSF_dasatinib"
# "W8_CSF_ibudilast"
# "W8_IgG"
# "W8_IgG_tolebrutinib"
# "W8_low_cytokines"
# "W8_untreated"

# fail. Extremely high contamination estimated (0.63).
# "W8_CSF_tolebrutinib"

lapply(id_sample,function(x){
  # track the progress
  print(x)
  # define the location of the output of cellranger
  file <- paste0("../../data/cellranger7_out/",x)
  # Load data and estimate soup profile
  sc <- load10X(file)
  # Estimate rho
  sc <- autoEstCont(sc)
  # Clean the data
  out <- adjustCounts(sc,roundToInt = T)
  # save the data
  DropletUtils:::write10xCounts(paste0("../../data/SoupX_default_cellranger7/",x), out)
})
