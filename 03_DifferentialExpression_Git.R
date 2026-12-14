#||=============================================================||
#||=============================================================||
#||           LOAD PACKAGES & INPUTS, SET DIRECTORIES           ||
#||=============================================================||
#||=============================================================||
library(Seurat)
library(SoupX)
library(scDblFinder)
library(SingleCellExperiment)
library(BiocParallel)
library(parallel)
library(foreach)
library(doParallel)
library(qs)
library(glmGamPoi)
library(ggplot2)

Sys.setenv(
  OMP_NUM_THREADS = 1,
  OPENBLAS_NUM_THREADS=1,
  MKL_NUM_THREADS=1,
  GOTO_NUM_THREADS=1)
set.seed(1000)
#||=====================================================||
#||            SET BASIC WORKING DIRECTORY              ||
#||=====================================================||
setwd ("")
# set name of run: 
runDirectory = "" 
SuppDir = paste0(runDirectory, "/IntermediateFiles")
AziDir = paste0(runDirectory, "/AzimuthCrossAnnotation")
Finals = paste0(runDirectory, "/FinalPlots")
#||=============================================================||
#||=============================================================||
#||                        Pseudobulk                           ||
#||=============================================================||
#||=============================================================||
#final_seu = qread(file.path(runDirectory, paste0(
#  "FinalObjects/FinalClustered_AzimuthAnnotated_SeuratObj_forDE.qs")))
#||=============================================================||
#||                   Split by Cell Type                        ||
#||=============================================================||
counts = GetAssayData(final_seu, assay = "RNA", slot = "counts")
metaFull = final_seu@meta.data[colnames(final_seu), , drop = FALSE]
metaFull$group = paste(metaFull$CellType_ID_Level1, metaFull$Sample_ID, sep = "_")
groups = split(colnames(counts), metaFull$group)
pseudo_matrix = sapply(groups, function(cells) {
  Matrix::rowSums(counts[, cells, drop = FALSE])})

cell = do.call(rbind, strsplit(colnames(pseudo_matrix), "\\_"))[,1]
datlist = lapply(unique(cell), function(x){pseudo_matrix[, cell == x]})
names(datlist) = c("Astro", "Endo", "GABA", "Glu", "Micro", "Oligo", "OPC", "VLMC")
dir.create(paste0(runDirectory, "/DE"), recursive = TRUE, showWarnings = FALSE)
qsave(datlist, file = file.path(paste0(runDirectory, "/DE"), paste0(
  "CellTypePseudo_byCellandDonor.qs"))) 
#||=============================================================||
#||                     Split by Donor                          ||
#||=============================================================||
counts = GetAssayData(final_seu, assay = "RNA", slot = "counts")
metaFull = final_seu@meta.data[colnames(final_seu), , drop = FALSE]
metaFull$group = metaFull$Sample_ID
groups = split(colnames(counts), metaFull$group)
pseudo_matrix = sapply(groups, function(cells) {
  Matrix::rowSums(counts[, cells, drop = FALSE])})
dir.create(paste0(runDirectory, "/DE"), recursive = TRUE, showWarnings = FALSE)
qsave(pseudo_matrix, file = file.path(paste0(runDirectory, "/DE"), paste0(
  "FullPseudo_byDonor.qs"))) 

# FOR REPLICATION
# #||=============================================================||
# #||                     Split For Hodge                         ||
# #||=============================================================||
# counts = GetAssayData(final_seu, assay = "RNA", slot = "counts")
# metaFull = final_seu@meta.data[colnames(final_seu), , drop = FALSE]
# metaFull$group = paste(metaFull$CellType_ID_Level2, metaFull$Sample_ID, sep = "_")
# groups = split(colnames(counts), metaFull$group)
# pseudo_matrix = sapply(groups, function(cells) {
#   Matrix::rowSums(counts[, cells, drop = FALSE])})
# cell = do.call(rbind, strsplit(colnames(pseudo_matrix), "\\_"))[,1]
# datlist = lapply(unique(cell), function(x){pseudo_matrix[, cell == x]})
# names(datlist) = c("Astro", "Endo", "GABA1", "GABA2", "Glu1", "Glu2", "Glu3", "Micro", "Oligo", "OPC", "VLMC")
# dir.create(paste0(runDirectory, "/DE"), recursive = TRUE, showWarnings = FALSE)
# qsave(datlist, file = file.path(paste0(runDirectory, "/DE"), paste0(
#   "ForHodge_CellTypePseudo_byCellandDonor.qs"))) 

#||=============================================================||
#||=============================================================||
#||                      DE BY CELLTYPE                         || 
#||=============================================================||
#||=============================================================||
library(edgeR)
library(variancePartition)
library(limma)
library(ggplot2)
library(dplyr)
datlist = qread(file.path(paste0(runDirectory, "/DE"), paste0(
  "CellTypePseudo_byCellandDonor.qs")))
# # For Hodge: 
# datlist = qread(file.path(paste0(runDirectory, "/DE"), paste0(
#   "ForHodge_RBFOX3_only_CellTypePseudo_byCellandDonor.qs")))
#||==============================||
#||            Metadata          ||
#||==============================||
MetaInd = read.csv("Final_Sample_TechnicalMetadata_scLBP_forDE.csv")
MetaInd$LIV_PM = factor(MetaInd$LIV_PM, levels = c("PM", "Living"))
MetaInd$Mean_Reads_per_Cell = as.numeric(gsub(",", "", MetaInd$Mean_Reads_per_Cell)) 
MetaInd$Fraction_Reads_in_Cells = as.numeric(MetaInd$Fraction_Reads_in_Cells)
MetaInd$Indv_ID = factor(MetaInd$Indv_ID)
rownames(MetaInd) = MetaInd$Sample_ID
#||==============================||
#||            Form              ||
#||==============================||
form = ~ LIV_PM + scale(Mean_Reads_per_Cell) + scale(Fraction_Reads_in_Cells) + (1|Batch) +
  (1|PD) + (1|Sex) + (1|Indv_ID)
#||=============================================================||
#||                  Run DE CellType Loop                       ||
#||=============================================================||
#Primary has "Astro" "Endo" "GABA" "Glu" "Micro" "Oligo" "OPC" "VLMC" 
#Hodge has "Astro" "Endo" "GABA1" "GABA2" "Glu1" "Glu2" "Glu3" "Micro" "Oligo" "OPC"  "VLMC" 
for (i in c(names(datlist))) { 
  # for (i in c("GABA1", "GABA2", "Glu1","Glu2","Glu3")) { # HODGE: Neuronal Subclusters
  cellCountMat = datlist[[paste(i)]]
  sample_id = sub(".*_", "", colnames(cellCountMat))
  colnames(cellCountMat) = sample_id
  meta = MetaInd[sample_id, ]
  meta = droplevels(meta)
  meta$Batch = factor(meta$Batch)
  meta$Indv_ID = factor(meta$Indv_ID)
  meta$PD = factor(meta$PD)
  meta$Sex = factor(meta$Sex)
  meta$LIV_PM = factor(meta$LIV_PM, levels = c("PM", "Living"))
  keep = rowSums(cellCountMat > 5) >= 0.4 * ncol(cellCountMat) & rowSums(cellCountMat >= 10) >= 5 
  counts = cellCountMat[keep, ]
  dge_obj = DGEList(counts = counts) 
  dge_obj = calcNormFactors(dge_obj)
  VST = variancePartition::voomWithDreamWeights(dge_obj, form, meta, BPPARAM = MulticoreParam(30))
  VSTdream = variancePartition::dream(VST, form, meta, BPPARAM = MulticoreParam(30))
  tab = topTable(VSTdream, coef = "LIV_PMLiving", n=nrow(dge_obj))
  write.table(tab, file = file.path(paste0(runDirectory, "/DE"), paste0(i, "_DEresults_all.txt")), sep="\t") }

#||=============================================================||
#||=============================================================||
#||                 DE FOR MERGED CELLTYPES                     || 
#||=============================================================||
#||=============================================================||
#||==============================||
#||  Form (same as by celltype)  ||
#||==============================||
form = ~ LIV_PM + scale(Mean_Reads_per_Cell) + scale(Fraction_Reads_in_Cells) + (1|Batch) + (1|PD) + (1|Sex) + (1|Indv_ID)
#||==============================||
#||            Counts            ||
#||==============================||
pseudo_matrix = qread(file.path(paste0(runDirectory, "/DE"), paste0(
  "FullPseudo_byDonor.qs")))
keep = rowSums(pseudo_matrix > 5) >= 0.4 * ncol(pseudo_matrix) & rowSums(pseudo_matrix >= 10) >= 5 
counts = pseudo_matrix[keep, ]
dge_obj = DGEList(counts = counts) 
dge_obj = calcNormFactors(dge_obj)
#||==============================||
#||             Run              ||
#||==============================||
meta = MetaInd[colnames(dge_obj),] 
table(colnames(dge_obj) == rownames(meta))
meta = droplevels(meta)
meta$Indv_ID = factor(meta$Indv_ID)
meta$Batch = factor(meta$Batch)
meta$PD = factor(meta$PD)
meta$Sex = factor(meta$Sex)
meta$LIV_PM = factor(meta$LIV_PM, levels = c("PM", "Living"))
VST = variancePartition::voomWithDreamWeights(dge_obj, form, meta, BPPARAM = MulticoreParam(30))
VSTdream = variancePartition::dream(VST, form, meta, BPPARAM = MulticoreParam(30))
tab = topTable(VSTdream, coef = "LIV_PMLiving", n=nrow(dge_obj))
write.table(tab, file = file.path(paste0(runDirectory, "/DE"), paste0(
  "AllCells_Donor_DEresults_all.txt")), sep="\t")

#||=============================================================||
#||=============================================================||
#||                    CELLTYPE LFC CORR                        ||
#||=============================================================||
#||=============================================================||
library(pheatmap)
library(psych)

cells = c("Astro", "GABA", "Glu", "Micro", "Oligo", "OPC")
list_all = list()
for (i in c(cells)) {
  obj = read.delim(file.path(paste0(runDirectory, "/DE"),  paste0(i, "_DEresults_all.txt")))
  obj$gene = rownames(obj)
  obj = obj %>% select(gene, logFC) %>% rename(!!paste0(i) := logFC)
  list_all[[i]] = obj}
LFC_list = list_all[[1]]
for (i in 2:length(list_all)) {
  LFC_list = full_join(LFC_list, list_all[[i]], by = "gene")}
rownames(LFC_list) = LFC_list$gene
LFC_list$gene = NULL
LFC_mat = as.matrix(LFC_list)
cor_mat = cor(LFC_mat, method = "spearman", use = "pairwise.complete.obs") 
res = corr.test(LFC_mat, method = "spearman", use = "pairwise")
cor_mat = res$r
