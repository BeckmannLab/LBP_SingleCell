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
# "FinalObjects", paste0("Merged_FinalSinglets_preSCT.qs")))

#||=============================================================||
#||=============================================================||
#||                     SCTransform v2                          ||
#||=============================================================||
#||=============================================================||
DefaultAssay(final_seu) = "RNA"
final_seu = SCTransform(
  final_seu, assay = "RNA", new.assay.name = "SCT", vst.flavor = "v2", variable.features.n = 3000, 
  conserve.memory = TRUE, vars.to.regress = NULL, verbose = TRUE)
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Final_Filtered_MergedObject_postSCT.qs")))
#||=============================================================||
#|| **                PCA removing HB genes                  ** ||
#||=============================================================||
VF = VariableFeatures(final_seu[["SCT"]])
VF_clean = VF[!grepl("^RPS[0-9]+$|^RPL[0-9]+$|^HBA[12]$|^HBB|^MT-", VF, ignore.case = TRUE)]
final_seu = RunPCA(final_seu, assay = "SCT", features = VF_clean, npcs = 50, verbose = FALSE)
stdev = final_seu[["pca"]]@stdev # Standard deviation of each PC
pct = stdev / sum(stdev) * 100
cumu = cumsum(pct) # PC cutoff 1: >90% cumulative variance AND <5% variance explained
co1 = which(cumu > 90 & pct < 5)[1] # PC cutoff 2: largest PC where the drop in variance explained is >0.1%
co2 = sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
min(co1, co2) # Use the more conservative cutoff
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Final_Filtered_MergedObject_postSCT_preHarmony.qs")))

#||=============================================================||
#||=============================================================||
#||                       RUN HARMONY                           ||
#||=============================================================||
#||=============================================================||
library(harmony)
pcs = 25

final_seu@meta.data$Batch = factor(final_seu@meta.data$Batch)
final_seu = RunHarmony(final_seu, "Batch", dims.use = 1:pcs, assay.use = "SCT", verbose = TRUE)
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Final_Filtered_MergedObject_postSCT_PCAdim", pcs, "_HarmonyReduced_Unclustered.qs")))

#||=============================================================||
#||=============================================================||
#||                        CLUSTERING                           ||
#||=============================================================||
#||=============================================================||
final_seu = FindNeighbors(final_seu, reduction = "harmony", dims = 1:pcs, verbose = FALSE)
final_seu = FindClusters(final_seu, resolution = 0.6,  verbose = FALSE)
final_seu = RunUMAP(final_seu, reduction = "harmony", dims = 1:pcs, reduction.name = "umap.harmony", 
                    reduction.key = "HARMONYUMAP_", verbose = FALSE)
Clust_UMAP = DimPlot(final_seu, reduction = "umap.harmony", group.by = "seurat_clusters", label = TRUE, raster = TRUE)
pdf(file.path(SuppDir, paste0("ClusterUMAP_FinalCellSet_Resolution0.6_SCTplusHarmony_PCAdim", pcs, ".pdf")))
print(Clust_UMAP)
dev.off()
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Final_Filtered_MergedObject_SCTplusHarmony_Res0.6_PCAdim", pcs, "forCellTypeAnnotation.qs")))
#||=============================================================||
#||                    BROAD CELL MARKERS                       ||
#||=============================================================||
# DefaultAssay(final_seu) = "SCT"
# MarkerPlot = FeaturePlot(final_seu, reduction = "umap.harmony", features = c(
#   "RBFOX3", "SLC17A7", "GAD1", "AQP4", "MBP", "PDGFRA", "CX3CR1", "CLDN5"), raster = TRUE, ncol = 2)
# pdf(file.path(SuppDir, paste0("FinalSet_CellMarker_FeaturePlot_UMAP_SCTransform_plusHarmony_PCAdim", pcs, ".pdf")),
#     width = 12, height = 18)
# print(MarkerPlot)
# dev.off()
#||=============================================================||
#||                     QC VARIABLES                            ||
#||=============================================================||
batch_UMAP = DimPlot(final_seu, reduction = "umap.harmony", group.by = "Batch", shuffle = TRUE, raster = TRUE)
Subj_UMAP = DimPlot(final_seu, reduction = "umap.harmony", group.by = "Sample_ID", shuffle = TRUE, raster = TRUE)
pdf(file.path(SuppDir, paste0("CovariatePlots_UMAP_FinalSet_SCTplusHarmony_PCAdim", pcs, ".pdf")))
print(batch_UMAP)
print(Subj_UMAP)
dev.off()
QC_plots = FeaturePlot(final_seu, reduction = "umap.harmony", features = c("nCount_RNA", "nFeature_RNA"), max.cutoff = "q99", raster = TRUE)
MT_plot = FeaturePlot(final_seu, reduction = "umap.harmony", features = "percent.mt", max.cutoff = "q99", raster = TRUE)
DoubletScore_plot = FeaturePlot(final_seu, reduction = "umap.harmony", features = "scDblFinder.score", max.cutoff = "q99", raster = TRUE)
pdf(file.path(SuppDir, paste0("QC_FeaturePlots_UMAP_FinalSet_SCTplusHarmony_PCAdim", pcs, ".pdf")))
print(QC_plots)
print(MT_plot)
print(DoubletScore_plot)
dev.off()

#||=============================================================||
#||=============================================================||
#||                  Azimuth on Merged Object                   ||
#||=============================================================||
#||=============================================================||
library(Azimuth)
set.seed(1000)
DefaultAssay(final_seu) = "SCT"
options(future.globals.maxSize = 2 * 1024^3)
azi_seu = RunAzimuth(query = final_seu, reference = "humancortexref")
options(future.globals.maxSize = 500 * 1024^2)
qsave(azi_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "AzimuthAnnotated_FinalSet_PCAdim25_ClusterRes0.6.qs"))) 
#||==============================||
#||          Evaluate            ||
#||==============================||
Azi_UMAP = DimPlot(azi_seu, reduction = "umap.harmony", group.by = "predicted.subclass", label = TRUE, raster = TRUE)
pdf(file.path(SuppDir, paste0("Azimuth_FinalSet_PredictedSubclass_FullSeurat_PCAdim", pcs, ".pdf")));
print(Azi_UMAP)
dev.off()
tab = table(azi_seu$seurat_clusters, azi_seu$predicted.subclass)
tab_pct = prop.table(tab, margin = 1) * 100
round(tab_pct, 2)
max_pct = apply(tab_pct, 1, max)
max_cell = colnames(tab_pct)[apply(tab_pct, 1, which.max)]
Azimuth_cluster_assignment = data.frame(Cluster = rownames(tab_pct), Azimuth_CellType = max_cell, Percent = max_pct)
write.csv(Azimuth_cluster_assignment, file = file.path(SuppDir, paste0(
  "AzimuthAnno_FinalSetby_SeuratCluster_res0.6.csv"))) 

#||=============================================================||
#||=============================================================||
#||               AZIMUTH ANNOTATION BY CLUSTER                 ||
#||=============================================================||
#||=============================================================||
# LEVEL 1
azi_seu$predicted.broad = as.character(azi_seu$predicted.subclass)
# EXCITATORY NEURONS: 
azi_seu$predicted.broad[grepl("IT|CT|ET|NP|L6b", azi_seu$predicted.subclass)] = "Glu"
# INHIBITORY NEURONS: 
azi_seu$predicted.broad[grepl("Pvalb|Sst|Vip|Lamp5|Sncg", azi_seu$predicted.subclass)] = "GABA"

azi_seu$predicted.broad[grepl("L2/3 IT", azi_seu$predicted.subclass)] = "Glu1" #IT_superficial"
azi_seu$predicted.broad[grepl("L5 IT|L6 IT|L6 IT Car3", azi_seu$predicted.subclass)] = "Glu2" #IT_deep"
azi_seu$predicted.broad[grepl("L5 ET|L5/6 NP|L6 CT|L6b", azi_seu$predicted.subclass)] = "Glu3" #Deep_projection"
azi_seu$predicted.broad[grepl("Pvalb|Sst", azi_seu$predicted.subclass)] = "GABA1"
azi_seu$predicted.broad[grepl("Vip|Lamp5|Sncg", azi_seu$predicted.subclass)] = "GABA2"

tab_broad = table(azi_seu$SCT_snn_res.0.6, azi_seu$predicted.broad)
tab_broad_pct = prop.table(tab_broad, margin = 1) * 100
max_broad_pct = apply(tab_broad_pct, 1, max)
max_broad_cell = colnames(tab_broad_pct)[apply(
  tab_broad_pct, 1, which.max)]
Azimuth_broad_assignment = data.frame(
  Cluster = rownames(tab_broad_pct), Azimuth_Broad = max_broad_cell,
  Percent = max_broad_pct)
write.csv(Azimuth_broad_assignment, file = file.path(SuppDir, paste0(
  "AzimuthAnno_FinalSet_MergedAnnotations_bySeuratCluster_res0.6.csv"))) 
top1 = apply(tab_broad_pct, 1, function(x) {
  sort(x, decreasing = TRUE)[1] })
top2 = apply(tab_broad_pct, 1, function(x) {
  sort(x, decreasing = TRUE)[2] })
top3 = apply(tab_broad_pct, 1, function(x) {
  sort(x, decreasing = TRUE)[3] })
top1_type = apply(tab_broad_pct, 1, function(x) {
  names(sort(x, decreasing = TRUE))[1] })
top2_type = apply(tab_broad_pct, 1, function(x) {
  names(sort(x, decreasing = TRUE))[2] })
top3_type = apply(tab_broad_pct, 1, function(x) {
  names(sort(x, decreasing = TRUE))[3] })
Azimuth_top3 = data.frame(
  Cluster = rownames(tab_broad_pct),
  Top_CellType = top1_type, Top_Percent = top1,
  Second_CellType = top2_type, Second_Percent = top2,
  Third_CellType = top3_type, Third_Percent = top3)
Azimuth_top3[Azimuth_top3$Top_Percent < 70,]

#||=============================================================||
#||=============================================================||
#||               RECLUSTER & ANNOTATE CLUSTER 3               ||
#||=============================================================||
#||=============================================================|| 
#Cluster Top_CellType Top_Percent Second_CellType Second_Percent Third_CellType Third_Percent
# 3      Oligo        35.02611    Glu3            31.46788       Glu2           11.99524
Idents(final_seu) = "SCT_snn_res.0.6"
Cluster3 = WhichCells(final_seu, idents = c("3"))
Cluster3_seu = subset(final_seu, cells = Cluster3)
DefaultAssay(Cluster3_seu) = "RNA" # WANT TO USE RAW COUNTS
Cluster3_seu[["SCT"]] = NULL  # WANT TO REMOVE THE SCT 
Cluster3_seu = SCTransform(Cluster3_seu, assay = "RNA", new.assay.name = "SCT", vst.flavor = "v2", variable.features.n = 3000, 
                           conserve.memory = TRUE, vars.to.regress = NULL, verbose = TRUE)
Cluster3_seu = RunPCA(Cluster3_seu, assay = "SCT", npcs = 50)
pcs  = 10

Cluster3_seu = RunHarmony(Cluster3_seu, "Batch", dims.use = 1:pcs, assay.use = "SCT", verbose = TRUE)
Cluster3_seu = FindNeighbors(Cluster3_seu, reduction = "harmony", dims = 1:pcs, verbose = FALSE)
Cluster3_seu = RunUMAP(Cluster3_seu, reduction = "harmony", dims = 1:pcs, reduction.name = "umap.harmony", 
                       reduction.key = "HARMONYUMAP_", verbose = FALSE)
Cluster3_seu = FindClusters(Cluster3_seu, resolution = 0.4, verbose = FALSE) 

Clu3_UMAP = DimPlot(Cluster3_seu, reduction = "umap.harmony", group.by = "seurat_clusters", label = TRUE, raster = TRUE)
pdf(file.path(SuppDir, paste0("Cluster3_Reclustered_SeuratClusters0.4res.pdf")));
print(Clu3_UMAP)
dev.off()

DefaultAssay(Cluster3_seu) = "SCT"
options(future.globals.maxSize = 2 * 1024^3)
Cluster3_azi = RunAzimuth(query = Cluster3_seu, reference = "humancortexref")
options(future.globals.maxSize = 500 * 1024^2)
Azi3_UMAP = DimPlot(Cluster3_azi, reduction = "umap.harmony", group.by = "predicted.subclass", label = TRUE, raster = TRUE)
pdf(file.path(SuppDir, paste0("Azimuth_Cluster3_ReclusteredPredictedSubclass.pdf")));
print(Azi3_UMAP)
dev.off()

Cluster3_azi$predicted.broad = as.character(Cluster3_azi$predicted.subclass)
Cluster3_azi$predicted.broad[grepl("L2/3 IT", Cluster3_azi$predicted.subclass)] = "Glu1" #IT_superficial"
Cluster3_azi$predicted.broad[grepl("L5 IT|L6 IT|L6 IT Car3", Cluster3_azi$predicted.subclass)] = "Glu2" #IT_deep"
Cluster3_azi$predicted.broad[grepl("L5 ET|L5/6 NP|L6 CT|L6b", Cluster3_azi$predicted.subclass)] = "Glu3" #Deep_projection"
Cluster3_azi$predicted.broad[grepl("Pvalb|Sst", Cluster3_azi$predicted.subclass)] = "GABA1"
Cluster3_azi$predicted.broad[grepl("Vip|Lamp5|Sncg", Cluster3_azi$predicted.subclass)] = "GABA2"
tab_broad = table(Cluster3_azi$SCT_snn_res.0.4, Cluster3_azi$predicted.broad)
tab_broad_pct = prop.table(tab_broad, margin = 1) * 100
top1 = apply(tab_broad_pct, 1, function(x) {
  sort(x, decreasing = TRUE)[1] })
top2 = apply(tab_broad_pct, 1, function(x) {
  sort(x, decreasing = TRUE)[2] })
top3 = apply(tab_broad_pct, 1, function(x) {
  sort(x, decreasing = TRUE)[3] })
top1_type = apply(tab_broad_pct, 1, function(x) {
  names(sort(x, decreasing = TRUE))[1] })
top2_type = apply(tab_broad_pct, 1, function(x) {
  names(sort(x, decreasing = TRUE))[2] })
top3_type = apply(tab_broad_pct, 1, function(x) {
  names(sort(x, decreasing = TRUE))[3] })
Azimuth_top3 = data.frame(
  Cluster = rownames(tab_broad_pct),
  Top_CellType = top1_type, Top_Percent = top1,
  Second_CellType = top2_type, Second_Percent = top2,
  Third_CellType = top3_type, Third_Percent = top3)
write.csv(Azimuth_top3, file = file.path(SuppDir, paste0(
  "Cluster3_Subclustered_Azimuth_Top3_BroadCelltypeAnno_bySeuratCluster_res0.4.csv"))) 
Cluster3_seu$CellType_ID_Level2 = NA_character_
Cluster3_seu$CellType_ID_Level2[Idents(Cluster3_seu) %in% c("0", "3", "5", "6", "7", "8", "9")] = "Oligo"
Cluster3_seu$CellType_ID_Level2[Idents(Cluster3_seu) %in% c("1", "2", "4")] = "Glu1"

#||=============================================================||
#||=============================================================||
#||                 DEFINE FULL SET ANNOTATIONS                 ||
#||=============================================================||
#||=============================================================||
Idents(object = final_seu) = "SCT_snn_res.0.6"
final_seu$CellType_ID_Level2 = as.character(Idents(final_seu))
Oligo = WhichCells(final_seu,  idents = c("0", "1", "2", "8", "20", "28"))
final_seu$CellType_ID_Level2[Oligo] = "Oligo"
Astro = WhichCells(final_seu,  idents = c("9", "14", "21"))
final_seu$CellType_ID_Level2[Astro] = "Astro"
Micro = WhichCells(final_seu,  idents = c("7"))
final_seu$CellType_ID_Level2[Micro] = "Micro"
Endo = WhichCells(final_seu,  idents = c("22"))
final_seu$CellType_ID_Level2[Endo] = "Endo"
VLMC = WhichCells(final_seu,  idents = c("25", "29")) 
final_seu$CellType_ID_Level2[VLMC] = "VLMC"
OPC = WhichCells(final_seu,  idents = c("11"))
final_seu$CellType_ID_Level2[OPC] = "OPC"
GABA1 = WhichCells(final_seu,  idents = c("15", "16"))
final_seu$CellType_ID_Level2[GABA1] = "GABA1"
GABA2 = WhichCells(final_seu,  idents = c("12", "23", "24"))
final_seu$CellType_ID_Level2[GABA2] = "GABA2"
Glu1 = WhichCells(final_seu,  idents = c("4", "5", "6", "10", "26", "27", "30"))
final_seu$CellType_ID_Level2[Glu1] = "Glu1"
Glu2 = WhichCells(final_seu,  idents = c("17", "18", "19"))
final_seu$CellType_ID_Level2[Glu2] = "Glu2"
Glu3 = WhichCells(final_seu,  idents = c("13"))
final_seu$CellType_ID_Level2[Glu3] = "Glu3"

cluster3_labels = Cluster3_seu$CellType_ID_Level2
names(cluster3_labels) = colnames(Cluster3_seu)
match = intersect(colnames(final_seu), names(cluster3_labels))
anno_match = match[!is.na(cluster3_labels[match])]
final_seu$CellType_ID_Level2[anno_match] = cluster3_labels[anno_match]
#||==============================||
#||   Plot Level 2 Annotations   ||
#||==============================||
Idents(object = final_seu) = "CellType_ID_Level2"
p1_plot = DimPlot(final_seu, reduction = "umap.harmony", label = TRUE, label.size = 6,
                  group.by = "CellType_ID_Level2", shuffle = TRUE, seed = 42)
pdf(file.path(SuppDir, paste0("Level2_CellTypeAnnotation_FinalCellSet.pdf")));
print(p1_plot)
dev.off()

Glu = WhichCells(final_seu,  idents = c("Glu1", "Glu2", "Glu3"))
final_seu = SetIdent(final_seu, cells = Glu, value = "Glu")
GABA = WhichCells(final_seu,  idents = c("GABA1", "GABA2"))
final_seu = SetIdent(final_seu, cells = GABA, value = "GABA")
final_seu[["CellType_ID_Level1"]] = Idents(object = final_seu)
#GABA    Glu  Astro  Oligo   Endo  Micro    OPC   VLMC 
#35963 120021  29844 129739   4303  16773  11681   3251 
#||==============================||
#||   Plot Level 1 Annotations   ||
#||==============================||
Idents(object = final_seu) = "CellType_ID_Level1"
p2_plot = DimPlot(final_seu, reduction = "umap.harmony", label = TRUE, label.size = 6,
                  group.by = "CellType_ID_Level1", shuffle = TRUE, seed = 42)
pdf(file.path(SuppDir, paste0("Level1_CellTypeAnnotation_FinalCellSet.pdf")));
print(p2_plot)
dev.off()
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "FinalClustered_AzimuthAnnotated_SeuratObj_forDE.qs")))

