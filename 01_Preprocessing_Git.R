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
sampleDir = "~/RawSampleFiles"

# FROM RAW 10x OUTPUT 
#||=============================================================||
#||=============================================================||
#||    Split the Raw and Filtered Barcode Matrices by Sample    ||
#||=============================================================||
#||=============================================================||
map = read.csv("Final_LBP_SingleCell_PTID_filePath.csv")
ID_names = map$Sample_ID
raw.mat = list()
filt.mat = list()
for (i in 1:nrow(map)) {
  SampleID = map$Sample_ID[i]
  file = map$Path[i]
  cat("---- Loading Barcode Matrices from sample:", SampleID, "==>", i, "of", nrow(map), "\n")
  raw.mat[[i]] = Read10X(paste0(file, "/outs/raw_feature_bc_matrix/"))
  filt.mat[[i]] = Read10X(paste0(file, "/outs/filtered_feature_bc_matrix/")) }
ID_names = map$Sample_ID
names(raw.mat) = ID_names
names(filt.mat) = ID_names
# save(raw.mat, filt.mat, file = "10xRawFilt_BarcodeMatrices.RData")
# save(raw.mat, filt.mat, file = "Final_10xRawFilt_BarcodeMatrices.RData")
# load("10xRawFilt_BarcodeMatrices.RData")
if (exists("filt.mat") && is.list(filt.mat)) {
  for (i in names(filt.mat)) {
    qsave(filt.mat[[i]], file = file.path(sampleDir, paste0("sample_", i, "_FiltMat.qs"))) }
  if (exists("raw.mat") && is.list(raw.mat)) {
    for (i in intersect(names(filt.mat), names(raw.mat))) {
      qsave(raw.mat[[i]], file = file.path(sampleDir, paste0("sample_", i, "_RawMat.qs"))) }
  } else {
    message("raw.mat not found. SoupX will not run") }}
#||=====================================================||
#||              LOG FILE FOR LARGE JOB                 ||
#||=====================================================||
log_file = file.path(getwd(), runDirectory, "run_error_log.txt")
summary_file = file.path(getwd(), runDirectory, "run_summary.txt")
dir.create(dirname(log_file), recursive = TRUE, showWarnings = FALSE)
notify_error = function(sample_name = NA, err_condition) {
  ts = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  err_msg = conditionMessage(err_condition)
  call_trace = tryCatch({
    paste(capture.output(sys.calls()), collapse = "\n") }, 
    error = function(e) "trace unavailable")
  entry = paste0(
    "------\n", "TIME: ", ts, "\n", "SAMPLE: ", ifelse(is.na(sample_name), "<unknown>", sample_name), "\n",
    "ERROR: ", err_msg, "\n", "CALLS:\n", call_trace, "\n", "------\n\n" )
  tryCatch({
    cat(entry, file = log_file, append = TRUE)}, 
    error = function(e) {
      message("Failed to write to log file: ", conditionMessage(e))})
  message("[ERROR] sample =", sample_name, " time = ", ts, " : ", err_msg) }

#||=============================================================||
#||=============================================================||
#||                SAMPLE PROCESSING: function 1                ||
#||=============================================================||
#||=============================================================||
process_sample = function(sample_name, sampleDir) {
  tryCatch({
    toc_path = file.path(sampleDir, paste0("sample_", sample_name, "_FiltMat.qs"))
    tod_path = file.path(sampleDir, paste0("sample_", sample_name, "_RawMat.qs"))
    if (!file.exists(toc_path)) stop("Missing toc file: ", toc_path)
    FiltMat = qread(toc_path)
    #||=====================================================||
    #||       Normalization & Clustering for SoupX          ||
    #||=====================================================||
    seurat_obj = CreateSeuratObject(counts = FiltMat, min.cells = 3, min.features = 200) 
    seurat_obj = NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
    seurat_obj = FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000, verbose = FALSE)
    seurat_obj = ScaleData(seurat_obj, features = VariableFeatures(seurat_obj), verbose = FALSE)
    seurat_obj = RunPCA(seurat_obj, npcs = 30, verbose = FALSE)
    seurat_obj = FindNeighbors(seurat_obj, dims = 1:20, verbose = FALSE)
    seurat_obj = RunUMAP(seurat_obj, dims = 1:20, verbose = FALSE)
    seurat_obj = FindClusters(seurat_obj, verbose = FALSE)
    out = list()
    out$originalSeurat = seurat_obj
    dir.create(file.path(runDirectory, "SoupX_Inputs"), recursive = TRUE, showWarnings = FALSE)
    qsave(seurat_obj, file = file.path(runDirectory, "SoupX_Inputs", paste0(sample_name, "_SeuratObj_forSoupX.qs")))
    #||=====================================================||
    #||          Run SoupX & Adjust Sample Counts           || 
    #||=====================================================||
    if (file.exists(tod_path)) {
      RawMat = qread(tod_path)
      SC = SoupChannel(tod = RawMat, toc = FiltMat)
      meta = seurat_obj@meta.data
      umap = seurat_obj@reductions$umap@cell.embeddings
      SC = setClusters(SC, setNames(meta$seurat_clusters, rownames(meta)))
      SC = setDR(SC, umap)
      SC = autoEstCont(SC, forceAccept = TRUE)
      adj.mat = adjustCounts(SC, roundToInt = TRUE)
      out$AdjustedCounts = adj.mat
      out$SoupChannel = SC
      dir.create(file.path(runDirectory, "SoupX_Outputs"), recursive = TRUE, showWarnings = FALSE)
      qsave(adj.mat, file = file.path(runDirectory, "SoupX_Outputs", paste0(sample_name, "_SoupX_adjMatrix.qs")))
      qsave(SC, file = file.path(runDirectory, "SoupX_Outputs", paste0(sample_name, "_SoupChannel.qs")))
      SeuratFinal = CreateSeuratObject(counts = adj.mat, min.cells = 3, min.features = 0)
      SeuratFinal[["percent.mt"]] = PercentageFeatureSet(SeuratFinal, pattern = "^MT-")
      SeuratFinal[["percent.ribo"]] = PercentageFeatureSet(SeuratFinal, pattern = "^RPS|^RPL")
      SeuratFinal[["percent.hb"]] = PercentageFeatureSet(SeuratFinal, pattern = "^HB[AB]") 
      SeuratFinal[["percent.hla"]] = PercentageFeatureSet(SeuratFinal, pattern = "^HLA") 
      dir.create(file.path(runDirectory, "Final_SoupX_OutputFiles"), recursive = TRUE, showWarnings = FALSE)
      qsave(SeuratFinal, file = file.path(runDirectory, "Final_SoupX_OutputFiles", paste0(
        sample_name, "_SoupXadjSeuratObj_unfiltered.qs")))
      #||=====================================================||
      #||                       Filter                        || 
      #||=====================================================||
      SeuratFinal_filt = SeuratFinal[, !(SeuratFinal$percent.mt >= 1)] 
      SeuratFinal_filt = SeuratFinal_filt[, !(SeuratFinal_filt$nCount_RNA <= 200)] 
      SeuratFinal_filt = SeuratFinal_filt[, !(SeuratFinal_filt$nFeature_RNA <= 200)]  
      qsave(SeuratFinal_filt, file = file.path(runDirectory, "Final_SoupX_OutputFiles", paste0(
        sample_name, "_SoupXadjSeuratObj_filtered.qs"))) }
    sampleObj_SCE = as.SingleCellExperiment(SeuratFinal_filt)
    sampleObj_SCE = scDblFinder(sampleObj_SCE, clusters = sampleObj_SCE$seurat_clusters)
    # Add scDblFinder results to Seurat object.
    SeuratFinal_filt$scDblFinder.score = sampleObj_SCE$scDblFinder.score[
      match(colnames(SeuratFinal_filt), colnames(sampleObj_SCE))]
    SeuratFinal_filt$scDblFinder.class = sampleObj_SCE$scDblFinder.class[
      match(colnames(SeuratFinal_filt), colnames(sampleObj_SCE))]
    dir.create(file.path(runDirectory, "DoubletDetection"), recursive = TRUE, showWarnings = FALSE)
    qsave(SeuratFinal_filt, file = file.path(runDirectory, "DoubletDetection", paste0(
      sample_name,"_SeuratObject_QCFiltered_withDoublets.qs")))
    singlets = SeuratFinal_filt[, SeuratFinal_filt$scDblFinder.class == "singlet"]
    dir.create(file.path(runDirectory, "Final_bySampleFilteredObjects"), recursive = TRUE, showWarnings = FALSE)
    qsave(singlets, file = file.path(runDirectory, "Final_bySampleFilteredObjects", paste0(
      sample_name, "_SeuratObject_FilteredSinglets.qs")))
    #||=====================================================||
    #||               Save some QC Metrics                  || 
    #||=====================================================||
    n_initial = ncol(SeuratFinal)
    n_QC = ncol(SeuratFinal_filt)
    n_doublets = sum(SeuratFinal_filt$scDblFinder.class == "doublet", na.rm = TRUE)
    n_final = ncol(singlets)
    summary = data.frame(
      Sample_ID = sample_name, n_initial = n_initial, n_QC = n_QC,
      n_doublets = n_doublets, pct_doublets = 100 * n_doublets / n_QC,
      n_finalSinglets = n_final, 
      median_nCount_RNA = median(SeuratFinal_filt$nCount_RNA, na.rm = TRUE),
      median_nFeature_RNA = median(SeuratFinal_filt$nFeature_RNA, na.rm = TRUE),
      median_percent_mt = median(SeuratFinal_filt$percent.mt, na.rm = TRUE))
    qsave(summary, file = file.path(runDirectory, "Final_bySampleFilteredObjects", paste0(sample_name, "_ProcessingSummary.qs")))
    rm(FiltMat, RawMat, seurat_obj, SC, adj.mat, SeuratFinal, SeuratFinal_filt, sampleObj_SCE, singlets)
    gc()
    list(sample = sample_name, status = "success", summary = summary) },
    error = function(e) {
      notify_error(sample_name, e)
      list(sample = sample_name, status = "error", message = conditionMessage(e)) })}
#||==============================||
#||             Run              ||
#||==============================||
sample_names = ID_names
sample_names = sample_names[!sample_names == "T-4639.3"] #this is a duplicate of PT-256R
bpparam = MulticoreParam(workers = 60, progressbar = TRUE)
results_list = bplapply(sample_names, FUN = function(x) {
  process_sample(sample_name = x, sampleDir = sampleDir) },
  BPPARAM = bpparam)
#||==============================||
#||           QC Summary         ||
#||==============================||
QC_summary = do.call(rbind, lapply(results_list, function(x) x$summary))
rownames(QC_summary) = NULL
# ~9.5% doublet rate is high enough that should be reported and distribution inspected
write.csv(QC_summary, file = file.path(runDirectory, paste0(
  "QC_summary_perSample_CellCounts_PrePostQC.csv")))
#||=============================================================||
#||=============================================================||
#||                   MAKE FULL SEURAT OBJECT                   ||
#||=============================================================||
#||=============================================================||
files = list.files(file.path(runDirectory, "Final_bySampleFilteredObjects"), pattern = "_SeuratObject_FilteredSinglets.qs$")
seuratList = list()
for (i in seq_along(files)) {
  ID = gsub("_SeuratObject_FilteredSinglets.qs", "", files[i])
  file_path = file.path(runDirectory, "Final_bySampleFilteredObjects", files[i])
  seuratList[[ID]] = qread(file_path)}
final_seu = merge(x = seuratList[[1]], y = seuratList[-1], add.cell.ids = names(seuratList), project = "LBP")
rm(seuratList)
DefaultAssay(final_seu) = "RNA"
final_seu[["RNA"]] = JoinLayers(final_seu[["RNA"]])
final_seu@meta.data$SampleID_10x = gsub("_.*", "", rownames(final_seu@meta.data))

FinalMeta = read.csv("Final_Sample_Metadata_scLBP_corrected.csv")
FinalMeta = FinalMeta[,-1]
setdiff(unique(final_seu$SampleID_10x), FinalMeta$Sample_ID)
setdiff(FinalMeta$Sample_ID, unique(final_seu$SampleID_10x))
idx = match(final_seu$SampleID_10x, FinalMeta$Sample_ID)
final_seu = AddMetaData(object = final_seu, metadata = FinalMeta[idx, , drop = FALSE])
dir.create(file.path(runDirectory, "MergedObjects"), recursive = TRUE, showWarnings = FALSE)
qsave(final_seu, file = file.path(runDirectory,"MergedObjects", paste0(
  "Merged_FilteredSinglets_preSCT.qs")))

#####||=================================================================================||#####
#####||  THERE ARE QC STEPS TO GET FROM Merged_FilteredSinglets_preSCT.qs TO FINAL SET  ||#####
#####|| TO SKIP AND ISOLATE FINAL SET, REMOVE IDs: RemovedCells_PostMerge_Inventory.csv ||#####
#####||         FROM: "MergedObjects", paste0("Merged_FilteredSinglets_preSCT.qs")))    ||#####
#####||=================================================================================||#####
# After iterating through all steps with this object, clustering (0.6) 
# identified 2 small island clusters representing very few donors; 33 and 34
# removing these and re-iterating also identified cluster 32 
removal_postMerge = read.csv(file.path(SuppDir, paste0("RemovedCells_PostMerge_Inventory.csv")))
subset_seu = qread(file.path(runDirectory,"MergedObjects", paste0("Merged_FilteredSinglets_preSCT.qs")))
final_seu = subset(subset_seu, cells = removal_postMerge$CellID, invert = TRUE)
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Merged_FinalSinglets_preSCT.qs")))

#||=============================================================||
#||=============================================================||
#||                     SCTransform v2                          ||
#||=============================================================||
#||=============================================================||
#final_seu = qread(file.path(runDirectory,"FinalObjects", paste0("Merged_FinalSinglets_preSCT.qs")))
DefaultAssay(final_seu) = "RNA"
final_seu = SCTransform(final_seu, assay = "RNA", new.assay.name = "SCT",
                        vst.flavor = "v2", variable.features.n = 3000, 
                        conserve.memory = TRUE, vars.to.regress = NULL, verbose = TRUE)
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Merged_FinalSinglets_postSCT.qs")))

#||=============================================================||
#|| **                PCA removing HB genes                  ** ||
#||=============================================================||
#final_seu = qread(file.path(runDirectory,"FinalObjects", paste0("Merged_FinalSinglets_postSCT.qs")))
VF = VariableFeatures(final_seu[["SCT"]])
VF_clean = VF[!grepl("^RPS[0-9]+$|^RPL[0-9]+$|^HBA[12]$|^HBB|^MT-", VF, ignore.case = TRUE)] # [1] 2961
final_seu = RunPCA(final_seu, assay = "SCT", features = VF_clean, npcs = 50, verbose = FALSE)
stdev = final_seu[["pca"]]@stdev # Standard deviation of each PC
pct = stdev / sum(stdev) * 100
cumu = cumsum(pct) # PC cutoff 1: >90% cumulative variance AND <5% variance explained
co1 = which(cumu > 90 & pct < 5)[1] # PC cutoff 2: largest PC where the drop in variance explained is >0.1%
co2 = sort(which((pct[1:length(pct) - 1] - pct[2:length(pct)]) > 0.1), decreasing = TRUE)[1] + 1
min(co1, co2) # Use the more conservative cutoff
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Merged_FinalSinglets_postSCT_preHarmony.qs")))

#||=============================================================||
#||=============================================================||
#||                       RUN HARMONY                           ||
#||=============================================================||
#||=============================================================||
#final_seu = qread(file.path(runDirectory,"FinalObjects", paste0("Merged_FinalSinglets_postSCT_preHarmony.qs")))
pcs = 25
final_seu@meta.data$Batch = factor(final_seu@meta.data$Batch)
final_seu = RunHarmony(final_seu, "Batch", dims.use = 1:pcs, assay.use = "SCT", verbose = TRUE)
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Merged_FinalSinglets_postSCT_PCAdim", pcs, "_HarmonyReduced_Unclustered.qs")))

#||=============================================================||
#||=============================================================||
#||                        CLUSTERING                           ||
#||=============================================================||
#||=============================================================||
final_seu = FindNeighbors(final_seu, reduction = "harmony", dims = 1:pcs, verbose = FALSE)
final_seu = FindClusters(final_seu, resolution = 0.6,  verbose = FALSE) 
final_seu = FindClusters(final_seu, resolution = 0.8,  verbose = FALSE) 
final_seu = RunUMAP(final_seu, reduction = "harmony", dims = 1:pcs, reduction.name = "umap.harmony", 
                    reduction.key = "HARMONYUMAP_", verbose = FALSE)
Clust_UMAP1 = DimPlot(final_seu, reduction = "umap.harmony", group.by = "SCT_snn_res.0.6",
                      label = TRUE, raster = TRUE)
Clust_UMAP2 = DimPlot(final_seu, reduction = "umap.harmony", group.by = "SCT_snn_res.0.8",
                      label = TRUE, raster = TRUE)
pdf(file.path(SuppDir, paste0("ClusterUMAP_FinalSet_Resolution0.6_SCTplusHarmony_PCAdim", pcs, ".pdf")))
print(Clust_UMAP1)
dev.off()
pdf(file.path(SuppDir, paste0("ClusterUMAP_FinalSet_Resolution0.8_SCTplusHarmony_PCAdim", pcs, ".pdf")))
print(Clust_UMAP2)
dev.off()
qsave(final_seu, file = file.path(runDirectory,"FinalObjects", paste0(
  "Merged_FinalSeuratObject_forCellTypeAnnotation_PCAdim", pcs, ".qs")))
#||=============================================================||
#||                    BROAD CELL MARKERS                       ||
#||=============================================================||
DefaultAssay(final_seu) = "SCT"
MarkerPlot = FeaturePlot(final_seu, reduction = "umap.harmony", features = c(
  "RBFOX3", "SLC17A7", "GAD1", "AQP4", "MBP", "PDGFRA", "CX3CR1", "CLDN5"),
  raster = TRUE, ncol = 2)
pdf(file.path(SuppDir, paste0(
  "CellMarker_FeaturePlot_FinalSet_SCTransform_plusHarmony_PCAdim", pcs, ".pdf")),
  width = 12, height = 18)
print(MarkerPlot)
dev.off()
#||=============================================================||
#||                     QC VARIABLES                            ||
#||=============================================================||
batch_UMAP = DimPlot(final_seu, reduction = "umap.harmony", group.by = "Batch", shuffle = TRUE, raster = TRUE)
Subj_UMAP = DimPlot(final_seu, reduction = "umap.harmony", group.by = "Sample_ID", shuffle = TRUE, raster = TRUE)
nCount_UMAP = FeaturePlot(final_seu, reduction = "umap.harmony", features = "nCount_RNA", 
                          max.cutoff = "q99", raster = TRUE)
nFeature_UMAP = FeaturePlot(final_seu, reduction = "umap.harmony", features = "nFeature_RNA", 
                            max.cutoff = "q99", raster = TRUE)
MT_plot = FeaturePlot(final_seu, reduction = "umap.harmony", features = "percent.mt", 
                      max.cutoff = "q99", raster = TRUE)
scDbl_plot = FeaturePlot(final_seu, reduction = "umap.harmony", features = "scDblFinder.score", 
                         max.cutoff = "q99", raster = TRUE)

pdf(file.path(SuppDir, paste0("Covariate_QC_UMAPplots_FinalCellSet.pdf")))
print(batch_UMAP)
print(Subj_UMAP)
print(nCount_UMAP)
print(nFeature_UMAP)
print(MT_plot)
print(scDbl_plot)
dev.off()
