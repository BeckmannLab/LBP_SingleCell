
#||=============================================================||
#||=============================================================||
#||                    GO Term Enrichment                       ||
#||=============================================================||
#||=============================================================||
library(topGO)
library(org.Hs.eg.db)
library(rrvgo)
library(AnnotationDbi)

cells = c("Astro", "GABA", "Glu", "GABA1", "GABA2", "Glu1", "Glu2", "Glu3",
          "Micro", "Oligo","OPC", "Endo", "VLMC")
de_dir = file.path(runDirectory, "DE")
go_dir = file.path(runDirectory, "GO")
if (!dir.exists(go_dir)) { dir.create(go_dir, recursive = TRUE) }
clean_symbols <- function(x) {
  x = as.character(x)
  x = sub("\\..*$", "", x)   # remove version suffix if present
  x = x[!is.na(x) & x != ""]
  unique(x) }
get_symbols = function(dat) {
  if ("SYMBOL" %in% colnames(dat)) { genes = dat$SYMBOL
  } else if ("Gene" %in% colnames(dat)) { genes = dat$Gene
  } else if ("gene" %in% colnames(dat)) { genes = dat$gene
  } else { genes = rownames(dat) }
  clean_symbols(genes) }
for (cell in cells) {
  infile = file.path(de_dir, paste0(cell, "_DEresults_all.txt"))
  DE_all = read.delim(infile, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
  DE_all = as.data.frame(DE_all)
  if ("SYMBOL" %in% colnames(DE_all)) {
    DE_all$GO_SYMBOL = sub("\\..*$", "", as.character(DE_all$SYMBOL))
  } else if ("Gene" %in% colnames(DE_all)) {
    DE_all$GO_SYMBOL = sub("\\..*$", "", as.character(DE_all$Gene))
  } else if ("gene" %in% colnames(DE_all)) {
    DE_all$GO_SYMBOL = sub("\\..*$", "", as.character(DE_all$gene))
  } else {
    DE_all$GO_SYMBOL = sub("\\..*$", "", rownames(DE_all))}
  universe_symbols = unique(DE_all$GO_SYMBOL)
  universe_symbols = universe_symbols[!is.na(universe_symbols) & universe_symbols != ""]
  living_genes = DE_all$GO_SYMBOL[!is.na(DE_all$logFC) & !is.na(DE_all$adj.P.Val) &
                                    DE_all$logFC > 0 & DE_all$adj.P.Val <= 0.05]
  pm_genes = DE_all$GO_SYMBOL[!is.na(DE_all$logFC) & !is.na(DE_all$adj.P.Val) &
                                DE_all$logFC < 0 & DE_all$adj.P.Val <= 0.05]
  living_genes = clean_symbols(living_genes)
  pm_genes = clean_symbols(pm_genes)
  
  gene_map_raw = AnnotationDbi::select(org.Hs.eg.db, keys = universe_symbols,
                                       columns = c("GO", "ONTOLOGY"), keytype = "SYMBOL")
  gene_map_raw = gene_map_raw[!is.na(gene_map_raw$GO) & !is.na(gene_map_raw$SYMBOL),]
  gene_map = split(gene_map_raw$GO, gene_map_raw$SYMBOL)
  
  universe_go = intersect(universe_symbols, names(gene_map))
  living_go = intersect(living_genes, universe_go)
  pm_go = intersect(pm_genes, universe_go)
  run_go = function(cell, direction, deg_genes, universe_go, gene_map, go_dir) {
    if (length(deg_genes) < 5) { warning(
      cell, " ", direction, ": fewer than 5 DEGs with GO annotation. Skipping.")
      return(NULL) }
    gene_vec = as.integer(universe_go %in% deg_genes)
    names(gene_vec) = universe_go
    all_res = list()
    
    for (ont in c("BP", "MF", "CC")) {
      message("  ", direction, " - ", ont)
      GOdata = new("topGOdata", description = paste(cell, direction, ont, sep = "_"), ontology = ont,
                   allGenes = gene_vec, geneSel = function(x) x == 1, nodeSize = 10, 
                   annot = annFUN.gene2GO, gene2GO = gene_map)
      # Classic Fisher test
      fisher = runTest(GOdata, algorithm = "classic", statistic = "fisher")
      # All tested GO nodes
      tab = GenTable(GOdata, classic = fisher, topNodes = length(usedGO(GOdata)))
      if (nrow(tab) == 0) { next }
      tab$classic = suppressWarnings(as.numeric(tab$classic))
      tab$Significant = suppressWarnings(as.numeric(tab$Significant))
      tab$Expected = suppressWarnings(as.numeric(tab$Expected))
      tab$BH = p.adjust(tab$classic, method = "BH")
      tab$fold_enrichment = NA_real_
      valid_fe = (!is.na(tab$Expected) & tab$Expected > 0)
      tab$fold_enrichment[valid_fe] = tab$Significant[valid_fe] / tab$Expected[valid_fe]
      tab$Ontology = ont
      tab$CellType = cell
      tab$Direction = direction
      # Keep significant terms only
      sig = tab[!is.na(tab$BH) & tab$BH <= 0.05,]
      sig = sig[order(sig$BH, sig$classic),]
      outfile = file.path(go_dir, paste0(cell, "_", direction, "_GO_", ont, "_significant.csv"))
      write.csv(sig, outfile, row.names = FALSE)
      all_res[[ont]] = sig }
    if (length(all_res) > 0) {
      combined = do.call(rbind, all_res)
      rownames(combined) = NULL
      combined = combined[order(combined$BH, combined$Ontology),]
      outfile_combined = file.path(go_dir, paste0(cell, "_", direction, "_GO_significant_all_ontologies.csv"))
      write.csv(combined, outfile_combined, row.names = FALSE)
      return(combined)
    } else { 
      return(NULL)}}
  # Living
  living_res = run_go(cell = cell, direction = "Living", deg_genes = living_go, universe_go = universe_go, gene_map = gene_map,go_dir = go_dir)
  pm_res = run_go(cell = cell, direction = "PM", deg_genes = pm_go, universe_go = universe_go, gene_map = gene_map, go_dir = go_dir)
  # Save the gene lists used for GO
  write.table(living_go, file = file.path(go_dir, paste0(cell, "_Living_DEGs_for_GO.txt")),
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(pm_go, file = file.path(go_dir, paste0(cell, "_PM_DEGs_for_GO.txt")),
              quote = FALSE, row.names = FALSE, col.names = FALSE)
  write.table(universe_go, file = file.path(go_dir, paste0(cell, "_GO_universe.txt")),
              quote = FALSE, row.names = FALSE, col.names = FALSE) }
#||==============================||
#||  Top 20 terms by celltypes   ||
#||==============================||
library(dplyr)
library(rrvgo)
library(org.Hs.eg.db)
cells_plot = c("Astro", "GABA", "Glu", "Micro", "Oligo", "OPC")
GO_all_list = list()
GO_reduced_all = list()
for (direction in c("Living", "PM")) {
  for (cell in cells_plot) {
    f = file.path(go_dir, paste0(cell, "_", direction, "_GO_significant_all_ontologies.csv"))
    if (!file.exists(f)) next
    tmp = read.csv(f)
    # No significant terms -- :( Micro Living
    if (nrow(tmp) == 0) { message("No significant terms: ", cell, " ", direction)
      next}
    tmp$CellType = cell
    tmp$Direction = direction
    GO_all_list[[paste(cell, direction)]] <- tmp
    reduced_cell = list()
    # Reduce redundancy separately for each ontology
    for (ont in c("BP", "MF", "CC")) {
      x = tmp %>% dplyr::filter(Ontology == ont, !is.na(BH), BH <= 0.05)
      if (nrow(x) == 0) next
      if (nrow(x) == 1) { x$Representative = TRUE
      reduced_cell[[ont]] = x
      next }
      # Semantic similarity
      sim = calculateSimMatrix(x$GO.ID, orgdb = "org.Hs.eg.db", ont = ont, method = "Rel")
      # Higher score = more significant
      scores = setNames(-log10(x$BH), x$GO.ID)
      reduced = reduceSimMatrix(sim, scores, threshold = 0.7, orgdb = "org.Hs.eg.db")
      representative_ids = unique(reduced$parent)
      x = x %>% dplyr::filter(GO.ID %in% representative_ids)
      x$Representative = TRUE
      reduced_cell[[ont]] = x }
    reduced_cell = bind_rows(reduced_cell)
    if (nrow(reduced_cell) > 0) { GO_reduced_all[[paste(cell, direction)]] = reduced_cell }}}
GO_all = bind_rows(GO_all_list)
GO_reduced = bind_rows(GO_reduced_all)
GO_top20 = GO_reduced %>% dplyr::group_by(Direction, CellType) %>%
  dplyr::arrange(BH, desc(fold_enrichment), .by_group = TRUE) %>%
  dplyr::slice_head(n = 20) %>%
  dplyr::ungroup()
# From top-20 representative terms, identify shared terms and select top 5 for plotting
GO_plot_terms = GO_top20 %>% dplyr::filter(GO.ID %in% GO_top20$GO.ID) %>%
  dplyr::group_by(Direction, GO.ID, Term, Ontology) %>%
  dplyr::summarise(
    n_celltypes = dplyr::n_distinct(CellType),
    mean_enrichment = mean(log2(fold_enrichment), na.rm = TRUE),
    best_BH = min(BH, na.rm = TRUE),
    CellTypes = paste(
      sort(unique(CellType)),
      collapse = ", "), .groups = "drop") %>%
  dplyr::filter(n_celltypes >= 2) %>%
  dplyr::group_by(Direction) %>%
  dplyr::arrange(
    dplyr::desc(n_celltypes),
    best_BH,
    dplyr::desc(mean_enrichment),
    .by_group = TRUE) %>%
  dplyr::slice_head(n = 10) %>%
  dplyr::ungroup()
write.csv(GO_top20, file.path(go_dir, "Top20_representative_GO_terms_Living_PM.csv"), row.names = FALSE)
write.csv(GO_plot_terms, file.path(go_dir, "TopCommon_GO_terms_toPlot_Living_PM_Final.csv"), row.names = FALSE)
