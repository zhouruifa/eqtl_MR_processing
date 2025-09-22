
# -------------------------------
# Load required packages
# -------------------------------
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

# Core packages
install.packages(c("Seurat", "hdf5r", "SeuratObject", "sp"))

library(SeuratObject)
library(Matrix)
library(sp)
library(Seurat)
library(hdf5r)

# -------------------------------
# Define path to raw 10X HDF5 files
# -------------------------------
# Replace this path with your own directory containing .h5 files
path_h5 <- "PATH_TO_YOUR_H5_FILES"  # e.g., "./data/GSE269117_RAW"
dir_h5 <- list.files(path_h5, pattern = "\\.h5$")

# Extract sample names from filenames
# Adjust this function based on your filename convention
sample_names <- sapply(strsplit(dir_h5, "_"), function(x) { x[[2]] })

# -------------------------------
# Read and merge 10X HDF5 files
# -------------------------------
# Read first file
counts <- Read10X_h5(filename = file.path(path_h5, dir_h5[1]))
counts <- counts$`Gene Expression`
colnames(counts) <- paste0(sample_names[1], "_", colnames(counts))

# Loop through remaining files and merge
for (i in 2:length(dir_h5)) {
  counts_i <- Read10X_h5(filename = file.path(path_h5, dir_h5[i]))
  counts_i <- counts_i$`Gene Expression`
  colnames(counts_i) <- paste0(sample_names[i], "_", colnames(counts_i))
  counts <- cbind(counts, counts_i)
}

# -------------------------------
# Create Seurat object
# -------------------------------
seurat_obj <- CreateSeuratObject(
  counts = counts,
  names.delim = "_",
  project = "seurat_project",
  min.cells = 3,
  min.features = 200
)

# Add sample information as metadata
seurat_obj$sample <- Idents(seurat_obj)

# -------------------------------
# Save Seurat object
# -------------------------------
# Replace path below with desired output directory
save(seurat_obj, file = "OUTPUT_DIRECTORY/h5_Seurat.rdata")
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")

# CRAN 
install.packages(c("harmony", "Rcpp", "data.table", "dplyr", "tidyverse", 
                   "patchwork", "clustree", "ggplot2", "reshape2", "scCustomize", "ggraph"))

# Bioconductor 
BiocManager::install(c("decontX", "celldex", "SingleR", "MatrixGenerics", 
                       "matrixStats", "SummarizedExperiment"))

# 加载库
library(Seurat)
library(SeuratObject)
library(harmony)
library(decontX)
library(data.table)
library(dplyr)
library(tidyverse)
library(patchwork)
library(clustree)
library(ggplot2)
library(reshape2)
library(scCustomize)
library(celldex)
library(SingleR)
library(MatrixGenerics)
library(matrixStats)
library(SummarizedExperiment)
packageVersion("celldex")
packageVersion("SingleR")
package.version("Signac")  
rownames(seurat_obj@assays$RNA@layers$counts) <- Features(seurat_obj)
colnames(seurat_obj@assays$RNA@layers$counts) <- Cells(seurat_obj)
seurat_obj$condition <- ifelse(seurat_obj$sample %in% c("Sample1", "Sample2"), "control", "MD")
table(seurat_obj$sample)
table(seurat_obj$condition)
seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-")
seurat_obj[["percent.hb"]] <- PercentageFeatureSet(seurat_obj, pattern = "^HB[^(P)]")
seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(seurat_obj, pattern = "^RP[SL]")
p1 <- VlnPlot(seurat_obj, features = c("nFeature_RNA","nCount_RNA","percent.mt"), ncol = 3)
ggsave("graph/01_QCbefore.pdf", width = 15, height = 6, plot = p1)
ggsave("graph/01_QCbefore.tiff", width = 12, height = 6, dpi = 300, plot = p1)
plot1 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(seurat_obj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
p2 <- plot1 + plot2
ggsave("graph/02_FeatureScatter.pdf", width = 12, height = 6, plot = p2)

seurat_obj <- subset(seurat_obj, subset = nCount_RNA > 1000 & nCount_RNA < 4000)
seurat_obj <- subset(seurat_obj, subset = nFeature_RNA > 200 & nFeature_RNA < 4500 & percent.mt < 10)
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize", scale.factor = 10000)
seurat_obj <- FindVariableFeatures(seurat_obj, selection.method = "vst", nfeatures = 2000)

top10 <- head(VariableFeatures(seurat_obj), 10)
plot1 <- VariableFeaturePlot(seurat_obj)
plot2 <- LabelPoints(plot = plot1, points = top10, repel = TRUE)
combined_plot <- plot1 + plot2 + plot_layout(ncol = 2, guides = "collect") & theme(legend.position = "bottom")
print(combined_plot)
g2m_genes <- CaseMatch(search = cc.genes$g2m.genes, match = rownames(seurat_obj))
s_genes <- CaseMatch(search = cc.genes$s.genes, match = rownames(seurat_obj))
seurat_obj <- CellCycleScoring(seurat_obj, s.features = s_genes, g2m.features = g2m_genes)
p4 <- RidgePlot(seurat_obj, features = c("PCNA","TOP2A","MCM6","MKI67"), ncol = 2)
ggsave("graph/04_RidgePlot_cellCycleScore.pdf", width = 8, height = 6, plot = p4)

decontX_results <- decontX(seurat_obj@assays$RNA@layers$counts)
seurat_obj$Contamination <- decontX_results$contamination
seurat_obj <- seurat_obj[, seurat_obj$Contamination < 0.3]
seurat_obj <- ScaleData(seurat_obj, vars.to.regress = c("percent.mt"))

# PCA
seurat_obj <- RunPCA(seurat_obj, features = VariableFeatures(seurat_obj))
seurat_obj <- RunHarmony(seurat_obj, group.by.vars = "sample")
p6 <- DimPlot(seurat_obj, reduction = "harmony", pt.size = 0.1, group.by = "sample")
ggsave("graph/06_Harmony.pdf", width = 8, height = 6, plot = p6)

seurat_obj <- FindNeighbors(seurat_obj, reduction = "harmony", dims = 1:20)
seurat_obj <- FindClusters(seurat_obj, resolution = 0.7)
seurat_obj <- RunUMAP(seurat_obj, reduction = "harmony", dims = 1:20)
seurat_obj <- RunTSNE(seurat_obj, reduction = "harmony", dims = 1:20)
save(seurat_obj, file = "seurat_obj_processed.rdata")
human_ref <- HumanPrimaryCellAtlasData()
blue_ref <- BlueprintEncodeData()
DatabaseImmune_ref <- DatabaseImmuneCellExpressionData()
Noversh_ref <- NovershternHematopoieticData()
MonacoImmune_ref <- MonacoImmuneData()
ImmGenData_ref <- ImmGenData()
MouseRNA_ref <- MouseRNAseqData()

save(human_ref, blue_ref, DatabaseImmune_ref, Noversh_ref, MonacoImmune_ref, ImmGenData_ref, MouseRNA_ref,
     file = "reference_data_all.RData")

cell.type <- SingleR(
  test = as.matrix(seurat_obj@assays[["RNA"]]@layers[["data"]]),
  ref = list(BP = blue_ref, HPCA = human_ref),
  labels = list(blue_ref$label.fine, human_ref$label.fine),
  clusters = seurat_obj$seurat_clusters
)

cells <- data.frame(id = levels(seurat_obj$seurat_clusters), cell.type = cell.type$labels)
seurat_obj@meta.data$labels <- cells[match(seurat_obj$seurat_clusters, cells$id), 2]
CellNumber <- table(seurat_obj@meta.data$labels, seurat_obj@meta.data$sample)
CellRatio <- t(t(CellNumber) / rowSums(t(CellNumber)))
CellRatio <- as.data.frame(as.table(t(CellRatio)))
colnames(CellRatio) <- c("sample", "celltype", "Freq")

cell_type_cols <- c("#e7cd79","#9fa3a8","#e69f84","#aa3538","#415284")
p12 <- ggplot(CellRatio) +
  geom_bar(aes(x = celltype, y = Freq, fill = celltype), stat = "identity", width = 0.9) +
  scale_fill_manual(values = cell_type_cols) +
  theme_minimal() +
  labs(x = "Celltype", y = "Proportion") +
  RotatedAxis()
ggsave("graph/12_CellRatio.pdf", width = 6, height = 6, plot = p12)

chisq_results <- apply(comparison_table, 1, function(x) {
  matrix_x <- matrix(x, ncol = 2, byrow = TRUE)
  if (all(matrix_x >= 5)) {
    chisq.test(matrix_x)$p.value
  } else {
    fisher.test(matrix_x)$p.value
  }
})

p_values <- data.frame(CellType = rownames(comparison_table), p_value = chisq_results)
p_values$p_label <- ifelse(p_values$p_value < 0.0001, "****",
                           ifelse(p_values$p_value < 0.001, "***",
                                  ifelse(p_values$p_value < 0.01, "**",
                                         ifelse(p_values$p_value < 0.05, "*", "ns"))))

df_melted <- melt(as.data.frame(comparison_table), id.vars = "CellType")
df_melted <- merge(df_melted, p_values, by = "CellType")
df_melted$p_label_y_position <- max(df_melted$value, na.rm = TRUE) * 1.05
df_melted$x_position <- ifelse(df_melted$variable == "Control", 
                               as.numeric(factor(df_melted$CellType)) - 0.2,
                               as.numeric(factor(df_melted$CellType)) + 0.2)
df_melted$p_label_x <- as.numeric(factor(df_melted$CellType))

p13 <- ggplot(df_melted, aes(x = CellType, y = value, fill = variable)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9)) +
  geom_text(aes(x = p_label_x, y = p_label_y_position, label = p_label),
            size = 5, fontface = "bold", vjust = -0.01) +
  scale_fill_manual(values = c("Control" = "#5891bf", "MD" = "#aa3538")) +
  labs(title = "Cell Type Distribution in Control and MD Groups", x = "Cell Type", y = "Cell Count") +
  theme_minimal() +
  theme(plot.title = element_text(hjust = 0.5))
ggsave("graph/13_chisq_test.pdf", width = 6, height = 6, plot = p13)
# ==============================
# CellChat Analysis - MD vs Control
# ==============================

library(CellChat)
library(tidyr)
library(magrittr)
library(patchwork)
library(ggplot2)
library(future)

# ------------------------------
# 1. Data preparation
# ------------------------------

# Assume scRNA is a Seurat object
scRNA$stim <- ifelse(scRNA$condition == "MD", "MD", "Control")

# ------------------------------
# 2. Function to create CellChat object
# ------------------------------

create_cellchat <- function(seurat_obj, condition_name, assay = "RNA", layer = "data") {
  # Subset cells for the specified condition
  subset_obj <- subset(seurat_obj, condition == condition_name)
  
  # Extract expression matrix
  data_mat <- GetAssayData(subset_obj, assay = assay, layer = layer)
  
  # Extract meta data
  meta_data <- subset_obj@meta.data[, c("cell.type", "condition")]
  
  # Create CellChat object
  cellchat_obj <- createCellChat(object = data_mat)
  cellchat_obj <- addMeta(cellchat_obj, meta = meta_data)
  cellchat_obj <- setIdent(cellchat_obj, ident.use = "cell.type")
  
  # Use human ligand-receptor database
  cellchat_obj@DB <- CellChatDB.human
  
  # Data preprocessing
  cellchat_obj <- subsetData(cellchat_obj)
  options(future.globals.maxSize = 1024 * 1024 ^ 2)  # 1 GB
  future::plan("multisession", workers = 4)
  
  # Identify overexpressed genes and interactions
  cellchat_obj <- identifyOverExpressedGenes(cellchat_obj)
  cellchat_obj <- identifyOverExpressedInteractions(cellchat_obj)
  
  # Compute cell-cell communication probabilities
  cellchat_obj <- computeCommunProb(cellchat_obj, raw.use = TRUE)
  cellchat_obj <- filterCommunication(cellchat_obj, min.cells = 10)
  cellchat_obj <- computeCommunProbPathway(cellchat_obj)
  cellchat_obj <- aggregateNet(cellchat_obj)
  cellchat_obj <- netAnalysis_computeCentrality(cellchat_obj, slot.name = "netP")
  
  return(cellchat_obj)
}

# ------------------------------
# 3. Create Case and Control CellChat objects
# ------------------------------

cellchat_case <- create_cellchat(scRNA, "MD")
cellchat_control <- create_cellchat(scRNA, "Control")

# Save objects
save(cellchat_case, file = "cellchat_case.rdata")
save(cellchat_control, file = "cellchat_control.rdata")

# ------------------------------
# 4. Export communication results
# ------------------------------

write.csv(subsetCommunication(cellchat_case), "net_case.csv")
write.csv(subsetCommunication(cellchat_control), "net_control.csv")

# ------------------------------
# 5. Merge CellChat objects for comparison
# ------------------------------

cellchat.list <- list(Control = cellchat_control, Case = cellchat_case)
cellchat.merged <- mergeCellChat(cellchat.list, add.names = names(cellchat.list))

# ------------------------------
# 6. Differential interaction visualization
# ------------------------------

# Define cell type color mapping
cell_type_cols <- c(
  "CD8_Naive" = "#ABDDA4",
  "CD8_TE/NK_like" = "#ccd3e5",
  "CD8_Treg" = "#f79c8d",
  "MAIT" = "#fae2c1",
  "CD4+ T_cells" = "#e69f84", 
  "NK_cell" = "#9fa3a8",
  "B_cells" = "#aa3538",
  "Macrophages" = "#415284"
)

# Visualize differential interactions
netVisual_diffInteraction(
  cellchat.merged,
  weight.scale = TRUE,
  measure = "count",
  comparison = c(1, 2),
  color.use = cell_type_cols,
  edge.width.max = 8,
  title.name = "Differential Interaction (Count)"
)

netVisual_diffInteraction(
  cellchat.merged,
  weight.scale = TRUE,
  measure = "weight",
  comparison = c(1, 2),
  color.use = cell_type_cols,
  edge.width.max = 8,
  title.name = "Differential Interaction (Weight)"
)

# Rank pathways by differential activity
pathway_diff <- rankNet(
  cellchat.merged, 
  mode = "comparison",
  comparison = c(1, 2),
  stacked = TRUE,
  title = "Pathway Activity Difference"
)
print(pathway_diff)

# ------------------------------
# 7. Bubble plot visualization examples
# ------------------------------

p1 <- netVisual_bubble(
  cellchat.merged,
  sources.use = c("CD8_TE/NK_like"),
  targets.use = c("CD8_Naive","CD8_Treg","MAIT","CD8_TE/NK_like"),
  comparison = c(1,2),
  remove.isolate = FALSE,
  font.size = 14
)

p2 <- netVisual_bubble(
  cellchat.merged,
  sources.use = c("CD8_Naive","CD8_Treg","MAIT","CD8_TE/NK_like"),
  targets.use = c("CD8_Naive","CD8_Treg","MAIT","CD8_TE/NK_like"),
  comparison = c(1,2),
  remove.isolate = FALSE,
  font.size = 14
)

# ------------------------------
# 8. Heatmap visualization
# ------------------------------

netVisual_heatmap(
  object = cellchat.merged,
  measure = "weight",
  comparison = c(1,2),
  color.use = cell_type_cols
)

netVisual_heatmap(
  object = cellchat.merged,
  measure = "count",
  comparison = c(1,2),
  color.use = cell_type_cols
)

# ------------------------------
# 9. Extract significant differential pathways
# ------------------------------

diff_pathways <- rankNet(
  cellchat.merged, 
  mode = "comparison",
  comparison = c(1, 2),
  return.data = TRUE
)

sig_pathways <- subset(diff_pathways, p.adj < 0.05 & abs(logFC) > 0.5)
sig_pathways <- sig_pathways[order(-sig_pathways$logFC), ]
print(sig_pathways)

# ------------------------------
# 10. Example of differential expression for a single cell type
# ------------------------------

Idents(scRNA) <- scRNA$condition

# CD8_Treg
CD8_Treg_cells <- subset(scRNA, cell.type == "CD8_Treg")
de_CD8_Treg <- FindMarkers(
  CD8_Treg_cells, ident.1 = "MD", ident.2 = "Control",
  logfc.threshold = 0.25, test.use = "wilcox", min.pct = 0.1
)
write.csv(de_CD8_Treg, "CD8_Treg_md_con.csv")

# CD8_MAIT
CD8_MAIT_cells <- subset(scRNA, cell.type == "MAIT")
de_CD8_MAIT <- FindMarkers(
  CD8_MAIT_cells, ident.1 = "MD", ident.2 = "Control",
  logfc.threshold = 0.25, test.use = "wilcox", min.pct = 0.1
)
write.csv(de_CD8_MAIT, "CD8_MAIT_md_con.csv")
# Load required libraries
library(Seurat)
library(CellChat)
library(monocle3)
library(ggplot2)
library(dplyr)
library(igraph)
library(clusterProfiler)
library(org.Hs.eg.db)
library(DOSE)
library(enrichplot)

# Set working directory
setwd("/path/to/working/directory")

# CellChat analysis for CD8+ T cells
net_control <- subsetCommunication(control.cellchat)
write.csv(net_control, "CD8T_net_case.csv")
save(control.cellchat, file = "control.cellchat.rdata")

# Merge CellChat objects
object.list <- list(Control = control.cellchat, MD = case.cellchat)
cellchat <- mergeCellChat(object.list, add.names = names(object.list), cell.prefix = TRUE)

# Compare interactions
gg1 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2)) +
  scale_fill_manual(values = c("skyblue", "red")) +
  scale_y_continuous(limits = c(0, 70), expand = c(0, 0))

gg2 <- compareInteractions(cellchat, show.legend = FALSE, group = c(1, 2), measure = "weight") +
  scale_fill_manual(values = c("skyblue", "red")) +
  scale_y_continuous(limits = c(0, 2.9), expand = c(0, 0))

plot <- gg1 + gg2
ggsave("graph/CD8_case_control.pdf", width = 8, height = 8, plot = plot)
ggsave("graph/CD8_case_control.tiff", width = 6, height = 6, dpi = 300, plot = plot)

# Network visualization
p1 <- netVisual_bubble(cellchat,
                      sources.use = c("CD8+ T_cells"),
                      targets.use = c("NK_cell", "CD4+ T_cells", "Macrophages"),
                      comparison = c(1, 2),
                      remove.isolate = FALSE,
                      font.size = 14)
ggsave("graph/CD8_Naive_pathway.pdf", width = 6, height = 6, plot = p1)
ggsave("graph/CD8_Naive_pathway.tiff", width = 6, height = 6, dpi = 300, plot = p1)

# CD8+ T cell subclustering
load("seurat_obj_celltype.rdata")
scRNA <- seurat_obj
Cells.sub <- subset(scRNA@meta.data, cell.type == "CD8+ T_cells")
scRNAsub <- subset(scRNA, cells = row.names(Cells.sub))

# Normalization and processing
scRNAsub <- NormalizeData(scRNAsub, normalization.method = "LogNormalize", scale.factor = 10000)
scRNAsub <- FindVariableFeatures(scRNAsub, selection.method = "vst", nfeatures = 2000)
scRNAsub[["RNA"]] <- split(scRNAsub[["RNA"]], f = scRNAsub$sample)
scRNAsub <- ScaleData(scRNAsub, vars.to.regress = c("percent.mt"))
scRNAsub <- RunPCA(scRNAsub, features = VariableFeatures(object = scRNAsub))

# Integration and clustering
scRNAsub <- IntegrateLayers(object = scRNAsub,
                           method = CCAIntegration,
                           orig.reduction = "pca",
                           new.reduction = "cca",
                           verbose = FALSE)

scRNAsub <- RunHarmony(scRNAsub, group.by.vars = "sample", plot_convergence = TRUE)
pc.num <- 1:15
scRNAsub <- FindNeighbors(scRNAsub, dims = pc.num, reduction = "harmony")
scRNAsub <- FindClusters(scRNAsub, resolution = 0.2)
scRNAsub <- RunUMAP(scRNAsub, dims = pc.num, reduction = "harmony")

# Cell type annotation
cell_type_cols <- c("#ccd3e5", "#ABDDA4", "#f79c8d", "#fae2c1")
p2 <- DimPlot(scRNAsub, reduction = "umap", label = TRUE, cols = cell_type_cols)

# Marker gene visualization
gene_list <- c("IKZF2", "TIGIT", "FOXP3", "SLC4A10", "ZBTB16", "CCR7", "LEF1", "SELL", 
               "TCF7", "NELL2", "CAMK4", "GZMK", "PRF1", "CD8A", "GNLY", "GZMH", "NKG7", 
               "KLRD1", "NCAM1")

p4 <- DotPlot(object = scRNAsub, features = gene_list) +
  RotatedAxis() +
  scale_x_discrete("") +
  scale_y_discrete("") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        axis.text.y = element_text(size = 12),
        axis.text.x = element_text(size = 10)) +
  scale_color_gradientn(colours = rev(c("#D53E4F", "#F46D43", "#FDAE61", "#FEE088", 
                                       "#E6F598", "#ABDDA4", "#66C2A5", "#328ABE")))
ggsave("graph/gene_annotation.pdf", width = 8, height = 6, plot = p4)

# Differential expression analysis
Idents(scRNAsub) <- scRNAsub$cell.types
allmarkers_CD8_T <- FindAllMarkers(scRNAsub, only.pos = TRUE, min.pct = 0.25, 
                                  logfc.threshold = 0.25)
write.csv(allmarkers_CD8_T, "allmarkers_CD8_T.csv")

# Monocle3 trajectory analysis
expr <- GetAssayData(scRNAsub, assay = "RNA", layer = "counts")
cell_metadata <- scRNAsub@meta.data
gene_annotation <- data.frame(gene_short_name = rownames(expr),
                             row.names = rownames(expr))

cds <- new_cell_data_set(expr,
                        cell_metadata = cell_metadata,
                        gene_metadata = gene_annotation)

cds <- preprocess_cds(cds, method = "PCA", num_dim = 20)
cds <- reduce_dimension(cds, reduction_method = "UMAP")
cds <- cluster_cells(cds)
cds <- learn_graph(cds)
cds <- order_cells(cds)

p1 <- plot_cells(cds,
                color_cells_by = "pseudotime",
                label_cell_groups = FALSE,
                cell_size = 1,
                label_leaves = FALSE,
                label_branch_points = FALSE,
                graph_label_size = 1.5) +
  scale_color_gradient(high = "#aa3538", low = "#ABDDA4", name = "pseudotime")

ggsave("graph/monocle3_trajectory.pdf", width = 8, height = 6, plot = p1)

# Functional enrichment analysis
sig_genes <- # Your significant genes list here
sig_entrez <- bitr(sig_genes, fromType = "SYMBOL", toType = "ENTREZID", 
                  OrgDb = org.Hs.eg.db)

go_results <- enrichGO(gene = sig_entrez$ENTREZID,
                      OrgDb = org.Hs.eg.db,
                      ont = "all",
                      pAdjustMethod = "BH",
                      pvalueCutoff = 0.05,
                      qvalueCutoff = 0.05,
                      readable = TRUE)

kegg_results <- enrichKEGG(gene = sig_entrez$ENTREZID,
                          organism = "hsa",
                          pAdjustMethod = "BH",
                          pvalueCutoff = 0.05,
                          qvalueCutoff = 0.05)

# Save results
write.csv(as.data.frame(go_results), "GO_enrichment_results.csv")
write.csv(as.data.frame(kegg_results), "KEGG_enrichment_results.csv")






# Set working directory (example path, replace with your own)
setwd("F:\\your_working_directory")

# Load required libraries
library(TwoSampleMR)
library(ieugwasr)
library(plinkbinr)
library(vroom)
library(dplyr)
library(MRPRESSO)

# Read GWAS ID list
a_data <- read.csv("eqtl_overlap_with_deg.csv")

# Initialize summary data frame
summary_data <- data.frame()

# Process each GWAS ID
for (gwas_id in a_data$GWAS.ID) {
  message("Processing GWAS ID: ", gwas_id)
  
  # Extract exposure instruments
  exposure_dat <- tryCatch({
    extract_instruments(
      gwas_id,
      clump = FALSE,
      p1 = 1e-5
    )
  }, error = function(e) {
    message("Failed to extract instruments for: ", gwas_id)
    return(NULL)
  })
  
  # Skip if extraction failed
  if (is.null(exposure_dat) || nrow(exposure_dat) == 0) {
    next
  }
  
  # Perform local clumping
  clump_result <- tryCatch({
    ieugwasr::ld_clump(dplyr::tibble(
      rsid = exposure_dat$SNP,
      pval = exposure_dat$pval.exposure
    ),
    clump_kb = 10000,
    clump_r2 = 0.01,
    clump_p = 1,
    bfile = "path_to_plink_reference",
    plink_bin = plinkbinr::get_plink_exe(),
    pop = "EUR"
    )
  }, error = function(e) {
    message("LD clumping failed for: ", gwas_id)
    return(NULL)
  })
  
  # Skip if clumping failed
  if (is.null(clump_result) || nrow(clump_result) == 0) {
    next
  }
  
  # Filter clumped SNPs
  exposure_clump <- exposure_dat[exposure_dat$SNP %in% clump_result$rsid, ]
  
  if (nrow(exposure_clump) == 0) {
    next
  }
  
  # Add to summary
  summary_data <- bind_rows(summary_data, exposure_clump)
  
  # Delay between requests
  Sys.sleep(5)
}

# Save clumped data
write.csv(summary_data, "clumped_summary_data.csv", row.names = FALSE)

# Calculate F statistics and filter
R2a <- 2 * (summary_data$beta.exposure^2) * summary_data$eaf.exposure * (1 - summary_data$eaf.exposure)
R2b <- 2 * (summary_data$se.exposure^2) * summary_data$samplesize.exposure * summary_data$eaf.exposure * (1 - summary_data$eaf.exposure)
fR2 <- R2a / (R2a + R2b)
summary_data$Fz <- fR2 * (summary_data$samplesize.exposure - 2) / (1 - fR2)
exposure_clump <- subset(summary_data, Fz > 10)

# Load outcome data
outcome <- vroom("outcome_data.gz")
outcome <- data.frame(outcome)
outcome_dat <- outcome[outcome$rsids %in% exposure_clump$SNP, ]

# Format outcome data
outcome_dat <- format_data(
  dat = outcome_dat,
  type = "outcome",
  snp_col = "rsids",
  chr_col = "chromosome_column",
  pos_col = "position_column",
  beta_col = "beta",
  se_col = "sebeta",
  eaf_col = "af_alt",
  pval_col = "pval",
  effect_allele_col = "alt",
  other_allele_col = "ref"
)

outcome_dat$id.outcome <- "Outcome"

# Harmonize data
mr_data <- harmonise_data(exposure_dat = exposure_clump, outcome_dat = outcome_dat, action = 2)
mr_data <- steiger_filtering(mr_data)
write.csv(mr_data, "mr_SNP_data.csv", row.names = FALSE)

# Perform MR analysis
mr_res <- mr(mr_data)
mr_res <- generate_odds_ratios(mr_res)
write.csv(mr_res, "MR_result_data.csv", row.names = FALSE)

# Pleiotropy test
pleioTab <- mr_pleiotropy_test(mr_data)
write.csv(pleioTab, "pleiotropy_test.csv", row.names = FALSE)

# Heterogeneity test
heterTab <- mr_heterogeneity(mr_data)
write.csv(heterTab, "heterogeneity_test.csv", row.names = FALSE)

# Filter significant results
pvalFilter <- 0.05
ivwRT <- mr_res[mr_res$method == "Inverse variance weighted", ]
ivwRT <- ivwRT[ivwRT$pval < pvalFilter, ]

ivw <- data.frame()
for (cell in unique(ivwRT$exposure)) {
  cellData <- mr_res[mr_res$exposure == cell, ]
  if (sum(cellData$or > 1) == nrow(cellData) | sum(cellData$or < 1) == nrow(cellData)) {
    ivw <- rbind(ivw, cellData)
  }
}
write.csv(ivw, "ivw_result.csv", row.names = FALSE)

# MR-PRESSO analysis
gene_list <- unique(mr_data$id.exposure)
presso_results <- list()

for (gene in gene_list) {
  dat_sub <- mr_data[mr_data$id.exposure == gene, ]
  if (nrow(dat_sub) >= 4) {
    result <- tryCatch(
      MRPRESSO::mr_presso(
        BetaOutcome = "beta.outcome",
        BetaExposure = "beta.exposure",
        SdOutcome = "se.outcome",
        SdExposure = "se.exposure",
        OUTLIERtest = TRUE,
        DISTORTIONtest = TRUE,
        data = dat_sub,
        NbDistribution = 1000,
        SignifThreshold = 0.05
      ),
      error = function(e) {
        message("Failed for ", gene, ": ", e$message)
        return(NULL)
      }
    )
    presso_results[[gene]] <- result
  }
}

# Compile MR-PRESSO results
result_table <- data.frame()
for (gene in names(presso_results)) {
  result <- presso_results[[gene]]
  if (!is.null(result)) {
    mr <- result[["Main MR results"]]
    if (!is.null(mr)) {
      mr$gene <- gene
      result_table <- rbind(result_table, mr)
    }
  }
}
write.csv(result_table, "presso_result.csv", row.names = FALSE)

# Generate plots
res_single <- mr_singlesnp(mr_data)

pdf("scatter_plot.pdf", width = 7.5, height = 7)
mr_scatter_plot(mr_res, mr_data)
dev.off()

pdf("forest_plot.pdf", width = 7, height = 5.5)
mr_forest_plot(res_single)
dev.off()

pdf("funnel_plot.pdf", width = 7, height = 6.5)
mr_funnel_plot(res_single)
dev.off()

pdf("leaveoneout_plot.pdf", width = 7, height = 5.5)
mr_leaveoneout_plot(mr_leaveoneout(mr_data))
dev.off()



# Load required libraries
library(ArchR)
library(GenomicRanges)
library(BSgenome.Hsapiens.UCSC.hg19)
library(ggplot2)
library(igraph)
library(dplyr)
library(DESeq2)
library(EnsDb.Hsapiens.v75)
library(plyranges)

# Set working directory
setwd("/path/to/working/directory")

# Generate BED file from ArchR fragments
fragments <- getFragmentsFromProject(proj)
all_fragments <- unlist(fragments)

bed_data <- data.frame(
  chrom = seqnames(all_fragments),
  start = start(all_fragments) - 1,
  end = end(all_fragments),
  name = paste("frag", seq_along(all_fragments), sep = "_"),
  score = 1,
  strand = ifelse(strand(all_fragments) == "+", "+", "-")
)

write.table(bed_data, "fragments.bed", sep = "\t", col.names = FALSE, 
            row.names = FALSE, quote = FALSE)

# Add peak set to ArchR project
peakSet <- readNarrowpeaks("my_sample_peaks.narrowPeak", width = 500, 
                          non_overlapping = TRUE)

proj <- addPeakSet(
  ArchRProj = proj,
  peakSet = peakSet,
  force = TRUE
)

proj <- addPeakMatrix(proj)
proj <- addPeak2GeneLinks(
  ArchRProj = proj,
  reducedDims = "IterativeLSI"
)

save(proj, file = "ArchRProj_peakSet.rdata")

# Subset CD8+ T cells
cd8_cells <- proj$cellNames[proj$predictedGroup == "CD8+ T_cells"]
proj_cd8te <- subsetArchRProject(
  ArchRProj = proj,
  cells = cd8_cells,
  outputDirectory = "ArchR_CD8TE_Subset",
  dropCells = TRUE,
  force = TRUE
)

# Clean and process peak data
genomeLengths <- seqlengths(BSgenome.Hsapiens.UCSC.hg19)
seqlevels(peakGR) <- intersect(seqlevels(peakGR), names(genomeLengths))
peakGR_trimmed <- trim(peakGR)
seqlengths(peakGR_trimmed) <- genomeLengths[names(seqlengths(peakGR_trimmed))]

peakGR_clean <- peakGR_trimmed[
  width(peakGR_trimmed) > 0 & 
    end(peakGR_trimmed) <= seqlengths(peakGR_trimmed)[as.character(seqnames(peakGR_trimmed))]
]

proj_cd8te <- addPeakSet(
  ArchRProj = proj_cd8te,
  peakSet = peakGR_clean,
  force = TRUE
)

proj_cd8te <- addMotifAnnotations(
  ArchRProj = proj_cd8te,
  motifSet = "JASPAR2020",
  genome = BSgenome.Hsapiens.UCSC.hg19,
  force = TRUE
)

proj_cd8te <- addGeneScoreMatrix(proj_cd8te, force = TRUE)
proj_cd8te <- addPeakMatrix(ArchRProj = proj_cd8te, force = TRUE)

save(proj_cd8te, file = "Proj_cd8T.rdata")

# Add motif deviation matrix
proj_cd8te <- addDeviationsMatrix(
  ArchRProj = proj_cd8te,
  peakAnnotation = "Motif",
  matrixName = "MotifMatrix",
  force = TRUE
)

save(proj_cd8te, file = "Proj_cd8T_moren.rdata")

# Analyze peak-to-gene links
p2g_links <- getPeak2GeneLinks(proj_cd8te, returnLoops = TRUE)
p2g_df <- as.data.frame(p2g_links[[1]])

genes_gr <- getGenes(proj)
nearest_gene_idx <- nearest(p2g_links[[1]], genes_gr)
p2g_df$geneName <- genes_gr$symbol[nearest_gene_idx]
p2g_df$geneId <- genes_gr$geneId[nearest_gene_idx]

# Extract IRF4 and DLEU1 links
irf4_links <- subset(p2g_df, geneName == "IRF4")
dleu1_links <- subset(p2g_df, geneName == "DLEU1")

combined_links <- bind_rows(
  irf4_links %>% mutate(Gene = "IRF4"),
  dleu1_links %>% mutate(Gene = "DLEU1")
) %>%
  dplyr::select(Gene, seqnames, start, end, width, value, FDR) %>%
  arrange(Gene, start)

write.csv(combined_links, "Supplementary_Table_Peak2Gene_IRF4_DLEU1.csv")

# Browser track visualization
p <- plotBrowserTrack(
  ArchRProj = proj_cd8te,
  geneSymbol = "DLEU1",
  upstream = 50000,
  downstream = 50000,
  groupBy = "Group",
  loops = getPeak2GeneLinks(proj_cd8te),
  features = getPeakSet(proj_cd8te)
)

ggsave("DLEU1_browser_track_group.pdf", p$DLEU1, width = 10, height = 6)

# TF analysis functions
prepareMotifGR <- function(motif_positions) {
  all_motifs <- unlist(motif_positions)
  motif_names <- names(all_motifs)
  tf_names <- sub("_\\d+$", "", sub("\\..*", "", motif_names))
  mcols(all_motifs)$TF <- tf_names
  names(all_motifs) <- NULL
  seqlevelsStyle(all_motifs) <- "UCSC"
  return(all_motifs)
}

findDirectTFs <- function(target_gene, p2g_links, motif_positions) {
  gene_peaks <- subset(p2g_links, geneName == target_gene)
  if (nrow(gene_peaks) == 0) return(NULL)
  
  peak_gr <- GRanges(
    seqnames = gene_peaks$seqnames,
    ranges = IRanges(start = gene_peaks$start, end = gene_peaks$end)
  )
  seqlevelsStyle(peak_gr) <- "UCSC"
  
  all_motifs <- prepareMotifGR(motif_positions)
  hits <- findOverlaps(all_motifs, peak_gr)
  tf_in_peak <- unique(mcols(all_motifs)$TF[queryHits(hits)])
  
  return(tf_in_peak)
}

# Network analysis
tf_for_irf4 <- findDirectTFs("IRF4", p2g_df, motif_positions)
tf_for_dleu1 <- findDirectTFs("DLEU1", p2g_df, motif_positions)

# Create network visualization
createTFNetwork <- function(target_gene, p2g_df, motif_positions) {
  gene_peaks <- subset(p2g_df, geneName == target_gene)
  peak_gr <- GRanges(
    seqnames = gene_peaks$seqnames,
    ranges = IRanges(start = gene_peaks$start, end = gene_peaks$end)
  )
  
  all_motifs <- prepareMotifGR(motif_positions)
  hits <- findOverlaps(all_motifs, peak_gr)
  
  motif_df <- data.frame(
    TF = mcols(all_motifs)$TF[queryHits(hits)],
    Peak = paste0(seqnames(peak_gr[subjectHits(hits)]), ":", 
                 start(peak_gr[subjectHits(hits)]), "-", 
                 end(peak_gr[subjectHits(hits)])),
    Gene = target_gene
  )
  
  edges <- rbind(
    data.frame(from = motif_df$TF, to = motif_df$Peak),
    data.frame(from = motif_df$Peak, to = motif_df$Gene)
  )
  
  nodes <- unique(c(edges$from, edges$to))
  node_type <- ifelse(nodes %in% motif_df$TF, "TF",
                     ifelse(nodes %in% motif_df$Peak, "Peak", "Gene"))
  
  g <- graph_from_data_frame(edges, vertices = data.frame(
    name = nodes,
    type = node_type,
    stringsAsFactors = FALSE
  ), directed = TRUE)
  
  return(g)
}

# Differential expression analysis
analyzeDifferentialExpression <- function(scRNA_obj, group.by = "condition") {
  counts_agg <- AggregateExpression(
    scRNA_obj,
    assays = "RNA",
    group.by = "sample",
    slot = "counts"
  )$RNA
  
  col_data <- data.frame(
    row.names = colnames(counts_agg),
    condition = ifelse(grepl("^MD", colnames(counts_agg)), "MD", "control")
  )
  col_data$condition <- factor(col_data$condition, levels = c("control", "MD"))
  
  keep <- rowSums(counts_agg >= 10) >= 3
  counts_agg <- counts_agg[keep, ]
  
  dds <- DESeqDataSetFromMatrix(countData = counts_agg, 
                               colData = col_data, 
                               design = ~condition)
  dds <- DESeq(dds)
  results <- results(dds)
  return(results)
}

# Motif deviation analysis
analyzeMotifDeviation <- function(deviation_scores, cell_groups, 
                                 group1 = "MD", group2 = "Control") {
  results <- data.frame()
  for (motif in rownames(deviation_scores)) {
    scores <- deviation_scores[motif, ]
    group1_scores <- scores[cell_groups == group1]
    group2_scores <- scores[cell_groups == group2]
    
    if (length(group1_scores) < 5 || length(group2_scores) < 5) next
    
    test_result <- wilcox.test(group1_scores, group2_scores)
    median_diff <- median(group1_scores) - median(group2_scores)
    
    results <- rbind(results, data.frame(
      Motif = motif,
      P.value = test_result$p.value,
      MedianDiff = median_diff,
      Group1_Median = median(group1_scores),
      Group2_Median = median(group2_scores)
    ))
  }
  
  results$FDR <- p.adjust(results$P.value, method = "fdr")
  return(results)
}

# Integration analysis
integrateTFResults <- function(motif_results, deg_results) {
  integrated <- inner_join(
    motif_results %>% dplyr::select(TF, Motif, MedianDiff, FDR),
    deg_results %>% tibble::rownames_to_column("TF") %>% 
      dplyr::select(TF, log2FoldChange, padj),
    by = "TF"
  ) %>%
    dplyr::mutate(
      Regulation = case_when(
        MedianDiff > 0 & log2FoldChange > 0 ~ "Up in both",
        MedianDiff < 0 & log2FoldChange < 0 ~ "Down in both",
        MedianDiff > 0 & log2FoldChange < 0 ~ "Motif up/Gene down",
        MedianDiff < 0 & log2FoldChange > 0 ~ "Motif down/Gene up",
        TRUE ~ "Inconsistent"
      )
    )
  return(integrated)
}

# Save final results
saveResults <- function(results, filename) {
  write.csv(results, file = filename, row.names = FALSE)
}

# Main execution
motif_results <- analyzeMotifDeviation(deviation_scores, cell_groups)
deg_results <- analyzeDifferentialExpression(scRNAsub)
integrated_results <- integrateTFResults(motif_results, deg_results)

saveResults(integrated_results, "integrated_TF_analysis_results.csv")