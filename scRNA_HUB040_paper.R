# HUB040 organoids | Figure 3 and Extended Data Figure 2
# Single cell matrices: GSE213079_RAW.tar. Place the archive in Raw_data/.
# Run from the repository root with the signature files in signatures/.
library(Seurat)
library(dplyr)
library(ggplot2)
library(GSEABase)

# Extended Data 2h: the published colour scale suggests weights per sender cell.
ed2h_per_cell <- TRUE
base_dir <- "."
dir.create("figures", showWarnings = FALSE)
save_panel <- function(panel, plot, width = 6, height = 5) {
  grDevices::pdf(file.path("figures", paste0(panel, ".pdf")), width, height)
  on.exit(grDevices::dev.off())
  print(plot)
}

raw_dir <- file.path(base_dir, "Raw_data")
samples <- c("UMC-JB-s003", "UMC-JB-s010", "UMC-JB-s012", "UMC-JB-s014", "UMC-JB-s016")

archive <- file.path(raw_dir, "GSE213079_RAW.tar")
count_files <- function(paths, sample) {
  paths[grepl(paste0(sample, ".*TranscriptCounts\\.tsv(\\.gz)?$"), basename(paths))]
}
if (file.exists(archive)) {
  members <- utils::untar(archive, list = TRUE)
  for (sample in samples) {
    if (!length(count_files(list.files(raw_dir), sample))) {
      member <- count_files(members, sample)
      if (length(member) != 1L || basename(member) != member)
        stop("Expected one top level transcript count matrix for ", sample)
      utils::untar(archive, files = member, exdir = raw_dir)
    }
  }
}

read_counts <- function(sample) {
  files <- count_files(list.files(raw_dir, full.names = TRUE), sample)
  # Prefer the original uncompressed input when both versions are present.
  plain <- files[endsWith(files, ".tsv")]
  if (length(plain)) files <- plain
  if (length(files) != 1L)
    stop("Expected one transcript count matrix for ", sample, " in ", raw_dir)
  file <- files[[1L]]
  
  counts <- read.delim(file, header = TRUE, sep = "\t", check.names = FALSE)
  
  gene_raw <- counts[, 1]
  gene_clean <- sub("_.*", "", gene_raw)
  
  # make duplicates safe
  gene_clean <- make.unique(gene_clean)
  
  counts <- counts[, -1]
  rownames(counts) <- gene_clean
  
  counts <- as.matrix(counts)
  
  return(counts)
}

#### Create seuratobject ----
seurat_list <- list()

for(sample in samples) {
  
  counts <- read_counts(sample)
  
  obj <- CreateSeuratObject(
    counts = counts,
    project = "HUB040",
    min.cells = 3,
    min.features = 200
  )
  
  obj$sample <- sample
  
  # per cell QC metrics
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")
  obj[["percent.ercc"]] <- PercentageFeatureSet(obj, pattern = "^ERCC")
  
  
  # per cell filtering
  obj <- subset(
    obj,
    subset =
      nFeature_RNA > 200 &
      percent.ercc < 5
  )
  
  seurat_list[[sample]] <- obj
}

### Normalisation & Integration ----
for(sample in samples) {
  seurat_list[[sample]] <- NormalizeData(seurat_list[[sample]])
  seurat_list[[sample]] <- FindVariableFeatures(seurat_list[[sample]], selection.method = "vst", nfeatures = 2000)
}

#Check per dataset
seurat_list <- lapply(seurat_list, function(obj) {
  obj <- ScaleData(obj, features = VariableFeatures(obj), verbose = FALSE)
  obj <- RunPCA(obj, features = VariableFeatures(obj), npcs = 50, verbose = FALSE)
  obj
})

# Find integration anchors
anchors <- FindIntegrationAnchors(object.list = seurat_list, dims = 1:15)

# Integrate data
seurat_integrated <- IntegrateData(anchorset = anchors, dims = 1:15, k.weight = 79)

# Set default assay to integrated
DefaultAssay(seurat_integrated) <- "integrated"

###Scaling & PCA ----
seurat_integrated <- ScaleData(seurat_integrated)
seurat_integrated <- RunPCA(seurat_integrated, npcs = 30)
seurat_integrated <- FindNeighbors(seurat_integrated, dims = 1:15)
seurat_integrated <- FindClusters(seurat_integrated, resolution = 1)
seurat_integrated <- RunUMAP(seurat_integrated, dims = 1:15)


#Rename ----
seurat_integrated@meta.data$sample_name <- NA
seurat_integrated@meta.data$sample_name[seurat_integrated@meta.data$sample == "UMC-JB-s003"] <- "HUB040_CRC"
seurat_integrated@meta.data$sample_name[seurat_integrated@meta.data$sample == "UMC-JB-s010"] <- "HUB040_HCO"
seurat_integrated@meta.data$sample_name[seurat_integrated@meta.data$sample == "UMC-JB-s012"] <- "NC1_HCO"
seurat_integrated@meta.data$sample_name[seurat_integrated@meta.data$sample == "UMC-JB-s014"] <- "RC1_HCO"
seurat_integrated@meta.data$sample_name[seurat_integrated@meta.data$sample == "UMC-JB-s016"] <- "RC2_HCO"

seurat_integrated@meta.data$RNFstatus <- NA
seurat_integrated@meta.data$RNFstatus[seurat_integrated@meta.data$sample == "UMC-JB-s003"] <- "RNF_mut"
seurat_integrated@meta.data$RNFstatus[seurat_integrated@meta.data$sample == "UMC-JB-s010"] <- "RNF_mut"
seurat_integrated@meta.data$RNFstatus[seurat_integrated@meta.data$sample == "UMC-JB-s012"] <- "RNF_mut"
seurat_integrated@meta.data$RNFstatus[seurat_integrated@meta.data$sample == "UMC-JB-s014"] <- "RNF_cor"
seurat_integrated@meta.data$RNFstatus[seurat_integrated@meta.data$sample == "UMC-JB-s016"] <- "RNF_cor"

DefaultAssay(seurat_integrated) <- "RNA"
seurat_integrated <- JoinLayers(seurat_integrated, assay = "RNA")

#Extract colors of clusters ----
cluster_colors <- c(
  "0" = "#F8766D",
  "1" = "#C49A00",
  "2" = "#53B400",
  "3" = "#00C094",
  "4" = "#00B6EB",
  "5" = "#A58AFF",
  "6" = "#FB61D7"
)

cluster_colors_cellchat <- cluster_colors
names(cluster_colors_cellchat) <- paste0("C", names(cluster_colors))

valid_genes <- rownames(seurat_integrated)

library(biomaRt)
mart <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")

#REG4 DCs----
DCS <- read.table("signatures/JB_REG4_DCS.gmx.txt", header = T)
DCS_map <- getBM(
  attributes = c("ensembl_gene_id", "hgnc_symbol"),
  filters = "ensembl_gene_id",
  values = DCS$REG4._DCS,
  mart = mart
)
DCS <- DCS_map$hgnc_symbol
DCS <- intersect(valid_genes, DCS)

seurat_integrated <- AddModuleScore(
  object = seurat_integrated,
  features = list(DCS),
  name = "REG4+_DCS"
)

#Basal PDAC ----
basal <- read.table("signatures/mmc2_cell_subtypes_raghavan2021_1000.txt", header = T)
basal <- intersect(valid_genes, basal$Basal1000[1:250])

seurat_integrated <- AddModuleScore(
  object = seurat_integrated,
  features = list(basal),
  name = "PDAC_basal"
)

#HRC----
HRC <- read.table("signatures/coreHRC_Battle.txt", header = T)
HRC <- intersect(valid_genes, HRC$GeneID)

seurat_integrated <- AddModuleScore(
  object = seurat_integrated,
  features = list(HRC),
  name = "HRC_Battle"
)

#HighPlastictyCells----
HPCs <- getGmt("signatures/HPCS.gmt")
HPCs <- lapply(names(HPCs), function(x) geneIds(HPCs[[x]]))
names(HPCs) <- names(HPCs)
HPCs <- intersect(valid_genes, unlist(HPCs))

seurat_integrated <- AddModuleScore(
  object = seurat_integrated,
  features = list(HPCs),
  name = "HPCs"
)

#Cell cycle----
cc.genes <- Seurat::cc.genes.updated.2019

s.genes <- cc.genes$s.genes
g2m.genes <- cc.genes$g2m.genes

seurat_integrated <- CellCycleScoring(
  seurat_integrated,
  s.features = s.genes,
  g2m.features = g2m.genes,
  set.ident = FALSE
)

save_panel("Fig3a",
           DimPlot(seurat_integrated, label = T, label.color = "black", pt.size = 1.3)
)

save_panel("Fig3b",
           VlnPlot(seurat_integrated, "MKI67")
)

save_panel("Fig3c",
           VlnPlot(seurat_integrated, "ASCL2")
)

save_panel("Fig3d",
           VlnPlot(seurat_integrated, "VEGFA", group.by = "seurat_clusters")
)

save_panel("Fig3e",
           VlnPlot(seurat_integrated, "REG4+_DCS1")
)

save_panel("ED2c",
           DimPlot(seurat_integrated, group.by = "Phase", pt.size = 1.5, cols = c("#7CAE00", "#00A9FF", "#E76BF3"))
)

save_panel("ED2d",
           VlnPlot(seurat_integrated, "HPCs1")
)

save_panel("ED2e",
           VlnPlot(seurat_integrated, "HRC_Battle1")
)

save_panel("ED2f",
           VlnPlot(seurat_integrated, "PDAC_basal1")
)

save_panel("ED2i",
           DimPlot(seurat_integrated, group.by = "sample_name")
)

# Figure 3i and 3j | Split violins by RNF43 status ----
fig3_cells <- seurat_integrated
fig3_cells$RNF43_status <- factor(
  fig3_cells$RNFstatus,
  levels = c("RNF_mut", "RNF_cor"),
  labels = c("mutant", "corrected")
)
fig3_colours <- c(mutant = "#008080", corrected = "#F8766D")

fig3i <- VlnPlot(
  fig3_cells, features = "VEGFA", assay = "RNA", layer = "data",
  group.by = "seurat_clusters", split.by = "RNF43_status",
  split.plot = TRUE, cols = fig3_colours, pt.size = 0.3
) + labs(x = "Identity", y = "Expression Level", fill = "RNF43 status")
save_panel("Fig3i", fig3i)

fig3j <- VlnPlot(
  fig3_cells, features = "REG4+_DCS1",
  group.by = "seurat_clusters", split.by = "RNF43_status",
  split.plot = TRUE, cols = fig3_colours, pt.size = 0.3
) + labs(x = "Identity", y = "Module score", fill = "RNF43 status")
save_panel("Fig3j", fig3j)



#Markers ----
Clus_Marker <- FindAllMarkers(seurat_integrated,
                              only.pos = TRUE,
                              min.pct = 0.15)
Clus_Marker <- Clus_Marker[Clus_Marker$p_val_adj<0.05,]

Top_markers <- Clus_Marker %>% group_by(cluster) %>% top_n(n = 100, wt = avg_log2FC)

save_panel("ED2a",
           DoHeatmap(seurat_integrated, 
                     features = Top_markers$gene, 
                     size = 2)+
             theme(axis.text.y = element_text(size = 2))
)

#GSEA of Cluster 6----
library(msigdbr)
library(fgsea) 

m_df <- msigdbr(species = "Homo sapiens", collection = "H") # Hallmark is category H 
hallmark_list <- m_df %>% split(x = .$gene_symbol, f = .$gs_name) 

#DEGs
deg <- FindMarkers(seurat_integrated, ident.1 = 6, only.pos = FALSE)
stat <- deg$avg_log2FC * (-log10(deg$p_val + 1e-300)) 
names(stat) <- rownames(deg) 
ranks <- sort(stat, decreasing = TRUE) 

#Run GSEA
set.seed(1) 
fg <- fgsea( pathways = hallmark_list, stats = ranks, minSize = 15, maxSize = 500, nperm = 10000 ) 
fg <- fg[order(fg$padj, -abs(fg$NES)), ] 

fg_sig <- fg %>%
  filter(padj < 0.05) %>%
  mutate(
    pathway = gsub("^HALLMARK_", "", pathway),
    direction = if_else(NES >= 0, "Up in cluster 6", "Down in cluster 6")
  )

# order within each direction
pos_levels <- fg_sig %>%
  filter(direction == "Up in cluster 6") %>%
  arrange(NES) %>%              # small to large, so the largest ends up at the top after factor ordering
  pull(pathway)

neg_levels <- fg_sig %>%
  filter(direction == "Down in cluster 6") %>%
  arrange(NES) %>%              # more negative to less negative
  pull(pathway)

# combine so negatives are bottom and positives are top
fg_sig <- fg_sig %>%
  mutate(pathway = factor(pathway, levels = c(neg_levels, pos_levels)))

save_panel("ED2b",
           ggplot(fg_sig, aes(x = NES, y = pathway, fill = padj)) +
             geom_col(width = 0.8) +
             geom_vline(xintercept = 0, linetype = "dashed") +
             scale_fill_gradient(low = "darkgreen", high = "lightgreen") +
             labs(x = "NES", y = NULL, fill = "padj") +
             theme_classic() +
             theme(axis.text.y = element_text(size = 9))
)

#CellChat ----
library("CellChat")
data.input <- GetAssayData(seurat_integrated, assay = "RNA", layer = "data")

meta <- data.frame(
  cluster = paste0("C", Idents(seurat_integrated)),
  row.names = colnames(seurat_integrated)
)

cellchat <- createCellChat(object = data.input, meta = meta, group.by = "cluster")

# Choose the right database
cellchat@DB <- CellChatDB.human   

cellchat <- subsetData(cellchat)

#Run Interference
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

cellchat <- computeCommunProb(cellchat, type = "truncatedMean", trim = 0.1)
cellchat <- filterCommunication(cellchat, min.cells = 10)

cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

outgoing_strength <- rowSums(cellchat@net$weight)

df_out <- data.frame(
  cluster = names(outgoing_strength),
  outgoing_strength = outgoing_strength
) |> arrange(desc(outgoing_strength))

cluster_sizes <- table(Idents(seurat_integrated))
df_out$cell_count <- as.numeric(cluster_sizes[sub("C", "", df_out$cluster)])
df_out$per_cell_strength <- df_out$outgoing_strength / df_out$cell_count
cluster_order <- paste0("C", levels(Idents(seurat_integrated)))

W <- cellchat@net$weight
cluster_sizes <- table(Idents(seurat_integrated))
cluster_sizes_vec <- as.numeric(cluster_sizes[sub("C", "", rownames(W))])
W_norm <- sweep(W, 1, cluster_sizes_vec, "/")

save_panel("ED2g",
           ggplot(df_out, aes(x = cluster,
                              y = outgoing_strength,
                              fill = cluster)) +
             geom_col() +
             scale_fill_manual(values = cluster_colors_cellchat) +
             theme_classic() +
             theme(legend.position = "none")
)

save_panel("Fig3f",
           ggplot(df_out, aes(x = cluster,
                              y = per_cell_strength,
                              fill = cluster)) +
             geom_col() +
             scale_fill_manual(values = cluster_colors_cellchat) +
             theme_classic() +
             theme(legend.position = "none")
)

# Figure 3g | The circle plot draws directly on the graphics device.
grDevices::pdf(file.path("figures", "Fig3g.pdf"))
tryCatch({
  netVisual_circle(
    W_norm[cluster_order, cluster_order],
    color.use = cluster_colors_cellchat[cluster_order],
    vertex.weight = as.numeric(cluster_sizes),
    weight.scale = TRUE,
    label.edge = FALSE,
    title.name = "Interaction strength per cell"
  )
}, finally = grDevices::dev.off())

# Extended Data 2h | One heatmap using the selected weight matrix
heatmap_chat <- cellchat
if (ed2h_per_cell) heatmap_chat@net$weight <- W_norm

save_panel("ED2h",
           netVisual_heatmap(
             heatmap_chat,
             measure = "weight",
             color.use = cluster_colors_cellchat,
             color.heatmap = c("white", "red"),
             cluster.rows = FALSE,
             cluster.cols = FALSE
           )
)

# Supplementary Table S1 | CellChat and NicheNet results ----
# Use the fitted CellChat object before any correction for sender cell count.
prob_pathway <- cellchat@netP$prob
pathway_score_C6 <- apply(prob_pathway["C6", , , drop = FALSE], 3, sum)
s1_pathways <- data.frame(pathway = names(pathway_score_C6),
                          prob_score = unname(pathway_score_C6)) |>
  dplyr::filter(prob_score > 0) |>
  dplyr::arrange(desc(prob_score))

# Include all receiver clusters, including C6 itself.
s1_interactions <- CellChat::subsetCommunication(cellchat, sources.use = "C6",
                                                 thresh = 0.05) |>
  dplyr::select(source, target, ligand, receptor, prob, pval, interaction_name,
                interaction_name_2, pathway_name, annotation, evidence)

# NicheNet uses C6 as sender and pools cells from the other clusters as receivers.
library(nichenetr)
s1_cells <- seurat_integrated
Idents(s1_cells) <- "seurat_clusters"
sender_cluster <- "6"
receiver_cluster <- setdiff(levels(Idents(s1_cells)), sender_cluster)
lr_network <- readRDS(url("https://zenodo.org/record/7074291/files/lr_network_human_21122021.rds"))
ligand_target_matrix <- readRDS(url("https://zenodo.org/record/7074291/files/ligand_target_matrix_nsga2r_final.rds"))
get_expressed_genes <- function(seurat_integrated, cluster_id, pct = 0.10, assay = "RNA", layer = "data") {
  DefaultAssay(seurat_integrated) <- assay
  cells <- WhichCells(seurat_integrated, idents = cluster_id)
  mat <- GetAssayData(seurat_integrated, assay = assay, layer = layer)[, cells, drop = FALSE]
  frac <- Matrix::rowMeans(mat > 0)
  names(frac[frac >= pct])
}

# expressed genes in sender cluster
expressed_sender <- get_expressed_genes(s1_cells, sender_cluster, pct = 0.10, assay = "RNA")

# sender ligands, restricted to those in lr_network
sender_ligands <- lr_network %>%
  filter(from %in% expressed_sender) %>%
  pull(from) %>%
  unique()

cat("n expressed genes in sender:", length(expressed_sender), "\n")
expressed_receiver <- get_expressed_genes(
  s1_cells,
  receiver_cluster,
  pct = 0.1,
  assay = "RNA"
)

expressed_receptors <- lr_network %>%
  filter(to %in% expressed_receiver) %>%
  pull(to) %>%
  unique()
potential_ligands <- lr_network %>%
  filter(from %in% sender_ligands,
         to %in% expressed_receptors) %>%
  pull(from) %>%
  unique()

markers_receiver <- FindMarkers(
  s1_cells,
  ident.1 = sender_cluster,
  logfc.threshold = 0.25,
  min.pct = 0.1
)

geneset_receiver <- rownames(markers_receiver)[
  markers_receiver$p_val_adj < 0.05 &
    markers_receiver$avg_log2FC < 0
]

geneset_receiver <- geneset_receiver[
  geneset_receiver %in% rownames(ligand_target_matrix)
]
background_genes <- expressed_receiver

ligand_activities <- predict_ligand_activities(
  geneset = geneset_receiver,
  background_expressed_genes = background_genes,
  ligand_target_matrix = ligand_target_matrix,
  potential_ligands = potential_ligands
)


s1_activities <- ligand_activities |>
  dplyr::arrange(desc(pearson)) |>
  dplyr::select(ligand = test_ligand, auroc, aupr, aupr_corrected, pearson)

writexl::write_xlsx(
  list(
    Pathways_cl6_CellChat = s1_pathways,
    `Lig-Recept_cl6_CellChat` = s1_interactions,
    Res_NicheNet_cl6 = s1_activities
  ),
  path = "Supplementary_Table_S1_computed.xlsx"
)
