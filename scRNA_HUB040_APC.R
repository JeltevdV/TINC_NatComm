# HUB040 naive and APC mutant organoids | GSE213079
# Reproduces the single cell plots in Extended Data 4e,f and Supplementary 5e,f,g.
# Run from the repository root: Rscript scRNA_HUB040_APC.R
# Inputs in signatures/: NewTINC.txt (Supplementary Data 2) and VanderFlier.csv
# (WNT signature, reference 79). Both are headerless tab-separated gene lists;
# the first column contains gene symbols. Use the lists from the original analysis.

library(Seurat)
library(ggplot2)

# Download GEO supplementary archive and extract the two transcript matrices ----
raw_dir <- "Raw_data"
output_dir <- file.path("figures", "HUB040_APC")
dir.create(raw_dir, showWarnings = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
archive <- file.path(raw_dir, "GSE213079_RAW.tar")
if (!file.exists(archive)) {
  url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE213nnn/",
                "GSE213079/suppl/GSE213079_RAW.tar")
  partial <- tempfile(tmpdir = raw_dir)
  if (download.file(url, partial, mode = "wb") != 0L ||
      !file.rename(partial, archive)) stop("Could not save the GEO archive")
}
members <- c(
  "GSM6571261_UMC-JB-s001_HMC72BGXJ_S3_R2.TranscriptCounts.tsv.gz",
  "GSM6571260_UMC-JB-s003_HGY72BGXH_S5_R2.TranscriptCounts.tsv.gz"
)
stopifnot(all(members %in% untar(archive, list = TRUE)))
untar(archive, files = members, exdir = raw_dir)

read_plate <- function(member, sample_id, origin) {
  counts <- read.delim(file.path(raw_dir, member), row.names = 1)
  rownames(counts) <- sub("_.*", "", rownames(counts))
  obj <- CreateSeuratObject(counts = counts, project = sample_id)
  obj$tissue_origin <- origin
  obj
}
apc <- read_plate(members[1], "UMC-JB-s001", "TOR10_APC")
naive <- read_plate(members[2], "UMC-JB-s003", "TOR10_naive")
cells <- merge(apc, y = naive, add.cell.ids = c("plate1", "plate2"),
               project = "TOR10_APC_scRNAseq")
# One pooled RNA matrix for feature selection, scoring and JackStraw.
if (inherits(cells[["RNA"]], "Assay5")) cells <- JoinLayers(cells, assay = "RNA")

# Quality control | preserve the original order and case-sensitive gene patterns ----
mito_pattern <- "^MT([A-Z]|-)"
cells[["percent.ercc"]] <- PercentageFeatureSet(cells, pattern = "^ERCC-")
# The original mitochondrial pattern matches zero genes in these two matrices.
cells[["percent.mt"]] <- PercentageFeatureSet(cells, pattern = mito_pattern)
drop_features <- grepl("^ERCC-", rownames(cells)) | grepl(mito_pattern, rownames(cells))
cells <- cells[!drop_features, ]
cells <- subset(cells, subset = nFeature_RNA > 400 & nFeature_RNA < 50000 &
                  nCount_RNA > 1000 & nCount_RNA < 70000 &
                  percent.mt < 30 & percent.ercc < 25)

# Normalisation, clustering and UMAP ----
cells <- NormalizeData(cells, normalization.method = "LogNormalize")
cells <- FindVariableFeatures(cells, nfeatures = 2000)
cells <- ScaleData(cells, features = rownames(cells))
cells <- RunPCA(cells, features = VariableFeatures(cells))
cells <- JackStraw(cells, num.replicate = 400)
cells <- ScoreJackStraw(cells, dims = 1:20)
pc_tests <- JS(cells[["pca"]], slot = "overall")
dims <- which(pc_tests[, 2] < 0.05)
if (!length(dims)) stop("No PCs passed the original JackStraw threshold")
cells <- FindNeighbors(cells, k.param = 10, dims = dims, reduction = "pca")
cells <- FindClusters(cells, algorithm = 1, resolution = 0.8)
cells <- RunUMAP(cells, dims = dims)

# Signature scores shared by both figures ----
read_signature <- function(filename) {
  read.delim(file.path("signatures", filename), header = FALSE)[[1]]
}
cells <- AddModuleScore(cells, features = list(read_signature("VanderFlier.csv")),
                        name = "vanderFlier", search = TRUE)
cells <- AddModuleScore(cells, features = list(read_signature("NewTINC.txt")),
                        name = "NewTINC", search = TRUE)

# Export the five single cell panels ----
save_panel <- function(name, plot) {
  ggsave(file.path(output_dir, paste0(name, ".pdf")), plot = plot,
         width = 5, height = 4, useDingbats = FALSE)
}
save_panel("ED4e", VlnPlot(cells, features = "NewTINC1",
                           group.by = "tissue_origin", sort = "increasing"))
save_panel("ED4f", FeatureScatter(cells, feature1 = "NewTINC1", feature2 = "vanderFlier1",
                                  group.by = "tissue_origin", span = TRUE))
save_panel("S5e", DimPlot(cells, reduction = "umap", label = TRUE) +
             theme(legend.position = "none"))
save_panel("S5f", DimPlot(cells, reduction = "umap", group.by = "tissue_origin",
                          pt.size = 2) +
             scale_colour_manual(values = c(TOR10_APC = "green", TOR10_naive = "purple")))
save_panel("S5g", VlnPlot(cells, features = "NewTINC1", group.by = "seurat_clusters"))