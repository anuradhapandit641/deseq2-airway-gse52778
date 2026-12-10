# Set R's working directory to your project folder on Desktop
setwd("C:/Users/User/Desktop/Independent_transcriptomics/deseq2-airway-gse52778")

# Create a 'plots' folder inside your project folder for saved figures
dir.create("plots", showWarnings = FALSE)

# Install BiocManager if missing (needed to install Bioconductor packages)
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

# Install the 'airway' dataset package from Bioconductor so library(airway) works
BiocManager::install("airway")

# Load the 'airway' package now that it is installed
library(airway)

# Load the 'airway' dataset into R memory
data("airway")

# Pull out the count table (genes in rows, 8 samples in columns)
counts_mat <- assay(airway)

# Show how many genes (first number) and samples (second number) we have
dim(counts_mat)

# Load the airway dataset package (8 samples from GEO GSE52778)
library(airway)

# Load the 'airway' dataset into R memory
data("airway")

# Pull out the count matrix (genes in rows, 8 samples in columns)
counts_mat <- assay(airway)

# Show how many genes (first number) and samples (second number) we have
dim(counts_mat)

# Extract sample metadata (rows = 8 samples, columns = sample details)
sample_info <- as.data.frame(colData(airway))

# View donor cell line ('cell') and treatment ('dex': untrt vs trt) for each sample
sample_info[, c("cell", "dex")]

# Count how many samples are in each treatment group ('untrt' vs 'trt')
table(sample_info$dex)

# Load DESeq2 in case you opened a fresh session
library(DESeq2)

# Make sure 'untrt' is the baseline reference level for treatment ('dex')
sample_info$dex <- factor(sample_info$dex, levels = c("untrt", "trt"))

# Make sure 'cell' is stored as a factor (grouping variable for donor cell lines)
sample_info$cell <- factor(sample_info$cell)

# Build the DESeqDataSet object from raw counts and sample metadata
dds <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData   = sample_info,
  design    = ~ cell + dex
)

# Check how many genes and samples are in 'dds'
dim(dds)

# Keep genes that have at least 10 counts in at least 4 samples (size of smallest group)
keep <- rowSums(counts(dds) >= 10) >= 4
dds  <- dds[keep, ]

# See how many genes remain after filtering low-count genes
dim(dds)

# Run the full DESeq2 analysis (size factors, dispersion, and differential expression test)
dds <- DESeq(dds)

# Transform counts with VST so high-count genes do not overpower sample clustering
vsd <- vst(dds, blind = FALSE)

# Create and draw the PCA plot colored by treatment ('dex') and shaped by donor ('cell')
plotPCA(vsd, intgroup = c("dex", "cell"))

# Open a PNG graphics device to save the PCA plot inside your plots folder
png("plots/pca_plot.png", width = 1600, height = 1200, res = 220)

# Draw the PCA plot onto the PNG file
print(plotPCA(vsd, intgroup = c("dex", "cell")))

# Close the PNG device so the file finishes writing cleanly to disk
dev.off()

# Extract differential expression results comparing treated ('trt') against untreated ('untrt')
res <- results(dds, contrast = c("dex", "trt", "untrt"))

# Shrink noisy log2 fold changes (uses 'normal' shrinkage built into DESeq2)
res_shrunk <- lfcShrink(dds, coef = "dex_trt_vs_untrt", type = "normal")

# Draw the MA plot in RStudio so you can inspect it
plotMA(res_shrunk, ylim = c(-4, 4), main = "MA Plot - Airway (trt vs. untrt)")

# Open a PNG file inside your 'plots' folder to save the MA plot
png("plots/ma_plot.png", width = 1600, height = 1200, res = 220)

# Draw the MA plot onto the PNG file
plotMA(res_shrunk, ylim = c(-4, 4), main = "MA Plot - Airway (trt vs. untrt)")

# Close the PNG device so 'plots/ma_plot.png' finishes writing cleanly
dev.off()

#Show the column names inside res_shrunk (includes baseMean, log2FoldChange, pvalue, padj)
colnames(res_shrunk)

# Order genes from smallest to largest adjusted p-value ('padj')
ordered_res <- res_shrunk[order(res_shrunk$padj), ]

# View the top 6 most statistically significant genes and their key columns
head(as.data.frame(ordered_res)[, c("baseMean", "log2FoldChange", "pvalue", "padj")], 6)

# Install clusterProfiler and human gene annotation (org.Hs.eg.db) if not installed yet
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("clusterProfiler", quietly = TRUE)) BiocManager::install("clusterProfiler")
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) BiocManager::install("org.Hs.eg.db")

# Load both packages
library(clusterProfiler)
library(org.Hs.eg.db)

# Turn res_shrunk into a table, strip version numbers after '.', and pick significant genes
res_df <- as.data.frame(res_shrunk)
res_df <- res_df[!is.na(res_df$padj), ]
res_df$ensembl_clean <- sub("\\..*$", "", rownames(res_df))

sig_genes <- subset(res_df, padj < 0.05 & abs(log2FoldChange) > 1)$ensembl_clean
length(sig_genes)

# Install DOSE and enrichplot first (clusterProfiler relies on both)
BiocManager::install(c("DOSE", "enrichplot"), update = FALSE)

# Now install clusterProfiler and the human gene annotation package
BiocManager::install(c("clusterProfiler", "org.Hs.eg.db"), update = FALSE)

# Load clusterProfiler and human gene annotation package
library(clusterProfiler)
library(org.Hs.eg.db)

# Turn res_shrunk into a table, strip version numbers after '.', and pick significant genes
res_df <- as.data.frame(res_shrunk)
res_df <- res_df[!is.na(res_df$padj), ]
res_df$ensembl_clean <- sub("\\..*$", "", rownames(res_df))

sig_genes <- subset(res_df, padj < 0.05 & abs(log2FoldChange) > 1)$ensembl_clean
length(sig_genes)

# Run Gene Ontology enrichment (Biological Process) using all tested genes as background
ego_bp <- enrichGO(
  gene = sig_genes,
  universe = res_df$ensembl_clean,
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

# View the top 6 enriched biological processes
head(as.data.frame(ego_bp)[, c("Description", "GeneRatio", "p.adjust", "Count")], 6)

# Open a PNG file inside 'plots/' to save the GO enrichment dot plot
png("plots/go_bp_dotplot.png", width = 1800, height = 1400, res = 220)

# Draw a dot plot of the top 10 enriched biological processes
print(dotplot(ego_bp, showCategory = 10, title = "Top GO Biological Processes (Dexamethasone vs. Untreated)"))

# Close the PNG device so the file finishes saving
dev.off()

# Genes significantly UP-regulated after dexamethasone treatment (padj < 0.05 and log2FoldChange > 1)
up_genes <- subset(res_df, padj < 0.05 & log2FoldChange > 1)$ensembl_clean

# Genes significantly DOWN-regulated after dexamethasone treatment (padj < 0.05 and log2FoldChange < -1)
down_genes <- subset(res_df, padj < 0.05 & log2FoldChange < -1)$ensembl_clean

# Check how many genes are in each group
length(up_genes)
length(down_genes)

# Run GO Biological Process enrichment on UP-regulated genes
ego_up <- enrichGO(
  gene = up_genes,
  universe = res_df$ensembl_clean,
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

# View the top 5 pathways for UP-regulated genes
head(as.data.frame(ego_up)[, c("Description", "GeneRatio", "p.adjust", "Count")], 5)

# Map clean Ensembl IDs to human gene symbols (e.g., ENSG... -> gene symbol)
res_df$gene_symbol <- mapIds(
  org.Hs.eg.db,
  keys = res_df$ensembl_clean,
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)

# Check how many genes got a gene symbol
sum(!is.na(res_df$gene_symbol))

# Preview the up-regulated GO dot plot in the Plots pane first
dotplot(ego_up, showCategory = 10, title = "Top GO Biological Processes (Up-Regulated)")

# Save to your plots folder as 'go_up_dotplot.png'
png("plots/go_up_dotplot.png", width = 1800, height = 1400, res = 220)
print(dotplot(ego_up, showCategory = 10, title = "Top GO Biological Processes (Up-Regulated)"))
dev.off()

# Create 'ego_down' if it isn't already in your R environment
ego_down <- enrichGO(
  gene = down_genes,
  universe = res_df$ensembl_clean,
  OrgDb = org.Hs.eg.db,
  keyType = "ENSEMBL",
  ont = "BP",
  pAdjustMethod = "BH",
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.05
)

# Preview in the bottom-right Plots pane first
dotplot(ego_down, showCategory = 10, title = "Top GO Biological Processes (Down-Regulated)")

# Save to your plots folder as 'go_down_dotplot.png'
png("plots/go_down_dotplot.png", width = 1800, height = 1400, res = 220)
print(dotplot(ego_down, showCategory = 10, title = "Top GO Biological Processes (Down-Regulated)"))
dev.off()
