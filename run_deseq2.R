
# ============================================================
# TNBC New Project
# Real-data RNA-seq Differential Expression Analysis
# Engine: DESeq2
# ============================================================

# Load personal R library
.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
    library(DESeq2)
})

# ------------------------------------------------------------
# 1. Read command-line arguments
# ------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

if (length(args) != 6) {
    stop(
        paste(
            "Usage:",
            "Rscript run_deseq2.R",
            "<counts.csv>",
            "<metadata.csv>",
            "<group_column>",
            "<group_A>",
            "<group_B>",
            "<output.csv>"
        )
    )
}

count_file <- args[1]
metadata_file <- args[2]
group_column <- args[3]
group_A <- args[4]
group_B <- args[5]
output_file <- args[6]

# ------------------------------------------------------------
# 2. Check input files
# ------------------------------------------------------------

if (!file.exists(count_file)) {
    stop("Count matrix file was not found.")
}

if (!file.exists(metadata_file)) {
    stop("Sample metadata file was not found.")
}

# ------------------------------------------------------------
# 3. Read input files
# ------------------------------------------------------------

count_data <- read.csv(
    count_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

if (ncol(count_data) < 2) {
    stop("Count matrix must contain gene IDs and at least one sample.")
}

gene_ids <- trimws(as.character(count_data[[1]]))

if (any(is.na(gene_ids)) || any(gene_ids == "")) {
    stop("Gene identifiers are missing or blank.")
}

if (anyDuplicated(gene_ids)) {
    stop("Duplicate gene identifiers detected.")
}

rownames(count_data) <- gene_ids
count_data <- count_data[, -1, drop = FALSE]

metadata <- read.csv(
    metadata_file,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

# 4. Validate count matrix
# ------------------------------------------------------------

if (nrow(count_data) == 0 || ncol(count_data) == 0) {
    stop("Count matrix is empty.")
}

if (is.null(rownames(count_data)) ||
    any(is.na(rownames(count_data))) ||
    any(trimws(rownames(count_data)) == "")) {
    stop("Gene identifiers are missing or blank.")
}

if (anyDuplicated(rownames(count_data))) {
    stop("Duplicate gene identifiers detected.")
}

if (anyDuplicated(colnames(count_data))) {
    stop("Duplicate sample identifiers detected.")
}

count_matrix <- as.matrix(count_data)

if (!is.numeric(count_matrix)) {
    stop("Count matrix must contain numeric values only.")
}

if (any(!is.finite(count_matrix))) {
    stop("Count matrix contains missing or non-finite values.")
}

if (any(count_matrix < 0)) {
    stop("Negative expression counts are not allowed.")
}

if (any(count_matrix != floor(count_matrix))) {
    stop("DESeq2 requires raw integer counts.")
}

if (any(count_matrix > .Machine$integer.max)) {
    stop(
        "Count values exceed R's maximum integer limit. ",
        "Cannot safely convert this matrix to integer counts."
    )
}

storage.mode(count_matrix) <- "integer"

# ------------------------------------------------------------
# 5. Validate and align sample metadata

if (!group_column %in% colnames(metadata)) {
    stop("Selected group column was not found in metadata.")
}

if (!"Sample_ID" %in% colnames(metadata)) {
    stop("Metadata must contain a column named Sample_ID.")
}

metadata$Sample_ID <- trimws(as.character(metadata$Sample_ID))
metadata[[group_column]] <- trimws(
    as.character(metadata[[group_column]])
)

if (any(is.na(metadata$Sample_ID)) ||
    any(metadata$Sample_ID == "")) {
    stop("Metadata contains missing sample identifiers.")
}

if (anyDuplicated(metadata$Sample_ID)) {
    stop("Duplicate sample identifiers detected in metadata.")
}

if (any(is.na(metadata[[group_column]])) ||
    any(metadata[[group_column]] == "")) {
    stop("Metadata contains missing group labels.")
}

if (group_A == group_B) {
    stop("Comparison groups must be different.")
}

if (!all(colnames(count_matrix) %in% metadata$Sample_ID)) {
    stop("Some expression samples are missing from metadata.")
}

# Align metadata to expression matrix sample order.
metadata <- metadata[
    match(colnames(count_matrix), metadata$Sample_ID),
    ,
    drop = FALSE
]

if (any(is.na(metadata$Sample_ID))) {
    stop("Could not align all expression samples with metadata.")
}

# Keep only the two selected comparison groups.
selected <- metadata[[group_column]] %in% c(group_A, group_B)

count_matrix <- count_matrix[, selected, drop = FALSE]
metadata <- metadata[selected, , drop = FALSE]

if (!all(c(group_A, group_B) %in% metadata[[group_column]])) {
    stop("Both comparison groups must be present.")
}

# Require at least three biological samples per group.
group_counts <- table(
    factor(metadata[[group_column]], levels = c(group_A, group_B))
)

print(group_counts)

if (any(group_counts < 3)) {
    stop(
        "At least 3 samples per group are required by this project's ",
        "initial analysis safeguard. These should be biological replicates."
    )
}

# ------------------------------------------------------------
# 6. Prepare DESeq2 dataset
# ------------------------------------------------------------

metadata$group <- factor(
    metadata[[group_column]],
    levels = c(group_A, group_B)
)

rownames(metadata) <- metadata$Sample_ID

col_data <- data.frame(
    group = metadata$group,
    row.names = metadata$Sample_ID
)

# Reorder columns to match metadata exactly.
count_matrix <- count_matrix[
    ,
    rownames(col_data),
    drop = FALSE
]

dds <- DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = col_data,
    design = ~ group
)

# ------------------------------------------------------------
# 7. Filter low-count genes
# ------------------------------------------------------------

keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

if (nrow(dds) == 0) {
    stop("No genes remain after low-count filtering.")
}

cat("Genes retained after filtering:", nrow(dds), "\n")

# ------------------------------------------------------------
# 8. Run differential expression analysis
# ------------------------------------------------------------

dds <- DESeq(dds)

res <- results(
    dds,
    contrast = c("group", group_B, group_A),
    alpha = 0.05
)

results_df <- as.data.frame(res)
results_df$gene <- rownames(results_df)

results_df <- results_df[
    order(results_df$padj, na.last = TRUE),
]

# ------------------------------------------------------------
# 9. Export results
# ------------------------------------------------------------

write.csv(
    results_df,
    output_file,
    row.names = FALSE
)

cat("\nDifferential expression analysis completed.\n")
cat("Comparison:", group_B, "vs", group_A, "\n")
cat("Samples analysed:", ncol(dds), "\n")
cat("Genes analysed:", nrow(results_df), "\n")
cat("Significant genes (FDR < 0.05):",
    sum(results_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Results saved to:", output_file, "\n")
