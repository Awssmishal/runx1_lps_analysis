# Standalone analysis script for GSE144481 (Bellissimo et al.)
# Tests whether Runx1 loss alters baseline inflammatory gene expression (Vehicle),
# alters the fold response to LPS (genotype:treatment interaction), or both.

library(tidyverse)

# 1. Read input files and inspect structure
counts_path <- "~/P00_Final_Project_Data/GSE144481_Gene_counts.txt.gz"
meta_path   <- "~/P00_Final_Project_Data/sample_metadata.csv"

gene_counts     <- readr::read_tsv(counts_path)
sample_metadata <- readr::read_csv(meta_path)

readr::problems(gene_counts)
readr::problems(sample_metadata)

dim(sample_metadata)
names(sample_metadata)
dim(gene_counts)
names(gene_counts)

# 2. Check full sample order
count_sample_ids <- names(gene_counts)[-1]
stopifnot(identical(count_sample_ids, sample_metadata$sample))

# 3. Check group labels and sample counts
sample_metadata |>
  dplyr::count(genotype, treatment)

# 4. Check gene identifiers for missing, blank, or duplicated values
gene_counts |>
  dplyr::summarise(
    n_missing = sum(is.na(Gene)),
    n_blank = sum(trimws(Gene) == "", na.rm = TRUE),
    n_duplicated = sum(duplicated(Gene))
  )

# 5. Check raw count values
count_matrix <- gene_counts |>
  dplyr::select(dplyr::all_of(count_sample_ids)) |>
  as.matrix()

finite_vals <- count_matrix[is.finite(count_matrix)]

tibble::tibble(
  n_non_finite = sum(!is.finite(count_matrix)),
  n_negative   = sum(finite_vals < 0),
  n_fractional = sum((finite_vals %% 1) != 0)
)

# 6. Verify Ensembl gene ID format across every row
ensembl_pattern <- "^ENSMUSG\\d+\\.\\d+$"
matches_pattern <- stringr::str_detect(gene_counts$Gene, ensembl_pattern)

tibble::tibble(
  n_matching  = sum(matches_pattern),
  n_differing = sum(!matches_pattern)
)

# 7. Find the three figure genes (Tlr4, Tnf, Il1b)
figure_gene_ids <- c("ENSMUSG00000039005", "ENSMUSG00000024401", "ENSMUSG00000027398")

figure_gene_matches <- gene_counts |>
  dplyr::mutate(gene_id = stringr::str_remove(Gene, "\\.\\d+$")) |>
  dplyr::filter(gene_id %in% figure_gene_ids) |>
  dplyr::select(Gene, gene_id)

figure_gene_matches

# 8. Apply low-count filter (>= 10 raw counts in at least 3 samples)
keep_genes <- rowSums(count_matrix >= 10) >= 3

tibble::tibble(
  n_passing = sum(keep_genes),
  n_removed = sum(!keep_genes)
)

rownames(count_matrix) <- gene_counts$Gene
filtered_counts <- count_matrix[keep_genes, , drop = FALSE]

dim(filtered_counts)

figure_versioned_ids <- c("ENSMUSG00000039005.7", "ENSMUSG00000024401.8", "ENSMUSG00000027398.7")

tibble::tibble(
  gene_id = figure_versioned_ids,
  present = figure_versioned_ids %in% rownames(filtered_counts)
)

# 9. Prepare metadata with Control and Vehicle as reference levels
model_metadata <- sample_metadata |>
  dplyr::mutate(
    genotype = factor(genotype, levels = c("Control", "Runx1KO")),
    treatment = factor(treatment, levels = c("Vehicle", "LPS"))
  ) |>
  tibble::column_to_rownames(var = "sample")

levels(model_metadata$genotype)
levels(model_metadata$treatment)
stopifnot(identical(rownames(model_metadata), colnames(filtered_counts)))

# 10. Create DESeq2 dataset
dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = filtered_counts,
  colData = model_metadata,
  design = ~ genotype + treatment + genotype:treatment
)

dim(dds)
DESeq2::design(dds)

# 11. Quality control PCA
vsd <- DESeq2::vst(dds, blind = TRUE)
pca_plot <- DESeq2::plotPCA(vsd, intgroup = c("genotype", "treatment"))

# 12. Fit DESeq2 model and extract results
dds_fit <- DESeq2::DESeq(dds)
DESeq2::resultsNames(dds_fit)

res_vehicle <- DESeq2::results(
  dds_fit,
  name = "genotype_Runx1KO_vs_Control",
  alpha = 0.05
)

res_interaction <- DESeq2::results(
  dds_fit,
  name = "genotypeRunx1KO.treatmentLPS",
  alpha = 0.05
)

tibble::tibble(
  result_table = c("res_vehicle", "res_interaction"),
  n_rows = c(nrow(res_vehicle), nrow(res_interaction))
)

# Inspect the three figure genes in both result tables
vehicle_figure_genes <- res_vehicle[figure_versioned_ids, c("log2FoldChange", "lfcSE", "padj")] |>
  as.data.frame() |>
  tibble::rownames_to_column(var = "Gene") |>
  tibble::as_tibble()

interaction_figure_genes <- res_interaction[figure_versioned_ids, c("log2FoldChange", "lfcSE", "padj")] |>
  as.data.frame() |>
  tibble::rownames_to_column(var = "Gene") |>
  tibble::as_tibble()

vehicle_figure_genes
interaction_figure_genes

# 13. Prepare data and build Figure 1
normalized_counts <- DESeq2::counts(dds_fit, normalized = TRUE)

figure_symbols <- c("Tlr4", "Tnf", "Il1b")
figure_genes <- tibble::tibble(
  Gene = figure_versioned_ids,
  gene = factor(figure_symbols, levels = figure_symbols)
)

plot_data <- normalized_counts[figure_versioned_ids, , drop = FALSE] |>
  as.data.frame() |>
  tibble::rownames_to_column(var = "Gene") |>
  tidyr::pivot_longer(
    cols = dplyr::all_of(count_sample_ids),
    names_to = "sample",
    values_to = "normalized_count"
  ) |>
  dplyr::left_join(
    tibble::rownames_to_column(model_metadata, var = "sample"),
    by = "sample"
  ) |>
  dplyr::left_join(figure_genes, by = "Gene")

figure1 <- ggplot2::ggplot(
  plot_data,
  ggplot2::aes(x = treatment, y = normalized_count, color = genotype)
) +
  ggplot2::geom_point(
    position = ggplot2::position_jitterdodge(
      jitter.width = 0.15,
      dodge.width = 0.5,
      seed = 123
    ),
    size = 2.5
  ) +
  ggplot2::facet_wrap(~ gene, scales = "free_y") +
  ggplot2::labs(
    x = "Treatment",
    y = "DESeq2 normalized counts",
    color = "Genotype"
  ) +
  ggplot2::theme_bw()

# 14. Export Figure 1
dir.create("results", showWarnings = FALSE, recursive = TRUE)

ggplot2::ggsave(
  filename = "results/Figure1.png",
  plot = figure1,
  width = 7,
  height = 4,
  units = "in",
  dpi = 300
)

file.info("results/Figure1.png")

# 15. Export both full DESeq2 result tables and verify
vehicle_table <- res_vehicle |>
  as.data.frame() |>
  tibble::rownames_to_column(var = "Gene")

interaction_table <- res_interaction |>
  as.data.frame() |>
  tibble::rownames_to_column(var = "Gene")

readr::write_csv(vehicle_table, "results/DESeq2_vehicle.csv")
readr::write_csv(interaction_table, "results/DESeq2_interaction.csv")

vehicle_check <- readr::read_csv("results/DESeq2_vehicle.csv", show_col_types = FALSE)
interaction_check <- readr::read_csv("results/DESeq2_interaction.csv", show_col_types = FALSE)

tibble::tibble(
  file = c("DESeq2_vehicle.csv", "DESeq2_interaction.csv"),
  n_rows = c(nrow(vehicle_check), nrow(interaction_check)),
  n_cols = c(ncol(vehicle_check), ncol(interaction_check)),
  gene_order_matches = c(
    identical(vehicle_check$Gene, rownames(res_vehicle)),
    identical(interaction_check$Gene, rownames(res_interaction))
  )
)

# 16. Export sessionInfo()
session_info_lines <- capture.output(sessionInfo())
writeLines(session_info_lines, "results/session_info.txt")

file.info("results/session_info.txt")