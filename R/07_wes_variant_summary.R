# ============================================================
# WES variant matrix summary and visualization
# ============================================================

suppressPackageStartupMessages({
  library(tidyverse)
  library(pheatmap)
})

source("R/utils_multiomics_R.R")

variant_matrix_csv <- "results/07_wes/variant_matrix.csv"
output_dir <- "results/R_wes_variant_summary"

create_dir(output_dir)

if (!file.exists(variant_matrix_csv)) {
  stop("Variant matrix not found. Run Python/04_vcf_to_variant_matrix.py first.")
}

var <- read.csv(variant_matrix_csv, check.names = FALSE)
feature_col <- colnames(var)[1]

mat <- var %>%
  column_to_rownames(feature_col) %>%
  as.matrix()

mat <- apply(mat, 2, as.numeric)
rownames(mat) <- var[[feature_col]]

burden <- data.frame(
  sample_id = colnames(mat),
  n_variants = colSums(mat > 0, na.rm = TRUE)
)

write.csv(burden, file.path(output_dir, "wes_variant_burden.csv"), row.names = FALSE)

p <- ggplot(burden, aes(x = sample_id, y = n_variants)) +
  geom_col() +
  theme_classic() +
  labs(title = "WES variant burden", x = "Sample", y = "Number of variants") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

save_plot(p, file.path(output_dir, "wes_variant_burden.png"), width = 8, height = 5)

if (nrow(mat) > 1 && ncol(mat) > 1) {
  keep <- head(rownames(mat), min(500, nrow(mat)))
  png(file.path(output_dir, "wes_variant_matrix_heatmap.png"), width = 1000, height = 900)
  pheatmap(mat[keep, , drop = FALSE], show_rownames = FALSE, main = "WES variant presence/absence")
  dev.off()
}

message("WES variant summary finished.")
