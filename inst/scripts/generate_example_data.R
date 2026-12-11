#!/usr/bin/env Rscript
# Generate synthetic multi-sample LR / pathway data for MultiSPICE tutorials.
#
# Usage (from package root):
#   Rscript inst/scripts/generate_example_data.R
#
# Output:
#   inst/extdata/example_sample_metadata.csv
#   inst/extdata/example_LR_interactions.csv
#   inst/extdata/example_pathway_interactions.csv

set.seed(42)

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
if (length(file_arg) == 1) {
  script_path <- normalizePath(sub("^--file=", "", file_arg))
  pkg_root <- normalizePath(file.path(dirname(script_path), "..", ".."))
} else {
  pkg_root <- normalizePath(getwd())
}
out_dir <- file.path(pkg_root, "inst", "extdata")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

meta <- data.frame(
  sample = sprintf("S%02d", 1:10),
  group = rep(c("GroupA", "GroupB"), each = 5),
  stringsAsFactors = FALSE
)

core_lr <- data.frame(
  ligand = c("CXCL12", "SPP1", "MIF", "MIF", "POSTN", "IGFBP3", "PDGFB", "MDK"),
  receptor = c("CXCR4", "CD44", "CD74_CD44", "CD74_CXCR4", "ITGAV_ITGB5",
               "TMEM219", "PDGFRB", "NCL"),
  stringsAsFactors = FALSE
)
core_lr$interaction_name <- paste0(core_lr$ligand, "_", core_lr$receptor)

groupA_lr <- data.frame(
  ligand = c("VEGFA", "TGFB1", "IL6"),
  receptor = c("FLT1", "TGFBR1_TGFBR2", "IL6R_IL6ST"),
  stringsAsFactors = FALSE
)
groupA_lr$interaction_name <- paste0(groupA_lr$ligand, "_", groupA_lr$receptor)

groupB_lr <- data.frame(
  ligand = c("SEMA3C", "SEMA3F", "ANGPTL4"),
  receptor = c("PLXND1", "NRP2", "CDH11"),
  stringsAsFactors = FALSE
)
groupB_lr$interaction_name <- paste0(groupB_lr$ligand, "_", groupB_lr$receptor)

rare_lr <- data.frame(
  ligand = c("WNT5A", "BMP4", "CCL2", "CXCL9", "GAS6", "LGALS9"),
  receptor = c("FZD5", "BMPR1A", "CCR2", "CXCR3", "AXL", "HAVCR2"),
  stringsAsFactors = FALSE
)
rare_lr$interaction_name <- paste0(rare_lr$ligand, "_", rare_lr$receptor)

core_routes <- list(
  c("fibroblasts", "tumor-epithelial"),
  c("fibroblasts", "myeloid"),
  c("myeloid", "fibroblasts"),
  c("myeloid", "T-NK"),
  c("tumor-epithelial", "fibroblasts"),
  c("tumor-epithelial", "myeloid"),
  c("endothelial", "fibroblasts"),
  c("fibroblasts", "endothelial"),
  c("fibroblasts", "fibroblasts"),
  c("myeloid", "myeloid")
)

make_row <- function(sample, source, target, ligand, receptor, interaction_name, pval) {
  data.frame(
    sample = sample,
    source = source,
    target = target,
    ligand = ligand,
    receptor = receptor,
    interaction_name = interaction_name,
    pval = pval,
    stringsAsFactors = FALSE
  )
}

lr_rows <- list()
for (i in seq_len(nrow(meta))) {
  s <- meta$sample[i]
  g <- meta$group[i]

  for (j in seq_len(nrow(core_lr))) {
    n_routes <- sample(3:6, 1)
    routes <- sample(core_routes, n_routes)
    for (rt in routes) {
      pval <- if (runif(1) < 0.15) runif(1, 0.05, 0.4) else runif(1, 1e-5, 0.009)
      lr_rows[[length(lr_rows) + 1]] <- make_row(
        s, rt[1], rt[2],
        core_lr$ligand[j], core_lr$receptor[j], core_lr$interaction_name[j], pval
      )
    }
  }

  enriched <- if (g == "GroupA") groupA_lr else groupB_lr
  other <- if (g == "GroupA") groupB_lr else groupA_lr

  for (j in seq_len(nrow(enriched))) {
    n_routes <- sample(2:4, 1)
    routes <- sample(core_routes, n_routes)
    for (rt in routes) {
      lr_rows[[length(lr_rows) + 1]] <- make_row(
        s, rt[1], rt[2],
        enriched$ligand[j], enriched$receptor[j], enriched$interaction_name[j],
        runif(1, 1e-5, 0.008)
      )
    }
  }

  for (j in seq_len(nrow(other))) {
    if (runif(1) < 0.35) {
      rt <- sample(core_routes, 1)[[1]]
      lr_rows[[length(lr_rows) + 1]] <- make_row(
        s, rt[1], rt[2],
        other$ligand[j], other$receptor[j], other$interaction_name[j],
        runif(1, 0.06, 0.5)
      )
    }
  }

  rare_pick <- rare_lr[sample(seq_len(nrow(rare_lr)), sample(1:2, 1)), , drop = FALSE]
  for (j in seq_len(nrow(rare_pick))) {
    rt <- sample(core_routes, 1)[[1]]
    lr_rows[[length(lr_rows) + 1]] <- make_row(
      s, rt[1], rt[2],
      rare_pick$ligand[j], rare_pick$receptor[j], rare_pick$interaction_name[j],
      runif(1, 1e-4, 0.01)
    )
  }
}

lr_df <- do.call(rbind, lr_rows)
rownames(lr_df) <- NULL

pathway_map <- c(
  CXCL12 = "CXCL", SPP1 = "SPP1", MIF = "MIF", POSTN = "COLLAGEN",
  IGFBP3 = "IGF", PDGFB = "PDGF", MDK = "MK", VEGFA = "VEGF",
  TGFB1 = "TGFb", IL6 = "IL6", SEMA3C = "SEMA3", SEMA3F = "SEMA3",
  ANGPTL4 = "ANGPTL", WNT5A = "WNT", BMP4 = "BMP", CCL2 = "CCL",
  CXCL9 = "CXCL", GAS6 = "GAS", LGALS9 = "GALECTIN"
)

pwy_df <- lr_df
pwy_df$pathway <- unname(pathway_map[pwy_df$ligand])
pwy_df <- aggregate(
  pval ~ sample + source + target + pathway,
  data = pwy_df,
  FUN = min
)
pwy_df <- pwy_df[order(pwy_df$sample, pwy_df$pathway, pwy_df$source, pwy_df$target), ]
rownames(pwy_df) <- NULL

write.csv(meta, file.path(out_dir, "example_sample_metadata.csv"), row.names = FALSE)
write.csv(lr_df, file.path(out_dir, "example_LR_interactions.csv"), row.names = FALSE)
write.csv(pwy_df, file.path(out_dir, "example_pathway_interactions.csv"), row.names = FALSE)

message("Wrote example data to: ", out_dir)
message("  LR interactions: ", nrow(lr_df))
message("  Pathway interactions: ", nrow(pwy_df))
message("  Samples: ", nrow(meta))
