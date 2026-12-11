# MultiSPICE

**Multi**-**S**ample **P**rofiling of **I**ntercellular **C**ommunication **E**vents

Consensus-based screening and selection of ligand–receptor (LR) interactions for cell–cell communication analysis across multiple spatial transcriptomics samples.

MultiSPICE takes per-sample LR / pathway tables (from CellChat, SpaTalk, or custom data frames) and helps you:

1. **Screen** interactions that are consistently significant across samples  
2. **Visualize** ranks, cell-type contributions, and interaction heatmaps  
3. **Quantify heterogeneity** across the cohort  
4. **Build feature matrices** for PCA / clustering and group comparisons  

---

## Installation

```r
# Bioconductor dependencies used by ComplexHeatmap / Circlize workflows
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("ComplexHeatmap"))

install.packages(c(
  "stringr", "reshape2", "ggplot2", "ggrepel", "ggrastr",
  "RColorBrewer", "circlize", "tidyr", "igraph"
))

# Install MultiSPICE from GitHub
if (!requireNamespace("devtools", quietly = TRUE))
  install.packages("devtools")
devtools::install_github("HanLabCollaboration/MultiSPICE")
```

---

## Example data

The package ships synthetic multi-sample tables under `inst/extdata/` so you can run the tutorial without CellChat objects:

| File | Description |
|------|-------------|
| `example_sample_metadata.csv` | 10 samples (`S01`–`S10`) labeled `GroupA` / `GroupB` |
| `example_LR_interactions.csv` | Ligand–receptor interactions with p-values |
| `example_pathway_interactions.csv` | Pathway-level interactions with p-values |

The data include:

- **Core** interactions shared across most samples (e.g. `CXCL12_CXCR4`, `SPP1_CD44`, `MIF_*`)  
- **Group-enriched** interactions (`VEGFA` / `TGFB1` / `IL6` in GroupA; `SEMA3*` / `ANGPTL4` in GroupB)  
- **Rare** sample-specific interactions for heterogeneity demos  

Regenerate the files (optional):

```bash
Rscript inst/scripts/generate_example_data.R
```

---

## Quick start tutorial

```r
library(MultiSPICE)
library(ggplot2)

# Locate bundled example data (works after package install)
extdata <- system.file("extdata", package = "MultiSPICE")
# During local development from the package root, you can also use:
# extdata <- "inst/extdata"

lr_csv  <- read.csv(file.path(extdata, "example_LR_interactions.csv"),
                    stringsAsFactors = FALSE)
pwy_csv <- read.csv(file.path(extdata, "example_pathway_interactions.csv"),
                    stringsAsFactors = FALSE)
meta    <- read.csv(file.path(extdata, "example_sample_metadata.csv"),
                    stringsAsFactors = FALSE)

head(lr_csv)
table(meta$group)
```

### 1. Load multi-sample LR tables

**Option A — example CSV tables (this tutorial):**

```r
LR_list <- loadingLR_dataframe(lr_csv, sample_col = "sample")
# Named list: one data frame per sample
# columns: source, target, ligand, receptor, interaction_name, pval

length(LR_list)
head(LR_list[[1]])
```

**Option B — CellChat objects (typical real-data workflow):**

Run CellChat separately on each sample, save one RDS per sample, then load them together into MultiSPICE:

```r
# 1) For each sample, run CellChat and save a single-sample object, e.g.:
#    saveRDS(cellchat_obj, file = "cellchat/Sample1_cellchat.rds")

# 2) Point MultiSPICE at the saved objects (one path per sample)
samples <- c("Sample1", "Sample2", "Sample3")
rds_paths <- c(
  "cellchat/Sample1_cellchat.rds",
  "cellchat/Sample2_cellchat.rds",
  "cellchat/Sample3_cellchat.rds"
)

LR_list <- loadingLR_cellchat(
  sample = samples,
  directory = rds_paths,
  value = "pval"
)

PWY_list <- loadingPWY_cellchat(
  sample = samples,
  directory = rds_paths,
  value = "prob"
)
```

If the CellChat objects are already in memory, pass a named list instead:

```r
LR_list <- loadingLR_cellchat(
  input_list = list(Sample1 = cellchat1, Sample2 = cellchat2, Sample3 = cellchat3),
  value = "pval"
)
```

After either option, the remaining MultiSPICE steps (`screenLR`, plots, `LR_matrix`, etc.) are the same.

SpaTalk users can load with `loadingLR_spatalk(sample = samples, directory = rds_paths)`.

### 2. Explore heterogeneity

```r
het <- calculate_heterogeneity(
  LR_list,
  feature_col = "interaction_name",
  value_col = "pval",
  pval_threshold = 0.05,
  method = "all",
  min_samples = 1
)

head(het[, c("feature", "n_samples", "frequency", "specificity_index", "cv")])

# Scatter of mean value vs coefficient of variation
plot_heterogeneity(
  het,
  top_n = 20,
  color_by = "frequency",
  title = "LR heterogeneity across example samples"
)
```

Optional presence / Jaccard views:

```r
# Presence matrix and pairwise sample dissimilarity
pres <- lr_presence_matrix(
  LR_list,
  feature_col = "interaction_name",
  pval_threshold = 0.05
)
diss <- sample_lr_dissimilarity(
  LR_list,
  feature_col = "interaction_name",
  pval_threshold = 0.05
)

plot_lr_presence_heatmap(
  LR_list,
  feature_col = "interaction_name",
  pval_threshold = 0.05,
  top_n = 30,
  name = "Presence",
  show_row_names = TRUE,
  show_column_names = TRUE
)
plot_lr_mean_jaccard_boxplot(diss)
```

### 3. Screen consistent LR pairs

Keep interactions significant (`pval < cutoff`) in more than `threshold` of samples:

```r
# Example cohort is small (n = 10); use threshold = 0.5 for the demo.
# For larger cohorts, 0.7–0.8 is typical.
rank_table <- screenLR(
  lr_list = LR_list,
  type = "rank",
  threshold = 0.5,
  cutoff = 0.01,
  value = "pval",
  all_pairs = FALSE
)

all_rank_table <- screenLR(
  lr_list = LR_list,
  type = "rank",
  threshold = 0.5,
  cutoff = 0.01,
  value = "pval",
  all_pairs = TRUE
)

head(rank_table)
nrow(rank_table)
```

### 4. Visualize screened interactions

```r
cell_types <- sort(unique(c(rank_table$source, rank_table$target)))
cell_cols <- setNames(col_vector[seq_along(cell_types)], cell_types)

# Rank plots (y = number of significant samples)
LRrankplot(
  all_rank_table,
  colors = col_vector,
  type = "source",
  label_threshold = max(all_rank_table$rank) - 1,
  do_raster = TRUE,
  main = "LR pairs by sender"
)

LRrankplot(
  all_rank_table,
  colors = col_vector,
  type = "target",
  label_threshold = max(all_rank_table$rank) - 1,
  do_raster = TRUE,
  main = "LR pairs by receiver"
)

# Cell-type composition of top hits
LRpiechart(rank_table, colnum = "source", colors = col_vector,
           main = "Top LR pairs by sender")
LRpiechart(rank_table, colnum = "target", colors = col_vector,
           main = "Top LR pairs by receiver")

# Source × target interaction counts
LRheatmap(
  rank_table,
  col1 = "source",
  col2 = "target",
  name = "LRcounts",
  count_col = "interaction_name",
  cell_colors = cell_cols
)
```

### 5. Build an LR feature matrix

Rows = LR pairs, columns = samples. Values = number of significant source–target routes for that LR in that sample.

```r
lr_mat <- LR_matrix(
  lr_list = LR_list,
  rank_table = rank_table,
  cutoff = 0.01,
  value = "pval",
  verbose = TRUE
)

dim(lr_mat)
lr_mat[1:min(5, nrow(lr_mat)), 1:min(5, ncol(lr_mat))]

matrix_heatmap(
  lr_mat,
  name = "Activity",
  show_row_names = TRUE,
  show_column_names = TRUE,
  main = "LR feature matrix",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  scale_rows = FALSE
)
```

Group-aware boxplots (optional; requires `ggpubr`):

```r
# metadata must include a 'sample' column matching matrix colnames
feature_boxplot(
  lr_mat,
  metadata = meta,
  features = rownames(lr_mat)[1:min(4, nrow(lr_mat))],
  group_col = "group",
  ncol = 2
)
```

### 6. PCA and clustering

```r
# n_neighbors must be < n_samples
pca_res <- dimensionality_clustering(
  lr_mat,
  clustering_method = "louvain",
  n_pcs = min(5, nrow(lr_mat), ncol(lr_mat) - 1),
  n_neighbors = 3,
  resolution = 0.8,
  verbose = TRUE
)

table(pca_res$clusters)

plot_pca(
  pca_res$pca_coords,
  pca_res$clusters,
  pc_x = 1,
  pc_y = 2,
  point_size = 3,
  main = "LR feature PCA (Louvain)"
)

# Color by biological group instead of cluster
plot_pca(
  pca_res$pca_coords,
  setNames(meta$group, meta$sample)[rownames(pca_res$pca_coords)],
  pc_x = 1,
  pc_y = 2,
  point_size = 3,
  main = "LR feature PCA (colored by group)"
)
```

### 7. Pathway-level analysis

```r
PWY_list <- loadingPWY_dataframe(pwy_csv, sample_col = "sample")

pwy_rank <- screenPWY(
  pwy_list = PWY_list,
  type = "rank",
  threshold = 0.5,
  cutoff = 0.01,
  value = "pval",
  all_pairs = FALSE
)

LRrankplot(
  pwy_rank,
  colors = col_vector,
  type = "source",
  label_threshold = max(pwy_rank$rank) - 1,
  label_col = "pathway",
  main = "Pathways by sender"
)

LRheatmap(
  pwy_rank,
  col1 = "source",
  col2 = "target",
  name = "PWYcounts",
  count_col = "pathway",
  cell_colors = cell_cols
)

pwy_mat <- PWY_matrix(
  pwy_list = PWY_list,
  rank_table = pwy_rank,
  cutoff = 0.01,
  value = "pval",
  verbose = TRUE
)

matrix_heatmap(
  pwy_mat,
  name = "Activity",
  show_row_names = TRUE,
  show_column_names = TRUE,
  main = "Pathway feature matrix",
  cluster_rows = TRUE,
  cluster_columns = TRUE
)
```

---

## Input formats

### Custom data frames (`loadingLR_dataframe` / `loadingPWY_dataframe`)

**LR table** (single CSV with a sample column, or a named list of per-sample data frames):

| column | required | notes |
|--------|----------|-------|
| `sample` | if one CSV | sample ID |
| `source` | yes | sender cell type |
| `target` | yes | receiver cell type |
| `ligand` | yes | ligand gene / complex |
| `receptor` | yes | receptor gene / complex |
| `interaction_name` | optional | defaults to `ligand_receptor` |
| `pval` or `prob` | yes | significance / probability |

**Pathway table**: `sample`, `source`, `target`, `pathway`, plus `pval` or `prob`.

### CellChat objects

MultiSPICE expects **one CellChat object per sample** (not a multi-sample merged CellChat object).

Recommended workflow:

1. Run CellChat on each sample independently.  
2. Save each result as a single RDS file.  
3. Load all sample RDS files with `loadingLR_cellchat()` / `loadingPWY_cellchat()`.  
4. Continue with screening, visualization, and feature-matrix analysis.

```r
# From saved single-sample RDS files
LR_list  <- loadingLR_cellchat(sample = samples, directory = rds_paths, value = "pval")
PWY_list <- loadingPWY_cellchat(sample = samples, directory = rds_paths, value = "prob")

# Or from an in-memory named list of CellChat objects
LR_list <- loadingLR_cellchat(input_list = cellchat_list, value = "pval")
```

### SpaTalk objects

```r
LR_list <- loadingLR_spatalk(sample = samples, directory = rds_paths)
```

---

## Main functions

| Function | Role |
|----------|------|
| `loadingLR_dataframe` / `loadingPWY_dataframe` | Import custom tables |
| `loadingLR_cellchat` / `loadingPWY_cellchat` | Import CellChat RDS objects |
| `loadingLR_spatalk` | Import SpaTalk results |
| `screenLR` / `screenPWY` | Consensus screening by sample support |
| `calculate_heterogeneity` | Frequency / CV / specificity metrics |
| `LRrankplot`, `LRpiechart`, `LRheatmap` | Screening visualizations |
| `LR_matrix` / `PWY_matrix` | Feature matrices (features × samples) |
| `matrix_heatmap`, `feature_boxplot` | Matrix visualization |
| `dimensionality_clustering`, `plot_pca` | PCA + graph clustering |
| `plot_heterogeneity`, `plot_lr_presence_heatmap`, … | Heterogeneity plots |

---

## Citation / contact

Maintainer: Mengrui Zhang (<mrzhang@stanford.edu>)

If you use MultiSPICE in published work, please cite this repository and the accompanying manuscript when available.
