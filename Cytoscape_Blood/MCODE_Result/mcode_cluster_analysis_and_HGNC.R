# ==============================================================================
# MCODE Cluster Analysis, Visualization & Official HGNC Annotation (BLOOD)
# Folder: Cytoscape_Blood/MCODE_Result
#
# Inputs: ONLY the real Cytoscape STRING MCODE default-node CSVs in this folder.
# Zero synthetic or dummy data anywhere.
#
# Outputs (saved to ./analysis_output/csv and ./analysis_output/plots):
#   CSVs:
#     01_all_datasets_MCODE_summary.csv
#     02_all_MCODE_clustered_genes_long.csv
#     03_MCODE_gene_score_matrix_all_clustered.csv
#     04_top100_MCODE_genes_HGNC_annotated.csv   (official HGNC REST API + org.Hs.eg.db)
#     05_optimal_k_elbow_and_silhouette_scores.csv
#     06_gene_cluster_assignments_and_silhouette.csv
#     07_top10_genes_per_dataset_HGNC.csv
#   Plots:
#     01_MCODE_node_status_breakdown.png
#     02_MCODE_top25_hub_genes_score_and_recurrence.png
#     03_elbow_plot_fviz_nbclust_wss.png
#     04_silhouette_optimal_k_fviz_nbclust.png
#     05_PCA_cluster_plot_fviz_cluster.png
#     06_dendrogram_fviz_dend.png
#     07_clustered_heatmap_pheatmap_top60.png
#     08_silhouette_validation_fviz_silhouette.png
#     09_dataset_level_correlation_heatmap.png
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(factoextra)
  library(cluster)
  library(pheatmap)
  library(RColorBrewer)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(httr)
  library(jsonlite)
})

options(stringsAsFactors = FALSE)

TISSUE_LABEL <- "Blood"
# Resolve script directory reliably whether run via Rscript or source()
args_full <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_full, value = TRUE)
mcode_dir <- if (length(file_arg) > 0) {
  dirname(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/"))
} else {
  normalizePath("d:/Autism_ML_Dec12/Cytoscape_Blood/MCODE_Result", winslash = "/")
}

out_dir <- file.path(mcode_dir, "analysis_output")
csv_dir <- file.path(out_dir, "csv")
plot_dir <- file.path(out_dir, "plots")
dir.create(csv_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

cat("======================================================================\n")
cat("MCODE Analysis (", TISSUE_LABEL, ") | Folder:", mcode_dir, "\n")
cat("======================================================================\n")

# ------------------------------------------------------------------------------
# 1. Read all real MCODE default-node CSVs in this folder
# ------------------------------------------------------------------------------
csv_files <- sort(list.files(mcode_dir, pattern = "\\.csv$", full.names = TRUE))
if (length(csv_files) == 0) stop("No CSV files found in: ", mcode_dir)

clean_dataset_name <- function(fname) {
  x <- sub("\\.csv$", "", basename(fname))
  x <- sub("^STRING network \\(physical\\)\\s*", "", x)
  x <- sub("\\s*default node$", "", x)
  x <- sub("\\s*Blood$", "", x)
  x <- gsub("\\s+", "_", trimws(x))
  x
}

long_list <- list()
summary_list <- list()

for (f in csv_files) {
  df <- fread(f, data.table = FALSE)
  c_clust <- grep("^MCODE::Clusters", names(df), value = TRUE)[1]
  c_status <- grep("^MCODE::Node Status", names(df), value = TRUE)[1]
  c_score <- grep("^MCODE::Score", names(df), value = TRUE)[1]
  if (any(is.na(c(c_clust, c_status, c_score)))) {
    cat("  [SKIP] Not an MCODE node table:", basename(f), "\n")
    next
  }
  ds <- clean_dataset_name(f)
  sym <- trimws(as.character(df[["display name"]]))
  ensp <- trimws(as.character(df[["name"]]))
  cl <- trimws(as.character(df[[c_clust]]))
  cl[is.na(cl) | cl == ""] <- "Unclustered"
  st <- trimws(as.character(df[[c_status]]))
  st[is.na(st) | st == ""] <- "Unclustered"
  sc <- suppressWarnings(as.numeric(df[[c_score]]))
  sc[is.na(sc)] <- 0

  sub_df <- data.frame(
    Dataset = ds,
    HGNC_Symbol = sym,
    ENSP_ID = ensp,
    MCODE_Cluster = cl,
    Node_Status = st,
    MCODE_Score = sc,
    Source_File = basename(f),
    stringsAsFactors = FALSE
  ) %>% filter(!is.na(HGNC_Symbol) & HGNC_Symbol != "")

  # Strictly EXCLUDE Unclustered nodes: keep ONLY real Seed & Clustered nodes in real MCODE clusters
  sub_clust <- sub_df %>%
    filter(MCODE_Cluster != "Unclustered" & tolower(Node_Status) %in% c("seed", "clustered"))

  n_total   <- nrow(sub_df)
  n_clust   <- nrow(sub_clust)
  n_seed    <- sum(tolower(sub_clust$Node_Status) == "seed")
  n_unclust <- n_total - n_clust
  n_cl_ids  <- length(unique(sub_clust$MCODE_Cluster))
  top_row   <- sub_clust %>% arrange(desc(MCODE_Score), desc(tolower(Node_Status) == "seed")) %>% dplyr::slice(1)

  summary_list[[ds]] <- data.frame(
    Dataset             = ds,
    Total_Nodes         = n_total,
    Clustered_Nodes     = n_clust,
    Seed_Nodes          = n_seed,
    Unclustered_Excluded = n_unclust,
    Num_MCODE_Clusters  = n_cl_ids,
    Max_MCODE_Score     = top_row$MCODE_Score,
    Top_Gene_Symbol     = top_row$HGNC_Symbol,
    Top_Gene_Status     = top_row$Node_Status,
    Top_Gene_Cluster    = top_row$MCODE_Cluster,
    stringsAsFactors = FALSE
  )

  # Keep ONLY real Seed and Clustered nodes (NO Unclustered nodes!)
  long_list[[ds]] <- sub_clust
  cat(sprintf(
    "  [OK] %-24s | total=%4d | clustered=%4d | seeds=%3d | excluded_unclust=%4d | clusters=%3d | max=%.2f (%s, %s)\n",
    ds, n_total, n_clust, n_seed, n_unclust, n_cl_ids, top_row$MCODE_Score, top_row$HGNC_Symbol, top_row$MCODE_Cluster
  ))
}

summary_df <- bind_rows(summary_list)
long_df <- bind_rows(long_list)
write.csv(summary_df, file.path(csv_dir, "01_all_datasets_MCODE_summary.csv"), row.names = FALSE)
write.csv(long_df,    file.path(csv_dir, "02_all_MCODE_clustered_genes_long.csv"), row.names = FALSE)

# Pooled CSV 08: Every MCODE cluster (Cluster 1, 2, 3, ...) across all datasets
all_clusters_df <- long_df %>%
  mutate(
    Is_Seed     = as.integer(tolower(Node_Status) == "seed"),
    Cluster_Num = suppressWarnings(as.numeric(gsub("[^0-9]", "", MCODE_Cluster)))
  ) %>%
  group_by(Dataset, MCODE_Cluster, Cluster_Num) %>%
  summarise(
    Cluster_Size              = n(),
    Cluster_Seed_Count        = sum(Is_Seed),
    Seed_Genes                = paste(unique(HGNC_Symbol[Is_Seed == 1]), collapse = "; "),
    Cluster_Max_Score         = max(MCODE_Score, na.rm = TRUE),
    Cluster_Mean_Score        = mean(MCODE_Score, na.rm = TRUE),
    Highest_Scoring_Gene_HGNC = HGNC_Symbol[which.max(MCODE_Score)],
    All_Genes_in_Cluster      = paste(unique(HGNC_Symbol), collapse = "; "),
    .groups = "drop"
  ) %>%
  arrange(Dataset, Cluster_Num)
write.csv(all_clusters_df, file.path(csv_dir, "08_all_datasets_all_clusters_detail_HGNC.csv"), row.names = FALSE)

# Pooled CSV 09: All Seed genes across all datasets
all_seeds_df <- long_df %>%
  filter(tolower(Node_Status) == "seed") %>%
  mutate(Cluster_Num = suppressWarnings(as.numeric(gsub("[^0-9]", "", MCODE_Cluster)))) %>%
  arrange(Dataset, Cluster_Num, desc(MCODE_Score))
write.csv(all_seeds_df, file.path(csv_dir, "09_all_datasets_seed_genes_only_HGNC.csv"), row.names = FALSE)

# Plot 10: Total MCODE Clusters per Dataset + Top Gene (Cluster & Score)
p10 <- ggplot(summary_df, aes(x = reorder(Dataset, Num_MCODE_Clusters), y = Num_MCODE_Clusters, fill = Max_MCODE_Score)) +
  geom_col(width = 0.72) + coord_flip() +
  geom_text(aes(label = sprintf("%d clusters | Top: %s (%.1f, %s)", Num_MCODE_Clusters, Top_Gene_Symbol, Max_MCODE_Score, Top_Gene_Cluster)),
            hjust = -0.05, size = 3) +
  scale_fill_gradient(low = "#9ECAE1", high = "#08519C", name = "Max Score") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.55))) +
  labs(title = paste0(TISSUE_LABEL, " MCODE: Total Clusters & Highest-Scoring Gene per Dataset"),
       subtitle = "Unclustered nodes strictly excluded; Seed & Clustered nodes only",
       x = NULL, y = "Total Number of MCODE Clusters (Cluster 1..N)") +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "10_total_MCODE_clusters_and_top_gene_per_dataset.png"), p10, width = 12, height = 6.5, dpi = 300)

# Plot 01: Node status stacked barplot (Seed & Clustered shown clearly; Unclustered labeled as excluded)
st_long <- rbind(
  data.frame(Dataset = summary_df$Dataset, Status = "Seed", Count = summary_df$Seed_Nodes),
  data.frame(Dataset = summary_df$Dataset, Status = "Clustered", Count = summary_df$Clustered_Nodes - summary_df$Seed_Nodes),
  data.frame(Dataset = summary_df$Dataset, Status = "Unclustered (Excluded)", Count = summary_df$Unclustered_Excluded)
)
p01 <- ggplot(st_long, aes(x = reorder(Dataset, Count, sum), y = Count, fill = Status)) +
  geom_col(width = 0.72) +
  coord_flip() +
  scale_fill_manual(values = c("Seed" = "#D73027", "Clustered" = "#4575B4", "Unclustered (Excluded)" = "#BDBDBD")) +
  labs(
    title = paste0(TISSUE_LABEL, " MCODE Network: Node Status Breakdown by Dataset"),
    subtitle = "Real Cytoscape STRING MCODE default-node tables",
    x = NULL, y = "Number of Nodes (Proteins)"
  ) +
  theme_bw(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "01_MCODE_node_status_breakdown.png"), p01, width = 10, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# 2. Build Real Gene x Dataset MCODE Score Matrix
# ------------------------------------------------------------------------------
datasets <- summary_df$Dataset
gene_ds_score <- long_df %>%
  group_by(HGNC_Symbol, Dataset) %>%
  summarise(
    Score   = max(MCODE_Score, na.rm = TRUE),
    Is_Seed = as.integer(any(tolower(Node_Status) == "seed")),
    Cluster = paste(unique(MCODE_Cluster), collapse = ";"),
    .groups = "drop"
  )

all_genes <- sort(unique(gene_ds_score$HGNC_Symbol))
mat <- matrix(0,
  nrow = length(all_genes), ncol = length(datasets),
  dimnames = list(all_genes, datasets)
)
for (i in seq_len(nrow(gene_ds_score))) {
  mat[gene_ds_score$HGNC_Symbol[i], gene_ds_score$Dataset[i]] <- gene_ds_score$Score[i]
}

# Compute gene-level summary metrics
gene_stats <- data.frame(
  HGNC_Symbol = rownames(mat),
  N_Datasets_Clustered = rowSums(mat > 0),
  N_Datasets_Seed = sapply(rownames(mat), function(g) sum(gene_ds_score$Is_Seed[gene_ds_score$HGNC_Symbol == g])),
  Sum_MCODE_Score = rowSums(mat),
  Mean_Score_All = rowMeans(mat),
  Mean_Score_Active = apply(mat, 1, function(v) if (any(v > 0)) mean(v[v > 0]) else 0),
  Max_MCODE_Score = apply(mat, 1, max),
  Top_Dataset = datasets[max.col(mat, ties.method = "first")],
  Datasets_Present = apply(mat, 1, function(v) paste(datasets[v > 0], collapse = "; ")),
  stringsAsFactors = FALSE
) %>%
  arrange(desc(Sum_MCODE_Score), desc(N_Datasets_Clustered), desc(Max_MCODE_Score), HGNC_Symbol)

# Add offline org.Hs.eg.db annotations for ALL clustered genes
org_map <- tryCatch(
  suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db,
    keys = gene_stats$HGNC_Symbol,
    columns = c("GENENAME", "ENTREZID", "ENSEMBL", "MAP"), keytype = "SYMBOL"
  )) %>% distinct(SYMBOL, .keep_all = TRUE),
  error = function(e) {
    data.frame(
      SYMBOL = character(), GENENAME = character(),
      ENTREZID = character(), ENSEMBL = character(), MAP = character()
    )
  }
)
gene_stats <- left_join(gene_stats, org_map, by = c("HGNC_Symbol" = "SYMBOL"))

mat_out <- cbind(gene_stats, as.data.frame(mat[gene_stats$HGNC_Symbol, , drop = FALSE]))
write.csv(mat_out, file.path(csv_dir, "03_MCODE_gene_score_matrix_all_clustered.csv"), row.names = FALSE)
cat(sprintf(
  "Saved 03_MCODE_gene_score_matrix_all_clustered.csv (%d unique clustered genes x %d datasets)\n",
  nrow(mat_out), length(datasets)
))

# ------------------------------------------------------------------------------
# 3. Official HGNC Website REST API Annotation for Top 100 Genes
# ------------------------------------------------------------------------------
fetch_hgnc_symbol <- function(sym) {
  url <- paste0("https://rest.genenames.org/fetch/symbol/", utils::URLencode(sym, reserved = TRUE))
  empty_row <- data.frame(
    HGNC_Symbol = sym, hgnc_id = NA_character_, hgnc_official_name = NA_character_,
    hgnc_status = NA_character_, locus_group = NA_character_, locus_type = NA_character_,
    cytogenetic_location = NA_character_, hgnc_entrez_id = NA_character_,
    hgnc_ensembl_gene_id = NA_character_, gene_group = NA_character_,
    alias_symbol = NA_character_, prev_symbol = NA_character_,
    stringsAsFactors = FALSE
  )
  tryCatch(
    {
      resp <- httr::GET(url, httr::add_headers(Accept = "application/json"), httr::timeout(10))
      if (httr::status_code(resp) != 200) {
        return(empty_row)
      }
      txt <- httr::content(resp, as = "text", encoding = "UTF-8")
      js <- jsonlite::fromJSON(txt, flatten = TRUE)
      docs <- js$response$docs
      if (is.null(docs) || nrow(docs) == 0) {
        return(empty_row)
      }
      d <- docs[1, , drop = FALSE]
      get_chr <- function(col) {
        if (!col %in% names(d) || is.null(d[[col]][[1]])) {
          return(NA_character_)
        }
        v <- unlist(d[[col]])
        if (length(v) == 0) {
          return(NA_character_)
        }
        paste(v, collapse = "; ")
      }
      data.frame(
        HGNC_Symbol = sym,
        hgnc_id = get_chr("hgnc_id"),
        hgnc_official_name = get_chr("name"),
        hgnc_status = get_chr("status"),
        locus_group = get_chr("locus_group"),
        locus_type = get_chr("locus_type"),
        cytogenetic_location = get_chr("location"),
        hgnc_entrez_id = get_chr("entrez_id"),
        hgnc_ensembl_gene_id = get_chr("ensembl_gene_id"),
        gene_group = get_chr("gene_group"),
        alias_symbol = get_chr("alias_symbol"),
        prev_symbol = get_chr("prev_symbol"),
        stringsAsFactors = FALSE
      )
    },
    error = function(e) empty_row
  )
}

top100_syms <- head(gene_stats$HGNC_Symbol, 100)
cat(sprintf("Querying official HGNC REST API (rest.genenames.org) for top %d genes...\n", length(top100_syms)))
hgnc_top_list <- lapply(top100_syms, fetch_hgnc_symbol)
hgnc_top_df <- bind_rows(hgnc_top_list)
n_hgnc_ok <- sum(!is.na(hgnc_top_df$hgnc_id))
cat(sprintf("  HGNC REST API returned official records for %d / %d top genes.\n", n_hgnc_ok, length(top100_syms)))

top100_out <- head(mat_out, 100) %>%
  left_join(hgnc_top_df, by = "HGNC_Symbol") %>%
  mutate(Rank_by_Sum_Score = row_number()) %>%
  dplyr::select(
    Rank_by_Sum_Score, HGNC_Symbol, hgnc_id, hgnc_official_name, GENENAME,
    hgnc_status, locus_group, locus_type, cytogenetic_location,
    hgnc_entrez_id, hgnc_ensembl_gene_id, gene_group, alias_symbol,
    N_Datasets_Clustered, N_Datasets_Seed, Sum_MCODE_Score,
    Mean_Score_All, Mean_Score_Active, Max_MCODE_Score, Top_Dataset,
    Datasets_Present, all_of(datasets)
  )
write.csv(top100_out, file.path(csv_dir, "04_top100_MCODE_genes_HGNC_annotated.csv"), row.names = FALSE)

# Top 10 genes per dataset with full name
top_per_ds <- long_df %>%
  group_by(Dataset, HGNC_Symbol) %>%
  summarise(
    MCODE_Score = max(MCODE_Score), MCODE_Cluster = dplyr::first(MCODE_Cluster),
    Node_Status = dplyr::first(Node_Status), ENSP_ID = dplyr::first(ENSP_ID), .groups = "drop"
  ) %>%
  group_by(Dataset) %>%
  arrange(desc(MCODE_Score), HGNC_Symbol) %>%
  dplyr::slice_head(n = 10) %>%
  mutate(Rank_in_Dataset = row_number()) %>%
  ungroup() %>%
  left_join(org_map, by = c("HGNC_Symbol" = "SYMBOL"))
write.csv(top_per_ds, file.path(csv_dir, "07_top10_genes_per_dataset_HGNC.csv"), row.names = FALSE)

# Plot 02: Top 25 MCODE Hub Genes Barplot
top25 <- head(top100_out, 25)
top25$Label <- paste0(top25$HGNC_Symbol, " (", top25$N_Datasets_Clustered, "/", length(datasets), ")")
p02 <- ggplot(top25, aes(x = reorder(Label, Sum_MCODE_Score), y = Sum_MCODE_Score, fill = N_Datasets_Clustered)) +
  geom_col(width = 0.75) +
  coord_flip() +
  geom_text(aes(label = sprintf("%.1f", Sum_MCODE_Score)), hjust = -0.15, size = 3) +
  scale_fill_gradient(low = "#9ECAE1", high = "#08519C", name = "# Datasets") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
  labs(
    title = paste0(TISSUE_LABEL, " MCODE: Top 25 Genes by Cumulative MCODE Score"),
    subtitle = paste0("Label = HGNC symbol (# datasets clustered out of ", length(datasets), ")"),
    x = NULL, y = "Sum of MCODE Scores Across Datasets"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "02_MCODE_top25_hub_genes_score_and_recurrence.png"), p02, width = 10, height = 7.5, dpi = 300)

# ------------------------------------------------------------------------------
# 4. Clustering Suite (factoextra + cluster + pheatmap) on Top Real Genes
#    Select top 60 genes by Sum_MCODE_Score (all real, non-zero variance)
# ------------------------------------------------------------------------------
n_cluster_genes <- min(60, nrow(mat))
clust_genes <- head(gene_stats$HGNC_Symbol, n_cluster_genes)
X_raw <- mat[clust_genes, , drop = FALSE]
# Drop any zero-variance columns (datasets with identical score across top 60)
col_sd <- apply(X_raw, 2, sd)
X_raw_nz <- X_raw[, col_sd > 0, drop = FALSE]
X_scaled <- scale(X_raw_nz)

# 4a. Elbow plot (WSS) — fviz_nbclust
set.seed(1234)
max_k <- min(8, nrow(X_scaled) - 2)
p_elbow <- fviz_nbclust(X_scaled, kmeans, method = "wss", k.max = max_k) +
  labs(
    title = paste0(TISSUE_LABEL, " MCODE: Elbow Plot (Within-Cluster Sum of Squares)"),
    subtitle = paste0("Top ", n_cluster_genes, " real MCODE genes x ", ncol(X_scaled), " datasets (z-scaled)")
  ) +
  theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "03_elbow_plot_fviz_nbclust_wss.png"), p_elbow, width = 8.5, height = 5.5, dpi = 300)

# 4b. Silhouette optimal-k plot — fviz_nbclust
p_nb_sil <- fviz_nbclust(X_scaled, kmeans, method = "silhouette", k.max = max_k) +
  labs(
    title = paste0(TISSUE_LABEL, " MCODE: Optimal k by Average Silhouette Width"),
    subtitle = paste0("Top ", n_cluster_genes, " real MCODE genes x ", ncol(X_scaled), " datasets (z-scaled)")
  ) +
  theme_bw(base_size = 11) + theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "04_silhouette_optimal_k_fviz_nbclust.png"), p_nb_sil, width = 8.5, height = 5.5, dpi = 300)

# Compute exact WSS & mean silhouette table for k = 2..max_k
k_grid <- 2:max_k
k_metrics <- do.call(rbind, lapply(k_grid, function(k) {
  set.seed(1234)
  km_k <- kmeans(X_scaled, centers = k, nstart = 25)
  sil_k <- silhouette(km_k$cluster, dist(X_scaled))
  data.frame(k = k, Total_WithinSS = km_k$tot.withinss, Mean_Silhouette = mean(sil_k[, 3]))
}))
opt_k <- k_metrics$k[which.max(k_metrics$Mean_Silhouette)]
write.csv(k_metrics, file.path(csv_dir, "05_optimal_k_elbow_and_silhouette_scores.csv"), row.names = FALSE)
cat(sprintf(
  "Optimal k selected by max mean silhouette width: k = %d (mean sil = %.3f)\n",
  opt_k, max(k_metrics$Mean_Silhouette)
))

# Fit final k-means & hierarchical clustering (Ward.D2)
set.seed(1234)
km_res <- kmeans(X_scaled, centers = opt_k, nstart = 25)
hc_res <- hclust(dist(X_scaled), method = "ward.D2")
sil_res <- silhouette(km_res$cluster, dist(X_scaled))

# Save gene cluster assignments + silhouette validation CSV
sil_df <- data.frame(
  HGNC_Symbol      = rownames(X_scaled),
  Kmeans_Cluster   = sil_res[, 1],
  Neighbor_Cluster = sil_res[, 2],
  Silhouette_Width = round(sil_res[, 3], 4),
  Hclust_Cluster   = cutree(hc_res, k = opt_k)[rownames(X_scaled)],
  stringsAsFactors = FALSE
) %>%
  left_join(gene_stats %>% dplyr::select(HGNC_Symbol, GENENAME, N_Datasets_Clustered, Sum_MCODE_Score, Max_MCODE_Score, Top_Dataset),
    by = "HGNC_Symbol"
  ) %>%
  arrange(Kmeans_Cluster, desc(Silhouette_Width))
write.csv(sil_df, file.path(csv_dir, "06_gene_cluster_assignments_and_silhouette.csv"), row.names = FALSE)

# 4c. PCA Cluster Scatter Plot — fviz_cluster
p_pca <- fviz_cluster(km_res,
  data = X_scaled, geom = c("point", "text"), repel = TRUE,
  ellipse.type = "convex", palette = "Set2", ggtheme = theme_bw(base_size = 11),
  labelsize = 7
) +
  labs(
    title = paste0(TISSUE_LABEL, " MCODE: PCA Cluster Scatter Plot (k = ", opt_k, ")"),
    subtitle = paste0("K-means on top ", n_cluster_genes, " real MCODE genes (z-scaled across ", ncol(X_scaled), " datasets)")
  ) +
  theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "05_PCA_cluster_plot_fviz_cluster.png"), p_pca, width = 10.5, height = 8, dpi = 300)

# 4d. Dendrogram — fviz_dend
p_dend <- fviz_dend(hc_res,
  k = opt_k, cex = 0.55, color_labels_by_k = TRUE, rect = TRUE,
  rect_fill = TRUE, rect_border = "Set2", k_colors = brewer.pal(max(3, opt_k), "Set2")[1:opt_k],
  main = paste0(TISSUE_LABEL, " MCODE: Hierarchical Dendrogram (Ward.D2, k = ", opt_k, ")"),
  ylab = "Height (Euclidean distance on z-scaled MCODE scores)"
) +
  theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
ggsave(file.path(plot_dir, "06_dendrogram_fviz_dend.png"), p_dend, width = 13, height = 7, dpi = 300)

# 4e. Clustered Heatmap with Dendrograms & Annotations — pheatmap (Superheat-style)
ann_row <- data.frame(
  Cluster = factor(km_res$cluster[rownames(X_raw)]),
  Datasets = gene_stats$N_Datasets_Clustered[match(rownames(X_raw), gene_stats$HGNC_Symbol)],
  row.names = rownames(X_raw)
)
png(file.path(plot_dir, "07_clustered_heatmap_pheatmap_top60.png"), width = 3400, height = 3800, res = 300)
pheatmap(
  X_raw,
  scale = "row",
  clustering_method = "ward.D2",
  annotation_row = ann_row,
  color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101),
  fontsize_row = 7,
  fontsize_col = 9,
  border_color = NA,
  main = paste0(TISSUE_LABEL, " MCODE: Clustered Heatmap (Top ", n_cluster_genes, " Genes, Row Z-score of MCODE Score)")
)
dev.off()

# 4f. Silhouette Validation Plot — fviz_silhouette
p_sil <- fviz_silhouette(sil_res, palette = "Set2", ggtheme = theme_bw(base_size = 11)) +
  labs(
    title = paste0(TISSUE_LABEL, " MCODE: Silhouette Validation Plot (k = ", opt_k, ")"),
    subtitle = sprintf("Mean silhouette width = %.3f | Low/negative widths flag borderline genes", mean(sil_res[, 3]))
  ) +
  theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 90, size = 5))
ggsave(file.path(plot_dir, "08_silhouette_validation_fviz_silhouette.png"), p_sil, width = 12, height = 6.5, dpi = 300)

# 4g. Dataset-to-Dataset MCODE Profile Correlation Heatmap
if (ncol(X_raw_nz) >= 3) {
  cor_mat <- cor(mat, method = "spearman")
  png(file.path(plot_dir, "09_dataset_level_correlation_heatmap.png"), width = 2400, height = 2100, res = 300)
  pheatmap(
    cor_mat,
    display_numbers = TRUE,
    number_format = "%.2f",
    color = colorRampPalette(c("#FFFFFF", "#9ECAE1", "#08519C"))(100),
    main = paste0(TISSUE_LABEL, " MCODE: Spearman Correlation of Gene Scores Across Datasets")
  )
  dev.off()
}

cat("======================================================================\n")
cat("Completed pooled", TISSUE_LABEL, "MCODE analysis! Now running per-dataset suite...\n")
cat("======================================================================\n")

# ------------------------------------------------------------------------------
# 5. Per-Dataset Detailed MCODE Clustering & Official HGNC API Suite
#    Uses ONLY real MCODE-derived features inside each dataset's CSV:
#      MCODE_Score, Is_Seed, Cluster_Num, Cluster_Size, Cluster_Max_Score,
#      Cluster_Mean_Score, Cluster_Seed_Count, Score_Ratio_to_Cluster_Max
#    Zero synthetic or dummy data.
# ------------------------------------------------------------------------------
hgnc_cache <- new.env(parent = emptyenv())
# Pre-populate cache from pooled top-100 queries
for (i in seq_len(nrow(hgnc_top_df))) {
  hgnc_cache[[hgnc_top_df$HGNC_Symbol[i]]] <- hgnc_top_df[i, , drop = FALSE]
}

fetch_hgnc_cached <- function(sym) {
  if (exists(sym, envir = hgnc_cache, inherits = FALSE)) {
    return(get(sym, envir = hgnc_cache, inherits = FALSE))
  }
  rec <- fetch_hgnc_symbol(sym)
  assign(sym, rec, envir = hgnc_cache)
  rec
}

per_ds_root <- file.path(out_dir, "per_dataset")
dir.create(per_ds_root, recursive = TRUE, showWarnings = FALSE)
per_ds_audit <- list()

for (ds in datasets) {
  cat(sprintf("\n--- Per-dataset MCODE suite: %s ---\n", ds))
  d_sub <- long_df %>% filter(Dataset == ds)
  if (nrow(d_sub) < 4) {
    cat(sprintf("  [SKIP] %s has < 4 clustered nodes (%d).\n", ds, nrow(d_sub)))
    next
  }

  ds_csv  <- file.path(per_ds_root, ds, "csv")
  ds_plot <- file.path(per_ds_root, ds, "plots")
  dir.create(ds_csv,  recursive = TRUE, showWarnings = FALSE)
  dir.create(ds_plot, recursive = TRUE, showWarnings = FALSE)

  # Compute per-MCODE-cluster summary strictly from real node table
  d_sub <- d_sub %>%
    mutate(
      Is_Seed     = as.integer(tolower(Node_Status) == "seed"),
      Cluster_Num = suppressWarnings(as.numeric(gsub("[^0-9]", "", MCODE_Cluster)))
    )
  d_sub$Cluster_Num[is.na(d_sub$Cluster_Num)] <- 0

  cl_summary <- d_sub %>%
    group_by(MCODE_Cluster, Cluster_Num) %>%
    summarise(
      Cluster_Size       = n(),
      Cluster_Seed_Count = sum(Is_Seed),
      Seed_Genes         = paste(unique(HGNC_Symbol[Is_Seed == 1]), collapse = "; "),
      Cluster_Max_Score  = max(MCODE_Score, na.rm = TRUE),
      Cluster_Mean_Score = mean(MCODE_Score, na.rm = TRUE),
      Top_Gene_in_Cluster = HGNC_Symbol[which.max(MCODE_Score)],
      All_Genes_in_Cluster = paste(unique(HGNC_Symbol), collapse = "; "),
      .groups = "drop"
    ) %>%
    arrange(Cluster_Num)
  write.csv(cl_summary, file.path(ds_csv, paste0("05_", ds, "_MCODE_cluster_summary.csv")), row.names = FALSE)

  # Plot 08: All MCODE Clusters (Cluster 1, 2, 3, ... up to top 30) with Top/Seed Gene & Size
  cl_plot_df <- cl_summary %>% arrange(Cluster_Num) %>% dplyr::slice_head(n = 30)
  cl_plot_df$Label <- paste0(
    cl_plot_df$MCODE_Cluster, " | Top: ", cl_plot_df$Top_Gene_in_Cluster,
    ifelse(cl_plot_df$Seed_Genes != "", paste0(" [Seed: ", cl_plot_df$Seed_Genes, "]"), ""),
    " (n=", cl_plot_df$Cluster_Size, ")"
  )
  p_cl <- ggplot(cl_plot_df, aes(x = reorder(Label, -Cluster_Num), y = Cluster_Max_Score, fill = Cluster_Size)) +
    geom_col(width = 0.75) + coord_flip() +
    geom_text(aes(label = sprintf("%.2f", Cluster_Max_Score)), hjust = -0.15, size = 2.6) +
    scale_fill_gradient(low = "#9ECAE1", high = "#08519C", name = "Cluster Size") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(title = paste0(ds, " (", TISSUE_LABEL, "): MCODE Clusters (Total = ", nrow(cl_summary),
                        ifelse(nrow(cl_summary) > 30, ", showing Cluster 1-30", ""), ")"),
         subtitle = "Unclustered nodes excluded; shows highest MCODE score, Seed gene(s), and cluster size",
         x = NULL, y = "Max MCODE Score in Cluster") +
    theme_bw(base_size = 9) + theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(ds_plot, paste0("08_", ds, "_all_MCODE_clusters_top_genes.png")),
         p_cl, width = 12, height = max(5, 0.28 * nrow(cl_plot_df) + 2), dpi = 300)

  # One row per unique HGNC_Symbol (keep highest MCODE_Score row if duplicated)
  net_max <- max(d_sub$MCODE_Score, na.rm = TRUE)
  d_gene <- d_sub %>%
    left_join(cl_summary %>% dplyr::select(MCODE_Cluster, Cluster_Size, Cluster_Seed_Count, Cluster_Max_Score, Cluster_Mean_Score), by = "MCODE_Cluster") %>%
    mutate(
      Score_Ratio_to_Cluster_Max = ifelse(Cluster_Max_Score > 0, MCODE_Score / Cluster_Max_Score, 0),
      Score_Ratio_to_Network_Max = ifelse(net_max > 0, MCODE_Score / net_max, 0)
    ) %>%
    group_by(HGNC_Symbol) %>%
    arrange(desc(MCODE_Score), desc(Is_Seed)) %>%
    dplyr::slice(1) %>%
    ungroup() %>%
    arrange(desc(MCODE_Score), desc(Cluster_Size), HGNC_Symbol) %>%
    left_join(org_map, by = c("HGNC_Symbol" = "SYMBOL"))

  write.csv(d_gene, file.path(ds_csv, paste0("01_", ds, "_MCODE_all_clustered_genes_features_HGNC.csv")), row.names = FALSE)

  # Official HGNC REST API annotation for top 50 genes of this dataset
  top_n_hgnc <- min(50, nrow(d_gene))
  top_syms_ds <- d_gene$HGNC_Symbol[seq_len(top_n_hgnc)]
  hgnc_ds_df  <- bind_rows(lapply(top_syms_ds, fetch_hgnc_cached))
  n_ok_ds     <- sum(!is.na(hgnc_ds_df$hgnc_id))
  top_ds_annot <- d_gene[seq_len(top_n_hgnc), ] %>%
    left_join(hgnc_ds_df, by = "HGNC_Symbol") %>%
    mutate(Rank_in_Dataset = row_number())
  write.csv(top_ds_annot, file.path(ds_csv, paste0("02_", ds, "_top50_MCODE_genes_HGNC_API_annotated.csv")), row.names = FALSE)
  cat(sprintf("  HGNC REST API mapped %d / %d top genes for %s\n", n_ok_ds, top_n_hgnc, ds))

  # Plot 01: Top 20 MCODE genes barplot
  top20_ds <- top_ds_annot[seq_len(min(20, nrow(top_ds_annot))), ]
  top20_ds$Label <- paste0(top20_ds$HGNC_Symbol, " [", top20_ds$MCODE_Cluster, "]")
  p_d1 <- ggplot(top20_ds, aes(x = reorder(Label, MCODE_Score), y = MCODE_Score, fill = Node_Status)) +
    geom_col(width = 0.75) + coord_flip() +
    geom_text(aes(label = sprintf("%.2f", MCODE_Score)), hjust = -0.15, size = 2.8) +
    scale_fill_manual(values = c("Seed" = "#D73027", "Clustered" = "#4575B4", "Unclustered (Excluded)" = "#BDBDBD")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(title = paste0(ds, " (", TISSUE_LABEL, "): Top ", nrow(top20_ds), " MCODE Genes"),
         subtitle = "Real Cytoscape STRING MCODE scores & node status",
         x = NULL, y = "MCODE Score") +
    theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(ds_plot, paste0("01_", ds, "_top20_MCODE_genes_HGNC.png")), p_d1, width = 10, height = 7, dpi = 300)

  # Feature matrix for clustering (top 50 real clustered genes; if all sit in
  # a single cluster with <2 varying features, take top 5 per top 12 clusters)
  feat_cols <- c("MCODE_Score", "Is_Seed", "Cluster_Num", "Cluster_Size",
                 "Cluster_Max_Score", "Cluster_Mean_Score", "Cluster_Seed_Count",
                 "Score_Ratio_to_Cluster_Max", "Score_Ratio_to_Network_Max")
  d_clust <- d_gene[seq_len(min(50, nrow(d_gene))), ]
  X_d_raw <- as.matrix(d_clust[, feat_cols, drop = FALSE])
  rownames(X_d_raw) <- d_clust$HGNC_Symbol
  X_d_raw[is.na(X_d_raw)] <- 0
  nz_cols <- apply(X_d_raw, 2, sd) > 0
  if (sum(nz_cols) < 2) {
    top_cls <- head(cl_summary$MCODE_Cluster, 12)
    d_clust <- d_gene %>%
      filter(MCODE_Cluster %in% top_cls) %>%
      group_by(MCODE_Cluster) %>%
      arrange(desc(MCODE_Score), desc(Is_Seed), HGNC_Symbol) %>%
      dplyr::slice_head(n = 5) %>%
      ungroup() %>%
      arrange(desc(MCODE_Score), desc(Cluster_Size), HGNC_Symbol)
    d_clust <- d_clust[seq_len(min(60, nrow(d_clust))), ]
    X_d_raw <- as.matrix(d_clust[, feat_cols, drop = FALSE])
    rownames(X_d_raw) <- d_clust$HGNC_Symbol
    X_d_raw[is.na(X_d_raw)] <- 0
    nz_cols <- apply(X_d_raw, 2, sd) > 0
  }
  X_d_nz  <- X_d_raw[, nz_cols, drop = FALSE]
  n_uniq_rows <- nrow(unique(X_d_nz))
  if (ncol(X_d_nz) < 2 || n_uniq_rows < 3) {
    cat(sprintf("  [SKIP clustering] %s has < 2 varying features or < 3 unique profiles.\n", ds))
    next
  }
  X_d_sc <- scale(X_d_nz)
  max_k_ds <- min(6, n_uniq_rows - 1)
  k_grid_ds <- 2:max_k_ds

  # Elbow (WSS) & Optimal-k Silhouette (fviz_nbclust)
  set.seed(1234)
  p_d_elbow <- fviz_nbclust(X_d_sc, kmeans, method = "wss", k.max = max_k_ds) +
    labs(title = paste0(ds, " (", TISSUE_LABEL, "): Elbow Plot (WSS)"),
         subtitle = paste0(nrow(X_d_sc), " top MCODE genes x ", ncol(X_d_sc), " real MCODE features")) +
    theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(ds_plot, paste0("02_", ds, "_elbow_fviz_nbclust_wss.png")), p_d_elbow, width = 8, height = 5, dpi = 300)

  p_d_nbsil <- fviz_nbclust(X_d_sc, kmeans, method = "silhouette", k.max = max_k_ds) +
    labs(title = paste0(ds, " (", TISSUE_LABEL, "): Optimal k by Mean Silhouette"),
         subtitle = paste0(nrow(X_d_sc), " top MCODE genes x ", ncol(X_d_sc), " real MCODE features")) +
    theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(ds_plot, paste0("03_", ds, "_silhouette_optimal_k_fviz_nbclust.png")), p_d_nbsil, width = 8, height = 5, dpi = 300)

  km_metrics_ds <- do.call(rbind, lapply(k_grid_ds, function(k) {
    set.seed(1234)
    km_t <- kmeans(X_d_sc, centers = k, nstart = 25)
    sil_t <- silhouette(km_t$cluster, dist(X_d_sc))
    data.frame(k = k, Total_WithinSS = km_t$tot.withinss, Mean_Silhouette = mean(sil_t[, 3]))
  }))
  opt_k_ds <- km_metrics_ds$k[which.max(km_metrics_ds$Mean_Silhouette)]
  write.csv(km_metrics_ds, file.path(ds_csv, paste0("03_", ds, "_optimal_k_elbow_and_silhouette.csv")), row.names = FALSE)

  # Final k-means & Ward.D2 hierarchical clustering
  set.seed(1234)
  km_ds  <- kmeans(X_d_sc, centers = opt_k_ds, nstart = 25)
  hc_ds  <- hclust(dist(X_d_sc), method = "ward.D2")
  sil_ds <- silhouette(km_ds$cluster, dist(X_d_sc))

  sil_ds_df <- data.frame(
    HGNC_Symbol      = rownames(X_d_sc),
    Kmeans_Cluster   = sil_ds[, 1],
    Neighbor_Cluster = sil_ds[, 2],
    Silhouette_Width = round(sil_ds[, 3], 4),
    Hclust_Cluster   = cutree(hc_ds, k = opt_k_ds)[rownames(X_d_sc)],
    stringsAsFactors = FALSE
  ) %>%
    left_join(d_clust %>% dplyr::select(HGNC_Symbol, GENENAME, MCODE_Cluster, Node_Status, MCODE_Score, Cluster_Size),
              by = "HGNC_Symbol") %>%
    arrange(Kmeans_Cluster, desc(Silhouette_Width))
  write.csv(sil_ds_df, file.path(ds_csv, paste0("04_", ds, "_gene_cluster_assignments_and_silhouette.csv")), row.names = FALSE)

  # PCA Cluster Plot (fviz_cluster)
  p_d_pca <- fviz_cluster(km_ds, data = X_d_sc, geom = c("point", "text"), repel = TRUE,
                          ellipse.type = "convex", palette = "Set2", ggtheme = theme_bw(base_size = 10),
                          labelsize = 7) +
    labs(title = paste0(ds, " (", TISSUE_LABEL, "): PCA Cluster Plot (k = ", opt_k_ds, ")"),
         subtitle = paste0("K-means on ", nrow(X_d_sc), " top real MCODE genes & ", ncol(X_d_sc), " MCODE features")) +
    theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(ds_plot, paste0("04_", ds, "_PCA_cluster_fviz_cluster.png")), p_d_pca, width = 10, height = 7.5, dpi = 300)

  # Dendrogram (fviz_dend)
  pal_ds <- brewer.pal(max(3, opt_k_ds), "Set2")[1:opt_k_ds]
  p_d_dend <- fviz_dend(hc_ds, k = opt_k_ds, cex = 0.55, color_labels_by_k = TRUE, rect = TRUE,
                        rect_fill = TRUE, k_colors = pal_ds,
                        main = paste0(ds, " (", TISSUE_LABEL, "): Hierarchical Dendrogram (Ward.D2, k = ", opt_k_ds, ")"),
                        ylab = "Height (Euclidean distance on z-scaled MCODE features)") +
    theme_bw(base_size = 10) + theme(plot.title = element_text(face = "bold"))
  ggsave(file.path(ds_plot, paste0("05_", ds, "_dendrogram_fviz_dend.png")), p_d_dend, width = 12.5, height = 6.8, dpi = 300)

  # Clustered Heatmap (pheatmap)
  ann_row_ds <- data.frame(
    Kmeans_Cluster = factor(km_ds$cluster[rownames(X_d_nz)]),
    Node_Status    = d_clust$Node_Status[match(rownames(X_d_nz), d_clust$HGNC_Symbol)],
    row.names      = rownames(X_d_nz)
  )
  png(file.path(ds_plot, paste0("06_", ds, "_clustered_heatmap_pheatmap.png")), width = 3200, height = 3400, res = 300)
  pheatmap(
    X_d_nz,
    scale = "column",
    clustering_method = "ward.D2",
    annotation_row = ann_row_ds,
    color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101),
    fontsize_row = 7,
    fontsize_col = 9,
    border_color = NA,
    main = paste0(ds, " (", TISSUE_LABEL, "): Clustered Heatmap (Column Z-score of Real MCODE Features)")
  )
  dev.off()

  # Silhouette Validation Plot (fviz_silhouette)
  p_d_sil <- fviz_silhouette(sil_ds, palette = "Set2", ggtheme = theme_bw(base_size = 10)) +
    labs(title = paste0(ds, " (", TISSUE_LABEL, "): Silhouette Plot (k = ", opt_k_ds, ")"),
         subtitle = sprintf("Mean silhouette width = %.3f | Real MCODE features only", mean(sil_ds[, 3]))) +
    theme(plot.title = element_text(face = "bold"), axis.text.x = element_text(angle = 90, size = 5))
  ggsave(file.path(ds_plot, paste0("07_", ds, "_silhouette_validation_fviz_silhouette.png")), p_d_sil, width = 11.5, height = 6, dpi = 300)

  per_ds_audit[[ds]] <- data.frame(
    Dataset = ds, Tissue = TISSUE_LABEL,
    Unique_Clustered_Genes = nrow(d_gene),
    Top_Genes_HGNC_API_Queried = top_n_hgnc,
    Top_Genes_HGNC_API_Matched = n_ok_ds,
    Genes_Clustered_Plotted = nrow(X_d_sc),
    Features_Used = ncol(X_d_sc),
    Optimal_k = opt_k_ds,
    Mean_Silhouette = round(mean(sil_ds[, 3]), 4),
    Top_Gene = d_gene$HGNC_Symbol[1],
    Top_Gene_Score = d_gene$MCODE_Score[1],
    stringsAsFactors = FALSE
  )
}

if (length(per_ds_audit) > 0) {
  audit_per_ds_df <- bind_rows(per_ds_audit)
  write.csv(audit_per_ds_df, file.path(per_ds_root, "00_per_dataset_clustering_summary.csv"), row.names = FALSE)
  print(audit_per_ds_df)
}

cat("======================================================================\n")
cat("Completed", TISSUE_LABEL, "pooled + per-dataset MCODE analysis!\n")
cat("Outputs saved to:", out_dir, "\n")
cat("======================================================================\n")
