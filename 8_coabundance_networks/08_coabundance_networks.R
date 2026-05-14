# =============================================================================
# Module 8: Co-abundance Network Analysis
# Spearman correlations per epidemiological stage (separately for IBD / Control)
# Threshold: |r| >= 0.4 and BH-adjusted p < 0.05
# Network metrics: degree, betweenness, hub taxa per stage
# Input  : 3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv
#           3_batch_effect_correction/output/metadata_with_batch.csv
# Output : 8_coabundance_networks/output/
# Run    : Rscript 8_coabundance_networks/08_coabundance_networks.R
# Install: install.packages("igraph")
# =============================================================================

tryCatch(
  { root_dir <- dirname(dirname(rstudioapi::getSourceEditorContext()$path)) },
  error = function(e) { root_dir <<- getwd() }
)
if (!file.exists("2_metadata_common.csv")) root_dir <- dirname(getwd())
setwd(root_dir)

for (p in c("tidyverse", "igraph")) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p, repos = "https://cloud.r-project.org")
}
library(tidyverse)
library(igraph)

out_dir <- "8_coabundance_networks/output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Stage colors for network node borders
COL_STAGE <- c("1" = "#2c7bb6", "2" = "#fdae61", "3" = "#d7191c")

# -----------------------------------------------------------------------------
# 1. Load data
# -----------------------------------------------------------------------------
clr_path <- "3_batch_effect_correction/output/CLR_corrected_sample_by_species.csv"
if (!file.exists(clr_path)) stop("Run module 3 first.")
clr_df  <- read_csv(clr_path, show_col_types = FALSE)
clr_mat <- as.matrix(clr_df[, -1])
rownames(clr_mat) <- clr_df$sample_id

meta <- read_csv("3_batch_effect_correction/output/metadata_with_batch.csv",
  show_col_types = FALSE) %>%
  filter(sample_id %in% rownames(clr_mat), !is.na(stage))
clr_mat <- clr_mat[meta$sample_id, ]

# -----------------------------------------------------------------------------
# 2. Prevalence filter: keep species present in >= 20% of samples in any stage
# -----------------------------------------------------------------------------
filter_prevalent <- function(mat, min_prev = 0.20) {
  min_val <- min(mat, na.rm = TRUE) + 0.01
  prev    <- colMeans(mat > min_val)
  mat[, prev >= min_prev, drop = FALSE]
}

# -----------------------------------------------------------------------------
# 3. Build co-abundance network for one group
# -----------------------------------------------------------------------------
build_network <- function(mat, label, r_thresh = 0.99, q_thresh = 0.01) {
  mat_filt <- filter_prevalent(mat)
  n_sp <- ncol(mat_filt)
  if (n_sp < 5) {
    warning("Too few species for network in: ", label, " (n=", n_sp, ")")
    return(NULL)
  }
  message("  Building network for '", label, "': ", nrow(mat_filt),
          " samples × ", n_sp, " species")

  # Spearman correlation matrix
  cor_mat <- cor(mat_filt, method = "spearman", use = "pairwise.complete.obs")

  # p-values (two-tailed, Spearman)
  n  <- nrow(mat_filt)
  t_stat <- cor_mat * sqrt((n - 2) / (1 - cor_mat^2))
  p_mat  <- 2 * pt(-abs(t_stat), df = n - 2)
  diag(p_mat) <- 1

  # BH correction on upper triangle
  ut_idx  <- which(upper.tri(p_mat))
  p_adj   <- p.adjust(p_mat[ut_idx], method = "BH")
  p_adj_mat <- matrix(1, nrow = n_sp, ncol = n_sp)
  p_adj_mat[ut_idx]        <- p_adj
  p_adj_mat[lower.tri(p_adj_mat)] <- t(p_adj_mat)[lower.tri(p_adj_mat)]

  # Edge list: significant correlations above threshold
  edge_mask <- abs(cor_mat) >= r_thresh & p_adj_mat < q_thresh
  diag(edge_mask) <- FALSE

  sp_names <- colnames(mat_filt)
  edges <- which(edge_mask & upper.tri(edge_mask), arr.ind = TRUE)
  if (nrow(edges) == 0) {
    message("  No significant edges for: ", label)
    return(NULL)
  }
  edge_df <- tibble(
    from      = sp_names[edges[, 1]],
    to        = sp_names[edges[, 2]],
    r         = cor_mat[edges],
    q_value   = p_adj_mat[edges],
    direction = if_else(r > 0, "positive", "negative")
  )

  # Build igraph object
  g <- graph_from_data_frame(edge_df, directed = FALSE, vertices = sp_names)
  E(g)$weight    <- abs(edge_df$r)
  E(g)$direction <- edge_df$direction

  # Node metrics
  V(g)$degree      <- degree(g)
  V(g)$betweenness <- betweenness(g, normalized = TRUE)
  V(g)$hub_score   <- hub_score(g)$vector

  list(graph = g, edges = edge_df, label = label)
}

# -----------------------------------------------------------------------------
# 4. Run networks per stage × IBD/Control
# -----------------------------------------------------------------------------
all_hubs <- list()

for (st in sort(unique(meta$stage))) {
  for (grp in c("IBD", "Control")) {
    samp_sub <- meta %>% filter(stage == st, IBDControl == grp) %>% pull(sample_id)
    if (length(samp_sub) < 10) next

    mat_sub <- clr_mat[samp_sub, ]
    lbl     <- paste0("Stage", st, "_", grp)
    net     <- build_network(mat_sub, label = lbl)
    if (is.null(net)) next

    # Save edge list
    write_csv(net$edges, file.path(out_dir, paste0(lbl, "_edge_list.csv")))

    # Node metrics table
    node_df <- tibble(
      species     = V(net$graph)$name,
      degree      = V(net$graph)$degree,
      betweenness = V(net$graph)$betweenness,
      hub_score   = V(net$graph)$hub_score,
      group       = grp,
      stage       = st
    ) %>% arrange(desc(hub_score))
    write_csv(node_df, file.path(out_dir, paste0(lbl, "_node_metrics.csv")))

    # Top hub species
    all_hubs[[lbl]] <- node_df %>% slice_max(hub_score, n = 10) %>%
      mutate(network = lbl)

    # Hub-only network plot: induce subgraph on top-5% hub-score nodes
    hub_thresh  <- quantile(V(net$graph)$hub_score, 0.95)
    hub_nodes   <- V(net$graph)$name[
      V(net$graph)$hub_score >= hub_thresh & V(net$graph)$degree > 0
    ]

    if (length(hub_nodes) >= 3) {
      hub_g  <- induced_subgraph(net$graph, vids = hub_nodes)

      # Node size ∝ normalised betweenness centrality
      btwn_h <- betweenness(hub_g, normalized = TRUE)
      btwn_h <- btwn_h / max(btwn_h + 1e-9)
      v_sz   <- 10 + 28 * btwn_h

      # Edge colour by correlation direction; width ∝ |r|
      e_col_h <- ifelse(E(hub_g)$direction == "positive",
                        adjustcolor("#E64B35", 0.55),
                        adjustcolor("#4DBBD5", 0.55))
      e_wid_h <- 0.8 + 3.5 * E(hub_g)$weight

      # Abbreviated "Genus\nspecies" labels
      v_lbl_h <- sapply(V(hub_g)$name, function(x) {
        p <- strsplit(x, "_")[[1]]
        paste(p[1:min(2, length(p))], collapse = "\n")
      })

      set.seed(42)
      lay_h <- if (vcount(hub_g) <= 15) layout_with_kk(hub_g)
               else layout_with_fr(hub_g, niter = 800)

      png(file.path(out_dir, paste0(lbl, "_hub_network.png")),
          width = 1600, height = 1400, res = 150, bg = "white")
      par(mar = c(2, 2, 4, 2), bg = "white")

      plot(hub_g,
           layout             = lay_h,
           vertex.size        = v_sz,
           vertex.color       = adjustcolor(COL_STAGE[as.character(st)], 0.82),
           vertex.frame.color = "#222222",
           vertex.frame.width = 1.8,
           vertex.label       = v_lbl_h,
           vertex.label.cex   = 0.52,
           vertex.label.color = "black",
           vertex.label.family = "sans",
           edge.color         = e_col_h,
           edge.width         = e_wid_h,
           edge.curved        = 0.25,
           main               = paste0("Hub co-abundance network: ", lbl, "\n",
                                       vcount(hub_g), " hubs  |  ",
                                       ecount(hub_g), " edges  |  top-5% hub score")
      )
      legend("bottomleft", bty = "n", cex = 0.8,
             legend = c("Positive co-abundance", "Negative co-abundance"),
             lty = 1, lwd = 2.5,
             col = c(adjustcolor("#E64B35", 0.7), adjustcolor("#4DBBD5", 0.7)))

      dev.off()
      message("  Saved hub network: ", lbl,
              " (", vcount(hub_g), " hubs, ", ecount(hub_g), " edges)")
    } else {
      message("  Too few hubs (n=", length(hub_nodes), ") to plot for: ", lbl)
    }
  }
}

# Combined hub species table across all networks
if (length(all_hubs) > 0) {
  hub_combined <- bind_rows(all_hubs)
  write_csv(hub_combined, file.path(out_dir, "hub_species_all_networks.csv"))
}

message("Module 8 done. Outputs in ", out_dir)
