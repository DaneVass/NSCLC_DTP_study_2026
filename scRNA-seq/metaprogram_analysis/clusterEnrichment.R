## assess enrichment of clone groups per cluster
plotClusterEnrichment <- function (sc.obj = NULL, group = "barcode", factor = NULL, clusters = "seurat_clusters",
                                   threshold = 0.01, order = TRUE, plot = TRUE)
{
  if (is.null(sc.obj)) {
    stop("Please supply a Seurat or SingleCellExperiment object")
  }
  if (class(sc.obj)[1] == "Seurat") {
    meta <- sc.obj@meta.data
    type <- "Seurat"
  } else {
    if (class(sc.obj)[1] == "SingleCellExperiment") {
      meta <- as.data.frame(sc.obj@colData)
      type <- "SingleCellExperiment"
    }
    else {
      stop("Single cell object must be supplied in Seurat or SingleCellExperiment format")
    }
  }
  if (!group %in% colnames(meta)) {
    stop("Group variable is not column in metadata")
  }
  if (!factor %in% meta[[group]]) {
    stop("Factor is not present in group column")
  }
  if (!clusters %in% colnames(meta)) {
    stop("Clusters variable is not column in metadata")
  }
  if (length(factor) > 1) {
    stop("Can only test one factor at a time")
  }
  total.cells <- ncol(sc.obj)
  factor.rows <- which(meta[, group, drop = TRUE] == as.character(factor))
  test.cells <- rownames(meta[factor.rows, ])
  test.cells.total <- length(test.cells)
  clusters_levels <- levels(meta[, clusters])
  low.n <- which(data.frame(table(meta[, clusters]))$Freq ==
                   0)
  labels <- data.frame(table(meta[, clusters]))$Var1[low.n]
  message(paste("The following ident levels had no observations and were removed:",
                as.character(labels)))
  #clusters_levels <- clusters_levels[-low.n]
  cluster.hyper.tests <- lapply(clusters_levels, function(x) {
    cluster.all.rows <- which(meta[, clusters, drop = TRUE] ==
                                as.character(x))
    cluster.total.cells <- nrow(meta[cluster.all.rows, ])
    cluster.test.rows <- which(meta[cluster.all.rows, group,
                                    drop = TRUE] == as.character(factor))
    cluster.test.cells <- nrow(meta[cluster.test.rows, ])
    message("---")
    message(paste("cluster", x, sep = "_"))
    message(paste("all cells:", total.cells, sep = " "))
    message(paste("all", as.character(factor), "cells:",
                  test.cells.total, sep = " "))
    message(paste("universe:", total.cells - test.cells.total,
                  sep = " "))
    message(paste("cluster total cells:", cluster.total.cells,
                  sep = " "))
    message(paste("cluster", as.character(factor), "cells:",
                  cluster.test.cells, sep = " "))
    p <- stats::phyper(cluster.test.cells, test.cells.total,
                       total.cells - test.cells.total, cluster.total.cells,
                       lower.tail = F, log.p = FALSE)
    print(paste("Hypergeometric test p-value:", p, sep = " "))
    return(p)
  })
  names(cluster.hyper.tests) <- paste("cluster", clusters_levels,
                                      sep = "_")
  plot.dat <- data.frame(unlist(cluster.hyper.tests), row.names = names(cluster.hyper.tests),
                         neglog10pval = -log10(unlist(cluster.hyper.tests)), enriched = ifelse(unlist(cluster.hyper.tests) <
                                                                                                 threshold, "YES", "NO"))
  if (order) {
    plot.dat <- dplyr::mutate(plot.dat, cluster = factor(rownames(plot.dat),
                                                         levels = rownames(plot.dat[order(plot.dat$neglog10pval,
                                                                                          decreasing = F), ])))
  } else {
    plot.dat <- dplyr::mutate(plot.dat, cluster = factor(rownames(plot.dat)))
  }
  if (plot) {
    p <- ggplot2::ggplot(plot.dat, ggplot2::aes(y = .data$cluster,
                                                x = .data$neglog10pval, fill = .data$enriched)) +
      ggplot2::geom_bar(stat = "identity") + ggplot2::geom_vline(xintercept = -log10(threshold)) +
      ggplot2::scale_x_continuous(trans = "log1p") + ggplot2::theme_bw() +
      ggplot2::theme(legend.position = "none") + ggplot2::scale_fill_manual(values = c("blue2",
                                                                                       "red2")) + ggplot2::ggtitle(paste("Hypergeometric test for",
                                                                                                                         as.character(factor), "enrichment per cluster"))
    return(p)
  } else {
    return(plot.dat)
  }
}


plot_enrichment_heatmap <- function(enrich_tbl,
                                    value_col = "log2_enrichment",
                                    sig_col = "padj",
                                    sig_breaks = c(0.05, 0.01, 0.001),
                                    clamp = 3) {

  stopifnot(all(c("metaprogram","condition", value_col, sig_col) %in% colnames(enrich_tbl)))

  df <- enrich_tbl %>%
    mutate(
      # value to plot
      value = .data[[value_col]],
      value = pmax(pmin(value, clamp), -clamp),  # clamp to keep colors readable

      # significance stars
      sig = .data[[sig_col]],
      stars = dplyr::case_when(
        is.na(sig) ~ "",
        sig < sig_breaks[3] ~ "***",
        sig < sig_breaks[2] ~ "**",
        sig < sig_breaks[1] ~ "*",
        TRUE ~ ""
      ),

      # nicer ordering (optional)
      metaprogram = as.factor(metaprogram),
      condition   = as.factor(condition)
    )

#  mat <- df %>%
#    select(metaprogram, condition, value) %>%
#    pivot_wider(names_from = condition, values_from = value) %>%
#    column_to_rownames("metaprogram") %>%
#    as.matrix()

#  mat[is.na(mat)] <- 0
#  mat_scaled <- scale(mat)
#  # Distance + clustering
#  hc <- hclust(dist(mat_scaled), method = "ward.D2")

  # Extract order
#  mp_order <- rownames(mat_scaled)[hc$order]
  df$metaprogram <- factor(df$metaprogram)#, levels = mp_order)
  ggplot(df, aes(x = condition, y = metaprogram, fill = value)) +
    geom_tile(color = "grey90", linewidth = 0.3) +
    geom_text(aes(label = stars), size = 4) +
    scale_fill_gradient2(
      high = "purple",
      mid = "orange",
      low = "white",
      name = "log2 enrich",
      midpoint = 0,
      na.value = "white",
      limits = c(-clamp, clamp)
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(angle = 45, hjust = 1),
      axis.title = element_blank(),
      legend.position = "bottom"
    )

}

run_phyper_module_enrichment <- function(scores, cond, top_quantile = 0.80) {
  stopifnot(length(cond) == nrow(scores))

  cond <- as.factor(cond)
  mp_names <- colnames(scores)

  N <- nrow(scores)

  res <- lapply(mp_names, function(mp) {
    x <- scores[, mp]

    # define high-scoring cells for this metaprogram
    cutoff <- stats::quantile(x, probs = top_quantile, na.rm = TRUE)
    high <- x >= cutoff
    K <- sum(high, na.rm = TRUE)

    # per condition: n, k, p
    out <- lapply(levels(cond), function(cc) {
      in_cc <- cond == cc
      n <- sum(in_cc)
      k <- sum(high & in_cc, na.rm = TRUE)

      p <- stats::phyper(q = k - 1, m = K, n = N - K, k = n, lower.tail = FALSE)

      data.frame(
        metaprogram = mp,
        condition   = cc,
        N = N,
        K_high = K,
        n_cond = n,
        k_overlap = k,
        p_value = p,
        log2_enrichment = log2((k / n) / (K / N)) # effect size (can be Inf if k=0)
      )
    })

    do.call(rbind, out)
  })

  res <- do.call(rbind, res)

  # Multiple testing correction across all MP x condition tests
  res$padj <- p.adjust(res$p_value, method = "BH")

  # clean up log2_enrichment for k=0 etc.
  res$log2_enrichment[!is.finite(res$log2_enrichment)] <- NA_real_

  res
}
