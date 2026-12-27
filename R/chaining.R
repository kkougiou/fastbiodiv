##============================================================================##
## 1. Diagnose occupied-site imbalance independently of area ----
##============================================================================##

.fb_partition_summary <- function(labels, k, area) {
  sizes <- tabulate(labels, nbins = k)
  n <- sum(as.double(sizes))
  share <- max(sizes) / n
  gini <- sum((2 * seq_len(k) - k - 1) * sort(sizes)) / (k * n)
  group_area <- vapply(seq_len(k), function(i) sum(area[labels == i]), numeric(1))
  list(n = n, sizes = sizes, area_km2 = group_area, max_cluster_share = share,
       gini = gini, share_flag = share > .80, gini_flag = gini > .75,
       flagged = share > .80 || gini > .75)
}

##============================================================================##
## 2. Compare the same dissimilarities, sites and cut without selecting a winner ----
##============================================================================##

.fb_chaining <- function(sl, occupied, sites, distance, k, sampled, assigned, method, threads) {
  expand <- length(occupied) > length(sites)
  assignment <- if (expand) "species-frequency prototype" else "direct clustering"
  sample_summary <- function(labels) .fb_partition_summary(labels, k, sl$cell_area_km2[sites])
  final_summary <- function(labels) .fb_partition_summary(labels, k, sl$cell_area_km2[occupied])
  original <- sample_summary(sampled)
  final <- final_summary(assigned[occupied])
  flagged <- original$flagged || final$flagged
  report <- list(flagged = flagged, selected = method, k = k, sites = sites,
                 assignment = assignment, sample = original, final = final, comparisons = list())
  if (!flagged) return(report)

  compare <- function(linkage) {
    candidate <- list(available = FALSE, k = k, assignment = assignment)
    if (linkage == "ward.D2") {
      candidate$limitation <- paste("Ward.D2 assumes Euclidean distances.",
                                    "For non-Euclidean dissimilarities its variance interpretation fails.")
    }
    tryCatch({
      if (linkage == "pam") {
        if (k < 2 || k >= length(sites)) stop("PAM comparison requires 2 <= k < sample size.")
        if (!requireNamespace("cluster", quietly = TRUE)) stop("Package cluster unavailable.")
        labels <- as.integer(cluster::pam(distance, k, diss = TRUE, cluster.only = TRUE))
      } else {
        tree <- stats::hclust(distance, method = linkage)
        labels <- as.integer(stats::cutree(tree, k))
        cophenetic <- stats::cophenetic(tree)
        if (stats::sd(distance) > 0 && stats::sd(cophenetic) > 0) {
          candidate$cophenetic <- stats::cor(distance, cophenetic)
        } else {
          candidate$cophenetic <- NA_real_
          candidate$cophenetic_reason <- "Constant dissimilarity or cophenetic distance."
        }
      }
      candidate$mean_silhouette <- NA_real_
      if (k < 2 || k >= length(sites)) {
        candidate$silhouette_reason <- "Silhouette requires 2 <= k < sample size."
      } else if (!requireNamespace("cluster", quietly = TRUE)) {
        candidate$silhouette_reason <- "Package cluster unavailable."
      } else {
        candidate$mean_silhouette <- mean(cluster::silhouette(labels, distance)[, "sil_width"])
      }
      full <- if (expand) {
        bioregions_assign_proto_cpp(
          sl$bits_raw, as.numeric(sl$n_valid_cells), sl$n_species, as.integer(occupied),
          as.integer(sites), labels, as.integer(k), TRUE, as.integer(threads)
        )$cluster[occupied]
      } else labels
      candidate$sample <- sample_summary(labels)
      candidate$final <- final_summary(full)
      candidate$available <- TRUE
      candidate
    }, error = function(e) {
      candidate$reason <- conditionMessage(e)
      candidate
    })
  }
  methods <- c("average", "complete", "ward.D2", "pam")
  report$comparisons <- stats::setNames(lapply(methods, compare), methods)
  report
}
