# CARD deconvolution functions

library(Seurat)
library(CARD)

annotate_CARD_components <- function(CARD_obj, topK = 50) {
  geneByClusterMatrix <- CARD_obj@estimated_refMatrix
  markerList <- CARD_obj@markerList
  cluster_ID <- colnames(CARD_obj@Proportion_CARD)
  colnames(geneByClusterMatrix) <- cluster_ID 
  gene_names <- rownames(geneByClusterMatrix)
  cell_types <- names(markerList)

  markerList <- lapply(markerList, function(g) toupper(as.character(g)))
  gene_names <- toupper(gene_names)
  N <- length(gene_names)

  scores <- matrix(0, nrow = length(cluster_ID), ncol = length(cell_types),
                   dimnames = list(cluster_ID, cell_types))
  pvals  <- matrix(1, nrow = length(cluster_ID), ncol = length(cell_types),
                  dimnames = list(cluster_ID, cell_types))

  n_types <- length(markerList)
  gene_freq <- table(unlist(markerList))
  idf <- log(n_types / gene_freq)

  for (i in seq_along(cluster_ID)) {
    loadings <- geneByClusterMatrix[, i]
    names(loadings) <- gene_names

    lmin <- min(loadings)
    lmax <- max(loadings)
    if (lmax > lmin) {
      loadings <- (loadings - lmin) / (lmax - lmin)
    } else {
      loadings[] <- 1
    }
    
    top_genes <- gene_names[order(loadings, decreasing = TRUE)[seq_len(min(topK, length(loadings)))]]
    for (j in seq_along(cell_types)) {
      shared <- intersect(gene_names, markerList[[j]])
      if (length(shared) > 0) {
        scores[i, j] <- sum(loadings[shared] * idf[shared])
      }

      k <- length(intersect(top_genes, shared))
      K <- length(shared)
      n <- length(top_genes)
      pvals[i, j] <- phyper(k - 1, K, N - K, n, lower.tail = FALSE)
    }
  }

  adjusted_pvals <- matrix(p.adjust(as.vector(pvals), method = "BH"),
                           nrow = nrow(pvals), dimnames = dimnames(pvals))

  labels <- setNames(character(length(cluster_ID)), cluster_ID)
  label_pvals <- setNames(numeric(length(cluster_ID)), cluster_ID)

  for (k in cluster_ID) {
    best_idx <- which.max(scores[k, ])
    labels[k] <- cell_types[best_idx]
    label_pvals[k] <- adjusted_pvals[k, best_idx]
  }

  list(labels = labels, pvalues = label_pvals, score_matrix = scores, pval_matrix = adjusted_pvals)

}

annotate_beta_topics_by_markers <- function(W, markerList, topK = 100) {
  cluster_ID <- colnames(W)
  if (is.null(cluster_ID)) cluster_ID <- paste0("CT", seq_len(ncol(W)))
  colnames(W) <- cluster_ID
  gene_names <- rownames(W)
  cell_types <- names(markerList)


  markerList <- lapply(markerList, function(g) toupper(as.character(g)))
  gene_names <- toupper(gene_names)

  scores <- matrix(0, nrow = length(cluster_ID), ncol = length(cell_types),
                   dimnames = list(as.character(cluster_ID), cell_types))

  for (i in seq_along(cluster_ID)) {
    loadings <- W[, i]
    ntop <- min(topK, length(loadings))
    top_genes <- gene_names[order(loadings, decreasing = TRUE)[seq_len(ntop)]]
    for (j in seq_along(cell_types)) {
      scores[i, j] <- length(intersect(top_genes, markerList[[j]]))
    }
  }


  seen_clusters <- setNames(character(length(cluster_ID)), cluster_ID)

  for (k in cluster_ID) {
    best <- cell_types[which.max(scores[k, ])]
    seen_clusters[k] <- best
  }

  seen_clusters
}

# CARD deconvolution
#* @post /run_CARD
#* @serializer unboxedJSON
function(req, res) {

  body <- jsonlite::fromJSON(req$postBody, simplifyVector = TRUE)
  h5Format <- body$format

  job_id <- body$job_id
  min_count_gene <- body$min_count_gene
  min_count_spot <- body$min_count_spot
  max_spots <- body$max_spots
  xy_barcodes <- body$read_barcodes
  h5File <- body$h5_path
  mtxFile <- body$mtx_path
  genesFile <- body$genes_path
  barcodesFile <- body$barcodes_path
  coords_path <- body$coords_path
  topK <- body$topK

  if (grepl("\\.csv$", body$markerList, ignore.case = TRUE)) {
    csv_df <- read.csv(body$markerList, stringsAsFactors = FALSE, header = TRUE)
    markerReference <- split(csv_df[[2]], csv_df[[1]])
  } else if (grepl("\\.rds$", body$markerList, ignore.case = TRUE)) {
    markerReference <- readRDS(body$markerList)
  } else {
    marker_env <- new.env()
    load(body$markerList, envir = marker_env)
    markerReference <- marker_env$markerList
  }


  min_markers <- as.integer(body$min_markers %||% 3)
  markerList_filtered <- markerReference[sapply(markerReference, length) >= min_markers]

  if (h5Format == "10x_h5") {
    count_matrix <- Seurat::Read10X_h5(h5File)
  } else if (h5Format == "mtx") {
    count_matrix <- Seurat::ReadMtx(
      mtx      = mtxFile,
      features = genesFile,
      cells    = barcodesFile
    )
  }

  coords_df <- read.csv(coords_path, stringsAsFactors = FALSE)
  count_matrix <- count_matrix[, intersect(colnames(count_matrix), xy_barcodes)]

  xy_df <- coords_df
  if (!"x" %in% names(xy_df)) {
    xy_df$x <- xy_df$imagecol
  }
  if (!"y" %in% names(xy_df)) {
    xy_df$y <- xy_df$imagerow
  }

  rownames(xy_df) <- xy_df$barcode
  xy_df <- xy_df[colnames(count_matrix), c("x", "y"), drop = FALSE]

  CARD_obj <- CARD::createCARDfreeObject(
    markerList = markerList_filtered,
    spatial_count = count_matrix, 
    spatial_location = xy_df,
    minCountGene = min_count_gene, 
    minCountSpot = min_count_spot)
  CARD_obj <- CARD_refFree(CARD_obj)
  results <- CARD_obj@Proportion_CARD

  xy_df_results <- xy_df[rownames(results), , drop = FALSE]
  xy_matrix <- as.matrix(xy_df_results)

  
   # drops the index/row names
  x <- as.numeric(xy_matrix[, "x"])
  y <- as.numeric(xy_matrix[, "y"])
  theta <- as.matrix(results)
  barcodes <- rownames(results)
  annotations <- annotate_CARD_components(CARD_obj, topK = topK)
  topicTypes_annotated <- as.character(annotations$labels[colnames(results)])
  topicTypes <- as.list(unname(topicTypes_annotated))
  topicPvalues <- as.list(unname(annotations$pvalues[colnames(results)]))
  scores_mat <- annotations$score_matrix

  # Export latent component genes to CSV
  geneByComponent <- CARD_obj@estimated_refMatrix
  gene_export_path <- file.path(dirname(coords_path), "latent_component_genes.csv")
  write.csv(geneByComponent, gene_export_path)

  # For each latent component, build a list of all cell types ranked by similarity score
  pval_mat <- annotations$pval_matrix
  componentRankings <- lapply(colnames(results), function(comp) {
    score <- scores_mat[comp, ]
    pv <- pval_mat[comp, ]
    ordering <- order(score, decreasing = TRUE)
    list(
      cell_types = as.list(names(score)[ordering]),
      scores = as.list(unname(round(score[ordering], 4))),
      pvalues = as.list(unname(signif(pv[ordering], 4)))
    )
  })

  list(
    status = "success",
    job_id = body$job_id,
    x = as.list(x),
    y = as.list(y),
    theta = theta,
    barcodes = as.list(barcodes),
    topicTypes = topicTypes,
    topicPvalues = topicPvalues,
    componentRankings = componentRankings,
    geneExpressionPath = gene_export_path
  )

}
