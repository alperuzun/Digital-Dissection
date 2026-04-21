# Load required libraries (keep minimal — extra packages slow Docker builds)
library(Seurat)
library(plumber)
library(jsonlite)
library(hdf5r)
library(Matrix)
library(CARD)

# Helper functions

# Clustering functions
create_seurat_from_files <- function(counts, coords) {
  obj <- Seurat::CreateSeuratObject(counts = counts, assay = "Spatial")
  coords <- coords[coords$barcode %in% colnames(obj), ]
  rownames(coords) <- coords$barcode
  cents <- SeuratObject::CreateCentroids(coords[, c("x", "y")], nsides = Inf)
  fov <- SeuratObject::CreateFOV(list(centroids = cents), assay = "Spatial")
  obj[["slice1"]] <- fov
  obj
}

# Run clustering, create sketch object, project data
run_seurat_sketch_clustering <- function(seurat_object, ncells, resolution, cluster_method) {

  seurat_object <- NormalizeData(seurat_object, assay = "Spatial")
  seurat_object <- FindVariableFeatures(seurat_object)
  seurat_object <- ScaleData(seurat_object)

  # Step 3: Sketch data
  seurat_object <- SketchData(object = seurat_object, ncells = ncells,
                          method = "LeverageScore", sketched.assay = "sketch")

  # Step 4: Cluster sketch
  DefaultAssay(seurat_object) <- "sketch"
  seurat_object <- FindVariableFeatures(seurat_object)
  seurat_object <- ScaleData(seurat_object)
  seurat_object <- RunPCA(seurat_object, assay = "sketch", reduction.name = "pca.sketch")
  seurat_object <- FindNeighbors(seurat_object, assay = "sketch", reduction = "pca.sketch", dims = 1:50)
  seurat_object <- FindClusters(seurat_object, cluster.name = "seurat_cluster.sketched", resolution = resolution, algorithm = cluster_method)
  seurat_object <- RunUMAP(seurat_object, reduction = "pca.sketch", reduction.name = "umap.sketch", 
                       return.model = TRUE, dims = 1:50)

  # Project to full data
  seurat_object <- ProjectData(object = seurat_object, assay = "Spatial",
                           full.reduction = "full.pca.sketch", sketched.assay = "sketch",
                           sketched.reduction = "pca.sketch", umap.model = "umap.sketch",
                           dims = 1:50, refdata = list(seurat_cluster.projected = "seurat_cluster.sketched"))
  seurat_object
}

# Make spots table
make_spots_table <- function(seurat_obj, cluster_col) {
  fov <- seurat_obj[["slice1"]]
  coords <- Seurat::GetTissueCoordinates(fov, which = "centroids")

  if (!"barcode" %in% colnames(coords))
    coords$barcode <- rownames(coords)

  # Use "cell" for lookup when present
  if ("cell" %in% colnames(coords))
    coords$barcode <- as.character(coords$cell)

  # Handle different coordinate column names
  if (all(c("imagecol", "imagerow") %in% colnames(coords))) {
    x <- coords$imagecol
    y <- coords$imagerow
  } else if (all(c("x", "y") %in% colnames(coords))) {
    x <- coords$x
    y <- coords$y
  } else {
    stop("Could not find coordinate columns. Found: ", paste(colnames(coords), collapse = ", "))
  }

  # Match barcodes to object cell names
  cell_names <- Seurat::Cells(seurat_obj)
  barcode_from_cell <- sub("^[^_]+_", "", cell_names)
  idx <- match(coords$barcode, barcode_from_cell)
  cluster_vals <- rep(NA_character_, nrow(coords))
  valid <- !is.na(idx)
  if (any(valid))
    cluster_vals[valid] <- seurat_obj[[]][cell_names[idx[valid]], cluster_col, drop = TRUE]

  df <- data.frame(
    barcode = coords$barcode,
    x = x,
    y = y,
    cluster = as.character(cluster_vals),
    stringsAsFactors = FALSE
  )

  df <- df[!is.na(df$cluster), ]
  df
}

# CARD annotation helper
annotate_CARD_components <- function(CARD_obj, topK = 50) {
  geneByClusterMatrix <- CARD_obj@estimated_refMatrix
  markerList <- CARD_obj@markerList
  cluster_ID <- colnames(CARD_obj@Proportion_CARD)
  colnames(geneByClusterMatrix) <- cluster_ID 
  gene_names <- rownames(geneByClusterMatrix)
  cell_types <- names(markerList)

  # Normalize gene names for matching
  markerList <- lapply(markerList, function(g) toupper(as.character(g)))
  gene_names <- toupper(gene_names)
  N <- length(gene_names)

  # Create scoring matrix for each cluster and cell type
  scores <- matrix(0, nrow = length(cluster_ID), ncol = length(cell_types),
                   dimnames = list(cluster_ID, cell_types))
  pvals  <- matrix(1, nrow = length(cluster_ID), ncol = length(cell_types),
                  dimnames = list(cluster_ID, cell_types))

  # TF-IDF weighting (weight genes by inverse frequency across all cell types to prioritize more specific markers
  n_types <- length(markerList)
  gene_freq <- table(unlist(markerList))
  idf <- log(n_types / gene_freq)

  # Loop over each cluster list and loop over each cell type to calculate the similarity score (raw count of shared genes)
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
      # Scoring uses TF-IDF weighting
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

# Topic–marker annotation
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

#* @post /cluster
#* @serializer unboxedJSON
function(req, res) {
  tryCatch({

  body <- jsonlite::fromJSON(req$postBody, simplifyVector = TRUE)
  fmt <- body$format

  if (fmt == "10x_h5") {
    count_matrix <- Seurat::Read10X_h5(body$h5_path)
    keep <- intersect(colnames(count_matrix), body$read_barcodes)
    count_matrix <- count_matrix[, keep]
  } else if (fmt == "mtx") {
    count_matrix <- Seurat::ReadMtx(
      mtx      = body$mtx_path,
      features = body$genes_path,
      cells    = body$barcodes_path
    )
  }

  coords_df <- read.csv(body$coords_path, stringsAsFactors = FALSE)
  seurat_obj <- create_seurat_from_files(count_matrix, coords_df)

  ncells_val <- as.integer(body$ncells %||% 50000)
  ncells_val <- min(ncells_val, ncol(seurat_obj))

  seurat_obj <- run_seurat_sketch_clustering(
    seurat_obj,
    ncells = ncells_val,
    resolution = as.numeric(body$resolution %||% 0.5),
    cluster_method = as.integer(body$cluster_method %||% 1)
  )

  spots_df <- make_spots_table(seurat_obj, cluster_col = "seurat_cluster.projected")

  return(list(
      status = "success",
      job_id = body$job_id,
      spots = as.list(spots_df)
    ))

  }, error = function(e) {
    res$status <- 500L
    list(error = conditionMessage(e))
  })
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
