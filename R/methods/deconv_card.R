# CARD deconvolution functions

library(Seurat)
library(CARD)

load_scrnaseq_reference <- function(ref_dir, barcode_varname, ct_varname, sample_varname) {
  
  cache_path <- file.path(ref_dir, "reference_cache.rds")
  cache_key <- list(
    ref_dir = normalizePath(ref_dir, winslash = "/"),
    counts_mtime = file.info(file.path(ref_dir, "counts.mtx"))$mtime,
    meta_mtime = file.info(file.path(ref_dir, "meta.csv"))$mtime,
    barcode_varname = barcode_varname,
    ct_varname = ct_varname,
    sample_varname = sample_varname
  )

  if (file.exists(cache_path)) {
    cached <- readRDS(cache_path)
    if (identical(cached$key, cache_key)) {
      message("Using cached scRNA-seq reference: ", cache_path)
      return(list(sc_count = cached$sc_count, sc_meta = cached$sc_meta))
    }
  }

  message("Reading scRNA-seq reference: ", ref_dir)
  sc_count <- Seurat::ReadMtx(
    mtx = file.path(ref_dir, "counts.mtx"),
    features = file.path(ref_dir, "genes.tsv"),
    cells = file.path(ref_dir, "barcodes.tsv")
  )

  sc_meta <- read.csv(file.path(ref_dir, "meta.csv"), stringsAsFactors = FALSE, check.names = FALSE)
  if (!barcode_varname %in% colnames(sc_meta)) stop("Metadata missing barcode column: ", barcode_varname)
  if (!ct_varname %in% colnames(sc_meta)) stop("Metadata missing cell type column: ", ct_varname)
  if (!sample_varname %in% colnames(sc_meta)) stop("Metadata missing sample column: ", sample_varname)

  rownames(sc_meta) <- as.character(sc_meta[[barcode_varname]])
  sc_meta <- sc_meta[, c(ct_varname, sample_varname), drop = FALSE]

  shared <- intersect(colnames(sc_count), rownames(sc_meta))
  if (length(shared) == 0) stop("No matching barcodes between counts and metadata.")

  sc_count <- sc_count[, shared, drop = FALSE]
  sc_meta <- sc_meta[shared, , drop = FALSE]

  result <- list(sc_count = sc_count, sc_meta = sc_meta)
  saveRDS(c(list(key = cache_key), result), cache_path)
  result
}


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


# CARD deconvolution
#* @post /run_CARD
#* @serializer unboxedJSON
function(req, res) {

  body <- jsonlite::fromJSON(req$postBody, simplifyVector = TRUE)
  h5Format <- body$format
  deconvolution_mode <- body$deconvolutionMode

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

  if (deconvolution_mode == "MarkerReference") {

    if (grepl("\\.csv\\.gz$", body$markerList, ignore.case = TRUE)) {
      csv_df <- read.csv(gzfile(body$markerList), stringsAsFactors = FALSE, header = TRUE)
      markerReference <- split(csv_df[[2]], csv_df[[1]])
    } else if (grepl("\\.csv$", body$markerList, ignore.case = TRUE)) {
      csv_df <- read.csv(body$markerList, stringsAsFactors = FALSE, header = TRUE)
      markerReference <- split(csv_df[[2]], csv_df[[1]])
    } else if (grepl("\\.rds$", body$markerList, ignore.case = TRUE)) {
      markerReference <- readRDS(body$markerList)
    } else {
      marker_env <- new.env()
      load(body$markerList, envir = marker_env)
      markerReference <- marker_env$markerList
    }

    min_markers <- as.integer(body$min_markers %||% 20)
    markerReference_filtered <- markerReference[sapply(markerReference, length) >= min_markers]

    CARD_obj <- CARD::createCARDfreeObject(
      markerList = markerReference_filtered,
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

  } else if (deconvolution_mode == "scRNAseqReference") {

    ref_dir <- body$sc_reference_dir
    if (is.null(ref_dir) || !nzchar(ref_dir) || !dir.exists(ref_dir)) {
      stop("scRNA-seq reference directory is required.")
    }

    barcode_varname <- body$barcode_varname
    ct_varname <- body$ct_varname
    sample_varname <- body$sample_varname

    ref <- load_scrnaseq_reference(ref_dir, barcode_varname, ct_varname, sample_varname)


    sc_count <- ref$sc_count
    sc_meta <- ref$sc_meta

    CARD_obj <- CARD::createCARDObject(
      sc_count = sc_count,
      sc_meta = sc_meta,
      spatial_count = count_matrix,
      spatial_location = xy_df,
      ct.varname = ct_varname,
      ct.select = unique(sc_meta[[ct_varname]]),
      sample.varname = sample_varname,
      minCountGene = min_count_gene,
      minCountSpot = min_count_spot
    )

    CARD_obj <- CARD::CARD_deconvolution(CARD_object = CARD_obj)
    results <- CARD_obj@Proportion_CARD

    xy_df_results <- xy_df[rownames(results), , drop = FALSE]
    xy_matrix <- as.matrix(xy_df_results)

    x <- as.numeric(xy_matrix[, "x"])
    y <- as.numeric(xy_matrix[, "y"])

    theta <- as.matrix(results)
    barcodes <- rownames(results)
    topicTypes <- as.list(colnames(results))

    list(
      status = "success",
      job_id = body$job_id,
      x = as.list(x),
      y = as.list(y),
      theta = theta,
      barcodes = as.list(barcodes),
      topicTypes = topicTypes,
      topicPvalues = as.list(rep(NA, length(topicTypes))),
      componentRankings = list(),
      geneExpressionPath = NULL
    )
  }
}
