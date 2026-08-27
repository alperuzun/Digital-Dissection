# BANKSY spatial clustering functions

library(Banksy)
library(Seurat)
library(SingleCellExperiment)
library(SummarizedExperiment)


value_or_default <- function(value, default) {
  if (is.null(value) || length(value) == 0) {
    return(default)
  }
  value
}


read_10x_h5_counts <- function(h5_path, read_barcodes = NULL) {
  h5 <- hdf5r::H5File$new(h5_path, mode = "r")
  on.exit(h5$close_all(), add = TRUE)

  data <- h5[["matrix/data"]][]
  indices <- as.integer(h5[["matrix/indices"]][])
  indptr <- as.integer(h5[["matrix/indptr"]][])
  shape <- as.integer(h5[["matrix/shape"]][])
  barcodes <- as.character(h5[["matrix/barcodes"]][])

  feature_names <- NULL
  if (h5$exists("matrix/features/name")) {
    feature_names <- as.character(h5[["matrix/features/name"]][])
  } else if (h5$exists("matrix/gene_names")) {
    feature_names <- as.character(h5[["matrix/gene_names"]][])
  } else if (h5$exists("matrix/features/id")) {
    feature_names <- as.character(h5[["matrix/features/id"]][])
  }

  counts <- new(
    "dgCMatrix",
    x = as.numeric(data),
    i = indices,
    p = indptr,
    Dim = shape
  )

  if (!is.null(feature_names)) {
    rownames(counts) <- make.unique(feature_names)
  }
  colnames(counts) <- barcodes

  if (!is.null(read_barcodes)) {
    keep <- intersect(colnames(counts), read_barcodes)
    counts <- counts[, keep, drop = FALSE]
  }

  counts
}


read_mtx_counts <- function(mtx_path, genes_path, barcodes_path) {
  counts <- Matrix::readMM(mtx_path)
  counts <- methods::as(counts, "dgCMatrix")

  genes <- read.delim(genes_path, header = FALSE, stringsAsFactors = FALSE)
  gene_names <- if (ncol(genes) >= 2) genes[[2]] else genes[[1]]
  barcodes <- readLines(barcodes_path, warn = FALSE)

  rownames(counts) <- make.unique(as.character(gene_names))
  colnames(counts) <- as.character(barcodes)
  counts
}


load_banksy_counts <- function(body) {
  fmt <- body$format

  if (fmt == "10x_h5") {
    return(read_10x_h5_counts(body$h5_path, body$read_barcodes))
  }

  if (fmt == "mtx") {
    return(read_mtx_counts(body$mtx_path, body$genes_path, body$barcodes_path))
  }

  stop("Unsupported BANKSY input format: ", fmt)
}


select_seurat_variable_features <- function(counts, nfeatures) {
  nfeatures <- as.integer(nfeatures)
  if (is.na(nfeatures) || nfeatures <= 0 || nrow(counts) <= nfeatures) {
    return(counts)
  }

  seurat_obj <- Seurat::CreateSeuratObject(counts = counts)
  seurat_obj <- Seurat::NormalizeData(seurat_obj, verbose = FALSE)
  seurat_obj <- Seurat::FindVariableFeatures(
    seurat_obj,
    selection.method = "vst",
    nfeatures = nfeatures,
    verbose = FALSE
  )

  variable_features <- Seurat::VariableFeatures(seurat_obj)
  counts[variable_features, , drop = FALSE]
}


create_banksy_sce <- function(counts, coords, max_features = 2000L) {
  required_cols <- c("barcode", "x", "y")
  missing_cols <- setdiff(required_cols, colnames(coords))
  if (length(missing_cols) > 0) {
    stop("coords.csv is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  coords <- coords[match(colnames(counts), coords$barcode), ]
  keep <- !is.na(coords$barcode)
  counts <- counts[, keep, drop = FALSE]
  coords <- coords[keep, , drop = FALSE]

  lib_size <- Matrix::colSums(counts)
  keep_spots <- lib_size > 0
  counts <- counts[, keep_spots, drop = FALSE]
  coords <- coords[keep_spots, , drop = FALSE]

  gene_totals <- Matrix::rowSums(counts)
  keep_genes <- gene_totals > 0
  counts <- counts[keep_genes, , drop = FALSE]

  counts <- select_seurat_variable_features(counts, max_features)

  sce <- SingleCellExperiment::SingleCellExperiment(
    assays = list(counts = counts),
    colData = S4Vectors::DataFrame(
      barcode = as.character(coords$barcode),
      x = as.numeric(coords$x),
      y = as.numeric(coords$y)
    )
  )

  lib_size <- Matrix::colSums(counts)
  positive_lib_size <- lib_size[lib_size > 0]
  if (length(positive_lib_size) == 0) {
    stop("Cannot normalize BANKSY input: all barcodes have zero counts.")
  }

  scale_factor <- mean(positive_lib_size)
  scaling <- scale_factor / lib_size
  scaling[!is.finite(scaling)] <- 0
  SummarizedExperiment::assay(sce, "normcounts") <- t(t(counts) * scaling)

  sce
}


run_banksy_clustering <- function(
  sce,
  algo,
  lambda,
  k_geom,
  resolution,
  k_neighbors,
  use_agf,
  npcs,
  seed,
  kmeans_centers,
  mclust_g
) {
  banksy_k_geom <- if (use_agf) c(k_geom, max(k_geom + 1L, 30L)) else k_geom

  sce <- Banksy::computeBanksy(
    sce,
    assay_name = "normcounts",
    coord_names = c("x", "y"),
    compute_agf = use_agf,
    k_geom = banksy_k_geom,
    verbose = TRUE
  )

  sce <- Banksy::runBanksyPCA(
    sce,
    use_agf = use_agf,
    lambda = lambda,
    npcs = npcs
  )

  sce <- Banksy::runBanksyUMAP(
    sce,
    use_agf = use_agf,
    lambda = lambda,
    npcs = npcs,
    n_neighbors = 30L,
    seed = seed
  )

  before_cols <- colnames(SummarizedExperiment::colData(sce))
  sce <- Banksy::clusterBanksy(
    sce,
    use_agf = use_agf,
    lambda = lambda,
    algo = algo,
    resolution = resolution,
    k_neighbors = k_neighbors,
    kmeans.centers = kmeans_centers,
    mclust.G = mclust_g,
    npcs = npcs,
    seed = seed
  )

  after_cols <- colnames(SummarizedExperiment::colData(sce))
  new_cols <- setdiff(after_cols, before_cols)
  cluster_cols <- grep("^clust", new_cols, value = TRUE)
  if (length(cluster_cols) == 0) {
    cluster_cols <- grep("^clust", after_cols, value = TRUE)
  }
  if (length(cluster_cols) == 0) {
    stop("BANKSY completed but no cluster column was found in colData.")
  }

  list(sce = sce, cluster_col = cluster_cols[length(cluster_cols)])
}


make_banksy_spots_table <- function(sce, cluster_col) {
  cell_data <- as.data.frame(SummarizedExperiment::colData(sce))
  data.frame(
    barcode = as.character(cell_data$barcode),
    x = as.numeric(cell_data$x),
    y = as.numeric(cell_data$y),
    cluster = as.character(cell_data[[cluster_col]]),
    stringsAsFactors = FALSE
  )
}

make_banksy_umap_table <- function(sce, cluster_col) {
  umap_names <- SingleCellExperiment::reducedDimNames(sce)
  umap_names <- grep("^UMAP", umap_names, value = TRUE)
  
  if (length(umap_names) == 0) {
    stop("BANKSY completed but no UMAP reduction was found.")
  }

  umap_mat <- SingleCellExperiment::reducedDim(sce, umap_names[length(umap_names)])
  cell_data <- as.data.frame(SummarizedExperiment::colData(sce))

  data.frame(
    barcode = as.character(cell_data$barcode),
    umap_1 = as.numeric(umap_mat[, 1]),
    umap_2 = as.numeric(umap_mat[, 2]),
    cluster = as.character(cell_data[[cluster_col]]),
    stringsAsFactors = FALSE
  )
}


#* @post /cluster_banksy
#* @serializer unboxedJSON
function(req, res) {
  tryCatch({
    body <- jsonlite::fromJSON(req$postBody, simplifyVector = TRUE)

    count_matrix <- load_banksy_counts(body)
    coords_df <- read.csv(body$coords_path, stringsAsFactors = FALSE)
    variable_genes <- as.integer(value_or_default(body$variable_genes, 2000))
    seed <- as.integer(value_or_default(body$seed, 42))
    set.seed(seed)
    sce <- create_banksy_sce(count_matrix, coords_df, max_features = variable_genes)

    banksy_result <- run_banksy_clustering(
      sce,
      algo = as.character(value_or_default(body$algo, "leiden")),
      lambda = as.numeric(value_or_default(body$lambda, 0.2)),
      k_geom = as.integer(value_or_default(body$k_geom, 15)),
      resolution = as.numeric(value_or_default(body$resolution, 0.5)),
      k_neighbors = as.integer(value_or_default(body$k_neighbors, 50)),
      use_agf = as.logical(value_or_default(body$use_agf, FALSE)),
      npcs = as.integer(value_or_default(body$npcs, 20)),
      seed = seed,
      kmeans_centers = as.integer(value_or_default(body$kmeans_centers, 5)),
      mclust_g = as.integer(value_or_default(body$mclust_g, 5))
    )

    spots_df <- make_banksy_spots_table(
      banksy_result$sce,
      banksy_result$cluster_col
    )

    umap_df <- make_banksy_umap_table(
      banksy_result$sce,
      banksy_result$cluster_col
    )

    return(list(
      status = "success",
      job_id = body$job_id,
      cluster_column = banksy_result$cluster_col,
      spots = as.list(spots_df),
      umap = as.list(umap_df)
    ))

  }, error = function(e) {
    res$status <- 500L
    list(error = conditionMessage(e))
  })
}
