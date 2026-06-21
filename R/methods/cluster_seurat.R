# Seurat clustering functions

library(Seurat)

create_seurat_from_counts <- function(counts) {
  Seurat::CreateSeuratObject(counts = counts, assay = "Spatial")
}

make_spots_table_from_coords <- function(seurat_obj, coords, cluster_col) {
  meta <- seurat_obj[[]]
  cell_names <- rownames(meta)

  cluster_df <- data.frame(
    barcode = cell_names,
    cluster = as.character(meta[[cluster_col]]),
    stringsAsFactors = FALSE
  )

  idx <- match(coords$barcode, cluster_df$barcode)
  keep <- !is.na(idx)

  data.frame(
    barcode = coords$barcode[keep],
    x = coords$x[keep],
    y = coords$y[keep],
    cluster = cluster_df$cluster[idx[keep]],
    stringsAsFactors = FALSE
  )
}

run_seurat_standard_clustering <- function(seurat_object, resolution, cluster_method, seed, seurat_nfeatures) {
  set.seed(seed)

  seurat_object <- NormalizeData(seurat_object, assay = "Spatial")
  seurat_object <- FindVariableFeatures(seurat_object, nfeatures = seurat_nfeatures)
  
  seurat_object <- ScaleData(seurat_object)
  seurat_object <- RunPCA(seurat_object, assay = "Spatial", reduction.name = "pca")
  seurat_object <- FindNeighbors(seurat_object, assay = "Spatial", reduction = "pca", dims = 1:50)
  
  seurat_object <- FindClusters(
    seurat_object,
    cluster.name = "seurat_cluster",
    resolution = resolution,
    algorithm = cluster_method,
    random.seed = seed
  )
  
  seurat_object <- RunUMAP(
    seurat_object,
    reduction = "pca",
    reduction.name = "umap",
    dims = 1:50,
    seed.use = seed
  )

  list(
    object = seurat_object,
    cluster_col = "seurat_cluster",
    umap_reduction = "umap"
  )
}


run_seurat_sketch_clustering <- function(seurat_object, ncells, resolution, cluster_method, seed, seurat_nfeatures) {

  set.seed(seed)

  seurat_object <- NormalizeData(seurat_object, assay = "Spatial")
  seurat_object <- FindVariableFeatures(seurat_object, nfeatures = seurat_nfeatures)

  seurat_object <- SketchData(object = seurat_object, ncells = ncells,
                          method = "LeverageScore", sketched.assay = "sketch")

  DefaultAssay(seurat_object) <- "sketch"
  seurat_object <- FindVariableFeatures(seurat_object, nfeatures = seurat_nfeatures)
  seurat_object <- ScaleData(seurat_object)
  seurat_object <- RunPCA(seurat_object, assay = "sketch", reduction.name = "pca.sketch")
  seurat_object <- FindNeighbors(seurat_object, assay = "sketch", reduction = "pca.sketch", dims = 1:50)
  seurat_object <- FindClusters(seurat_object, cluster.name = "seurat_cluster.sketched", resolution = resolution, algorithm = cluster_method, random.seed = seed)
  seurat_object <- RunUMAP(seurat_object, reduction = "pca.sketch", reduction.name = "umap.sketch",
                       return.model = TRUE, dims = 1:50, seed.use = seed)

  seurat_object <- ProjectData(object = seurat_object, assay = "Spatial",
                           full.reduction = "full.pca.sketch", sketched.assay = "sketch",
                           sketched.reduction = "pca.sketch", umap.model = "umap.sketch",
                           dims = 1:50, refdata = list(seurat_cluster.projected = "seurat_cluster.sketched"))
  
  list(
    object = seurat_object,
    cluster_col = "seurat_cluster.projected",
    umap_reduction = "full.umap.sketch"
  )
}


#* @post /cluster
#* @serializer unboxedJSON
function(req, res) {
  tryCatch({

  body <- jsonlite::fromJSON(req$postBody, simplifyVector = TRUE)
  fmt <- body$format

  coords_df <- read.csv(body$coords_path, stringsAsFactors = FALSE)

  if (fmt == "10x_h5") {
    count_matrix <- Seurat::Read10X_h5(body$h5_path)
  } else if (fmt == "mtx") {
    count_matrix <- Seurat::ReadMtx(
      mtx = body$mtx_path,
      features = body$genes_path,
      cells = body$barcodes_path
    )
  } else {
    stop("Unsupported format: ", fmt)
  }

  seurat_nfeatures <- as.integer(body$seurat_nfeatures %||% 2000)

  keep <- intersect(coords_df$barcode, colnames(count_matrix))
  coords_df <- coords_df[match(keep, coords_df$barcode), ]
  count_matrix <- count_matrix[, keep, drop = FALSE]

  seurat_obj <- create_seurat_from_counts(count_matrix)

  ncells_val <- as.integer(body$ncells %||% 50000)
  n_total <- ncol(seurat_obj)
  use_sketch <- n_total > 50000L

  if (use_sketch) {
    seurat_result <- run_seurat_sketch_clustering(
      seurat_obj,
      ncells = ncells_val,
      resolution = as.numeric(body$resolution %||% 0.5),
      cluster_method = as.integer(body$cluster_method %||% 1),
      seed = as.integer(body$seed %||% 42),
      seurat_nfeatures = seurat_nfeatures
    )
    seurat_obj <- seurat_result$object
    cluster_col <- seurat_result$cluster_col
    umap_reduction <- seurat_result$umap_reduction
  } else {
    seurat_result <- run_seurat_standard_clustering(
      seurat_obj,
      resolution = as.numeric(body$resolution %||% 0.5),
      cluster_method = as.integer(body$cluster_method %||% 1),
      seed = as.integer(body$seed %||% 42),
      seurat_nfeatures = seurat_nfeatures
    )
    seurat_obj <- seurat_result$object
    cluster_col <- seurat_result$cluster_col
    umap_reduction <- seurat_result$umap_reduction
  }

  spots_df <- make_spots_table_from_coords(seurat_obj, coords_df, cluster_col)

  umap_mat <- Seurat::Embeddings(seurat_obj, reduction = umap_reduction)
  umap_df <- data.frame(
    barcode = rownames(umap_mat),
    umap_1 = umap_mat[, 1],
    umap_2 = umap_mat[, 2],
    stringsAsFactors = FALSE
  )

  meta <- seurat_obj[[]]
  umap_df$cluster <- as.character(meta[rownames(umap_mat), cluster_col, drop = TRUE])

  return(list(
      status = "success",
      job_id = body$job_id,
      used_sketch = use_sketch,
      n_total = n_total,
      n_cells = ncells_val,
      spots = as.list(spots_df),
      umap = as.list(umap_df)
    ))

  }, error = function(e) {
    res$status <- 500L
    list(error = conditionMessage(e))
  })
}
