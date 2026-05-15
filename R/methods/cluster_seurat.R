# Seurat clustering functions

library(Seurat)

create_seurat_from_files <- function(counts, coords) {
  obj <- Seurat::CreateSeuratObject(counts = counts, assay = "Spatial")
  coords <- coords[coords$barcode %in% colnames(obj), ]
  rownames(coords) <- coords$barcode
  cents <- SeuratObject::CreateCentroids(coords[, c("x", "y")], nsides = Inf)
  fov <- SeuratObject::CreateFOV(list(centroids = cents), assay = "Spatial")
  obj[["slice1"]] <- fov
  obj
}


make_spots_table <- function(seurat_obj, cluster_col) {
  fov <- seurat_obj[["slice1"]]
  coords <- Seurat::GetTissueCoordinates(fov, which = "centroids")

  if (!"barcode" %in% colnames(coords))
    coords$barcode <- rownames(coords)

  if ("cell" %in% colnames(coords))
    coords$barcode <- as.character(coords$cell)

  if (all(c("imagecol", "imagerow") %in% colnames(coords))) {
    x <- coords$imagecol
    y <- coords$imagerow
  } else if (all(c("x", "y") %in% colnames(coords))) {
    x <- coords$x
    y <- coords$y
  } else {
    stop("Could not find coordinate columns. Found: ", paste(colnames(coords), collapse = ", "))
  }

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


run_seurat_sketch_clustering <- function(seurat_object, ncells, resolution, cluster_method, seed) {

  set.seed(seed)

  seurat_object <- NormalizeData(seurat_object, assay = "Spatial")
  seurat_object <- FindVariableFeatures(seurat_object)
  seurat_object <- ScaleData(seurat_object)

  seurat_object <- SketchData(object = seurat_object, ncells = ncells,
                          method = "LeverageScore", sketched.assay = "sketch")

  DefaultAssay(seurat_object) <- "sketch"
  seurat_object <- FindVariableFeatures(seurat_object)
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
  seurat_object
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
    cluster_method = as.integer(body$cluster_method %||% 1),
    seed = as.integer(body$seed %||% 42)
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
