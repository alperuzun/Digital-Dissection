library(fgsea)
library(msigdbr)


pathway_gene_set_cache <- new.env(parent = emptyenv())

load_msigdb_gene_sets <- function(collection, subcollection = NULL) {

  msigdbr_arguments <- names(formals(msigdbr::msigdbr))

  arguments <- list(
    species = "Homo sapiens"
  )

  if ("collection" %in% msigdbr_arguments) {
    arguments$collection <- collection

    if (!is.null(subcollection)) {
      arguments$subcollection <- subcollection
    }
  } else {
    arguments$category <- collection

    if (!is.null(subcollection)) {
      arguments$subcategory <- subcollection
    }
  }

  gene_sets <- do.call(msigdbr::msigdbr, arguments)

  if (!"gene_symbol" %in% names(gene_sets)) {
    stop("msigdbr did not return a gene_symbol column.")
  }

  if (!"gs_name" %in% names(gene_sets)) {
    stop("msigdbr did not return a gs_name column.")
  }

  if (nrow(gene_sets) == 0) {
    stop("The selected MSigDB collection did not return any gene sets.")
  }

  gene_sets
}


get_msigdb_version <- function(gene_sets) {

  if ("db_version" %in% names(gene_sets)) {
    versions <- unique(gene_sets$db_version)
    versions <- versions[!is.na(versions)]

    if (length(versions) > 0) {
      return(as.character(versions[[1]]))
    }
  }

  as.character(utils::packageVersion("msigdbr"))
}


get_msigdb_pathways <- function(collection, subcollection = NULL) {

  subcollection_key <- if (is.null(subcollection)) "" else subcollection
  cache_key <- paste(collection, subcollection_key, sep = "::")

  if (exists(cache_key, envir = pathway_gene_set_cache, inherits = FALSE)) {
    return(get(cache_key, envir = pathway_gene_set_cache))
  }

  gene_sets <- load_msigdb_gene_sets(
    collection = collection,
    subcollection = subcollection
  )

  pathways <- split(
    gene_sets$gene_symbol,
    gene_sets$gs_name
  )

  pathways <- lapply(pathways, unique)

  cached_value <- list(
    pathways = pathways,
    database_version = get_msigdb_version(gene_sets)
  )

  assign(
    cache_key,
    cached_value,
    envir = pathway_gene_set_cache
  )

  cached_value
}


prepare_ranked_genes <- function(ranked_genes) {

  if (!is.data.frame(ranked_genes)) {
    stop("ranked_genes must be a table.")
  }

  if (!all(c("gene", "statistic") %in% names(ranked_genes))) {
    stop("ranked_genes must contain gene and statistic columns.")
  }

  ranks <- data.frame(
    gene = trimws(as.character(ranked_genes$gene)),
    statistic = as.numeric(ranked_genes$statistic),
    stringsAsFactors = FALSE
  )

  ranks <- ranks[
    nzchar(ranks$gene) & is.finite(ranks$statistic),
    ,
    drop = FALSE
  ]

  ranks <- ranks[!duplicated(ranks$gene), , drop = FALSE]

  if (nrow(ranks) < 2) {
    stop("At least two valid ranked genes are required.")
  }

  statistics <- ranks$statistic
  names(statistics) <- ranks$gene

  sort(statistics, decreasing = TRUE)
}


format_fgsea_results <- function(fgsea_results) {

  if (nrow(fgsea_results) == 0) {
    return(list())
  }

  fgsea_results <- fgsea_results[
    order(fgsea_results$padj, -abs(fgsea_results$NES)),
  ]

  lapply(seq_len(nrow(fgsea_results)), function(index) {

    list(
      pathway = as.character(fgsea_results$pathway[[index]]),
      pval = as.numeric(fgsea_results$pval[[index]]),
      padj = as.numeric(fgsea_results$padj[[index]]),
      log2err = as.numeric(fgsea_results$log2err[[index]]),
      ES = as.numeric(fgsea_results$ES[[index]]),
      NES = as.numeric(fgsea_results$NES[[index]]),
      size = as.integer(fgsea_results$size[[index]]),
      leadingEdge = as.list(
        as.character(fgsea_results$leadingEdge[[index]])
      )
    )
  })
}


#* @post /pathway_enrichment
#* @serializer unboxedJSON
function(req, res) {

  tryCatch({

    body <- jsonlite::fromJSON(
      req$postBody,
      simplifyVector = TRUE
    )

    collection <- as.character(body$collection)
    subcollection <- body$subcollection

    if (is.null(subcollection) || !nzchar(subcollection)) {
      subcollection <- NULL
    } else {
      subcollection <- as.character(subcollection)
    }

    random_seed <- as.integer(body$random_seed)

    min_pathway_size <- as.integer(body$min_size)
    max_pathway_size <- as.integer(body$max_size)

    ranked_statistics <- prepare_ranked_genes(body$ranked_genes)

    pathway_data <- get_msigdb_pathways(
      collection = collection,
      subcollection = subcollection
    )

    ranked_gene_names <- names(ranked_statistics)

    pathway_overlap_sizes <- vapply(
    pathway_data$pathways,
    function(pathway_genes) {
        sum(pathway_genes %in% ranked_gene_names)
    },
    integer(1)
    )

    pathway_gene_names <- unique(unlist(
    pathway_data$pathways,
    use.names = FALSE
    ))

    matched_genes <- sum(
    ranked_gene_names %in% pathway_gene_names
    )

    eligible_pathways <- sum(
    pathway_overlap_sizes >= min_pathway_size &
    pathway_overlap_sizes <= max_pathway_size
    )
    if (matched_genes == 0) {
    stop(
        "No ranked gene identifiers matched the selected ",
        "MSigDB collection."
    )
    }

    if (eligible_pathways == 0) {
    stop(
        "No pathways had between ",
        min_pathway_size,
        " and ",
        max_pathway_size,
        " matching genes."
    )
    }

    set.seed(random_seed)

    enrichment_results <- fgsea::fgseaMultilevel(
      pathways = pathway_data$pathways,
      stats = ranked_statistics,
      minSize = min_pathway_size,
      maxSize = max_pathway_size,
      nproc = 1
    )

    list(
        status = "ok",
        method = "fgseaMultilevel",
        species = "Homo sapiens",
        collection = collection,
        subcollection = subcollection,
        database_version = pathway_data$database_version,
        ranked_genes = length(ranked_statistics),
        matched_genes = matched_genes,
        min_size = min_pathway_size,
        max_size = max_pathway_size,
        pathways_eligible = eligible_pathways,
        pathways_tested = nrow(enrichment_results),
        results = format_fgsea_results(enrichment_results)
    )

  }, error = function(error) {

    res$status <- 400

    list(
      status = "error",
      error = conditionMessage(error)
    )
  })
}