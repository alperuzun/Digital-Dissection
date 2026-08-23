api_dir <- if (dir.exists("/app/R")) "/app/R" else "R"

source(file.path(api_dir, "base.R"))

pr <- plumber::pr()

add_method_routes <- function(method_file) {
  method_router <- plumber::plumb(file.path(api_dir, "methods", method_file))
  for (route in method_router$routes) {
    pr$handle(
      route$verbs,
      route$path,
      route$getFunc(),
      serializer = route$serializer,
      parsers = route$parsers
    )
  }
}

add_method_routes("cluster_seurat.R")
add_method_routes("cluster_banksy.R")
add_method_routes("deconv_card.R")
add_method_routes("pathway_enrichment.R")
