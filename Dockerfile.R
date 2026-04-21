# syntax=docker/dockerfile:1.4
# Dockerfile.R — R/Plumber API for clustering & deconvolution


# Build stage 
FROM rocker/r-ver:4.4.1 AS builder

RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential patch git cmake pkg-config \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libhdf5-dev zlib1g-dev \
    libfontconfig1-dev libfreetype6-dev libpng-dev libtiff5-dev \
    libglpk-dev libfribidi-dev libharfbuzz-dev \
    libgsl-dev libsodium-dev \
    libgdal-dev libgeos-dev libproj-dev libudunits2-dev \
    && rm -rf /var/lib/apt/lists/*

RUN Rscript - <<'RS'

cran <- "https://packagemanager.posit.co/cran/2024-10-01"
options(repos = c(CRAN = cran))

install_and_check <- function(pkg) {
  install.packages(pkg)
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("install failed: ", pkg)
  }
  message("OK: ", pkg, " ", packageVersion(pkg))
}

install_and_check("plumber")
install_and_check("jsonlite")
install_and_check("remotes")
install_and_check("hdf5r")

install_and_check("BiocManager")
BiocManager::install(version = "3.19", ask = FALSE, update = FALSE)

BiocManager::install(
  c("Biobase", "SummarizedExperiment", "SingleCellExperiment"),
  ask = FALSE, update = FALSE
)
stopifnot(
  requireNamespace("Biobase", quietly = TRUE),
  requireNamespace("SummarizedExperiment", quietly = TRUE),
  requireNamespace("SingleCellExperiment", quietly = TRUE)
)

install_and_check("SeuratObject")
install_and_check("Seurat")
install_and_check("NMF")

remotes::install_github(
  "YingMa0107/CARD",
  ref = "2d64b91abb5cdd0c7f576b1c5d4727c84e7c93a0",
  dependencies = NA,
  upgrade = "never"
)
stopifnot(requireNamespace("CARD", quietly = TRUE))

required <- c(
  "plumber", "jsonlite", "hdf5r",
  "Biobase", "SummarizedExperiment", "SingleCellExperiment",
  "Seurat", "SeuratObject", "CARD", "Matrix", "NMF"
)
for (pkg in required) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop("build verify failed, missing: ", pkg)
  }
  message("verified: ", pkg, " ", packageVersion(pkg))
}
message("R package install: ALL OK")
RS

# Slim down the site-library before copying to runtime stage
RUN rm -rf /usr/local/lib/R/site-library/BH \
    && find /usr/local/lib/R/site-library -name "*.so" -exec strip --strip-unneeded {} + 2>/dev/null || true \
    && find /usr/local/lib/R/site-library -depth -type d \
         \( -name "help" -o -name "doc" -o -name "html" -o -name "examples" \
            -o -name "tinytest" -o -name "unitTests" -o -name "tests" \) \
         -print0 2>/dev/null | xargs -0r rm -rf \
    && rm -rf /tmp/downloaded_packages /tmp/Rtmp* 2>/dev/null || true

# Runtime stage
FROM rocker/r-ver:4.4.1

# Runtime libraries only
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4 libssl3 libxml2 \
    libhdf5-103 libhdf5-hl-100 zlib1g \
    libfontconfig1 libfreetype6 libpng16-16 libtiff5 \
    libglpk40 libfribidi0 libharfbuzz0b \
    libgsl27 libsodium23 libgomp1 \
    libgdal30 libgeos-c1v5 libproj22 libudunits2-0 \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /usr/local/lib/R/site-library /usr/local/lib/R/site-library

WORKDIR /app
COPY R/plumber_v0322.R /app/plumber.R

EXPOSE 8000

CMD ["R", "-e", "pr <- plumber::plumb('/app/plumber.R'); pr$run(host='0.0.0.0', port=8000)"]
