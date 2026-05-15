# Digital Dissection: An interactive web tool for spatial transcriptomics analysis

Digital Dissection is a browser tool for analyzing Visium spatial transcriptomics data. It provides a comprehensive analytical workflow covering data loading, QC, clustering, region-of-interest expression analysis, protein–protein interaction networks, drug repurposing discovery, cell-type deconvolution, and an optional AI chat interface for guided exploration.

## Requirements

Digital Dissection runs inside Docker. You will need [Docker Desktop](https://www.docker.com/products/docker-desktop/) installed on your system before launching the tool. No other local dependencies are required.

The Docker images take up approximately **2.46 GB** on disk, plus around **7.2 GB** of build cache. The setup wizard shows a live estimate of image size, build cache, RAM, and build time as you select methods. To clear the build cache, run (note: this will clear all Docker build cache on your system, not just Digital Dissection's):

```bash
docker builder prune -a

```

Optionally, if you would like to use the AI chat feature, you will need an OpenAI API key. Set it in your shell before launching:

```bash
export OPENAI_API_KEY="sk-..."

```

The tool will launch without an API key. However, the Chat Exploration feature will be inaccessible. To enable chat, you will need to relaunch the tool from the terminal with an API key.

## Launching the tool

From the `Digital-Dissection` folder, run the start script:

```bash
./start.sh

```

This opens the **Pipeline Builder** wizard at [127.0.0.1:7000](http://127.0.0.1:7000) in your browser. From the setup screen you have three options:

- **Launch existing pipeline** — appears when a previously built configuration is detected, and skips straight to the web tool.
- **Build new pipeline** — opens the builder. Select the downstream analysis methods you want included (Clustering, Deconvolution, PPI Network, Chat), review the estimated image size, RAM, and build time in the footer, then click **Build Pipeline**. Once the build finishes, click **Launch Analysis** to open the web tool.
- **Upload a config** — load a `.dd-config.json` exported from a previous session. If the saved methods match the current catalog, you launch directly; otherwise the wizard offers to rebuild with the saved selection.

Launching opens the web tool at [localhost:8080](http://localhost:8080).

To stop the session and clean up temporary data, click **Exit Tool** in the web tool header, or press `Ctrl+C` in the terminal running the script.

## Data

Digital Dissection takes standard 10X Visium outputs as input. Load your data on the default **Cluster Selection** tab in the following order:

1. Histology image (High Resolution)
2. Tissue Positions List CSV and scale factors JSON
3. Filtered Feature Barcode Matrix H5 file (constructed from barcode, feature, matrix files)

The histology image, positions csv, and scale factors json files can be found in the `spatial` subfolder, and the H5 file can be found in top level of the Space Ranger folder provided by 10X Visium. Once all three are loaded, spots will appear overlaid on the tissue image. You can toggle the image or adjust spot opacity from this view.

## QC filtering

Before any downstream analysis, you have the option of clicking **QC Filter Barcodes** to trim out low-quality spots. The default thresholds are reasonable starting points:

- Minimum (**500**) genes per spot
- Maximum (**10,000**) genes per spot
- Maximum (**100,000**) UMI per spot
- Maximum (**25%**) mitochondrial content per spot

You can adjust these thresholds and preview how many barcodes are kept before applying the filter.

## Clustering

Clustering is configured just below the data loading panel on the **Cluster Selection** tab. The available methods depend on what you included at build time:

- **Seurat sketch clustering** — choose between Louvain, Leiden, SLM, or Louvain Multilevel, set your resolution and sketch size, and run it.
- **BANKSY spatial clustering** — neighborhood-augmented clustering for spatial domains.

Clusters will color the tissue plot and produce a draggable legend.

## ROI Analysis

To work with regions of interest, draw freehand on the tissue image using the scalpel cursor and click **Save ROI**. Multiple ROIs can be saved per session.

Switch to the **ROI Analysis** tab to run expression analysis on any saved ROI. The configurable parameters are:

- Aggregation method (sum or mean)
- Top N genes
- Data transformation (log, raw, or cp10k)
- Optional specific genes for violin plots

The gene filter dropdown lets you exclude mitochondrial, ribosomal, LINC, LOC, ORF, and miRNA genes from results.

From this tab you can generate bar charts, heatmaps, and violin plots, or use **Gene Lookup** to search individual gene symbols and visualize them spatially. All outputs export to CSV or PNG image.

## PPI Analysis and Drug Repurposing

The **PPI Analysis** tab runs Proteinarium on your ROIs to build protein–protein interaction networks. Networks can be generated for up to 2 groups at once, viewed in 2D or 3D, and compared side by side. The gene filters option in ROI Analysis is also available here.

Below the PPI panel, **Drug Repurposing** identifies hub genes from each Proteinarium group and queries a predownloaded drug database (Drug Repurposing Hub Broad Institute) for candidate compounds. Results are exportable as a CSV file.

## Deconvolution

Deconvolution estimates cell-type proportions per spot using [CARD](https://github.com/YingMa0107/CARD). You will need to configure:

- **Annotation source:** Cell Marker 2.0, GSEA c8, Cell Taxonomy, or upload your own `.RData`/`.rds` reference
- **Tissue type:** For example, lung, liver, breast, prostate, or bladder
- **CARD parameters:** tune as needed

After deconvolution completes, the **Cluster Analysis** tab can break down estimated cell-type composition per cluster.

## Chat Exploration

If you set `OPENAI_API_KEY` before launch, the **Chat Exploration** tab provides a conversational AI interface that sees your current ROI selection's top genes. From this tab you can:

- Choose the OpenAI model to use
- Toggle "blind mode" to remove cluster labels from the context for unbiased interpretation

## Bugs & Suggestions

Please report any bugs or suggestions through GitHub.