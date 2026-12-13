# Digital Dissection: An interactive web tool for spatial transcriptomics analysis

Digital Dissection is a browser tool for analyzing Visium spatial transcriptomics data. It supports both standard Visium and Visium HD datasets, and provides a comprehensive analytical workflow covering data loading, QC, clustering, region-of-interest expression analysis, protein–protein interaction networks, drug repurposing discovery, cell-type deconvolution, and an optional AI chat interface for guided exploration.

## Requirements

Digital Dissection runs inside Docker. You will need [Docker Desktop](https://www.docker.com/products/docker-desktop/) and Python 3.9+ installed on your system before launching the tool. On first launch, `start.sh` will install the wizard's two Python dependencies (PyYAML and Jinja2 from `wizard/requirements.txt`) into your user site-packages automatically.

The pipeline builder shows a live estimate of image size, build cache, RAM, and build time as you select methods. Before your first build, we recommend you open **Docker Desktop → Settings → Resources** and set **Memory** to the **Recommended Docker RAM** shown in the pipeline builder. Digital Dissection keeps large count matrices in sparse form so Visium HD datasets stay in memory, but Docker memory is still the main constraint. For Visium HD, set Docker memory to at least the pipeline builder’s recommended RAM (often 16 GB or higher). Insufficient memory can cause clustering or deconvolution to fail in the R container. To clear the build cache, run (note: this will clear all Docker build cache on your system, not just Digital Dissection's):

```bash
docker builder prune -a

```

Optionally, if you would like to use the AI chat feature, you will need an OpenAI, Anthropic, or Gemini API key. After launching the tool, choose a provider on the **Chat Exploration** tab, paste the matching API key, and click **Save API Key**.

The tool will launch without an API key, but the Chat Exploration feature won't be usable until a key is provided. The key is only stored in memory inside the running container for the current session. It does not persist across sessions, so you will need to re-enter it every time you launch the tool.

## Launching the tool

From the `Digital-Dissection` folder, run the start script:

```bash
bash start.sh

```

This opens the **Pipeline Builder** at [127.0.0.1:7050](http://127.0.0.1:7050) in your browser.

> **Note:** Please allow pop-ups for your browser for the tool to run correctly.

![The pipeline builder's landing page.](Webtool/documentation_screenshots/PipelineBuidlerLanding.png)

From the setup screen you have three options:

- **Launch existing pipeline**: this option appears if an existing build is detected and allows you to launch the tool immediately.
- **Build new pipeline**: opens the pipeline builder page that shows available methods, estimated image size, build cache, RAM, and build time. After you customize the pipeline, click **Build Pipeline**. Once the build finishes, click **Launch Analysis** to open the web tool.
- **Upload a config**: load a `.dd-config.json` file exported from a previous session to build a new pipeline using the saved specifications. If the existing version matches the current configuration, the tool will launch directly.

![Pipeline Builder with resource estimates on the bottom left.](Webtool/documentation_screenshots/PipelineBuilder.png)

Launching opens the web tool at [localhost:8080](http://localhost:8080).

To stop the session and clean up temporary data, click **Exit Tool** in the web tool header, or press `Ctrl+C` in the terminal running the script.

## Data

Digital Dissection takes standard 10X Visium and Visium HD outputs as input. Load your data on the default **Cluster Selection** tab in the following order:

1. Histology image (High Resolution)
2. Tissue positions file (`.csv` or `.parquet`) and scale factors JSON
3. Filtered Feature Barcode Matrix H5 file (if you only have the barcodes, features, and matrix files, use the **Create H5 File** helper at the top of the tab to build one)

![The Create H5 File helper builds an .h5 file from the barcodes, features, matrix files.](Webtool/documentation_screenshots/H5FileCreation.png)

The histology image, tissue positions file (typically `tissue_positions_list.csv` for standard Visium or `tissue_positions.parquet` for Visium HD), and scale factors JSON can be found in the `spatial` subfolder. The H5 file is in the top level of the Space Ranger output folder. Once all three are loaded, spots will appear overlaid on the tissue image. You can toggle the image or adjust spot opacity from this view.

> **Visium HD:** Space Ranger writes HD results as binned outputs at several resolutions (e.g. `binned_outputs/square_008um`, `binned_outputs/square_016um`). We recommend starting with coarser bins (8–16 µm) to keep computing times manageable.


![Uploading the three required Visium files.](Webtool/documentation_screenshots/MainFileUploads.png)

## QC filtering

Before any downstream analysis, you have the option of clicking **QC Filter Barcodes** to trim out low-quality spots. The default thresholds are reasonable starting points:

- Minimum (**500**) genes per spot
- Maximum (**10,000**) genes per spot
- Maximum (**100,000**) UMI per spot
- Maximum (**25%**) mitochondrial content per spot

You can adjust these thresholds and preview how many barcodes are kept before applying the filter.

![QC filter dialog showing thresholds and results preview.](Webtool/documentation_screenshots/QCFilter.png)

Once the filter has been applied, the **QC Metrics Visualization** panel below lets you inspect kept spots. Pick a metric, **Number of Features**, **Number of UMIs**, or **Mitochondrial Percentage**, then click **Display QC Metric** to color the tissue spots, or **Generate Violin Plot** for a pop-out distribution view.

![QC Metrics Visualization.](Webtool/documentation_screenshots/QCDisplay.png)

## Clustering

Clustering is configured just below the data loading panel on the **Cluster Selection** tab. The available methods depend on what you included at build time:

- **Seurat clustering**: Choose clustering method and resolution level. For datasets larger than 50,000 spots (typical of Visium HD), the tool automatically switches to sketch-based clustering. This involves subsampling a representative set of spots (**Sketch Size (Spots)**) and projecting the labels back onto every spot.
- **BANKSY spatial clustering**: Choose clustering method and resolution, then tune the spatial parameters. BANKSY augments each spot's expression profile with a summary of its neighborhood (Spatial Neighbors (k_geom)), and Spatial Weight (lambda) controls how strongly that spatial context influences the result, where higher values correspond to stronger influence. BANKSY will perform clustering over the entire QC-filtered dataset.

Gene filtering parameters are also available for both methods for computational efficiency on large HD datasets:

- **Minimum Spots Per Gene**: drop genes detected in fewer spots
- **Minimum Counts Per Gene**: drop genes below this total count across all spots
- **HVGs**: number of highly variable genes used for clustering

Clusters will color the tissue plot and produce a draggable legend. A UMAP of Seurat's clustering result is also available following completion.

![Cluster is colorcoded and produces a draggable legend.](Webtool/documentation_screenshots/ClusteringResults.png)

## ROI Analysis

To work with regions of interest, draw freehand on the tissue image using the scalpel cursor and click **Save ROI**. Multiple ROIs can be saved per session.

![Drawing a freehand ROI with the scalpel cursor.](Webtool/documentation_screenshots/FreeDraw.png)

Switch to the **ROI Analysis** tab to run expression analysis on any saved ROI. The configurable parameters are:

- Aggregation method (sum or mean)
- Top N genes
- Data transformation (log, raw, or cp10k)
- Optional specific genes for violin plots

The gene filter dropdown lets you exclude mitochondrial, ribosomal, LINC, LOC, ORF, and miRNA genes from results.

![ROI Analysis tab](Webtool/documentation_screenshots/ROIAnalysis.png)

From this tab you can generate bar charts, heatmaps, and violin plots, or use **Gene Lookup** to search individual gene symbols and visualize them spatially. All outputs export to CSV or PNG image.

![Example ROI output: bar chart for top 30 genes.](Webtool/documentation_screenshots/BarChart.png)

Each saved ROI includes an editable **Annotation** field in the ROI list. The cropped preview with labels are shown in the ROI Plates tab.

![Adding an annotation to a saved ROI.](Webtool/documentation_screenshots/ROIAnnotation.png)

## Differential Expression

The **Differential Genes** panel on the **ROI Analysis** tab identifies genes that are differentially expressed between two sets of spots. Choose a comparison mode and the number of top genes to return:

- **Comparison mode**: ROI vs ROI, ROI vs rest, Cluster vs Cluster, or Cluster vs rest. Cluster modes show a Cluster A dropdown (and Cluster B for Cluster vs Cluster).
- **Top N genes**: how many top-ranked genes to keep in the results table (default **50**).

Click **Run Differential Expression** to compute the table. Each row reports:

- **log2FC**: log<sub>2</sub> fold change between the two groups' mean CP10K-normalized expression
- **Adj. p-value**: Benjamini–Hochberg FDR-adjusted p-value from a two-sided Wilcoxon rank-sum test
- **Mean A / Mean B**: mean CP10K-normalized expression in each group
- **% A / % B**: percentage of spots in each group where the gene was detected (raw count > 0)

Genes are ranked by adjusted p-value, smallest first. Click **Export DE Table (CSV)** to save the full results.

![Differential Genes panel comparing two ROIs.](Webtool/documentation_screenshots/DEAnalysis.png)

## PPI Analysis and Drug Repurposing

The **PPI Analysis** tab runs Proteinarium on your ROIs to build protein–protein interaction networks. Networks can be generated for up to 2 groups at once, viewed in 2D or 3D, and compared side by side. The gene filters option in ROI Analysis is also available here. Proteinarium input genes can be selected by arithmetic mean expression, enriched-gene DE ranking, or bidirectional DE ranking. DE modes proportionally sample up to the configured total number of spots, or use all spots when requested, then compare each cluster with all other sampled clusters in the selected ROI area (or all clustered tissue spots when no ROI is selected).

![Dendrogram generated by Proteinarium.](Webtool/documentation_screenshots/Dendrogram.png)

![Side-by-side PPI networks generated by Proteinarium.](Webtool/documentation_screenshots/PPINetwork.png)

Below the PPI panel, **Drug Repurposing** identifies hub genes from each Proteinarium group and queries a predownloaded drug database (Drug Repurposing Hub from the Broad Institute) for candidate compounds. Results are exportable as a CSV file.

![Drug Repurposing matches hub genes to candidate compounds.](Webtool/documentation_screenshots/DrugRepurposing.png)

## Deconvolution

Deconvolution estimates cell-type proportions per spot using [CARD](https://github.com/YingMa0107/CARD). For the reference marker mode, you will need to configure:

- **Annotation source:** Cell Marker 2.0, GSEA c8, Cell Taxonomy, or upload your own `.csv`, `.csv.gz`, or `.rds` marker reference
- **Tissue type:** For example, lung, liver, breast, prostate, or bladder. Note: GSEA c8 currently supports Lung and Liver only; the other tissue options are hidden when GSEA c8 is selected.
- **CARD parameters:** Tune as needed. Cell types with fewer than 20 markers will be excluded from the analysis. Visium HD datasets may take significantly longer to process.

For the scRNA-seq reference mode, you will need to configure:

- **Reference data:** Upload a custom scRNA-seq reference as two files. A raw expression count matrix and a metadata table (.tsv, .csv, or .gz).
- **Column names:** Specify the barcode, cell type, and sample column names from the metadata file before running deconvolution.
- **CARD parameters:** Tune as needed. Large references and Visium HD datasets may take significantly longer to process.

![Configuring CARD deconvolution reference marker mode.](Webtool/documentation_screenshots/Deconvolution.png)

![Configuring CARD deconvolution scRNAseq mode.](Webtool/documentation_screenshots/DeconSCRNA.png)

After deconvolution completes, each spot is labeled by the cell type with the highest composition as identified by CARD. For the reference marker results, smaller BH-adjusted hypergeometric p-values indicate stronger confidence of the latent factor corresponding to its assigned cell type. Note that multiple latent factors can correspond to the same cell type, which is then merged together and shown as a single entry in the table. The latent factor table shows the alternative cell type matches ranked for each latent component.

![Deconvolution Results.](Webtool/documentation_screenshots/DeconResults.png)

![Latent Factor Table.](Webtool/documentation_screenshots/LatentDecon.png)

The **Cluster Analysis** tab can break down estimated cell type composition per cluster.

![Per cluster cell type composition breakdown.](Webtool/documentation_screenshots/CellTypeComposition.png)

## Chat Exploration

The **Chat Exploration** tab provides a conversational AI interface that sees your current cluster or ROI selection's top genes after you save an OpenAI, Anthropic, or Gemini API key for the session. When CARD results are available, the chat also receives the top 10 cell types summarized over the current selection; blind mode omits this context. From this tab you can:

- Choose the AI provider and model to use
- Toggle "blind mode" to remove cluster labels from the context for unbiased interpretation

![Chat Exploration.](Webtool/documentation_screenshots/AIChat.png)

## Citation

If you use Digital Dissection in your research, please cite the preprint.

Mingxin Liu, Huy Le, Lauren Chiu, Sriya Yalamanchili, Benjamin Ahn, Ece Dilber Gamsiz Uzun, and Alper Uzun. (2026). *Digital Dissection: An Interactive Web Tool for Spatial Transcriptomics Analysis*. bioRxiv. [doi:10.64898/2026.12.02.770955](https://doi.org/10.64898/2026.12.02.770955)

## Bugs & Suggestions

**Session logs:** Session logs are stored under `data/logs/session-*`.

Please report any bugs or suggestions through GitHub. Thank you for checking out the tool!
