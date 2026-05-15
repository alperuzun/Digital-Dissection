from __future__ import annotations

import os
import time

import numpy as np
import pandas as pd
import requests
from esda.moran import Moran
from flask import jsonify, request, send_file
from libpysal.weights import KNN
from scipy.io import mmwrite
from scipy.sparse import csc_matrix
from skbio.stats.composition import alr, clr, ilr, multi_replace

from app_ctx import app
from config import R_URL, WEBTOOL_JOB_DIR
from state import norm_barcode, state

MARKER_LIST_PATH_CELLMARKER2_BLADDER = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_BLADDER")
MARKER_LIST_PATH_CELLMARKER2_BREAST = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_BREAST")
MARKER_LIST_PATH_CELLMARKER2_LIVER = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_LIVER")
MARKER_LIST_PATH_CELLMARKER2_LUNG = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_LUNG")
MARKER_LIST_PATH_CELLMARKER2_PROSTATE = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_PROSTATE")

MARKER_LIST_PATH_CELLTAXONOMY_BLADDER = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_BLADDER")
MARKER_LIST_PATH_CELLTAXONOMY_BREAST = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_BREAST")
MARKER_LIST_PATH_CELLTAXONOMY_LIVER = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_LIVER")
MARKER_LIST_PATH_CELLTAXONOMY_LUNG = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_LUNG")
MARKER_LIST_PATH_CELLTAXONOMY_PROSTATE = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_PROSTATE")

MARKER_LIST_PATH_GSEA_C8_LIVER = os.environ.get("MARKER_LIST_PATH_GSEA_C8_LIVER")
MARKER_LIST_PATH_GSEA_C8_LUNG  = os.environ.get("MARKER_LIST_PATH_GSEA_C8_LUNG")

REFERENCE_DIRECTORY = os.environ.get("REFERENCE_DIRECTORY", "")
REFERENCE_COUNT_FILE = os.environ.get("REFERENCE_COUNT_FILE", "RNA_rawcounts_matrix.rds")
REFERENCE_METADATA_FILE = os.environ.get("REFERENCE_METADATA_FILE", "metadata.csv")


MARKER_LIST_PATHS = {
    ("CellMarker2", "Lung"): MARKER_LIST_PATH_CELLMARKER2_LUNG,
    ("CellMarker2", "Liver"): MARKER_LIST_PATH_CELLMARKER2_LIVER,
    ("CellMarker2", "Breast"): MARKER_LIST_PATH_CELLMARKER2_BREAST,
    ("CellMarker2", "Prostate"): MARKER_LIST_PATH_CELLMARKER2_PROSTATE,
    ("CellMarker2", "Bladder"): MARKER_LIST_PATH_CELLMARKER2_BLADDER,
    ("CellTaxonomy", "Lung"): MARKER_LIST_PATH_CELLTAXONOMY_LUNG,
    ("CellTaxonomy", "Liver"): MARKER_LIST_PATH_CELLTAXONOMY_LIVER,
    ("CellTaxonomy", "Breast"): MARKER_LIST_PATH_CELLTAXONOMY_BREAST,
    ("CellTaxonomy", "Prostate"): MARKER_LIST_PATH_CELLTAXONOMY_PROSTATE,
    ("CellTaxonomy", "Bladder"): MARKER_LIST_PATH_CELLTAXONOMY_BLADDER,
    ("GSEA", "Lung"): MARKER_LIST_PATH_GSEA_C8_LUNG,
    ("GSEA", "Liver"): MARKER_LIST_PATH_GSEA_C8_LIVER,
}


@app.route("/upload_reference", methods=["POST"])
def upload_reference():
    if "reference_file" not in request.files:
        return jsonify({"error": "No file provided"}), 400

    file = request.files["reference_file"]
    if file.filename == "":
        return jsonify({"error": "No file selected"}), 400

    if state.job_id is None:
        state.job_id = f"job_{int(time.time())}"

    job_dir = os.path.join(WEBTOOL_JOB_DIR, state.job_id, "custom_reference")
    os.makedirs(job_dir, exist_ok=True)

    save_path = os.path.join(job_dir, file.filename)
    file.save(save_path)

    state.custom_reference_path = save_path

    return jsonify({"status": "success", "filename": file.filename})


@app.route("/run_CARD", methods=["POST"])
def run_CARD():
    data = request.get_json(silent=True)
    if state.job_id is None:
        state.job_id = f"job_{int(time.time())}"
    job_id = state.job_id
    job_dir = os.path.join(WEBTOOL_JOB_DIR, job_id, "card")
    os.makedirs(job_dir, exist_ok=True)

    coords_path = os.path.join(job_dir, "coords.csv")
    state.coords_df[["barcode", "x", "y"]].to_csv(coords_path, index=False)

    min_count_gene = float(data.get("min_count_gene"))
    min_count_spot = float(data.get("min_count_spot"))
    min_markers = int(data.get("min_markers", 3))
    topK = int(data.get("topK", 50))

    annotationMethod = data.get("annotationMethod")
    tissueType = data.get("tissueType")

    if annotationMethod == "CustomReference":
        marker_list_path = state.custom_reference_path
    else:
        marker_list_path = MARKER_LIST_PATHS[(annotationMethod, tissueType)]

    if state.h5_is_10x:
        payload = {
            "format": "10x_h5",
            "h5_path": state.h5_path,
            "read_barcodes": state.barcode_list,
            "coords_path": coords_path,
            "job_id": job_id,
            "min_count_gene": min_count_gene or 100,
            "min_count_spot": min_count_spot or 5,
            "min_markers": min_markers,
            "topK": topK,
            "markerList": marker_list_path,
        }
    else:
        sparse_mat = csc_matrix(state.gene_matrix)
        mtx_path = os.path.join(job_dir, "counts.mtx")
        genes_path = os.path.join(job_dir, "genes.tsv")
        barcodes_path = os.path.join(job_dir, "barcodes.tsv")

        mmwrite(mtx_path, sparse_mat)
        with open(genes_path, "w") as f:
            for g in state.gene_names:
                f.write(f"{g}\t{g}\n")
        with open(barcodes_path, "w") as f:
            for b in state.barcode_list:
                f.write(b + "\n")

        payload = {
            "format": "mtx",
            "mtx_path": mtx_path,
            "genes_path": genes_path,
            "barcodes_path": barcodes_path,
            "coords_path": coords_path,
            "job_id": job_id,
            "min_count_gene": min_count_gene or 100,
            "min_count_spot": min_count_spot or 5,
            "min_markers": min_markers,
            "markerList": marker_list_path,
        }

    try:
        r = requests.post(f"{R_URL}/run_CARD", json=payload, timeout=2600)
    except Exception as req_err:
        return jsonify({"error": str(req_err)}), 500

    try:
        data = r.json()
        state.gene_expression_csv = data.get("geneExpressionPath")
    except Exception:
        data = {"error": r.text or f"R API returned status {r.status_code}"}
    if not r.ok:
        return jsonify(data), r.status_code
    return jsonify(data)


@app.route("/download_latent_genes", methods=["GET"])
def download_latent_genes():
    path = getattr(state, "gene_expression_csv", None)
    if not path or not os.path.exists(path):
        return jsonify({"error": "No gene expression data available"}), 404
    return send_file(path, mimetype="text/csv", as_attachment=True, download_name="latent_component_genes.csv")


@app.route("/CODA_transform", methods=["POST"])
def CODA_transform():
    data = request.get_json(silent=True)
    proportions = data.get("proportions")
    cell_types = data.get("cell_types")

    proportions_df = pd.DataFrame(np.array(proportions, dtype=np.float64), columns=cell_types)
    proportions_df = proportions_df.T.groupby(level=0).sum().T
    cell_types = proportions_df.columns.tolist()
    X = proportions_df.values

    method = data.get("method", "CLR")

    X = multi_replace(X)

    if method == "CLR":
        X_transformed = clr(X)
    elif method == "ALR":
        X_transformed = alr(X)
    else:
        X_transformed = ilr(X)

    return jsonify({"transformed": X_transformed.tolist(), "cell_types": cell_types})


@app.route("/CODA_correlation", methods=["POST"])
def CODA_correlation():
    data = request.get_json(silent=True)
    X_transform = data.get("X_transform")
    cell_types = data.get("cell_types")
    x = data.get("x")
    y = data.get("y")
    coords = np.column_stack([x, y]).astype(np.float64)

    X_transform = np.array(X_transform, dtype=np.float64)

    df_transform = pd.DataFrame(X_transform, columns=cell_types)
    spearman_corr_matrix = df_transform.corr(method="spearman")

    spatial_weights = KNN.from_array(coords, k=6)
    spatial_weights.transform = "r"

    morans = {}
    for cell_type in cell_types:
        values = df_transform[cell_type].values
        moran_result = Moran(values, spatial_weights, permutations=999)
        morans[cell_type] = {
            "I": float(moran_result.I),
            "p_value": float(moran_result.p_sim),
        }

    return jsonify(
        {
            "spearman_corr_matrix": spearman_corr_matrix.values.tolist(),
            "cell_types": cell_types,
            "morans_i": morans,
        }
    )


@app.route("/compute_cell_cluster_composition", methods=["POST"])
def compute_cell_cluster_composition():
    data = request.get_json(silent=True)

    barcodes = data.get("barcodes")
    theta = data.get("theta")
    cell_types = data.get("cell_types")

    theta_dataframe = pd.DataFrame(theta, index=barcodes, columns=cell_types)

    bc_to_cluster = {}
    for barcode in barcodes:
        key = norm_barcode(barcode)
        if key in state.barcode_to_cluster:
            bc_to_cluster[barcode] = state.barcode_to_cluster[key]

    barcode_match = [barcode for barcode in barcodes if barcode in bc_to_cluster]

    theta_cleaned = theta_dataframe.loc[barcode_match,]
    clusters_series = pd.Series({barcode: bc_to_cluster[barcode] for barcode in barcode_match})

    composition = {}
    for cluster, barcodes in clusters_series.groupby(clusters_series):
        cluster_theta = theta_cleaned.loc[barcodes.index]
        mean_proportions = cluster_theta.mean(axis=0)

        composition[str(cluster)] = {"num_spots": len(cluster_theta), "proportions": mean_proportions.tolist()}

    spot_dominant = theta_cleaned.idxmax(axis=1).to_dict()

    return jsonify({"status": "success", "composition": composition, "spot_dominant_type": spot_dominant, "cell_types": cell_types})
