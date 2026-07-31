from __future__ import annotations

import json
import os
import threading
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

MARKER_LIST_PATH_CELLMARKER2_LUNG = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_LUNG")
MARKER_LIST_PATH_CELLMARKER2_LIVER = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_LIVER")
MARKER_LIST_PATH_CELLMARKER2_COLON = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_COLON")
MARKER_LIST_PATH_CELLMARKER2_BRAIN = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_BRAIN")
MARKER_LIST_PATH_CELLMARKER2_KIDNEY = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_KIDNEY")
MARKER_LIST_PATH_CELLMARKER2_STOMACH = os.environ.get("MARKER_LIST_PATH_CELLMARKER2_STOMACH")

MARKER_LIST_PATH_CELLTAXONOMY_LUNG = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_LUNG")
MARKER_LIST_PATH_CELLTAXONOMY_LIVER = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_LIVER")
MARKER_LIST_PATH_CELLTAXONOMY_COLON = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_COLON")
MARKER_LIST_PATH_CELLTAXONOMY_BRAIN = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_BRAIN")
MARKER_LIST_PATH_CELLTAXONOMY_BREAST = os.environ.get("MARKER_LIST_PATH_CELLTAXONOMY_BREAST")

MARKER_LIST_PATH_GSEA_C8_LUNG = os.environ.get("MARKER_LIST_PATH_GSEA_C8_LUNG")
MARKER_LIST_PATH_GSEA_C8_LIVER = os.environ.get("MARKER_LIST_PATH_GSEA_C8_LIVER")
MARKER_LIST_PATH_GSEA_C8_COLON = os.environ.get("MARKER_LIST_PATH_GSEA_C8_COLON")
MARKER_LIST_PATH_GSEA_C8_BRAIN = os.environ.get("MARKER_LIST_PATH_GSEA_C8_BRAIN")
MARKER_LIST_PATH_GSEA_C8_KIDNEY = os.environ.get("MARKER_LIST_PATH_GSEA_C8_KIDNEY")
MARKER_LIST_PATH_GSEA_C8_STOMACH = os.environ.get("MARKER_LIST_PATH_GSEA_C8_STOMACH")
MARKER_LIST_PATH_GSEA_C8_HEART = os.environ.get("MARKER_LIST_PATH_GSEA_C8_HEART")
MARKER_LIST_PATH_GSEA_C8_PANCREAS = os.environ.get("MARKER_LIST_PATH_GSEA_C8_PANCREAS")
MARKER_LIST_PATH_GSEA_C8_OVARY = os.environ.get("MARKER_LIST_PATH_GSEA_C8_OVARY")
MARKER_LIST_PATH_GSEA_C8_MUSCLE = os.environ.get("MARKER_LIST_PATH_GSEA_C8_MUSCLE")
MARKER_LIST_PATH_GSEA_C8_EYE = os.environ.get("MARKER_LIST_PATH_GSEA_C8_EYE")
MARKER_LIST_PATH_GSEA_C8_PLACENTA = os.environ.get("MARKER_LIST_PATH_GSEA_C8_PLACENTA")
MARKER_LIST_PATH_GSEA_C8_ADRENAL = os.environ.get("MARKER_LIST_PATH_GSEA_C8_ADRENAL")


MARKER_LIST_PATHS = {
    ("CellMarker2", "Lung"): MARKER_LIST_PATH_CELLMARKER2_LUNG,
    ("CellMarker2", "Liver"): MARKER_LIST_PATH_CELLMARKER2_LIVER,
    ("CellMarker2", "Colon"): MARKER_LIST_PATH_CELLMARKER2_COLON,
    ("CellMarker2", "Brain"): MARKER_LIST_PATH_CELLMARKER2_BRAIN,
    ("CellMarker2", "Kidney"): MARKER_LIST_PATH_CELLMARKER2_KIDNEY,
    ("CellMarker2", "Stomach"): MARKER_LIST_PATH_CELLMARKER2_STOMACH,
    ("CellTaxonomy", "Lung"): MARKER_LIST_PATH_CELLTAXONOMY_LUNG,
    ("CellTaxonomy", "Liver"): MARKER_LIST_PATH_CELLTAXONOMY_LIVER,
    ("CellTaxonomy", "Colon"): MARKER_LIST_PATH_CELLTAXONOMY_COLON,
    ("CellTaxonomy", "Brain"): MARKER_LIST_PATH_CELLTAXONOMY_BRAIN,
    ("CellTaxonomy", "Breast"): MARKER_LIST_PATH_CELLTAXONOMY_BREAST,
    ("GSEA", "Lung"): MARKER_LIST_PATH_GSEA_C8_LUNG,
    ("GSEA", "Liver"): MARKER_LIST_PATH_GSEA_C8_LIVER,
    ("GSEA", "Colon"): MARKER_LIST_PATH_GSEA_C8_COLON,
    ("GSEA", "Brain"): MARKER_LIST_PATH_GSEA_C8_BRAIN,
    ("GSEA", "Kidney"): MARKER_LIST_PATH_GSEA_C8_KIDNEY,
    ("GSEA", "Stomach"): MARKER_LIST_PATH_GSEA_C8_STOMACH,
    ("GSEA", "Heart"): MARKER_LIST_PATH_GSEA_C8_HEART,
    ("GSEA", "Pancreas"): MARKER_LIST_PATH_GSEA_C8_PANCREAS,
    ("GSEA", "Ovary"): MARKER_LIST_PATH_GSEA_C8_OVARY,
    ("GSEA", "Muscle"): MARKER_LIST_PATH_GSEA_C8_MUSCLE,
    ("GSEA", "Eye"): MARKER_LIST_PATH_GSEA_C8_EYE,
    ("GSEA", "Placenta"): MARKER_LIST_PATH_GSEA_C8_PLACENTA,
    ("GSEA", "Adrenal"): MARKER_LIST_PATH_GSEA_C8_ADRENAL,
}

card_jobs = {}


def set_card_job(job_id, **updates):
    job = card_jobs.setdefault(job_id, {})
    job.update(updates)


def monitor_card_r_progress(job_id, progress_path, stop_event):
    last_mtime = None
    while not stop_event.is_set():
        if os.path.exists(progress_path):
            mtime = os.path.getmtime(progress_path)
            if mtime != last_mtime:
                last_mtime = mtime
                try:
                    with open(progress_path, "r") as f:
                        progress = json.load(f)
                    set_card_job(
                        job_id,
                        progress=int(progress.get("progress", 45)),
                        stage=progress.get("stage", "Running CARD in R"),
                    )
                except Exception:
                    pass
        time.sleep(1)


def write_card_inputs(job_dir, min_count_gene, requested_barcodes=None):
    sparse_mat = csc_matrix(state.gene_matrix)
    selected_barcodes = list(state.barcode_list)

    if requested_barcodes:
        requested_set = {
            norm_barcode(barcode)
            for barcode in requested_barcodes
        }

        selected_indices = [
            index
            for index, barcode in enumerate(state.barcode_list)
            if norm_barcode(barcode) in requested_set
        ]

        if not selected_indices:
            raise ValueError("No ROI barcodes matched the expression matrix.")

        selected_barcodes = [
            state.barcode_list[index]
            for index in selected_indices
        ]

        sparse_mat = sparse_mat[:, selected_indices]

    selected_set = {
        norm_barcode(barcode)
        for barcode in selected_barcodes
    }
    selected_coords = state.coords_df[
        state.coords_df["barcode"]
        .astype(str)
        .map(norm_barcode)
        .isin(selected_set)
    ].copy()

    gene_counts = np.asarray(sparse_mat.sum(axis=1)).ravel()
    gene_keep = np.where(gene_counts >= min_count_gene)[0]
    if gene_keep.size == 0:
        raise ValueError("No genes passed the CARD gene filters.")

    sparse_mat = sparse_mat[gene_keep, :].tocsc()

    mtx_path = os.path.join(job_dir, "counts.mtx")
    genes_path = os.path.join(job_dir, "genes.tsv")
    barcodes_path = os.path.join(job_dir, "barcodes.tsv")
    coords_path = os.path.join(job_dir, "coords.csv")

    mmwrite(mtx_path, sparse_mat)
    with open(genes_path, "w") as f:
        for gene_idx in gene_keep:
            gene = state.gene_names[gene_idx]
            f.write(f"{gene}\t{gene}\n")
    with open(barcodes_path, "w") as f:
        for barcode in selected_barcodes:
            f.write(barcode + "\n")

    selected_coords[["barcode", "x", "y"]].to_csv(coords_path, index=False)

    return mtx_path, genes_path, barcodes_path, coords_path


def build_card_payload(job_id, job_dir, data, mtx_path, genes_path, barcodes_path, coords_path):
    min_count_gene = float(data.get("min_count_gene") or 100)
    min_count_spot = float(data.get("min_count_spot") or 5)
    min_markers = int(data.get("min_markers", 20))
    topK = int(data.get("topK", 50))
    deconvolution_mode = data.get("deconvolutionMode", "MarkerReference")
    annotationMethod = data.get("annotationMethod")
    tissueType = data.get("tissueType")

    payload = {
        "format": "mtx",
        "mtx_path": mtx_path,
        "genes_path": genes_path,
        "barcodes_path": barcodes_path,
        "coords_path": coords_path,
        "job_id": job_id,
        "min_count_gene": min_count_gene,
        "min_count_spot": min_count_spot,
        "min_markers": min_markers,
        "topK": topK,
        "deconvolutionMode": deconvolution_mode,
        "annotationMethod": annotationMethod,
        "tissueType": tissueType,
    }

    if deconvolution_mode == "MarkerReference":
        if annotationMethod == "CustomReference":
            marker_list_path = state.custom_reference_path
        else:
            marker_list_path = MARKER_LIST_PATHS[(annotationMethod, tissueType)]
        payload["markerList"] = marker_list_path

    elif deconvolution_mode == "scRNAseqReference":
        ref_dir = state.reference_scrnaseq_dir
        if not ref_dir or not os.path.isfile(os.path.join(ref_dir, "counts.mtx")):
            raise ValueError("Please upload a counts file first.")
        if not os.path.isfile(os.path.join(ref_dir, "meta.csv")):
            raise ValueError("Please upload a metadata file first.")

        barcode_varname = (data.get("scBarcodeColumn") or "").strip()
        ct_varname = (data.get("scCellTypeColumn") or "").strip()
        sample_varname = (data.get("scSampleColumn") or "").strip()
        if not barcode_varname or not ct_varname or not sample_varname:
            raise ValueError("Please provide barcode, cell type, and sample column names.")

        payload.update({
            "sc_reference_dir": ref_dir,
            "barcode_varname": barcode_varname,
            "ct_varname": ct_varname,
            "sample_varname": sample_varname,
        })

    return payload


def run_CARD_job(job_id, data):
    try:
        set_card_job(job_id, status="running", progress=5, stage="Preparing input")

        if state.gene_matrix is None or not state.barcode_list:
            raise ValueError("Load expression data and apply QC first.")
        if state.coords_df is None:
            raise ValueError("Load spot coordinates first.")

        state.job_id = job_id
        job_dir = os.path.join(WEBTOOL_JOB_DIR, job_id, "card")
        os.makedirs(job_dir, exist_ok=True)

        min_count_gene = float(data.get("min_count_gene") or 100)

        set_card_job(job_id, progress=15, stage="Filtering genes")
        mtx_path, genes_path, barcodes_path, coords_path = write_card_inputs(
            job_dir,
            min_count_gene,
            requested_barcodes=data.get("barcodes"),
        )

        set_card_job(job_id, progress=30, stage="Writing filtered matrix")
        payload = build_card_payload(
            job_id, job_dir, data, mtx_path, genes_path, barcodes_path, coords_path
        )

        set_card_job(job_id, progress=45, stage="Running CARD in R")

        progress_path = os.path.join(job_dir, "r_progress.json")
        stop_event = threading.Event()
        monitor_thread = threading.Thread(
            target=monitor_card_r_progress,
            args=(job_id, progress_path, stop_event),
            daemon=True,
        )
        monitor_thread.start()

        try:
            r = requests.post(f"{R_URL}/run_CARD", json=payload, timeout=2600)
        except requests.exceptions.RequestException as exc:
            raise ValueError(f"CARD R service failed before returning a response: {exc}")
        finally:
            stop_event.set()
            monitor_thread.join(timeout=1)

        try:
            response = r.json()
        except Exception:
            raise ValueError("CARD R service returned a non-JSON response.")

        if r.status_code != 200 or response.get("error"):
            raise ValueError(response.get("error", "CARD deconvolution failed"))

        set_card_job(job_id, progress=90, stage="Finalizing results")
        state.gene_expression_csv = response.get("geneExpressionPath")
        set_card_job(
            job_id,
            theta_path=response.get("thetaPath"),
            spots_path=response.get("spotsPath"),
        )

        set_card_job(
            job_id,
            status="complete",
            progress=100,
            stage="Complete",
            result=response,
        )

    except Exception as exc:
        set_card_job(
            job_id,
            status="error",
            progress=100,
            stage="Error",
            error=str(exc),
        )


@app.route("/upload_reference", methods=["POST"])
def upload_reference():
    reference_type = request.form.get("reference_type", "marker")

    if reference_type == "scrnaseq":
        if state.job_id is None:
            state.job_id = f"job_{int(time.time())}"

        ref_dir = os.path.join(WEBTOOL_JOB_DIR, state.job_id, "custom_scrnaseq_reference")
        os.makedirs(ref_dir, exist_ok=True)
        state.reference_scrnaseq_dir = ref_dir

        part = request.form.get("scrnaseq_part")

        if part == "counts":
            f = request.files.get("sc_counts_file")
            if not f or f.filename == "":
                return jsonify({"error": "No counts file selected."}), 400

            path = os.path.join(ref_dir, f.filename)
            f.save(path)

            sep = "," if ".csv" in f.filename.lower() else "\t"
            df = pd.read_csv(path, sep=sep, index_col=0, compression="gzip" if path.endswith(".gz") else None)
            mat = csc_matrix(df.to_numpy(dtype=np.float64))

            mmwrite(os.path.join(ref_dir, "counts.mtx"), mat)
            with open(os.path.join(ref_dir, "genes.tsv"), "w") as out:
                for gene in df.index.astype(str):
                    out.write(f"{gene}\t{gene}\n")
            with open(os.path.join(ref_dir, "barcodes.tsv"), "w") as out:
                for bc in df.columns.astype(str):
                    out.write(f"{bc}\n")

            cache = os.path.join(ref_dir, "reference_cache.rds")
            if os.path.exists(cache):
                os.remove(cache)

            return jsonify({"status": "success", "filename": f.filename})

        if part == "meta":
            f = request.files.get("sc_meta_file")
            if not f or f.filename == "":
                return jsonify({"error": "No metadata file selected."}), 400

            path = os.path.join(ref_dir, f.filename)
            f.save(path)

            sep = "," if ".csv" in f.filename.lower() else "\t"
            meta_path = os.path.join(ref_dir, "meta.csv")
            pd.read_csv(path, sep=sep, compression="gzip" if path.endswith(".gz") else None).to_csv(meta_path, index=False)

            cache = os.path.join(ref_dir, "reference_cache.rds")
            if os.path.exists(cache):
                os.remove(cache)

            return jsonify({"status": "success", "filename": f.filename})

        return jsonify({"error": "Unknown scrnaseq upload type."}), 400

    else:

        if "reference_file" not in request.files:
            return jsonify({"error": "No file provided"}), 400

        file = request.files["reference_file"]
        if file.filename == "":
            return jsonify({"error": "No file selected"}), 400
        if file.filename.lower().endswith((".rdata", ".rda")):
            return jsonify({"error": "RData uploads are not supported for custom marker references. Use .csv, .csv.gz, or .rds files."}), 400

        if state.job_id is None:
            state.job_id = f"job_{int(time.time())}"

        job_dir = os.path.join(WEBTOOL_JOB_DIR, state.job_id, "custom_reference")
        os.makedirs(job_dir, exist_ok=True)

        save_path = os.path.join(job_dir, file.filename)
        file.save(save_path)

        state.custom_reference_path = save_path

        return jsonify({"status": "success", "filename": file.filename})


@app.route("/run_CARD/start", methods=["POST"])
def run_CARD_start():
    data = request.get_json(silent=True) or {}
    if state.gene_matrix is None or not state.barcode_list:
        return jsonify({"error": "Load expression data and apply QC first."}), 400
    if state.coords_df is None:
        return jsonify({"error": "Load spot coordinates first."}), 400

    job_id = f"job_{int(time.time() * 1000)}"
    card_jobs[job_id] = {
        "status": "running",
        "progress": 0,
        "stage": "Queued",
    }

    thread = threading.Thread(target=run_CARD_job, args=(job_id, data), daemon=True)
    thread.start()

    return jsonify({"job_id": job_id})


@app.route("/run_CARD/status/<job_id>", methods=["GET"])
def run_CARD_status(job_id):
    job = card_jobs.get(job_id)
    if not job:
        return jsonify({"error": "Unknown CARD job."}), 404
    return jsonify(job)


@app.route("/download_latent_genes", methods=["GET"])
def download_latent_genes():
    path = getattr(state, "gene_expression_csv", None)
    if not path or not os.path.exists(path):
        return jsonify({"error": "No gene expression data available"}), 404
    return send_file(path, mimetype="text/csv", as_attachment=True, download_name="latent_component_genes.csv")


def load_card_theta_for_job(job_id):
    job = card_jobs.get(job_id, {})
    theta_path = job.get("theta_path") or (job.get("result") or {}).get("thetaPath")
    spots_path = job.get("spots_path") or (job.get("result") or {}).get("spotsPath")
    result = job.get("result") or {}

    if not theta_path or not os.path.exists(theta_path):
        raise ValueError("CARD theta file is not available. Re-run deconvolution.")
    if not spots_path or not os.path.exists(spots_path):
        raise ValueError("CARD spot file is not available. Re-run deconvolution.")

    theta_raw = pd.read_csv(theta_path)
    spots_df = pd.read_csv(spots_path)

    barcodes = theta_raw["barcode"].astype(str).tolist()
    theta_df = theta_raw.drop(columns=["barcode"])

    topic_types = result.get("topicTypes") or theta_df.columns.tolist()
    theta_df.columns = topic_types
    theta_df = theta_df.T.groupby(level=0).sum().T
    theta_df.index = barcodes

    return theta_df, spots_df


@app.route("/CARD_proportion/<job_id>", methods=["GET"])
def CARD_proportion(job_id):
    cell_type = request.args.get("cell_type")
    if not cell_type:
        return jsonify({"error": "Missing cell_type."}), 400

    try:
        theta_df, spots_df = load_card_theta_for_job(job_id)
        if cell_type not in theta_df.columns:
            return jsonify({"error": f"Unknown CARD cell type: {cell_type}"}), 404

        value_map = theta_df[cell_type].to_dict()
        barcodes = spots_df["barcode"].astype(str).tolist()
        values = spots_df["barcode"].astype(str).map(value_map).to_numpy(dtype=float)

        return jsonify({
            "status": "success",
            "job_id": job_id,
            "cell_type": cell_type,
            "barcode": barcodes,
            "x": spots_df["x"].astype(float).tolist(),
            "y": spots_df["y"].astype(float).tolist(),
            "value": values.tolist(),
        })
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


@app.route("/export_CARD_results/<job_id>", methods=["GET"])
def export_CARD_results(job_id):
    try:
        theta_df, spots_df = load_card_theta_for_job(job_id)

        export_df = spots_df[["barcode", "x", "y"]].copy()
        theta_export = theta_df.copy()
        theta_export.insert(0, "barcode", theta_export.index)
        export_df = export_df.merge(theta_export, on="barcode", how="left")

        export_path = os.path.join(WEBTOOL_JOB_DIR, job_id, "card", "card_deconvolution_results.csv")
        os.makedirs(os.path.dirname(export_path), exist_ok=True)
        export_df.to_csv(export_path, index=False)

        return send_file(
            export_path,
            mimetype="text/csv",
            as_attachment=True,
            download_name="deconvolution_results.csv",
        )
    except Exception as exc:
        return jsonify({"error": str(exc)}), 500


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
    data = request.get_json(silent=True) or {}
    job_id = data.get("job_id")
    method = data.get("method", "CLR")

    if job_id:
        try:
            theta_df, spots_df = load_card_theta_for_job(job_id)
            cell_types = theta_df.columns.tolist()

            X = multi_replace(theta_df.values.astype(np.float64))
            if method == "CLR":
                X_transform = clr(X)
            elif method == "ALR":
                X_transform = alr(X)
            else:
                X_transform = ilr(X)

            df_transform = pd.DataFrame(X_transform, columns=cell_types)
            spearman_corr_matrix = df_transform.corr(method="spearman")

            coords = spots_df[["x", "y"]].to_numpy(dtype=np.float64)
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

            return jsonify({
                "spearman_corr_matrix": spearman_corr_matrix.values.tolist(),
                "cell_types": cell_types,
                "morans_i": morans,
            })
        except Exception as exc:
            return jsonify({"error": str(exc)}), 500

    X_transform = data.get("X_transform")
    cell_types = data.get("cell_types")
    x = data.get("x")
    y = data.get("y")
    if X_transform is None or cell_types is None or x is None or y is None:
        return jsonify({"error": "Missing CARD job_id or CoDA inputs."}), 400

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
    data = request.get_json(silent=True) or {}
    job_id = data.get("job_id")

    if not state.barcode_to_cluster:
        return jsonify({"error": "Run a clustering method before computing per-cluster composition."}), 409

    if job_id:
        try:
            theta_dataframe, spots_df = load_card_theta_for_job(job_id)
            barcodes = spots_df["barcode"].astype(str).tolist()
        except Exception as exc:
            return jsonify({"error": str(exc)}), 500
    else:
        barcodes = data.get("barcodes")
        theta = data.get("theta")
        cell_types = data.get("cell_types")
        if barcodes is None or theta is None or cell_types is None:
            return jsonify({"error": "Missing CARD job_id or composition inputs."}), 400
        theta_dataframe = pd.DataFrame(theta, index=barcodes, columns=cell_types)
        theta_dataframe = theta_dataframe.T.groupby(level=0).sum().T

    bc_to_cluster = {}
    for barcode in barcodes:
        key = norm_barcode(barcode)
        if key in state.barcode_to_cluster:
            bc_to_cluster[barcode] = state.barcode_to_cluster[key]

    barcode_match = [barcode for barcode in barcodes if barcode in bc_to_cluster]
    theta_cleaned = theta_dataframe.loc[barcode_match, :]
    clusters_series = pd.Series({barcode: bc_to_cluster[barcode] for barcode in barcode_match})

    composition = {}
    for cluster, cluster_barcodes in clusters_series.groupby(clusters_series):
        cluster_theta = theta_cleaned.loc[cluster_barcodes.index]
        mean_proportions = cluster_theta.mean(axis=0)
        composition[str(cluster)] = {
            "num_spots": len(cluster_theta),
            "proportions": mean_proportions.tolist(),
        }

    spot_dominant = theta_cleaned.idxmax(axis=1).to_dict()

    return jsonify({
        "status": "success",
        "composition": composition,
        "spot_dominant_type": spot_dominant,
        "cell_types": theta_dataframe.columns.tolist(),
    })
