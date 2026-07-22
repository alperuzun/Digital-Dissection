from __future__ import annotations

import os
import threading
import time

import requests
import numpy as np
from flask import jsonify, request
from scipy.io import mmwrite
from scipy.sparse import csc_matrix

from app_ctx import app
from config import R_URL, WEBTOOL_JOB_DIR
from state import norm_barcode, state

banksy_jobs = {}


def set_banksy_job(job_id, **updates):
    job = banksy_jobs.setdefault(job_id, {})
    job.update(updates)


def run_banksy_job(job_id, data):
    try:
        set_banksy_job(job_id, status="running", progress=5, stage="Preparing input")

        algo = data.get("algo", "leiden")
        lambda_value = data.get("lambda", 0.2)
        k_geom = data.get("k_geom", 15)
        resolution = data.get("resolution", 0.5)
        k_neighbors = data.get("k_neighbors", 50)
        use_agf = data.get("use_agf", False)
        variable_genes = data.get("variable_genes", 2000)
        seed = data.get("seed", 42)
        min_spots_per_gene = int(data.get("banksy_min_spots_per_gene", 50))
        min_counts_per_gene = int(data.get("banksy_min_counts_per_gene", 0))

        state.job_id = job_id
        job_dir = os.path.join(WEBTOOL_JOB_DIR, state.job_id)
        cluster_job_dir = os.path.join(job_dir, "cluster_banksy")
        os.makedirs(cluster_job_dir, exist_ok=True)

        requested_barcodes = data.get("barcodes") or []
        selected_barcodes = list(state.barcode_list)
        selected_coords = state.coords_df
        sparse_mat = csc_matrix(state.gene_matrix)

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

            sparse_mat = sparse_mat[:, selected_indices]

        coords_path = os.path.join(cluster_job_dir, "coords.csv")
        selected_coords[["barcode", "x", "y"]].to_csv(
            coords_path,
            index=False
        )

        payload = {
            "coords_path": coords_path,
            "algo": algo,
            "lambda": lambda_value,
            "k_geom": k_geom,
            "resolution": resolution,
            "k_neighbors": k_neighbors,
            "use_agf": use_agf,
            "variable_genes": variable_genes,
            "seed": seed,
            "job_id": state.job_id,
        }

        set_banksy_job(job_id, progress=15, stage="Filtering genes")
        
        mtx_path = os.path.join(cluster_job_dir, "counts.mtx")
        genes_path = os.path.join(cluster_job_dir, "genes.tsv")
        barcodes_path = os.path.join(cluster_job_dir, "barcodes.tsv")

        detected = np.asarray((sparse_mat > 0).sum(axis=1)).ravel()
        total_counts = np.asarray(sparse_mat.sum(axis=1)).ravel()

        gene_keep = np.where(
            (detected >= min_spots_per_gene) &
            (total_counts >= min_counts_per_gene)
        )[0]

        if gene_keep.size == 0:
            raise ValueError("No genes passed the BANKSY gene filters.")

        sparse_mat = sparse_mat[gene_keep, :]

        set_banksy_job(job_id, progress=25, stage="Writing filtered matrix")

        mmwrite(mtx_path, sparse_mat)
        with open(genes_path, "w") as f:
            for gene_idx in gene_keep:
                gene = state.gene_names[gene_idx]
                f.write(f"{gene}\t{gene}\n")
        with open(barcodes_path, "w") as f:
            for barcode in selected_barcodes:
                f.write(barcode + "\n")

        payload.update(
            {
                "format": "mtx",
                "mtx_path": mtx_path,
                "genes_path": genes_path,
                "barcodes_path": barcodes_path,
            }
        )

        set_banksy_job(job_id, progress=40, stage="Running BANKSY in R")

        try:
            r = requests.post(f"{R_URL}/cluster_banksy", json=payload, timeout=3600)
        except requests.exceptions.RequestException as exc:
            raise ValueError(f"BANKSY R service failed before returning a response: {exc}") from exc

        try:
            response = r.json()
        except Exception as exc:
            raise ValueError("BANKSY R service returned a non-JSON response.") from exc

        if r.status_code != 200 or "error" in response:
            raise ValueError(response.get("error", "BANKSY clustering failed"))

        set_banksy_job(job_id, progress=90, stage="Finalizing results")

        spots = response["spots"]

        if not data.get("roi_only", False):
            state.barcode_to_cluster = {
                norm_barcode(barcode): str(cluster)
                for barcode, cluster in zip(
                    spots["barcode"],
                    spots["cluster"]
                )
            }

        set_banksy_job(
            job_id,
            status="complete",
            progress=100,
            stage="Complete",
            result=response,
        )

    except Exception as exc:
        set_banksy_job(
            job_id,
            status="error",
            progress=100,
            stage="Error",
            error=str(exc),
        )


@app.route("/run_cluster_banksy/start", methods=["POST"])
def cluster_banksy_start():
    data = request.get_json(silent=True) or {}
    job_id = f"job_{int(time.time())}"

    banksy_jobs[job_id] = {
        "status": "running",
        "progress": 0,
        "stage": "Queued",
    }

    thread = threading.Thread(target=run_banksy_job, args=(job_id, data), daemon=True)
    thread.start()

    return jsonify({"job_id": job_id})


@app.route("/run_cluster_banksy/status/<job_id>", methods=["GET"])
def cluster_banksy_status(job_id):
    job = banksy_jobs.get(job_id)
    if not job:
        return jsonify({"error": "Unknown BANKSY clustering job."}), 404
    return jsonify(job)
