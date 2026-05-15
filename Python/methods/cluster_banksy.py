from __future__ import annotations

import os
import time

import requests
from flask import jsonify, request
from scipy.io import mmwrite
from scipy.sparse import csc_matrix

from app_ctx import app
from config import R_URL, WEBTOOL_JOB_DIR
from state import norm_barcode, state


@app.route("/run_cluster_banksy", methods=["POST"])
def cluster_banksy():
    data = request.get_json(silent=True) or {}
    algo = data.get("algo", "leiden")
    lambda_value = data.get("lambda", 0.2)
    k_geom = data.get("k_geom", 15)
    resolution = data.get("resolution", 0.5)
    k_neighbors = data.get("k_neighbors", 50)
    use_agf = data.get("use_agf", False)
    variable_genes = data.get("variable_genes", 2000)
    seed = data.get("seed", 42)

    state.job_id = f"job_{int(time.time())}"
    job_dir = os.path.join(WEBTOOL_JOB_DIR, state.job_id)
    cluster_job_dir = os.path.join(job_dir, "cluster_banksy")
    os.makedirs(cluster_job_dir, exist_ok=True)

    coords_path = os.path.join(cluster_job_dir, "coords.csv")
    state.coords_df[["barcode", "x", "y"]].to_csv(coords_path, index=False)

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

    if state.h5_is_10x:
        payload.update(
            {
                "format": "10x_h5",
                "h5_path": state.h5_path,
                "read_barcodes": state.barcode_list,
            }
        )
    else:
        sparse_mat = csc_matrix(state.gene_matrix)
        mtx_path = os.path.join(cluster_job_dir, "counts.mtx")
        genes_path = os.path.join(cluster_job_dir, "genes.tsv")
        barcodes_path = os.path.join(cluster_job_dir, "barcodes.tsv")

        mmwrite(mtx_path, sparse_mat)
        with open(genes_path, "w") as f:
            for gene in state.gene_names:
                f.write(f"{gene}\t{gene}\n")
        with open(barcodes_path, "w") as f:
            for barcode in state.barcode_list:
                f.write(barcode + "\n")

        payload.update(
            {
                "format": "mtx",
                "mtx_path": mtx_path,
                "genes_path": genes_path,
                "barcodes_path": barcodes_path,
            }
        )

    try:
        r = requests.post(f"{R_URL}/cluster_banksy", json=payload, timeout=1800)
    except requests.exceptions.RequestException as exc:
        return jsonify({"error": f"BANKSY R service failed before returning a response: {exc}"}), 502

    try:
        response = r.json()
    except Exception as exc:
        raise

    if r.status_code != 200 or "error" in response:
        return jsonify(response), r.status_code or 500

    spots = response["spots"]
    state.barcode_to_cluster = {
        norm_barcode(barcode): str(cluster)
        for barcode, cluster in zip(spots["barcode"], spots["cluster"])
    }

    return jsonify(response)
