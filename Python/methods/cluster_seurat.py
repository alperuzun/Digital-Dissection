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


@app.route("/run_cluster", methods=["POST"])
def cluster():
    data = request.get_json(silent=True) or {}
    method = data.get("clusterMethod", 1)
    resolution = data.get("resolution", 0.5)
    ncells = data.get("ncells", 50000)
    seed = data.get("seed", 42)

    state.job_id = f"job_{int(time.time())}"
    job_dir = os.path.join(WEBTOOL_JOB_DIR, state.job_id)
    cluster_job_dir = os.path.join(job_dir, "cluster")
    os.makedirs(cluster_job_dir, exist_ok=True)

    coords_path = os.path.join(cluster_job_dir, "coords.csv")
    state.coords_df[["barcode", "x", "y"]].to_csv(coords_path, index=False)

    if state.h5_is_10x:
        payload = {
            "format": "10x_h5",
            "h5_path": state.h5_path,
            "coords_path": coords_path,
            "read_barcodes": state.barcode_list,
            "cluster_method": method,
            "resolution": resolution,
            "ncells": ncells,
            "seed": seed,
            "job_id": state.job_id,
        }
    else:
        sparse_mat = csc_matrix(state.gene_matrix)
        mtx_path = os.path.join(cluster_job_dir, "counts.mtx")
        genes_path = os.path.join(cluster_job_dir, "genes.tsv")
        barcodes_path = os.path.join(cluster_job_dir, "barcodes.tsv")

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
            "cluster_method": method,
            "resolution": resolution,
            "ncells": ncells,
            "seed": seed,
            "job_id": state.job_id,
        }

    r = requests.post(f"{R_URL}/cluster", json=payload, timeout=600)
    response = r.json()

    if r.status_code != 200 or "error" in response:
        return jsonify(response), r.status_code or 500

    spots = response["spots"]
    state.barcode_to_cluster = {norm_barcode(barcode): str(cluster) for barcode, cluster in zip(spots["barcode"], spots["cluster"])}

    return jsonify(response)
