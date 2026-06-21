from __future__ import annotations

import numpy as np
from flask import jsonify, request
from scipy.sparse import issparse

from app_ctx import app
from state import norm_barcode, state

def as_1d_array(x):
    if issparse(x):
        return np.asarray(x.toarray()).ravel()
    return np.asarray(x).ravel()

def ensure_qc_metrics_original():
    if state.qc_total_counts_original is None:
        total_counts, features_per_barcode, percent_mitochondrial = compute_qc_metrics(
            state.gene_matrix_original,
            state.gene_names,
        )
        state.qc_total_counts_original = total_counts
        state.qc_features_per_barcode_original = features_per_barcode
        state.qc_percent_mitochondrial_original = percent_mitochondrial

    return (
        state.qc_total_counts_original,
        state.qc_features_per_barcode_original,
        state.qc_percent_mitochondrial_original,
    )

def set_active_qc_metrics_from_indices(keep_indices):
    state.qc_total_counts = state.qc_total_counts_original[keep_indices]
    state.qc_features_per_barcode = state.qc_features_per_barcode_original[keep_indices]
    state.qc_percent_mitochondrial = state.qc_percent_mitochondrial_original[keep_indices]

def compute_qc_metrics(matrix, gene_names):
    total_counts = as_1d_array(matrix.sum(axis=0))
    features_per_barcode = as_1d_array((matrix > 0).sum(axis=0))
    mitochondrial_mask = np.array([gene.upper().startswith("MT-") for gene in gene_names])
    mitochondrial_counts = as_1d_array(matrix[mitochondrial_mask].sum(axis=0))
    percent_mitochondrial = np.where(total_counts > 0, 100.0 * mitochondrial_counts / total_counts, 0.0)
    return total_counts, features_per_barcode, percent_mitochondrial

def compute_qc_mask_from_metrics(min_features, max_features, max_counts, max_percent_mt, total_counts, features_per_barcode, percent_mitochondrial):
    keep = (
        (features_per_barcode >= min_features) &
        (features_per_barcode <= max_features) &
        (total_counts <= max_counts) &
        (percent_mitochondrial <= max_percent_mt)
    )
    stats = {
        "low_feat": int((features_per_barcode < min_features).sum()),
        "high_feat": int((features_per_barcode > max_features).sum()),
        "high_counts": int((total_counts > max_counts).sum()),
        "high_mt": int((percent_mitochondrial > max_percent_mt).sum()),
    }
    return keep, stats


def compute_qc_mask(min_features, max_features, max_counts, max_percent_mt):
    total_counts, features_per_barcode, percent_mitochondrial = ensure_qc_metrics_original()
    return compute_qc_mask_from_metrics(min_features, max_features, max_counts, max_percent_mt, total_counts, features_per_barcode, percent_mitochondrial)


def apply_barcode_qc_filters(min_features, max_features, max_counts, max_percent_mt, apply_to_coords=True):
    matrix = state.gene_matrix_original
    barcodes = state.barcode_list_original

    keep, _ = compute_qc_mask(min_features, max_features, max_counts, max_percent_mt)
    keep_indices = np.where(keep)[0]

    state.gene_matrix = matrix[:, keep_indices]
    state.barcode_list = [barcodes[i] for i in keep_indices]
    state.libsize_per_barcode = as_1d_array(state.gene_matrix.sum(axis=0)).astype(float)
    set_active_qc_metrics_from_indices(keep_indices)

    state.barcode_to_idx = {norm_barcode(barcode): i for i, barcode in enumerate(state.barcode_list)}

    if apply_to_coords and state.coords_df_original is not None:
        kept_set = set(norm_barcode(barcode) for barcode in state.barcode_list)
        normalized_barcodes = state.coords_df_original["barcode"].astype(str).apply(norm_barcode)
        mask = normalized_barcodes.isin(kept_set)
        state.coords_df = state.coords_df_original[mask].reset_index(drop=True)


@app.route("/qc_preview", methods=["GET"])
def qc_preview():
    if state.gene_matrix_original is None or not state.barcode_list_original:
        return jsonify({"error": "Load the filtered matrix .h5 first"}), 400

    min_features = request.args.get("min_features", 500, type=int)
    max_features = request.args.get("max_features", 10000, type=int)
    max_counts = request.args.get("max_counts", 100000, type=int)
    max_percent_mt = request.args.get("max_percent_mt", 25.0, type=float)

    keep, stats = compute_qc_mask(min_features, max_features, max_counts, max_percent_mt)
    n_total = len(state.barcode_list_original)
    n_keep = int(keep.sum())

    return jsonify({"n_total": n_total, "n_keep": n_keep, "n_removed": n_total - n_keep, "stats": stats})


@app.route("/qc_metrics", methods=["POST"])
def qc_metrics():
    if state.gene_matrix is None or not state.barcode_list:
        return jsonify({"error": "Load the filtered matrix .h5 first"}), 400
    if state.coords_df is None:
        return jsonify({"error": "Load spot positions first"}), 400

    data = request.get_json(silent=True) or {}
    requested_barcodes = data.get("barcodes") or []
    requested_set = set(norm_barcode(barcode) for barcode in requested_barcodes)

    if state.qc_total_counts is None:
        total_counts, features_per_barcode, percent_mitochondrial = compute_qc_metrics(state.gene_matrix, state.gene_names)
    else:
        total_counts = state.qc_total_counts
        features_per_barcode = state.qc_features_per_barcode
        percent_mitochondrial = state.qc_percent_mitochondrial

    coord_by_barcode = {}
    for _, row in state.coords_df.iterrows():
        coord_by_barcode[norm_barcode(row["barcode"])] = row

    rows = []
    for idx, barcode in enumerate(state.barcode_list):
        key = norm_barcode(barcode)
        if requested_set and key not in requested_set:
            continue
        if key not in coord_by_barcode:
            continue

        coord = coord_by_barcode[key]
        rows.append(
            {
                "barcode": str(coord["barcode"]),
                "x": float(coord["x"]),
                "y": float(coord["y"]),
                "n_features": int(features_per_barcode[idx]),
                "n_counts": int(total_counts[idx]),
                "percent_mitochondrial": float(percent_mitochondrial[idx]),
            }
        )

    return jsonify(
        {
            "status": "ok",
            "metrics": {
                "n_features": "Number of Features",
                "n_counts": "Number of UMIs",
                "percent_mitochondrial": "Mitochondrial Percentage",
            },
            "spots": rows,
        }
    )


@app.route("/qc_apply", methods=["POST"])
def qc_apply():
    if state.gene_matrix_original is None or not state.barcode_list_original:
        return jsonify({"error": "Load the filtered matrix .h5 first"}), 400

    data = request.get_json() or {}
    min_features = int(data.get("min_features", 500))
    max_features = int(data.get("max_features", 10000))
    max_counts = int(data.get("max_counts", 100000))
    max_percent_mt = float(data.get("max_percent_mt", 25.0))

    apply_barcode_qc_filters(min_features, max_features, max_counts, max_percent_mt, apply_to_coords=True)

    return jsonify({"status": "ok", "n_barcodes": len(state.barcode_list), "n_spots": len(state.coords_df) if state.coords_df is not None else 0})
