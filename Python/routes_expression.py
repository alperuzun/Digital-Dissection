from __future__ import annotations

import numpy as np
from flask import jsonify, request

from app_ctx import app
from core_expression import compute_de_between_two_groups, compute_expr_from_barcode_idxs, get_gene_counts, log1p_base, as_1d_array

from state import norm_barcode, state

@app.route("/barchart", methods=["POST"])
def barchart():
    data = request.get_json(silent=True)
    barcodes = data.get("barcodes") or []
    mode = data.get("mode")
    log_base = data.get("log_base")
    top_n = data.get("top_n")
    filtered_gene_prefixes = data.get("filtered_gene_prefixes", [])

    barcode_idxs = []
    seen = set()
    for barcode in barcodes:
        key = norm_barcode(barcode)
        if key in seen:
            continue
        if key in state.barcode_to_idx:
            barcode_idxs.append(state.barcode_to_idx[key])
            seen.add(key)

    result = compute_expr_from_barcode_idxs(barcode_idxs, mode, log_base)
    if result is None:
        return jsonify({"error": "No valid barcodes were provided for barchart."}), 400
    vec_raw, vec_cp10k, vec_log = result

    sort_indices = np.argsort(vec_log)
    for prefix in filtered_gene_prefixes:
        sort_indices = np.array([i for i in sort_indices if not state.gene_names[i].startswith(prefix)])
    sort_indices = sort_indices[::-1]
    sort_indices = sort_indices[:top_n]
    gene_labels = [state.gene_names[i] for i in sort_indices]
    vec_log = vec_log[sort_indices].tolist()
    title = f"Top {top_n} genes ({mode}) across {len(barcode_idxs)} spots, log base {log_base}"

    return jsonify({"status": "ok", "gene_names": gene_labels, "values": vec_log, "n_barcodes": len(barcode_idxs), "title": title, "mode": mode, "log_base": log_base})


@app.route("/heatmap", methods=["POST"])
def heatmap():
    data = request.get_json(silent=True)
    barcodes = data.get("barcodes") or []
    mode = data.get("mode")
    log_base = data.get("log_base")
    top_n = data.get("top_n")
    roi_labels = data.get("roi_labels") or []
    filtered_gene_prefixes = data.get("filtered_gene_prefixes", [])

    barcode_idxs_per_roi = []
    for roi in barcodes:
        roi_barcode_idxs = []
        seen = set()
        for barcode in roi:
            key = norm_barcode(barcode)
            if key in seen:
                continue
            if key in state.barcode_to_idx:
                roi_barcode_idxs.append(state.barcode_to_idx[key])
                seen.add(key)
        barcode_idxs_per_roi.append(roi_barcode_idxs)

    roi_expression = []
    valid_labels = []
    for label, roi in zip(roi_labels, barcode_idxs_per_roi):
        result = compute_expr_from_barcode_idxs(roi, mode, log_base)
        if result is None:
            continue
        vec_raw, vec_cp10k, vec_log = result
        roi_expression.append(vec_log)
        valid_labels.append(label)

    if len(roi_expression) < 2:
        return jsonify({"error": "Heatmap requires at least two valid barcode groups."}), 400

    roi_expression = np.stack(roi_expression, axis=1)
    roi_labels = valid_labels

    variance = roi_expression.var(axis=1)
    sort_indices = np.argsort(variance)
    for prefix in filtered_gene_prefixes:
        sort_indices = np.array([i for i in sort_indices if not state.gene_names[i].startswith(prefix)])
    sort_indices = sort_indices[::-1]
    sort_indices = sort_indices[:top_n]
    roi_expression_selected = roi_expression[sort_indices, :]
    gene_labels = [state.gene_names[i] for i in sort_indices]
    title = f"Heatmap of top {top_n} variable genes ({mode}) across {len(roi_labels)} groups, log base {log_base}"
    matrix = roi_expression_selected.tolist()

    return jsonify({"status": "ok", "matrix": matrix, "roi_labels": roi_labels, "gene_labels": gene_labels, "title": title})


@app.route("/violinplot", methods=["POST"])
def violinplot():
    data = request.get_json(silent=True)
    barcodes = data.get("barcodes")
    log_base = data.get("log_base")
    roi_labels = data.get("roi_labels")
    genes = data.get("genes")

    barcode_idxs_per_roi = []
    for roi in barcodes:
        roi_barcode_idxs = []
        seen = set()
        for barcode in roi:
            key = norm_barcode(barcode)
            if key in seen:
                continue
            if key in state.barcode_to_idx:
                roi_barcode_idxs.append(state.barcode_to_idx[key])
                seen.add(key)
        barcode_idxs_per_roi.append(roi_barcode_idxs)

    gene_plot = []
    for gene in genes:
        gene_idx = state.gene_names.index(gene)
        gene_data = []
        for roi in barcode_idxs_per_roi:
            counts = get_gene_counts(gene_idx, roi)
            libsize = state.libsize_per_barcode[np.array(roi)].astype(float)
            cp10k = np.where(libsize > 0, 10000 * counts / libsize, 0.0)
            gene_data.append(log1p_base(cp10k, log_base).tolist())
        gene_plot.append(gene_data)

    return jsonify({"status": "ok", "gene_plot": gene_plot, "roi_labels": roi_labels, "gene_labels": genes, "log_base": log_base})


@app.route("/gene_lookup", methods=["POST"])
def gene_lookup():
    data = request.get_json(silent=True)
    genes = data.get("genes")
    barcodes = data.get("barcodes")
    log_base = data.get("log_base", "2")

    results = []

    if barcodes:
        barcode_idxs = []
        barcode_keys = []
        for barcode in barcodes:
            key = norm_barcode(barcode)
            if key in state.barcode_to_idx:
                barcode_idxs.append(state.barcode_to_idx[key])
                barcode_keys.append(barcode)
    else:
        barcode_idxs = list(range(len(state.barcode_list)))
        barcode_keys = [state.barcode_list[i] for i in barcode_idxs]

    for gene in genes:
        try:
            gene_idx = state.gene_names.index(gene)
        except ValueError:
            continue

        raw_counts = get_gene_counts(gene_idx, barcode_idxs)
        library_sizes = state.libsize_per_barcode[barcode_idxs].astype(float)
        cp10k = np.where(library_sizes > 0, 10000 * (raw_counts / library_sizes), 0.0)
        log_expr = log1p_base(cp10k, log_base).tolist()
        results.append(
            {
                "gene": gene,
                "barcodes": barcode_keys,
                "raw_counts": raw_counts.tolist(),
                "cp10k": cp10k.tolist(),
                "log_expression": log_expr,
                "total_count": float(raw_counts.sum()),
                "mean_count": float(raw_counts.mean()),
            }
        )

    return jsonify({"status": "ok", "results": results})


def convert_barcodes_to_matrix_columns(barcodes):
    barcode_columns = []
    already_added_barcodes = set()

    if barcodes is None:
        barcodes = []

    for barcode in barcodes:
        normalized_barcode = norm_barcode(barcode)
        if normalized_barcode in already_added_barcodes:
            continue
        if normalized_barcode in state.barcode_to_idx:
            barcode_columns.append(state.barcode_to_idx[normalized_barcode])
            already_added_barcodes.add(normalized_barcode)

    return barcode_columns


@app.route("/differential_expression", methods=["POST"])
def differential_expression():
    if state.gene_matrix is None or not state.barcode_list:
        return jsonify({"error": "Load the filtered matrix .h5 first"}), 400

    data = request.get_json(silent=True)
    if data is None:
        data = {}

    group_a_barcodes = data.get("group_a_barcodes", [])
    group_b_barcodes = data.get("group_b_barcodes", [])
    group_a_label = data.get("group_a_label", "Group A")
    group_b_label = data.get("group_b_label", "Group B")
    top_n_genes = data.get("top_n_genes", 50)
    filtered_gene_prefixes = data.get("filtered_gene_prefixes", [])
    if top_n_genes is None:
        top_n_genes = 50
    top_n_genes = int(top_n_genes)

    max_cells_per_group = int(data["max_cells_per_group"])
    random_seed = int(data["random_seed"])

    if max_cells_per_group < 1:
        return jsonify({"error": "max_cells_per_group must be at least 1."}), 400

    group_a_columns = convert_barcodes_to_matrix_columns(group_a_barcodes)
    group_b_columns = convert_barcodes_to_matrix_columns(group_b_barcodes)

    if len(group_a_columns) == 0:
        return jsonify({"error": "Group A has no matching spots."}), 400
    if len(group_b_columns) == 0:
        return jsonify({"error": "Group B has no matching spots."}), 400

    group_a_set = set(group_a_columns)
    group_b_columns_without_overlap = []
    for group_b_column in group_b_columns:
        if group_b_column not in group_a_set:
            group_b_columns_without_overlap.append(group_b_column)

    if len(group_b_columns_without_overlap) == 0:
        return jsonify({"error": "Group B only contains spots that are already in Group A."}), 400

    results, all_results, de_metadata = compute_de_between_two_groups(
        group_a_columns,
        group_b_columns_without_overlap,
        top_n_genes,
        max_cells_per_group=max_cells_per_group,
        random_seed=random_seed,
        return_metadata=True,
        filtered_gene_prefixes=filtered_gene_prefixes,
    )
    
    return jsonify(
        {
            "status": "ok",
            "group_a_label": group_a_label,
            "group_b_label": group_b_label,
            "n_group_a": len(group_a_columns),
            "n_group_b": len(group_b_columns_without_overlap),
            "n_group_a_tested": de_metadata["n_group_a_tested"],
            "n_group_b_tested": de_metadata["n_group_b_tested"],
            "n_genes_tested": de_metadata["n_genes_tested"],
            "de_subsampled": de_metadata["de_subsampled"],
            "max_cells_per_group": de_metadata["max_cells_per_group"],
            "random_seed": de_metadata["random_seed"],
            "results": results,
            "all_results": all_results,
        }
    )


@app.route("/export_roi_expression", methods=["POST"])
def export_roi_expression():
    data = request.get_json(silent=True)
    barcodes = data.get("barcodes", [])

    barcode_idxs = []
    barcode_keys = []
    for barcode in barcodes:
        key = norm_barcode(barcode)
        if key in state.barcode_to_idx:
            barcode_idxs.append(state.barcode_to_idx[key])
            barcode_keys.append(barcode)

    if not barcode_idxs:
        return jsonify({"error": "No matching barcodes"}), 400

    submatrix = state.gene_matrix[:, barcode_idxs]

    coords = {}
    if state.coords_df is not None:
        for _, row in state.coords_df.iterrows():
            coords[norm_barcode(row["barcode"])] = row

    rows = []
    header = ["barcode", "x", "y", "cluster"] + state.gene_names
    rows.append(",".join(header))

    for i, barcode in enumerate(barcode_keys):
        key = norm_barcode(barcode)
        coordinate = coords.get(key, {})
        x = str(coordinate.get("x", ""))
        y = str(coordinate.get("y", ""))
        cluster = str(state.barcode_to_cluster.get(key, ""))
        counts = as_1d_array(submatrix[:, i]).astype(int).tolist()
        row = [barcode, x, y, cluster] + [str(v) for v in counts]
        rows.append(",".join(row))

    return jsonify({"status": "ok", "csv": "\n".join(rows)})

