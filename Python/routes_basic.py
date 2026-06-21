from __future__ import annotations

import io
import os
import tempfile

import cv2
import numpy as np
from matplotlib.path import Path
from flask import jsonify, request, send_file
from scipy.sparse import issparse

from app_ctx import app
from core_helpers import count_barcode_overlap, is_10x_h5, save_to_temp_file
from core_io import convert_10x_matrix_to_h5, parse_positions_file, read_h5
from core_roi import extract_region_from_polygon
from state import norm_barcode, state


@app.route("/upload_image", methods=["POST"])
def upload_image():
    if "file" not in request.files:
        return jsonify({"error": "No file provided"}), 400

    uploaded_file = request.files["file"]

    raw_bytes = uploaded_file.read()
    byte_array = np.frombuffer(raw_bytes, dtype=np.uint8)
    img = cv2.imdecode(byte_array, cv2.IMREAD_UNCHANGED)

    if img is None:
        return jsonify({"error": "Could not decode image"}), 400

    if img.ndim == 2:
        img = cv2.cvtColor(img, cv2.COLOR_GRAY2BGRA)
    elif img.shape[2] == 3:
        img = cv2.cvtColor(img, cv2.COLOR_BGR2BGRA)

    state.image_bgra = img
    state.image_path = uploaded_file.filename

    height, width = img.shape[:2]
    return jsonify({"status": "ok", "filename": uploaded_file.filename, "width": width, "height": height})


@app.route("/upload_positions", methods=["POST"])
def upload_positions():
    if "positions_file" not in request.files:
        return jsonify({"error": "No positions file provided"}), 400

    positions_file = request.files["positions_file"]
    filename = positions_file.filename.lower()
    suffix = ".parquet" if filename.endswith(".parquet") else ".csv"

    positions_tmp_path = save_to_temp_file(positions_file, suffix=suffix)

    json_tmp_path = None
    if "scalefactors_json" in request.files:
        json_tmp_path = save_to_temp_file(request.files["scalefactors_json"], suffix=".json")

    try:
        coords_df, spot_radius_px = parse_positions_file(positions_tmp_path, json_tmp_path)

        state.coords_df = coords_df
        state.coords_df_original = coords_df.copy()
        state.spot_radius_px = spot_radius_px

        overlap = count_barcode_overlap()

        return jsonify(
            {
                "status": "ok",
                "n_spots": len(coords_df),
                "spot_radius_px": spot_radius_px,
                "barcode_overlap": overlap,
                "positions_file": positions_file.filename,
                "scalefactors_file": request.files["scalefactors_json"].filename if json_tmp_path else None,
            }
        )
    except Exception as e:
        return jsonify({"error": str(e)}), 400
    finally:
        os.unlink(positions_tmp_path)
        if json_tmp_path:
            os.unlink(json_tmp_path)


@app.route("/upload_h5", methods=["POST"])
def upload_h5():
    if "file" not in request.files:
        return jsonify({"error": "No file provided"}), 400

    uploaded_file = request.files["file"]

    h5_tmp_path = save_to_temp_file(uploaded_file, suffix=".h5")

    try:
        mat, gene_names, barcodes = read_h5(h5_tmp_path)

        state.gene_names = gene_names
        state.barcode_list = barcodes
        state.barcode_list_original = barcodes.copy()
        state.barcode_to_idx = {norm_barcode(barcode): i for i, barcode in enumerate(barcodes)}
        state.gene_matrix = mat
        state.gene_matrix_original = mat.copy()

        state.qc_total_counts_original = None
        state.qc_features_per_barcode_original = None
        state.qc_percent_mitochondrial_original = None
        state.qc_total_counts = None
        state.qc_features_per_barcode = None
        state.qc_percent_mitochondrial = None

        if issparse(mat):
            state.libsize_per_barcode = np.asarray(mat.sum(axis=0)).ravel().astype(float)
        else:
            state.libsize_per_barcode = mat.sum(axis=0).astype(float)

        state.h5_path = h5_tmp_path
        state.h5_is_10x = is_10x_h5(h5_tmp_path)
        overlap = count_barcode_overlap()

        return jsonify(
            {
                "status": "ok",
                "filename": uploaded_file.filename,
                "n_genes": len(gene_names),
                "n_barcodes": len(barcodes),
                "barcode_overlap": overlap,
            }
        )
    except Exception as e:
        os.unlink(h5_tmp_path)
        return jsonify({"error": str(e)}), 400


@app.route("/convert_10x_to_h5", methods=["POST"])
def convert_10x_to_h5():
    required_files = {
        "matrix_mtx": ".mtx.gz",
        "features_tsv": ".tsv.gz",
        "barcodes_tsv": ".tsv.gz",
    }
    missing = [field for field in required_files if field not in request.files]
    if missing:
        return jsonify({"error": "Missing required file(s): " + ", ".join(missing)}), 400

    tmp_paths = []
    output_path = None

    try:
        matrix_path = save_to_temp_file(request.files["matrix_mtx"], suffix=required_files["matrix_mtx"])
        features_path = save_to_temp_file(request.files["features_tsv"], suffix=required_files["features_tsv"])
        barcodes_path = save_to_temp_file(request.files["barcodes_tsv"], suffix=required_files["barcodes_tsv"])
        tmp_paths.extend([matrix_path, features_path, barcodes_path])

        output_tmp = tempfile.NamedTemporaryFile(delete=False, suffix=".h5", dir=os.path.dirname(matrix_path))
        output_path = output_tmp.name
        output_tmp.close()

        convert_10x_matrix_to_h5(matrix_path, features_path, barcodes_path, output_path)

        with open(output_path, "rb") as output_file:
            h5_bytes = output_file.read()

        return send_file(
            io.BytesIO(h5_bytes),
            mimetype="application/x-hdf5",
            as_attachment=True,
            download_name="filtered_feature_bc_matrix.h5",
        )
    except Exception as e:
        return jsonify({"error": str(e)}), 400
    finally:
        for tmp_path in tmp_paths:
            if os.path.exists(tmp_path):
                os.unlink(tmp_path)
        if output_path and os.path.exists(output_path):
            os.unlink(output_path)


@app.route("/upload_roi", methods=["POST"])
def upload_roi():
    data = request.get_json(silent=True)
    raw_positions = data["polygon"]
    points = [(int(p["x"]), int(p["y"])) for p in raw_positions]
    h, w = state.image_bgra.shape[:2]
    points = [(max(0, min(w - 1, px)), max(0, min(h - 1, py))) for (px, py) in points]
    result = extract_region_from_polygon(state.image_bgra, points)
    success, png_buf = cv2.imencode(".png", result.cropped_rgba)
    return send_file(io.BytesIO(png_buf.tobytes()), mimetype="image/png")


@app.route("/tissue_image", methods=["GET"])
def tissue_image():
    if state.image_bgra is None:
        return jsonify({"error": "No image loaded"}), 404

    bgr = cv2.cvtColor(state.image_bgra, cv2.COLOR_BGRA2BGR)
    success, png_bytes = cv2.imencode(".png", bgr)
    if not success:
        return jsonify({"error": "Failed to encode image"}), 500

    return send_file(io.BytesIO(png_bytes.tobytes()), mimetype="image/png")


@app.route("/spots", methods=["GET"])
def get_spots():
    if state.coords_df is None:
        return jsonify({"error": "No positions loaded"}), 404

    records = state.coords_df.to_dict(orient="records")
    return jsonify(records)


@app.route("/state", methods=["GET"])
def get_state():
    return jsonify(
        {
            "image_loaded": state.image_bgra is not None,
            "image_filename": state.image_path,
            "image_size": list(state.image_bgra.shape[:2]) if state.image_bgra is not None else None,
            "positions_loaded": state.coords_df is not None,
            "n_spots": len(state.coords_df) if state.coords_df is not None else 0,
            "spot_radius_px": state.spot_radius_px,
            "h5_loaded": state.gene_matrix is not None,
            "n_genes": len(state.gene_names),
            "n_barcodes": len(state.barcode_list)
        }
    )


@app.route("/barcodes", methods=["GET"])
def get_barcodes():
    return jsonify({"barcodes": state.barcode_list})


@app.route("/spots_columns", methods=["GET"])
def get_spots_columns():
    if state.coords_df is None:
        return jsonify({"error": "No positions loaded"}), 404

    return jsonify(
        {
            "barcode": state.coords_df["barcode"].astype(str).tolist(),
            "x": state.coords_df["x"].astype(float).tolist(),
            "y": state.coords_df["y"].astype(float).tolist(),
        }
    )

@app.route("/spots_in_polygon", methods=["POST"])
def spots_in_polygon():
    if state.coords_df is None:
        return jsonify({"error": "No positions loaded"}), 404

    data = request.get_json(silent=True) or {}
    raw_polygon = data.get("polygon") or []

    if len(raw_polygon) < 3:
        return jsonify({"error": "Polygon must contain at least 3 points"}), 400

    polygon = [(float(p["x"]), float(p["y"])) for p in raw_polygon]

    xs = [p[0] for p in polygon]
    ys = [p[1] for p in polygon]
    min_x = min(xs)
    max_x = max(xs)
    min_y = min(ys)
    max_y = max(ys)

    coords = state.coords_df
    candidates = coords[
        (coords["x"] >= min_x)
        & (coords["x"] <= max_x)
        & (coords["y"] >= min_y)
        & (coords["y"] <= max_y)
    ]

    if candidates.empty:
        return jsonify({"status": "ok", "barcodes": [], "n_spots": 0})

    path = Path(polygon, closed=True)
    xy = candidates[["x", "y"]].to_numpy(dtype=float)

    mask = path.contains_points(xy, radius=1e-9)

    inside = candidates.loc[mask, ["barcode"]].copy()
    inside["barcode"] = inside["barcode"].astype(str)
    barcodes = inside["barcode"].tolist()

    return jsonify({"status": "ok", "barcodes": barcodes, "n_spots": len(barcodes)})