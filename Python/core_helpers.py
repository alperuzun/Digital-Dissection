from __future__ import annotations

import json
import os
import tempfile

import h5py

from state import norm_barcode, state


def save_to_temp_file(uploaded_file, suffix=""):
    from config import WEBTOOL_JOB_DIR
    shared_tmp = os.path.join(WEBTOOL_JOB_DIR, "tmp")
    os.makedirs(shared_tmp, exist_ok=True)
    tmp = tempfile.NamedTemporaryFile(delete=False, suffix=suffix, dir=shared_tmp)
    uploaded_file.save(tmp.name)
    tmp.close()
    return tmp.name


def count_barcode_overlap():
    if state.coords_df is None or not state.barcode_list:
        return 0
    csv_barcodes = set(norm_barcode(barcode) for barcode in state.coords_df["barcode"].astype(str))
    h5_barcodes = set(norm_barcode(barcode) for barcode in state.barcode_list)
    return len(csv_barcodes & h5_barcodes)


def is_10x_h5(path: str) -> bool:
    try:
        with h5py.File(path, "r") as f:
            if "matrix" in f and "data" in f["matrix"]:
                return True
    except Exception:
        return False

