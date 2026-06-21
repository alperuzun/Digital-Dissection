from __future__ import annotations

import json
from typing import List, Optional, Tuple, Union

import h5py
import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csc_matrix, spmatrix


def read_h5(path: str) -> Tuple[Union[np.ndarray, spmatrix], List[str], List[str]]:
    with h5py.File(path, "r") as file:
        if "matrix" in file:
            matrix = file["matrix"]
            data = matrix["data"][:]
            indices = matrix["indices"][:]
            indptr = matrix["indptr"][:]
            shape = tuple(int(s) for s in matrix["shape"][:])
            barcodes_raw = matrix["barcodes"][:]
            gene_names_raw = matrix["features"]["name"][:]

            gene_matrix = csc_matrix((data, indices, indptr), shape=shape)
            barcodes = [barcode_raw.decode("utf-8") if isinstance(barcode_raw, (bytes, bytearray)) else str(barcode_raw) for barcode_raw in barcodes_raw]
            gene_names = [gene_name_raw.decode("utf-8") if isinstance(gene_name_raw, (bytes, bytearray)) else str(gene_name_raw) for gene_name_raw in gene_names_raw]
            return gene_matrix, gene_names, barcodes

        # For legacy format
        barcodes_raw = file["barcodes"][:]
        barcodes = [barcode_raw.decode("utf-8") if isinstance(barcode_raw, (bytes, bytearray)) else str(barcode_raw) for barcode_raw in barcodes_raw]
        gene_names_raw = file["features"]["name"][:]
        gene_names = [gene_name_raw.decode("utf-8") if isinstance(gene_name_raw, (bytes, bytearray)) else str(gene_name_raw) for gene_name_raw in gene_names_raw]
        feature_indices = file["feature_idx"][:]
        barcode_indices = file["barcode_idx"][:]
        counts_raw = file["count"][:]

        num_genes = len(gene_names)
        num_barcodes = len(barcodes)
        gene_matrix = np.zeros((num_genes, num_barcodes), dtype=np.int32)
        for gene_index, barcode_index, count in zip(feature_indices, barcode_indices, counts_raw):
            gene_matrix[int(gene_index), int(barcode_index)] += int(count)

        return gene_matrix, gene_names, barcodes


def convert_10x_matrix_to_h5(matrix_path: str, features_path: str, barcodes_path: str, output_path: str) -> None:
    mat = mmread(matrix_path).tocsc()
    features_df = pd.read_csv(features_path, sep="\t", header=None, dtype=str)
    barcodes_df = pd.read_csv(barcodes_path, sep="\t", header=None, dtype=str)

    if features_df.shape[1] < 2:
        raise ValueError("features.tsv.gz must contain at least feature id and feature name columns.")
    if features_df.shape[0] != mat.shape[0]:
        raise ValueError("Feature count does not match matrix rows.")
    if barcodes_df.shape[0] != mat.shape[1]:
        raise ValueError("Barcode count does not match matrix columns.")

    string_dtype = h5py.string_dtype(encoding="utf-8")
    feature_types = features_df[2] if features_df.shape[1] >= 3 else pd.Series(["Gene Expression"] * features_df.shape[0])

    with h5py.File(output_path, "w") as f:
        f.attrs["chemistry_description"] = "custom"
        f.attrs["filetype"] = "matrix"
        f.attrs["format"] = "HDF5"
        f.attrs["library_ids"] = np.array(["library"], dtype=string_dtype)
        f.attrs["version"] = np.int32(2)

        matrix_group = f.create_group("matrix")
        matrix_group.create_dataset("data", data=mat.data)
        matrix_group.create_dataset("indices", data=mat.indices)
        matrix_group.create_dataset("indptr", data=mat.indptr)
        matrix_group.create_dataset("shape", data=np.array(mat.shape, dtype=np.int64))
        matrix_group.create_dataset("barcodes", data=np.array(barcodes_df[0], dtype=string_dtype))

        features_group = matrix_group.create_group("features")
        features_group.create_dataset("id", data=np.array(features_df[0], dtype=string_dtype))
        features_group.create_dataset("name", data=np.array(features_df[1], dtype=string_dtype))
        features_group.create_dataset("feature_type", data=np.array(feature_types, dtype=string_dtype))

def read_positions_table(path: str) -> pd.DataFrame:
    lower_path = path.lower()
    if lower_path.endswith(".parquet"):
        return pd.read_parquet(path)
    return pd.read_csv(path)

def parse_positions_file(positions_path: str, json_path: Optional[str] = None) -> Tuple[pd.DataFrame, int]:
    df_hdr = read_positions_table(positions_path)
    cols = {c.lower(): c for c in df_hdr.columns}

    def have(*names):
        return all(n in cols for n in names)
        
    spot_radius_px = 0
    if have("barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres", "pxl_col_in_fullres"):
        df = df_hdr.copy()
        df["in_tissue"] = pd.to_numeric(df[cols["in_tissue"]], errors="coerce")
        df = df[df["in_tissue"] == 1].copy()

        if json_path is None:
            raise ValueError("Visium positions require a scalefactors_json.json file.")

        with open(json_path, "r") as f:
            sf = json.load(f)
        hires_scale = float(sf.get("tissue_hires_scalef", 1.0))
        spot_fullres = float(sf.get("spot_diameter_fullres", 0.0))
        spot_radius_px = max(0, int(round((spot_fullres * hires_scale) / 2.0)))
        df["x"] = df[cols["pxl_col_in_fullres"]] * hires_scale
        df["y"] = df[cols["pxl_row_in_fullres"]] * hires_scale
        coords = df[[cols["barcode"], "x", "y"]].copy()
        coords.columns = ["barcode", "x", "y"]
        return coords.reset_index(drop=True), spot_radius_px

    if have("barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"):
        df = df_hdr.copy()
        df["in_tissue"] = pd.to_numeric(df[cols["in_tissue"]], errors="coerce")
        df = df[df["in_tissue"] == 1].copy()

        if json_path is None:
            raise ValueError("Visium positions require a scalefactors_json.json file.")
        with open(json_path, "r") as f:
            sf = json.load(f)

        hires_scale = float(sf.get("tissue_hires_scalef", 1.0))
        spot_fullres = float(sf.get("spot_diameter_fullres", 0.0))
        spot_radius_px = max(0, int(round((spot_fullres * hires_scale) / 2.0)))
        df["x"] = df[cols["pxl_col"]] * hires_scale
        df["y"] = df[cols["pxl_row"]] * hires_scale
        coords = df[[cols["barcode"], "x", "y"]].copy()
        coords.columns = ["barcode", "x", "y"]
        return coords.reset_index(drop=True), spot_radius_px

    if {"barcode", "x", "y"}.issubset(set(df_hdr.columns)):
        return df_hdr[["barcode", "x", "y"]].copy().reset_index(drop=True), 0

    if not positions_path.lower().endswith(".parquet"):
        df_nohdr = pd.read_csv(positions_path, header=None)
        if df_nohdr.shape[1] >= 6:
            df_nohdr.columns = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row", "pxl_col"]
            df = df_nohdr.copy()
            df["in_tissue"] = pd.to_numeric(df["in_tissue"], errors="coerce")
            df = df[df["in_tissue"] == 1].copy()
            if json_path is None:
                raise ValueError("Visium positions require a scalefactors_json.json file.")
            with open(json_path, "r") as f:
                sf = json.load(f)
            hires_scale = float(sf.get("tissue_hires_scalef", 1.0))
            spot_fullres = float(sf.get("spot_diameter_fullres", 0.0))
            spot_radius_px = max(0, int(round((spot_fullres * hires_scale) / 2.0)))
            df["x"] = df["pxl_col"] * hires_scale
            df["y"] = df["pxl_row"] * hires_scale
            coords = df[["barcode", "x", "y"]].copy().reset_index(drop=True)
            return coords, spot_radius_px
    raise ValueError("Unrecognized positions file. Expect Visium columns or custom 'barcode,x,y'.")

