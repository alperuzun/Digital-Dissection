from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd


@dataclass
class ExtractResult:
    cropped_rgba: np.ndarray
    bbox: Tuple[int, int, int, int]


class DataState:
    def __init__(self):
        self.image_bgra: Optional[np.ndarray] = None
        self.image_path: Optional[str] = None
        self.coords_df: Optional[pd.DataFrame] = None
        self.coords_df_original: Optional[pd.DataFrame] = None
        self.scale_note: str = ""
        self.spot_radius_px: int = 0
        self.gene_names: List[str] = []
        self.barcode_list: List[str] = []
        self.barcode_list_original: List[str] = []
        self.barcode_to_idx: Dict[str, int] = {}
        self.gene_matrix: Optional[Any] = None
        self.gene_matrix_original: Optional[Any] = None
        self.libsize_per_barcode: Optional[np.ndarray] = None
        self.rois: List[Dict] = []
        self.h5_path: Optional[str] = None
        self.h5_is_10x: bool = False
        self.reference_scrnaseq_dir: Optional[str] = None
        self.barcode_to_cluster: Dict[str, str] = {}
        self.job_id: Optional[str] = None
        self.custom_reference_path: Optional[str] = None
        self.qc_total_counts_original = None
        self.qc_features_per_barcode_original = None
        self.qc_percent_mitochondrial_original = None
        self.qc_total_counts = None
        self.qc_features_per_barcode = None
        self.qc_percent_mitochondrial = None

state = DataState()


def norm_barcode(bc: str) -> str:
    s = str(bc).strip().lower()
    if s.endswith("-1"):
        s = s[:-2]
    return s

