from __future__ import annotations

from typing import Dict, List

import numpy as np
from scipy.sparse import issparse
from scipy.stats import false_discovery_control, mannwhitneyu

from state import norm_barcode, state


def log1p_base(x: np.ndarray, log_base: str) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if log_base.startswith("e"):
        return np.log1p(x)
    elif log_base.endswith("2"):
        return np.log1p(x) / np.log(2.0)
    else:
        return np.log1p(x) / np.log(10.0)

def as_1d_array(x) -> np.ndarray:
    if issparse(x):
        return np.asarray(x.toarray()).ravel()
    return np.asarray(x).ravel()


def matrix_sum_axis(matrix, axis: int) -> np.ndarray:
    return np.asarray(matrix.sum(axis=axis)).ravel()


def matrix_mean_axis(matrix, axis: int) -> np.ndarray:
    if issparse(matrix):
        return np.asarray(matrix.mean(axis=axis)).ravel()
    return np.asarray(matrix.mean(axis=axis)).ravel()


def get_gene_counts(gene_idx: int, barcode_idxs: List[int]) -> np.ndarray:
    return as_1d_array(state.gene_matrix[gene_idx, barcode_idxs]).astype(float)


def compute_expr_from_barcode_idxs(barcode_idxs: List[int], mode: str, log_base: str):
    if state.gene_matrix is None or not barcode_idxs:
        return None

    selected_matrix = state.gene_matrix[:, barcode_idxs]

    if mode == "sum":
        raw_expression = matrix_sum_axis(selected_matrix, axis=1).astype(float)
    else:
        raw_expression = matrix_mean_axis(selected_matrix, axis=1).astype(float)

    library_size = float(raw_expression.sum())
    cp10k_expression = np.zeros_like(raw_expression) if library_size <= 0 else 10000 * (raw_expression / library_size)
    log_expression = log1p_base(cp10k_expression, log_base)
    return raw_expression, cp10k_expression, log_expression

def compute_de(
    selected_idxs: List[int],
    top_n: int = 20,
    *,
    max_cells_per_group: int,
    random_seed: int,
) -> List[Dict]:
    if state.gene_matrix is None or not selected_idxs:
        return []

    n_barcodes = state.gene_matrix.shape[1]
    selected = np.array(selected_idxs, dtype=int)

    mask = np.ones(n_barcodes, dtype=bool)
    mask[selected] = False
    background_idxs = np.where(mask)[0].tolist()

    if not background_idxs:
        return []

    return compute_de_between_two_groups(
        selected_idxs,
        background_idxs,
        top_n,
        max_cells_per_group=max_cells_per_group,
        random_seed=random_seed,
    )


def subsample_columns(columns: np.ndarray, max_cells: int, seed: int) -> np.ndarray:
    if len(columns) <= max_cells:
        return columns
        
    rng = np.random.default_rng(seed)
    sampled_positions = rng.choice(len(columns), size=max_cells, replace=False)
    sampled_positions = np.sort(sampled_positions)
    return columns[sampled_positions]

def compute_de_between_two_groups(
    group_a_barcode_idxs: List[int],
    group_b_barcode_idxs: List[int],
    top_n_genes: int = 50,
    *,
    max_cells_per_group: int,
    random_seed: int,
    filtered_gene_prefixes: List[str] | None = None,
    return_metadata: bool = False) -> List[Dict]:

    if state.gene_matrix is None or state.libsize_per_barcode is None:
        return ([], [], {}) if return_metadata else []
    
    if len(group_a_barcode_idxs) == 0 or len(group_b_barcode_idxs) == 0:
        return ([], [], {}) if return_metadata else []

    count_matrix = state.gene_matrix
    group_a_columns = np.array(group_a_barcode_idxs, dtype=int)
    group_b_columns = np.array(group_b_barcode_idxs, dtype=int)

    cap = int(max_cells_per_group)
    subsample = (len(group_a_barcode_idxs) > cap or len(group_b_barcode_idxs) > cap)
    

    if subsample:
        group_a_columns = subsample_columns(group_a_columns, cap, random_seed)
        group_b_columns = subsample_columns(group_b_columns, cap, random_seed + 1)

    library_sizes = state.libsize_per_barcode.copy()
    library_sizes[library_sizes == 0] = 1.0

    group_a_matrix = count_matrix[:, group_a_columns]
    group_b_matrix = count_matrix[:, group_b_columns]

    group_a_gene_sums = as_1d_array(group_a_matrix.sum(axis=1)).astype(float)
    group_b_gene_sums = as_1d_array(group_b_matrix.sum(axis=1)).astype(float)
    expressed_gene_indices = np.where((group_a_gene_sums + group_b_gene_sums) > 0)[0]

    if filtered_gene_prefixes:
        expressed_gene_indices = np.array([
            gene_index
            for gene_index in expressed_gene_indices
            if not any(
                state.gene_names[gene_index].startswith(prefix)
                for prefix in filtered_gene_prefixes
            )
        ], dtype=int)

    metadata = {
        "n_group_a_tested": int(len(group_a_columns)),
        "n_group_b_tested": int(len(group_b_columns)),
        "n_genes_tested": int(len(expressed_gene_indices)),
        "de_subsampled": bool(subsample),
        "max_cells_per_group": int(cap),
        "random_seed": int(random_seed),
    }
    
    if len(expressed_gene_indices) == 0:
        return ([], [], metadata) if return_metadata else []

    number_of_genes = count_matrix.shape[0]
    pvalues = np.ones(number_of_genes)
    log2_fold_change = np.zeros(number_of_genes)
    rank_statistics = np.zeros(number_of_genes)

    group_a_mean_cp10k = np.zeros(number_of_genes)
    group_b_mean_cp10k = np.zeros(number_of_genes)
    group_a_percent_detected = np.zeros(number_of_genes)
    group_b_percent_detected = np.zeros(number_of_genes)

    group_a_libsize = library_sizes[group_a_columns]
    group_b_libsize = library_sizes[group_b_columns]

    for gene_index in expressed_gene_indices:
        group_a_raw = as_1d_array(group_a_matrix[gene_index, :]).astype(float)
        group_b_raw = as_1d_array(group_b_matrix[gene_index, :]).astype(float)

        group_a_cp10k = np.where(group_a_libsize > 0, 10000 * group_a_raw / group_a_libsize, 0.0)
        group_b_cp10k = np.where(group_b_libsize > 0, 10000 * group_b_raw / group_b_libsize, 0.0)
        
        group_a_log = np.log1p(group_a_cp10k)
        group_b_log = np.log1p(group_b_cp10k)
        
        group_a_mean_cp10k[gene_index] = group_a_cp10k.mean()
        group_b_mean_cp10k[gene_index] = group_b_cp10k.mean()
        
        log2_fold_change[gene_index] = np.log2(group_a_mean_cp10k[gene_index] + 1.0) - np.log2(group_b_mean_cp10k[gene_index] + 1.0)
        group_a_percent_detected[gene_index] = 100.0 * (group_a_raw > 0).sum() / len(group_a_columns)
        group_b_percent_detected[gene_index] = 100.0 * (group_b_raw > 0).sum() / len(group_b_columns)
        mann_whitney_result = mannwhitneyu(
            group_a_log,
            group_b_log,
            alternative="two-sided",
            method="asymptotic",
        )
        expected_u = len(group_a_log) * len(group_b_log) / 2.0

        rank_statistics[gene_index] = mann_whitney_result.statistic - expected_u
        pvalues[gene_index] = mann_whitney_result.pvalue
    
    adjusted_pvalues = np.ones(number_of_genes)

    adjusted_pvalues[expressed_gene_indices] = false_discovery_control(
        pvalues[expressed_gene_indices],
        method="bh"
    )

    gene_order = expressed_gene_indices[
        np.argsort(adjusted_pvalues[expressed_gene_indices])
    ]
    all_results = []

    for gene_index in gene_order:
        all_results.append({
            "gene": state.gene_names[gene_index],
            "statistic": float(rank_statistics[gene_index]),
            "log2fc": round(float(log2_fold_change[gene_index]), 3),
            "pval": float(f"{pvalues[gene_index]:.2e}"),
            "pval_adj": float(f"{adjusted_pvalues[gene_index]:.2e}"),
            "mean_group_a": round(float(group_a_mean_cp10k[gene_index]), 3),
            "mean_group_b": round(float(group_b_mean_cp10k[gene_index]), 3),
            "pct_group_a": round(float(group_a_percent_detected[gene_index]), 1),
            "pct_group_b": round(float(group_b_percent_detected[gene_index]), 1),
        })

    results = all_results[:top_n_genes]

    if return_metadata:
        return results, all_results, metadata

    return results
