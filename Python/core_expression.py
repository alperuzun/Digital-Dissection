from __future__ import annotations

from typing import Dict, List

import numpy as np

from state import norm_barcode, state


def log1p_base(x: np.ndarray, log_base: str) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    if log_base.startswith("e"):
        return np.log1p(x)
    elif log_base.endswith("2"):
        return np.log1p(x) / np.log(2.0)
    else:
        return np.log1p(x) / np.log(10.0)


def compute_expr_from_barcode_idxs(barcode_idxs: List[int], mode: str, log_base: str):
    if state.gene_matrix is None or not barcode_idxs:
        return None
    gene_matrix = state.gene_matrix
    if mode == "sum":
        raw_expression = gene_matrix[:, barcode_idxs].sum(axis=1).astype(float)
    else:
        raw_expression = gene_matrix[:, barcode_idxs].mean(axis=1).astype(float)
    library_size = float(raw_expression.sum())
    cp10k_expression = np.zeros_like(raw_expression) if library_size <= 0 else 1e4 * (raw_expression / library_size)
    log_expression = log1p_base(cp10k_expression, log_base)
    return raw_expression, cp10k_expression, log_expression


def compute_de(selected_idxs: List[int], top_n: int = 20) -> List[Dict]:
    from scipy.stats import ranksums

    if state.gene_matrix is None or not selected_idxs:
        return []

    gene_matrix = state.gene_matrix
    n_barcodes = gene_matrix.shape[1]
    all_idxs = set(range(n_barcodes))
    background_idxs = sorted(all_idxs - set(selected_idxs))

    if not background_idxs:
        return []

    selected = np.array(selected_idxs)
    background = np.array(background_idxs)

    library_sizes = state.libsize_per_barcode.copy()
    library_sizes[library_sizes == 0] = 1.0
    normalized_matrix = 1e4 * gene_matrix / library_sizes[np.newaxis, :]
    log_matrix = np.log1p(normalized_matrix)

    selected_expression = log_matrix[:, selected]
    background_expression = log_matrix[:, background]

    mean_selected = selected_expression.mean(axis=1)
    mean_background = background_expression.mean(axis=1)
    log2_fold_change = np.log2(mean_selected + 1) - np.log2(mean_background + 1)

    n_genes = gene_matrix.shape[0]
    pvalues = np.ones(n_genes)
    for i in range(n_genes):
        selected_values = selected_expression[i, :]
        background_values = background_expression[i, :]
        if selected_values.sum() == 0 and background_values.sum() == 0:
            continue
        stat, pvalue = ranksums(selected_values, background_values)
        pvalues[i] = pvalue

    sort_order = np.argsort(pvalues)
    ranked_pvalues = pvalues[sort_order]
    adjusted_pvalues = np.empty(n_genes)
    for i in range(n_genes - 1, -1, -1):
        if i == n_genes - 1:
            adjusted_pvalues[i] = ranked_pvalues[i]
        else:
            adjusted_pvalues[i] = min(adjusted_pvalues[i + 1], ranked_pvalues[i] * n_genes / (i + 1))
    adjusted_pvalues = np.clip(adjusted_pvalues, 0, 1)
    pvalues_adjusted = np.empty(n_genes)
    pvalues_adjusted[sort_order] = adjusted_pvalues

    significant_mask = pvalues_adjusted < 0.05
    significant_indices = np.where(significant_mask)[0]
    if len(significant_indices) == 0:
        significant_indices = np.arange(n_genes)
    significant_indices = significant_indices[np.argsort(np.abs(log2_fold_change[significant_indices]))[::-1]]
    significant_indices = significant_indices[:top_n]

    results = []
    for i in significant_indices:
        results.append({"gene": state.gene_names[i], "log2fc": round(float(log2_fold_change[i]), 3), "pval_adj": float(f"{pvalues_adjusted[i]:.2e}")})

    return results
