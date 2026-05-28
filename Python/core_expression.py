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
    cp10k_expression = np.zeros_like(raw_expression) if library_size <= 0 else 10000 * (raw_expression / library_size)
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

    normalized_matrix = 10000 * gene_matrix / library_sizes[np.newaxis, :]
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


def compute_de_between_two_groups(group_a_barcode_idxs: List[int], group_b_barcode_idxs: List[int], top_n_genes: int = 50) -> List[Dict]:
    from scipy.stats import false_discovery_control, ranksums

    if state.gene_matrix is None:
        return []
    if state.libsize_per_barcode is None:
        return []
    if len(group_a_barcode_idxs) == 0:
        return []
    if len(group_b_barcode_idxs) == 0:
        return []

    count_matrix = state.gene_matrix
    group_a_columns = np.array(group_a_barcode_idxs)
    group_b_columns = np.array(group_b_barcode_idxs)
    library_sizes = state.libsize_per_barcode.copy()
    library_sizes[library_sizes == 0] = 1.0
    cp10k_matrix = 10000 * count_matrix / library_sizes[np.newaxis, :]
    log_cp10k_matrix = np.log1p(cp10k_matrix)

    group_a_log_values = log_cp10k_matrix[:, group_a_columns]
    group_b_log_values = log_cp10k_matrix[:, group_b_columns]
    group_a_raw_counts = count_matrix[:, group_a_columns]
    group_b_raw_counts = count_matrix[:, group_b_columns]
    group_a_mean_cp10k = cp10k_matrix[:, group_a_columns].mean(axis=1)
    group_b_mean_cp10k = cp10k_matrix[:, group_b_columns].mean(axis=1)
    log2_fold_change = np.log2(group_a_mean_cp10k + 1.0) - np.log2(group_b_mean_cp10k + 1.0)
    group_a_percent_detected = 100.0 * (group_a_raw_counts > 0).sum(axis=1) / len(group_a_barcode_idxs)
    group_b_percent_detected = 100.0 * (group_b_raw_counts > 0).sum(axis=1) / len(group_b_barcode_idxs)

    number_of_genes = count_matrix.shape[0]
    pvalues = np.ones(number_of_genes)
    for gene_index in range(number_of_genes):
        group_a_gene_values = group_a_log_values[gene_index, :]
        group_b_gene_values = group_b_log_values[gene_index, :]
        if group_a_gene_values.sum() == 0 and group_b_gene_values.sum() == 0:
            continue
        rank_sum_result = ranksums(group_a_gene_values, group_b_gene_values)
        pvalues[gene_index] = rank_sum_result.pvalue

    adjusted_pvalues = false_discovery_control(pvalues, method="bh")
    gene_order = np.argsort(adjusted_pvalues)
    top_gene_indices = gene_order[:top_n_genes]

    results = []
    for gene_index in top_gene_indices:
        results.append(
            {
                "gene": state.gene_names[gene_index],
                "log2fc": round(float(log2_fold_change[gene_index]), 3),
                "pval": float(f"{pvalues[gene_index]:.2e}"),
                "pval_adj": float(f"{adjusted_pvalues[gene_index]:.2e}"),
                "mean_group_a": round(float(group_a_mean_cp10k[gene_index]), 3),
                "mean_group_b": round(float(group_b_mean_cp10k[gene_index]), 3),
                "pct_group_a": round(float(group_a_percent_detected[gene_index]), 1),
                "pct_group_b": round(float(group_b_percent_detected[gene_index]), 1),
            }
        )

    return results
