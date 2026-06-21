from __future__ import annotations

import json
import os
from collections import Counter
from typing import Dict, List

import numpy as np
from anthropic import Anthropic
from flask import jsonify, request
from openai import OpenAI

from app_ctx import app
from core_expression import compute_de,compute_expr_from_barcode_idxs
from state import norm_barcode, state


CHAT_SYSTEM_PROMPT = """You are the Expert Bioinformatician AI for Digital Dissection. Your goal is to help researchers identify cell types, interpret data quality, and suggest next steps.

Instructions:

1. **Context Awareness**: You will receive a context object describing a set of spots (barcodes). It may cover the entire dataset, a single cluster, or a custom ROI selection.

2. **Identify**: You receive two gene lists:
   - 'top_genes': highest mean expression in the selection (what is abundant).
   - 'de_markers': differentially expressed genes vs all other spots (what is unique to this selection). These have log2 fold-change and adjusted p-values.
   Use de_markers as primary evidence for cell-type identification. Use top_genes as supporting context. If cluster composition is provided, use it as additional evidence.

3. **Quality Check**: Warn if average genes per spot is very low (<200) or if mitochondrial gene fraction is high.

4. **Proactive Suggestions**:
   - If the selection spans multiple clusters, suggest subclustering.
   - If identity is ambiguous, suggest checking specific marker genes.
   - If de_markers is empty (global mode), note that DE requires a subset selection.

5. **Format**: Be concise. Use bullet points. Cite genes, log2FC, and p-values as evidence."""

OPENAI_MODELS = ["gpt-5.5", "gpt-5.4", "gpt-5.4-mini"]
ANTHROPIC_MODELS = ["claude-opus-4-7", "claude-sonnet-4-6", "claude-haiku-4-5-20251001"]


def build_chat_context(
    cell_ids: List[str],
    hide_labels: bool = False,
    *,
    max_cells_per_group: int,
    random_seed: int,
) -> Dict:
    all_barcodes = state.barcode_list or []
    if not all_barcodes:
        return {"error": "No data loaded."}

    if cell_ids:
        barcode_idxs = []
        for barcode in cell_ids:
            key = norm_barcode(barcode)
            if key in state.barcode_to_idx:
                barcode_idxs.append(state.barcode_to_idx[key])
    else:
        barcode_idxs = list(range(len(all_barcodes)))

    n_selected = len(barcode_idxs)
    n_total = len(all_barcodes)

    if n_selected == 0:
        return {"error": "No matching barcodes found in selection."}

    top_genes = []
    result = compute_expr_from_barcode_idxs(barcode_idxs, "mean", "e")
    if result is not None:
        vec_raw, vec_cp10k, vec_log = result
        sort_indices = np.argsort(vec_log)[::-1]
        sort_indices = sort_indices[:15]
        for i in sort_indices:
            top_genes.append({"gene": state.gene_names[i], "mean_log_expr": round(float(vec_log[i]), 3)})

    cluster_composition = {}
    if not hide_labels and state.barcode_to_cluster:
        cluster_counts = Counter()
        for barcode_idx in barcode_idxs:
            barcode = norm_barcode(all_barcodes[barcode_idx])
            cluster = state.barcode_to_cluster.get(barcode)
            if cluster is not None:
                cluster_counts[cluster] += 1
        total_with_cluster = sum(cluster_counts.values())
        if total_with_cluster > 0:
            for cluster, count in cluster_counts.most_common():
                cluster_composition[str(cluster)] = {"count": count, "pct": round(100.0 * count / total_with_cluster, 1)}

    gene_diversity = None
    if state.gene_matrix is not None and barcode_idxs:
        gene_matrix = state.gene_matrix
        genes_per_spot = np.asarray((gene_matrix[:, barcode_idxs] > 0).sum(axis=0)).ravel().astype(float)
        gene_diversity = {"mean_genes_per_spot": int(np.mean(genes_per_spot)), "median_genes_per_spot": int(np.median(genes_per_spot))}

    de_markers = []
    if n_selected < n_total:
        de_markers = compute_de(
            barcode_idxs,
            top_n=20,
            max_cells_per_group=max_cells_per_group,
            random_seed=random_seed,
        )

    context = {
        "n_selected": n_selected,
        "n_total": n_total,
        "is_global": n_selected == n_total,
        "top_genes": top_genes,
        "de_markers": de_markers,
        "gene_diversity": gene_diversity,
        "n_genes_available": len(state.gene_names),
    }
    if cluster_composition:
        context["cluster_composition"] = cluster_composition

    return context


def save_chat_api_key(provider: str, api_key: str) -> None:
    if provider == "openai":
        os.environ["OPENAI_API_KEY"] = api_key
    elif provider == "anthropic":
        os.environ["ANTHROPIC_API_KEY"] = api_key
    else:
        raise ValueError("Unknown AI provider.")


def call_openai(model: str, messages: List[Dict[str, str]]) -> str:
    if model not in OPENAI_MODELS:
        raise ValueError("Unsupported OpenAI model.")

    api_key = os.environ.get("OPENAI_API_KEY")
    if not api_key:
        raise ValueError("OpenAI API key is not set.")

    client = OpenAI(api_key=api_key)
    response = client.chat.completions.create(model=model, messages=messages, temperature=0.7, max_tokens=1000)
    return response.choices[0].message.content


def call_anthropic(model: str, messages: List[Dict[str, str]]) -> str:
    if model not in ANTHROPIC_MODELS:
        raise ValueError("Unsupported Anthropic model.")

    api_key = os.environ.get("ANTHROPIC_API_KEY")
    if not api_key:
        raise ValueError("Anthropic API key is not set.")

    system_parts = []
    chat_messages = []
    for msg in messages:
        if msg["role"] == "system":
            system_parts.append(msg["content"])
        else:
            chat_messages.append(msg)
    if chat_messages and chat_messages[0]["role"] == "assistant":
        chat_messages = chat_messages[1:]

    client = Anthropic(api_key=api_key)
    response = client.messages.create(
        model=model,
        system="\n\n".join(system_parts),
        messages=chat_messages,
        max_tokens=1000,
    )
    return response.content[0].text


def get_chat_response(provider: str, model: str, messages: List[Dict[str, str]]) -> str:
    if provider == "openai":
        return call_openai(model, messages)
    if provider == "anthropic":
        return call_anthropic(model, messages)
    raise ValueError("Unknown AI provider.")


@app.route("/chat_api_key", methods=["POST"])
def chat_api_key():
    data = request.get_json(silent=True) or {}
    provider = data.get("provider", "openai")
    api_key = data.get("api_key", "").strip()
    if not api_key:
        return jsonify({"error": "No API key provided."}), 400

    try:
        save_chat_api_key(provider, api_key)
        return jsonify({"status": "ok"})
    except ValueError as e:
        return jsonify({"error": str(e)}), 400


@app.route("/chat", methods=["POST"])
def chat():
    data = request.get_json(silent=True)
    if not data:
        return jsonify({"error": "No JSON body provided."}), 400

    user_message = data.get("message", "").strip()
    cell_ids = data.get("cell_ids", [])
    explicit_selection = bool(data.get("explicit_selection", False))
    history = data.get("history", [])
    provider = data.get("provider", "openai")
    model = data.get("model", "gpt-5.5")
    hide_labels = data.get("hide_labels", False)

    max_cells_per_group = int(data["max_cells_per_group"])
    random_seed = int(data["random_seed"])

    if max_cells_per_group < 1:
        return jsonify({"error": "max_cells_per_group must be at least 1."}), 400

    if not user_message:
        return jsonify({"error": "Empty message."}), 400

    if explicit_selection and not cell_ids:
        return jsonify({"error": "Selected context has no spots."}), 400

    context = build_chat_context(
        cell_ids,
        hide_labels,
        max_cells_per_group=max_cells_per_group,
        random_seed=random_seed,
    )
    
    if "error" in context:
        return jsonify({"error": context["error"]}), 400

    messages = [{"role": "system", "content": CHAT_SYSTEM_PROMPT}, {"role": "system", "content": f"Spot context: {json.dumps(context, default=str)}"}]

    for msg in history:
        if msg.get("role") in ("user", "assistant"):
            messages.append({"role": msg["role"], "content": msg["content"]})

    messages.append({"role": "user", "content": user_message})

    try:
        response_text = get_chat_response(provider, model, messages)
        return jsonify({"response": response_text})
    except ValueError as e:
        return jsonify({"error": str(e)}), 400
    except Exception as e:
        print(f"AI service error: {e}")
        return jsonify({"error": f"AI service error: {str(e)}"}), 500
