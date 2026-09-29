from __future__ import annotations

import json
import os
from collections import Counter
from typing import Dict, List

import numpy as np
from anthropic import Anthropic
from flask import jsonify, request
from google import genai
from google.genai import types
from openai import OpenAI

from app_ctx import app
from core_expression import compute_de, compute_expr_from_barcode_idxs
from state import norm_barcode, state


CHAT_SYSTEM_PROMPT = """You are the Expert Bioinformatician AI for Digital Dissection. Your goal is to help researchers identify cell types, interpret data quality, and suggest next steps.

Instructions:

1. **Context Awareness**: You will receive a context object describing a set of spots (barcodes). It may cover the entire dataset, a single cluster, or a custom ROI selection.

2. **Identify**: You receive two gene lists:
   - 'top_genes': highest mean expression in the selection (what is abundant).
   - 'de_markers': differentially expressed genes vs all other spots (what is unique to this selection). These pass adjusted p-value <= 0.05 and are ranked by absolute log2 fold-change, with up to 50 upregulated and 50 downregulated genes.
   Positive log2FC means enriched in the selection; negative log2FC means depleted. Base cell-type identification primarily on positive markers. Never present a negative-log2FC gene as a defining marker of the selected population.
   Use de_markers as primary evidence for cell-type identification. Use top_genes as supporting context. If cluster composition is provided, use it as additional evidence.

3. **Deconvolution**: When 'deconvolution' is present, it contains a CARD estimate summarized over the selected spots. Treat it as supporting, reference-dependent evidence rather than ground truth. Explicitly note agreement or disagreement with the expression markers when relevant.

4. **Quality Check**: Warn if average genes per spot is very low (<200) or if mitochondrial gene fraction is high.

5. **Proactive Suggestions**:
   - If the selection spans multiple clusters, suggest subclustering.
   - If identity is ambiguous, suggest checking specific marker genes.
   - If de_markers is empty (global mode), note that DE requires a subset selection.

6. **Format**: Begin with a direct biological characterization, not a gene list. Then provide concise supporting evidence. Use short bullet points and keep the response under 400 words."""

OPENAI_MODELS = ["gpt-5.5", "gpt-5.4", "gpt-5.4-mini"]
ANTHROPIC_MODELS = ["claude-opus-4-7", "claude-sonnet-4-6", "claude-haiku-4-5-20251001"]
GEMINI_MODELS = ["gemini-3.6-flash", "gemini-2.5-pro"]

CHAT_PROVIDERS = {
    "openai": {"label": "OpenAI", "api_key_env": "OPENAI_API_KEY", "models": OPENAI_MODELS},
    "anthropic": {"label": "Anthropic", "api_key_env": "ANTHROPIC_API_KEY", "models": ANTHROPIC_MODELS},
    "gemini": {"label": "Gemini", "api_key_env": "GEMINI_API_KEY", "models": GEMINI_MODELS},
}

CHAT_TOP_GENES_N = 100
CHAT_DE_MARKERS_N = 100
CHAT_DE_MAX_ADJ_P = 0.05
CHAT_DE_MAX_CELLS = 2000
CHAT_DECONV_TOP_N = 10
_chat_context_cache = {"key": None, "value": None}


def select_chat_de_markers(de_results: List[Dict]) -> List[Dict]:
    significant = [
        marker
        for marker in de_results
        if marker["pval_adj"] <= CHAT_DE_MAX_ADJ_P and marker["log2fc"] != 0
    ]
    rank_key = lambda marker: (-abs(marker["log2fc"]), marker["pval_adj"])
    per_direction = CHAT_DE_MARKERS_N // 2
    upregulated = sorted(
        (marker for marker in significant if marker["log2fc"] > 0),
        key=rank_key,
    )[:per_direction]
    downregulated = sorted(
        (marker for marker in significant if marker["log2fc"] < 0),
        key=rank_key,
    )[:per_direction]
    return sorted(upregulated + downregulated, key=rank_key)


def build_deconvolution_context(card_job_id: str, selected_barcodes: List[str]) -> Dict | None:
    try:
        from methods.deconv_card import load_card_theta_for_job

        theta_df, _ = load_card_theta_for_job(card_job_id)
        selected_keys = {norm_barcode(barcode) for barcode in selected_barcodes}
        matched_mask = [norm_barcode(barcode) in selected_keys for barcode in theta_df.index]
        selected_theta = theta_df.loc[matched_mask]
        if selected_theta.empty:
            return None

        mean_proportions = selected_theta.mean(axis=0).sort_values(ascending=False)
        top_types = mean_proportions.head(CHAT_DECONV_TOP_N)
        dominant_fractions = selected_theta.idxmax(axis=1).value_counts(normalize=True)
        top_cell_types = [
            {
                "cell_type": str(cell_type),
                "mean_proportion": round(float(proportion), 4),
                "dominant_spot_fraction": round(float(dominant_fractions.get(cell_type, 0.0)), 4),
            }
            for cell_type, proportion in top_types.items()
        ]

        return {
            "method": "CARD",
            "matched_spots": int(len(selected_theta)),
            "selected_spots": int(len(selected_barcodes)),
            "top_cell_types": top_cell_types,
            "other_mean_proportion": round(
                max(0.0, float(mean_proportions.sum() - top_types.sum())),
                4,
            ),
        }
    except (ImportError, ValueError, OSError) as error:
        print(f"CARD context unavailable: {error}")
        return None


def build_chat_context(
    cell_ids: List[str],
    hide_labels: bool = False,
    card_job_id: str | None = None,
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

    chat_de_cap = min(max_cells_per_group, CHAT_DE_MAX_CELLS)
    cache_key = (
        id(state.gene_matrix),
        tuple(barcode_idxs),
        hide_labels,
        card_job_id,
        chat_de_cap,
        random_seed,
    )
    if _chat_context_cache["key"] == cache_key:
        return _chat_context_cache["value"]

    top_genes = []
    result = compute_expr_from_barcode_idxs(barcode_idxs, "mean", "e")
    if result is not None:
        vec_raw, vec_cp10k, vec_log = result
        sort_indices = np.argsort(vec_log)[::-1]
        sort_indices = sort_indices[:CHAT_TOP_GENES_N]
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
        all_de_results = compute_de(
            barcode_idxs,
            top_n=len(state.gene_names),
            max_cells_per_group=chat_de_cap,
            random_seed=random_seed,
        )
        de_markers = select_chat_de_markers(all_de_results)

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
    if card_job_id and not hide_labels:
        selected_barcodes = [all_barcodes[index] for index in barcode_idxs]
        deconvolution = build_deconvolution_context(card_job_id, selected_barcodes)
        if deconvolution:
            context["deconvolution"] = deconvolution

    _chat_context_cache["key"] = cache_key
    _chat_context_cache["value"] = context
    return context


def provider_settings(provider: str) -> Dict:
    settings = CHAT_PROVIDERS.get(provider)
    if settings is None:
        raise ValueError("Unknown AI provider.")
    return settings


def provider_api_key(provider: str, model: str) -> str:
    settings = provider_settings(provider)
    if model not in settings["models"]:
        raise ValueError(f"Unsupported {settings['label']} model.")

    api_key = os.environ.get(settings["api_key_env"])
    if not api_key:
        raise ValueError(f"{settings['label']} API key is not set.")
    return api_key


def split_system_messages(messages: List[Dict[str, str]]):
    system_parts = []
    chat_messages = []
    for msg in messages:
        if msg["role"] == "system":
            system_parts.append(msg["content"])
        else:
            chat_messages.append(msg)
    if chat_messages and chat_messages[0]["role"] == "assistant":
        chat_messages = chat_messages[1:]
    return "\n\n".join(system_parts), chat_messages


def save_chat_api_key(provider: str, api_key: str) -> None:
    settings = provider_settings(provider)
    os.environ[settings["api_key_env"]] = api_key


def call_openai(model: str, messages: List[Dict[str, str]]) -> str:
    client = OpenAI(api_key=provider_api_key("openai", model))
    response = client.chat.completions.create(model=model, messages=messages, temperature=0.7, max_tokens=1000)
    return response.choices[0].message.content


def call_anthropic(model: str, messages: List[Dict[str, str]]) -> str:
    system_instruction, chat_messages = split_system_messages(messages)

    client = Anthropic(api_key=provider_api_key("anthropic", model))
    response = client.messages.create(
        model=model,
        system=system_instruction,
        messages=chat_messages,
        max_tokens=1000,
    )
    return response.content[0].text


def call_gemini(model: str, messages: List[Dict[str, str]]) -> str:
    system_instruction, chat_messages = split_system_messages(messages)
    contents = [
        types.Content(
            role="model" if msg["role"] == "assistant" else "user",
            parts=[types.Part.from_text(text=msg["content"])],
        )
        for msg in chat_messages
    ]

    client = genai.Client(api_key=provider_api_key("gemini", model))
    response = client.models.generate_content(
        model=model,
        contents=contents,
        config=types.GenerateContentConfig(
            system_instruction=system_instruction,
            temperature=0.3,
            max_output_tokens=4096,
        ),
    )
    response_text = response.text
    if not response_text:
        raise ValueError("Gemini returned no text response.")
    return response_text


def get_chat_response(provider: str, model: str, messages: List[Dict[str, str]]) -> str:
    if provider == "openai":
        return call_openai(model, messages)
    if provider == "anthropic":
        return call_anthropic(model, messages)
    if provider == "gemini":
        return call_gemini(model, messages)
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
    card_job_id = data.get("card_job_id")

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
        card_job_id,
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
