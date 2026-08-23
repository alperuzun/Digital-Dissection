from __future__ import annotations

import requests
from flask import jsonify, request

from app_ctx import app
from config import R_URL

@app.route("/pathway_enrichment", methods=["POST"])
def pathway_enrichment():

    data = request.get_json(silent=True) or {}

    ranked_genes = data.get("ranked_genes", [])
    collection = str(data.get("collection", "")).strip()
    subcollection = str(data.get("subcollection") or "").strip()
    random_seed = int(data.get("random_seed", 42))
    min_size = int(data.get("min_size"))
    max_size = int(data.get("max_size"))

    if not ranked_genes:
        return jsonify({
            "error": "Run differential expression before pathway enrichment."
        }), 400

    if not collection:
        return jsonify({
            "error": "An MSigDB collection is required."
        }), 400

    payload = {
        "ranked_genes": ranked_genes,
        "collection": collection,
        "subcollection": subcollection or None,
        "random_seed": random_seed,
        "min_size": min_size,
        "max_size": max_size
    }

    try:
        r_response = requests.post(
            f"{R_URL}/pathway_enrichment",
            json=payload,
            timeout=600,
        )
    except requests.exceptions.RequestException as error:
        return jsonify({
            "error": f"Pathway enrichment R service failed: {error}"
        }), 502

    try:
        result = r_response.json()
    except ValueError:
        return jsonify({
            "error": "Pathway enrichment R service returned invalid JSON."
        }), 502

    if r_response.status_code != 200 or result.get("error"):
        return jsonify({
            "error": result.get("error", "Pathway enrichment failed.")
        }), r_response.status_code

    return jsonify(result)