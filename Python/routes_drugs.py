from __future__ import annotations

import json
from collections import Counter

from flask import jsonify, request

from app_ctx import app
from config import DRUG_DATABASE_PATH
from routes_proteinarium import parse_graph_data, proteinarium_jobs


drug_database_path = DRUG_DATABASE_PATH


@app.route("/hub_genes", methods=["GET"])
def find_hub_genes():
    job_id = request.args.get("job_id")
    cluster_id = request.args.get("cluster_id")
    top_n = int(request.args.get("top_n", 10))

    output_dir = proteinarium_jobs[job_id].get("output_dir")
    project_name = proteinarium_jobs[job_id].get("project_name")
    graphData = parse_graph_data(output_dir, cluster_id, project_name)

    gene_counter = Counter()
    for edge in graphData["edges"]:
        source = edge["source"]
        target = edge["target"]
        gene_counter[source] += 1
        gene_counter[target] += 1

    node_group = {node["id"]: node["origin"] for node in graphData["nodes"]}

    top_genes = gene_counter.most_common(top_n)
    hub_genes = []
    for gene, connections in top_genes:
        hub_genes.append({"gene": gene, "connections": connections, "origin": node_group.get(gene, "unknown")})

    return jsonify(hub_genes)


@app.route("/drug_lookup", methods=["GET"])
def drug_lookup():
    gene = request.args.get("gene").strip()
    with open(drug_database_path, "r") as f:
        drug_database = json.load(f)

    drug_profile = drug_database.get(gene)
    if drug_profile:
        return jsonify({"gene": gene, "drug_count": len(drug_profile), "drugs": drug_profile})
    else:
        return jsonify({"gene": gene, "drug_count": 0, "drugs": []})

