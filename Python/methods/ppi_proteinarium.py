from __future__ import annotations

import os
import subprocess
import threading
import time
from collections import defaultdict
from typing import Dict

import numpy as np
from flask import Response, jsonify, request, send_file

from app_ctx import app
from config import WEBTOOL_JOB_DIR
from core_expression import compute_de_between_two_groups
from state import norm_barcode, state

PROTEINARIUM_COMMANDLINE_DIR = os.environ.get("PROTEINARIUM_COMMANDLINE_DIR")
PROTEINARIUM_BASH = os.path.join(PROTEINARIUM_COMMANDLINE_DIR, "proteinarium.sh") if PROTEINARIUM_COMMANDLINE_DIR else None
proteinarium_jobs: Dict[str, dict] = {}

xvfb_proc = None

def ensure_xvfb():
    global xvfb_proc
    if xvfb_proc is not None and xvfb_proc.poll() is None:
        return
    xvfb_proc = subprocess.Popen(
        ["Xvfb", ":99", "-screen", "0", "1280x720x24", "-nolisten", "tcp"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    time.sleep(0.5)


def proportionally_subsample_clusters(clusters_to_idxs, max_total_spots, random_seed):
    total_spots = sum(len(idxs) for idxs in clusters_to_idxs.values())
    if total_spots <= max_total_spots:
        return clusters_to_idxs

    items = sorted(clusters_to_idxs.items(), key=lambda item: str(item[0]))
    if max_total_spots < len(items):
        raise ValueError(
            "Maximum total DE spots must be at least the number of clusters."
        )

    sizes = np.array([len(idxs) for _, idxs in items], dtype=int)
    raw_quotas = max_total_spots * sizes / sizes.sum()
    quotas = np.floor(raw_quotas).astype(int)
    leftover = max_total_spots - int(quotas.sum())

    for index in np.argsort(-(raw_quotas - quotas), kind="stable")[:leftover]:
        quotas[index] += 1

    for index in np.where(quotas == 0)[0]:
        donors = np.where(quotas > 1)[0]
        donor = donors[np.argmax(quotas[donors])]
        quotas[donor] -= 1
        quotas[index] = 1

    rng = np.random.default_rng(random_seed)
    return {
        cluster: sorted(
            rng.choice(idxs, size=int(quota), replace=False).tolist()
        )
        for (cluster, idxs), quota in zip(items, quotas)
    }


def extract_top_genes(
    barcodes,
    top_n,
    output_file,
    filteredGenes,
    barcode_to_cluster=None,
    gene_selection_method="mean",
    max_total_spots=2000,
    random_seed=42,
):
    cluster_map = barcode_to_cluster if barcode_to_cluster is not None else state.barcode_to_cluster
    clusters_to_idxs = defaultdict(list)
    selected_idxs = set()

    if barcodes:
        source_barcodes = barcodes
    else:
        source_barcodes = [
            barcode for barcode in state.barcode_list
            if norm_barcode(barcode) in cluster_map
        ]

    for bc in source_barcodes:
        key = norm_barcode(bc)
        if key not in cluster_map:
            continue
        if key in state.barcode_to_idx:
            barcode_idx = state.barcode_to_idx[key]
            if barcode_idx in selected_idxs:
                continue
            selected_idxs.add(barcode_idx)
            cluster = cluster_map[key]
            clusters_to_idxs[cluster].append(barcode_idx)

    if not clusters_to_idxs:
        raise ValueError("No clustered spots matched the Proteinarium selection.")
    if gene_selection_method != "mean" and len(clusters_to_idxs) < 2:
        raise ValueError(
            "DE-based Proteinarium input requires at least two clusters in the selected area."
        )

    if gene_selection_method != "mean" and max_total_spots is not None:
        clusters_to_idxs = proportionally_subsample_clusters(
            clusters_to_idxs,
            max_total_spots,
            random_seed,
        )
        selected_idxs = {
            index
            for idxs in clusters_to_idxs.values()
            for index in idxs
        }

    de_group_cap = max_total_spots or len(selected_idxs)

    with open(output_file, "w") as out:
        for cluster, idxs in clusters_to_idxs.items():
            if gene_selection_method == "mean":
                selected_gene_matrix = state.gene_matrix[:, idxs]
                mean_expression = np.asarray(selected_gene_matrix.mean(axis=1)).ravel()
                sorted_genes = np.argsort(mean_expression)[::-1]
                sorted_genes_filtered = [
                    i
                    for i in sorted_genes
                    if not any(
                        state.gene_names[i].startswith(prefix)
                        for prefix in filteredGenes
                    )
                ]
                genes = [state.gene_names[i] for i in sorted_genes_filtered[:top_n]]
            else:
                cluster_idx_set = set(idxs)
                background_idxs = sorted(selected_idxs - cluster_idx_set)
                _, all_de_results, _ = compute_de_between_two_groups(
                    idxs,
                    background_idxs,
                    top_n_genes=len(state.gene_names),
                    max_cells_per_group=de_group_cap,
                    random_seed=random_seed,
                    filtered_gene_prefixes=filteredGenes,
                    return_metadata=True,
                )
                if gene_selection_method == "de_enriched":
                    all_de_results = [
                        row for row in all_de_results if row["log2fc"] > 0
                    ]
                genes = [row["gene"] for row in all_de_results[:top_n]]

            if not genes:
                raise ValueError(
                    f"No genes were available for Cluster {cluster} using "
                    f"selection mode '{gene_selection_method}'."
                )

            out.write(f"Cluster{cluster}=")
            out.write(",".join(genes))
            out.write(",\n")


def write_proteinarium_config(proteinarium_jobs: dict, **overrides) -> str:
    cfg = {
        "group1GeneSetFile": os.path.abspath(proteinarium_jobs["proteinarium_input"]),
        "projectName": "project",
        "outputDirectory": os.path.abspath(proteinarium_jobs["output_dir"]),
        "maxVerticesToRender": "50",
        "metaClusterThreshold": "0.8",
        "bootstrappingRounds": "0",
        "maxPathLength": "3",
        "repulsionConstant": "1.2",
    }
    cfg.update(overrides)
    path = os.path.join(proteinarium_jobs["intermediate_dir"], "config.txt")
    with open(path, "w") as f:
        for k, v in cfg.items():
            f.write(f"{k}={v}\n")
    return path


def wait_for_dendrogram_png(output_dir, timeout_sec=900):
    path = None
    for x in range(timeout_sec * 2):
        for filename in os.listdir(output_dir):
            if "Dendrogram" in filename and filename.endswith(".png"):
                path = os.path.join(output_dir, filename)
                size = os.path.getsize(path)
                time.sleep(2)
                if os.path.getsize(path) == size:
                    return path
        time.sleep(2)
    return None


def set_proteinarium_job(job_id, **updates):
    job = proteinarium_jobs.setdefault(job_id, {})
    job.update(updates)


def run_proteinarium_job(job_id, data):
    try:
        set_proteinarium_job(job_id, status="running", progress=5, stage="Preparing input")

        barcodes = data.get("barcodes")
        top_n = int(data.get("top_n", 100))
        filteredGenesProteinarium = data.get("filteredGenesProteinarium", [])
        gene_selection_method = data.get("gene_selection_method", "mean")
        use_all_spots = bool(data.get("use_all_spots", False))
        max_total_spots = None
        if not use_all_spots:
            max_total_spots = int(
                data.get("max_total_spots", data.get("max_cells_per_group", 2000))
            )
        random_seed = int(data.get("random_seed", 42))
        max_vertices = data.get("maxVerticesToRender", 50)
        meta_cluster_threshold = data.get("metaClusterThreshold", 0.8)
        bootstrapping_rounds = data.get("bootstrappingRounds", 0)
        max_path_length = data.get("maxPathLength", 3)
        repulsion_constant = data.get("repulsionConstant", 1.2)
        project_name = data.get("projectName", "project")
        raw_cluster_map = data.get("barcode_to_cluster")

        if gene_selection_method not in {"mean", "de_enriched", "de_mixed"}:
            raise ValueError("Unknown Proteinarium gene selection method.")
        if top_n < 1:
            raise ValueError("Top genes must be at least 1.")
        if max_total_spots is not None and max_total_spots < 2:
            raise ValueError("Maximum total DE spots must be at least 2.")

        if raw_cluster_map:
            barcode_to_cluster = {
                norm_barcode(bc): str(cluster)
                for bc, cluster in raw_cluster_map.items()
            }
        elif state.barcode_to_cluster:
            barcode_to_cluster = state.barcode_to_cluster
        else:
            raise ValueError("Run clustering first.")

        state.job_id = job_id
        job_dir = os.path.join(WEBTOOL_JOB_DIR, state.job_id)
        proteinarium_dir = os.path.join(job_dir, f"proteinarium_run_{int(time.time())}")
        intermediate_dir = os.path.join(proteinarium_dir, "intermediate")
        output_dir = os.path.join(proteinarium_dir, "output")

        os.makedirs(intermediate_dir, exist_ok=True)
        os.makedirs(output_dir, exist_ok=True)

        set_proteinarium_job(job_id, progress=15, stage="Extracting top genes")

        group1_path = os.path.join(intermediate_dir, "group1_genes.txt")
        extract_top_genes(
            barcodes,
            top_n,
            group1_path,
            filteredGenesProteinarium,
            barcode_to_cluster=barcode_to_cluster,
            gene_selection_method=gene_selection_method,
            max_total_spots=max_total_spots,
            random_seed=random_seed,
        )

        set_proteinarium_job(
            job_id,
            output_dir=output_dir,
            intermediate_dir=intermediate_dir,
            proteinarium_input=group1_path,
            project_name=project_name,
            max_vertices=max_vertices,
            meta_cluster_threshold=meta_cluster_threshold,
            bootstrapping_rounds=bootstrapping_rounds,
            max_path_length=max_path_length,
            repulsion_constant=repulsion_constant,
            gene_selection_method=gene_selection_method,
            max_total_spots=max_total_spots,
            use_all_spots=use_all_spots,
        )

        set_proteinarium_job(job_id, progress=30, stage="Writing Proteinarium config")

        job = proteinarium_jobs[job_id]
        config_path = write_proteinarium_config(
            job,
            projectName=project_name,
            maxVerticesToRender=str(max_vertices),
            metaClusterThreshold=str(meta_cluster_threshold),
            bootstrappingRounds=str(bootstrapping_rounds),
            maxPathLength=str(max_path_length),
            repulsionConstant=str(repulsion_constant),
        )

        set_proteinarium_job(job_id, progress=45, stage="Starting Proteinarium")

        log_path = os.path.join(intermediate_dir, "proteinarium.log")
        logs = open(log_path, "w")
        jar_path = os.path.join(PROTEINARIUM_COMMANDLINE_DIR, "Proteinarium.jar")

        ensure_xvfb()
        env = os.environ.copy()
        env["DISPLAY"] = ":99"

        p = subprocess.Popen(
            ["java", "-jar", jar_path, f"config={config_path}"],
            cwd=intermediate_dir,
            stdin=subprocess.PIPE,
            stdout=logs,
            stderr=subprocess.STDOUT,
            env=env,
        )

        set_proteinarium_job(job_id, process=p)

        set_proteinarium_job(job_id, progress=65, stage="Waiting for dendrogram")

        dendro_png_path = wait_for_dendrogram_png(output_dir)
        if not dendro_png_path:
            raise RuntimeError("Proteinarium did not produce a dendrogram image.")

        set_proteinarium_job(job_id, dendrogram_png_path=dendro_png_path)

        result = {
            "status": "success",
            "job_id": job_id,
            "dendrogram_image_url": f"/dendrogram_image?job_id={job_id}",
        }

        set_proteinarium_job(
            job_id,
            status="complete",
            progress=100,
            stage="Complete",
            result=result,
        )

    except Exception as exc:
        set_proteinarium_job(
            job_id,
            status="error",
            progress=100,
            stage="Error",
            error=str(exc),
        )


@app.route("/run_proteinarium/start", methods=["POST"])
def run_proteinarium_start():
    data = request.get_json(silent=True) or {}
    job_id = f"job_{int(time.time() * 1000)}"

    proteinarium_jobs[job_id] = {
        "status": "running",
        "progress": 0,
        "stage": "Queued",
    }

    thread = threading.Thread(target=run_proteinarium_job, args=(job_id, data), daemon=True)
    thread.start()

    return jsonify({"job_id": job_id})


@app.route("/run_proteinarium/status/<job_id>", methods=["GET"])
def run_proteinarium_status(job_id):
    job = proteinarium_jobs.get(job_id)
    if not job:
        return jsonify({"error": "Unknown Proteinarium job."}), 404
    payload = {
        "status": job.get("status"),
        "progress": job.get("progress", 0),
        "stage": job.get("stage", ""),
        "error": job.get("error"),
    }
    if job.get("status") == "complete":
        payload["result"] = job.get("result")
    return jsonify(payload)


@app.route("/dendrogram_image", methods=["GET"])
def dendrogram_image():
    job_id = request.args.get("job_id")
    png_path = proteinarium_jobs[job_id].get("dendrogram_png_path")
    return send_file(png_path, mimetype="image/png")


def parse_graph_data(output_dir, cluster_id, project_name):
    cluster_dir = os.path.join(output_dir, cluster_id)
    nodes = []
    edges = []

    geneset_file = os.path.join(cluster_dir, f"{project_name}{cluster_id}_Group1_GeneSet.txt")
    interactions_file = os.path.join(cluster_dir, f"{project_name}{cluster_id}_Group1_Interactions.txt")

    with open(geneset_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            node_id = parts[0]
            origin = parts[1]
            count = float(parts[2])
            nodes.append({"id": node_id, "label": node_id, "origin": origin, "count": count})

    with open(interactions_file, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            source = parts[0]
            target = parts[1]
            weight = float(parts[2])
            edges.append({"source": source, "target": target, "weight": weight})

    return {"nodes": nodes, "edges": edges}


@app.route("/proteinarium/command", methods=["POST"])
def proteinarium_command():
    data = request.get_json(silent=True)
    job_id = data.get("job_id")
    graph_cluster_id = data.get("cluster_id")

    graph_cluster_id = str(graph_cluster_id).strip()
    running_process = proteinarium_jobs[job_id].get("process")

    if running_process is None or running_process.poll() is not None:
        return jsonify({"error": "Proteinarium process is no longer running. Re-run Proteinarium first."}), 500

    try:
        running_process.stdin.write((graph_cluster_id + "\n").encode())
        running_process.stdin.flush()
    except BrokenPipeError:
        return jsonify({"error": "Proteinarium process exited unexpectedly. Re-run Proteinarium."}), 500

    output_dir = proteinarium_jobs[job_id]["output_dir"]
    project_name = proteinarium_jobs[job_id]["project_name"]
    cluster_dir = os.path.join(output_dir, graph_cluster_id)
    geneset_file = os.path.join(cluster_dir, f"{project_name}{graph_cluster_id}_Group1_GeneSet.txt")
    interactions_file = os.path.join(cluster_dir, f"{project_name}{graph_cluster_id}_Group1_Interactions.txt")

    for _ in range(120):
        if os.path.exists(geneset_file) and os.path.exists(interactions_file):
            time.sleep(0.5)
            break
        time.sleep(1)
    return jsonify({"status": "ok", "cluster_id": graph_cluster_id})


@app.route("/proteinarium/graph_data", methods=["GET"])
def proteinarium_graph_data():
    job_id = request.args.get("job_id")
    cluster_id = request.args.get("cluster_id")
    project_name = proteinarium_jobs[job_id]["project_name"]
    output_dir = proteinarium_jobs[job_id]["output_dir"]
    graph = parse_graph_data(output_dir, cluster_id, project_name)
    return jsonify(graph)


@app.route("/export_proteinarium_input", methods=["GET"])
def export_proteinarium_input():
    job_id = request.args.get("job_id") or state.job_id
    job = proteinarium_jobs.get(job_id)
    if not job or not os.path.exists(job["proteinarium_input"]):
        return jsonify({"error": "Run Proteinarium first"}), 404
    with open(job["proteinarium_input"], "r") as f:
        content = f.read()
    return Response(
        content,
        mimetype="text/csv",
        headers={"Content-Disposition": "attachment; filename=proteinarium_input.csv"},
    )
