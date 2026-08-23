from __future__ import annotations

import importlib

from app_ctx import app

CORE_ROUTE_MODULES = [
    "routes_basic",
    "routes_qc",
    "routes_expression",
]

METHOD_ROUTE_MODULES = [
    "methods.cluster_seurat",
    "methods.cluster_banksy",
    "methods.deconv_card",
    "methods.pathway_enrichment",
    "methods.ppi_proteinarium",
    "methods.drug_repurposing",
    "methods.chat",
]


def register_routes(module_names):
    for module_name in module_names:
        importlib.import_module(module_name)


register_routes(CORE_ROUTE_MODULES)
register_routes(METHOD_ROUTE_MODULES)


if __name__ == "__main__":
    print("Starting Digital Dissection API on http://127.0.0.1:5050")
    app.run(host="0.0.0.0", port=5050, debug=False)
