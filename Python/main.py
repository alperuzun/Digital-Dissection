from __future__ import annotations

from app_ctx import app

import routes_basic
import routes_cluster
import routes_deconv
import routes_drugs
import routes_expression
import routes_proteinarium
import routes_qc
import routes_chat


if __name__ == "__main__":
    print("Starting Digital Dissection API on http://127.0.0.1:5050")
    app.run(host="0.0.0.0", port=5050, debug=True)

