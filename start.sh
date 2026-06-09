#!/bin/bash
# start.sh — Launch Digital Dissection

for arg in "$@"; do
    export DATA_DIR="$arg"
done


if [ -z "$DATA_DIR" ]; then
    export DATA_DIR="./data"
    echo "Using default data folder: ./data"
else
    echo "Using data folder: $DATA_DIR"
fi

SESSION_DIR="${DATA_DIR}/logs/session-$(date +%Y%m%d-%H%M%S)"
mkdir -p "$SESSION_DIR"

export SESSION_DIR

HOST_LOG_FILE="${SESSION_DIR}/host.log"

exec > >(tee -a "$HOST_LOG_FILE") 2>&1
echo "Logging session to folder: $SESSION_DIR"



cleanup() {
    echo ""
    echo "Shutting down containers..."

    docker compose logs --no-color > "${SESSION_DIR}/docker.log" 2>&1 || true
    echo "Docker logs written to: ${SESSION_DIR}/docker.log"

    i=1
    find "${DATA_DIR}/jobs" -name "proteinarium.log" | while IFS= read -r f; do
        cp "$f" "${SESSION_DIR}/proteinarium-${i}.log"
        i=$((i + 1))
    done

    echo "Proteinarium logs copied to: ${SESSION_DIR}"

    docker compose down
    if [ -n "$WIZARD_PID" ] && kill -0 "$WIZARD_PID" 2>/dev/null; then
        kill "$WIZARD_PID" 2>/dev/null || true
    fi
    if [ -d "${DATA_DIR}/jobs" ]; then
        rm -rf "${DATA_DIR}/jobs"
        echo "Cleaned up data."
    fi

    echo "Done!"
    echo "To free disk space from Docker build cache, run: docker builder prune -a"
    echo "Note: This will remove all docker build cache."
}

trap cleanup EXIT

echo ""
echo "Digital Dissection"
echo "Press Ctrl+C or click Exit Tool to finish session."
echo "Open http://127.0.0.1:7050 in your browser."
echo ""

PYTHON_BIN="$(command -v python3 || command -v python)"

if ! "$PYTHON_BIN" -c "import yaml, jinja2" 2>/dev/null; then
    echo "Installing wizard dependencies (PyYAML, Jinja2)..."
    "$PYTHON_BIN" -m pip install --quiet --user -r wizard/requirements.txt 2>/dev/null \
        || "$PYTHON_BIN" -m pip install --quiet --user --break-system-packages -r wizard/requirements.txt \
        || { echo "Failed to install wizard dependencies. Run manually: $PYTHON_BIN -m pip install -r wizard/requirements.txt"; exit 1; }
fi

"$PYTHON_BIN" wizard/server.py &
WIZARD_PID=$!

if command -v open >/dev/null 2>&1; then
    open "http://127.0.0.1:7050" >/dev/null 2>&1 || true
fi

wait $WIZARD_PID
