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

cleanup() {
    echo ""
    echo "Shutting down containers..."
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
"$PYTHON_BIN" wizard/server.py &
WIZARD_PID=$!

if command -v open >/dev/null 2>&1; then
    open "http://127.0.0.1:7050" >/dev/null 2>&1 || true
fi

wait $WIZARD_PID
