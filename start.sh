#!/bin/bash
# start.sh — Launch Digital Dissection

REBUILD=false

for arg in "$@"; do
    case "$arg" in
        --rebuild) REBUILD=true ;;
        *)         export DATA_DIR="$arg" ;;
    esac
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
    docker-compose down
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
echo "Press Ctrl+C to finish session. Session data will be erased."
echo ""

if [ "$REBUILD" = true ]; then
    echo "Forcing rebuild..."
    docker-compose up --build
else
    docker-compose up
fi
