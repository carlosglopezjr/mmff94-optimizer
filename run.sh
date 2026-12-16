#!/bin/sh

set -e

cd "$(dirname "$0")"

if [ "$#" -ne 1 ]; then
    echo "Usage: ./run.sh <mol2_file>"
    exit 1
fi

podman run --rm \
    -v "$PWD/molecules:/app/molecules:ro" \
    -v "$PWD/src/optimized_molecules:/app/src/optimized_molecules:ro" \
    mmff94-energy "$1"
