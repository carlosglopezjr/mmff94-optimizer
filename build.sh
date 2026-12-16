#!/bin/bash

set -e

cd "$(dirname "$0")"

podman build -t mmff94-energy -f Containerfile .

echo "MMFF94 container successfully built."
