#!/usr/bin/env bash
# Build the dataset Docker image and generate one (X, y) training sample.
#
# Usage:
#   ./generate_sample_build_and_run.sh <output_dir> <sample_id> [--seed S] [--n-replicates M]
#
# Example:
#   ./generate_sample_build_and_run.sh ./ml_output 0 --seed 42 --n-replicates 100

set -e

OUTPUT_DIR="$(realpath "${1:?output_dir required}")"
SAMPLE_ID="${2:?sample_id required}"
mkdir -p "${OUTPUT_DIR}"

docker build -t genevol_dataset -f Dockerfile.dataset .

docker run --rm \
    -v "${OUTPUT_DIR}:/app/genevol/dataset_output" \
    genevol_dataset \
    --sample-id "${SAMPLE_ID}" \
    "${@:3}"
