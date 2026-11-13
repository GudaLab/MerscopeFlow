#!/usr/bin/env bash
set -euo pipefail
Rscript "$(dirname "$0")/download_public_example.R" "$@"
