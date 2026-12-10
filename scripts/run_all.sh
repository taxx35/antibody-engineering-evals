#!/usr/bin/env bash
# Run the complete analysis workflow.
set -euo pipefail
exec bash "$(dirname "$0")/reproduce.sh"
