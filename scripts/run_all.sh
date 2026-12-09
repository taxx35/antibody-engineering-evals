#!/usr/bin/env bash
# Compatibility entry point; the new wrapper includes the components omitted by the old one.
set -euo pipefail
exec bash "$(dirname "$0")/reproduce.sh"
