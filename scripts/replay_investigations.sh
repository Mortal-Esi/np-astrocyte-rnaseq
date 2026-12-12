#!/usr/bin/env bash
# Run only in a working copy; these original analyses write their outputs in place.
set -euo pipefail
cd "$(dirname "$0")/.."
export PROJECT="$(pwd)"
case "${1:-help}" in
  origin)
    cd investigations/sample_block_origin
    mkdir -p figures
    python3 scripts/metadata.py
    python3 scripts/windows.py
    python3 scripts/join_sources.py
    for script in qc structure alignment models complement; do Rscript --vanilla "scripts/$script.R"; done
    python3 scripts/pilot.py ;;
  audit)
    cd investigations/sample_block_final_audit
    mkdir -p figures
    bash scripts/run.sh ;;
  microglia)
    cd investigations/external_complement_assessment
    mkdir -p figures
    python3 scripts/metadata.py
    # One-worker fgsea constructs a BiocParallel parameter. A fixed port avoids
    # a needless probe of local listening sockets in restricted environments.
    R_PARALLEL_PORT="${R_PARALLEL_PORT:-11907}" Rscript --vanilla scripts/analyze.R ;;
  *) echo 'Usage: bash scripts/replay_investigations.sh origin|audit|microglia' >&2; exit 2 ;;
esac
