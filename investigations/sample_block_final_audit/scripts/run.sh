#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PROJECT="${PROJECT:-$(cd ../.. && pwd)}"
export AUDIT_CACHE="$(mktemp -d)"
trap 'rm -rf "$AUDIT_CACHE"' EXIT
python3 scripts/gtf_map.py "$PROJECT/data/ref/Rattus_norvegicus.GRCr8.116.gtf.gz" "$AUDIT_CACHE/tx2gene.tsv"
Rscript --vanilla scripts/fit.R
Rscript --vanilla scripts/structure.R
Rscript --vanilla scripts/scores.R
Rscript --vanilla scripts/order_check.R
Rscript --vanilla scripts/verify.R
python3 scripts/manifest.py
