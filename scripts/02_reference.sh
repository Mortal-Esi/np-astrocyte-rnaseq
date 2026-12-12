#!/usr/bin/env bash
# Rebuild the GRCr8 transcriptome used in the paper. No genome/decoy index was used.
set -euo pipefail
cd "$(dirname "$0")/.."
case "${1:-list}" in
  list) awk -F '\t' '$1=="reference" {print $2, $3, $4}' provenance/public_inputs.tsv ;;
  go)
    python3 scripts/fetch_inputs.py reference
    if [ ! -e data/ref/REFERENCE_VERSION.txt ]; then
      cat > data/ref/REFERENCE_VERSION.txt <<'REF'
ensembl_release: 116
cdna: Rattus_norvegicus.GRCr8.cdna.all.fa.gz
ncrna: Rattus_norvegicus.GRCr8.ncrna.fa.gz
gtf: Rattus_norvegicus.GRCr8.116.gtf.gz
REF
    fi ;;
  *) echo 'Usage: bash scripts/02_reference.sh [list|go]' >&2; exit 2 ;;
esac
