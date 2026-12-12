#!/usr/bin/env bash
# Restore the original paired FASTQs using the archived ENA URLs and MD5s.
set -euo pipefail
root="$(cd "$(dirname "$0")/.." && pwd)"
python3 "$root/scripts/download_reads.py" "${1:-$root/SRR_Acc_List.txt}" "${2:-$root/data/raw}"
