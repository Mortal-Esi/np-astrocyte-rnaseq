#!/usr/bin/env bash
# Validate packaged metadata from the project root without moving personal files.
set -euo pipefail
cd "$(dirname "$0")/.."
python3 - <<'PY'
import csv
from collections import Counter
from pathlib import Path
with open('samples.csv') as f:
    rows = list(csv.DictReader(f))
assert len(rows) == 32 and len({row['run'] for row in rows}) == 32
groups = Counter(row['group'] for row in rows)
assert groups == {f'{size}{dose}': 4 for size in (50,500) for dose in 'ABCD'}
runs = {row['run'] for row in rows}
assert runs == set(Path('SRR_Acc_List.txt').read_text().split())
with open('SraRunTable.csv') as f:
    records = list(csv.DictReader(f))
assert len(records) == 32 and {row['Run'] for row in records} == runs
print('Verified all 32 library IDs and eight exposure groups')
PY
