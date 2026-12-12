"""Verify an extracted candidate against its file manifest using Python 3."""
import csv
import hashlib
from pathlib import Path

root = Path(__file__).resolve().parents[1]
manifest = root / 'public_release_manifest.tsv'
failures = []
checked = 0
with manifest.open(encoding='utf-8', newline='') as stream:
    for row in csv.DictReader(stream, delimiter='\t'):
        if row['disposition'] != 'include':
            continue
        path = root / row['path']
        if not path.is_file() or path.stat().st_size != int(row['bytes']):
            failures.append(row['path'])
            continue
        digest = hashlib.sha256()
        with path.open('rb') as source:
            for chunk in iter(lambda: source.read(1024 * 1024), b''):
                digest.update(chunk)
        if digest.hexdigest() != row['sha256']:
            failures.append(row['path'])
        checked += 1
if failures:
    raise SystemExit('Missing or changed files:\n' + '\n'.join(failures))
print(f'Verified {checked} included files. The manifest digest is in the external SHA256SUMS file.')
