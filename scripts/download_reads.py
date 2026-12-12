"""Resume ENA transfers and verify against the accession-specific archive manifest."""
import csv
import hashlib
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
runs = Path(sys.argv[1]).read_text().split()
out = Path(sys.argv[2])
out.mkdir(parents=True, exist_ok=True)
with (root / 'provenance/ena_fastq.tsv').open() as f:
    files = {r['filename']: r for r in csv.DictReader(f, delimiter='\t')}
if not runs or len(set(runs)) != len(runs):
    raise ValueError('Accession list is empty or contains duplicate runs')
for run in runs:
    for mate in (1, 2):
        f = files[f'{run}_{mate}.fastq.gz']
        path = out / f['filename']
        partial = path.with_suffix(path.suffix + '.part')
        if not path.exists():
            subprocess.run(['curl','--fail','--location','--continue-at','-','--retry','5',
                            '--output',str(partial),f['url']], check=True)
        candidate = path if path.exists() else partial
        md5 = hashlib.md5()
        with candidate.open('rb') as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b''):
                md5.update(chunk)
        if md5.hexdigest() != f['md5']:
            raise ValueError(f'Checksum mismatch for {candidate}; quarantine this file before retrying')
        if candidate == partial:
            partial.replace(path)
        print('Verified', path.name, flush=True)
