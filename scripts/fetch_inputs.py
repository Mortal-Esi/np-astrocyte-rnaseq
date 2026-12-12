"""Retrieve only selected public inputs; preserve the archived SHA-256 by default."""
import argparse
import csv
import hashlib
import subprocess
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PIN = 'c3d8be450d541da9f7d377c76b1db4d8248d4108'
ARCHIVE = f'https://raw.githubusercontent.com/Mortal-Esi/np-astrocyte-rnaseq/{PIN}/'


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()


def history_url(path):
    if path.startswith('data/authors/') or path.endswith('biosamples.xml'):
        return ARCHIVE + ('data/biosamples.xml' if path.endswith('biosamples.xml') else path)
    return None


def retrieve(item, current_metadata):
    path = ROOT / item['path']
    expected = item['frozen_sha256']
    if path.exists():
        observed = digest(path)
        if observed != expected:
            raise ValueError(f'{path.relative_to(ROOT)} exists with SHA-256 {observed}; expected {expected}. Inspect this file separately.')
        print('Verified', path.relative_to(ROOT))
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    urls = [u for u in (history_url(item['path']), item['url']) if u]
    # Store only full successful downloads. Preserve an existing or mismatched local file.
    for url in urls:
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
            part = Path(tmp.name)
        try:
            proc = subprocess.run(['curl', '--fail', '--location', '--retry', '3', '--connect-timeout', '20',
                                   '--silent', '--show-error', '--output', str(part), url])
            if proc.returncode:
                continue
            observed = digest(part)
            if observed == expected:
                part.replace(path)
                print('Restored', path.relative_to(ROOT))
                return
            print(f'Archive drift at {url}: {observed}, expected {expected}')
            if current_metadata and (item['group'] in ('biosamples', 'origin', 'feasibility', 'paper')
                                     or item['path'].endswith('GSE243612.soft.gz')):
                alternate = path.with_name(path.name + '.current')
                if not alternate.exists():
                    part.replace(alternate)
                    print('Saved separately for comparison:', alternate.relative_to(ROOT))
        finally:
            part.unlink(missing_ok=True)
    raise RuntimeError(f'Could not restore the frozen bytes for {item["path"]}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('groups', nargs='+', choices=('reference','authors','biosamples','origin','paper','microglia','microglia-counts','feasibility'))
    parser.add_argument('--keep-current-metadata', action='store_true', help='Save changed upstream metadata as *.current for comparison.')
    args = parser.parse_args()
    with (ROOT / 'provenance/public_inputs.tsv').open() as f:
        rows = list(csv.DictReader(f, delimiter='\t'))
    failures = []
    for row in rows:
        if row['group'] in args.groups or ('microglia-counts' in args.groups and row['path'].split('/')[-1] in ('counts.gz', 'samples.tar')):
            try:
                retrieve(row, args.keep_current_metadata)
            except (ValueError, RuntimeError) as err:
                failures.append(str(err))
    if failures:
        raise SystemExit('\n'.join(failures))


if __name__ == '__main__':
    main()
