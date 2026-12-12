"""Reassemble the submitted Word file from its archived text, layout and scientific figures."""
import argparse
import hashlib
import json
from pathlib import Path
from zipfile import ZipFile, ZipInfo

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('output', type=Path, help='New output file, outside the preserved submission.')
parser.add_argument('--source', type=Path, required=True, help='Privately held OOXML parts directory with document.xml, parts.json and style archive.')
args = parser.parse_args()
source = args.source.resolve()
root = Path(__file__).resolve().parents[1]
with ZipFile(source/'word_styles_and_layout.zip') as styles, ZipFile(args.output, 'x') as doc:
    for part in json.loads((source/'parts.json').read_text()):
        kind, path = part['origin'].split(':', 1)
        data = styles.read(path) if kind == 'layout' else ((source/Path(path).name) if path.startswith('manuscript_source/') else (root/path)).read_bytes()
        info = ZipInfo(part['name'], tuple(part['date_time']))
        info.create_system = part['system']
        info.external_attr = part['attr']
        info.compress_type = part['method']
        doc.writestr(info, data)
print(hashlib.sha256(args.output.read_bytes()).hexdigest(), args.output)
