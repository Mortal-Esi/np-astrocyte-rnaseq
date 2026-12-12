"""Compare a fresh investigation run to the frozen release, using table payloads and rendered figures."""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TABLES = {
    'sample_block_origin': '''confusion cross_series_alignments fastq_header_audit fingerprint_input_pilot fold_accuracy held_out_predictions library_contrast model_comparison permutation_nulls qc_metrics qc_tests residual_correlations residual_pc sample_influence sample_metadata_audit signature_members signature_scores signature_tests statistical_results'''.split(),
    'sample_block_final_audit': '''alignment_test alignments complement_enrichment_comparison complement_gene_comparison complement_score_comparison gene_models.tsv.gz library_scores_by_model matching_weights_by_model model_comparison pairwise_models prediction prediction_features reproduction_check residual_correlations residual_pca restricted_nulls.tsv.gz sample_order structure_statistics suffix_contrasts weight_similarity'''.split(),
    'external_complement_assessment': '''gene_level_results gene_mapping gene_set_results genome_wide_DESeq2 leave_one_gene_out metadata_audit permutations sample_scores'''.split(),
}


def content_digest(path):
    digest = hashlib.sha256()
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rb') as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def render_digest(path):
    if path.suffix == '.png':
        from PIL import Image
        with Image.open(path) as image:
            rgb = image.convert('RGB')
            digest = hashlib.sha256(str(rgb.size).encode())
            digest.update(rgb.tobytes())
            return digest.hexdigest()
    with tempfile.TemporaryDirectory() as temp_dir:
        prefix = Path(temp_dir) / 'page'
        subprocess.run(['pdftoppm', '-r', '144', str(path), str(prefix)], check=True, stderr=subprocess.PIPE)
        pages = sorted(Path(temp_dir).glob('page-*.ppm'))
        if not pages:
            raise ValueError(f'No rendered pages: {path}')
        digest = hashlib.sha256()
        for page in pages:
            digest.update(content_digest(page).encode())
        return digest.hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--frozen-root', default=ROOT, type=Path)
    for flag in ('origin', 'audit', 'microglia'):
        ap.add_argument('--' + flag, type=Path, help='Fresh output directory of that investigation')
    ap.add_argument('--figures', action='store_true', help='Compare all rendered pixels with Pillow and Poppler pdftoppm')
    ap.add_argument('--report', required=True, type=Path, help='Write a new tab-separated comparison file')
    args = ap.parse_args()
    if not any((args.origin,args.audit,args.microglia)):
        ap.error('Supply at least one investigation for comparison.')
    checks = []
    for (name, tables), fresh in zip(TABLES.items(), (args.origin,args.audit,args.microglia)):
        if fresh is None:
            continue
        frozen = args.frozen_root / 'investigations' / name
        if fresh.resolve() == frozen.resolve():
            ap.error('The comparison directories must be distinct.')
        paths = [(Path(n if n.endswith('.gz') else n + '.tsv'), content_digest, 'decompressed TSV bytes') for n in tables]
        if args.figures:
            paths.extend((p.relative_to(frozen), render_digest, 'RGB pixels, PDF at 144 dpi') for p in sorted((frozen/'figures').glob('*')) if p.suffix in ('.pdf','.png'))
        for rel, digest, method in paths:
            expected = digest(frozen/rel)
            observed = digest(fresh/rel) if (fresh/rel).is_file() else ''
            checks.append((name,str(rel),method,expected,observed,'match' if observed == expected else 'different or missing'))
    with args.report.open('x', newline='') as stream:
        writer = csv.writer(stream, delimiter='\t', lineterminator='\n')
        writer.writerow(['investigation','file','comparison','archived_digest','replayed_digest','status'])
        writer.writerows(checks)
    matches = sum(row[-1]=='match' for row in checks)
    print(f'{matches}/{len(checks)} comparisons matched')
    raise SystemExit(matches != len(checks))


if __name__ == '__main__':
    main()
