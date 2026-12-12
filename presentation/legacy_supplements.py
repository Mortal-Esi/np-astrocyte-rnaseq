"""Reconstruct the marker CSV and scientific worksheets of Supplements 2 and 3."""
import argparse
import csv
import re
from pathlib import Path

from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter


def cell(value):
    if re.fullmatch(r'-?(0|[1-9]\d*)(\.\d+)?([Ee][+-]?\d+)?', value):
        return float(value)
    return value


def workbook(path, sources):
    wb = Workbook()
    for i, (name, source) in enumerate(sources):
        ws = wb.active if i == 0 else wb.create_sheet()
        ws.title = name
        if source.suffix == '.tsv':
            with source.open() as stream:
                for row in csv.reader(stream, delimiter='\t'):
                    ws.append([cell(s) for s in row])
        else:
            if name == 'SOURCES':
                ws.append(['Source documentation'])
            for line in source.read_text().splitlines():
                ws.append([line])
        for item in ws[1]:
            item.font = Font(bold=True, color='FFFFFF')
            item.fill = PatternFill('solid', fgColor='244761')
        ws.freeze_panes = 'A2'
        for j in range(1, ws.max_column + 1):
            ws.column_dimensions[get_column_letter(j)].width = 28 if ws.max_column > 1 else 110
    wb.save(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        parser.error('Choose an empty output directory.')
    results = args.root / 'results'
    with (results/'explore/marker_group_means.tsv').open() as source, (args.output/'Supplementary_file_1.csv').open('w',newline='') as target:
        reader = csv.reader(source, delimiter='\t')
        writer = csv.writer(target)
        writer.writerow(['marker', *next(reader)])
        writer.writerows(reader)
    markers = args.root/'data/marker_sources'
    inputs = [markers/'sets_source.tsv', markers/'liddelow_audit.tsv', results/'marker_sensitivity/external_gsea.tsv',
              results/'amplitude/external_matched.tsv', results/'amplitude/set_excess_over_amplitude.tsv',
              results/'amplitude/complement_genes.tsv', markers/'SOURCES.md']
    workbook(args.output/'Supplementary_file_2.xlsx', [(p.stem, p) for p in inputs])
    inputs = [results/'sample_complement'/s for s in ['model_estimates.tsv','block_estimates.tsv','library_scores.tsv','match_membership.tsv','README.md','sessionInfo.txt']]
    workbook(args.output/'Supplementary_file_3.xlsx', [(p.stem, p) for p in inputs])


if __name__ == '__main__':
    main()
