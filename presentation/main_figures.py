"""Reproduce the submitted TIFFs from their lossless prepress masters."""
import argparse
from pathlib import Path
from PIL import Image

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path, required=True)
args = parser.parse_args()
args.output.mkdir(parents=True, exist_ok=True)
if any(args.output.iterdir()):
    parser.error('Choose an empty output directory.')
width = round(17.1 / 2.54 * 600)
for i in range(1, 4):
    name = f'Fig{i}.tiff'
    with Image.open(Path(__file__).with_name('prepress')/name) as image:
        height = round(image.height * width / image.width)
        image.resize((width, height), Image.Resampling.LANCZOS).save(
            args.output / name, dpi=(600, 600), compression='tiff_lzw')
