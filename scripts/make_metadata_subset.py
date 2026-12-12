"""Extract the public metadata fields consumed in this project's computational checks."""
from pathlib import Path
import argparse
import gzip
import re
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
FIELDS = {
    'GSE256038': {
        'title','geo_accession','platform_id','growth_protocol_ch1','treatment_protocol_ch1',
        'extract_protocol_ch1','submission_date','instrument_model','data_processing','relation',
    },
    'GSE243612': {'title','geo_accession','source_name_ch1','organism_ch1','characteristics_ch1','supplementary_file_1'},
}


def subset_soft(accession, path, output):
    text = gzip.open(path, 'rt').read()
    lines = []
    for block in re.split(r'^\^SAMPLE = ', text, flags=re.M)[1:]:
        gsm, _, fields = block.partition('\n')
        lines.append('^SAMPLE = ' + gsm)
        for key, value in re.findall(r'^!Sample_(\w+) = (.*)$', fields, re.M):
            if key in FIELDS[accession]:
                lines.append('!Sample_' + key + ' = ' + value)
    with (output / (accession + '.subset.soft.gz')).open('wb') as stream:
        with gzip.GzipFile(filename='',fileobj=stream,mode='wb',mtime=0) as writer:
            writer.write(('\n'.join(lines)+'\n').encode())


def subset_biosamples(path, output):
    collection = ET.Element('BioSampleSet')
    for full in ET.parse(path).getroot().findall('BioSample'):
        sample = ET.SubElement(collection, 'BioSample', {'accession': full.attrib['accession']})
        desc = ET.SubElement(sample, 'Description')
        ET.SubElement(desc, 'Title').text = full.findtext('Description/Title')
        ids = ET.SubElement(sample, 'Ids')
        for field in full.findall('Ids/Id'):
            if field.get('db') in ('GEO','SRA'):
                ET.SubElement(ids,'Id',{'db': field.get('db')}).text = field.text
        attrs = ET.SubElement(sample, 'Attributes')
        for field in full.findall('Attributes/Attribute'):
            name = field.get('attribute_name')
            if name in ('source_name','cell type','treatment','geo_loc_name','collection_date'):
                ET.SubElement(attrs,'Attribute',{'attribute_name':name}).text=field.text
    ET.ElementTree(collection).write(output/'biosamples.subset.xml', encoding='utf-8', xml_declaration=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, default=ROOT)
    parser.add_argument('--output', type=Path, default=ROOT/'provenance/metadata')
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    subset_biosamples(args.inputs/'data/biosamples.xml',args.output)
    subset_soft('GSE256038',args.inputs/'investigations/sample_block_origin/sources/GSE256038_family.soft.gz',args.output)
    subset_soft('GSE243612',args.inputs/'investigations/external_complement_assessment/inputs/GSE243612.soft.gz',args.output)
