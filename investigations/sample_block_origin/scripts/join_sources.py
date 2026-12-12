import csv,gzip,re,os,hashlib
from pathlib import Path
from collections import defaultdict
root=Path(os.environ.get('PROJECT',Path(__file__).resolve().parents[3]))
def read(p):
 with open(p) as f:return list(csv.DictReader(f,delimiter='\t'))
ena={x['run_accession']:x for x in read('sources/ena.tsv')}
geo={}
metadata = Path('sources/GSE256038_family.soft.gz')
if not metadata.exists(): metadata = root/'provenance/metadata/GSE256038.subset.soft.gz'
for rec in gzip.open(metadata,'rt').read().split('^SAMPLE = ')[1:]:
 g=defaultdict(list)
 for k,v in re.findall(r'^!Sample_(\w+) = (.*)$',rec,re.M):g[k].append(v.strip())
 geo[g['geo_accession'][0]]=g
md=read('sample_metadata_audit.tsv')
assert len(ena)==len(geo)==len(md)==32
for s in md:
 g=geo[s['gsm']];e=ena[s['run']]
 assert g['title']==[s['submitted_title']] and e['sample_alias']==s['gsm']
 assert any(s['BioSample'] in u for u in g['relation']) and any(s['Experiment'] in u for u in g['relation'])
 s.update({'ENA_'+k:v for k,v in e.items()})
 for k in ('title','platform_id','growth_protocol_ch1','treatment_protocol_ch1','extract_protocol_ch1','submission_date','instrument_model','data_processing'):
    s['GEO_'+k]=' | '.join(g[k])
with open('sample_metadata_audit.tsv','w') as f:
 w=csv.DictWriter(f,md[0],delimiter='\t');w.writeheader();w.writerows(md)
