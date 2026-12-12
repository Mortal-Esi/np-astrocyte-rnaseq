import os, csv, gzip, json, re, zlib, struct, statistics
from pathlib import Path
from xml.etree import ElementTree as ET
root=Path(os.environ.get('PROJECT',Path(__file__).resolve().parents[3]))
def rows(path,sep=','):
    with open(path) as f:return list(csv.DictReader(f,delimiter=sep))
def save(name,records):
    with open(name,'w') as f:
        w=csv.DictWriter(f,records[0],delimiter='\t');w.writeheader();w.writerows(records)
samples=rows(root/'samples.csv')
runs={r['Run']:r for r in rows(root/'SraRunTable.csv')}
metadata = Path('sources/biosamples.xml')
if not metadata.exists(): metadata = root/'provenance/metadata/biosamples.subset.xml'
bs={r.get('accession'):r for r in ET.parse(metadata).iter('BioSample')}
md=[];headers=[];qc=[]
# Interior compressed-position windows are handled separately by windows.py.
def chunks(path):
    with gzip.open(path,'rb') as f: yield 'start',f.read(160000)
for s in samples:
    run=s['run'];r=runs[run];b=bs[r['BioSample']]; title=b.findtext('Description/Title')
    assert b.find("Ids/Id[@db='GEO']").text==s['gsm'] and title.endswith('0'+s['replicate'][-1])
    md.append(dict(**s,**r,submitted_title=title,srs=b.find("Ids/Id[@db='SRA']").text,biosample_fields=json.dumps({x.get('attribute_name'):x.text for x in b.iter('Attribute')})))
    for mate in [1,2]:
        path=root/'data/raw'/f'{run}_{mate}.fastq.gz'
        for chunk,data in chunks(path):
            h=re.findall(rb'^@(?:SRR\d+\.\d+) (\S+)',data,re.M)[:500]
            assert h
            parts=[re.fullmatch(r'([^:]+):(\d+):([^:]+):(\d+):(\d+):\d+:\d+/(\d)',x.decode()).groups() for x in h]
            for key in sorted(set(p[:4] for p in parts)):
                chosen=[p for p in parts if p[:4]==key]
                headers.append(dict(run=run,group=s['group'],suffix=s['replicate'],mate=mate,window=chunk,n=len(chosen),instrument=key[0],instrument_run=key[1],flowcell=key[2],lane=key[3],tiles=','.join(sorted({p[4] for p in chosen})),direction=chosen[0][5],index='not present',example=h[0].decode()))
    q=json.loads((root/f'results/qc/fastp/{run}.json').read_text())
    a=json.loads((root/f'results/salmon/{run}/aux_info/meta_info.json').read_text())
    t=q['summary']['before_filtering'];N=t['total_reads']
    qc.append(dict(run=run,group=s['group'],suffix=s['replicate'],reads=N,gc=t['gc_content'],duplication=q['duplication']['rate'],adapter_fraction=q['adapter_cutting']['adapter_trimmed_reads']/N,avg_read_len=t['total_bases']/N,Q20=t['q20_rate'],Q30=t['q30_rate'],insert_peak=q['insert_size']['peak'],mapped_pct=a['percent_mapped'],fragment_mean=a['frag_length_mean'],fragment_sd=a['frag_length_sd'],R1_cycle1_GC=q['read1_before_filtering']['content_curves']['GC'][0],R2_cycle1_GC=q['read2_before_filtering']['content_curves']['GC'][0]))
save('sample_metadata_audit.tsv',md);save('qc_metrics.tsv',qc);save('fastq_header_audit.tsv',headers)
