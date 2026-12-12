from pathlib import Path
import csv, subprocess, os,re,collections, tempfile
root=Path(os.environ.get('PROJECT',Path(__file__).resolve().parents[3]))
path=Path('fastq_header_audit.tsv')
with path.open() as f:rows=[r for r in csv.DictReader(f,delimiter='\t') if r['window']=='start']
with tempfile.TemporaryDirectory() as t:
 exe=t+'/windows'
 subprocess.run(['cc','-O3','scripts/windows.c','-lz','-o',exe],check=True)
 for s in list(rows):
    if s['mate']!='1':continue
    hits=collections.defaultdict(list)
    for line in subprocess.check_output([exe,root/'data/raw'/(s['run']+'_1.fastq.gz')],text=True).splitlines():
        w,header=line.split('\t');code=header.split()[1];inst,run,fc,lane,tile,x,yd=code.split(':');hits[w,inst,run,fc,lane].append((tile,code))
    for (w,inst,run,fc,lane),arr in hits.items():
        rows.append(dict(s,window=w,instrument=inst,instrument_run=run,flowcell=fc,lane=lane,n=len(arr),tiles=','.join(sorted({a for a,_ in arr})),example=arr[0][1]))
with path.open('w') as f:
 out=csv.DictWriter(f,rows[0],delimiter='\t');out.writeheader();out.writerows(rows)
