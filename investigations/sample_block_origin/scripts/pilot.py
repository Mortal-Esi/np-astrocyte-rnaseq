"""Small input-feasibility pilot only; no genotype inference."""
import gzip,os,csv
from pathlib import Path
r=Path(os.environ.get('PROJECT',Path(__file__).resolve().parents[3]))
rows=[]
for s in csv.DictReader(open(r/'samples.csv')):
 if s['group'] not in ('50A','500A'):continue
 with gzip.open(r/'data/raw'/(s['run']+'_1.fastq.gz'),'rt') as f:
  bases=0;marks=set(); lengths=[]
  for i in range(5000):
   h=f.readline(); seq=f.readline().strip(); f.readline();qual=f.readline().strip()
   assert len(qual)==len(seq)
   lengths.append(len(seq));bases+=len(seq);marks.update(qual)
 rows.append([s['run'],s['group'],s['replicate'],len(lengths),min(lengths),max(lengths),bases,','.join(str(ord(x)-33) for x in sorted(marks))])
with open('fingerprint_input_pilot.tsv','w') as f:
 w=csv.writer(f,delimiter='\t');w.writerow(['run','group','suffix','R1_records','min_length','max_length','bases','observed_phred33_values']);w.writerows(rows)
