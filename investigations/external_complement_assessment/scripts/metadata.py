from pathlib import Path
import csv,gzip,re,tarfile,io
from collections import Counter
def table(path,rows):
    with open(path,'w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0],delimiter='\t')
        out.writeheader();out.writerows(rows)
metadata = Path('inputs/GSE243612.soft.gz')
if not metadata.exists(): metadata=Path(__file__).resolve().parents[3]/'provenance/metadata/GSE243612.subset.soft.gz'
soft=gzip.open(metadata,'rt').read()
count_rows=list(csv.reader(gzip.open('inputs/counts.gz','rt'),delimiter='\t'))
symbols=[r[0] for r in count_rows[1:]]
assert len(set(symbols))==len(symbols) and all(symbols)
sample_rows=[]
with tarfile.open('inputs/samples.tar') as arc:
    for block in re.split(r'^\^SAMPLE = ',soft,flags=re.M)[1:]:
        gsm=block.splitlines()[0]
        def field(name):
            return re.search(r'^!Sample_'+name+' = (.+)$',block,re.M)[1]
        title=field('title');_,arm,time,rep=title.split(', ')
        url=field('supplementary_file_1'); fname=url.split('/')[-1]
        sample=fname.removeprefix(gsm+'_').split('.')[0] if hasattr(str,'removeprefix') else fname[len(gsm)+1:].split('.')[0]
        assert sample==('con' if arm=='IR-813' else 'NPS')+rep[-1]
        assert 'treatment: '+arm in block and time=='24h'
        rows=list(csv.reader(io.TextIOWrapper(gzip.GzipFile(fileobj=arc.extractfile(fname))),delimiter='\t'))
        assert rows[0][1]==sample and [r[0] for r in rows[1:]]==symbols
        sample_rows.append(dict(gsm=gsm,column=sample,group=arm,replicate=rep,title=title,species=field('organism_ch1'),cell=field('source_name_ch1'),dose_ug_ml=200,hours=24,comparator='free IR-813',preparations='paper: >=3 independent cultures across cellular experiments; linkage per library unreported',sample_file=fname))
assert [r['column'] for r in sample_rows]==count_rows[0][1:] and len(set(r['gsm'] for r in sample_rows))==6
table('metadata_audit.tsv',sample_rows)
