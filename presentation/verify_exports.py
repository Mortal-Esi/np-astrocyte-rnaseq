"""Check previously rebuilt outputs against the published submission files."""
import argparse
from itertools import zip_longest
from math import isclose
from pathlib import Path
from openpyxl import load_workbook
from pypdf import PdfReader

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--main',type=Path,required=True)
parser.add_argument('--legacy',type=Path,required=True)
parser.add_argument('--revision',type=Path,required=True)
args=parser.parse_args()
submission=Path(__file__).resolve().parents[1]/'submission'
for folder,filename in [(args.main,f'Fig{i}.tiff') for i in range(1,4)]+[(args.legacy,'Supplementary_file_1.csv'),(args.revision,'graphical_abstract.tif')]:
    assert (folder/filename).read_bytes()==(submission/filename).read_bytes(), filename
for i in [2,3,4]:
    filename=f'Supplementary_file_{i}.xlsx'
    original=load_workbook(submission/filename,read_only=True,data_only=True)
    rebuilt=load_workbook((args.revision if i==4 else args.legacy)/filename,read_only=True,data_only=True)
    assert original.sheetnames==rebuilt.sheetnames
    for name in original.sheetnames:
        info=(i==2 and name=='SOURCES') or (i==3 and name in ('README','sessionInfo'))
        differences=0
        for line,(before,after) in enumerate(zip_longest(original[name].values,rebuilt[name].values,fillvalue=()),1):
            for col,(x,y) in enumerate(zip_longest(before,after),1):
                if x==y or (x in (None,'') and y in (None,'')):continue
                if isinstance(x,(float,int)) and isinstance(y,(float,int)) and isclose(x,y,abs_tol=0.0,rel_tol=1e-13):continue
                if isinstance(x,str) and isinstance(y,str) and x.rstrip()==y.rstrip():continue
                if info:
                    differences+=1
                else:
                    raise ValueError(f'{filename} {name} row {line}, column {col}: differing scientific cell')
        if differences:
            print(f'{filename}, {name}: {differences} documentary cells differ; inspect original vs rebuilt provenance.')
    original.close()
    rebuilt.close()
filename='Supplementary_file_5.pdf'
original,rebuilt=[PdfReader(base/filename) for base in (submission,args.revision)]
assert len(original.pages)==len(rebuilt.pages)==3
for j,(before,after) in enumerate(zip(original.pages,rebuilt.pages),1):
    assert before.extract_text()==after.extract_text(), f'page {j} text differs'
    assert before.get_contents().get_data()==after.get_contents().get_data(), f'page {j} drawing operations differ'
print('Figure TIFFs, marker CSV, graphical abstract, scientific workbook cells and all three PDF drawing/text streams agree.')
