from pathlib import Path
import csv,gzip,re,math
from xlsxwriter import Workbook
from PIL import Image,ImageDraw,ImageFont
from pypdf import PdfReader,PdfWriter,Transformation
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.utils import simpleSplit
from io import BytesIO

import argparse
import subprocess
import tempfile
parser=argparse.ArgumentParser(description="Rebuild the revised supplementary workbook, figures and graphical abstract without changing the manuscript.")
parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
parser.add_argument("--output", type=Path, required=True, help="New or empty destination directory")
parser.add_argument("--font", required=True, help="TrueType font path or installed font filename; the original used Arial.ttf")
parser.add_argument("--bold-font", required=True, help="Bold variant; the original used Arial Bold.ttf")
args=parser.parse_args()
out=args.output.resolve()
out.mkdir(parents=True,exist_ok=True)
if any(out.iterdir()):
    parser.error("Choose an empty output directory.")
a=args.root/'investigations/sample_block_final_audit'
m=args.root/'investigations/external_complement_assessment'

wb=Workbook(out/'Supplementary_file_4.xlsx',{'constant_memory':True,'strings_to_formulas':False,'strings_to_urls':False})
index=wb.add_worksheet('Contents')
header=wb.add_format({'bold':True,'font_color':'white','bg_color':'#244761','valign':'vcenter','text_wrap':True})
wrap=wb.add_format({'text_wrap':True,'valign':'top'})
index.set_column(0,0,29);index.set_column(1,1,104)
index.write_row(0,0,['Supplementary file 4','Three-model astrocyte sensitivity and independent microglial comparison'],header)
notes=[
('Astrocyte contrast','At 100 µg/mL, the change from control at 50 nm minus the change from control at 500 nm. Individual gene estimates are unshrunken DESeq2 log2 fold changes. Library scores use log2(normalized count + 0.5).'),
('Models','A fits exposure group only. B fits a shared additive suffix effect. C estimates suffix effects separately within each particle series. The 32 libraries are reused across fits. The high-dose score regressions use the 16 relevant libraries. Biological pairing is unresolved.'),
('Score weighting','Fixed weights come from model B. Rebuilt weights use the 500 nm ranking in each model. Each target has weight 1/18, divided among eligible non-complement neighbors within 50 ranks. Excess is the complement score minus its weighted background.'),
('Microglial contrast','PSNP minus free IR-813 at 24 h. Six libraries, three per arm. The primary score uses all eligible original genes with equal weight. The score CI and Welch P assume independent preparations. The 20-label enumeration additionally assumes exchangeability.'),
('Gene-level concordance','Compare the microglial log2FoldChange with log2FC_50nm (high dose vs own control). log2FC_difference is the astrocyte 50 minus 500 nm contrast. It answers a different question.'),
('Statistical columns','SE and lfcSE are standard errors. lower and upper are pointwise 95% limits. pvalue and nominal_p are unadjusted. padj is genome-wide BH for gene results. p.adjust in astrocyte enrichment is BH within three targeted sets. NA denotes unavailable or ineligible values.'),
('Sources','GSE256038 and GSE243612 (Gene Expression Omnibus). Microglia: Paing et al., doi:10.1016/j.scitotenv.2024.171681. The Protocol sheet records the prospective plan and original checksums.'),
]
for r,(k,v) in enumerate(notes,1):
 index.write(r,0,k);index.write(r,1,v,wrap);index.set_row(r,38)
r=len(notes)+2
index.write_row(r,0,['Worksheet','Contents'],header)
def add_index(name,description):
 global r
 r+=1;index.write_url(r,0,"internal:'"+name+"'!A1",string=name);index.write(r,1,description,wrap);index.set_row(r,29)
spec=[
(a,'model_comparison.tsv','Astrocyte designs','Design formulae, ranks, error degrees of freedom, independent filtering and discovery counts.'),
(a,'pairwise_models.tsv','Discovery overlap','Gene-level correlations and overlap between each pair of models.'),
(a,'complement_score_comparison.tsv','Astrocyte score contrasts','Within-series changes and their difference, before and after background subtraction.'),
(a,'library_scores_by_model.tsv','Astrocyte libraries','Every library score by model and matching strategy.'),
(a,'complement_enrichment_comparison.tsv','Astrocyte enrichment','High-dose targeted GSEA results and leading-edge genes for complement.'),
(a,'complement_gene_comparison.tsv','Astrocyte panel genes','Model-specific Wald estimates for the 18 complement members.'),
(a,'matching_weights_by_model.tsv','Astrocyte background weights','Per-target and neighbor matching weights.'),
(a,'suffix_contrasts.tsv','Suffix contrasts','Descriptive changes by suffix for each model and matching strategy.'),
(a,'weight_similarity.tsv','Background overlap','Overlap, distance and effective size of matching weights.'),
(a,'structure_statistics.tsv','Suffix structure','Residual-structure and prediction statistics with restricted label permutations.'),
(a,'alignments.tsv','Cross-series alignment','All 24 centroid correspondences between particle-size series.'),
(a,'sample_order.tsv','Astrocyte sample IDs','Accession and treatment crosswalk for the 32 libraries.'),
(a,'residual_pca.tsv','Residual PCs','Library-level components after removing exposure-group means.'),
(a,'residual_correlations.tsv','Residual correlations','Pairwise expression-profile correlations after removal of exposure-group means.'),
(a,'prediction.tsv','Suffix prediction','Predictions made while holding out each complete exposure group.'),
(a,'restricted_nulls.tsv.gz','Restricted nulls','Randomization results by draw. Blank components can occur when analyses use different draw counts.'),
(m,'frozen_members.tsv','Frozen membership','All 18 original gene IDs and symbols.'),
(m,'gene_mapping.tsv','Microglial mapping','Direct or verified alias mapping and filter status.'),
(m,'sample_scores.tsv','Microglial libraries','Sample metadata, count totals, size factors and individual scores.'),
(m,'gene_set_results.tsv','Microglial tests','Welch, exact enumeration, preranked GSEA and CAMERA.'),
(m,'gene_level_results.tsv','Cross-dataset genes','External gene results alongside original astrocyte estimates.'),
(m,'leave_one_gene_out.tsv','Microglial omissions','Treated-minus-control mean score after dropping each eligible gene.'),
(m,'permutations.tsv','Microglial allocations','All 20 possible allocations of three libraries per group.'),
(a,'gene_models.tsv.gz','Astrocyte genome-wide','Full gene-wise fits for designs A, B and C.'),
(m,'genome_wide_DESeq2.tsv','Microglial genome-wide','Full filtered gene universe for the microglial Wald test.'),
]
for folder,file,name,description in spec:
 sh=wb.add_worksheet(name);add_index(name,description)
 op=gzip.open if file.endswith('.gz') else open
 with op(folder/file,'rt') as stream:
  rows=csv.reader(stream,delimiter='\t');cols=next(rows);sh.write_row(0,0,cols,header)
  widths=[max(13,len(k)+2) for k in cols]
  for n,row in enumerate(rows,1):
   vals=[]
   for j,s in enumerate(row):
    widths[j]=min(60,max(widths[j],min(len(s)+1,58)))
    if re.fullmatch(r'-?(0|[1-9][0-9]*)(\.\d+)?([Ee][+-]?\d+)?',s):
     s=float(s) if ('.' in s or 'e' in s.lower()) else int(s)
    vals.append(s)
   sh.write_row(n,0,vals)
  for j,width in enumerate(widths):sh.set_column(j,j,width)
  sh.autofilter(0,0,n,len(cols)-1);sh.freeze_panes(1,1);sh.set_row(0,32)
sh=wb.add_worksheet('Protocol');add_index('Protocol','Prespecified microglial analysis and SHA-256 provenance, copied from the frozen source files.')
sh.set_column('A:A',28);sh.set_column('B:B',108);sh.write_row(0,0,['Record','Text'],header)
n=0
for f in ['frozen_analysis_plan.md','freeze.sha256','inputs.sha256']:
 for line in (m/f).read_text().splitlines():
  if line.strip():
   n+=1;sh.write(n,0,f);sh.write(n,1,line,wrap);sh.set_row(n,max(24,18*math.ceil(len(line)/99)))
wb.close()

with tempfile.TemporaryDirectory() as work:
 chart_path=Path(work)/'paired_genes.pdf'
 subprocess.run(['Rscript','--vanilla',str(Path(__file__).with_name('paired.R')),str(m/'gene_level_results.tsv'),str(chart_path)],check=True)
 paired_pdf=BytesIO(chart_path.read_bytes())
figpages=[(a/'figures/fixed_vs_rebuilt.pdf','S1. Astrocyte contrasts under three models','Difference between 50 and 500 nm high-dose responses after subtracting the matched background. A fits group alone, B a shared suffix effect and C separate suffix effects by series. Bars show conditional 95% intervals. Fixed matching uses the original shared-suffix weights. Rebuilt matching ranks the 500 nm response within each model. The same 16 libraries enter every displayed contrast.'),
(m/'figures/library_scores.pdf','S2. Complement scores in individual microglial libraries','Each point represents one rat microglial RNA-seq library (three per arm). The score averages log2(normalized count + 0.5) for 16 eligible genes. The difference between the two group means was +0.272, with a Welch 95% interval of -0.231 to +0.774.'),
(paired_pdf,'S3. Gene-level responses across the two studies','Microglial changes compare particle exposure with free dye. Astrocyte changes compare the 50 nm high-dose series with its own control. Fifteen of 16 eligible genes changed in the same direction. C1r showed a small decline in astrocytes and an increase in microglia.')]
w=PdfWriter()
for file,title,legend in figpages:
 buf=BytesIO();c=Canvas(buf,pagesize=(612,685));c.setFillColorRGB(.12,.25,.33);c.setFont('Helvetica-Bold',18);c.drawString(35,631,title);c.setFont('Helvetica',10);c.drawString(35,658,'SUPPLEMENTARY FILE 5       |       COMPLEMENT TRANSCRIPTION')
 for j,line in enumerate(simpleSplit(legend,'Helvetica',11,535)):c.drawString(35,105-j*16,line)
 c.showPage();c.save();buf.seek(0)
 page=PdfReader(buf).pages[0];chart=PdfReader(file).pages[0];box=chart.mediabox;scale=min(530/float(box.width),482/float(box.height))
 page.merge_transformed_page(chart,Transformation().scale(scale).translate((612-float(box.width)*scale)/2,130+(482-float(box.height)*scale)/2))
 w.add_page(page)
w.add_metadata({'/Title':'Supplementary figures | Complement transcription in two rat glial studies','/Author':''})
w.write(out/'Supplementary_file_5.pdf')
# Journal graphical abstract, at 300 dpi and 5:2 aspect.
im=Image.new('RGB',(1800,720),'white');dr=ImageDraw.Draw(im)
def label(x,y,t,size,bold=False,colour='#153747'):
 f=ImageFont.truetype(args.bold_font if bold else args.font,size)
 assert x+dr.textlength(t,font=f)<1795,(t,dr.textlength(t,font=f))
 dr.text((x,y),t,font=f,fill=colour)
label(55,32,'Complement transcription after polystyrene exposure',58,True)
label(55,142,'Rat astrocytes',50,True);label(1000,142,'Rat microglia',50,True)
dr.line((955,150,955,645),fill='#b9c9cd',width=3)
label(55,224,'50 vs 500 nm, 7 days, 100 µg/mL',43)
label(55,302,'Excess contrast (95% interval)',40,True)
for y,t in [(380,'Group only       +0.47 (−0.09 to +1.04)'),(459,'Shared suffix    +0.43 (+0.10 to +0.76)'),(538,'Within series    +0.44 (+0.04 to +0.84)')]:label(55,y,t,41)
label(1000,224,'30–50 nm vs free dye, 24 hours',43)
label(1000,302,'15 of 16 genes',52,True,'#147967')
label(1000,376,'agreed in direction with the',43)
label(1000,436,'50 nm astrocyte response.',43)
label(1000,531,'Mean score difference +0.27',43)
label(1000,588,'(95% interval −0.23 to +0.77)',41)
im.save(out/'graphical_abstract.tif',dpi=(300,300),compression='tiff_lzw')
