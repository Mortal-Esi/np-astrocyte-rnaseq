"""Verification of submission numbers from released tables. No models are refitted."""
import argparse
import csv
import gzip
import io
import itertools
import math
import statistics
import subprocess
from collections import Counter
from decimal import Decimal
from pathlib import Path
from zipfile import ZipFile

from docx import Document
from PIL import Image

root = Path(__file__).resolve().parents[1]
submission = root/'submission'
results = root/'results'
block = root/'investigations/sample_block_final_audit'
micro = root/'investigations/external_complement_assessment'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--manuscript', type=Path, help='Optional, separately held Word file for editorial checks.')
args = parser.parse_args()
table_dir = root/'presentation/tables'
tables = []
for number in range(1, 4):
    with (table_dir/f'table_{number}.tsv').open(newline='') as f:
        tables.append(list(csv.reader(f, delimiter='\t')))
if args.manuscript:
    doc = Document(args.manuscript)
    assert [[[c.text for c in r.cells] for r in t.rows] for t in doc.tables] == tables
    assert any('25 omissions, 0.00265' in paragraph.text for paragraph in doc.paragraphs)


def read(file):
    with (gzip.open if file.suffix == '.gz' else open)(file,'rt') as stream:
        return list(csv.DictReader(stream,delimiter='\t'))


def expect(observed, shown):
    """Allow one half unit of the last printed decimal, including scientific notation."""
    number = Decimal(shown.lstrip('+').replace('−','-'))
    tolerance = float(Decimal(1).scaleb(number.as_tuple().exponent))/2
    assert abs(float(observed) - float(number)) <= tolerance + 1e-14, (observed, shown)


def passed(v):
    return v != 'NA' and float(v) < 0.05


sets = {'Complement':'complement_activation','Ciliary/ependymal':'ependymal_cilia','Homeostatic astrocyte':'homeostatic_astro'}
one = {r['set']:r for r in read(results/'amplitude/set_excess_over_amplitude.tsv')}
targeted = read(results/'interaction/targeted_sets.tsv')
doses = read(results/'dose_sensitivity/pathway_stability.tsv')
for t,table in enumerate(tables,1):
    for cells in table[1:]:
        if t==1:
            label,count = cells[0].rsplit(' (',1)
            rec=one[sets[label]]
            assert int(count[:-1])==int(rec['n_represented'])
            for k,printed in zip(['observed_mean_diff','matched_null_mean','excess','BH_three_sets'],cells[1:]):
                expect(rec[k],printed)
        else:
            if t==2:
                fits=[r for r in targeted if r['pathway']==sets[cells[0]]]
                fdr='padj'
                assert all(int(r['size'])==int(cells[1]) for r in fits)
            else:
                fits=[r for r in doses if r['dose']==cells[0] and r['ID']==sets[cells[1]]]
                fdr='FDR_six_tests'
            full=next(r for r in fits if r['fit']=='full')
            expect(full['NES'],cells[2]);expect(full[fdr],cells[3])
            assert f'{sum(passed(r[fdr]) for r in fits)}/{len(fits)}'==cells[4]
print('All numeric cells and stability counts in Tables 1-3 agree at printed precision.')

masters = ['fig3_volcano','fig5_signatures','fig7_dose_response']
if args.manuscript:
    with ZipFile(args.manuscript) as z:
        media = [z.read(n) for n in z.namelist() if n.startswith('word/media/')]
    assert len(media)==3
    for i,stem in enumerate(masters,1):
        assert (results/'figures'/f'{stem}.png').read_bytes() in media
for i in range(1, 4):
    with Image.open(root/f'presentation/prepress/Fig{i}.tiff') as original, Image.open(submission/f'Fig{i}.tiff') as final:
        width=round(17.1/2.54*600)
        size=(width,round(original.height*width/original.width))
        assert original.resize(size,Image.Resampling.LANCZOS).tobytes() == final.tobytes()
print('The three journal TIFFs match the resized prepress masters pixel-for-pixel.')

raw=read(results/'deseq2/deg_summary.tsv')
assert [int(next(r for r in raw if r['contrast']==f'{s}D_vs_{s}A')['padj05_FC1.5']) for s in ('50','500')]==[1028,2215]
assert [len(read(results/f'confidence/high_confidence_DEGs_{s}nm.tsv')) for s in ('50','500')]==[610,1741]
val = read(results/'validation/validation_summary.tsv')
for size,expected in [('50',(531,497,474,95.4,0.93)),('500',(1274,1156,1122,97.1,0.94))]:
    r=next(r for r in val if r['contrast']==f'{size}D_vs_{size}A')
    for key,v in zip(('authors_DEG','authors_DEG_in_shared','both','pct_authors_DEG_recovered','cor_spearman'),expected):
        expect(r[key],str(v))
    assert float(r['same_direction_in_both'])==100
genes=read(results/'interaction/interaction_genes.tsv.gz')
assert len(genes)==16726
hits=[r for r in genes if passed(r['full_padj'])]
assert len(hits)==990 and sum(float(r['full_log2'])>0 for r in hits)==707
assert sum(r['loo_same_sign']=='TRUE' for r in hits)==990
assert sum(r['direction_stable']=='TRUE' for r in hits)==926 and sum(r['strict_stable']=='TRUE' for r in hits)==144
assert sum(float(r['baseMean'])>=20 for r in hits)==987
sets_genes=read(results/'amplitude/complement_genes.tsv')
expect(statistics.mean(float(r['log2FC_50nm']) for r in sets_genes),'+0.319')
expect(statistics.mean(float(r['log2FC_500nm']) for r in sets_genes),'−0.269')
for s,up,down in [('50',6,3),('500',1,9)]:
    vals=[float(r[f'log2FC_{s}nm']) for r in sets_genes if passed(r[f'padj_{s}nm'])]
    assert sum(x>0 for x in vals)==up and sum(x<0 for x in vals)==down
comp=read(block/'complement_score_comparison.tsv')
for model,est,lo,hi,p in [('A','0.473','-0.091','1.037','0.093'),('B','0.431','0.099','0.762','0.017'),('C','0.438','0.039','0.836','0.036')]:
    rows=[r for r in comp if r['model']==model and r['matching']=='rebuilt' and r['comparison']=='difference' and r['response']=='excess']
    assert len(rows)==1
    for k,target in zip(('estimate','lower','upper','nominal_p'),(est,lo,hi,p)):expect(rows[0][k],target)
    libraries=[r for r in read(block/'library_scores_by_model.tsv') if r['model']==model and r['matching']=='rebuilt']
    mean=lambda g,k:statistics.mean(float(r[k]) for r in libraries if r['group']==g)
    delta=lambda s,k:mean(s+'D',k)-mean(s+'A',k)
    expect(delta('50','excess')-delta('500','excess'),est)
    expect(delta('50','complement'),'+0.271');expect(delta('500','complement'),'-0.304')
assert [int(r['significant']) for r in read(block/'model_comparison.tsv')]==[89,990,1001]
m=next(r for r in read(block/'pairwise_models.tsv') if (r['first'],r['second'])==('B','C'))
assert int(m['overlap'])==int(m['shared_same_direction'])==902
enrich=[r for r in read(block/'complement_enrichment_comparison.tsv') if r['ID']=='complement_activation']
for r,nes,p in zip(enrich,('1.817','1.968','1.985'),('0.00518','0.000577','0.000444')):
    expect(r['NES'],nes);expect(r['p.adjust'],p)
print('Astrocyte high-dose gene counts, recovery, sign checks, three fitted models and library contrasts agree.')

ext=read(micro/'gene_level_results.tsv')
pan=[r for r in ext if r['eligible']=='TRUE']
assert len(ext)==18 and len(pan)==16 and {r['gene_symbol'] for r in ext if r not in pan}=={'A2m','Crp'}
agree=[r for r in pan if float(r['log2FC_50nm'])*float(r['log2FoldChange'])>0]
assert len(agree)==15 and sum(float(r['log2FoldChange'])>0 for r in agree)==10
assert {r['gene_symbol'] for r in pan if r not in agree}=={'C1r'}
assert sum(passed(r['padj']) for r in pan)==11
s=read(micro/'sample_scores.tsv')
control=[float(r['score']) for r in s if r['group']=='IR-813']
treated=[float(r['score']) for r in s if r['group']!='IR-813']
assert len(control)==len(treated)==3
expect(statistics.mean(treated),'9.782');expect(statistics.mean(control),'9.510')
diff=statistics.mean(treated)-statistics.mean(control)
expect(diff,'+0.272')
total=treated+control
null=[(2*sum(group)-sum(total))/3 for group in itertools.combinations(total,3)]
assert len(null)==20 and sum(abs(x)>=abs(diff)-1e-12 for x in null)==4
# Base R supplies the t quantiles and tail probabilities for the Welch interval.
r_command="a<-scan('stdin',quiet=TRUE);t<-t.test(a[1:3],a[4:6]);cat(t$conf.int,t$p.value)"
v=subprocess.run(['Rscript','--vanilla','-e',r_command],text=True,input=' '.join(map(str,total)),check=True,capture_output=True)
for x,shown in zip(v.stdout.split(),('-0.231','0.774','0.177'),strict=True):expect(x,shown)
om=[float(r['delta']) for r in read(micro/'leave_one_gene_out.tsv')]
expect(min(om),'0.188');expect(max(om),'0.389')
print('External score, Welch uncertainty, all 20 label allocations, 15/16 gene directions and omission range agree.')

# Supporting counts are checked against the deposited/released summaries to avoid refitting.
qc=read(root/'investigations/sample_block_origin/qc_metrics.tsv')
mapping_rates=[float(x['mapped_pct']) for x in qc]
assert len(mapping_rates)==32
expect(min(mapping_rates),'83.9');expect(max(mapping_rates),'88.1')
structure=read(block/'structure_statistics.tsv')
expect(100*float(next(x['observed'] for x in structure if x['statistic']=='frac')),'64.3')
alignment=read(block/'alignment_test.tsv')[0]
expect(alignment['identity_correlation'],'0.807')
assert math.isclose(float(alignment['p_exact']),1/24)
perm=read(results/'block_validation/permutation_summary.tsv')
assert [(r['observed'],r['min'],r['max'],r['draws']) for r in perm]==[('4320','1382','1662','39'),('5736','2839','3186','39')]
omni=read(results/'dose_response/gene_tests.tsv.gz')
assert sum(passed(r['omnibus_FDR']) for r in omni)==852
assert [sum(passed(r[f'dose{dose}_FDR']) for r in omni) for dose in (1,10,100)]==[1,0,990]
shrink=read(results/'amplitude/shrunken_amplitude.tsv')[0]
raw_amp=read(results/'amplitude/global_amplitude.tsv')[0]
for k,shown in zip(('median_abs_50','median_abs_500','slope'),('0.113','0.162','0.483')):expect(shrink[k],shown)
for k,shown in zip(('median_abs_l50','median_abs_l500','slope_50_on_500'),('0.207','0.223','0.453')):expect(raw_amp[k],shown)
om=read(results/'dose_response/omit_one_gene.tsv')
assert len(om)==25
largest=max(float(r['FDR_across_omissions']) for r in om)
expect(largest,'0.0026483123871001')
expect(largest,'0.00265')
print("Maximum BH-adjusted omission P agrees with the corrected reported value of 0.00265.")
by_suffix=read(results/'sample_complement/block_estimates.tsv')
for key,lo,hi in [('excess','.308','.559'),('heldout_excess','.378','.650')]:
    values=[float(r[key]) for r in by_suffix]
    expect(min(values),lo);expect(max(values),hi)
sel=[r for r in doses if r['ID']=='ependymal_cilia' and r['dose']=='10' and r['fit']=='omit_rep3'][0]
expect(sel['NES'],'1.46');expect(sel['FDR_six_tests'],'.161')
pang=read(results/'marker_sensitivity/external_gsea.tsv')
matches=read(results/'amplitude/external_matched.tsv')
for key,n,nes,p,exc,pmatch in [('Panglao_astrocytes',58,'2.51','1.0e-9','.179','.021'),('Panglao_ependymal',44,'2.26','9.6e-7','.144','.067')]:
    row=next(r for r in pang if r['contrast']=='difference' and r['ID']==key)
    assert int(row['setSize'])==n
    expect(row['NES'],nes);expect(row['p.adjust'],p)
    row=next(r for r in matches if r['set']==key)
    expect(row['excess'],exc);expect(row['BH_two_sets'],pmatch)
sig=read(results/'discordance/sample_signature_scores.tsv')
high=[r for r in sig if r['group'].endswith('D')]
assert len(high)==8 and sum((float(r['a_50'])>float(r['b_500']))==(r['group']=='50D') for r in high)==7
pc=read(results/'explore/pca_all_scores.tsv')
v=[float(r['PC1']) for r in pc if r['group']=='500D']
expect(min(v),'17.6');expect(max(v),'35.5')
expect(next(r['PC1'] for r in pc if r['run']=='SRR28006125'),'22.1')
print('Supporting mapping QC, variance, block controls, dose, amplitude, marker and sample diagnostics agree.')

# These are log ratios of the tabulated normalized-count group means.
with (submission/'Supplementary_file_1.csv').open() as f:
    markers={r['marker']:r for r in csv.DictReader(f)}
for key,numbers in [('Nes (progenitor)',[3335,5848,4072,13240]),('Aqp4 (astro)',[35650,28951,35518,13003])]:
    vals=[float(markers[key][g]) for g in ('50A','50D','500A','500D')]
    for x,shown in zip(vals,numbers):expect(x,str(shown))
for s,shown in [('50','1.04'),('500','0.18')]:
    expect(math.log2(float(markers['Gfap (astro)'][s+'D'])/float(markers['Gfap (astro)'][s+'A'])),shown)
go=next(r for r in read(results/'enrichment/gsea_GO_response50_minus_response500.tsv') if r['ID']=='GO:0006956')
expect(go['NES'],'1.88');expect(go['p.adjust'],'0.0084')
for r in read(micro/'gene_set_results.tsv'):
    if 'GSEA' in r['method']:
        expect(r['estimate'],'1.355');expect(r['p'],'.114')
    if 'CAMERA' in r['method']:
        expect(r['p'],'.478');expect(r['detail'].split()[-1],'.343')
print('Marker means, global exploratory GO test and secondary microglial tests agree.')
