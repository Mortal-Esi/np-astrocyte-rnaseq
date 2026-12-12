import os,csv,gzip,hashlib,subprocess
from pathlib import Path
root=Path(os.environ["PROJECT"]).expanduser().resolve()
cache=Path(os.environ["AUDIT_CACHE"])
rows=[]
def record(p,kind,origin,dim=None,label=None):
    ftype="".join(p.suffixes).strip(".")
    tab= p.name.endswith((".tsv",".csv",".sf",".tsv.gz",".csv.gz"))
    if dim is None:
        op=gzip.open if p.suffix==".gz" else open
        with op(p,"rt") as f:
            if tab:
                header=next(f).rstrip("\r\n")
                ncols=len(next(csv.reader([header],delimiter="," if ".csv" in p.name else "\t")))
                dim=f"{sum(1 for _ in f)} x {ncols}"
            else:
                dim=f"{sum(1 for _ in f)} lines"
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""): h.update(chunk)
    rows.append([str(label or p.relative_to(root)),ftype,dim,p.stat().st_size,h.hexdigest(),kind,origin])
def listed(rel,kind,origin,dim=None): record(root/rel,kind,origin,dim)
old="investigations/sample_block_origin/"
geo_snapshot = old+"sources/GSE256038_family.soft.gz"
if not (root/geo_snapshot).exists(): geo_snapshot = "provenance/metadata/GSE256038.subset.soft.gz"
for p,o in [("samples.csv","Project sample sheet; suffix added by scripts/07b_replicates.R"),("SraRunTable.csv","NCBI SRA Run Selector export, PRJNA1077930"),(geo_snapshot,"NCBI GEO GSE256038 family SOFT or curated sample-field snapshot; see file path")]: listed(p,"original input",o)
listed("data/ref/Rattus_norvegicus.GRCr8.116.gtf.gz","original reference","Ensembl release 116, GRCr8; scripts/02_reference.sh")
with (root/"samples.csv").open() as f: samples=list(csv.DictReader(f))
for s in samples:
    listed("results/salmon/"+s["run"]+"/quant.sf","earliest expression input","Project Salmon quantification; scripts/05_salmon_quant.sh")
qs=[r for r in rows if r[1]=="sf"]
assert len(qs)==len({r[4] for r in qs})==32 and all(r[2]=="94762 x 5" for r in qs)
for path,src,dim in [
    ("results/tximport/txi.rds","06_tximport.R","3 matrices 42687 x 32; countsFromAbundance=no"),
    ("results/deseq2/dds.rds","08_deseq2.R","16726 x 32, fitted B"),
    ("results/tximport/gene_annotation.tsv","06_tximport.R",None),
    ("results/block_validation/biosample_map.tsv","biosample_map.py",None),
    ("results/interaction/set_members.tsv","17_interaction_robustness.R",None),
    ("results/interaction/targeted_sets.tsv","17_interaction_robustness.R",None),
    ("results/interaction/interaction_genes.tsv.gz","17_interaction_robustness.R",None),
    ("results/amplitude/complement_genes.tsv","22_amplitude_matched_sets.R",None),
    *[("results/sample_complement/"+n+".tsv","24_sample_complement.R",None) for n in ("match_membership","library_scores","model_estimates","block_estimates")]]:
    listed(path,"archived intermediate or benchmark","scripts/"+src,dim)
for name,src in [("statistical_results","structure"),("permutation_nulls","structure"),("held_out_predictions","structure"),("residual_correlations","structure"),("cross_series_alignments","alignment"),("model_comparison","models")]:
    listed(old+name+".tsv","archived benchmark",old+"scripts/"+src+".R")
for p in ["scripts/"+n for n in ["05_salmon_quant.sh","06_tximport.R","07b_replicates.R","08_deseq2.R","17_interaction_robustness.R","22_amplitude_matched_sets.R","24_sample_complement.R","biosample_map.py"]]+[old+"scripts/"+n+".R" for n in ("structure","alignment","models","complement")]:
    listed(p,"archived method","local project source")
for file,src,dims in [("normalized.rds","fit.R / counts(normalized=TRUE)","16726 x 32"),("vst.rds","fit.R / vst(blind=TRUE)","16726 x 32"),("residual.rds","structure.R / rowwise group centering","16726 x 32"),("tx2gene.tsv","gtf_map.py",None)]:
    record(cache/file,"reconstructed; temporary","audit scripts/"+src,dims,label="$AUDIT_CACHE/"+file)
for file,src in [("sample_order.tsv","fit.R"),("gene_models.tsv.gz","fit.R"),("model_comparison.tsv","fit.R"),("matching_weights_by_model.tsv","scores.R"),("library_scores_by_model.tsv","scores.R")]:
    record(Path(file),"reconstructed; retained","audit scripts/"+src,label="investigations/sample_block_final_audit/"+file)
with open("input_manifest.tsv","w",newline="") as f:
    w=csv.writer(f,delimiter="\t");w.writerow(["path","file_type","dimensions","bytes","sha256","category","origin"]);w.writerows(rows)
