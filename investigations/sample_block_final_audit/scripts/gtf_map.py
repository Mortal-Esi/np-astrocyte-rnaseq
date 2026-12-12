import gzip,sys,re
with gzip.open(sys.argv[1],"rt") as f,open(sys.argv[2],"w") as out:
    print("tx","gene",sep="\t",file=out)
    for line in f:
        fields=line.split("\t")
        if len(fields)==9 and fields[2]=="transcript":
            attrs=dict(re.findall(r'(\w+) "([^"]+)"',fields[8]))
            print(attrs["transcript_id"],attrs["gene_id"],sep="\t",file=out)
