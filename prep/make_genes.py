import gzip

# Part 1: read one GTF file and keep protein-coding genes on main chromosomes
def read_genes(gtf_path):
    genes = []
    for line in gzip.open(gtf_path, "rt"):
        if line.startswith("#"):
            continue
        cols = line.rstrip("\n").split("\t")
        if cols[2] != "gene":
            continue

        attrs = {}
        for part in cols[8].split(";"):
            part = part.strip()
            if " " not in part:
                continue
            key, value = part.split(" ", 1)
            attrs[key] = value.strip('"')

        if attrs["gene_biotype"] != "protein_coding":
            continue

        chrom = cols[0]
        if not (chrom.isdigit() or chrom in ("X", "Y", "MT")):
            continue
        if chrom == "MT":
            chrom = "M"

        genes.append({
            "chrom": "chr" + chrom,
            "start": int(cols[3]) - 1,
            "end": int(cols[4]),
            "name": attrs.get("gene_name", attrs["gene_id"]),
            "id": attrs["gene_id"],
            "strand": cols[6],
        })
    return genes

# Part 2: write a list of genes to a TSV file
def write_tsv(genes, path):
    with open(path, "w") as out:
        out.write("chrom\tstart\tend\tname\tid\tstrand\n")
        for g in genes:
            out.write(f"{g['chrom']}\t{g['start']}\t{g['end']}\t{g['name']}\t{g['id']}\t{g['strand']}\n")

# Part 3: zebrafish and mouse genes
zf = read_genes("data/gtf/Danio_rerio.GRCz11.116.gtf.gz")
mm = read_genes("data/gtf/Mus_musculus.GRCm38.102.gtf.gz")
write_tsv(zf, "data/zf_genes.tsv")
write_tsv(mm, "data/mm_genes.tsv")
print("zebrafish genes:", len(zf))
print("mouse genes:", len(mm))

# Part 4: zebrafish chromosome sizes (chr1 to chr25, then chrM)
sizes = {}
for line in open("data/gtf/danRer11.chrom.sizes"):
    name, size = line.split()
    sizes[name] = size

with open("data/zf.chrom.sizes", "w") as out:
    for i in range(1, 26):
        out.write(f"chr{i}\t{sizes['chr' + str(i)]}\n")
    out.write(f"chrM\t{sizes['chrM']}\n")
print("wrote data/zf.chrom.sizes")