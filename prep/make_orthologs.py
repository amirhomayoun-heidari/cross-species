import json

# Part 1: read mouse gene positions into a dictionary (gene ID -> position)
mouse = {}
for line in open("data/mm_genes.tsv"):
    chrom, start, end, name, gene_id, strand = line.rstrip("\n").split("\t")
    if chrom == "chrom":
        continue
    mouse[gene_id] = {"chrom": chrom, "start": int(start), "end": int(end), "name": name}

# Part 2: link each zebrafish gene to its mouse ortholog(s)
links = {}
pairs = 0
missing = 0
for line in open("data/orthologs/zf_mm_orthologs_e116_chr.tsv"):
    cols = line.rstrip("\n").split("\t")
    if cols[0] == "Gene stable ID":
        continue
    zf_id = cols[0]
    mm_id = cols[2]
    if mm_id == "":
        continue
    pairs += 1
    if mm_id not in mouse:
        missing += 1
        continue
    if zf_id not in links:
        links[zf_id] = []
    m = mouse[mm_id]
    links[zf_id].append({
        "id": mm_id,
        "name": m["name"],
        "chrom": m["chrom"],
        "start": m["start"],
        "end": m["end"],
        "type": cols[4].replace("ortholog_", ""),
        "identity": cols[5],
        "goc": cols[7],
        "confidence": cols[8],
    })

# Part 3: save the links and print a short report
with open("data/orthologs.json", "w") as out:
    json.dump(links, out)
print("ortholog pairs:", pairs)
print("mouse gene not in mm_genes.tsv:", missing)
print("zebrafish genes with a mouse link:", len(links))