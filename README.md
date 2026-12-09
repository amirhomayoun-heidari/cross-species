# Cross-species regeneration browser (zebrafish ↔ mouse)

## Goal
Show zebrafish and mouse heart-regeneration data together in GenomeSpy:
same gene, per cell type, over time. The reliability of each
cross-species match is shown in the view.

## Genome versions for now
- Zebrafish: GRCz11
- Mouse: GRCm38 / mm10 (Ensembl 102)


## Step 1: Gene orthologs (zebrafish → mouse)

**Source:** Ensembl BioMart, release 116 (jun2026.archive.ensembl.org).
The Ensembl 102 BioMart is no longer online.

**Query:** Zebrafish genes (GRCz11), filter Gene type = protein_coding.
Columns: gene ID, gene name, mouse gene ID, mouse gene name, homology type,
% identity (both directions), gene-order conservation (GOC) score,
orthology confidence, chromosome/scaffold name.

Mouse positions in Ensembl 116 are on GRCm39, so gene positions will come
from the GRCm38 GTF, not from this table.

# I kept only genes on choromosomes 1-25 and MT 


**Results**

| | All genes | Chromosomes only |
|---|---|---|
| Protein-coding genes | 30,153 | 25,107 |
| With mouse ortholog | 16,916 | 16,752 (66.7%) |
| No mouse ortholog | 13,237 | 8,355 (33.3%) |

Pairs by type (chromosomes only): one2one 9,546 · one2many 7,273 · many2many 4,331
