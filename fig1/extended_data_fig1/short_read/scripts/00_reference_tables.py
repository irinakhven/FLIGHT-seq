"""Tables derived from the annotation (10x GRCh38-2024-A genes.gtf), written to REF:
  genes.tsv            one row per gene, in GTF order (the gene index used in all per-read tables)
  canonical_pc.bed12   one transcript per protein-coding gene: the Ensembl canonical transcript (chrM left out)
  canonical_pc.tsv     length and exon number of those transcripts
"""
import os
import re
from collections import defaultdict

from pipeline_config import CFG

gtf, ref = CFG["GTF"], CFG["REF"]
os.makedirs(ref, exist_ok=True)
genes, ex, meta = [], defaultdict(list), {}
for line in open(gtf):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    a = f[8]
    if f[2] == "gene":
        genes.append((re.search(r'gene_id "([^"]+)"', a).group(1), re.search(r'gene_name "([^"]+)"', a).group(1),
                      re.search(r'gene_type "([^"]+)"', a).group(1), f[0], int(f[3]), int(f[4]), f[6]))
    elif f[2] == "exon" and 'tag "Ensembl_canonical"' in a and 'gene_type "protein_coding"' in a:
        tid = re.search(r'transcript_id "([^"]+)"', a).group(1)
        ex[tid].append((int(f[3]) - 1, int(f[4])))
        if tid not in meta:
            meta[tid] = (f[0], f[6], re.search(r'gene_id "([^"]+)"', a).group(1), re.search(r'gene_name "([^"]+)"', a).group(1))
with open(f"{ref}/genes.tsv", "w") as o:
    o.write("idx\tgene_id\tgene_name\tgene_type\tchrom\tstart\tend\tstrand\n")
    for i, r in enumerate(genes):
        o.write(f"{i}\t" + "\t".join(map(str, r)) + "\n")
with open(f"{ref}/canonical_pc.bed12", "w") as ob, open(f"{ref}/canonical_pc.tsv", "w") as ot:
    ot.write("transcript_id\tgene_id\tgene_name\tchrom\tstrand\tlength\tn_exons\n")
    for tid, blocks in ex.items():
        blocks.sort()
        chrom, strand, gid, gname = meta[tid]
        if chrom == "chrM":
            continue
        s, e = blocks[0][0], blocks[-1][1]
        length = sum(b - a for a, b in blocks)
        ob.write("\t".join(map(str, [chrom, s, e, gid, 0, strand, s, e, 0, len(blocks),
                                     ",".join(str(b - a) for a, b in blocks) + ",", ",".join(str(a - s) for a, b in blocks) + ","])) + "\n")
        ot.write(f"{tid}\t{gid}\t{gname}\t{chrom}\t{strand}\t{length}\t{len(blocks)}\n")
print(len(genes), "genes;", len(ex), "canonical protein-coding transcripts")
