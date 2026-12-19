"""Sample 1450 (10x v4) carries Lexogen SIRV Set 4 spike-ins. This check takes the reads of that library that do not map
to the human genome and aligns them to the spike-in sequences (minimap2 -ax sr), overall and split by where the
barcode sits (QC-passed cell, other called cell, not a called cell).
Reads the first N_RECORDS records of the unsorted BAM (input order, so a random sample of the library).
Writes WORK/tenx_v4_w20/spikein_check.json."""
import json
import subprocess
import tempfile

import numpy as np
import pysam

from pipeline_config import CFG

N_RECORDS = 10_000_000
ds = f"{CFG['WORK']}/tenx_v4_w20"
t = np.load(f"{ds}/table.npz")
cell, block_n, shift = t["cell"], t["block_n"], int(t["shift"])
offsets = np.concatenate([[0], np.cumsum(block_n)[:-1]])
group = np.zeros(int(cell.max()) + 1, dtype=np.int8)                       # 0 not called
group[np.loadtxt(f"{ds}/called_cells.txt", dtype=np.int64)] = 1            # 1 called, failed QC
group[np.loadtxt(f"{ds}/qc_cells.txt", dtype=np.int64)] = 2                # 2 QC-passed
NAMES = ["not in a called cell", "called cell that failed QC", "QC-passed cell"]
total, unmapped = np.zeros(3, dtype=np.int64), {}
with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as fa:
    for i, r in enumerate(pysam.AlignmentFile(f"{ds}/star/Aligned.out.bam").fetch(until_eof=True)):
        if i >= N_RECORDS:
            break
        s = int(r.query_name)
        g = int(group[cell[offsets[s >> shift] + (s & ((1 << shift) - 1))]])
        total[g] += 1
        if r.is_unmapped:
            unmapped[r.query_name] = g
            fa.write(f">{r.query_name}\n{r.query_sequence}\n")
sam = subprocess.run(f"minimap2 -t 8 -ax sr {CFG['SIRV_FASTA']} {fa.name} 2>/dev/null | samtools view -F 0x904 -", shell=True, capture_output=True, text=True).stdout
hit = np.zeros(3, dtype=np.int64)
for line in sam.splitlines():
    f = line.split("\t", 3)
    if not int(f[1]) & 4:
        hit[unmapped[f[0]]] += 1
un = np.bincount(list(unmapped.values()), minlength=3)
res = dict(records=int(total.sum()), unmapped_to_human=int(un.sum()), of_those_on_spikein=int(hit.sum()),
           pct_of_unmapped_on_spikein=round(100 * hit.sum() / un.sum(), 1), pct_of_all_reads_on_spikein=round(100 * hit.sum() / total.sum(), 2),
           by_group={NAMES[g]: dict(reads=int(total[g]), unmapped_to_human=int(un[g]), on_spikein=int(hit[g]),
                                    pct_of_reads_on_spikein=round(100 * hit[g] / total[g], 2)) for g in range(3)})
json.dump(res, open(f"{ds}/spikein_check.json", "w"), indent=1)
print(json.dumps(res, indent=1))
