"""The three BD Rhapsody Enhanced V2 bead barcode lists (384 each), from the full whitelist of 384^3 barcodes.

A bead barcode is [0-3 nt insert][CLS1 9]GTGA[CLS2 9]GACA[CLS3 9]. In the whitelist CLS3 changes fastest, then CLS2,
then CLS1, so line i (0-based) is barcode (i1 * 384 + i2) * 384 + i3. The BD pipeline's cell index is that number + 1
(checked on library 174a: the 2,155 cells BD called hold 91.4% of the barcoded reads under this mapping).
Writes cls1.txt (insert and CLS1), cls2.txt and cls3.txt next to the whitelist.
"""
from pipeline_config import CFG

N = 384


def parse(s):
    for d in range(4):
        if s[d + 9:d + 13] == "GTGA" and s[d + 22:d + 26] == "GACA" and len(s) == d + 35:
            return s[:d], s[d:d + 9], s[d + 13:d + 22], s[d + 26:d + 35]
    raise ValueError(s)


c1, c2, c3 = [], [], []
with open(CFG["BD_WHITELIST"]) as fh:
    for i, line in enumerate(fh):
        if i < N:
            c3.append(parse(line.strip())[3])
        if i % N == 0 and i < N * N:
            c2.append(parse(line.strip())[2])
        if i % (N * N) == 0:
            p = parse(line.strip()); c1.append(f"{p[0]}\t{p[1]}")
assert i + 1 == N ** 3 and len(c1) == len(c2) == len(c3) == N
d = CFG["BD_CALLS"]
open(f"{d}/cls1.txt", "w").write("\n".join(c1) + "\n")
open(f"{d}/cls2.txt", "w").write("\n".join(c2) + "\n")
open(f"{d}/cls3.txt", "w").write("\n".join(c3) + "\n")
print("wrote cls1.txt, cls2.txt, cls3.txt in", d)
