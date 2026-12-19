"""
ed9_bam_event_junctions.py   (run on the VM: needs samtools on PATH; python >= 3.8, no other packages)
==========================
Per-library counts of organoid molecules that CONTAIN each junction of the Fig. 5b events' splice-site groups,
read straight from the pooled, UMI-deduplicated BAM (one alignment = one molecule).

For every event junction it fetches the alignments overlapping its two splice sites (an alignment whose N operation
crosses a site is returned too), takes every intron (CIGAR N) whose start or end lies within SHIFT_NT of the event's,
and counts primary, non-duplicate alignments per library (read group RG, e.g. "BD132.reseq.minimap2_allweeks" -> BD132).

    python ed9_bam_event_junctions.py            # -> OUT (one row per library x gene x intron)
Output columns: sample, gene, chrom, intron_start, intron_end (1-based, intron coordinates), molecules
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import re
import subprocess
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
# ============================== CONFIG ======================================
CONFIG = {
    "BAM": Path(os.environ.get("BAM", f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063/pooled/organoids_pooled.dedup.bam")),
    "OUT": Path(os.environ.get("OUT", HERE / "data/fig5b_event_junctions_bam.tsv")),
    "SAMTOOLS": os.environ.get("SAMTOOLS", "samtools"),
    "SHIFT_NT": 6,
    "SKIP_FLAGS": 0x4 | 0x100 | 0x400 | 0x800,     # unmapped, secondary, duplicate, supplementary
    "EVENTS": {
        "STX3": "chr11:59803301-59803839(+)", "SAMD11": "chr1:933974-935771(+)",
        "CAMK1D": "chr10:12432034-12553224(+)", "CACNA2D4": "chr12:1797536-1799999(-)",
        "PSAP": "chr10:71822008-71825836(-)", "DCTN2": "chr12:57535846-57546027(-)", "CYTH1": "chr17:78692494-78698268(-)",
    },
}
# ============================================================================
PAT = re.compile(r"(chr[^:]+):(\d+)-(\d+)\(([+-])\)")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def introns(pos, cigar):
    """1-based intron (start, end) of every N operation; pos = 1-based leftmost aligned base"""
    out, ref = [], pos
    for n, op in CIG.findall(cigar):
        n = int(n)
        if op == "N":
            out.append((ref, ref + n - 1))
        if op in "MDN=X":
            ref += n
    return out


def main(cfg=CONFIG):
    cfg["OUT"].parent.mkdir(parents=True, exist_ok=True)
    rows = []
    for gene, j in cfg["EVENTS"].items():
        chrom, a, b, _ = PAT.match(j).groups(); a, b = int(a), int(b); t = cfg["SHIFT_NT"]
        regions = [f"{chrom}:{max(1, a - t)}-{a + t}", f"{chrom}:{max(1, b - t)}-{b + t}"]
        seen, cnt = set(), Counter()
        p = subprocess.run([cfg["SAMTOOLS"], "view", str(cfg["BAM"])] + regions, capture_output=True, text=True, check=True)
        for line in p.stdout.splitlines():
            f = line.split("\t")
            flag, pos, cigar = int(f[1]), int(f[3]), f[5]
            if flag & cfg["SKIP_FLAGS"] or "N" not in cigar:
                continue
            uid = (f[0], f[2], pos, flag)
            if uid in seen:                       # an alignment can overlap both regions
                continue
            seen.add(uid)
            rg = next((x[5:] for x in f[11:] if x.startswith("RG:Z:")), "NA")
            sample = rg.split(".")[0]
            for s, e in introns(pos, cigar):
                if abs(s - a) <= t or abs(e - b) <= t:
                    cnt[(sample, s, e)] += 1
        rows += [(smp, gene, chrom, s, e, n) for (smp, s, e), n in cnt.items()]
        print(f"{gene}: {len(seen):,} spliced alignments, {len(cnt):,} library x intron counts", flush=True)
    with open(cfg["OUT"], "w") as fh:
        fh.write("sample\tgene\tchrom\tintron_start\tintron_end\tmolecules\n")
        for r in sorted(rows):
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"-> {cfg['OUT']}")


if __name__ == "__main__":
    main()
