#!/usr/bin/env python3
# STRUCTURES_VERSION = "readmass-1"   # threeway also reports read mass
"""Structure matching: three-way reproducibility, cross-caller UpSet, barcodes.

    python lib/structures.py sites     --out work/match --runs RUNS --samples kin hm nd \
                                       --callers ... --cells work/cells
    python lib/structures.py threeway  --out work/match --caller flightcollapse ...
    python lib/structures.py upset     --out work/match --sample kin ...

WHAT A STRUCTURE IS

    (contig, strand, intron chain within +/-5 bp, 3' end within +/-100 bp)

Never a transcript id. `GAPDH|NIC_3` is a per-gene counter assigned in emission
order, so the same name in two samples is two different transcripts, and PB.7.2
and ENST...|alt3end1 can be the same transcript. The 5' end is deliberately
excluded: it is a percentile over a 5'-degraded read pile and drifts by
hundreds of bases between libraries of the same molecules, so including it
would report real reproducibility as noise.

HOW +/-5 IS IMPLEMENTED, AND HOW THAT DIFFERS FROM PAIRWISE FUZZY MATCHING

Comparing every chain to every other chain within a tolerance is quadratic, and
there are ~16 million models here. Instead every splice site in the experiment
is snapped to a canonical coordinate first -- donor and acceptor positions are
collected genome-wide, sorted, and single-linkage clustered at the tolerance --
after which chains match by exact equality.

That is not identical to pairwise fuzzy matching and the difference is worth
stating. Single linkage can chain: sites at 0, 5 and 10 form one cluster even
though the outer two are 10 apart. Clusters wider than --max-site-width are
therefore left unsnapped (each position keeps its own coordinate) and counted,
so the failure mode is "these did not merge" rather than "these merged too
much". On real splice sites the clusters are tight; the count is printed so you
can see whether that held.

THE COORDINATE SYSTEM COMES FROM THE READS

Sites are collected from the read chains in work/cells as well as from every
caller's models. The reads are what the models are claims about, so letting
them define the grid means a model junction and the read junction under it land
on the same canonical site whenever they agree to within the tolerance. That is
what makes the barcode count attachable to a model at all.

A consequence worth flagging: the isoseq arms were called from a pbmm2
alignment, not the minimap2 one the reads come from. Where pbmm2 placed a
junction more than the tolerance away from minimap2's, those models cannot
match a read chain and will carry zero barcodes. The count of such models is
reported per caller rather than left to be discovered in a figure.
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
import sys
import time

import numpy as np

TX = re.compile(r'transcript_id "([^"]*)"')
NR = re.compile(r'n_reads "(-?\d+)"')


def log(*a):
    print(f"[struct {time.strftime('%H:%M:%S')}]", *a, file=sys.stderr, flush=True)


def _open(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


# ----------------------------------------------------------------- loading
def load_models(path, keep_contigs=None):
    """models.gtf -> dict of flat arrays. One row per transcript."""
    exons = {}          # tid -> [contig, strand, [ (s,e), ... ], n_reads ]
    order = []
    with _open(path) as fh:
        for ln in fh:
            if ln[0] == "#":
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            if keep_contigs is not None and f[0] not in keep_contigs:
                continue
            m = TX.search(f[8])
            if not m:
                continue
            tid = m.group(1)
            d = exons.get(tid)
            if d is None:
                nr = NR.search(f[8])
                d = [f[0], f[6], [], int(nr.group(1)) if nr else -1]
                exons[tid] = d
                order.append(tid)
            d[2].append((int(f[3]) - 1, int(f[4])))

    n = len(order)
    contig = np.empty(n, dtype=object)
    strand = np.empty(n, dtype="U1")
    reads = np.empty(n, dtype=np.int64)
    tts = np.empty(n, dtype=np.int64)
    njunc = np.empty(n, dtype=np.int32)
    flat = []
    for i, tid in enumerate(order):
        c, st, ex, nr = exons[tid]
        ex.sort()
        contig[i] = c
        strand[i] = st
        reads[i] = nr
        tts[i] = ex[-1][1] if st == "+" else ex[0][0]
        j = []
        for a, b in zip(ex, ex[1:]):
            j.append(a[1]); j.append(b[0])
        njunc[i] = len(j) // 2
        flat.extend(j)
    off = np.concatenate([[0], np.cumsum(njunc.astype(np.int64) * 2)])
    return dict(tid=np.array(order, dtype=object), contig=contig, strand=strand,
                reads=reads, tts=tts, njunc=njunc,
                flat=np.array(flat, dtype=np.int64), off=off)


def load_read_chains(path):
    """work/cells/<prefix>.chains.tsv.gz -> (keys, njunc, flat, contig, strand, tts)."""
    contig, strand, njunc, flat, tts, cid = [], [], [], [], [], []
    with _open(path) as fh:
        fh.readline()
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            cid.append(int(f[0])); contig.append(f[1]); strand.append(f[2])
            if f[3] == "mono":
                njunc.append(0)
                tts.append(int(f[4].split(":")[1]))
            else:
                js = []
                for seg in f[4].split(","):
                    a, b = seg.split("-")
                    js.append(int(a)); js.append(int(b))
                njunc.append(len(js) // 2)
                flat.extend(js)
                tts.append(-1)
    nj = np.array(njunc, dtype=np.int32)
    off = np.concatenate([[0], np.cumsum(nj.astype(np.int64) * 2)])
    return dict(cid=np.array(cid, dtype=np.int64),
                contig=np.array(contig, dtype=object),
                strand=np.array(strand, dtype="U1"),
                njunc=nj, flat=np.array(flat, dtype=np.int64), off=off,
                tts=np.array(tts, dtype=np.int64))


# ------------------------------------------------------------ canonical sites
class Sites:
    """Genome-wide splice-site grid. snap(contig, strand, positions) -> canonical."""

    def __init__(self, tol=5, max_width=None):
        self.tol = tol
        self.max_width = max_width if max_width is not None else 2 * tol
        self._raw = {}
        self._map = {}
        self.n_unsnapped = 0
        self.n_sites = 0

    def observe(self, contig, strand, pos):
        k = (contig, strand)
        self._raw.setdefault(k, []).append(np.asarray(pos, dtype=np.int64))

    def build(self):
        wide = 0
        for k, chunks in self._raw.items():
            u = np.unique(np.concatenate(chunks)) if len(chunks) > 1 else np.unique(chunks[0])
            if u.size == 0:
                continue
            brk = np.diff(u) > self.tol
            grp = np.concatenate([[0], np.cumsum(brk)])
            # representative = first member of the cluster
            first_idx = np.concatenate([[0], np.nonzero(brk)[0] + 1])
            rep = u[first_idx][grp]
            last_idx = np.concatenate([np.nonzero(brk)[0], [u.size - 1]])
            width = u[last_idx] - u[first_idx]
            # A cluster wider than max_width is single linkage running away.
            # Leave those positions alone rather than merging things that are
            # not within tolerance of each other.
            bad = width > self.max_width
            if bad.any():
                keep = bad[grp]
                rep = np.where(keep, u, rep)
                wide += int(bad.sum())
            self._map[k] = (u, rep)
            self.n_sites += int(u.size)
        self.n_unsnapped = wide
        self._raw = {}
        return self

    def snap(self, contig, strand, pos):
        ent = self._map.get((contig, strand))
        if ent is None:
            return np.asarray(pos, dtype=np.int64)
        u, rep = ent
        i = np.searchsorted(u, pos)
        i = np.clip(i, 0, u.size - 1)
        # searchsorted can land one past the exact hit when pos is not present
        exact = u[i] == pos
        i2 = np.maximum(i - 1, 0)
        i = np.where(exact, i, np.where(u[i2] == pos, i2, i))
        return rep[i]


def chain_keys(M, sites):
    """Per-model canonical chain key, one bytes object per row.

    Snapping is done ONCE per (contig, strand) over all that group's junctions
    at once. Doing it per model meant 16 million searchsorted calls, which is
    numpy argument handling rather than work.
    """
    n = len(M["tid"])
    keys = np.empty(n, dtype=object)
    by_cs = {}
    for i, (c, st) in enumerate(zip(M["contig"], M["strand"])):
        by_cs.setdefault((c, st), []).append(i)
    for (c, st), idx in by_cs.items():
        idx = np.asarray(idx, dtype=np.int64)
        spliced = idx[M["njunc"][idx] > 0]
        mono = idx[M["njunc"][idx] == 0]
        mk = f"{c}:{st}:mono".encode()
        for i in mono:
            keys[i] = mk
        if spliced.size:
            lo = M["off"][spliced]
            hi = M["off"][spliced + 1]
            take = np.concatenate([np.arange(a, b) for a, b in zip(lo, hi)])
            snapped = sites.snap(c, st, M["flat"][take])
            pre = f"{c}:{st}:".encode()
            pos = 0
            for i, a, b in zip(spliced, lo, hi):
                ln = int(b - a)
                keys[i] = pre + snapped[pos:pos + ln].astype(np.int64).tobytes()
                pos += ln
    return keys


def cluster_ends(keys, tts, tol=100):
    """Split each chain group into 3'-end clusters. Returns (ids, n).

    A new cluster starts when the 3' end is more than `tol` from the cluster's
    FIRST member, not from the previous one. Chaining off the previous member
    lets a dense run of ends 100 bp apart merge into one cluster spanning
    kilobases, which is the same single-linkage failure the site grid guards
    against -- and 3' ends, unlike splice sites, really are continuous.
    """
    kid = {}
    kint = np.empty(len(keys), dtype=np.int64)
    for i, k in enumerate(keys):
        v = kid.get(k)
        if v is None:
            v = len(kid)
            kid[k] = v
        kint[i] = v
    order = np.lexsort((tts, kint))
    sid = np.empty(len(keys), dtype=np.int64)
    cur = -1
    prev_k = -1
    start = 0
    for i in order:
        k, t = kint[i], tts[i]
        if k != prev_k or t - start > tol:
            cur += 1
            prev_k = k
            start = t
        sid[i] = cur
    return sid, cur + 1


# ------------------------------------------------------------------ barcodes
def barcode_map(cells_dir, prefix, sites):
    """canonical chain key -> barcode count, from the cells pass."""
    ch = os.path.join(cells_dir, f"{prefix}.chains.tsv.gz")
    cnt = os.path.join(cells_dir, f"{prefix}.chaincount.tsv.gz")
    if not (os.path.exists(ch) and os.path.exists(cnt)):
        return {}, 0
    R = load_read_chains(ch)
    ncell = {}
    with _open(cnt) as fh:
        fh.readline()
        for ln in fh:
            a, b = ln.split("\t")
            ncell[int(a)] = int(b)
    out = {}
    by_cs = {}
    for i, (c, st) in enumerate(zip(R["contig"], R["strand"])):
        by_cs.setdefault((c, st), []).append(i)
    for (c, st), idx in by_cs.items():
        idx = np.asarray(idx, dtype=np.int64)
        spliced = idx[R["njunc"][idx] > 0]
        pre = f"{c}:{st}:".encode()
        if spliced.size:
            lo, hi = R["off"][spliced], R["off"][spliced + 1]
            take = np.concatenate([np.arange(a, b) for a, b in zip(lo, hi)])
            snapped = sites.snap(c, st, R["flat"][take])
            pos = 0
            for i, a, b in zip(spliced, lo, hi):
                ln = int(b - a)
                k = pre + snapped[pos:pos + ln].astype(np.int64).tobytes()
                pos += ln
                v = ncell.get(int(R["cid"][i]), 0)
                if v > out.get(k, 0):
                    out[k] = v
        # Mono-exonic read piles are keyed on their 3' end, which no chain key
        # can carry. They are folded into one per (contig, strand) entry taking
        # the largest barcode count, so a mono-exonic MODEL gets an upper bound
        # rather than a wrong exact number. Flagged in the output.
        monos = idx[R["njunc"][idx] == 0]
        if monos.size:
            k = pre + b"mono"
            v = max((ncell.get(int(R["cid"][i]), 0) for i in monos), default=0)
            if v > out.get(k, 0):
                out[k] = v
    return out, len(ncell)


# ------------------------------------------------------------------ commands
def _contig_set(a):
    return set(a.contigs.split()) if a.contigs else None


def cmd_sites(a):
    """Build the canonical site grid from reads AND every caller's models."""
    keep = _contig_set(a)
    S = Sites(tol=a.fuzzy, max_width=a.max_site_width)
    for s, p in zip(a.samples, a.prefixes):
        ch = os.path.join(a.cells, f"{p}.chains.tsv.gz")
        if os.path.exists(ch):
            R = load_read_chains(ch)
            log(f"reads {s}: {R['cid'].size:,} chains")
            for (c, st) in set(zip(R["contig"], R["strand"])):
                sel = (R["contig"] == c) & (R["strand"] == st) & (R["njunc"] > 0)
                if not sel.any():
                    continue
                idx = np.nonzero(sel)[0]
                lo, hi = R["off"][idx], R["off"][idx + 1]
                take = np.concatenate([np.arange(x, y) for x, y in zip(lo, hi)])
                S.observe(c, st, R["flat"][take])
        else:
            log(f"reads {s}: no chains table at {ch} -- barcodes will be absent")
        for t in a.callers:
            g = os.path.join(a.runs, s, t, a.arm, "models.gtf")
            if not os.path.exists(g):
                continue
            M = load_models(g, keep)
            log(f"{t}/{s}: {len(M['tid']):,} models")
            for (c, st) in set(zip(M["contig"], M["strand"])):
                sel = (M["contig"] == c) & (M["strand"] == st) & (M["njunc"] > 0)
                if not sel.any():
                    continue
                idx = np.nonzero(sel)[0]
                lo, hi = M["off"][idx], M["off"][idx + 1]
                take = np.concatenate([np.arange(x, y) for x, y in zip(lo, hi)])
                S.observe(c, st, M["flat"][take])
            del M
    S.build()
    os.makedirs(a.out, exist_ok=True)
    np.savez(os.path.join(a.out, "sites.npz"),
             **{f"{c}|{st}|u": v[0] for (c, st), v in S._map.items()},
             **{f"{c}|{st}|r": v[1] for (c, st), v in S._map.items()})
    log(f"{S.n_sites:,} distinct splice-site positions, "
        f"{S.n_unsnapped:,} left unsnapped (cluster wider than {S.max_width})")
    with open(os.path.join(a.out, "sites.json"), "w") as fh:
        json.dump(dict(tol=a.fuzzy, max_width=S.max_width,
                       n_sites=S.n_sites, n_unsnapped=S.n_unsnapped), fh, indent=2)
    return 0


def _load_sites(out, tol, max_width):
    S = Sites(tol=tol, max_width=max_width)
    z = np.load(os.path.join(out, "sites.npz"), allow_pickle=False)
    for k in z.files:
        if not k.endswith("|u"):
            continue
        c, st, _ = k.split("|")
        S._map[(c, st)] = (z[k], z[f"{c}|{st}|r"])
    return S


def cmd_threeway(a):
    keep = _contig_set(a)
    S = _load_sites(a.out, a.fuzzy, a.max_site_width)
    bc_missing_note = {}

    all_keys, all_tts, all_reads, all_bc, all_smp = [], [], [], [], []
    per_sample_models = {}
    for si, (s, p) in enumerate(zip(a.samples, a.prefixes)):
        g = os.path.join(a.runs, s, a.caller, a.arm, "models.gtf")
        if not os.path.exists(g):
            log(f"{a.caller}/{s}: no models.gtf -- skipping caller")
            return 0
        M = load_models(g, keep)
        per_sample_models[s] = len(M["tid"])
        keys = chain_keys(M, S)
        bmap, _ = barcode_map(a.cells, p, S)
        bc = np.array([bmap.get(k, 0) for k in keys], dtype=np.int64)
        bc_missing_note[s] = int((bc == 0).sum())
        all_keys.append(keys); all_tts.append(M["tts"])
        all_reads.append(M["reads"]); all_bc.append(bc)
        all_smp.append(np.full(len(keys), si, dtype=np.int8))
        log(f"{a.caller}/{s}: {len(M['tid']):,} models, "
            f"{bc_missing_note[s]:,} with no matching read chain")
        del M

    keys = np.concatenate(all_keys)
    tts = np.concatenate(all_tts)
    reads = np.concatenate(all_reads)
    bc = np.concatenate(all_bc)
    smp = np.concatenate(all_smp)
    sid, nstruct = cluster_ends(keys, tts, tol=a.max_3p)
    log(f"{a.caller}: {len(keys):,} models -> {nstruct:,} structures")

    ns = len(a.samples)
    # per (structure, sample): the best-supported model, since a structure can
    # be emitted more than once in one sample with different support
    best_r = np.full((nstruct, ns), -2, dtype=np.int64)
    best_b = np.full((nstruct, ns), -1, dtype=np.int64)
    np.maximum.at(best_r, (sid, smp), reads)
    np.maximum.at(best_b, (sid, smp), bc)
    present = best_r > -2

    # READ MASS. best_r above is a MAX because thresholding asks "is this
    # structure supported well enough", and a structure emitted twice in one
    # sample is as well supported as its best copy. Mass is the opposite
    # question -- "how many reads landed here" -- so it SUMS: two models that
    # collapse to one structure hold disjoint reads, and taking the max would
    # silently discard one of them.
    #
    # n_reads -1 (support never determined) contributes 0 rather than -1;
    # a caller where that is every model has no mass at all and is reported as
    # has_reads false, so the figure can leave it out instead of drawing a
    # zero bar that looks like a finding.
    mass = np.zeros((nstruct, ns), dtype=np.int64)
    np.add.at(mass, (sid, smp), np.maximum(reads, 0))
    mass_total = {s: int(mass[:, i].sum()) for i, s in enumerate(a.samples)}
    has_reads = any(v > 0 for v in mass_total.values())

    grid = {}
    for r in a.read_thresholds:
        for c in a.cell_thresholds:
            # n_reads -1 means the caller never determined support (FLAMES).
            # It passes every cutoff rather than being silently dropped, and
            # the caller is flagged as unfiltered wherever that matters.
            ok = present & ((best_r >= r) | (best_r < 0)) & (best_b >= c)
            regions = {}
            for mask in range(1, 1 << ns):
                want = np.ones(nstruct, dtype=bool)
                for i in range(ns):
                    want &= ok[:, i] if (mask >> i) & 1 else ~ok[:, i]
                names = ",".join(sorted(a.samples[i] for i in range(ns) if (mask >> i) & 1))
                regions[names] = int(want.sum())
            tot = int(ok.any(axis=1).sum())
            allx = int(ok.all(axis=1).sum())
            cell = dict(
                regions=regions,
                totals={s: int(ok[:, i].sum()) for i, s in enumerate(a.samples)},
                structures=tot, all_three=allx,
                pct_all_three=round(100.0 * allx / tot, 2) if tot else 0.0)

            if has_reads:
                # Two denominators, because they answer two questions and
                # quoting one as if it were the other is the easy mistake here.
                #   kept   -- mass on structures that pass this cutoff
                #   shared -- of that, mass on structures passing in ALL samples
                # shared/kept  is like-for-like: among what survives the filter,
                #              how much sits on something reproducible.
                # shared/total is absolute: of every read the caller assigned in
                #              this library, how much landed on a structure it
                #              found all three times. It necessarily falls as the
                #              cutoff rises, because the cutoff is discarding
                #              reads from the numerator but not the denominator.
                every = ok.all(axis=1)
                kept = {}
                shared = {}
                for i, s in enumerate(a.samples):
                    kept[s] = int(mass[ok[:, i], i].sum())
                    shared[s] = int(mass[every, i].sum())
                k_all = sum(kept.values())
                s_all = sum(shared.values())
                t_all = sum(mass_total.values())
                cell["reads"] = dict(
                    kept=kept, shared=shared,
                    pct_of_kept={s: round(100.0 * shared[s] / kept[s], 2) if kept[s] else 0.0
                                 for s in a.samples},
                    pct_of_total={s: round(100.0 * shared[s] / mass_total[s], 2) if mass_total[s] else 0.0
                                  for s in a.samples},
                    pooled_pct_of_kept=round(100.0 * s_all / k_all, 2) if k_all else 0.0,
                    pooled_pct_of_total=round(100.0 * s_all / t_all, 2) if t_all else 0.0)

            grid[f"r{r}_c{c}"] = cell

    res = dict(caller=a.caller, samples=list(a.samples), arm=a.arm,
               fuzzy=a.fuzzy, max_3p=a.max_3p, primary_only=bool(keep),
               models=per_sample_models, structures=int(nstruct),
               no_read_chain=bc_missing_note,
               uncounted=int((reads < 0).sum()),
               has_reads=bool(has_reads), read_mass=mass_total,
               read_thresholds=list(a.read_thresholds),
               cell_thresholds=list(a.cell_thresholds), grid=grid)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, f"threeway.{a.caller}.json"), "w") as fh:
        json.dump(res, fh)
    # report the mildest cutoff that was actually computed, not a hard-coded
    # one -- this line assumed r1_c0 existed and crashed a run that asked for a
    # different grid
    k0 = f"r{a.read_thresholds[0]}_c{a.cell_thresholds[0]}"
    log(f"wrote threeway.{a.caller}.json  "
        f"({grid[k0]['pct_all_three']}% in all three at {k0})")
    return 0


def cmd_upset(a):
    keep = _contig_set(a)
    S = _load_sites(a.out, a.fuzzy, a.max_site_width)
    p = a.prefixes[list(a.samples).index(a.sample)]
    bmap, _ = barcode_map(a.cells, p, S)

    ks, tt, rd, bb, tl = [], [], [], [], []
    tools = []
    for ti, t in enumerate(a.callers):
        g = os.path.join(a.runs, a.sample, t, a.arm, "models.gtf")
        if not os.path.exists(g):
            continue
        M = load_models(g, keep)
        k = chain_keys(M, S)
        ks.append(k); tt.append(M["tts"]); rd.append(M["reads"])
        bb.append(np.array([bmap.get(x, 0) for x in k], dtype=np.int64))
        tl.append(np.full(len(k), len(tools), dtype=np.int16))
        tools.append(t)
        log(f"upset {t}: {len(k):,} models")
        del M
    keys = np.concatenate(ks); tts = np.concatenate(tt)
    reads = np.concatenate(rd); bc = np.concatenate(bb); tool = np.concatenate(tl)
    sid, nstruct = cluster_ends(keys, tts, tol=a.max_3p)
    nt = len(tools)
    log(f"upset: {len(keys):,} models -> {nstruct:,} structures across {nt} callers")

    variants = {}
    for r in a.read_thresholds:
        for c in a.cell_thresholds:
            ok = np.zeros((nstruct, nt), dtype=bool)
            sel = ((reads >= r) | (reads < 0)) & (bc >= c)
            ok[sid[sel], tool[sel]] = True
            code = (ok * (1 << np.arange(nt))).sum(axis=1)
            u, n = np.unique(code[code > 0], return_counts=True)
            combos = [dict(tools=[tools[i] for i in range(nt) if (int(v) >> i) & 1],
                           n=int(x)) for v, x in zip(u, n)]
            combos.sort(key=lambda d: -d["n"])
            variants[f"r{r}_c{c}"] = dict(
                total=int((code > 0).sum()),
                set_sizes={tools[i]: int(ok[:, i].sum()) for i in range(nt)},
                degree={str(d): int(((ok.sum(axis=1) == d)).sum()) for d in range(1, nt + 1)},
                n_combos=len(combos), combos=combos[:200])

    res = dict(sample=a.sample, arm=a.arm, tools=tools, fuzzy=a.fuzzy,
               max_3p=a.max_3p, primary_only=bool(keep),
               read_thresholds=list(a.read_thresholds),
               cell_thresholds=list(a.cell_thresholds), variants=variants)
    with open(os.path.join(a.out, f"upset.{a.sample}.json"), "w") as fh:
        json.dump(res, fh)
    log(f"wrote upset.{a.sample}.json")
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["sites", "threeway", "upset"])
    ap.add_argument("--out", required=True)
    ap.add_argument("--runs", required=True)
    ap.add_argument("--cells", default="")
    ap.add_argument("--arm", default="full")
    ap.add_argument("--samples", nargs="+", default=["kin", "hm", "nd"])
    ap.add_argument("--prefixes", nargs="+", default=["BD144_kin", "BD144_HM", "BD144_ND"])
    ap.add_argument("--callers", nargs="+", default=[])
    ap.add_argument("--caller", default="")
    ap.add_argument("--sample", default="kin")
    ap.add_argument("--contigs", default="")
    ap.add_argument("--fuzzy", type=int, default=5)
    ap.add_argument("--max-3p", type=int, default=100)
    ap.add_argument("--max-site-width", type=int, default=10)
    ap.add_argument("--read-thresholds", type=int, nargs="+",
                    default=[0, 1, 2, 5, 10, 20, 50, 100, 1000])
    ap.add_argument("--cell-thresholds", type=int, nargs="+",
                    default=[0, 1, 2, 5, 10, 20, 50, 100, 1000])
    a = ap.parse_args()
    return dict(sites=cmd_sites, threeway=cmd_threeway, upset=cmd_upset)[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
