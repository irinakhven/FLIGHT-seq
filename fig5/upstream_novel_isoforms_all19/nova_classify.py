"""Splice-event classification of novel chains against the annotated (GENCODE) chains."""
import bisect
from collections import defaultdict

import numpy as np
import pandas as pd

CANONICAL = {"GT-AG", "GC-AG", "AT-AC"}


def parse_structures(st):
    """chain_id -> (chrom, strand, [(s,e),...] 1-based inclusive)"""
    out = {}
    for cid, c, s, a, b in zip(st.chain_id, st.chrom, st.strand, st.starts, st.ends):
        ss = list(map(int, str(a).split(",")))
        ee = list(map(int, str(b).split(",")))
        out[cid] = (c, s, list(zip(ss, ee)))
    return out


def introns(ex):
    return [(ex[i][1], ex[i + 1][0] - 1) for i in range(len(ex) - 1)]   # (a=last exon base, b=last intron base)


class Annotation:
    """Annotated junctions, splice sites and exons from GENCODE-containing chain units."""

    def __init__(self, structs, annotated_ids):
        self.jx = set()
        self.left = set()     # (chrom, strand, a)
        self.right = set()    # (chrom, strand, b)
        ex_by = defaultdict(set)
        first_ex = defaultdict(set)   # 5' exons of annotated chains (chrom,strand) -> {(s,e)}
        last_ex = defaultdict(set)
        for cid in annotated_ids:
            if cid not in structs:
                continue
            c, s, ex = structs[cid]
            for (a, b) in introns(ex):
                self.jx.add((c, s, a, b)); self.left.add((c, s, a)); self.right.add((c, s, b))
            for e in ex:
                ex_by[(c, s)].add(e)
            if len(ex) > 1:
                f, l = (ex[0], ex[-1]) if s == "+" else (ex[-1], ex[0])
                first_ex[(c, s)].add(f); last_ex[(c, s)].add(l)
        # sorted exon intervals for overlap queries, with running max end
        self.ex = {}
        for k, v in ex_by.items():
            arr = np.array(sorted(v), dtype=np.int64)
            self.ex[k] = (arr[:, 0], arr[:, 1], np.maximum.accumulate(arr[:, 1]))
        self.first_ex = first_ex
        self.last_ex = last_ex
        # sorted site arrays for nearest-site distances
        ls, rs = defaultdict(list), defaultdict(list)
        for c, s, a in self.left:
            ls[(c, s)].append(a)
        for c, s, b in self.right:
            rs[(c, s)].append(b)
        self.ls = {k: np.array(sorted(v)) for k, v in ls.items()}
        self.rs = {k: np.array(sorted(v)) for k, v in rs.items()}
        # annotated introns sorted by start for retention / skipping queries
        ij = defaultdict(list)
        for c, s, a, b in self.jx:
            ij[(c, s)].append((a, b))
        self.intr = {k: np.array(sorted(v), dtype=np.int64) for k, v in ij.items()}

    def overlapping_exons(self, c, s, lo, hi):
        """annotated exons (s,e) overlapping [lo,hi]"""
        k = (c, s)
        if k not in self.ex:
            return []
        st, en, mx = self.ex[k]
        i = np.searchsorted(st, hi, side="right")      # exons starting <= hi
        if i == 0:
            return []
        j = np.searchsorted(mx[:i], lo, side="left")   # first index whose running max end >= lo
        return [(int(st[x]), int(en[x])) for x in range(j, i) if en[x] >= lo]

    def exons_within(self, c, s, lo, hi):
        """annotated exons fully inside [lo,hi]"""
        return [e for e in self.overlapping_exons(c, s, lo, hi) if e[0] >= lo and e[1] <= hi]

    def introns_within(self, c, s, lo, hi):
        k = (c, s)
        if k not in self.intr:
            return []
        arr = self.intr[k]
        i0 = np.searchsorted(arr[:, 0], lo - 1, side="left")
        i1 = np.searchsorted(arr[:, 0], hi, side="right")
        return [(int(a), int(b)) for a, b in arr[i0:i1] if a + 1 >= lo and b <= hi]

    def nearest(self, arr_by, c, s, x):
        arr = arr_by.get((c, s))
        if arr is None or not len(arr):
            return None
        i = np.searchsorted(arr, x)
        cand = [arr[j] for j in (i - 1, i) if 0 <= j < len(arr)]
        return int(min(cand, key=lambda y: abs(y - x)))


def classify_chain(c, s, ex, ann, jtab=None):
    """Return dict with novel junction list, per-junction types, exon events and primary event."""
    J = introns(ex)
    plus = s == "+"
    events = []
    jinfo = []
    exon_novel = [not ann.overlapping_exons(c, s, e0, e1) for e0, e1 in ex]
    for k, (a, b) in enumerate(J):
        if (c, s, a, b) in ann.jx:
            continue
        lk, rk = (c, s, a) in ann.left, (c, s, b) in ann.right
        # donor/acceptor in transcript orientation
        don_known, acc_known = (lk, rk) if plus else (rk, lk)
        if don_known and acc_known:
            skipped = ann.exons_within(c, s, a + 1, b)
            typ = "exon_skipping" if skipped else "novel_site_pairing"
            shift = None
        elif acc_known:           # donor novel
            typ = "alt_5ss"
            site = a if plus else b
            near = ann.nearest(ann.ls if plus else ann.rs, c, s, site)
            shift = None if near is None else site - near
        elif don_known:
            typ = "alt_3ss"
            site = b if plus else a
            near = ann.nearest(ann.rs if plus else ann.ls, c, s, site)
            shift = None if near is None else site - near
        else:
            typ = "novel_both_sites"; shift = None
        if typ in ("alt_5ss", "alt_3ss", "novel_both_sites") and \
                ((not lk and exon_novel[k]) or (not rk and exon_novel[k + 1])):
            typ = "novel_exon_junction"; shift = None
        t = (jtab.get((c, s, a, b)) or jtab.get((c, a, b))) if jtab is not None else None
        jinfo.append(dict(jx=f"{a}-{b}", type=typ, shift=shift,
                          n_skipped=len(ann.exons_within(c, s, a + 1, b)) if typ == "exon_skipping" else 0,
                          motif=t["motif"] if t else "", sr=t["sr_uniq"] if t else None,
                          srs=t["sr_supported"] if t else None, lfdr=t["lfdr"] if t else None,
                          jx_mols=t["n_mols"] if t else None))
        events.append(typ)
    # exon-level events (transcript orientation)
    n = len(ex)
    order = range(n) if plus else range(n - 1, -1, -1)
    exon_events = []
    novel_exons = []
    for rank, i in enumerate(order):
        e0, e1 = ex[i]
        ov = ann.overlapping_exons(c, s, e0, e1)
        pos = "first" if rank == 0 else "last" if rank == n - 1 else "internal"
        if n == 1:
            continue
        if not ov:
            typ = {"first": "novel_first_exon", "last": "novel_last_exon", "internal": "novel_cassette_exon"}[pos]
            exon_events.append(typ)
            novel_exons.append(dict(exon=f"{e0}-{e1}", pos=pos, length=e1 - e0 + 1, frame_preserving=(e1 - e0 + 1) % 3 == 0))
        # retained annotated intron inside this exon
        ri = ann.introns_within(c, s, e0, e1)
        if ri:
            exon_events.append("intron_retention")
        # annotated internal exon used as first/last exon (alt TSS/TES through a known junction)
        if pos in ("first", "last") and ov:
            pool = ann.first_ex if pos == "first" else ann.last_ex
            ends_here = any((o in pool[(c, s)]) for o in ov)
            jj = J[0] if (pos == "first") == plus else J[-1]
            if not ends_here and (c, s, jj[0], jj[1]) in ann.jx:
                exon_events.append("alt_first_exon_known" if pos == "first" else "alt_last_exon_known")
    all_ev = events + exon_events
    PRIORITY = ["novel_cassette_exon", "novel_first_exon", "novel_last_exon", "alt_5ss", "alt_3ss",
                "exon_skipping", "novel_both_sites", "novel_site_pairing", "intron_retention",
                "alt_first_exon_known", "alt_last_exon_known"]
    primary = next((p for p in PRIORITY if p in all_ev), "known_junction_combination")
    return dict(n_novel_jx=len(jinfo), novel_jx=";".join(j["jx"] for j in jinfo),
                jx_types=";".join(j["type"] for j in jinfo), events=",".join(sorted(set(all_ev))),
                primary_event=primary, novel_exons=";".join(f"{x['exon']}:{x['pos']}:{x['length']}" for x in novel_exons),
                cassette_len=";".join(str(x["length"]) for x in novel_exons if x["pos"] == "internal"),
                cassette_frame_preserving=all(x["frame_preserving"] for x in novel_exons if x["pos"] == "internal")
                if any(x["pos"] == "internal" for x in novel_exons) else None,
                jinfo=jinfo)


# ---------------------------------------------------------------------------- diff vs closest annotated chain
def pick_reference(novel_j, span, cands, structs, umis=None):
    """cands: annotated chain ids of the same gene/strand. Score = shared - 0.5*novel_only - 0.5*ref_only_in_span."""
    nj = set(novel_j)
    lo, hi = span
    best, bs = None, None
    for c in cands:
        if c not in structs:
            continue
        rj = introns(structs[c][2])
        if not rj:
            continue
        rs = set(rj)
        sh = len(nj & rs)
        r_in = sum(1 for (a, b) in rs - nj if a >= lo and b <= hi)
        sites = len({a for a, _ in nj} & {a for a, _ in rs}) + len({b for _, b in nj} & {b for _, b in rs})
        sc = (sh - 0.5 * len(nj - rs) - 0.5 * r_in, sites, umis.get(c, 0) if umis else 0)
        if bs is None or sc > bs:
            best, bs = c, sc
    return best


def diff_events(c, s, nex, rex, ann):
    """Events turning reference chain rex into novel chain nex (both 1-based exon lists)."""
    plus = s == "+"
    nj, rj = introns(nex), introns(rex)
    shared = [j for j in nj if j in set(rj)]
    anchors = [None] + shared + [None]
    ev = []
    for k in range(len(anchors) - 1):
        L, R = anchors[k], anchors[k + 1]
        lo = L[1] if L else -1
        hi = R[0] if R else 10 ** 12
        ns = [j for j in nj if j[0] >= lo and j[1] <= hi and j not in (L, R) and (L is None or j[0] > L[0]) and (R is None or j[1] < R[1])]
        rs = [j for j in rj if j[0] >= lo and j[1] <= hi and j not in (L, R) and (L is None or j[0] > L[0]) and (R is None or j[1] < R[1])]
        if not ns and not rs:
            continue
        terminal_left, terminal_right = L is None, R is None
        # restrict ref junctions at open ends to the novel chain's span
        if terminal_left:
            rs = [j for j in rs if j[1] >= nex[0][0]]
        if terminal_right:
            rs = [j for j in rs if j[0] <= nex[-1][1]]
        if not ns and not rs:
            continue
        five_side = terminal_left if plus else terminal_right
        typ, detail = "complex", ""
        if len(ns) == 2 and len(rs) == 1 and ns[0][0] == rs[0][0] and ns[1][1] == rs[0][1]:
            e = (ns[0][1] + 1, ns[1][0]); typ = "exon_inclusion"; detail = f"{e[0]}-{e[1]}:{e[1] - e[0] + 1}"
        elif len(ns) == 1 and len(rs) == 2 and rs[0][0] == ns[0][0] and rs[1][1] == ns[0][1]:
            e = (rs[0][1] + 1, rs[1][0]); typ = "exon_skipping"; detail = f"{e[0]}-{e[1]}:{e[1] - e[0] + 1}"
        elif len(ns) == 1 and len(rs) == 1 and (ns[0][0] == rs[0][0] or ns[0][1] == rs[0][1]):
            same_left = ns[0][0] == rs[0][0]
            # differing site sits on the open (terminal) side -> different terminal exon
            open_side = (same_left and terminal_right) or (not same_left and terminal_left)
            overl = True
            if open_side:     # does the novel terminal exon overlap the reference exon on that side?
                if terminal_right:
                    ne = next(e for e in nex if e[0] == ns[0][1] + 1); re_ = next(e for e in rex if e[0] == rs[0][1] + 1)
                else:
                    ne = next(e for e in nex if e[1] == ns[0][0]); re_ = next(e for e in rex if e[1] == rs[0][0])
                overl = ne[0] <= re_[1] and re_[0] <= ne[1]
            if open_side and not overl:
                typ = "alt_first_exon" if five_side else "alt_last_exon"
            else:
                d = (ns[0][1] - rs[0][1]) if same_left else (ns[0][0] - rs[0][0])
                left_differs = not same_left
                typ = ("alt_5ss" if left_differs else "alt_3ss") if plus else ("alt_3ss" if left_differs else "alt_5ss")
                detail = f"{d:+d}"
        elif not ns and rs:
            typ = "intron_retention" if not (terminal_left or terminal_right) else ("alt_first_exon" if five_side else "alt_last_exon")
            detail = f"{len(rs)}jx"
        if typ == "complex" and (terminal_left or terminal_right):
            typ = "alt_first_exon" if five_side else "alt_last_exon"
        # novelty of the parts involved
        nov_sites = any((c, s, a, b) not in ann.jx for a, b in ns)
        if typ in ("exon_inclusion",):
            e0, e1 = map(int, detail.split(":")[0].split("-"))
            ov = ann.overlapping_exons(c, s, e0, e1)
            novelty = "novel_exon" if not ov else ("known_exon" if (e0, e1) in ov else "novel_exon_boundaries")
        else:
            novelty = "novel_junction" if nov_sites else "known_junctions"
        ev.append(dict(type=typ, detail=detail, novelty=novelty, n_novel=len(ns), n_ref=len(rs)))
    return ev
