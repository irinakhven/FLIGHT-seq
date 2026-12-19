#!/usr/bin/env python3
"""
read_catalogue_compare_scan.py
==============================

Same read-level, splice-chain-only question as read_chain_ambiguity_scan.py, asked
against three catalogues in ONE pass over each BAM:

  gencode   GENCODE v49 (primary contigs) - identical to the v2 GENCODE-only run
  fc        pooled flightcollapse 0.6.3 catalogue of the 19 FLIGHT-seq libraries
            (3' end filter + stage-reproducibility filter, 169,869 models);
            with fc_source = "native": the library's OWN flightcollapse run instead
  hybrid    GENCODE + ALL pooled flightcollapse models: the catalogue the hybrid
            chain matrix was built from (build_merged_catalogue.py --keep-redundant,
            then collapse_gtf_to_splice_chains.py). Rebuilt here from the same two
            GTFs, so its splice chains are exactly the matrix's chain units.

Views are masks over one merged catalogue (GENCODE models src=0, flightcollapse
models src=1), so every read is scored against the three catalogues with the
same gates, tolerances and junction snapping (snapping uses only the splice
sites of the view being scored).

Spliced reads, per view:
  junc_<v>     known (every junction in the view, after snapping) | novel
  exact_<v>    models whose intron chain is identical to the read's (0..5+)
  chains_<v>   distinct intron chains that contain the read's chain as a
               contiguous block (exact chain included) = chain units the read is
               compatible with in a chain-collapsed matrix (0..5+)
  exact_src    hybrid only: which source holds the exact chain (gencode|fc|both|none)
  rescue_cat   flightcollapse category of the model that supplies the exact chain
               when GENCODE has none (e.g. NIC, NNC), else "na"
Mono-exonic reads, per view:
  loc_<v>      mono_model > 3p_exon > other_exon > intronic > intergenic
  exons_<v>    distinct exon intervals that contain the read (0..5+)

Note on model vs chain level: the hybrid catalogue keeps every flightcollapse model,
including copies of GENCODE chains with other ends, so exact_hybrid counts models
that differ only in their ends. The chain matrix collapses those; chains_<v> is the
matrix-level answer.

Outputs (OUTDIR/<sample>/)
  <sample>.catcmp_chain_cube.tsv.gz, <sample>.catcmp_mono_cube.tsv.gz
  <sample>.catcmp_accounting.tsv, <sample>.catcmp_run_config.json
  per-read tables if write_per_read
  OUTDIR/catalogue_summary.tsv (models / chains / junctions per view)

Samples, BAMs, gates and tolerances are inherited from read_ambiguity_scan.CONFIG.
CONFIG-driven, no argparse:  python read_catalogue_compare_scan.py
Summary + supplementary figure: read_catalogue_compare_summary.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[2]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))

import bisect
import copy
import gc
import gzip
import json
import multiprocessing as mp
import os
import pickle
import time
from collections import Counter, defaultdict
from pathlib import Path

import pysam

import read_ambiguity_scan as ras
import read_chain_ambiguity_scan as rcs


# =============================================================================
POOL = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/organoid_pooled_all19_063"
_R = f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2"
_FC063 = f"{_FLIGHTSEQ_DATA}/flightcollapse_dev/runs_063/organoids/{{n}}"
_NATIVE_DIRS = {   # sample -> (directory of its own flightcollapse 0.6.3 run, file stem)
    **{s: (_FC063.format(n=s), s) for s in
       ["BD14", "BD45_FS_ctrl", "BD46", "BD67", "BD70", "BD166b", "BD174a", "BD176c",
        "BD178b", "10x_SC", "10x_FL"]},
    **{s: (f"{_R}/postprocess_merged_20261007/samples/{s}/flightcollapse_063", s)
       for s in ["BD117c", "BD132", "BD154", "BD180c"]},
    **{s: (f"{_R}/postprocess_BD69_BD182c_BD186a_1419_20261116/samples/{s}/flightcollapse_063", s)
       for s in ["BD69", "BD186a", "BD182c", "1419"]},
    **{s: (f"{_R}/postprocess_PB601_9samples_20261121/samples/{s}/flightcollapse_063", s)
       for s in ["BD201c", "BD206a", "BD207a", "BD208a", "BD209c", "Lib1450", "Lib1471",
                 "Lib1472"]},
    "BD180c_ribo": (f"{_R}/postprocess_PB601_9samples_20261121/samples/BD180c_ribodepleted/"
                    "flightcollapse_063", "BD180c_ribodepleted"),
}
CONFIG = {
    # "pooled": every library vs the pooled catalogue below (results_catalogue_v2)
    # "native": every library vs ITS OWN flightcollapse run (native_fc; results_catalogue_native_v2)
    "fc_source": "pooled",
    "native_fc": {s: (f"{d}/{n}.gtf", f"{d}/{n}.models.tsv") for s, (d, n) in _NATIVE_DIRS.items()},
    "native_outdir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_catalogue_native_v2",
    "native_drop_cache": True,          # delete each per-library catalogue cache when done
    # pooled flightcollapse catalogue (the one merged into the hybrid matrix)
    "fc_gtf": POOL + "/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt/"
                     "organoids_pooled.3endfilt.stagefilt.gtf",
    "fc_models": POOL + "/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt/"
                        "organoids_pooled.3endfilt.stagefilt.models.tsv",
    # libraries whose molecules built the pooled catalogue (held-out = all others)
    "catalogue_samples": ["BD14", "BD45_FS_ctrl", "BD46", "BD67", "BD70", "BD166b",
                          "BD174a", "BD176c", "BD178b", "BD117c", "BD132", "BD154",
                          "BD180c", "BD180c_ribo", "BD201c", "BD206a", "BD207a",
                          "BD208a", "BD209c"],
    "samples_to_run": None,             # None = every library of read_ambiguity_scan.CONFIG
    "pilot_contigs": None,              # e.g. ["chr22"]
    "outdir": f"{_FLIGHTSEQ_DATA}/retinal_organoid_minimap2/read_ambiguity/results_catalogue_v2",
    "workers": 16,
    "write_per_read": False,
    "rebuild_catalogue": False,
}
# =============================================================================

CATCMP_CACHE_VERSION = 1
VIEWS = {"gencode": 1, "fc": 2, "hybrid": 3}       # bit 1 = GENCODE, bit 2 = flightcollapse
VNAMES = list(VIEWS)
SPLICED_COLS = (["read_exons", "read_len"]
                + [f"{c}_{v}" for v in VNAMES for c in ("junc", "exact", "chains")]
                + ["exact_src", "rescue_cat"])
MONO_COLS = ["read_len"] + [f"{c}_{v}" for v in VNAMES for c in ("loc", "exons")]


def merged_config():
    cfg = copy.deepcopy(ras.CONFIG)
    cfg.update(copy.deepcopy(CONFIG))
    return cfg


def load_categories(path):
    """model_id -> flightcollapse category ('category', else 'structural_category')."""
    if not path or not os.path.exists(path):
        return {}
    out = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if "model_id" not in hdr:
            return {}
        i_id = hdr.index("model_id")
        col = next((c for c in ("category", "structural_category") if c in hdr), None)
        if col is None:
            return {}
        i_c = hdr.index(col)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) > max(i_id, i_c):
                out[f[i_id]] = f[i_c]
    return out


# ----------------------------------------------------------------------------
# catalogue: GENCODE (src 0) + every flightcollapse model (src 1), per contig
# ----------------------------------------------------------------------------
def build_contig(gencode_recs, fc_recs, fc_cats):
    ids, bit, strands, es, ee, introns, cats = [], [], [], [], [], [], []
    for recs, b in ((gencode_recs, 1), (fc_recs, 2)):
        for tid, strand, gid, gname, ttype, exons in recs:
            ids.append(tid)
            bit.append(b)
            strands.append(("+", "-") if strand not in "+-" else (strand,))
            es.append(tuple(x[0] for x in exons))
            ee.append(tuple(x[1] for x in exons))
            introns.append(ras.introns_of(exons))
            cats.append(fc_cats.get(tid, "fc") if b == 2 else (ttype or "gencode"))
    cat = {"ids": ids, "bit": bit, "es": es, "ee": ee, "introns": introns, "cat": cats}
    n = len(ids)
    for st in "+-":
        iidx, jsrc, bins = defaultdict(list), defaultdict(int), defaultdict(list)
        don = {v: set() for v in VIEWS.values()}
        acc = {v: set() for v in VIEWS.values()}
        spans = {v: [] for v in VIEWS.values()}
        for m in range(n):
            if st not in strands[m]:
                continue
            b = bit[m]
            views = [v for v in VIEWS.values() if v & b]
            for pos, (a, z) in enumerate(introns[m]):
                iidx[(a, z)].append((m, pos))
                jsrc[(a, z)] |= b
                for v in views:
                    don[v].add(a)
                    acc[v].add(z)
            for j, (s, e) in enumerate(zip(es[m], ee[m])):
                for bn in range(s >> 14, ((e - 1) >> 14) + 1):
                    bins[bn].append((m, j))
            for v in views:
                spans[v].append((es[m][0], ee[m][-1]))
        cat[f"iidx{st}"] = dict(iidx)
        cat[f"jsrc{st}"] = dict(jsrc)
        cat[f"bins{st}"] = dict(bins)
        cat[f"don{st}"] = {v: sorted(x) for v, x in don.items()}
        cat[f"acc{st}"] = {v: sorted(x) for v, x in acc.items()}
        sp = {}
        for v, lst in spans.items():
            lst.sort()
            pmax, cur = [], -1
            for _, e in lst:
                cur = max(cur, e)
                pmax.append(cur)
            sp[v] = ([s for s, _ in lst], pmax)
        cat[f"span{st}"] = sp
    return cat


def catalogue_summary(cat, contig):
    rows = Counter()
    for v, mask in VIEWS.items():
        chains, mono = set(), 0
        for m, b in enumerate(cat["bit"]):
            if b & mask:
                rows[(v, "models")] += 1
                if cat["introns"][m]:
                    chains.add(cat["introns"][m])
                else:
                    mono += 1
        rows[(v, "spliced_chains")] += len(chains)
        rows[(v, "mono_models")] += mono
        for st in "+-":
            rows[(v, "junctions")] += sum(1 for b in cat[f"jsrc{st}"].values() if b & mask)
    for m, b in enumerate(cat["bit"]):
        if b == 2:
            rows[("fc_category", cat["cat"][m])] += 1
    return rows


def catalogue_cache(cfg, gdir):
    extra = json.dumps([CATCMP_CACHE_VERSION, str(gdir), cfg["fc_models"],
                        sorted(cfg["contigs"])])
    d = Path(cfg["cache_dir"]) / f"catcmp_{ras.file_sig(cfg['fc_gtf'], extra)}"
    done = d / "DONE"
    if done.exists() and not cfg["rebuild_catalogue"]:
        return d
    d.mkdir(parents=True, exist_ok=True)
    ras.log(f"Parsing pooled flightcollapse catalogue {cfg['fc_gtf']}")
    fc = ras.parse_gtf(cfg["fc_gtf"], cfg["contigs"], label="flightcollapse (pooled)")
    cats = load_categories(cfg["fc_models"])
    ras.log(f"  categories for {len(cats):,} models")
    summ = Counter()
    for contig in cfg["contigs"]:
        with open(gdir / f"{contig}.pkl", "rb") as fh:
            g = pickle.load(fh)
        cat = build_contig(g, fc.get(contig, []), cats)
        summ.update(catalogue_summary(cat, contig))
        with open(d / f"{contig}.pkl", "wb") as fh:
            pickle.dump(cat, fh, protocol=pickle.HIGHEST_PROTOCOL)
        del cat
        gc.collect()
    with open(d / "catalogue_summary.tsv", "w") as fh:
        fh.write("view\tkey\tcount\n")
        for (v, k), n in sorted(summ.items()):
            fh.write(f"{v}\t{k}\t{n}\n")
    ras.log("  catalogue: " + ", ".join(
        f"{v} {summ[(v, 'models')]:,} models / {summ[(v, 'spliced_chains')]:,} chains"
        for v in VIEWS))
    done.write_text("ok\n")
    return d


_CAT = {"key": None, "cat": None}


def load_cat(path):
    if _CAT["key"] != path:
        _CAT["cat"] = None
        gc.collect()
        with open(path, "rb") as fh:
            _CAT["cat"] = pickle.load(fh)
        _CAT["key"] = path
    return _CAT["cat"]


# ----------------------------------------------------------------------------
# classification (pure; unit-tested)
# ----------------------------------------------------------------------------
def classify_chain_view(introns, strands, cat, mask, jt):
    """Spliced read vs one view. Returns (known, exact set, sub set)."""
    bit, in_all = cat["bit"], cat["introns"]
    exact, sub = set(), set()
    known_any = False
    k = len(introns)
    for st in strands:
        jsrc, iidx = cat[f"jsrc{st}"], cat[f"iidx{st}"]
        don, acc = cat[f"don{st}"][mask], cat[f"acc{st}"][mask]
        R, known = [], True
        for a, b in introns:
            if not (jsrc.get((a, b), 0) & mask):
                a, b = ras._snap(a, don, jt), ras._snap(b, acc, jt)
                if not (jsrc.get((a, b), 0) & mask):
                    known = False
            R.append((a, b))
        known_any |= known
        if not known:
            continue
        R = tuple(R)
        for m, p in iidx[R[0]]:
            if not (bit[m] & mask):
                continue
            IM = in_all[m]
            if p + k <= len(IM) and IM[p:p + k] == R:
                sub.add(m)
                if p == 0 and k == len(IM):
                    exact.add(m)
    return known_any, exact, sub


def classify_mono_view(S, E, strands, cat, mask, cfg):
    """Mono-exonic read vs one view. Returns (location, n distinct containing exons)."""
    xt, to = cfg["exon_tol"], cfg["terminal_overhang"]
    bit, es_all, ee_all = cat["bit"], cat["es"], cat["ee"]
    rl = max(E - S, 1)
    in_mono = in3 = inoth = False
    ivs = set()
    for st in strands:
        seen = set()
        bins = cat[f"bins{st}"]
        for bn in range(S >> 14, ((E - 1) >> 14) + 1):
            for m, j in bins.get(bn, ()):
                if (m, j) in seen or not (bit[m] & mask):
                    continue
                seen.add((m, j))
                ES, EE = es_all[m], ee_all[m]
                n = len(ES)
                ltol = to if j == 0 else xt
                rtol = to if j == n - 1 else xt
                if S < ES[j] - ltol or E > EE[j] + rtol:
                    continue
                if min(E, EE[j]) - max(S, ES[j]) < cfg["mono_min_overlap_frac"] * rl:
                    continue
                ivs.add((ES[j], EE[j], st))
                if n == 1:
                    in_mono = True
                elif (st == "+" and j == n - 1) or (st == "-" and j == 0):
                    in3 = True
                else:
                    inoth = True
    if in_mono:
        loc = "mono_model"
    elif in3:
        loc = "3p_exon"
    elif inoth:
        loc = "other_exon"
    else:
        loc = "intergenic"
        for st in strands:
            starts, pmax = cat[f"span{st}"][mask]
            i = bisect.bisect_left(starts, E)
            if i > 0 and pmax[i - 1] > S:
                loc = "intronic"
                break
    return loc, len(ivs)


def chain_key(introns, blocks, strands, cat, cfg):
    jt = cfg["junction_tol"]
    in_all, bit, cats = cat["introns"], cat["bit"], cat["cat"]
    key = [ras.exons_bin(len(blocks)), rcs.spliced_len_bin(sum(e - s for s, e in blocks))]
    res = {}
    for v, mask in VIEWS.items():
        known, ex, sb = classify_chain_view(introns, strands, cat, mask, jt)
        res[v] = (ex, sb)
        key += ["known" if known else "novel", ras.cbin(len(ex)),
                ras.cbin(len({in_all[m] for m in sb}))]
    ex_h = res["hybrid"][0]
    g = any(bit[m] == 1 for m in ex_h)
    f = any(bit[m] == 2 for m in ex_h)
    key.append("both" if g and f else "gencode" if g else "fc" if f else "none")
    if not res["gencode"][0] and res["fc"][0]:
        key.append(Counter(cats[m] for m in res["fc"][0]).most_common(1)[0][0])
    else:
        key.append("na")
    return tuple(key)


def mono_key(S, E, strands, cat, cfg):
    key = [rcs.len_bin(E - S)]
    for v, mask in VIEWS.items():
        loc, nex = classify_mono_view(S, E, strands, cat, mask, cfg)
        key += [loc, ras.cbin(nex)]
    return tuple(key)


# ----------------------------------------------------------------------------
# worker (gates identical to read_chain_ambiguity_scan.scan_chunk)
# ----------------------------------------------------------------------------
def scan_chunk(task):
    sample, bam_path, contig, start, end, cat_path, pr_paths, cfg = task
    cat = load_cat(cat_path)
    ccube, mcube, acc = Counter(), Counter(), Counter()
    unstr = cfg["strand_mode"] == "unstranded"
    prs = prm = None
    if pr_paths:
        prs, prm = gzip.open(pr_paths[0], "wt"), gzip.open(pr_paths[1], "wt")
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(contig, start, end):
            if read.reference_start < start or read.reference_start >= end:
                continue
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            acc["primary"] += 1
            if read.mapping_quality < cfg["min_mapq"]:
                acc["gate_mapq"] += 1
                continue
            blocks, introns, nm, ni, nd, cl, cr = ras.read_structure(read, cfg["min_intron_len"])
            if cfg["min_aln_identity"] is not None and read.has_tag("NM"):
                denom = nm + ni + nd
                if denom == 0 or 1.0 - read.get_tag("NM") / denom < cfg["min_aln_identity"]:
                    acc["gate_identity"] += 1
                    continue
            if cfg["min_aln_coverage"] is not None:
                qlen = nm + ni + cl + cr
                if cfg["coverage_excludes_3p_clip"]:
                    qlen -= max(cl, cr) if unstr else (cl if read.is_reverse else cr)
                if qlen <= 0 or (nm + ni) / qlen < cfg["min_aln_coverage"]:
                    acc["gate_coverage"] += 1
                    continue
            acc["admitted"] += 1
            q_full = nm + ni + cl + cr
            acc["len_sum_query"] += q_full
            acc["len_sum_aligned"] += sum(e - s for s, e in blocks)
            strands = ("+", "-") if unstr else (("-",) if read.is_reverse else ("+",))
            S, E = blocks[0][0], blocks[-1][1]
            if introns:
                acc["spliced"] += 1
                key = chain_key(introns, blocks, strands, cat, cfg)
                ccube[key] += 1
                if prs is not None:
                    prs.write("\t".join(map(str, (read.query_name, contig, S, E) + key)) + "\n")
            else:
                acc["mono"] += 1
                key = mono_key(S, E, strands, cat, cfg)
                mcube[key] += 1
                if prm is not None:
                    prm.write("\t".join(map(str, (read.query_name, contig, S, E) + key)) + "\n")
    if prs is not None:
        prs.close()
        prm.close()
    return ccube, mcube, acc


# ----------------------------------------------------------------------------
# driver
# ----------------------------------------------------------------------------
def run_sample(s, cfg, cdir, pool):
    name = s["sample"]
    out = Path(cfg["outdir"]) / name
    out.mkdir(parents=True, exist_ok=True)
    contigs = cfg["pilot_contigs"] or cfg["contigs"]
    with pysam.AlignmentFile(s["bam"], "rb") as bam:
        lengths = dict(zip(bam.references, bam.lengths))
    if cfg["write_per_read"]:
        (out / "per_read_chunks").mkdir(exist_ok=True)
    tasks = []
    for c in contigs:
        if c not in lengths:
            continue
        for st in range(0, lengths[c], cfg["chunk_bp"]):
            en = min(st + cfg["chunk_bp"], lengths[c])
            prp = ((str(out / "per_read_chunks" / f"s_{c}_{st}.tsv.gz"),
                    str(out / "per_read_chunks" / f"m_{c}_{st}.tsv.gz"))
                   if cfg["write_per_read"] else None)
            tasks.append((name, s["bam"], c, st, en, str(cdir / f"{c}.pkl"), prp, cfg))
    ras.log(f"{name}: catalogue comparison scan, {len(tasks)} chunks, {cfg['workers']} workers")
    ccube, mcube, acc = Counter(), Counter(), Counter()
    t0 = time.time()
    for i, (cc, mc, ac) in enumerate(pool.imap_unordered(scan_chunk, tasks), 1):
        ccube.update(cc)
        mcube.update(mc)
        acc.update(ac)
        if i % 50 == 0 or i == len(tasks):
            ras.log(f"  {name}: {i}/{len(tasks)} chunks, {acc['admitted']:,} admitted, "
                    f"{time.time() - t0:.0f}s")
    for fname, cols, cube in (("catcmp_chain_cube", SPLICED_COLS, ccube),
                              ("catcmp_mono_cube", MONO_COLS, mcube)):
        with gzip.open(out / f"{name}.{fname}.tsv.gz", "wt") as fh:
            fh.write("\t".join(cols + ["n_reads"]) + "\n")
            for k, v in sorted(cube.items()):
                fh.write("\t".join(k) + f"\t{v}\n")
    with open(out / f"{name}.catcmp_accounting.tsv", "w") as fh:
        fh.write("key\tcount\n")
        for k in sorted(acc):
            fh.write(f"{k}\t{acc[k]}\n")
    meta = {k: v for k, v in cfg.items() if k != "samples"}
    meta["sample"] = s
    meta["catalogue_dir"] = str(cdir)
    (out / f"{name}.catcmp_run_config.json").write_text(json.dumps(meta, indent=2, default=str))
    if cfg["write_per_read"]:
        for kind, cols, idx in (("chain", SPLICED_COLS, 0), ("mono", MONO_COLS, 1)):
            with gzip.open(out / f"{name}.catcmp_{kind}_per_read.tsv.gz", "wt") as fh:
                fh.write("\t".join(["read_id", "contig", "start", "end"] + cols) + "\n")
                for t in tasks:
                    with gzip.open(t[6][idx], "rt") as f2:
                        fh.write(f2.read())
                    os.remove(t[6][idx])
        (out / "per_read_chunks").rmdir()
    sp = max(acc["spliced"], 1)
    i_ex = {v: SPLICED_COLS.index(f"exact_{v}") for v in VNAMES}
    msg = ", ".join(f"{v} {sum(n for k, n in ccube.items() if k[i_ex[v]] != '0') / sp:.1%}"
                    for v in VNAMES)
    ras.log(f"{name}: admitted {acc['admitted']:,} (spliced {acc['spliced']:,}); "
            f"exact chain in catalogue (of spliced): {msg}; {time.time() - t0:.0f}s")


def main():
    cfg = merged_config()
    samples = [ras.resolve_sample(s, cfg) for s in cfg["samples"]]
    if cfg["samples_to_run"]:
        samples = [s for s in samples if s["sample"] in set(cfg["samples_to_run"])]
    ras.check_inputs(samples, cfg)
    if cfg["fc_source"] == "native":
        cfg["outdir"] = cfg["native_outdir"]
    elif not os.path.exists(cfg["fc_gtf"]):
        raise SystemExit(f"Missing input: {cfg['fc_gtf']}")
    Path(cfg["outdir"]).mkdir(parents=True, exist_ok=True)
    gdir = ras.gencode_cache(cfg)
    import shutil
    if cfg["fc_source"] == "native":
        missing = [s["sample"] for s in samples if s["sample"] not in cfg["native_fc"]
                   or not os.path.exists(cfg["native_fc"][s["sample"]][0])]
        if missing:
            ras.log(f"no native flightcollapse GTF, skipped: {missing}")
        samples = [s for s in samples if s["sample"] not in missing]
        for s in samples:
            scfg = dict(cfg, fc_gtf=cfg["native_fc"][s["sample"]][0],
                        fc_models=cfg["native_fc"][s["sample"]][1])
            cdir = catalogue_cache(scfg, gdir)
            shutil.copy(cdir / "catalogue_summary.tsv",
                        Path(cfg["outdir"]) / f"catalogue_summary_{s['sample']}.tsv")
            with mp.get_context("fork").Pool(cfg["workers"], maxtasksperchild=40) as pool:
                run_sample(s, scfg, cdir, pool)
            if cfg["native_drop_cache"]:
                shutil.rmtree(cdir, ignore_errors=True)
        ras.log("done")
        return
    cdir = catalogue_cache(cfg, gdir)
    try:
        shutil.copy(cdir / "catalogue_summary.tsv", Path(cfg["outdir"]) / "catalogue_summary.tsv")
    except OSError:
        pass
    with mp.get_context("fork").Pool(cfg["workers"], maxtasksperchild=40) as pool:
        for s in samples:
            run_sample(s, cfg, cdir, pool)
    ras.log("done")


if __name__ == "__main__":
    main()
