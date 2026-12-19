#!/usr/bin/env python3
"""
Extended Data Fig. 3 (SIRV), panels b and d -- the code that drew them, as one script.

Panel lettering follows the final 180-mm figure (EDFig3_SIRV_reads_models_180mm.pdf):
  b  "Recurrent deletion in SIRV12002"   (panel c in the original matplotlib output, ED3_SIRV_reads_models.pdf v13)
  d  "Read 3' ends and A content"        (panel b in that output; histogram and violin were side by side there,
                                          and were stacked by hand in Illustrator for the 180-mm version)

Inputs (under figure2/ED3 in the reviewer data directory):
  BD144_kin.json.gz, BD144_HM.json.gz, BD144_ND.json.gz (plain JSON also accepted)
      Per-library data of the SIRV read browser (HEK293 FLIGHT-seq, one cDNA; Kinnex, home-made and no
      TSO-TSO removal). They are the three gzip+base64 data blocks embedded in sirv_browser.html, decoded
      unchanged; the script can also read them straight from that HTML (CONFIG["browser_html"]).
      Per SIRV contig: truth transcripts (exon blocks, strand), up to 500 displayed reads with their aligned
      blocks, start/end, strand, assigned truth model (b) and read category (c: 0 exact, 1 end-shifted/
      fragment, 3 structural discordance), plus the full per-category read counts (cat).
  SIRV_ERCC_longSIRV_multi-fasta_20250402.fasta
      Lexogen SIRV Set 4 sequences (the reference the reads were aligned to).

Outputs (ED3_OUT): the two panels as PDF and PNG, plus the tables behind them and summary numbers.

Read weighting: a displayed read of category c on a contig stands for cat[c] / (displayed reads of category c)
reads, so weighted sums reproduce the library-wide read counts.

Run:  python ed3_panels_b_d.py          (Python >= 3.8, numpy, pandas, matplotlib)
"""
import base64, gzip, json, os, re
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gs
from matplotlib.patches import Rectangle

HERE = Path(__file__).resolve().parent

# ----------------------------------------------------------------------------------------------- CONFIG
DATA = Path(os.environ.get("FLIGHTSEQ_DATA", HERE.parents[1] / "data"))
INPUT = Path(os.environ.get("ED3_INPUT", DATA / "figure2/ED3"))
CONFIG = {
    # inputs
    "json_dir": INPUT,                      # holds <library>.json
    "browser_html": None,                             # or HERE/"inputs"/"sirv_browser.html": read the data blocks from it
    "libraries": ["BD144_kin", "BD144_HM", "BD144_ND"],
    "sirv_fasta": INPUT / "SIRV_ERCC_longSIRV_multi-fasta_20250402.fasta",
    "out_dir": Path(os.environ.get("ED3_OUT", "results/ED3")),

    # panel d: 3' ends and A content
    "end_tol_nt": 50,             # |3' end - annotated 3' end| <= 50 nt -> "true end"; < -50 -> "internal"; > +50 -> "downstream"
    "maxA_lo": -5, "maxA_hi": 25, "maxA_k": 10,  # max A fraction in any 10-nt window from 5 nt upstream to 25 nt downstream (sense strand)
    "bg_library": "BD144_kin",    # random exonic positions are drawn on this library's spliced-SIRV truth set
    "bg_seed": 1, "bg_draws_per_transcript": 60, "bg_min_exon_nt": 40,
    "hist_sirv": "SIRV7", "hist_min_o3": -1800, "hist_bins": (-1700, 1, 20),
    "peak_label_nt": 13,          # label at the histogram peak: the first 13 nt downstream of that 3' end (sense strand), the A/G-rich priming site

    # panel b: recurrent deletion
    "del_contig": "SIRV12002", "del_start": 776, "del_end": 11555,   # 0-based: the read skips SIRV12002[776:11555]
    "n_del_reads": 5, "n_trunc_reads": 3, "pick_seed": 3,            # reads drawn per library (seed re-set for each library)
    "mh_random_seed": 2, "mh_random_pairs": 2000,                    # background for the repeat-length comparison (supporting table only)

    # figure
    "panel_letters": {"deletion": "b", "three_prime": "d"},  # None -> no letters
    "png_dpi": 300,
}

# figure style used for the whole ED3 (matplotlib 3.11; base 8 pt, annotations/ticks 7 pt)
RC = {
    "axes.labelsize": 8.0, "axes.linewidth": 0.6, "axes.spines.right": False, "axes.spines.top": False,
    "axes.titlelocation": "left", "axes.titlesize": 8.0, "font.family": ["sans-serif"], "font.size": 8.0,
    "legend.fontsize": 7.0, "legend.frameon": False, "patch.linewidth": 0.6, "pdf.fonttype": 42, "ps.fonttype": 42,
    "savefig.bbox": "standard", "savefig.dpi": 400.0, "xtick.labelsize": 7.0, "xtick.major.size": 3.0,
    "xtick.major.width": 0.6, "ytick.labelsize": 7.0, "ytick.major.size": 3.0, "ytick.major.width": 0.6,
}
MM = 1 / 25.4
COL = {"Exact": "#2166ac", "5′ truncated": "#8c6bb1", "3′ end off": "#e08214", "Structural discordance": "#b2182b"}
TRUTH = "#3a3a3a"; META = "#6b6b6b"; MONO = {"family": "monospace", "size": 7}


# ----------------------------------------------------------------------------------------------- inputs
def load_libraries(cfg):
    D = {}
    if cfg["browser_html"]:
        html = Path(cfg["browser_html"]).read_text()
        for lib in cfg["libraries"]:
            blk = re.search(rf'<script type="text/plain" id="data-{lib}">(.*?)</script>', html, re.S).group(1).strip()
            D[lib] = json.loads(gzip.decompress(base64.b64decode(blk)))
    else:
        for lib in cfg["libraries"]:
            path = Path(cfg["json_dir"]) / f"{lib}.json"
            if path.exists():
                D[lib] = json.loads(path.read_text())
            else:
                with gzip.open(str(path) + ".gz", "rt") as fp:
                    D[lib] = json.load(fp)
    return D


def load_fasta(path):
    seqs, cur = {}, None
    for l in open(path):
        l = l.strip()
        if l.startswith(">"):
            cur = l[1:].split()[0]; seqs[cur] = []
        elif cur:
            seqs[cur].append(l.upper())
    return {k: "".join(v) for k, v in seqs.items()}


COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
def rc(s): return "".join(COMP.get(b, "N") for b in reversed(s))
def ends(ex, st):  # (5', 3') genomic coordinates of a transcript given as exon blocks
    a, b = ex[0][0], ex[-1][1]
    return (a, b) if st == "+" else (b, a)


def maxA(seqs, contig, pos3, st, lo, hi, k):
    """Highest A fraction in any k-nt window from |lo| nt upstream to hi nt downstream of a 3' end, sense strand."""
    s = seqs[contig]
    w = s[max(0, pos3 + lo):pos3 + hi] if st == "+" else rc(s[max(0, pos3 - hi):pos3 - lo])
    return max((w[i:i + k].count("A") / k for i in range(0, max(1, len(w) - k + 1))), default=0)


def microhom(s, a, b, maxk=40):
    """A deletion removes s[a:b]. Returns (l, r): bases identical upstream of a and of b, and from a and from b on."""
    l = 0
    while l < maxk and a - l - 1 >= 0 and s[a - l - 1] == s[b - l - 1]: l += 1
    r = 0
    while r < maxk and b + r < len(s) and s[a + r] == s[b + r]: r += 1
    return l, r


# ----------------------------------------------------------------------------------------------- panel d data
def panel_d_data(D, seqs, cfg):
    lo, hi, k, tol = cfg["maxA_lo"], cfg["maxA_hi"], cfg["maxA_k"], cfg["end_tol_nt"]
    rows = []
    for lib, dd in D.items():
        for c in dd["contigs"]:
            if not c["conv"]:            # spliced SIRV1-7 only
                continue
            T = {t["id"]: t for t in c["truth"]}
            shown = pd.Series([r["c"] for r in c["reads"]]).value_counts().to_dict()
            for r in c["reads"]:
                t = T.get(r["b"])
                if t is None or r["c"] == 3:   # structural reads have no assigned truth model
                    continue
                t5, t3 = ends(t["ex"], t["st"])
                r3 = r["e"] if r["st"] == "+" else r["s"]
                sg = 1 if t["st"] == "+" else -1
                o3 = (r3 - t3) * sg
                kind = "true end" if abs(o3) <= tol else ("internal" if o3 < -tol else "downstream")
                rows.append(dict(sample=lib, sirv=c["id"], read=r["n"], truth=t["id"], st=t["st"], pos3=r3, o3=o3,
                                 kind=kind, read_cat=r["c"], w=c["cat"][str(r["c"])] / shown[r["c"]]))
    E3 = pd.DataFrame(rows)
    E3["maxA"] = [maxA(seqs, r.sirv, r.pos3, r.st, lo, hi, k) for r in E3.itertuples()]

    rng = np.random.default_rng(cfg["bg_seed"]); bg = []
    for c in D[cfg["bg_library"]]["contigs"]:
        if not c["conv"]:
            continue
        for t in c["truth"]:
            for _ in range(cfg["bg_draws_per_transcript"]):
                a, b = t["ex"][rng.integers(len(t["ex"]))]
                if b - a < cfg["bg_min_exon_nt"]:
                    continue
                p = int(rng.integers(a, b))
                bg.append(dict(sirv=c["id"], truth=t["id"], st=t["st"], pos3=p, kind="random exonic",
                               maxA=maxA(seqs, c["id"], p, t["st"], lo, hi, k)))
    X = pd.concat([E3[E3.kind != "downstream"][["sirv", "kind", "pos3", "maxA"]], pd.DataFrame(bg)[["sirv", "kind", "pos3", "maxA"]]],
                  ignore_index=True)
    s7 = E3[E3.sirv == cfg["hist_sirv"]]
    return E3, X, s7


# ----------------------------------------------------------------------------------------------- panel b data
def panel_b_data(D, seqs, cfg):
    a_, b_ = cfg["del_start"], cfg["del_end"]
    s = seqs[cfg["del_contig"]]
    l_, r_ = microhom(s, a_, b_)
    picks, counts = {}, []
    for lib in cfg["libraries"]:
        c = [c for c in D[lib]["contigs"] if c["id"] == cfg["del_contig"]][0]
        rs = c["reads"]
        dl = [r for r in rs if r["c"] == 3 and len(r["bl"]) == 2 and r["bl"][0][1] == a_ and r["bl"][1][0] == b_]
        ot = [r for r in rs if r["c"] == 1]
        rng2 = np.random.default_rng(cfg["pick_seed"])
        pk = [dl[i] for i in rng2.choice(len(dl), cfg["n_del_reads"], replace=False)] + \
             [ot[i] for i in rng2.choice(len(ot), cfg["n_trunc_reads"], replace=False)]
        picks[lib] = pk
        n3 = sum(r["c"] == 3 for r in rs)
        counts.append(dict(library=lib, reads_total=c["nreads"], reads_structural=c["cat"].get("3", 0),
                           reads_5p_truncated=c["cat"].get("1", 0), displayed=len(rs), displayed_structural=n3,
                           displayed_with_776_11555_deletion=len(dl),
                           deletion_share_of_displayed_structural=round(len(dl) / n3, 3) if n3 else np.nan,
                           est_reads_with_deletion=round(c["cat"].get("3", 0) * len(dl) / n3) if n3 else 0))
    truth_ex = [c for c in D[cfg["libraries"][0]]["contigs"] if c["id"] == cfg["del_contig"]][0]["truth"][0]["ex"]
    return dict(rep=(a_ - l_, a_ + r_), rep2=(b_ - l_, b_ + r_), l=l_, r=r_, picks=picks, counts=pd.DataFrame(counts),
                truth_ex=truth_ex)


def gap_recurrence(D, seqs, cfg):
    """Supporting analysis: every gap in structural reads of the long (unspliced) SIRVs, how often it recurs, and
    its flanking repeat length against random position pairs."""
    G = []
    for lib, dd in D.items():
        for c in dd["contigs"]:
            if c["conv"]:
                continue
            for r in c["reads"]:
                if r["c"] == 3 and len(r["bl"]) > 1:
                    for (a0, b0), (x0, y0) in zip(r["bl"][:-1], r["bl"][1:]):
                        G.append(dict(sample=lib, sirv=c["id"], gap_start=b0, gap_end=x0))
    G = pd.DataFrame(G)
    G["repeat_nt"] = [sum(microhom(seqs[r.sirv], r.gap_start, r.gap_end)) for r in G.itertuples()]
    top = (G.groupby(["sirv", "gap_start", "gap_end"])
             .agg(displayed_reads=("sample", "size"), libraries=("sample", "nunique"), repeat_nt=("repeat_nt", "first"))
             .reset_index().sort_values("displayed_reads", ascending=False))
    rng = np.random.default_rng(cfg["mh_random_seed"]); rnd = []
    for r in G.sample(min(cfg["mh_random_pairs"], len(G)), random_state=1).itertuples():
        L = len(seqs[r.sirv]); a = int(rng.integers(50, L - 50)); b = int(rng.integers(50, L - 50)); a, b = min(a, b), max(a, b)
        if b - a > 30:
            rnd.append(sum(microhom(seqs[r.sirv], a, b)))
    summ = {"gaps": len(G), "gap_repeat_median": float(G.repeat_nt.median()), "gap_repeat_mean": round(float(G.repeat_nt.mean()), 2),
            "gap_repeat_ge4": round(float((G.repeat_nt >= 4).mean()), 3),
            "random_pairs": len(rnd), "random_repeat_mean": round(float(np.mean(rnd)), 2),
            "random_repeat_ge4": round(float(np.mean(np.array(rnd) >= 4)), 3)}
    return top, summ


# ----------------------------------------------------------------------------------------------- drawing
def canvas():
    """The ED3 page (183 x 247 mm) and its grid, so each panel has exactly the size it had in the figure."""
    fig = plt.figure(figsize=(183 * MM, 247 * MM))
    G = gs.GridSpec(4, 12, figure=fig, height_ratios=[48, 58, 120, 38], hspace=0.46, wspace=1.4,
                    left=0.16, right=0.955, top=0.978, bottom=0.04)
    return fig, G


def panel_letter(ax, letter, dx, dy):
    if letter:
        ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold", fontsize=plt.rcParams["font.size"] + 1,
                va="bottom", ha="left")


def draw_tx(ax, ex, y, color, h=0.6, lw=0.6):
    ax.plot([ex[0][0], ex[-1][1]], [y, y], color=color, lw=lw, solid_capstyle="butt", zorder=1)
    for a, b in ex:
        ax.add_patch(Rectangle((a, y - h / 2), b - a, h, color=color, lw=0, zorder=2))


def peak_site(s7int, seqs, cfg):
    """Offset of the histogram peak and the sequence just downstream of that 3' end on the sense strand."""
    d = s7int[(s7int.kind == "internal") & (s7int.o3 > cfg["hist_min_o3"])].groupby("o3").w.sum()
    pk = d.idxmax(); row = s7int[s7int.o3 == pk].iloc[0]; s = seqs[row.sirv]; n = cfg["peak_label_nt"]; p = int(row.pos3)
    down = s[p:p + n] if row.st == "+" else rc(s[p - n:p])
    return int(pk), float(d.max() / 1000), down


def draw_panel_d(fig, G, s7int, X, internal_share, cfg, letter, seqs):
    sub = gs.GridSpecFromSubplotSpec(1, 2, subplot_spec=G[0, 5:12], width_ratios=[2.2, 1.25], wspace=0.5)
    bh = fig.add_subplot(sub[0, 0]); bs = fig.add_subplot(sub[0, 1])
    d = s7int[(s7int.kind == "internal") & (s7int.o3 > cfg["hist_min_o3"])]
    bh.hist(d.o3, bins=np.arange(*cfg["hist_bins"]), weights=d.w / 1000, color=COL["3′ end off"], lw=0)
    bh.axvline(0, color=COL["Exact"], lw=1.2)
    top_ = bh.get_ylim()[1] * 1.25; bh.set_ylim(0, top_)
    bh.text(-30, top_ * 0.97, "annotated\n3′ end", color=COL["Exact"], fontsize=7, ha="right", va="top")
    pk = d.groupby("o3").w.sum().idxmax(); pv = d.groupby("o3").w.sum().max() / 1000
    bh.annotate("…" + peak_site(s7int, seqs, cfg)[2], xy=(pk + 8, pv), xytext=(pk + 60, top_ * 0.62), fontsize=7, family="monospace", color=META,
                arrowprops=dict(arrowstyle="-", lw=0.5, color=META))
    bh.text(-1690, top_ * 0.97, f"{cfg['hist_sirv']}: {internal_share:.0%} of reads\nend internally", fontsize=7, va="top", ha="left")
    bh.set_xlim(-1700, 60); bh.set_ylabel("Reads (k)"); bh.set_xlabel("3′ end relative to annotated end (nt)")
    bh.set_title("Internal 3′ ends sit on A-rich sites", loc="left")
    grp = ["true end", "internal", "random exonic"]; data = [X[X.kind == g].maxA.values for g in grp]
    parts = bs.violinplot(data, positions=range(3), showextrema=False, widths=0.85)
    for pc, colr in zip(parts["bodies"], [COL["Exact"], COL["3′ end off"], "#bdbdbd"]):
        pc.set_facecolor(colr); pc.set_alpha(0.9); pc.set_edgecolor("none")
    for i, dd in enumerate(data):
        bs.plot([i - 0.3, i + 0.3], [np.median(dd)] * 2, color="k", lw=1.2)
    bs.set_xticks(range(3)); bs.set_xticklabels(["annot.", "internal", "random"], fontsize=7, rotation=30, ha="right")
    bs.set_ylim(0, 1.05); bs.set_ylabel("Max. A fraction near 3′ end"); bs.set_title("All spliced SIRVs", loc="left")
    panel_letter(bh, letter, dx=-0.22, dy=1.02)
    return [bh, bs]


def draw_panel_b(fig, G, B, seqs, cfg, letter):
    a_, b_ = cfg["del_start"], cfg["del_end"]
    subc = gs.GridSpecFromSubplotSpec(2, 1, subplot_spec=G[1, 0:7], height_ratios=[4.6, 0.8], hspace=0.95)
    ax = fig.add_subplot(subc[0]); axt = fig.add_subplot(subc[1]); axt.axis("off")
    draw_tx(ax, B["truth_ex"], 0, TRUTH, h=0.7)
    ax.text(-150, 0, cfg["del_contig"], ha="right", va="center", fontsize=7, color=TRUTH)
    yy = 1.3; first = True
    for lib in cfg["libraries"]:
        y0 = yy; red_rows = []; pur_rows = []
        for r in sorted(B["picks"][lib], key=lambda r: (-r["c"], r["s"])):
            if r["c"] == 3:
                ax.plot([a_, b_], [yy, yy], color=COL["Structural discordance"], lw=0.4, ls=(0, (1, 1.5)))
                for a, b in r["bl"]:
                    ax.add_patch(Rectangle((a, yy - 0.27), b - a, 0.55, color=COL["Structural discordance"], lw=0))
                red_rows.append(yy)
            else:
                draw_tx(ax, r["bl"], yy, COL["5′ truncated"], h=0.55, lw=0.5); pur_rows.append(yy)
            yy += 0.75
        if first:
            ax.text(6150, np.mean(red_rows), f"reads with the {a_}–{b_:,} deletion", color=COL["Structural discordance"], fontsize=7,
                    ha="center", va="center", bbox=dict(fc="white", ec="none", pad=0.6))
            ax.text(950, np.mean(pur_rows), "5′-truncated reads", color=COL["5′ truncated"], fontsize=7, ha="left", va="center")
            first = False
        ax.text(-150, (y0 + yy - 0.75) / 2, lib.replace("BD144_", ""), ha="right", va="center", fontsize=7, color=META)
        yy += 0.45
    ax.set_ylim(yy, -0.8); ax.set_xlim(-2000, 12300); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_xlabel(f"Position in {cfg['del_contig']} (nt)")
    ax.set_title("A recurrent deletion in a 12-kb SIRV, in all three libraries", loc="left")
    s = seqs[cfg["del_contig"]]
    for yv, (st_, en_), nm in [(0.80, B["rep"], f"{a_}"), (0.20, B["rep2"], f"{b_:,}")]:
        axt.text(0.0, yv, nm, fontdict=MONO, va="center", color=META, transform=axt.transAxes)
        axt.text(0.12, yv, s[st_ - 6:st_], fontdict=MONO, va="center", transform=axt.transAxes)
        axt.text(0.245, yv, s[st_:en_], fontdict=MONO, va="center", color=COL["Structural discordance"], weight="bold", transform=axt.transAxes)
        axt.text(0.475, yv, s[en_:en_ + 6], fontdict=MONO, va="center", transform=axt.transAxes)
    axt.text(0.62, 0.5, f"{B['l'] + B['r']}-nt direct repeat\nat both deletion flanks", fontsize=7, color=META, va="center", transform=axt.transAxes)
    panel_letter(ax, letter, dx=-0.12, dy=1.04)
    return [ax, axt]


def save_panel(fig, axes, stem, out, dpi):
    """Save only the given axes (with their labels) by cropping the page to their tight box."""
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    from matplotlib.transforms import Bbox
    bb = Bbox.union([a.get_tightbbox(r) for a in axes] + [t.get_window_extent(r) for a in axes for t in a.texts])
    bb = bb.transformed(fig.dpi_scale_trans.inverted()).padded(0.04)
    fig.savefig(out / f"{stem}.pdf", bbox_inches=bb)
    fig.savefig(out / f"{stem}.png", bbox_inches=bb, dpi=dpi)


# ----------------------------------------------------------------------------------------------- main
def main(cfg=CONFIG):
    plt.rcParams.update(RC)
    out = Path(cfg["out_dir"]); out.mkdir(parents=True, exist_ok=True)
    D = load_libraries(cfg)
    seqs = load_fasta(cfg["sirv_fasta"])

    # panel d
    E3, X, s7 = panel_d_data(D, seqs, cfg)
    share = s7[s7.kind == "internal"].w.sum() / s7.w.sum()
    E3.to_csv(out / "panel_d_read_3prime_ends.csv", index=False)
    X.to_csv(out / "panel_d_maxA_by_end_class.csv", index=False)
    pk, pkv, down = peak_site(s7, seqs, cfg)
    summ_d = {
        f"{cfg['hist_sirv']}_weighted_reads_internal_share": round(float(share), 4),
        f"{cfg['hist_sirv']}_weighted_reads_by_class": s7.groupby("kind").w.sum().round(0).to_dict(),
        "histogram_peak_offset_nt": pk, "histogram_peak_reads_k": round(pkv, 3),
        "histogram_peak_downstream_sense": down,
        "maxA_median": X.groupby("kind").maxA.median().to_dict(),
        "maxA_n": X.groupby("kind").size().to_dict(),
        "maxA_ge_0.8": X.groupby("kind").maxA.apply(lambda x: round(float((x >= 0.8).mean()), 3)).to_dict(),
    }

    # panel b
    B = panel_b_data(D, seqs, cfg)
    B["counts"].to_csv(out / "panel_b_SIRV12002_deletion_counts.csv", index=False)
    pd.DataFrame([dict(library=lib, read=r["n"], category={3: "deletion 776-11555", 1: "5' truncated"}[r["c"]],
                       start=r["s"], end=r["e"], blocks=json.dumps(r["bl"])) for lib, rs in B["picks"].items() for r in rs]
                 ).to_csv(out / "panel_b_drawn_reads.csv", index=False)
    top, summ_g = gap_recurrence(D, seqs, cfg)
    top.to_csv(out / "panel_b_gap_recurrence_long_SIRVs.csv", index=False)
    s = seqs[cfg["del_contig"]]
    summ_b = {"repeat_left_nt": B["l"], "repeat_right_nt": B["r"],
              "repeat_at_776": s[B["rep"][0]:B["rep"][1]], "repeat_at_11555": s[B["rep2"][0]:B["rep2"][1]],
              "gap_repeat_vs_random": summ_g}

    # figures: each panel on its own copy of the ED3 page geometry, cropped to the panel
    L = cfg["panel_letters"] or {}
    fig, G = canvas(); axes = draw_panel_d(fig, G, s7, X, share, cfg, L.get("three_prime"), seqs)
    save_panel(fig, axes, "EDFig3d_read_3prime_ends_A_content", out, cfg["png_dpi"]); plt.close(fig)
    fig, G = canvas(); axes = draw_panel_b(fig, G, B, seqs, cfg, L.get("deletion"))
    save_panel(fig, axes, "EDFig3b_SIRV12002_recurrent_deletion", out, cfg["png_dpi"]); plt.close(fig)

    summary = {"panel_d": summ_d, "panel_b": summ_b, "panel_b_counts": B["counts"].to_dict("records")}
    json.dump(summary, open(out / "summary_panels_b_d.json", "w"), indent=1, default=str)
    print(json.dumps(summary, indent=1, default=str))
    return D, seqs, E3, X, s7, B


if __name__ == "__main__":
    main()
