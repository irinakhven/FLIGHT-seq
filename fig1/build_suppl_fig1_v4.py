#!/usr/bin/env python3
"""
build_suppl_fig1_v4.py - assemble Supplementary Fig. 1 (A4) with the PI's matched-raw-reads analysis in panels C and D.

1. opens the Illustrator PDF and deletes the painted objects of the old panels C and D (and of B / E when
   UPDATE_BE is True); every other object, its live text and its fonts stay as they are
2. draws the new panels as vector art with editable text from the source_data CSVs of
   SupplFig1_FLASH_FLIGHT_10x_comparison (same plot code, colours and order as its scripts/23_figures.py)
3. overlays them on the page

Needs: pikepdf, matplotlib, pandas, numpy.      python build_suppl_fig1_v4.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[1]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import os
import numpy as np
import pandas as pd
import pikepdf
import logging
import matplotlib
matplotlib.use("Agg")
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

# =============================================================================
# CONFIG
# =============================================================================
CFG = dict(
    ORIG=os.environ.get("SF1_ORIG", "suppl_fig1_flightseq.pdf"),
    PI=os.environ.get("SF1_PI", f"{_FLIGHTSEQ_DATA}/SupplFig1_FLASH_FLIGHT_10x_comparison") + "/source_data",
    COVERAGE_CLASSES=["< 1.5 kb", "1.5 to 3 kb", "3 to 5 kb"], # length classes pooled in the coverage panel
    LR=os.environ.get("SF1_LR", f"{_FLIGHTSEQ_DATA}/BD_SR_analysis/LR_embedding_explorer/tenx_vs_flight/all_samples"),
    OUT=os.environ.get("SF1_OUT", "suppl_fig1_flightseq_v4.pdf"),
    UPDATE_BE=os.environ.get("SF1_UPDATE_BE", "1") == "1",     # True: redraw B and E from LR tables
    HIGHLIGHT=["BD67", "BD70"],                                # ringed in panel B (same organoid batch as 10x_SC / 10x_FL)
)
W, H = 595.276, 841.89                                         # page, pt
INK, GRID, GREY = "#2c292a", "#e6e4db", "#7f7d7e"
METHODS = [("FLIGHT-seq", "W20", "#d5511e"), ("10x v4", "W20", "#32a36f"), ("10x v3.1", "W18", "#cd5fac"), ("FLASH-seq", "W18", "#326fb9")]
COL = {m: c for m, _, c in METHODS}
WEEK = {m: w for m, w, _ in METHODS}
FATE = [("Exons of one gene", "#4a4a49", "white"), ("Introns of one gene", "#5b4fab", "white"), ("Several genes", "#dc9f14", INK),
        ("No gene (intergenic or antisense)", "#c82240", "white"), ("Multi-mapped", "#b4b2a9", INK), ("Unmapped", "#e6e4db", INK)]
PLAT = {"FLIGHT-seq": "#4a72c4", "10x": "#ea5326"}             # panel B / E colours of the current figure
plt.rcParams.update({
    "font.family": ["Arial", "Liberation Sans"], "font.size": 7, "axes.labelsize": 7, "axes.titlesize": 7.5, "xtick.labelsize": 6.5,
    "ytick.labelsize": 6.5, "legend.fontsize": 6.5, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.major.pad": 2, "ytick.major.pad": 2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": INK, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK, "pdf.fonttype": 42,
    "legend.frameon": False, "axes.titlepad": 4, "axes.axisbelow": True, "axes.labelpad": 2, "savefig.transparent": True,
})


# =============================================================================
# 1. delete objects of the old panels
# =============================================================================
PAINT = {"S", "s", "f", "F", "f*", "B", "B*", "b", "b*", "n", "sh"}


def _m(v):
    a, b, c, d, e, f = [float(x) for x in v]
    return np.array([[a, b, 0], [c, d, 0], [e, f, 1.0]])


def _bbox(pts, m):
    p = np.c_[np.array(pts, float), np.ones(len(pts))] @ m
    return p[:, 0].min(), H - p[:, 1].max(), p[:, 0].max(), H - p[:, 1].min()      # origin top left


def walk(page):
    """(operators, [(kind, operator indices, bbox in pt from the top left, info)]) of everything painted on the page"""
    ops = list(pikepdf.parse_content_stream(page))
    xo, fonts = page.Resources.XObject, page.Resources.Font
    ctm, st, pts, start, pend = np.eye(3), [], [], None, False
    tm = tlm = np.eye(3); fs, lead, font, out = 1.0, 0.0, None, []
    for i, o in enumerate(ops):
        op, a = str(o.operator), o.operands
        if op == "q": st.append(ctm)
        elif op == "Q": ctm = st.pop()
        elif op == "cm": ctm = _m(a) @ ctm
        elif op in ("m", "l", "c", "v", "y"):
            start = i if start is None else start
            v = [float(x) for x in a]; pts += [v[j:j + 2] for j in range(0, len(v), 2)]
        elif op == "re":
            start = i if start is None else start
            x, y, w, h = [float(v) for v in a]; pts += [[x, y], [x + w, y + h]]
        elif op in ("W", "W*"): pend = True
        elif op in PAINT:
            if pts and op != "n":
                assert not pend, "painted clipping path"
                out.append(("path", list(range(start, i + 1)), _bbox(pts, ctm), op))
            pts, start, pend = [], None, False
        elif op == "BT": tm = tlm = np.eye(3)
        elif op == "Tf": font, fs = fonts[str(a[0])], float(a[1])
        elif op == "TL": lead = float(a[0])
        elif op == "Tm": tm = tlm = _m(a)
        elif op in ("Td", "TD"): tm = tlm = _m([1, 0, 0, 1, a[0], a[1]]) @ tlm
        elif op == "T*": tm = tlm = _m([1, 0, 0, 1, 0, -lead]) @ tlm
        elif op in ("Tj", "TJ"):
            s = bytes(a[0]) if op == "Tj" else b"".join(bytes(x) for x in a[0] if isinstance(x, pikepdf.String))
            fc, wd = int(font.FirstChar), [float(x) for x in font.Widths]
            w = sum(wd[c - fc] if 0 <= c - fc < len(wd) else 500 for c in s) / 1000 * fs
            out.append(("text", [i], _bbox([[0, 0], [w, 0.7 * fs]], tm @ ctm), s))
            tm = _m([1, 0, 0, 1, w, 0]) @ tm
        elif op == "Do":
            x = xo[str(a[0])]
            if x.Subtype == "/Form":
                b = [float(v) for v in x.BBox]
                bb = _bbox([b[:2], b[2:], [b[0], b[3]], [b[2], b[1]]], _m(x.get("/Matrix", [1, 0, 0, 1, 0, 0])) @ ctm)
            else:
                bb = _bbox([[0, 0], [1, 1], [0, 1], [1, 0]], ctm)
            out.append(("object", [i], bb, str(a[0])))
    return ops, out


def panel_of(b, kind, info):
    """panel an object belongs to, from its centre; the headings and the letters A-E are 'keep'"""
    x, y = (b[0] + b[2]) / 2, (b[1] + b[3]) / 2
    if kind == "text" and (info in (b"B", b"C", b"D", b"E") and (x < 30 or 335 < x < 425) and b[3] - b[1] > 6
                           or info in (b"Short reads QC comparison", b"FLIGHT-seq QC")):
        return "keep"
    if y > 649.5 and x >= 372: return "E"
    if y >= 670: return "D"
    if y > 349.2: return "C"
    if x > 325 and y > 30: return "B"
    return "A"


def stripped_page(pdf, panels):
    page = pdf.pages[0]
    ops, objs = walk(page)
    drop = set()
    for kind, idx, b, info in objs:
        if panel_of(b, kind, info) in panels:
            drop |= set(idx)
    keep = [o for i, o in enumerate(ops) if i not in drop]
    page.Contents = pdf.make_stream(pikepdf.unparse_content_stream(keep))
    used = {str(o.operands[0]) for o in keep if str(o.operator) == "Do"}
    for k in [k for k in page.Resources.XObject.keys() if k not in used]:
        del page.Resources.XObject[k]
    for k in ("/PieceInfo", "/Thumb"):       # Illustrator's private copy of the old artwork: would bring the old panels back
        if k in page: del page[k]
    pdf.remove_unreferenced_resources()
    return page


# =============================================================================
# 2. new panels
# =============================================================================
def box(fig, x, y, w, h):
    """axes at x, y (top-left corner), w, h in pt"""
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def kfmt(v, _=None): return f"{v / 1000:g}k" if v >= 1000 else f"{v:g}"
def ygrid(ax): ax.grid(axis="y", color=GRID, linewidth=0.5)
def thousands(ax): ax.yaxis.set_major_formatter(lambda v, _: f"{v:,.0f}")


def curves(ax, df, methods, ymax):
    """median per depth; a depth is drawn when >= 25% of the cells reach it, open symbol when < 50% do (flags from the CSV)"""
    for m in methods:
        d = df[(df.method == m) & df.drawn.astype(str).str.lower().eq("true")].sort_values("raw_reads_per_cell")
        ax.plot(d.raw_reads_per_cell, d["median"], color=COL[m], lw=1.1, zorder=2)
        for few, g in d.groupby(d.pct_of_qc_cells < 50):
            ax.plot(g.raw_reads_per_cell, g["median"], "o", ms=3.0, mew=0.8, mec=COL[m], mfc="white" if few else COL[m], zorder=3)
    d = df[df.drawn.astype(str).str.lower().eq("true") & df.method.isin(methods)]
    xmax = d.raw_reads_per_cell.max()
    ax.set_xscale("log"); ax.set_xlim(820, xmax * 1.25); ax.set_ylim(0, ymax)
    ax.set_xticks([t for t in ((1000, 5000, 20000, 100000) if xmax > 50000 else (1000, 2500, 5000, 10000, 20000)) if t <= xmax])
    ax.xaxis.set_major_formatter(kfmt); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel("Raw reads per cell"); ygrid(ax)


def violins(ax, df, col, methods, fmt="{:,.0f}", ymax=None):
    """violin = 0.5th to 99.5th percentile, box = quartiles and median, whiskers = 5th and 95th percentile"""
    tops = []
    for i, m in enumerate(methods):
        v = df.loc[df.method == m, col].to_numpy(float); c = COL[m]
        lo, hi = np.percentile(v, [0.5, 99.5]); tops.append(hi)
        for b in ax.violinplot([v[(v >= lo) & (v <= hi)]], positions=[i], widths=0.82, showextrema=False)["bodies"]:
            b.set_facecolor(c); b.set_alpha(0.32); b.set_edgecolor("none")
        ax.boxplot([v], positions=[i], widths=0.24, whis=(5, 95), showfliers=False, patch_artist=True,
                   boxprops=dict(facecolor="white", edgecolor=c, linewidth=0.9), whiskerprops=dict(color=c, linewidth=0.9),
                   capprops=dict(color=c, linewidth=0.9), medianprops=dict(color=INK, linewidth=1.1))
        ax.annotate(fmt.format(np.median(v)), (i, hi), xytext=(0, 1.5), textcoords="offset points", ha="center", va="bottom", fontsize=6.5)
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels([f"{m.replace('-seq', '')}\n{WEEK[m]}\n{int((df.method == m).sum()):,}" for m in methods], linespacing=1.05)
    ax.set_xlim(-0.6, len(methods) - 0.4); ax.set_ylim(0, ymax or 1.13 * max(tops)); ygrid(ax)


def panel_c(fig):
    rd = lambda n: pd.read_csv(f"{CFG['PI']}/{n}.csv")
    allm, three = [m for m, _, _ in METHODS], ["FLIGHT-seq", "10x v4", "10x v3.1"]
    fig.legend(handles=[Line2D([], [], color=c, marker="o", ms=3.2, lw=1.1, label=f"{m} ({w})") for m, w, c in METHODS]
               + [Line2D([], [], color=GREY, marker="o", ms=3.2, mfc="white", mew=0.8, lw=0, label="< 50% of cells reach this depth")],
               loc="upper left", bbox_to_anchor=(45 / W, 1 - 357 / H), ncols=5, handlelength=1.6, columnspacing=1.3, handletextpad=0.5, borderaxespad=0, borderpad=0)
    # row 1: genes per cell against raw reads (exonic reads), molecules detected
    y, h = 383, 92
    g = rd("SF1C_1_genes_vs_raw_reads"); g = g[g.counting == "Exonic reads"]
    ax = box(fig, 45, y, 300, h); curves(ax, g, allm, 1.07 * g.loc[g.drawn, "median"].max()); ax.set_title("Genes detected (exonic reads)"); thousands(ax)
    ax.set_xticks([1000, 2500, 5000, 10000, 20000, 50000, 100000, 250000]); ax.set_ylabel("Genes per cell (median)")
    ax = box(fig, 402, y, 180, h); violins(ax, rd("SF1C_3a_umis_per_cell"), "umis_exonintron", three, ymax=4900); ax.set_title("Molecules detected")
    ax.set_ylabel("UMIs per cell at\n5,000 raw reads"); ax.set_yticks([0, 2000, 4000]); thousands(ax)
    # row 2: coverage along transcripts
    # each transcript is scaled to its own mean, so the profile of all transcripts < 5 kb is the mean of the length classes weighted by their transcript numbers
    c = pd.read_csv(f"{CFG['PI']}/SF1C_6_coverage_by_transcript_length.csv")
    c = c[c.transcript_length.isin(CFG["COVERAGE_CLASSES"])]; assert c.transcript_length.nunique() == len(CFG["COVERAGE_CLASSES"])
    n = int(c.drop_duplicates("transcript_length").transcripts.sum())
    p = (c.relative_coverage * c.transcripts).groupby([c.series, c.position_pct]).sum() / n
    ax = box(fig, 45, 534, 537, 78)
    for m, w, colour in METHODS:
        s = p[f"{m} ({w})"]; assert len(s) == 100
        ax.plot(s.index, s, color=colour, lw=1.3)
    ax.axhline(1, color="#888881", lw=0.5, ls=(0, (2, 2)), zorder=1); ygrid(ax); ax.set_xlim(0, 100); ax.set_ylim(0, 1.06 * p.max())
    ax.set_xticks([0, 25, 50, 75, 100]); ax.set_xticklabels(["5′", "25%", "50%", "75%", "3′"]); ax.set_xlabel("Position along the transcript")
    ax.set_title(f"Read coverage, transcripts shorter than 5 kb (n = {n:,})"); ax.set_ylabel("Relative coverage")


def panel_d(fig):
    f = pd.read_csv(f"{CFG['PI']}/SF1C_4_read_fate.csv")
    ax = box(fig, 92, 715, 268, 76)
    for i, (m, w, _) in enumerate(METHODS):
        left = 0
        for label, colour, ink in FATE:
            v = f.loc[(f.method == m) & (f.category == label), "pct_of_raw_reads"].item()
            ax.barh(i, v, left=left, height=0.62, color=colour, edgecolor="white", linewidth=0.6)
            if v >= 5: ax.text(left + v / 2, i, f"{v:.0f}%", ha="center", va="center_baseline", fontsize=6.5, color=ink)
            left += v
        assert abs(left - 100) < 0.1
    ax.set_yticks(range(len(METHODS))); ax.set_yticklabels([f"{m} ({w})" for m, w, _ in METHODS], fontsize=7); ax.invert_yaxis()
    ax.set_xlim(0, 100); ax.set_xlabel("Raw reads (%), cells cut to 5,000 reads"); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    fig.legend(handles=[Patch(facecolor=c, label=l) for l, c, _ in FATE], loc="upper left", bbox_to_anchor=(92 / W, 1 - 686 / H), ncols=3,
               handlelength=1, handleheight=0.9, columnspacing=1.4, handletextpad=0.5, borderaxespad=0, borderpad=0)


MARK = {"v1": "o", "v2": "D"}                                  # Kinnex kit: original = circle, November 2026 kit = diamond
LEN = ["<1 kb", "1-2 kb", "2-3 kb", "3-4 kb", "4-5 kb", "5-7 kb", ">7 kb"]


def jitter(n, seed=1, w=0.2):
    """evenly spread, shuffled x offsets, so that points of one platform do not sit on each other"""
    return np.random.default_rng(seed).permutation(np.linspace(-w, w, n)) if n > 1 else np.zeros(n)


def panel_b(fig):
    d = pd.read_csv(f"{CFG['LR']}/per_sample.csv")
    for x, col, t, yl in ((376, "genes_at_3000", "Genes, matched depth", "Genes per cell\n(at 3,000 UMIs)"),
                          (503, "isoforms_at_3000", "Isoforms, matched depth", "Isoforms per cell\n(at 3,000 UMIs)")):
        ax = box(fig, x, 49, 82, 88)
        for k, p in enumerate(PLAT):
            g = d[d.platform == p].sort_values(col).reset_index(drop=True); xs = k + jitter(len(g), 3)
            for kit, mk in MARK.items():
                m = (g.kinnex == kit).to_numpy()
                ax.scatter(xs[m], g[col][m], s=19 if mk == "o" else 15, marker=mk, color=PLAT[p], edgecolor="white", linewidth=0.5, zorder=3)
            r = g["sample"].isin(CFG["HIGHLIGHT"]).to_numpy()
            ax.scatter(xs[r], g[col][r], s=44, facecolor="none", edgecolor=INK, linewidth=0.7, zorder=4)
            ax.hlines(g[col].median(), k - 0.32, k + 0.32, color=INK, lw=1.0, zorder=2)
        ax.set_xticks([0, 1]); ax.set_xticklabels([f"{n}\nn = {(d.platform == p).sum()}" for p, n in (("FLIGHT-seq", "FLIGHT"), ("10x", "10x"))])
        ax.set_xlim(-0.6, 1.6); ax.margins(y=0.08); ax.set_title(t); ax.set_ylabel(yl); ygrid(ax); thousands(ax)
    fig.legend(handles=[Line2D([], [], color=GREY, marker=m, ms=3.6 if m == "o" else 3.1, lw=0, label=l) for m, l in (("o", "original Kinnex kit"), ("D", "Kinnex v2 (Nov 2026)"))],
               loc="upper left", bbox_to_anchor=(376 / W, 1 - 26 / H), ncols=2, handletextpad=0.1, columnspacing=1.2, borderaxespad=0, borderpad=0)
    kit = d.set_index("sample").kinnex
    for x, f, col, t, yl in ((376, "assignment_by_length", "share_exact", "Exact-chain assignment", "Reads assigned by exact\nsplice chain (fraction)"),
                             (503, "detection_by_length", "detected_exact", "Full-length detection", "Isoforms with ≥ 10 exact-\nchain UMIs (matched depth)")):
        ax = box(fig, x, 193, 82, 112); a = pd.read_csv(f"{CFG['LR']}/{f}.csv")
        for p in PLAT:
            for s, g in a[a.platform == p].groupby("sample"):
                y = g.set_index("bin")[col].reindex(LEN)
                ax.plot(range(7), y, color=PLAT[p], lw=1.3 if p == "10x" else 0.7, alpha=1 if p == "10x" else 0.65, marker=MARK[kit[s]], ms=2.2 if kit[s] == "v1" else 1.9, mew=0,
                        zorder=3 if p == "10x" else 2)
        ax.set_xticks(range(7)); ax.set_xticklabels([b.replace(" kb", "").replace("-", "–") for b in LEN]); ax.set_xlabel("Transcript length (kb)")
        ax.tick_params(axis="x", labelsize=6.5); ax.set_ylim(0, (0.92 if col == "share_exact" else 1.06 * a[col].max())); ax.set_title(t); ax.set_ylabel(yl); ygrid(ax)
        if col == "share_exact":
            ax.text(0.98, 0.9, "FLIGHT-seq", color=PLAT["FLIGHT-seq"], transform=ax.transAxes, ha="right"); ax.text(0.04, 0.05, "10x–PacBio", color=PLAT["10x"], transform=ax.transAxes)
        else: thousands(ax)


def panel_e(fig):
    d = pd.read_csv(f"{CFG['LR']}/per_sample.csv")
    ax = box(fig, 440, 668, 132, 122)
    for k, p in enumerate(PLAT):
        g = d[d.platform == p].sort_values("isoforms_at_3000").reset_index(drop=True); xs = 2 * k + jitter(len(g), 5, 0.17)
        for x, r in zip(xs, g.itertuples()):
            ax.plot([x, x + 1], [r.isoforms_at_3000, r.isoforms_exact_at_3000], color=PLAT[p], lw=0.7, alpha=0.5, zorder=1)
        for kit, mk in MARK.items():
            m = (g.kinnex == kit).to_numpy(); sz = 17 if mk == "o" else 13
            ax.scatter(xs[m], g.isoforms_at_3000[m], s=sz, marker=mk, facecolor="white", edgecolor=PLAT[p], linewidth=0.9, zorder=3)
            ax.scatter(xs[m] + 1, g.isoforms_exact_at_3000[m], s=sz, marker=mk, color=PLAT[p], edgecolor="white", linewidth=0.5, zorder=3)
    ax.set_xticks(range(4)); ax.set_xticklabels(["all\nUMIs", "splice-\nchain"] * 2); ax.set_xlim(-0.45, 3.45); ygrid(ax); thousands(ax)
    ax.set_ylabel("Median isoforms per cell\n(at 3,000 UMIs)"); ax.set_title("Isoforms per cell")
    for x, p, n in ((0.5, "FLIGHT-seq", "FLIGHT-seq"), (2.5, "10x", "10x–PacBio")):
        ax.annotate(f"{n} ({(d.platform == p).sum()})", (x, 0), xycoords=("data", "axes fraction"), xytext=(0, -24), textcoords="offset points", ha="center", va="top", color=PLAT[p], fontsize=7)


def build():
    fig = plt.figure(figsize=(W / 72, H / 72))
    panel_c(fig); panel_d(fig)
    if CFG["UPDATE_BE"]:
        panel_b(fig); panel_e(fig)
    return fig


def assemble(fig, out):
    tmp = out[:-4] + ".overlay.pdf"
    fig.savefig(tmp, bbox_inches=None)
    with pikepdf.open(CFG["ORIG"]) as pdf, pikepdf.open(tmp) as ov:
        page = stripped_page(pdf, {"C", "D"} | ({"B", "E"} if CFG["UPDATE_BE"] else set()))
        page.add_overlay(ov.pages[0])
        pdf.save(out)
    os.remove(tmp)


if __name__ == "__main__":
    f = build(); assemble(f, CFG["OUT"]); print("wrote", CFG["OUT"])
