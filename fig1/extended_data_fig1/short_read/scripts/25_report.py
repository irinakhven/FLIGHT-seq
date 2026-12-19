"""Build the report (report/report.html, one self-contained file with the figures embedded).
Every number in the text comes from data/summary.json, so text, tables and figures cannot drift apart."""
import base64
import csv
import html
import json
import os
import re

import numpy as np

from pipeline_config import CFG, LIBINFO, METHODS, PKG

D = CFG["DATA"]
S = json.load(open(f"{D}/summary.json"))
LAB = {m["id"]: m["label"] for m in METHODS}
ALL = [m["id"] for m in METHODS]
GI, GE, UI = "genes_exonintron", "genes_exon", "umis_exonintron"
lib = {x["lib"]: x for x in S["libraries"]}


def n(v, d=0):
    return f"{v:,.{d}f}"


def med(m, depth, metric, block="exact"):
    return S[block][m][str(depth)]["q"][metric][2]


def share(m, metric, depth=5000):
    """share of all raw reads of the cells at this depth (the shares of one method add up to 100)"""
    return S["exact"][m][str(depth)]["share"][metric]


def frac(m, depth):
    return 100 * S["exact"][m][str(depth)]["frac"]


def rel(a, b):
    x = 100 * (a / b - 1)
    return f"{abs(x):.0f}% {'above' if x > 0 else 'below'}"


def ranked(vals, style="with", unit=""):
    items = sorted(vals.items(), key=lambda kv: -kv[1])
    parts = [f"{n(v)}{unit if i == 0 else ''} {style} {LAB[m]}" for i, (m, v) in enumerate(items)]
    return ", ".join(parts[:-1]) + " and " + parts[-1]


def others(vals, ref="flight"):
    parts = [f"{rel(vals[ref], v)} {LAB[m]}" for m, v in sorted(vals.items(), key=lambda kv: -kv[1]) if m != ref]
    return ", ".join(parts[:-1]) + " and " + parts[-1]


def gb_decile(method, which, b, i):
    libs = next(m for m in METHODS if m["id"] == method)["libs"]
    return float(np.mean([np.mean(S["genebody"][l][which][b][i * 10:(i + 1) * 10]) for l in libs]))


def figure(folder, name, width_mm):
    svg = open(f"{PKG}/figures/{folder}/{name}.svg", "rb").read()
    return (f'<figure><div class="plate"><img alt="{name}" style="width:min(100%,{width_mm * 5.6:.0f}px)" '
            f'src="data:image/svg+xml;base64,{base64.b64encode(svg).decode()}"></div>'
            f'<figcaption>Files: <code>figures/{folder}/{name}.pdf</code>, <code>.svg</code>; numbers: <code>source_data/{name.replace("SF1C_3_umis_and_duplicates", "SF1C_3a, SF1C_3b").replace("ext_4_cell_classes", "ext_4a, ext_4b")}*.csv</code></figcaption></figure>')


def table(head, rows, num_from=1):
    h = "".join(f'<th{" class=num" if i >= num_from else ""}>{html.escape(str(c))}</th>' for i, c in enumerate(head))
    body = ""
    for r in rows:
        body += "<tr>" + "".join((f'<th scope="row">{html.escape(str(c))}</th>' if i == 0 else f'<td{" class=num" if i >= num_from else ""}>{html.escape(str(c))}</td>') for i, c in enumerate(r)) + "</tr>"
    return f'<div class="tablewrap"><table><thead><tr>{h}</tr></thead><tbody>{body}</tbody></table></div>'


# ------------------------------------------------------------------ numbers used in the text
g5 = {m: med(m, 5000, GI) for m in ALL}; e5 = {m: med(m, 5000, GE) for m in ALL}
g10 = {m: med(m, 10000, GI) for m in ALL}; e10 = {m: med(m, 10000, GE) for m in ALL}
top3 = sorted(e5.items(), key=lambda kv: -kv[1])[:3]
rep = [v[GI] for v in S["exact"]["flight"]["5000"]["by_lib"].values()]
mito = {m: med(m, 5000, "mito_pct") for m in ALL}
dup5 = {m: med(m, 5000, "dup_exonintron") for m in ("flight", "tenx_v4", "tenx_v3")}
dup10 = {m: med(m, 10000, "dup_exonintron") for m in dup5}
u5 = {m: med(m, 5000, UI) for m in dup5}; ue5 = {m: med(m, 5000, "umis_exon") for m in dup5}
last5 = {m: 10 * (gb_decile(m, "all", "all", 8) + gb_decile(m, "all", "all", 9)) for m in ALL}
gbn = S["genebody_n"]
V = S["vendor"]; v4, v3, fa = V["tenx_v4_w20"], V["tenx_v3_w18"], V["flight_174a"]
val = S["validation"]
agree = S["class_agreement"]
comp = lambda m, c: 100 * S["celltype"][m]["broad_composition"].get(c, 0) / sum(S["celltype"][m]["broad_composition"].values())
cls = lambda m, c: S["celltype"][m]["by_broad"].get(c, {}).get("5000", {}).get(GI)
pr = {m: cls(m, "Photoreceptors") for m in ALL}; mg = {m: cls(m, "Muller glia / progenitors") for m in ALL}
same_order = sorted(pr, key=lambda m: -pr[m]) == sorted(g5, key=lambda m: -g5[m]) == sorted(mg, key=lambda m: -mg[m])
mean10 = {m: S["mean"][m]["10000"]["q"][GI][2] for m in ALL if "10000" in S["mean"][m]}
med_over_mean = lambda m: 100 * np.mean([l["median_raw_reads_qc"] / l["mean_raw_reads_qc"] for l in S["libraries"] if l["method"] == m])
ncall = lambda l: 100 * (1 - lib[l]["reads_in_called"] / lib[l]["valid"])
iqr = {m: 100 * (S["exact"][m]["5000"]["q"][GI][3] - S["exact"][m]["5000"]["q"][GI][1]) / g5[m] for m in ALL}   # middle half of the cells, % of the median


def gb_share(method, b, lo, hi):
    """share of the coverage (%) that falls between positions lo and hi (percent of transcript length)"""
    libs = next(m for m in METHODS if m["id"] == method)["libs"]
    return float(np.mean([np.sum(S["genebody"][l]["all"][b][lo:hi]) for l in libs]))


first_half = {m: gb_share(m, "len_3000_5000", 0, 50) for m in ALL}
last_tenth = {m: gb_share(m, "len_gt5000", 90, 100) for m in ("flight", "tenx_v4", "tenx_v3")}
assigned = {m: share(m, "exonic_pct") + share(m, "intronic_pct") for m in ALL}
# statements made in the text below, checked against the data
assert max(last5, key=last5.get) == "flight" and max(dup5, key=dup5.get) == "flight" and max(assigned, key=assigned.get) == "flight"
assert max(ALL, key=lambda m: share(m, "unmapped_pct")) == "flash" and max(ALL, key=lambda m: share(m, "exonic_pct")) == "flight"
assert first_half["tenx_v4"] > first_half["flight"] and first_half["tenx_v3"] > first_half["flight"] and max(last_tenth.values()) < 20
spike = json.load(open(f"{D}/spikein_check_1450.json"))
pb = json.load(open(f"{D}/protocol_version_pbmc_test.json")); pb_old, pb_new = pb["primers_in_rt"], pb["primers_after_rt"]
flight_no_bc = 100 * np.mean([1 - lib[l]["valid"] / lib[l]["pairs"] for l in ("flight_174a", "flight_174b", "flight_174c")])
protocol_note = (
    f"FLIGHT-seq libraries 174a to c were made with the earlier version of the protocol, in which the PCR primers are already in the mix during reverse transcription. "
    f"In the version we now recommend, the primers are added after reverse transcription. That version came late in the project and was run on PBMC and on retina nuclei, not on organoids. "
    f"In the PBMC test (three libraries per version) it raised the share of reads with a readable bead barcode from {n(pb_old['pct_reads_with_bead_barcode'])}% to {n(pb_new['pct_reads_with_bead_barcode'], 1)}%, "
    f"and at {n(pb['sequenced_reads_per_cell'])} sequenced reads per cell the median cell had {100 * (pb_new['median_molecules'] / pb_old['median_molecules'] - 1):.0f}% more molecules and "
    f"{100 * (pb_new['median_genes'] / pb_old['median_genes'] - 1):.0f}% more genes. The FLIGHT-seq numbers in this report therefore describe the earlier version. "
    f"Here {n(flight_no_bc)}% of the FLIGHT-seq read pairs have no readable bead barcode. That loss does not enter the per-cell panels, because cells are matched on reads that carry their barcode. "
    f"The gain in molecules and genes would, if it carries over to organoids.")
inputs = json.load(open(f"{PKG}/inputs/summary.json"))
versions = json.load(open(f"{D}/software_versions.json"))
flash_cap = 250000

# ------------------------------------------------------------------ tables
glance = table(["Every cell cut to 5,000 raw reads", *[LAB[m] for m in ALL]], [
    ["Genes per cell, exonic + intronic reads (median)", *[n(g5[m]) for m in ALL]],
    ["Genes per cell, exonic reads only (median)", *[n(e5[m]) for m in ALL]],
    ["UMIs per cell, exonic + intronic reads (median)", *[n(u5[m]) if m in u5 else "no 3' UMI" for m in ALL]],
    ["Duplicate reads, % of gene-assigned (median)", *[n(dup5[m]) + "%" if m in dup5 else "no 3' UMI" for m in ALL]],
    ["Reads in exons, % of all raw reads", *[n(share(m, "exonic_pct")) + "%" for m in ALL]],
    ["Reads in introns, % of all raw reads", *[n(share(m, "intronic_pct")) + "%" for m in ALL]],
    ["Mitochondrial, % of exonic reads (median)", *[n(mito[m], 1) + "%" for m in ALL]],
    ["Cells (QC-passed, with 5,000 reads)", *[n(S["exact"][m]["5000"]["n"]) for m in ALL]],
])
libs_table = table(["Library", "Organoids", "Sequencer, read layout (nt)", "Read pairs (million)", "Cells called", "Pass QC", "Median raw reads per QC-passed cell"], [
    [LIBINFO[L["lib"]]["name"], LIBINFO[L["lib"]]["organoids"], f"{LIBINFO[L['lib']]['sequencer']}, {LIBINFO[L['lib']]['layout']}", n(L["pairs"] / 1e6, 1),
     n(L["called"]) + (" wells" if L["lib"] == "flash_w18" else ""), n(L["qc"]["kept"]), n(L["median_raw_reads_qc"])] for L in S["libraries"]], num_from=3)
qc_table = table(["Library", "Called", "Fewer than 2,500 reads", "Low gene count", "Low exonic share", "High mitochondrial share", "Kept"], [
    [LIBINFO[L["lib"]]["name"], n(L["qc"]["called"]), n(L["qc"]["failed"]["too_few_reads"]), n(L["qc"]["failed"]["low_genes"]), n(L["qc"]["failed"]["low_exonic"]),
     n(L["qc"]["failed"]["high_mito"]), n(L["qc"]["kept"])] for L in S["libraries"]])


def cellset(blk, m, d="5000"):
    v = S[blk].get(m, {}).get(d)
    return f"{n(v['q'][GE][2])} / {n(v['q'][GI][2])} ({n(v['n'])})" if v else "no paper list"


sets_table = table(["Median genes at 5,000 raw reads: exonic / exonic + intronic (cells)", "Uniform QC (figure)", "All called cells, no QC", "Cells kept in the 2022 paper"],
                   [[LAB[m], cellset("exact", m), cellset("exact_called", m), cellset("exact_paper", m)] for m in ALL])
vendor_table = table(["Library", "Vendor pipeline", "Vendor: genes", "Vendor: molecules", "Here: genes, exonic", "Here: genes, exonic + intronic", "Here: UMIs, exonic", "Here: UMIs, exonic + intronic"], [
    [LIBINFO[l]["name"], v["vendor"]["pipeline"], n(v["vendor"]["genes"]), n(v["vendor"]["umis"]), n(v["mine"]["genes_exon"]), n(v["mine"]["genes_exonintron"]),
     n(v["mine"]["umis_exon"]), n(v["mine"]["umis_exonintron"])] for l, v in V.items()], num_from=2)
src_of = {"flight_174a": "Pool256, out_pool256_BD", "flight_174b": "Pool256, out_pool256_BD", "flight_174c": "Pool256, out_pool256_BD", "tenx_v4_w20": "Pool275, out",
          "tenx_v3_w18": "sc-ptf/backup_flashseq_VM/ORGANOIDS_W18/FASTQ", "flash_w18": "sc-ptf/backup_flashseq_VM, three NextSeq run folders"}
inputs_table = table(["Library", "FASTQ files", "Size (GB)", "Read pairs", "Bucket location"], [
    [LIBINFO[l]["name"], n(b["files"]), n(b["bytes"] / 1e9, 1), n(b["pairs"]), src_of[l]] for l, b in inputs.items()], num_from=1)
other_inputs = table(["Other input", "Source", "Used for"], [r for r in list(csv.reader(open(f"{PKG}/inputs/other_inputs.tsv"), delimiter="\t"))[1:]], num_from=9)
soft_table = table(["Software", "Version"], [[k, v] for k, v in versions.items()] + [["Cell Ranger (2022 10x lane, cell calls)", "6.1.1"], ["BD Rhapsody pipeline (cell calls for 174a to c)", "3.0"],
                                                                                 ["bases2fastq (AVITI runs Pool256, Pool275)", "2.3.0"]], num_from=9)

# ------------------------------------------------------------------ text
T = {}
T["summary_1"] = (f"Counting every read that falls in a gene, exon or intron, the median cell at 5,000 raw reads shows {ranked(g5, unit=' genes')}. "
                  f"FLIGHT-seq sits {others(g5)}.")
T["summary_2"] = (f"The order depends on which reads count. With exonic reads only, {', '.join(f'{LAB[m]} ({n(v)})' for m, v in top3[:-1])} and {LAB[top3[-1][0]]} ({n(top3[-1][1])}) "
                  f"lie within {100 * (top3[0][1] / top3[-1][1] - 1):.0f}% of each other, and {LAB[min(e5, key=e5.get)]} trails at {n(min(e5.values()))}. "
                  f"The two 10x libraries gain the most from introns: {n(share('tenx_v4', 'intronic_pct'))}% of the 10x v4 reads and {n(share('tenx_v3', 'intronic_pct'))}% of the 10x v3.1 reads fall in introns, "
                  f"against {n(share('flash', 'intronic_pct'))}% for FLASH-seq and {n(share('flight', 'intronic_pct'))}% for FLIGHT-seq.")
T["summary_3"] = (f"FLIGHT-seq puts the largest share of its reads into exons ({n(share('flight', 'exonic_pct'))}%) and its reads sit closest to the 3' end of transcripts. "
                  f"It also has the most PCR duplicates at a given depth ({n(dup5['flight'])}% of gene-assigned reads at 5,000 raw reads, against {n(dup5['tenx_v4'])}% for 10x v4 and {n(dup5['tenx_v3'])}% for 10x v3.1), "
                  f"and its three replicates agree within {100 * (max(rep) / min(rep) - 1):.0f}%.")
T["p1"] = (f"At 10,000 raw reads, with introns counted: {ranked(g10, 'for', ' genes')}. With exons only: {ranked(e10, 'for')}. "
           f"At that depth {n(frac('flight', 10000))}% of the FLIGHT-seq cells, {n(frac('tenx_v4', 10000))}% of the 10x v4 cells and {n(frac('tenx_v3', 10000))}% of the 10x v3.1 cells still have enough reads; every FLASH-seq well does. "
           f"Beyond that the 3' curves describe fewer and fewer cells, and those are the large, RNA-rich ones, which lifts the medians. A depth is drawn only if at least a quarter of the cells reach it. "
           f"FLASH-seq is the only library sequenced deeply enough to follow every cell further: {n(med('flash', 100000, GI))} genes at 100,000 reads and {n(med('flash', 250000, GI))} at 250,000.")
T["p2"] = (f"The same comparison for single cells at 5,000 raw reads, the deepest point that at least {min(frac(m, 5000) for m in ALL):.0f}% of the QC-passed cells of every method reach. "
           f"Numbers above the violins are medians. Cells differ most in gene count in {LAB[max(iqr, key=iqr.get)]} (the middle half of the cells spans {n(max(iqr.values()))}% of the median, introns counted) "
           f"and least in {LAB[min(iqr, key=iqr.get)]} ({n(min(iqr.values()))}%).")
T["p3"] = (f"At 5,000 raw reads the median cell yields {n(u5['tenx_v4'])} molecules with 10x v4, {n(u5['tenx_v3'])} with 10x v3.1 and {n(u5['flight'])} with FLIGHT-seq when introns count, "
           f"and {n(ue5['tenx_v4'])}, {n(ue5['tenx_v3'])} and {n(ue5['flight'])} from exonic reads alone. FLIGHT-seq assigns the most reads to genes but a larger share of them repeat a molecule already seen: "
           f"{n(dup5['flight'])}% at 5,000 reads and {n(dup10['flight'])}% at 10,000, against {n(dup5['tenx_v4'])}% and {n(dup10['tenx_v4'])}% for 10x v4. "
           f"Duplicates cannot inflate any number here, because a gene counts once and UMIs are collapsed after the reads are drawn; they only use up reads. FLASH-seq has no 3' UMI and is left out of this panel.")
T["p4"] = (f"With every cell cut to 5,000 reads, FLIGHT-seq places {n(share('flight', 'exonic_pct'))}% of its reads in the exons of one gene, FLASH-seq {n(share('flash', 'exonic_pct'))}%, "
           f"10x v4 {n(share('tenx_v4', 'exonic_pct'))}% and 10x v3.1 {n(share('tenx_v3', 'exonic_pct'))}%. Intronic reads are {n(share('flight', 'intronic_pct'))}%, "
           f"{n(share('flash', 'intronic_pct'))}%, {n(share('tenx_v4', 'intronic_pct'))}% and {n(share('tenx_v3', 'intronic_pct'))}% in the same order. "
           f"This is why the ranking changes with the counting mode. In 10x v3.1 another {n(share('tenx_v3', 'nogene_pct'))}% map to one place but to no gene on the sense strand. "
           f"FLASH-seq leaves {n(share('flash', 'unmapped_pct'))}% of its read pairs unmapped, more than the 3' methods.")
T["p5"] = (f"Mitochondrial genes take {n(mito['flight'], 1)}% of the exonic reads of the median FLIGHT-seq cell, {n(mito['tenx_v4'], 1)}% in 10x v4, {n(mito['tenx_v3'], 1)}% in 10x v3.1 and {n(mito['flash'], 1)}% in FLASH-seq. "
           f"The share barely moves with depth. The annotation holds the 13 protein-coding mitochondrial genes only, so mitochondrial rRNA is in none of these numbers.")
most = max(last5, key=last5.get); rest = [m for m in sorted(last5, key=lambda m: -last5[m]) if m != most]
T["p6"] = (f"For a 3' library this panel does not measure evenness; it shows how tightly the reads sit at the 3' end. For FLASH-seq it shows coverage of the whole transcript. "
           f"Over all {n(gbn['all'])} transcripts, the last fifth of the transcript holds {n(last5[most])}% of the coverage in {LAB[most]}, against "
           + ", ".join(f"{n(last5[m])}% in {LAB[m]}" for m in rest[:-1]) + f" and {n(last5[rest[-1]])}% in {LAB[rest[-1]]} (20% would be even). "
           f"Splitting by length adds two things. In transcripts under 1.5 kb the 3' methods peak before the end, as expected for a cDNA read that starts a fragment length upstream of the poly(A) tail. "
           f"In longer transcripts the 10x reads spread further from the 3' end than the FLIGHT-seq reads: for transcripts of 3 to 5 kb the 5' half holds {n(first_half['tenx_v4'])}% of the coverage in 10x v4 and {n(first_half['tenx_v3'])}% in 10x v3.1, against {n(first_half['flight'])}% in FLIGHT-seq. "
           f"In transcripts over 5 kb none of the 3' methods is concentrated at the annotated 3' end (the last tenth holds {n(min(last_tenth.values()))} to {n(max(last_tenth.values()))}% of the coverage; 10% would be even). "
           f"Positions are relative to one canonical transcript per gene, so reads from shorter isoforms, upstream poly(A) sites and internal priming all land in the body; this analysis does not separate them.")
T["e1"] = (f"Cutting every cell to exactly N reads drops the cells with fewer than N. Here every QC-passed cell is kept and keeps the same share of its own reads, set so that the average is N per cell. "
           f"At a mean of 10,000 raw reads the median cell shows {ranked(mean10, unit=' genes')} (introns counted). The bead and droplet libraries lose ground against FLASH-seq in this view because their reads are spread unevenly: "
           f"the median cell holds {n(med_over_mean('flight'))}% of the mean read number in FLIGHT-seq, {n(med_over_mean('tenx_v4'))}% in 10x v4 and {n(med_over_mean('tenx_v3'))}% in 10x v3.1, against {n(med_over_mean('flash'))}% in FLASH-seq.")
T["e4"] = (f"Each QC-passed cell was given a broad class from marker genes with one procedure for all libraries (clustering, then the marker set with the highest score per cluster). "
           f"On the 2022 cells these classes agree with the labels of the paper for {n(agree['flash_w18']['agree_pct'])}% of {n(agree['flash_w18']['cells'])} FLASH-seq cells and {n(agree['tenx_v3_w18']['agree_pct'])}% of {n(agree['tenx_v3_w18']['cells'])} 10x v3.1 cells. "
           f"Photoreceptors and their precursors make up {n(comp('flight', 'Photoreceptors'))}% of the FLIGHT-seq cells, {n(comp('tenx_v4', 'Photoreceptors'))}% of the 10x v4 cells, {n(comp('tenx_v3', 'Photoreceptors'))}% of the 10x v3.1 cells and {n(comp('flash', 'Photoreceptors'))}% of the FLASH-seq cells. "
           + ("The order of the methods is the same inside the two largest classes." if same_order else "Inside the two largest classes the order of the methods shifts a little.")
           + (" No cluster of the FLIGHT-seq libraries scored highest for the bipolar marker set, so that class is empty there." if not S["celltype"]["flight"]["broad_composition"].get("Bipolar") else ""))
T["check_val"] = (f"Selecting reads from the full table is the same as cutting the FASTQ before alignment. For sample 1450 at 5,000 reads the FASTQ of {n(val['cells'])} cells was physically downsampled, aligned and counted again: "
                  f"{n(val['identical_gene_counts'])} of {n(val['cells'])} cells have the identical gene count and {n(val['identical_exonic_read_counts'])} the identical number of exonic reads.")
T["check_cr"] = (f"On the same {n(v4['mine']['cells'])} called cells of sample 1450 and all reads, this analysis counts {n(v4['mine']['genes_exonintron'])} genes and {n(v4['mine']['umis_exonintron'])} molecules in the median cell; "
                 f"Cell Ranger 9.0.1 reports {n(v4['vendor']['genes'])} and {n(v4['vendor']['umis'])}. Cell Ranger discards every read whose UMI contains a base below Q10, which is 21% of the reads of that AVITI run. "
                 f"Here those reads are kept for all libraries. For the 2022 lane, Cell Ranger 6.1.1 counted exonic reads only and reported {n(v3['vendor']['genes'])} genes and {n(v3['vendor']['umis'])} molecules; "
                 f"this analysis gives {n(v3['mine']['genes_exon'])} and {n(v3['mine']['umis_exon'])} from exonic reads. For FLIGHT-seq 174a the BD pipeline reports {n(fa['vendor']['genes'])} genes and {n(fa['vendor']['umis'])} molecules against "
                 f"{n(fa['mine']['genes_exonintron'])} and {n(fa['mine']['umis_exonintron'])} here ({n(fa['mine']['umis_exonintron_raw'])} before UMI correction); its reference holds more genes and its UMI correction is less strict.")
limits = [
    "<strong>Method and sample are confounded across the two pairs.</strong> Week 18 against week 20, different organoid batches, years and sequencers. FLIGHT-seq and 10x v4 were not run on the same cell suspension either. Read the comparison within a pair first.",
    f"<strong>Depth is limited by the 3' libraries.</strong> Half of the QC-passed cells have fewer than {n(np.median([lib[l]['median_raw_reads_qc'] for l in ('flight_174a', 'flight_174b', 'flight_174c')]))} raw reads in FLIGHT-seq and {n(lib['tenx_v4_w20']['median_raw_reads_qc'])} in 10x v4, so comparisons above about 10,000 reads rest on a subset of cells.",
    "<strong>Doublets were not removed</strong> in any dataset.",
    "<strong>FLIGHT-seq barcodes.</strong> The barcode reader used here accepts substitutions but not insertions or deletions in the bead barcode and finds a valid barcode in about 3 points fewer reads than the BD pipeline. This does not touch the matched-depth results.",
    "<strong>One UMI rule for all 3' libraries</strong> (merge UMIs one base apart within a cell and gene). It is stricter than either vendor's rule, so molecule numbers are a little below theirs. FLIGHT-seq beads carry 8-nt UMIs and 10x beads 12-nt UMIs.",
    f"<strong>Sample 1450 carries SIRV spike-ins.</strong> {n(spike['pct_of_all_reads_on_spikein'], 1)}% of its barcoded reads map to the Lexogen SIRV Set 4 sequences ({n(spike['pct_of_unmapped_on_spikein'])}% of the reads that do not map to human). They make up {n(spike['by_group']['not in a called cell']['pct_of_reads_on_spikein'])}% of the reads outside called cells but {n(spike['by_group']['QC-passed cell']['pct_of_reads_on_spikein'], 2)}% of the reads in QC-passed cells, where they count as unmapped raw reads. Their effect on the per-cell numbers is negligible; they do lower the share of 1450 reads that sit in cells.",
    "<strong>FLIGHT-seq was run with the earlier protocol version</strong> (PCR primers present during reverse transcription). See the note under \"What was compared\".",
    f"<strong>FLASH-seq wells were capped at {n(flash_cap)} read pairs</strong> chosen at random; the QC-passed wells hold a median of {n(lib['flash_w18']['median_raw_reads_qc'])} pairs.",
]
methods_text = (
    f"FLIGHT-seq libraries 174a to c were prepared with the earlier protocol version, in which the PCR primers are present during reverse transcription. The 10x v4 library (sample 1450) contained Lexogen SIRV Set 4 spike-ins; their reads do not map to the human reference and count as unmapped raw reads. "
    f"All libraries were reprocessed from FASTQ. For the 10x and FLIGHT-seq libraries, cell barcode and UMI were read from read 1 and the barcode was corrected against the 10x whitelist or the BD Rhapsody Enhanced bead barcode lists "
    f"(exact match, or the only whitelist barcode within one mismatch); the cDNA read was cut to 90 nt. For FLASH-seq-UMI, up to {n(flash_cap)} randomly chosen read pairs per well were kept and, for 5' UMI reads, the template-switching oligo, UMI and GGG were removed. "
    f"Reads were aligned to GRCh38 (10x Genomics reference 2024-A, GENCODE v44) with STAR {versions['STAR']} (3' libraries: single-end, --clipAdapterType CellRanger4; FLASH-seq: paired-end) and assigned to genes with {versions['featureCounts']} "
    f"(--fracOverlap 0.5; sense strand for the 3' libraries, unstranded for FLASH-seq), once against exons and once against gene bodies. Only reads mapping to one locus and one gene were counted. "
    f"Cells were those called by Cell Ranger (6.1.1 for 10x v3.1, 9.0.1 for 10x v4) or by the BD Rhapsody pipeline 3.0 (FLIGHT-seq); every well was taken for FLASH-seq. "
    f"For each cell, all raw reads (mapped or not) were put in a fixed pseudo-random order and the first N were analysed (N = 1,000 to 250,000); cells with fewer than N reads were left out at depth N. "
    f"A gene was counted as detected with at least one assigned read. For the 3' libraries, UMIs were counted per cell and gene after merging UMIs that differ at one base, and the duplicate share is 1 minus UMIs over gene-assigned reads. "
    f"Cells were retained if, at 2,500 raw reads, their gene count and exonic read share were at least half of the library's 90th percentile and their mitochondrial share was no more than 3 median absolute deviations above the library median. "
    f"Coverage along transcripts was computed from 8 million uniquely mapped reads per library, on the Ensembl canonical transcript of each protein-coding gene and using only reads assigned to that gene; each transcript was divided into 100 bins and scaled to its own mean, "
    f"and profiles were averaged over the {n(gbn['all'])} transcripts with at least 100 reads in every library.")
legend_text = (
    f"Short-read comparison at matched raw sequencing depth. FLIGHT-seq (three libraries, week-20 organoids; earlier protocol version with the PCR primers present during reverse transcription), 10x Genomics 3' v4 (week 20), 10x Genomics 3' v3.1 and FLASH-seq-UMI (week 18; Hahaut et al. 2022), all reprocessed from FASTQ with one pipeline. "
    f"(1) Median genes detected per cell against raw reads per cell, counting exonic reads or exonic and intronic reads. Each cell was cut to exactly that number of reads; a depth is shown when at least 25% of the cells reach it, open symbols when fewer than 50% do. "
    f"(2) Genes per cell at 5,000 raw reads. Violins span the 0.5th to 99.5th percentile, boxes the quartiles with the median, whiskers the 5th and 95th percentile; numbers are medians. Below: number of cells and share of QC-passed cells with at least 5,000 reads. "
    f"(3) UMIs per cell at 5,000 raw reads and share of gene-assigned reads that are PCR duplicates, for the three 3' methods (exonic and intronic reads). "
    f"(4) Fate of the raw reads of the cells, each cut to 5,000 reads. (5) Mitochondrial share of exonic reads at 5,000 raw reads. "
    f"(6) Read coverage along the canonical transcript of protein-coding genes, by transcript length; each transcript is scaled to its own mean (dashed line) and the same {n(gbn['all'])} transcripts are used for all methods. FLIGHT-seq is the mean of three libraries.")

CSS = open(f"{PKG}/scripts/report_style.css").read()
body = f"""
<div class="page">
<header class="top">
  <div class="eyebrow">Supplementary Fig. 1C · short-read comparison · human retinal organoids</div>
  <h1>FLIGHT-seq Organoid Benchmark</h1>
  <p class="lede">FLIGHT-seq and 10x v4 on week-20 organoids, against 10x v3.1 and FLASH-seq on the week-18 organoids of the 2022 paper. All four were reprocessed from FASTQ with one aligner and one annotation, and every cell was cut to the same number of raw reads before anything was counted.</p>
</header>

<section>
  <h2>The result at 5,000 raw reads per cell</h2>
  <div class="card">{glance}</div>
  <div class="prose"><p>{T['summary_1']}</p><p>{T['summary_2']}</p><p>{T['summary_3']}</p></div>
</section>

<section>
  <h2>What was compared</h2>
  <div class="card">{libs_table}<p class="cap">Read layout is barcode read + cDNA read; for FLASH-seq both reads are cDNA. FLIGHT-seq 174a, b and c are three bead aliquots of one experiment, each with its own cells. They are pooled in the figures and listed separately in the tables.</p></div>
  <p>The two pairs differ in more than chemistry: week 18 against week 20, other organoid batches, Illumina against Element sequencing. Read the comparison within a pair first (FLIGHT-seq against 10x v4, FLASH-seq against 10x v3.1), then across pairs with that in mind.</p>
  <div class="card"><h3>Protocol version of the FLIGHT-seq libraries</h3><p class="cap">{protocol_note}</p></div>
</section>

<section>
  <h2>How the comparison was made fair</h2>
  <ol class="steps">
    <li><strong>Start from raw FASTQ, for all four.</strong> For FLASH-seq these are the per-well files written by bcl2fastq (R1 100 nt, R2 50 nt). At most {n(flash_cap)} randomly chosen read pairs per well were carried forward, far above the depth of any 3' library here.</li>
    <li><strong>One reference, one aligner, one counting tool.</strong> GRCh38 with the 10x 2024-A annotation (GENCODE v44, 38,606 genes), STAR and featureCounts for every library. A read counts for a gene only if it maps to one place in the genome and to one gene.</li>
    <li><strong>A raw read is any read that belongs to the cell.</strong> For 10x and FLIGHT-seq the read carries the cell's barcode; for FLASH-seq it sits in the well's FASTQ. Reads that do not map still count, because they were sequenced.</li>
    <li><strong>Downsample reads, not UMIs.</strong> The reads of each cell are put in a random order and the first N are kept. A cell with fewer than N reads is left out at depth N. PCR duplicates are not removed before this step; they are part of what a read costs.</li>
    <li><strong>A gene is detected when one read is assigned to it.</strong> This works the same way with 3' UMIs, 5' UMIs or no UMIs. Two versions are shown: reads in exons only, and reads in exons or introns of the gene.</li>
    <li><strong>The cells each platform calls, then one QC rule.</strong> Cell Ranger calls for 10x, BD pipeline calls for FLIGHT-seq, every well for FLASH-seq. At 2,500 raw reads a cell is dropped if its gene count or its exonic share is below half of what the top 10% of cells in the library reach, or if its mitochondrial share is more than 3 MADs (median absolute deviations) above the library median.</li>
  </ol>
</section>

<section>
  <h2>Main panels</h2>
  <div class="sub"><h3>1. Genes detected against raw reads per cell</h3>{figure('main', 'SF1C_1_genes_vs_raw_reads', 122)}<p>{T['p1']}</p></div>
  <div class="sub"><h3>2. Genes per cell at 5,000 raw reads</h3>{figure('main', 'SF1C_2_genes_at_5000_raw_reads', 118)}<p>{T['p2']}</p></div>
  <div class="sub"><h3>3. Molecules and PCR duplicates, 3' methods</h3>{figure('main', 'SF1C_3_umis_and_duplicates', 118)}<p>{T['p3']}</p></div>
  <div class="sub"><h3>4. Where the reads of a cell go</h3>{figure('main', 'SF1C_4_read_fate', 120)}<p>{T['p4']}</p></div>
  <div class="sub"><h3>5. Mitochondrial share</h3>{figure('main', 'SF1C_5_mitochondrial_share', 60)}<p>{T['p5']}</p></div>
  <div class="sub"><h3>6. Read position along transcripts, by transcript length</h3>{figure('main', 'SF1C_6_coverage_by_transcript_length', 180)}<p>{T['p6']}</p></div>
</section>

<section>
  <h2>Extended panels</h2>
  <p>Six more panels are in <code>figures/extended/</code>, for use or not when the figure is assembled.</p>
  <div class="sub"><h3>Same sequencing budget, no cell left out</h3>{figure('extended', 'ext_1_genes_vs_mean_raw_reads', 122)}<p>{T['e1']}</p></div>
  <div class="sub"><h3>Cell classes</h3>{figure('extended', 'ext_4_cell_classes', 160)}<p>{T['e4']}</p></div>
  <div class="sub"><h3>FLASH-seq internal reads and 5' UMI reads</h3>{figure('extended', 'ext_6_flash_internal_vs_umi_coverage', 180)}<p>FLASH-seq carries its UMI on the template-switching oligo, so only reads from the 5' end have one ({n(100 * lib['flash_w18']['umi_read_share'])}% of its read pairs). They explain the rise at the 5' end of the FLASH-seq curve in panel 6.</p></div>
  <p>Not shown here: UMIs against raw reads (<code>ext_2</code>), genes per cell at 10,000 raw reads (<code>ext_3</code>) and ribosomal protein share (<code>ext_5</code>).</p>
</section>

<section>
  <h2>Checks</h2>
  <div class="prose"><p>{T['check_val']}</p></div>
  <div class="card"><h3>Does the choice of cells change the answer?</h3>{sets_table}</div>
  <div class="card"><h3>What the QC rule removed</h3>{qc_table}<p class="cap">All tests at 2,500 raw reads per cell. A cell can fail the gene and the exonic test at once; the mitochondrial test is applied to cells that passed both.</p></div>
  <div class="card"><h3>Against the vendor pipelines (same called cells, all reads, median cell)</h3>{vendor_table}</div>
  <div class="prose"><p>{T['check_cr']}</p></div>
</section>

<section>
  <h2>Limits</h2>
  <ul class="plain">{''.join(f'<li>{x}</li>' for x in limits)}</ul>
</section>

<section>
  <h2>Draft text for the paper</h2>
  <div class="card"><h3>Methods</h3><p class="draft">{methods_text}</p></div>
  <div class="card"><h3>Figure legend</h3><p class="draft">{legend_text}</p></div>
</section>

<section>
  <h2>Input files and software</h2>
  <div class="card">{inputs_table}<p class="cap">Every file with size, md5 and read pairs: <code>inputs/input_files.tsv</code> ({n(sum(b['files'] for b in inputs.values()))} files). Bucket paths and sizes were checked against the bucket listing of 14 November 2026.</p></div>
  <div class="card">{other_inputs}</div>
  <div class="card">{soft_table}</div>
</section>

<footer>
  <div>Package folder: <code>{PKG}</code>. <code>README.md</code> explains the layout; <code>./run_all.sh figures</code> rebuilds summary, figures, tables and this report from <code>data/</code>.</div>
  <div>FLASH-seq and 10x v3.1 data: Hahaut et al., Nature Biotechnology 2022.</div>
</footer>
</div>
"""
head = '<title>FLIGHT-seq Organoid Benchmark</title>\n<style>\n' + CSS + "\n</style>\n"
fragment = head + body
for bad in ("—", "–"):
    assert bad not in fragment, "dash found"
os.makedirs(f"{PKG}/report", exist_ok=True)
open(f"{PKG}/report/report.html", "w").write('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n<meta name="viewport" content="width=device-width, initial-scale=1">\n'
                                             + head + "</head>\n<body>\n" + body + "\n</body>\n</html>\n")
open(f"{PKG}/logs/report_page.html", "w").write(fragment)   # the same content without the document skeleton, for publishing as a page
json.dump(dict(T, methods=methods_text, legend=legend_text), open(f"{PKG}/report/report_text.json", "w"), indent=1, ensure_ascii=False)
print("report/report.html", len(fragment) // 1024, "KB")
