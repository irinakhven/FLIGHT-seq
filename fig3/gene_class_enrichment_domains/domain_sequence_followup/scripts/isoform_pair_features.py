#!/usr/bin/env python3
"""
isoform_pair_features.py
========================

Domain- and sequence-level comparison of cell-type-specific isoforms against the
isoform of the same gene that the rest of the atlas uses.

For every marker event (isoform i up in cell type c) a PARTNER isoform j is chosen:
the isoform of the same gene with the highest usage in all other cell types
(pseudobulk, all19). Events are split into
    candidate  : is_marker & isoform_specific   (gene-level log2FC < 0.5)
    background : is_marker & ~isoform_specific  (gene itself is a marker)
and each is labelled with the candidate mechanism class
(GENCODE-exact / GENCODE-compatible novel end / FlightCollapse novel splicing / other).

Per isoform: ORF (GENCODE-anchored start codon when present, else longest ATG ORF),
NMD (stop > 50 nt upstream of last exon junction), Pfam (pyhmmer, gathering cut-offs),
disorder (metapredict), UniProt features carried over by peptide matching
(signal peptide, TM, motifs, coiled coil, zinc finger, lipidation, ...), C-/N-terminal
targeting motifs, 5'UTR (length, uATG, uORF, Kozak), 3'UTR (length, AREs, PAS,
Pumilio, Musashi, CPE), internal-priming flag.
Per pair: splice-event class (alt TSS / alt last exon / cassette / A5'/A3' / IR /
microexon / ends-only), protein consequence, domain gain/loss, feature gain/loss.

Edit CONFIG, then: python isoform_pair_features.py
"""

from os import environ as _release_env
from pathlib import Path as _ReleasePath
_FLIGHTSEQ_ROOT = _release_env.get('FLIGHTSEQ_ROOT', str(_ReleasePath(__file__).resolve().parents[4]))
_FLIGHTSEQ_DATA = _release_env.get('FLIGHTSEQ_DATA', str(_ReleasePath(_FLIGHTSEQ_ROOT) / 'data'))
import gzip
import io
import os
import re
import warnings
from collections import defaultdict, Counter

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

CONFIG = {
    "EXPORT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export",
    "MARKERS": f"{_FLIGHTSEQ_DATA}/all19_atlas/release/comparison_marker_tables/all19_cell_type_isoform_markers.tsv.gz",
    "CANDIDATE_EVENTS": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/candidate_isoform_events.tsv",
    "TRANSCRIPT_UNIVERSE": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/eligible_transcript_universe.tsv",
    "PSEUDOBULK_TAG": "all19",
    "OUT_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/tables",
    "CACHE_DIR": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/domain_sequence_followup/cache",
    "MIN_ORF_AA_DENOVO": 100,
    "MIN_ORF_AA_ANCHORED": 30,
    "NMD_DIST": 50,
    "MICROEXON_MAX": 30,
    "PFAM_CPUS": 2,
    "PARTNER_MIN_REST_USAGE": 0.05,
    # labels never used as 'in' or 'rest' (same rule as the atlas marker code)
    "EXCLUDE_CELLTYPES": ["Unresolved", "RGC-like", "Vascular"],
    # precomputed Pfam hit tables merged into the cache before scanning; the
    # representative map expands one scanned sequence to all identical proteins
    "PFAM_PRECOMPUTED": [f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/pfam_hits_previous.tsv.gz",
                         f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/pfam_hits_delta.tsv.gz",
                         f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/pfam_hits_delta2.tsv.gz"],
    "PFAM_REPRESENTATIVE_MAP": f"{_FLIGHTSEQ_DATA}/isoform_specific_functional_analysis_latest_atlas/isoform_function_export/delta_protein_groups.tsv",
    "UNIPROT_FEATURES": ["Signal peptide", "Transmembrane", "Intramembrane", "Motif",
                         "Coiled coil", "Zinc finger", "Lipidation", "Compositional bias",
                         "Domain", "Repeat", "Region"],
}

COMP = str.maketrans("ACGTN", "TGCAN")
CODON = {}
_b = "TCAG"
_aa = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(_b):
    for j, b in enumerate(_b):
        for k, c in enumerate(_b):
            CODON[a + b + c] = _aa[16 * i + 4 * j + k]


def rc(s):
    return s.translate(COMP)[::-1]


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def read_parts(path):
    if os.path.exists(path):
        return open(path, "rb").read()
    d = os.path.dirname(path)
    parts = sorted(p for p in os.listdir(d) if p.startswith(os.path.basename(path) + ".part"))
    return b"".join(open(os.path.join(d, p), "rb").read() for p in parts) if parts else None


# ============================================================================ inputs
class Tx:
    __slots__ = ("tid", "gene", "chrom", "strand", "exons")

    def __init__(self, tid, gene, chrom, strand, exons):
        self.tid, self.gene, self.chrom, self.strand = tid, gene, chrom, strand
        self.exons = sorted(exons)          # 1-based inclusive, genomic order

    @property
    def introns(self):
        e = self.exons
        return [(e[k][1] + 1, e[k + 1][0] - 1) for k in range(len(e) - 1)]

    @property
    def tx_exons(self):                     # 5'->3' order
        return self.exons if self.strand == "+" else self.exons[::-1]

    def g2t(self, pos):
        """genomic 1-based -> 0-based transcript coordinate (None if not exonic)"""
        off = 0
        for a, b in self.tx_exons:
            if a <= pos <= b:
                return off + (pos - a if self.strand == "+" else b - pos)
            off += b - a + 1
        return None

    def t2g(self, t):
        off = 0
        for a, b in self.tx_exons:
            L = b - a + 1
            if t < off + L:
                return a + (t - off) if self.strand == "+" else b - (t - off)
            off += L
        return None

    def junctions_t(self):
        out, off = [], 0
        for a, b in self.tx_exons[:-1]:
            off += b - a + 1
            out.append(off)
        return out


def load_exons():
    ex = pd.read_csv(f"{CONFIG['EXPORT_DIR']}/isoform_exons.tsv.gz", sep="\t")
    txs = {}
    for tid, g in ex.groupby("transcript_id", sort=False):
        r = g.iloc[0]
        txs[tid] = Tx(tid, r.gene_key, r.chrom, r.strand, list(zip(g.start, g.end)))
    return txs


def load_gencode():
    gc = pd.read_csv(f"{CONFIG['EXPORT_DIR']}/gencode_target_features.tsv.gz", sep="\t",
                     keep_default_na=False)
    gc = gc[gc.chrom.str.startswith("chr")]
    gtx = {}
    for tid, g in gc[gc.feature == "exon"].groupby("transcript_id", sort=False):
        r = g.iloc[0]
        gtx[tid] = Tx(tid, r.gene_name, r.chrom, r.strand, list(zip(g.start, g.end)))
    starts = defaultdict(list)  # gene -> [(priority, genomic_pos, tid)]
    meta = gc[gc.feature == "transcript"].set_index("transcript_id")
    for r in gc[gc.feature == "start_codon"].itertuples():
        tags = r.tags.split(";")
        pri = 0 if "MANE_Select" in tags else 1 if "Ensembl_canonical" in tags else 2
        pos = r.start if r.strand == "+" else r.end
        starts[r.gene_name].append((pri, pos, r.transcript_id))
    for g in starts:
        starts[g] = sorted(set(starts[g]))
    return gc, gtx, starts, meta


class Loci:
    def __init__(self):
        import bisect
        self._bisect = bisect
        raw = read_parts(f"{CONFIG['EXPORT_DIR']}/target_loci.fa.gz")
        tmp = defaultdict(list)
        name, buf = None, []
        for line in gzip.decompress(raw).decode().splitlines():
            if line.startswith(">"):
                if name:
                    self._add(tmp, name, "".join(buf))
                name, buf = line[1:], []
            else:
                buf.append(line)
        if name:
            self._add(tmp, name, "".join(buf))
        self.loc = {c: sorted(v) for c, v in tmp.items()}
        self.starts = {c: [x[0] for x in v] for c, v in self.loc.items()}
        self.maxlen = {c: max(x[1] - x[0] for x in v) for c, v in self.loc.items()}

    @staticmethod
    def _add(tmp, name, seq):
        g, chrom, s0, e, strand = name.split("|")
        tmp[chrom].append((int(s0), int(e), seq))

    def fetch(self, chrom, a, b):        # 1-based inclusive genomic
        if chrom not in self.loc:
            return None
        L, S = self.loc[chrom], self.starts[chrom]
        k = self._bisect.bisect_left(S, a - 1) - 1 if False else self._bisect.bisect_right(S, a - 1) - 1
        while k >= 0 and S[k] >= a - 1 - self.maxlen[chrom]:
            s0, e, seq = L[k]
            if s0 <= a - 1 and b <= e:
                return seq[a - 1 - s0:b - s0]
            k -= 1
        return None


# ============================================================================ per-isoform
def tx_seq(tx, loci):
    parts = []
    for a, b in tx.exons:
        s = loci.fetch(tx.chrom, a, b)
        if s is None:
            return None
        parts.append(s)
    s = "".join(parts)
    return s if tx.strand == "+" else rc(s)


def downstream(tx, loci, n=20):
    if tx.strand == "+":
        e = tx.exons[-1][1]
        s = loci.fetch(tx.chrom, e + 1, e + n)
    else:
        e = tx.exons[0][0]
        s = loci.fetch(tx.chrom, e - n, e - 1)
        s = rc(s) if s else s
    return s


def orf_from(seq, t0):
    for k in range(t0, len(seq) - 2, 3):
        if CODON.get(seq[k:k + 3]) == "*":
            return t0, k + 3, True
    return t0, len(seq) - (len(seq) - t0) % 3, False


def call_orf(tx, seq, starts):
    best = None
    for pri, pos, src in starts.get(tx.gene, []):
        t0 = tx.g2t(pos)
        if t0 is None or seq[t0:t0 + 3] != "ATG":
            continue
        a, b, stop = orf_from(seq, t0)
        L = (b - a) // 3
        if L < CONFIG["MIN_ORF_AA_ANCHORED"]:
            continue
        key = (pri, -L)
        if best is None or key < best[0]:
            best = (key, a, b, stop, "annotated_start", src)
    if best:
        _, a, b, stop, how, src = best
        return a, b, stop, how, src
    # de novo longest ATG ORF
    bl, ba, bb, bs = 0, None, None, False
    for f in range(3):
        k = f
        while k < len(seq) - 2:
            if seq[k:k + 3] == "ATG":
                a, b, stop = orf_from(seq, k)
                if (b - a) // 3 > bl:
                    bl, ba, bb, bs = (b - a) // 3, a, b, stop
                k = b
            else:
                k += 3
    if bl >= CONFIG["MIN_ORF_AA_DENOVO"]:
        return ba, bb, bs, "longest_atg", ""
    return None, None, False, "none", ""


PAS = re.compile(r"AATAAA|ATTAAA|AGTAAA|TATAAA|CATAAA|GATAAA|AATATA|AATACA|AATAGA|AAAAAG|ACTAAA")
ARE = re.compile(r"(?=ATTTA)")
ARE_CORE = re.compile(r"(?=TATTTAT)")
PUM = re.compile(r"TGTA[ACT]ATA")
MSI = re.compile(r"(?=[AG]T{1,3}AGT)")
CPE = re.compile(r"TTTTA{1,2}T")

C_TERM = {
    "ER_retention_KDEL": re.compile(r"[KHRDS][DE]EL\*?$"),
    "ER_retrieval_KKXX": re.compile(r"K.K..\*?$|KK..\*?$"),
    "CaaX_prenylation": re.compile(r"C[ACGILMSTV][ACGILMSTV].\*?$"),
    "PTS1_peroxisome": re.compile(r"[SAC][KRH][LM]\*?$"),
    "PDZ_binding_classI": re.compile(r"[ST].[VILF]\*?$"),
}
N_MYR = re.compile(r"^MG[^EDRKHPFYW]{3}[STAGCN][^P]")
NLS = re.compile(r"K[KR].[KR]|[KR]{2}.{10,12}[KR]{3}")


def isoform_features(tx, seq, loci, starts):
    f = {"transcript_id": tx.tid, "gene": tx.gene, "tx_len": len(seq),
         "n_exons": len(tx.exons)}
    a, b, stop, how, src = call_orf(tx, seq, starts)
    f.update(orf_source=how, orf_anchor_tx=src)
    if a is None:
        f.update(coding=False, protein="", cds_len=0, utr5_len=np.nan, utr3_len=np.nan, nmd=False)
        u5, u3 = "", seq
    else:
        prot = translate(seq[a:b]).rstrip("*")
        juncs = tx.junctions_t()
        last_j = juncs[-1] if juncs else None
        nmd = bool(stop and last_j is not None and (last_j - b) > CONFIG["NMD_DIST"])
        f.update(coding=True, protein=prot, prot_len=len(prot), cds_len=b - a,
                 cds_complete=stop, utr5_len=a, utr3_len=len(seq) - b, nmd=nmd,
                 cds_start_g=tx.t2g(a), cds_end_g=tx.t2g(b - 1))
        u5, u3 = seq[:a], seq[b:]
        k = seq[max(0, a - 3):a + 4]
        f["kozak_strong"] = bool(len(k) == 7 and k[0] in "AG" and k[6] == "G")
        for name, rx in C_TERM.items():
            f[name] = bool(rx.search(prot)) and stop
        f["N_myristoylation"] = bool(N_MYR.search(prot))
        f["NLS_pattern"] = len(NLS.findall(prot))
    # 5'UTR
    f["uATG"] = u5.count("ATG")
    uorf = 0
    for m in re.finditer("ATG", u5):
        _, e, s = orf_from(seq, m.start())
        uorf += int(s and (e - m.start()) >= 30)
    f["uORF"] = uorf
    # 3'UTR
    L3 = max(len(u3), 1)
    f.update(ARE_AUUUA=len(ARE.findall(u3)), ARE_core=len(ARE_CORE.findall(u3)),
             PUM=len(PUM.findall(u3)), MSI=len(MSI.findall(u3)), CPE=len(CPE.findall(u3)),
             utr3_gc=(u3.count("G") + u3.count("C")) / L3,
             PAS_terminal=bool(PAS.search(seq[-50:])),
             PAS_canonical_terminal=bool(re.search("AATAAA|ATTAAA", seq[-50:])))
    ds = downstream(tx, loci) or ""
    f["internal_priming_risk"] = bool(ds and (ds.count("A") >= 14 or "AAAAAAAA" in ds[:12]))
    return f


# ============================================================================ pfam / disorder
def run_pfam(proteins):
    """proteins: dict id->seq. Returns DataFrame of domain hits (gathering cut-offs)."""
    import pyhmmer
    from pyhmmer.easel import Alphabet, TextSequence
    from pyhmmer.plan7 import HMMFile
    cache = f"{CONFIG['CACHE_DIR']}/pfam_hits.tsv.gz"
    if not os.path.exists(cache) and CONFIG["PFAM_PRECOMPUTED"]:
        parts = [pd.read_csv(p, sep="\t") for p in CONFIG["PFAM_PRECOMPUTED"] if os.path.exists(p)]
        pre = pd.concat(parts, ignore_index=True)
        if CONFIG["PFAM_REPRESENTATIVE_MAP"] and os.path.exists(CONFIG["PFAM_REPRESENTATIVE_MAP"]):
            rep = pd.read_csv(CONFIG["PFAM_REPRESENTATIVE_MAP"], sep="\t")
            exp = pre.merge(rep, left_on="protein_id", right_on="representative", how="inner")
            exp = exp.drop(columns=["protein_id", "representative"]).rename(columns={"transcript_id": "protein_id"})
            pre = pd.concat([pre, exp], ignore_index=True).drop_duplicates()
        pre.to_csv(cache, sep="\t", index=False, compression="gzip")
        print(f"Pfam cache seeded: {pre.protein_id.nunique():,} proteins")
    done = pd.read_csv(cache, sep="\t") if os.path.exists(cache) else None
    todo = {k: v for k, v in proteins.items()
            if done is None or k not in set(done.get("protein_id", []))}
    todo_ids = [k for k in todo if len(todo[k]) >= 20]
    rows = []
    if read_parts(f"{CONFIG['EXPORT_DIR']}/Pfam-A.hmm.gz") is None and not os.path.exists(f"{CONFIG['CACHE_DIR']}/Pfam-A.hmm.gz"):
        print("Pfam-A.hmm.gz not available yet - skipping Pfam")
        return done
    if todo_ids:
        alpha = Alphabet.amino()
        seqs = pyhmmer.easel.DigitalSequenceBlock(alpha, [
            TextSequence(name=k.encode(), sequence=todo[k].replace("*", "").replace("X", "")).digitize(alpha)
            for k in todo_ids])
        tmp = f"{CONFIG['CACHE_DIR']}/Pfam-A.hmm.gz"
        if not os.path.exists(tmp):
            open(tmp, "wb").write(read_parts(f"{CONFIG['EXPORT_DIR']}/Pfam-A.hmm.gz"))
        with HMMFile(tmp) as hf:
            for hits in pyhmmer.hmmsearch(hf, seqs, cpus=CONFIG["PFAM_CPUS"], bit_cutoffs="gathering"):
                acc = (hits.query.accession or b"").decode()
                nm = hits.query.name.decode() if isinstance(hits.query.name, bytes) else str(hits.query.name)
                for h in hits.included:
                    for d in h.domains.included:
                        rows.append((h.name.decode() if isinstance(h.name, bytes) else h.name,
                                     acc, nm, d.env_from, d.env_to, d.alignment.hmm_from,
                                     d.alignment.hmm_to, hits.query.M, d.score, d.i_evalue))
        new = pd.DataFrame(rows, columns=["protein_id", "pfam_acc", "pfam_name", "env_from", "env_to",
                                          "hmm_from", "hmm_to", "hmm_len", "score", "i_evalue"])
        # mark scanned proteins without hits
        miss = pd.DataFrame({"protein_id": [k for k in todo_ids if k not in set(new.protein_id)]})
        new = pd.concat([new, miss], ignore_index=True)
        done = new if done is None else pd.concat([done, new], ignore_index=True)
        done.to_csv(cache, sep="\t", index=False, compression="gzip")
    return done


def run_disorder(proteins):
    cache = f"{CONFIG['CACHE_DIR']}/disorder.tsv.gz"
    if os.path.exists(cache):
        d = pd.read_csv(cache, sep="\t")
        have = set(d.protein_id)
    else:
        d, have = None, set()
    todo = {k: v.replace("*", "").replace("X", "") for k, v in proteins.items() if k not in have}
    if todo:
        import metapredict as meta
        rows = []
        items = sorted(todo.items(), key=lambda kv: len(kv[1]))   # similar lengths per batch
        bs = 100
        for i in range(0, len(items), bs):
            chunk = dict(items[i:i + bs])
            res = meta.predict_disorder(chunk)
            for k, v in res.items():
                arr = v[1] if isinstance(v, (list, tuple)) else v
                arr = np.asarray(arr)
                rows.append((k, "".join("1" if x >= 0.5 else "0" for x in arr)))
        new = pd.DataFrame(rows, columns=["protein_id", "disorder_mask"])
        d = new if d is None else pd.concat([d, new], ignore_index=True)
        d.to_csv(cache, sep="\t", index=False, compression="gzip")
    return dict(zip(d.protein_id, d.disorder_mask))


# ============================================================================ UniProt features
def uniprot_feature_peptides(gtx, starts_meta, loci):
    """Map UniProt features onto MANE protein (when lengths agree) -> peptide strings."""
    raw = read_parts(f"{CONFIG['EXPORT_DIR']}/uniprot_human_reviewed.tsv.gz")
    if raw is None:
        return {}
    up = pd.read_csv(io.BytesIO(gzip.decompress(raw)), sep="\t", low_memory=False)
    gc, mane_prot = starts_meta
    out = defaultdict(list)   # gene -> [(ftype, note, peptide)]
    col_map = {c: c for c in up.columns}
    ft_cols = {"Signal peptide": "Signal peptide", "Transmembrane": "Transmembrane",
               "Intramembrane": "Intramembrane", "Motif": "Motif", "Coiled coil": "Coiled coil",
               "Zinc finger": "Zinc finger", "Lipidation": "Lipidation",
               "Compositional bias": "Compositional bias", "Domain": "Domain [FT]",
               "Repeat": "Repeat", "Region": "Region", "Topological domain": "Topological domain"}
    rx = re.compile(r"(?:SIGNAL|TRANSMEM|INTRAMEM|MOTIF|COILED|ZN_FING|LIPID|COMPBIAS|DOMAIN|REPEAT|REGION|TOPO_DOM)\s+"
                    r"<?(\d+)(?:\.\.>?(\d+))?;([^;]*(?:;\s*/note=\"[^\"]*\")?)")
    note_rx = re.compile(r'/note="([^"]*)"')
    for _, r in up.iterrows():
        g = r.get("Gene Names (primary)")
        if not isinstance(g, str):
            continue
        g = g.split(";")[0].strip()
        prot = mane_prot.get(g)
        if prot is None or abs(len(prot) - int(r["Length"])) > 0:
            continue
        for ft in CONFIG["UNIPROT_FEATURES"] + ["Topological domain"]:
            c = ft_cols.get(ft)
            v = r.get(c) if c in up.columns else None
            if not isinstance(v, str):
                continue
            for m in rx.finditer(v):
                s = int(m.group(1))
                e = int(m.group(2) or m.group(1))
                nm = note_rx.search(m.group(3) or "")
                note = nm.group(1) if nm else ""
                if ft == "Region" and note != "Disordered":
                    continue
                pep = prot[s - 1:e]
                if len(pep) >= 1:
                    out[g].append((ft, note, s, e, pep, len(prot)))
    return out


def feature_present(prot, ft, s, e, pep, L):
    """Peptide-level presence; short features keep +/-5 aa context to make matches unique."""
    if not prot:
        return False
    if len(pep) <= 40:
        return pep in prot
    k = 20
    chunks = [pep[i:i + k] for i in range(0, len(pep) - k + 1, k)]
    return np.mean([c in prot for c in chunks]) >= 0.8


# ============================================================================ pairs
def usage_table():
    tag = CONFIG["PSEUDOBULK_TAG"]
    pb = pd.read_csv(f"{CONFIG['EXPORT_DIR']}/pseudobulk_{tag}_celltype.tsv.gz", sep="\t")
    val = "sum_counts" if "sum_counts" in pb.columns else "sum_X"
    pb = pb.rename(columns={val: "count"})
    return pb


def build_pairs(txs, pb):
    mk = pd.read_csv(CONFIG["MARKERS"], sep="\t")
    mk = mk[mk.is_marker]
    mech = pd.read_csv(CONFIG["TRANSCRIPT_UNIVERSE"], sep="\t")[["transcript_id", "mechanism_class"]]
    mk = mk.merge(mech, on="transcript_id", how="left")
    gene_of = {t: x.gene for t, x in txs.items()}
    pb = pb[pb.transcript_id.isin(gene_of) & ~pb.cell_type.isin(CONFIG["EXCLUDE_CELLTYPES"])].copy()
    pb["gene"] = pb.transcript_id.map(gene_of)
    tot_ct = pb.groupby(["gene", "cell_type"])["count"].sum()
    rows = []
    by_gene = dict(tuple(pb.groupby("gene")))
    for r in mk.itertuples():
        g, i, c = r.gene, r.transcript_id, r.cluster
        sub = by_gene.get(g)
        if sub is None:
            continue
        if sub.transcript_id.nunique() < 2 or i not in gene_of:
            continue
        inn = sub[sub.cell_type == c].set_index("transcript_id")["count"]
        rest = sub[sub.cell_type != c].groupby("transcript_id")["count"].sum()
        if inn.sum() <= 0 or rest.sum() <= 0:
            continue
        u_in = inn / inn.sum()
        u_rest = rest / rest.sum()
        cand_rest = u_rest.drop(i, errors="ignore")
        if cand_rest.empty:
            continue
        j = cand_rest.idxmax()
        if cand_rest[j] < CONFIG["PARTNER_MIN_REST_USAGE"]:
            continue
        rows.append(dict(cell_type=c, gene=g, transcript_id=i, partner_id=j,
                         group="candidate" if r.isoform_specific else "background",
                         mechanism_class=r.mechanism_class, category=r.category,
                         structural_diff=r.structural_diff,
                         log2fc=r.log2fc, gene_log2fc=r.gene_log2fc,
                         usage_in=u_in.get(i, 0.0), usage_rest=u_rest.get(i, 0.0),
                         partner_usage_in=u_in.get(j, 0.0), partner_usage_rest=u_rest[j],
                         n_isoforms_gene=sub.transcript_id.nunique()))
    p = pd.DataFrame(rows)
    p["delta_usage"] = p.usage_in - p.usage_rest
    return p


# ------------------------------------------------------------------ structural event class
def _cov(exons):
    return set((a, b) for a, b in exons)


def splice_events(t1, t2, f1, f2):
    """Classify how t1 (cell-type isoform) differs from t2 (partner)."""
    ev = Counter()
    i1, i2 = set(t1.introns), set(t2.introns)
    if i1 == i2:
        ev["same_intron_chain"] += 1
        if t1.tx_exons[0][0 if t1.strand == "+" else 1] != t2.tx_exons[0][0 if t2.strand == "+" else 1]:
            ev["alt_TSS_same_chain"] += 1
        e1 = t1.exons[-1][1] if t1.strand == "+" else t1.exons[0][0]
        e2 = t2.exons[-1][1] if t2.strand == "+" else t2.exons[0][0]
        if e1 != e2:
            ev["alt_polyA_same_chain"] += 1
        return ev
    # terminal exons
    fe1, fe2 = t1.tx_exons[0], t2.tx_exons[0]
    le1, le2 = t1.tx_exons[-1], t2.tx_exons[-1]
    ov = lambda x, y: x[0] <= y[1] and y[0] <= x[1]
    if not ov(fe1, fe2):
        ev["alt_first_exon"] += 1
    if not ov(le1, le2):
        ev["alt_last_exon"] += 1
    # internal exons
    int1, int2 = t1.exons[1:-1], t2.exons[1:-1]
    span = (max(t1.exons[0][0], t2.exons[0][0]), min(t1.exons[-1][1], t2.exons[-1][1]))
    for A, B, sign in ((t1, t2, "inc"), (t2, t1, "skip")):
        for e in A.exons[1:-1]:
            if not (span[0] <= e[0] and e[1] <= span[1]):
                continue
            ovl = [x for x in B.exons if ov(x, e)]
            if not ovl:
                # exon absent in B -> cassette (included in A)
                L = e[1] - e[0] + 1
                key = "microexon" if L <= CONFIG["MICROEXON_MAX"] else "cassette_exon"
                ev[f"{key}_{sign}"] += 1
                ev[f"{key}_frame_preserving"] += int(L % 3 == 0)
            else:
                for x in ovl:
                    if x[0] != e[0] and x[0] > B.exons[0][0] and e[0] > A.exons[0][0]:
                        ev["alt_splice_site"] += 1
                    if x[1] != e[1] and x[1] < B.exons[-1][1] and e[1] < A.exons[-1][1]:
                        ev["alt_splice_site"] += 1
    # intron retention: an exon of A fully spans an intron of B
    for A, B, sign in ((t1, t2, "retained_in_celltype_iso"), (t2, t1, "retained_in_partner")):
        for a, b in A.exons:
            for ia, ib in B.introns:
                if a < ia and ib < b:
                    ev[f"intron_retention_{sign}"] += 1
    ev["alt_splice_site"] //= 1
    return ev


def protein_change(p1, p2):
    if not p1 and not p2:
        return "both_noncoding"
    if not p1 or not p2:
        return "coding_vs_noncoding"
    if p1 == p2:
        return "identical_protein"
    pre = 0
    for a, b in zip(p1, p2):
        if a != b:
            break
        pre += 1
    suf = 0
    for a, b in zip(p1[::-1], p2[::-1]):
        if a != b or suf >= min(len(p1), len(p2)) - pre:
            break
        suf += 1
    m = min(len(p1), len(p2))
    if pre + suf >= m:
        return "internal_inframe_indel"
    if pre < 10 and suf >= 0.5 * m:
        return "N_terminal_change"
    if suf < 10 and pre >= 0.5 * m:
        return "C_terminal_change"
    if pre >= 10 and suf >= 10:
        return "internal_substitution"
    return "major_change"


def diff_regions(p1, p2):
    """residue masks of p1 / p2 not shared through common prefix/suffix"""
    pre = 0
    for a, b in zip(p1, p2):
        if a != b:
            break
        pre += 1
    suf = 0
    while suf < min(len(p1), len(p2)) - pre and p1[len(p1) - 1 - suf] == p2[len(p2) - 1 - suf]:
        suf += 1
    m1 = np.zeros(len(p1), bool)
    m2 = np.zeros(len(p2), bool)
    m1[pre:len(p1) - suf] = True
    m2[pre:len(p2) - suf] = True
    return m1, m2


# ============================================================================ main
def main():
    os.makedirs(CONFIG["OUT_DIR"], exist_ok=True)
    os.makedirs(CONFIG["CACHE_DIR"], exist_ok=True)
    print("loading exons / GENCODE / loci")
    txs = load_exons()
    gc, gtx, starts, gmeta = load_gencode()
    loci = Loci()
    pb = usage_table()
    pairs = build_pairs(txs, pb)
    print(pairs.groupby(["group", "mechanism_class"]).size())
    need = set(pairs.transcript_id) | set(pairs.partner_id)

    # isoform features
    feats, seqs = [], {}
    for t in need:
        tx = txs[t]
        s = tx_seq(tx, loci)
        if s is None:
            continue
        seqs[t] = s
        feats.append(isoform_features(tx, s, loci, starts))
    F = pd.DataFrame(feats).set_index("transcript_id")
    print(F.orf_source.value_counts())

    # MANE proteins per gene (for UniProt feature transfer)
    mane_prot = {}
    for g, lst in starts.items():
        for pri, pos, tid in lst:
            if pri != 0 or tid not in gtx:
                continue
            t = gtx[tid]
            s = tx_seq(t, loci)
            if s is None:
                continue
            t0 = t.g2t(pos)
            a, b, stop = orf_from(s, t0)
            mane_prot[g] = translate(s[a:b]).rstrip("*")
    upf = uniprot_feature_peptides(gtx, (gc, mane_prot), loci)
    print(f"UniProt features mapped for {len(upf)} genes")

    prots = {t: p for t, p in F.protein.items() if isinstance(p, str) and p}
    pf = run_pfam(prots)
    dis = run_disorder(prots)
    pf = pf.dropna(subset=["pfam_acc"]) if pf is not None else pd.DataFrame(columns=["protein_id"])
    dom_sets = defaultdict(Counter)
    dom_env = defaultdict(list)
    for r in pf.itertuples():
        dom_sets[r.protein_id][r.pfam_name] += 1
        dom_env[r.protein_id].append((int(r.env_from), int(r.env_to), r.pfam_name))
    F["pfam_domains"] = [";".join(sorted(dom_sets[t].elements())) for t in F.index]
    F["n_pfam"] = [sum(dom_sets[t].values()) for t in F.index]
    F["frac_disordered"] = [np.mean([c == "1" for c in dis[t]]) if t in dis and dis[t] else np.nan for t in F.index]
    F.to_csv(f"{CONFIG['OUT_DIR']}/isoform_features.tsv.gz", sep="\t", compression="gzip")

    # pair-level comparison
    out = []
    for r in pairs.itertuples():
        if r.transcript_id not in F.index or r.partner_id not in F.index:
            continue
        a, b = F.loc[r.transcript_id], F.loc[r.partner_id]
        t1, t2 = txs[r.transcript_id], txs[r.partner_id]
        d = r._asdict()
        d.pop("Index", None)
        ev = splice_events(t1, t2, a, b)
        for k, v in ev.items():
            d[f"ev_{k}"] = v
        p1, p2 = a.protein or "", b.protein or ""
        d["protein_change"] = protein_change(p1, p2)
        d["coding_iso"], d["coding_partner"] = bool(a.coding), bool(b.coding)
        d["nmd_iso"], d["nmd_partner"] = bool(a.nmd), bool(b.nmd)
        d["prot_len_iso"], d["prot_len_partner"] = len(p1), len(p2)
        d1, d2 = dom_sets[r.transcript_id], dom_sets[r.partner_id]
        gained = d1 - d2
        lost = d2 - d1
        d["pfam_gained"] = ";".join(sorted(gained.elements()))
        d["pfam_lost"] = ";".join(sorted(lost.elements()))
        d["pfam_change"] = bool(gained or lost)
        # do differing residues fall inside a Pfam domain envelope?
        if p1 and p2 and p1 != p2:
            m1, m2 = diff_regions(p1, p2)
            hit = []
            for pid, mm in ((r.transcript_id, m1), (r.partner_id, m2)):
                for a0, b0, nm in dom_env.get(pid, []):
                    if mm[max(a0 - 1, 0):b0].any():
                        hit.append(nm)
            d["diff_in_pfam_domain"] = bool(hit)
            d["diff_pfam_domains"] = ";".join(sorted(set(hit)))
        # disorder of differential residues
        if p1 and p2 and p1 != p2 and r.transcript_id in dis and r.partner_id in dis:
            m1, m2 = diff_regions(p1, p2)
            dm1 = np.array([c == "1" for c in dis[r.transcript_id]])
            dm2 = np.array([c == "1" for c in dis[r.partner_id]])
            n = m1.sum() + m2.sum()
            if n and len(dm1) == len(p1) and len(dm2) == len(p2):
                d["diff_residues"] = int(n)
                d["diff_frac_disordered"] = (dm1[m1].sum() + dm2[m2].sum()) / n
                d["whole_frac_disordered"] = (dm1.sum() + dm2.sum()) / (len(dm1) + len(dm2))
        # UniProt features
        g_feats = upf.get(r.gene, [])
        d["uniprot_mapped"] = bool(g_feats)
        gl = Counter()
        for ft, note, s, e, pep, L in g_feats:
            x1, x2 = feature_present(p1, ft, s, e, pep, L), feature_present(p2, ft, s, e, pep, L)
            if x1 != x2:
                key = ft if ft != "Motif" else f"Motif:{note}"
                gl[(key, "gained" if x1 else "lost")] += 1
        for (k, s), v in gl.items():
            d[f"up_{k}_{s}"] = v
        d["uniprot_features_changed"] = ";".join(f"{k}:{s}" for (k, s) in gl)
        # terminal motifs, UTRs
        for k in list(C_TERM) + ["N_myristoylation", "kozak_strong", "PAS_terminal",
                                 "internal_priming_risk"]:
            d[f"{k}_iso"], d[f"{k}_partner"] = bool(a.get(k, False)), bool(b.get(k, False))
        for k in ["tx_len", "utr5_len", "utr3_len", "uATG", "uORF", "ARE_AUUUA", "ARE_core",
                  "PUM", "MSI", "CPE", "utr3_gc", "frac_disordered", "n_pfam", "n_exons"]:
            d[f"{k}_iso"], d[f"{k}_partner"] = a.get(k, np.nan), b.get(k, np.nan)
        out.append(d)
    P = pd.DataFrame(out)
    ev_cols = [c for c in P.columns if c.startswith("ev_") or c.startswith("up_")]
    P[ev_cols] = P[ev_cols].fillna(0)
    P.to_csv(f"{CONFIG['OUT_DIR']}/isoform_pairs.tsv.gz", sep="\t", index=False, compression="gzip")
    print(f"pairs: {len(P)}")
    return P, F


if __name__ == "__main__":
    main()
