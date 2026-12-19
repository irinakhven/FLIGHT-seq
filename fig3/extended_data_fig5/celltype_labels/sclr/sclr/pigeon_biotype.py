"""
sclr.pigeon_biotype
===================

Predict a GENCODE-style biotype for **pigeon/SQANTI3-derived isoforms**, which
do not carry a ``transcript_type`` of their own. Ported from the standalone
``nnc_biotype.py`` script and generalised from "NNC only" to *every* pigeon
isoform, so it can fill in the biotype for the pigeon half of a hybrid matrix.

The decision tree (:func:`predict_biotype`) reads the columns pigeon already
computes — ``coding``, ``ORF_length``, ``predicted_NMD``, ``subcategory`` — and,
using the parent gene's GENCODE ``gene_type`` as side information, maps each
isoform to a biotype string that the package's ``BIOTYPE_SUPERGROUP`` table
already understands (``protein_coding``, ``nonsense_mediated_decay``,
``retained_intron``, ``protein_coding_CDS_not_defined``, a parent biotype such as
``lncRNA``, …).

Two entry points:

* :func:`predict_pigeon_biotypes` — the high-level call. Give it a classification
  file (or a DataFrame) and a GENCODE GTF; get back a ``Series`` mapping isoform
  id -> biotype. This is what :func:`sclr.annotate_biotype_supergroup` uses under
  the hood for hybrid matrices.
* :func:`predict_orfs_for_matrix` — the in-house ORF/NMD predictor, used only as a
  fallback when pigeon was run *without* a genome FASTA so the classification's
  ORF columns are empty (then pass ``fasta=`` + a matrix-collapse ``matrix_gtf=``).

Only depends on pandas + stdlib.
"""

from __future__ import annotations

import pickle
import sys
from pathlib import Path

import pandas as pd


# Columns lifted out of the classification file (kept narrow to save memory on
# large samples; extra columns in the file are simply ignored).
NEEDED = (
    "isoform", "structural_category", "subcategory", "associated_gene",
    "coding", "ORF_length", "CDS_length",
    "CDS_genomic_start", "CDS_genomic_end", "predicted_NMD",
)


# ---------------------------------------------------------------------------
# GTF helpers
# ---------------------------------------------------------------------------

def _gtf_attr(s, key):
    """Pull ``key "value"`` out of a GTF attribute column."""
    i = s.find(key + ' "')
    if i < 0:
        return None
    i += len(key) + 2
    j = s.find('"', i)
    return s[i:j] if j > 0 else None


def load_gene_biotypes(gtf_path, gene_names=None, cache=None, verbose=True):
    """Stream a GENCODE GTF once, extract ``gene_type`` per ``gene_name``.

    Optional pickle ``cache`` so repeat runs skip the scan. Pass ``gene_names``
    (an iterable) to restrict the scan to the genes you actually need.
    """
    if cache and Path(cache).exists():
        try:
            with open(cache, "rb") as fh:
                return pickle.load(fh)
        except Exception:
            pass
    wanted = set(gene_names) if gene_names is not None else None
    out = {}
    if verbose:
        print(f"[bt] scanning {Path(gtf_path).name} for gene biotypes ...")
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            gn = _gtf_attr(f[8], "gene_name")
            gt = _gtf_attr(f[8], "gene_type")
            if gn is None:
                continue
            if wanted is None or gn in wanted:
                out[gn] = gt or "unknown"
                if wanted and len(out) >= len(wanted):
                    break
    if verbose:
        print(f"[bt]   {len(out)} gene biotypes loaded")
    if cache:
        try:
            Path(cache).parent.mkdir(parents=True, exist_ok=True)
            with open(cache, "wb") as fh:
                pickle.dump(out, fh)
            print(f"[bt]   cached -> {cache}")
        except Exception as e:  # noqa: BLE001
            sys.stderr.write(f"[bt] cache write failed: {e}\n")
    return out


# ---------------------------------------------------------------------------
# IN-HOUSE ORF + NMD PREDICTION  (used when pigeon was run without genome FASTA
# so the classification's `coding` / `predicted_NMD` / `ORF_length` columns are
# empty. Requires `fasta` + a matrix-collapse GTF per sample.)
# ---------------------------------------------------------------------------

_RC = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def reverse_complement(seq: str) -> str:
    return seq.translate(_RC)[::-1]


class FastaIndex:
    """Random-access reader for a FASTA file using a samtools ``.fai`` sidecar.
    Generates the index on first run if it is missing."""

    def __init__(self, fasta_path: str):
        self.fasta_path = fasta_path
        self.fai_path = fasta_path + ".fai"
        if not Path(self.fai_path).exists():
            print(f"[fa] no .fai found; building one for {Path(fasta_path).name} ...")
            self._build_fai()
        self.index = self._load_fai()
        self._fh = open(fasta_path, "rb")
        print(f"[fa]   {len(self.index)} sequences indexed")

    def _build_fai(self):
        """Build a minimal .fai (works for one-line-width-per-sequence FASTA --
        which is the standard for GENCODE / Ensembl genome files)."""
        recs = []
        name = None
        seq_offset = None
        seq_length = 0
        linebases = None
        linewidth = None
        with open(self.fasta_path, "rb") as fh:
            line = fh.readline()
            while line:
                if line.startswith(b">"):
                    if name is not None:
                        recs.append((name, seq_length, seq_offset, linebases, linewidth))
                    name = line[1:].split()[0].decode("ascii")
                    seq_offset = fh.tell()
                    seq_length = 0
                    linebases = None
                    linewidth = None
                else:
                    stripped = line.rstrip(b"\r\n")
                    if linebases is None:
                        linebases = len(stripped)
                        linewidth = len(line)
                    seq_length += len(stripped)
                line = fh.readline()
        if name is not None:
            recs.append((name, seq_length, seq_offset, linebases, linewidth))
        with open(self.fai_path, "w") as out:
            for r in recs:
                out.write("\t".join(str(x) for x in r) + "\n")
        print(f"[fa]   wrote {self.fai_path}")

    def _load_fai(self):
        idx = {}
        with open(self.fai_path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 5:
                    continue
                name, length, offset, linebases, linewidth = (
                    f[0], int(f[1]), int(f[2]), int(f[3]), int(f[4]))
                idx[name] = (length, offset, linebases, linewidth)
        return idx

    def fetch(self, chrom: str, start: int, end: int) -> str:
        """1-based inclusive [start, end] coordinates (samtools-style)."""
        if chrom not in self.index:
            # try with/without "chr" prefix
            alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
            if alt in self.index:
                chrom = alt
            else:
                return ""
        length, offset, linebases, linewidth = self.index[chrom]
        start = max(1, start)
        end = min(length, end)
        if end < start:
            return ""
        start0 = start - 1
        n_lines_before = start0 // linebases
        col_in_line = start0 % linebases
        byte_start = offset + n_lines_before * linewidth + col_in_line
        seq_len = end - start + 1
        # generous overshoot for newlines
        bytes_to_read = seq_len + (seq_len // linebases + 2) * (linewidth - linebases) + 2
        self._fh.seek(byte_start)
        raw = self._fh.read(bytes_to_read).decode("ascii", errors="replace")
        seq = raw.replace("\n", "").replace("\r", "")
        return seq[:seq_len]

    def close(self):
        self._fh.close()


def parse_matrix_gtf(gtf_path: str) -> dict:
    """Parse a pigeon-output GTF -> ``{transcript_id: {chrom, strand, exons}}``."""
    txs = {}
    with open(gtf_path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            chrom, _, _, s, e, _, strand, _, attrs = f
            tx = _gtf_attr(attrs, "transcript_id")
            if tx is None:
                continue
            d = txs.get(tx)
            if d is None:
                d = {"chrom": chrom, "strand": strand, "exons": []}
                txs[tx] = d
            d["exons"].append((int(s), int(e)))
    return txs


def transcript_sequence(fa: FastaIndex, tx: dict) -> str:
    """Stitch exon sequences from the genome; reverse-complement on minus strand."""
    parts = [fa.fetch(tx["chrom"], s, e) for s, e in sorted(tx["exons"])]
    seq = "".join(parts).upper()
    if tx["strand"] == "-":
        seq = reverse_complement(seq)
    return seq


_STOPS = {"TAA", "TAG", "TGA"}


def find_longest_orf(seq: str, min_aa: int = 30):
    """Longest ATG-to-stop ORF across the three forward frames of ``seq``.

    Returns ``(frame, start_idx, stop_codon_end_excl, aa_length)`` or ``None``.
    Indices are 0-based transcript positions; ``stop_codon_end_excl`` is the
    position just after the stop codon's last base."""
    n = len(seq)
    best = None
    for frame in range(3):
        i = frame
        while i + 3 <= n:
            if seq[i:i + 3] == "ATG":
                j = i + 3
                stop = None
                while j + 3 <= n:
                    if seq[j:j + 3] in _STOPS:
                        stop = j
                        break
                    j += 3
                if stop is None:
                    break  # no in-frame stop from this ATG; later ATGs same fate
                aa = (stop - i) // 3
                if aa >= min_aa and (best is None or aa > best[3]):
                    best = (frame, i, stop + 3, aa)
                i = stop + 3
            else:
                i += 3
    return best


def tx_pos_to_genome(tx: dict, tx_pos: int):
    """Convert 0-based transcript position to 1-based genomic coordinate."""
    exons = sorted(tx["exons"])
    if tx["strand"] == "+":
        cur = 0
        for s, e in exons:
            ln = e - s + 1
            if tx_pos < cur + ln:
                return s + (tx_pos - cur)
            cur += ln
    else:
        cur = 0
        for s, e in reversed(exons):
            ln = e - s + 1
            if tx_pos < cur + ln:
                return e - (tx_pos - cur)
            cur += ln
    return None


def last_junction_tx_pos(tx: dict):
    """0-based transcript position of the first base of the last exon
    (== position of the last exon-exon junction). None if mono-exon."""
    exons = sorted(tx["exons"])
    if len(exons) < 2:
        return None
    if tx["strand"] == "+":
        return sum(e - s + 1 for s, e in exons[:-1])
    return sum(e - s + 1 for s, e in exons[1:])


def predict_orfs_for_matrix(gtf_path: str, fasta_path: str,
                            min_orf_aa: int = 30, nmd_threshold: int = 50,
                            verbose_every: int = 5000) -> pd.DataFrame:
    """Predict an ORF + NMD status for every transcript in a matrix-collapse GTF.

    Returns a DataFrame indexed by isoform with the same column names pigeon
    writes when ORF prediction is enabled: ``coding, ORF_length, CDS_length,
    CDS_genomic_start, CDS_genomic_end, predicted_NMD``.

    NMD rule: stop codon's last base sits more than ``nmd_threshold`` nt upstream
    of the first base of the last exon-exon junction."""
    print(f"\n[orf] parsing matrix GTF {Path(gtf_path).name} ...")
    txs = parse_matrix_gtf(gtf_path)
    print(f"[orf]   {len(txs)} transcripts")
    fa = FastaIndex(fasta_path)

    rows = []
    n = len(txs)
    for i, (iso, tx) in enumerate(txs.items()):
        if verbose_every and i and i % verbose_every == 0:
            print(f"[orf]   {i}/{n} ...")
        seq = transcript_sequence(fa, tx)
        orf = find_longest_orf(seq, min_aa=min_orf_aa)
        if orf is None:
            rows.append({
                "isoform": iso, "coding": "non_coding",
                "ORF_length": "", "CDS_length": "",
                "CDS_genomic_start": "", "CDS_genomic_end": "",
                "predicted_NMD": "FALSE",
            })
            continue
        frame, tx_start, tx_stop_end, aa = orf
        cds_g_a = tx_pos_to_genome(tx, tx_start)
        cds_g_b = tx_pos_to_genome(tx, tx_stop_end - 1)
        g_lo, g_hi = (cds_g_a, cds_g_b) if cds_g_a <= cds_g_b else (cds_g_b, cds_g_a)
        lj = last_junction_tx_pos(tx)
        stop_first_base = tx_stop_end - 3
        if lj is None:
            nmd = False
        else:
            stop_last_base = stop_first_base + 2
            nt_between = lj - stop_last_base - 1
            nmd = nt_between > nmd_threshold
        rows.append({
            "isoform": iso, "coding": "coding",
            "ORF_length": aa,
            "CDS_length": tx_stop_end - tx_start,
            "CDS_genomic_start": g_lo,
            "CDS_genomic_end": g_hi,
            "predicted_NMD": "TRUE" if nmd else "FALSE",
        })
    fa.close()
    out = pd.DataFrame(rows).set_index("isoform")
    n_cod = (out["coding"] == "coding").sum()
    n_nmd = (out["predicted_NMD"] == "TRUE").sum()
    print(f"[orf] done: {n_cod}/{n} coding, {n_nmd} predicted NMD")
    return out


# ---------------------------------------------------------------------------
# Biotype decision tree
# ---------------------------------------------------------------------------

def predict_biotype(row, gene_biotype="protein_coding", min_orf=30):
    """Predict a GENCODE-style biotype for one SQANTI3/pigeon-classified isoform.

    Decision tree (first match wins):

    1. ``subcategory`` mentions intron retention -> ``retained_intron``
    2. no real ORF (``ORF_length < min_orf`` or ``coding != 'coding'``):
       parent protein-coding -> ``protein_coding_CDS_not_defined``;
       else the parent biotype (or ``no_ORF``)
    3. ``predicted_NMD`` true -> ``nonsense_mediated_decay``
    4. otherwise -> ``protein_coding``
    """
    coding = str(row.get("coding", "")).strip().lower()
    nmd = str(row.get("predicted_NMD", "")).strip().upper()
    subcat = str(row.get("subcategory", "")).strip().lower()
    orf_len = pd.to_numeric(row.get("ORF_length"), errors="coerce")

    if "intron_retention" in subcat or "retained_intron" in subcat:
        return "retained_intron"

    parent_pc = (str(gene_biotype) == "protein_coding")
    has_orf = pd.notna(orf_len) and orf_len >= min_orf and coding == "coding"

    if not has_orf:
        if parent_pc:
            return "protein_coding_CDS_not_defined"
        return gene_biotype if gene_biotype and gene_biotype != "unknown" else "no_ORF"

    if nmd in ("TRUE", "T", "1", "YES"):
        return "nonsense_mediated_decay"
    return "protein_coding"


# ---------------------------------------------------------------------------
# High-level entry point
# ---------------------------------------------------------------------------

def _guess_matrix_gtf(clf_path):
    """Look for a matrix GTF next to the classification
    (``X_classification.txt`` -> ``X.gtf``)."""
    p = Path(clf_path)
    for suf in ("_classification.txt", "_classification.tsv"):
        if p.name.endswith(suf):
            base = p.name[: -len(suf)]
            for ext in (".gtf", ".gff", ".gff3"):
                cand = p.parent / (base + ext)
                if cand.exists():
                    return str(cand)
    return None


def predict_pigeon_biotypes(source, *, gencode_gtf=None, gene_biotypes=None,
                            min_orf=30, fasta=None, matrix_gtf=None,
                            nmd_threshold=50, restrict_isoforms=None,
                            structural_categories=None, gene_biotype_cache=None,
                            return_audit=False, verbose=True):
    """Predict a biotype for every (or a subset of) pigeon isoform.

    Parameters
    ----------
    source
        Path to a pigeon/SQANTI3 ``classification.txt`` **or** a ``DataFrame``
        that already contains the classification columns (e.g. a slice of
        ``adata.var``). When a DataFrame is passed its index is used as the
        isoform id unless it has an ``isoform`` column.
    gencode_gtf
        GENCODE reference GTF, scanned for parent-gene ``gene_type`` (used by the
        decision tree's no-ORF branch). Optional but recommended; without it the
        parent biotype defaults to ``protein_coding`` and a note is printed.
    gene_biotypes
        Pre-computed ``{gene_name: gene_type}`` mapping; if given, ``gencode_gtf``
        is not scanned.
    min_orf
        Minimum ORF length (aa) to call an isoform coding (default 30).
    fasta, matrix_gtf, nmd_threshold
        Only used as a fallback when the classification lacks ORF info: predicts
        ORF/CDS/NMD in-house from ``matrix_gtf`` + genome ``fasta`` (matrix GTF is
        auto-detected next to the classification file if not given).
    restrict_isoforms
        Optional iterable of isoform ids to keep (e.g. just the pigeon isoforms
        present in your matrix) — saves time on large classification files.
    structural_categories
        Optional set of structural categories to keep, e.g.
        ``{"novel_not_in_catalog"}`` to reproduce the original NNC-only behaviour.
        Default: keep all.
    return_audit
        If True, also return the full per-isoform audit DataFrame.

    Returns
    -------
    pandas.Series  (or ``(Series, DataFrame)`` if ``return_audit``)
        ``isoform id -> predicted biotype`` string.
    """
    # ---- load the classification ----
    if isinstance(source, pd.DataFrame):
        df = source.copy()
        if "isoform" not in df.columns:
            df = df.reset_index().rename(columns={df.index.name or "index": "isoform"})
        clf_path = None
    else:
        clf_path = str(source)
        if verbose:
            print(f"\n=== {Path(clf_path).name} ===")
        df = pd.read_csv(clf_path, sep="\t", dtype=str, low_memory=False,
                         usecols=lambda c: c in NEEDED)
        if "isoform" not in df.columns:
            raise ValueError(f"{clf_path}: no 'isoform' column")
    if verbose:
        print(f"[bt] {len(df)} rows loaded")

    if restrict_isoforms is not None:
        keep = set(map(str, restrict_isoforms))
        df = df[df["isoform"].astype(str).isin(keep)]
        if verbose:
            print(f"[bt] {len(df)} rows after restrict_isoforms")
    if structural_categories:
        df = df[df["structural_category"].isin(set(structural_categories))]
        if verbose:
            print(f"[bt] {len(df)} rows after structural_categories filter")
    if not len(df):
        empty = pd.Series(dtype=object, name="isoform_biotype")
        return (empty, df) if return_audit else empty

    # ---- in-house ORF prediction fallback (only if pigeon wrote none) ----
    n_coding = 0
    if "coding" in df.columns:
        n_coding = (df["coding"].astype(str).str.lower() == "coding").sum()
    if n_coding == 0 and clf_path is not None:
        gtf_for_orf = matrix_gtf or _guess_matrix_gtf(clf_path)
        if fasta and gtf_for_orf:
            if verbose:
                print(f"[bt] classification lacks ORF info; predicting in-house "
                      f"from {Path(gtf_for_orf).name} + {Path(fasta).name}")
            orf_df = predict_orfs_for_matrix(
                gtf_for_orf, fasta, min_orf_aa=min_orf, nmd_threshold=nmd_threshold)
            df = df.set_index("isoform")
            for col in ("coding", "ORF_length", "CDS_length",
                        "CDS_genomic_start", "CDS_genomic_end", "predicted_NMD"):
                df[col] = orf_df[col].reindex(df.index)
            df = df.reset_index()
            n_coding = (df["coding"].astype(str).str.lower() == "coding").sum()
            if verbose:
                print(f"[bt] after in-house ORF prediction: {n_coding} coding rows")
        elif verbose:
            sys.stderr.write(
                "[bt] NOTE: classification has no ORF info and no fasta/matrix_gtf "
                "was given. Isoforms without an ORF call will fall back to their "
                "parent-gene biotype (or 'no_ORF'). Pass fasta= + matrix_gtf= to "
                "predict ORFs in-house, or rerun pigeon classify with the genome "
                "FASTA.\n")

    # ---- parent-gene biotypes ----
    if gene_biotypes is None:
        if gencode_gtf is not None:
            genes = (df["associated_gene"].dropna().astype(str).unique()
                     if "associated_gene" in df.columns else None)
            gene_biotypes = load_gene_biotypes(
                gencode_gtf, genes, cache=gene_biotype_cache, verbose=verbose)
        else:
            gene_biotypes = {}
            if verbose:
                print("[bt] no gencode_gtf / gene_biotypes given — parent biotype "
                      "defaults to 'protein_coding' in the no-ORF branch.")

    def _parent(g):
        if pd.isna(g):
            return "protein_coding"
        return gene_biotypes.get(str(g), "protein_coding" if not gene_biotypes else "unknown")

    df["gene_biotype"] = df["associated_gene"].map(_parent) \
        if "associated_gene" in df.columns else "protein_coding"
    df["isoform_biotype"] = df.apply(
        lambda r: predict_biotype(r, gene_biotype=r["gene_biotype"], min_orf=min_orf),
        axis=1)

    audit = df.set_index("isoform")
    series = audit["isoform_biotype"]
    if verbose:
        vc = series.value_counts()
        print(f"[bt] predicted biotypes for {len(series)} pigeon isoforms:")
        print(vc.to_string())
    return (series, audit) if return_audit else series
