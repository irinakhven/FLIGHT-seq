#!/usr/bin/env python
"""Put every caller's output into one shape, so the scoring is the same scoring.

    python normalize_gtf.py -i isoquant.transcript_models.gtf -o iq.gtf \
        --contig chr1 --counts transcript_model_counts.tsv --tool isoquant

Emits a GTF with, per model, one `transcript` row followed by its `exon` rows,
carrying `transcript_id`, `gene_id` and `n_reads`.

WHY n_reads GOES ON EVERY ROW, NOT JUST THE transcript ROW

The matched-size sweep filters models by read support. flightcollapse writes
n_reads on the transcript row *and* on each of its exon rows, which lets the
filter be a single stateless pass that cannot orphan an exon from its parent.
Doing the same for every tool means one filter serves all of them, instead of a
per-tool filter that is a per-tool opportunity to get it wrong.

WHY THE COUNTS ARE FORCED IN FROM OUTSIDE

Most callers report abundance in a side file, in their own format, and several
report it per cell. A model with no count would silently sort as zero and drop
out at the first threshold, so a model that is present but uncounted is written
with n_reads "-1" and reported. -1 survives every `>= threshold` filter for
non-negative thresholds, which is the honest default: we know the model exists,
we do not know its support, and dropping it would flatter the tool's precision.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import OrderedDict, defaultdict

GTF_ATTR = re.compile(r'(\S+)\s+"([^"]*)"')
GFF_ATTR = re.compile(r'([^=;]+)=([^;]*)')
# attributes worth carrying through: eval_masking.py reads these when present
CARRY = ("category", "posterior_real", "n_molecules", "gene_name", "transcript_type")
# tools that already write their own support attribute; used when --counts is
# absent, so normalizing flightcollapse output is a no-op on its numbers
SELF_COUNT = ("n_reads", "n_molecules", "read_count", "reads", "fl_count")


def _open(path, mode="rt"):
    return gzip.open(path, mode) if str(path).endswith(".gz") else open(path, mode)


def parse_attrs(field):
    """GTF (key "value";) and GFF3 (key=value;) in one function."""
    d = dict(GTF_ATTR.findall(field))
    if not d:
        d = {k.strip(): v.strip() for k, v in GFF_ATTR.findall(field)}
    return d


def transcript_id_of(attrs, feature):
    for k in ("transcript_id", "ID", "Parent", "transcript"):
        v = attrs.get(k)
        if not v:
            continue
        # GFF3 commonly namespaces: Parent=transcript:ENST...  ID=exon:ENST...:3
        if ":" in v and v.split(":", 1)[0] in ("transcript", "exon", "mRNA", "CDS"):
            v = v.split(":", 1)[1]
        if feature == "exon" and k == "ID":
            continue          # an exon's own ID is not its transcript
        return v.split(",")[0]
    return None


# --------------------------------------------------------------------------- #
def load_counts(path, id_col, val_col):
    """id -> float. `val_col` may be an index (1-based), a column name, or `sum`."""
    if not path:
        return {}
    with _open(path) as fh:
        sample = fh.read(8192)
    delim = "\t"
    if sample.count(",") > sample.count("\t"):
        delim = ","

    out = {}
    with _open(path) as fh:
        rows = csv.reader(fh, delimiter=delim)
        header = None
        for row in rows:
            if not row:
                continue
            if header is None:
                first = row[0].lstrip("#").strip()
                numericish = len(row) > 1 and _num(row[1]) is not None
                if not numericish or not _looks_like_id(first):
                    header = [c.lstrip("#").strip() for c in row]
                    continue
                header = [f"c{i+1}" for i in range(len(row))]  # headerless
            i = _resolve(id_col, header, default=0)
            key = row[i].strip()
            if not key:
                continue
            if val_col == "sum":
                vals = [_num(c) for j, c in enumerate(row) if j != i]
                v = sum(x for x in vals if x is not None)
            else:
                j = _resolve(val_col, header, default=1)
                v = _num(row[j]) if j < len(row) else None
                if v is None:
                    continue
            out[key] = out.get(key, 0.0) + v
    return out


def _num(s):
    try:
        return float(str(s).strip())
    except (TypeError, ValueError):
        return None


def _looks_like_id(s):
    return bool(s) and _num(s) is None


def _resolve(spec, header, default):
    if spec is None:
        return default
    s = str(spec)
    if s.isdigit():
        return int(s) - 1
    for i, h in enumerate(header or ()):
        if h == s:
            return i
    return default


# --------------------------------------------------------------------------- #
def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-i", "--input", required=True)
    ap.add_argument("-o", "--output", required=True)
    ap.add_argument("--tool", default="tool", help="prefixes synthesised gene ids")
    ap.add_argument("--contig", default=None, help="keep only this contig")
    ap.add_argument("--counts", default=None, help="side file of read support")
    ap.add_argument("--count-id-col", default=None,
                    help="1-based index or column name of the model id (default 1)")
    ap.add_argument("--count-val-col", default=None,
                    help="1-based index, column name, or 'sum' to add every "
                         "numeric column (per-cell matrices need 'sum')")
    ap.add_argument("--count-scale", type=float, default=1.0)
    ap.add_argument("--min-exons", type=int, default=1)
    ap.add_argument("--quiet", action="store_true")
    a = ap.parse_args()

    counts = load_counts(a.counts, a.count_id_col, a.count_val_col)

    tx = OrderedDict()
    skipped_contig = 0
    with _open(a.input) as fh:
        for ln in fh:
            if ln.startswith("#"):
                continue
            f = ln.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            feat = f[2].lower()
            if feat not in ("exon", "transcript", "mrna"):
                continue
            if a.contig and f[0] != a.contig:
                skipped_contig += 1
                continue
            attrs = parse_attrs(f[8])
            tid = transcript_id_of(attrs, feat)
            if not tid:
                continue
            d = tx.get(tid)
            if d is None:
                d = tx[tid] = {"contig": f[0], "strand": f[6], "src": f[1],
                               "exons": [], "attrs": {}, "self_count": None}
            for k in CARRY:
                if k in attrs and k not in d["attrs"]:
                    d["attrs"][k] = attrs[k]
            if d.get("self_count") is None:
                for k in SELF_COUNT:
                    v = _num(attrs.get(k))
                    if v is not None:
                        d["self_count"] = v
                        break
            if "gene_id" in attrs and "gene_id" not in d["attrs"]:
                d["attrs"]["gene_id"] = attrs["gene_id"]
            if feat == "exon":
                d["exons"].append((int(f[3]), int(f[4])))

    # ---- match counts, tolerating the id decorations tools add --------------
    def lookup(tid):
        if tid in counts:
            return counts[tid]
        base = tid.split("|")[0]
        if base in counts:
            return counts[base]
        stripped = re.sub(r"\.\d+$", "", tid)
        return counts.get(stripped)

    n_uncounted = n_dropped = 0
    written = 0
    with open(a.output, "w") as out:
        out.write(f"##normalized-by normalize_gtf.py tool={a.tool}\n")
        for tid, d in tx.items():
            if len(d["exons"]) < a.min_exons or not d["exons"]:
                n_dropped += 1
                continue
            d["exons"].sort()
            # a --counts file always wins; otherwise fall back to whatever
            # support attribute the tool wrote itself
            c = lookup(tid) if counts else d.get("self_count")
            if c is None:
                n_reads = -1
                if counts:
                    n_uncounted += 1
            else:
                n_reads = int(round(c * a.count_scale))
            gid = d["attrs"].get("gene_id") or f"{a.tool}_{tid}"
            extra = "".join(f' {k} "{d["attrs"][k]}";' for k in CARRY
                            if k in d["attrs"])
            attr = (f'gene_id "{gid}"; transcript_id "{tid}"; '
                    f'n_reads "{n_reads}";{extra}')
            start, end = d["exons"][0][0], d["exons"][-1][1]
            out.write(f'{d["contig"]}\t{a.tool}\ttranscript\t{start}\t{end}\t.\t'
                      f'{d["strand"]}\t.\t{attr}\n')
            for s, e in d["exons"]:
                out.write(f'{d["contig"]}\t{a.tool}\texon\t{s}\t{e}\t.\t'
                          f'{d["strand"]}\t.\t{attr}\n')
            written += 1

    if not a.quiet:
        print(f"[normalize:{a.tool}] {written:,} models -> {a.output}")
        if skipped_contig:
            print(f"[normalize:{a.tool}] {skipped_contig:,} rows off {a.contig}")
        if n_dropped:
            print(f"[normalize:{a.tool}] {n_dropped:,} records had no exons, dropped")
        if counts:
            print(f"[normalize:{a.tool}] counts file had {len(counts):,} ids; "
                  f"{n_uncounted:,} models got no count (written as n_reads -1)")
            if n_uncounted and written and n_uncounted / written > 0.05:
                print(f"[normalize:{a.tool}] WARNING: more than 5% uncounted -- the "
                      "id spaces of the GTF and the counts file probably differ, "
                      "and every sweep threshold for this tool is then meaningless",
                      file=sys.stderr)
    if written == 0:
        print(f"[normalize:{a.tool}] nothing written -- wrong contig or format?",
              file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
