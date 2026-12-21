"""
Per-sample factors of variability, read from the master sample sheet.

The sheet encodes one fact only in the row fill colour, so the colour is read
too and exposed as `seq_platform`:
    blue  #9FC5E8 -> short reads
    pink  #EAD1DC -> long reads (short reads were done first)
    grey  #D9D9D9 -> discarded / low quality
"""
import os
import re
import numpy as np
import pandas as pd

from . import config as C
from .io_utils import canonical_bd_id

COLOUR_MEANING = {
    "FF9FC5E8": "short_reads",
    "FFEAD1DC": "long_reads",
    "FFD9D9D9": "discarded",
    "FFCCCCCC": "discarded",
}


# ------------------------------------------------------------------- reading

def _dominant_fill(ws, row, n_cols):
    from collections import Counter
    seen = Counter()
    for col in range(1, n_cols + 1):
        fill = ws.cell(row, col).fill
        if fill is not None and fill.fill_type == "solid":
            try:
                rgb = fill.start_color.rgb
            except Exception:
                rgb = None
            if isinstance(rgb, str):
                seen[rgb] += 1
    return seen.most_common(1)[0][0] if seen else None


def pick_worksheet(wb, tab=None):
    """The worksheet to read, tolerating a renamed tab.

    The sheet's tab was "samples" and became "ALL_samples"; a hard-coded name
    turns that rename into a KeyError in the middle of a run. Try the configured
    name, then the known alternatives, then the only worksheet if there is just
    one — and say which was used, because silently reading a different tab would
    be worse than failing.
    """
    names = [tab or C.SAMPLE_SHEET_TAB]
    names += [n for n in getattr(C, "SAMPLE_SHEET_TAB_FALLBACKS", []) if n not in names]
    for n in names:
        if n in wb.sheetnames:
            if n != names[0]:
                print(f"  ! worksheet {names[0]!r} not found; using {n!r}")
            return wb[n]
    if len(wb.sheetnames) == 1:
        print(f"  ! none of {names} found; using the only worksheet "
              f"{wb.sheetnames[0]!r}")
        return wb[wb.sheetnames[0]]
    raise SystemExit(
        f"no worksheet among {names} in the sample sheet; it has "
        f"{wb.sheetnames}. Set config.SAMPLE_SHEET_TAB to the right one.")


def read_sample_sheet(path=None, tab=None, n_cols=None):
    """Return one tidy row per sample in the sheet, plus the fill colour.

    n_cols defaults to however many columns the sheet actually has. It used to
    be fixed at 26, which silently dropped any column added to the right — the
    Nov 2026 sheet inserted two (Lysis buffer, Lysis time) and pushed Notes past
    the edge.
    """
    import openpyxl

    path = path or C.SAMPLE_SHEET
    wb = openpyxl.load_workbook(path, data_only=True)
    ws = pick_worksheet(wb, tab)
    if n_cols is None:
        n_cols = max(1, ws.max_column)

    headers = [ws.cell(1, c).value for c in range(1, n_cols + 1)]
    rows = []
    for r in range(2, ws.max_row + 1):
        sid_raw = ws.cell(r, 2).value
        if sid_raw in (None, ""):
            continue
        rec = {headers[c - 1]: ws.cell(r, c).value for c in range(1, n_cols + 1)}
        rec["_row"] = r
        rec["_sample_id_raw"] = str(sid_raw)
        rec["sample_id"] = canonical_bd_id(re.sub(r"\s*\(.*?\)", "", str(sid_raw)).strip())
        colour = _dominant_fill(ws, r, n_cols)
        rec["_fill"] = colour
        rec["seq_platform"] = COLOUR_MEANING.get(colour, "unannotated")
        rows.append(rec)
    return pd.DataFrame(rows)


# ------------------------------------------------------------------- cleaning

_NUM_RE = re.compile(r"-?\d+(?:\.\d+)?")


def _to_numeric(value):
    """Best-effort numeric read of a messy cell ('20.6', '3000-6000*', '-')."""
    if value is None:
        return np.nan
    if isinstance(value, (int, float)) and not isinstance(value, bool):
        return float(value)
    s = str(value).strip()
    if s in {"", "-", "NA", "na", "None", "nan", "?"}:
        return np.nan
    hits = _NUM_RE.findall(s.replace(",", "."))
    if not hits:
        return np.nan
    return float(np.mean([float(h) for h in hits]))     # '3000-6000' -> 4500


def _to_categorical(value):
    if value is None:
        return "unknown"
    s = re.sub(r"\s+", " ", str(value)).strip()
    return s if s and s not in {"-", "nan", "None"} else "unknown"


def build_factor_table(sheet_df, factors=None):
    """Reduce the raw sheet to the configured factor columns, typed and named."""
    factors = factors or C.FACTORS
    out = pd.DataFrame(index=sheet_df.index)
    out["sample_id"] = sheet_df["sample_id"].values
    out["sample_id_raw"] = sheet_df["_sample_id_raw"].values
    out["seq_platform"] = sheet_df["seq_platform"].values

    for col, short, kind in factors:
        if col not in sheet_df.columns:
            print(f"  ! sheet column not found, skipping factor: {col!r}")
            continue
        raw = sheet_df[col]
        if kind == "numeric":
            vals = raw.map(_to_numeric)
            if short in getattr(C, "NUMERIC_MISSING_AS_ZERO", []):
                vals = vals.fillna(0.0)
            out[short] = vals
        else:
            out[short] = raw.map(_to_categorical)
    return out.drop_duplicates(subset="sample_id", keep="first").set_index("sample_id")


def apply_derived_samples(table, derived=None, verbose=True):
    """Fill a derivative library's factors from the sample it was made from.

    A second library off one sample (ribo-depleted, re-prepped) has no row of
    its own in the sheet, so every factor comes through missing and the sample
    silently disappears from every figure split by age or batch. Here it takes
    its parent's values for anything it does not state itself.

    A value the derivative states explicitly wins over the parent's; the parent
    must already be in the table, or the entry is reported and skipped.
    """
    derived = C.DERIVED_SAMPLES if derived is None else derived
    if not derived:
        return table
    df = table.copy()
    protected = {"sample_id_raw"}
    for child, spec in derived.items():
        parent = spec.get("from")
        if parent is None or parent not in df.index:
            if verbose:
                print(f"  ! derived sample {child}: parent {parent!r} is not in the "
                      f"sheet, left as is")
            continue
        if child not in df.index:
            # no row at all: start from an empty one so the inheritance lands
            df.loc[child] = pd.Series({c: np.nan for c in df.columns}, name=child)
            if verbose:
                print(f"  {child}: no sheet row, created from {parent}")
        src = df.loc[parent]
        filled = []
        for col in df.columns:
            if col in protected or col in spec:
                continue
            cur = df.at[child, col]
            blank = (pd.isna(cur) if not isinstance(cur, str)
                     else str(cur).strip().lower() in {"", "unknown", "nan", "none"})
            if blank and not (pd.isna(src[col]) if not isinstance(src[col], str)
                              else str(src[col]).strip().lower() in
                              {"", "unknown", "nan", "none"}):
                df.at[child, col] = src[col]
                filled.append(col)
        for col, val in spec.items():
            if col == "from" or col not in df.columns:
                continue
            df.at[child, col] = val
        if verbose and filled:
            print(f"  {child} inherits from {parent}: {', '.join(sorted(filled))}")
    return df


def apply_factor_overrides(table, overrides=None, verbose=True):
    """Force per-sample factor values from config.FACTOR_OVERRIDES.

    Applied last, so it wins over both the sheet and any inherited value. A
    sample named here that is not in the table is reported rather than created:
    an override is a correction to a real sample, and a typo in the id should
    be visible, not silently add a row.
    """
    overrides = C.FACTOR_OVERRIDES if overrides is None else overrides
    if not overrides:
        return table
    df = table.copy()
    for sid, spec in overrides.items():
        if sid not in df.index:
            if verbose:
                print(f"  ! factor override for {sid}: not among the loaded "
                      f"samples, ignored")
            continue
        applied = []
        for col, val in spec.items():
            if col not in df.columns:
                if verbose:
                    print(f"  ! factor override {sid}.{col}: no such factor, ignored")
                continue
            before = df.at[sid, col]
            df.at[sid, col] = val
            applied.append(f"{col}: {before!r} -> {val!r}")
        if verbose and applied:
            print(f"  {sid} overridden: {'; '.join(applied)}")
    return df


def factor_types(table, factors=None):
    """{short_name: 'numeric'|'categorical'} for the factors present in `table`."""
    factors = factors or C.FACTORS
    types = {short: kind for _, short, kind in factors if short in table.columns}
    types["seq_platform"] = "categorical"
    return types


def informative_factors(table, types=None, max_levels=None):
    """Drop factors that are constant, all-missing, or too fine-grained."""
    types = types or factor_types(table)
    max_levels = max_levels or C.MAX_CATEGORICAL_LEVELS
    keep = {}
    for name, kind in types.items():
        if name not in table.columns:
            continue
        col = table[name]
        if kind == "numeric":
            vals = pd.to_numeric(col, errors="coerce").dropna()
            if vals.nunique() > 1:
                keep[name] = kind
        else:
            vals = col.astype(str).replace("unknown", np.nan).dropna()
            n = vals.nunique()
            if 1 < n <= max_levels:
                keep[name] = kind
    return keep


# -------------------------------------------------------------------- caching

def _release_rows(table):
    keep = C.RELEASE_SAMPLES.difference(C.EXCLUDE_SAMPLES)
    return table.loc[table.index.isin(keep)]


def load_or_build(path_csv=None, sheet=None, tab=None, force=False):
    """Read the cached factor table, or rebuild it from the xlsx."""
    path_csv = path_csv or C.SAMPLE_METADATA_CSV
    if os.path.exists(path_csv) and not force:
        # also applied to the cache, so a derived sample added to the config
        # takes effect without having to rebuild from the xlsx. It is a no-op
        # once the values are in.
        table = apply_factor_overrides(
            apply_derived_samples(pd.read_csv(path_csv, index_col=0)))
        return _release_rows(table)

    sheet = sheet or C.SAMPLE_SHEET
    if not os.path.exists(sheet):
        raise FileNotFoundError(
            f"neither the cached factor table ({path_csv}) nor the sample sheet "
            f"({sheet}) was found — point config.SAMPLE_SHEET at the xlsx")

    table = build_factor_table(read_sample_sheet(sheet, tab))
    table = apply_derived_samples(table)
    table = _release_rows(apply_factor_overrides(table))
    os.makedirs(os.path.dirname(path_csv), exist_ok=True)
    table.to_csv(path_csv)
    print(f"  wrote factor table: {path_csv}  ({len(table)} samples)")
    return table


def attach_derived(table, summary_df, derived=None):
    """Merge data-derived covariates (depth, cell count, %MT) into the table."""
    derived = derived or C.DERIVED_FACTORS
    if summary_df is None or summary_df.empty:
        return table
    df = table.copy()
    s = summary_df.set_index("sample")
    for col, short, _ in derived:
        if col in s.columns:
            df[short] = pd.to_numeric(s[col], errors="coerce").reindex(df.index)
    return df
