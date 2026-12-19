#!/usr/bin/env bash
if [[ -z "${FLIGHTSEQ_ROOT:-}" || -z "${FLIGHTSEQ_DATA:-}" ]]; then
  source "$(dirname "${BASH_SOURCE[0]}")/../../setup.sh"
fi
# =============================================================================
# Swap the flightcollapse arm of the eight-caller benchmark from 0.5.1 to the
# 0.6.2 catalogues (3' tolerance 200 bp, 5' guard off, fragment filter on), and
# rebuild only what that changes.
#
#   bash bench_062.sh            # link, pigeon, tables, collect
#   bash bench_062.sh check      # say what it would do, change nothing
#   bash bench_062.sh link       # just re-point the flightcollapse arm
#   bash bench_062.sh pigeon     # just re-classify flightcollapse
#   bash bench_062.sh tables     # just threeway + upset + compose
#   bash bench_062.sh collect    # just bundle the JSONs for the artifact
#   bash bench_062.sh restore    # put the 0.5.1 arm back
#
# WHAT CHANGES AND WHAT DOES NOT
#
# One caller's catalogue changed. The other seven are untouched -- same BAMs,
# same models.gtf, same everything -- so their numbers must come out identical
# to the published eight-caller page, and that is worth checking rather than
# assuming. This script therefore reruns:
#
#   threeway  for flightcollapse ONLY. Each caller's threeway.<caller>.json is
#             computed independently, so regenerating one cannot disturb the
#             others, and the seven old files stay byte-for-byte as they are.
#   upset     for all eight. It is inherently cross-caller: every structure's
#             membership vector has a flightcollapse bit in it.
#   compose   for all eight, but only flightcollapse is re-classified by pigeon.
#
# THE SITE GRID IS NOT REBUILT, ON PURPOSE
#
# eval/match/sites.npz is the coordinate system every structure is hashed
# against. Rebuilding it would change the canonical position of splice sites for
# ALL EIGHT callers, so the seven untouched arms would come out with different
# numbers than the published page -- for no reason.
#
# It is safe to keep because 0.6.2's junctions are a strict subset of 0.5.1's.
# Neither post-hoc rule invents a junction: rule 1 merges models that already
# share an exact intron chain, and rule 2 only deletes. So every junction the
# new catalogue contains was already in the grid when it was built. The link
# stage checks this rather than taking it on faith.
#
# WHAT IT COSTS
#
# link ~2 min. pigeon ~15-25 min per sample, 3 at a time by default. tables
# ~20 min. Call it an hour.
#
# Overrides: DEV_ROOT, BENCH, HARNESS, NEW_ROOT, NEW_ARM, PIGEON_PAR, OUT
# =============================================================================
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

DEV_ROOT="${DEV_ROOT:-${FLIGHTSEQ_DATA}/flightcollapse_dev}"
BENCH="${BENCH:-$DEV_ROOT/bench_050}"
HARNESS="${HARNESS:-$HERE/bench_harness}"
export B50_BENCH="$BENCH"
NEW_ROOT="${NEW_ROOT:-$DEV_ROOT/runs_062}"   # FC050_ROOT for 02_fc_link.sh
NEW_ARM="${NEW_ARM:-hek}"                    # FC050_ARM
OUT="${OUT:-$DEV_ROOT/runs_062/bench}"
PIGEON_PAR="${PIGEON_PAR:-3}"
TAG="${TAG:-v051}"                           # suffix for the arm we move aside

STAGE="${1:-all}"
SAMPLES="kin hm nd"
TOOL=flightcollapse
ARM=full

_prefix() { case "$1" in kin) echo BD144_kin;; hm) echo BD144_HM;; nd) echo BD144_ND;; esac; }
say()  { printf '[b062 %s] %s\n' "$(date +%H:%M:%S)" "$*"; }
warn() { printf '[b062] WARNING: %s\n' "$*" >&2; }
die()  { printf '[b062] ERROR: %s\n' "$*" >&2; exit 1; }

[ -d "$BENCH" ] || die "no benchmark tree at $BENCH"
for f in 02_fc_link.sh 10_pigeon_all.sh 30_tables.sh config.wg.sh; do
  [ -s "$HARNESS/$f" ] || die "missing $HARNESS/$f"
done
RUNS="$BENCH/runs"; EVAL="$BENCH/eval"; PIG="$BENCH/pigeon"

# ---------------------------------------------------------------- the inputs
check_inputs() {
  local bad=0
  for s in $SAMPLES; do
    p=$(_prefix "$s")
    g="$NEW_ROOT/$NEW_ARM/$p/$p.gtf"
    q="$NEW_ROOT/$NEW_ARM/$p/$p.qc.json"
    [ -s "$g" ] || { warn "$s: no $g"; bad=1; continue; }
    [ -s "$q" ] || { warn "$s: no $q"; bad=1; continue; }
  done
  [ "$bad" -eq 0 ] || die "the 0.6.2 catalogues are not all there"
  # one arm, and say which -- the same guard run_threeway_060.sh grew, for the
  # same reason: nothing downstream can tell 200/-1 from 500/100 by looking
  python3 - "$NEW_ROOT/$NEW_ARM" BD144_kin BD144_HM BD144_ND <<'PY' || die "the inputs are not one coherent arm"
import json, os, sys
root = sys.argv[1]; arms = {}
for p in sys.argv[2:]:
    ph = json.load(open(os.path.join(root, p, f"{p}.qc.json"))).get("posthoc") or {}
    if not ph:
        sys.exit(f"[b062] ERROR: {p} has no posthoc block -- is {root} a 0.5.1 run?")
    arms.setdefault((ph.get("end3_tolerance"), ph.get("end5_window"),
                     bool(ph.get("subchain_filter")), ph.get("subchain_ratio")), []).append(p)
if len(arms) > 1:
    sys.exit("[b062] ERROR: the three samples were not run with the same posthoc settings")
(e3, e5, sc, ratio), _ = next(iter(arms.items()))
g = "OFF (the 3' end decides alone)" if (e5 is not None and e5 < 0) else f"{e5} bp"
print(f"   arm: end3_tolerance = {e3} bp | 5' guard {g} | fragment filter "
      f"{'on' if sc else 'OFF'} at ratio {ratio}")
PY
}

# ------------------------------------------------- junctions ⊆ the site grid
#
# Checked exactly, and without touching the 84 MB npz: the grid was built from
# the 0.5.1 catalogues that are still sitting in the benchmark tree, so it is
# enough to show the new junction set is contained in the old one. Neither
# post-hoc rule can invent a junction -- rule 1 merges models that already share
# an exact intron chain, rule 2 only deletes -- so containment is what we expect,
# and a violation would mean something other than the consolidation changed.
verify_subset() {
  [ -s "$EVAL/match/sites.npz" ] || die "no $EVAL/match/sites.npz -- the grid this
     reuses does not exist; build it with: bash $HARNESS/30_tables.sh sites"
  say "checking the new junctions against the catalogue the grid was built from"
  local ok=1
  for s in $SAMPLES; do
    p=$(_prefix "$s")
    old="$RUNS/$s/$TOOL/$ARM.$TAG/models.gtf"
    [ -s "$old" ] || old="$RUNS/$s/$TOOL/$ARM/models.gtf"
    new="$NEW_ROOT/$NEW_ARM/$p/$p.gtf"
    python3 - "$s" "$old" "$new" <<'PY' || ok=0
import sys

def junctions(path):
    """(contig, strand, donor, acceptor) for every intron, from exon rows."""
    out, prev = set(), None
    with open(path) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t")
            if len(f) < 9 or f[2] != "exon":
                continue
            tid = f[8]
            i = tid.find('transcript_id "')
            tid = tid[i+15:tid.find('"', i+15)] if i >= 0 else None
            c, a, b, st = f[0], int(f[3]), int(f[4]), f[6]
            if prev and prev[0] == tid and prev[1] == c:
                out.add((c, st, prev[2] + 1, a - 1))
            prev = (tid, c, b)
    return out

name, old, new = sys.argv[1], sys.argv[2], sys.argv[3]
O, N = junctions(old), junctions(new)
extra = N - O
print(f"   {name}: {len(N):,} junctions in 0.6.2, {len(O):,} in the grid's catalogue, "
      f"{len(extra):,} new")
if extra:
    print(f"   {name}: NOT a subset -- the site grid does not cover "
          f"{len(extra):,} junctions, e.g. {sorted(extra)[:3]}")
    sys.exit(1)
PY
  done
  [ "$ok" -eq 1 ] || die "the new catalogue contains junctions the site grid never saw.
     Rebuild it with \`bash $HARNESS/30_tables.sh sites\`, accepting that all eight
     callers' numbers then move and stop matching the published page."
}

# ---------------------------------------------------------------- stages
do_link() {
  check_inputs
  for s in $SAMPLES; do
    src="$RUNS/$s/$TOOL/$ARM"
    bak="$RUNS/$s/$TOOL/$ARM.$TAG"
    if [ -d "$src" ] && [ ! -d "$bak" ]; then
      cp -a "$src" "$bak" || die "$s: could not copy $src aside"
      say "$s: kept the 0.5.1 arm at $bak"
    elif [ -d "$bak" ]; then
      say "$s: 0.5.1 arm already kept at $bak"
    fi
  done
  verify_subset
  say "re-linking the flightcollapse arm from $NEW_ROOT/$NEW_ARM"
  FC050_ROOT="$NEW_ROOT" FC050_ARM="$NEW_ARM" bash "$HARNESS/02_fc_link.sh" \
    || die "02_fc_link.sh failed"
  for s in $SAMPLES; do
    n=$(grep -c $'\ttranscript\t' "$RUNS/$s/$TOOL/$ARM/models.gtf" 2>/dev/null || echo 0)
    o=$(grep -c $'\ttranscript\t' "$RUNS/$s/$TOOL/$ARM.$TAG/models.gtf" 2>/dev/null || echo 0)
    say "$s: $o (0.5.1) -> $n (0.6.2) models in the benchmark tree"
    [ "$n" -gt 0 ] || die "$s: the re-linked arm has no models"
    [ "$n" -lt "$o" ] || warn "$s: the new arm is not smaller than the old one -- is
     $NEW_ROOT really the consolidated run?"
  done
}

do_pigeon() {
  for s in $SAMPLES; do
    d="$PIG/$s/$TOOL"
    if [ -d "$d" ] && [ ! -d "$d.$TAG" ]; then
      mv "$d" "$d.$TAG" || die "$s: could not move $d aside"
      say "$s: kept the 0.5.1 classification at $d.$TAG"
    elif [ -d "$d" ]; then
      rm -rf "$d"   # a second run of this stage: the .v051 copy is already safe
      say "$s: cleared a previous 0.6.2 classification"
    fi
  done
  say "pigeon classify, flightcollapse only ($PIGEON_PAR at a time)"
  PIGEON_PAR="$PIGEON_PAR" bash "$HARNESS/10_pigeon_all.sh" "$TOOL" \
    || die "10_pigeon_all.sh failed"
  for s in $SAMPLES; do
    [ -s "$PIG/$s/$TOOL/$TOOL.done" ] \
      || warn "$s: no $PIG/$s/$TOOL/$TOOL.done -- composition will fall back"
  done
}

do_tables() {
  [ -s "$RUNS/kin/$TOOL/$ARM/models.gtf" ] || die "link first (bash $0 link)"
  # threeway is per-caller and independent, so only the changed one is redone
  # and the seven other JSONs stay exactly as they are
  say "three-way, flightcollapse only"
  ALL_CALLERS="$TOOL" bash "$HARNESS/30_tables.sh" threeway || die "threeway failed"
  say "upset, all eight (it is cross-caller by construction)"
  bash "$HARNESS/30_tables.sh" upset || die "upset failed"
  say "composition, all eight"
  bash "$HARNESS/30_tables.sh" compose || die "compose failed"
}

do_collect() {
  mkdir -p "$OUT"
  local n=0
  for f in "$EVAL/match"/threeway.*.json "$EVAL/match"/upset.*.json \
           "$EVAL/match/sites.json" "$EVAL/composition.json"; do
    [ -s "$f" ] || continue
    cp -f "$f" "$OUT/" && n=$((n+1))
  done
  # the arm these tables describe, so the artifact cannot be mislabelled
  python3 - "$NEW_ROOT/$NEW_ARM" "$OUT/arm.json" BD144_kin BD144_HM BD144_ND <<'PY'
import json, os, sys
root, out = sys.argv[1], sys.argv[2]
rows = {}
for p in sys.argv[3:]:
    q = json.load(open(os.path.join(root, p, f"{p}.qc.json")))
    ph = q["posthoc"]
    rows[p] = {k: ph.get(k) for k in
               ("end3_tolerance", "end5_window", "subchain_filter", "subchain_ratio",
                "models_before", "models_after", "end3_models_absorbed",
                "subchain_removed", "subchain_reads_folded")}
    rows[p]["assigned"] = q.get("read_stat_rows", 0)
    rows[p]["unassigned"] = q.get("reads_unassigned", 0)
one = next(iter(rows.values()))
json.dump({"tool": "flightcollapse", "version": "0.6.2", "source": root,
           "end3_tolerance": one["end3_tolerance"], "end5_window": one["end5_window"],
           "subchain_filter": one["subchain_filter"], "subchain_ratio": one["subchain_ratio"],
           "per_sample": rows}, open(out, "w"), indent=1)
print(f"   wrote {out}")
PY
  say "$n tables + arm.json under $OUT"
  ( cd "$OUT" && tar czf "$DEV_ROOT/bench_062_tables.tar.gz" ./*.json ) \
    && say "bundle: $DEV_ROOT/bench_062_tables.tar.gz ($(du -h "$DEV_ROOT/bench_062_tables.tar.gz" | cut -f1))"
  echo
  say "send me $DEV_ROOT/bench_062_tables.tar.gz and I will rebuild the artifact"
}

do_restore() {
  for s in $SAMPLES; do
    b="$RUNS/$s/$TOOL/$ARM.$TAG"
    [ -d "$b" ] || { warn "$s: no $b to restore from"; continue; }
    rm -rf "$RUNS/$s/$TOOL/$ARM" && cp -a "$b" "$RUNS/$s/$TOOL/$ARM" \
      && say "$s: restored the 0.5.1 arm"
    p="$PIG/$s/$TOOL.$TAG"
    [ -d "$p" ] && rm -rf "$PIG/$s/$TOOL" && mv "$p" "$PIG/$s/$TOOL" \
      && say "$s: restored the 0.5.1 classification"
  done
  say "now rerun: bash $HARNESS/30_tables.sh threeway && bash $HARNESS/30_tables.sh upset"
}

do_check() {
  say "benchmark tree : $BENCH"
  say "new catalogues : $NEW_ROOT/$NEW_ARM"
  check_inputs
  for s in $SAMPLES; do
    p=$(_prefix "$s")
    printf '   %-4s %-11s %s\n' "$s" "$p" "$NEW_ROOT/$NEW_ARM/$p/$p.gtf"
    printf '        -> %s\n' "$RUNS/$s/$TOOL/$ARM/models.gtf"
    printf '        0.5.1 kept at %s %s\n' "$RUNS/$s/$TOOL/$ARM.$TAG" \
      "$([ -d "$RUNS/$s/$TOOL/$ARM.$TAG" ] && echo '(exists)' || echo '(to create)')"
  done
  echo
  say "would rerun: threeway(flightcollapse) · upset(all 8) · compose(all 8)"
  say "would NOT rerun: sites -- see the header"
}

case "$STAGE" in
  check)   do_check ;;
  link)    do_link ;;
  pigeon)  do_pigeon ;;
  tables)  do_tables ;;
  collect) do_collect ;;
  restore) do_restore ;;
  all)     do_link; do_pigeon; do_tables; do_collect ;;
  *) die "unknown stage '$STAGE' (check|link|pigeon|tables|collect|restore|all)" ;;
esac
exit 0
