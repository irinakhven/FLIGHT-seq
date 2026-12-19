# Read-level assignment ambiguity (FLIGHT-seq, later vs 10x)

How much read mass can be assigned unambiguously to one transcript model of a
joint catalogue (GENCODE v49 + the sample's flightcollapse 0.5.0 models)?
Structural counterpart of the InfRV analysis: no EM, no bootstraps. Every
admitted molecule is tested against every model it could have come from and the
size of that compatible set is recorded.

## Files

| file | role |
|---|---|
| `read_ambiguity_scan.py` | BAM pass per sample: builds the merged catalogue (cached), classifies every read, writes per-sample cube / model / accounting tables |
| `read_ambiguity_summary.py` | N-sample, group-aware tables + two figures from the scan outputs |
| `test_read_ambiguity_groundtruth.py` | synthetic GTF + BAM with hand-derived expectations; runs the full driver |

## Run

```bash
python test_read_ambiguity_groundtruth.py      # ~5 s, must print ALL PASSED
# pilot: CONFIG["pilot_contigs"] = ["chr22"], CONFIG["samples_to_run"] = ["BD67"]
python read_ambiguity_scan.py
python read_ambiguity_summary.py
```

Needs pysam, pandas, numpy, matplotlib. The first run parses the 3.4 GB v49 GTF
once (primary contigs only) and caches per-contig pickles in `cache/`; each
sample's flightcollapse GTF is parsed and merged once and cached too.

## Inputs (defaults in CONFIG)

- BAM: `data/flightcollapse_dev/runs_050/preprocess/organoids/{sample}/{sample}.dedup.untrimmed.bam`
  (the dedup BAM flightcollapse 0.5.0 was run on, per each sample's `config.json`),
  so one record = one molecule and the models and reads are the same molecules.
  Set `bam_template` to the `aligned/*.fltnc.minimap2_allweeks_junc.aligned.bam`
  files to count raw reads instead (PCR duplicates included).
- flightcollapse: `data/flightcollapse_dev/runs_050/organoids/{sample}/{sample}.gtf` + `.models.tsv` (category labels)
- GENCODE: `data/references/gencode.v49.chr_patch_hapl_scaff.annotation.gtf` (filtered to chr1-22, X, Y)
- Samples: BD14, BD166b, BD174a, BD176c, BD178b, BD45_FS_ctrl, BD46, BD67, BD70.
  BD_FL is in `aligned/` but has no flightcollapse run, so it is not listed.

## Catalogue

GENCODE (all transcript types by default) plus the flightcollapse models that
are NOT redundant with GENCODE. Redundant = identical intron chain and both ends
within `merge_end_tol` (50 bp). This is the same rule as the earlier joint-catalogue
work, so alt-end, NIC, NNC and IR models stay in and their added ambiguity shows up.
GENCODE is a subset of the joint catalogue, so the GENCODE-only answer comes out
of the same pass.

## Compatibility levels (per read)

Splice sites are snapped to catalogue sites within `junction_tol` (5 bp). The
number of snapped sites is kept, which gives the strict view (`strict`).

| level | a model counts if... |
|---|---|
| **L1** | the read's intron chain is a contiguous sub-chain of the model's, and the read does not run into a model intron (`exon_tol` 10 bp) or past its TSS/TES (`terminal_overhang` 200 bp). Truncation-tolerant. Mono-exonic reads: contained in one model exon. |
| **chains** | L1, but models with identical intron chains count once (so only structural ambiguity is left, differences in ends are ignored) |
| **L1_3p** | L1 + read 3' end within `end_tol_3p` (50 bp) of the model's 3' end |
| **FSM** | identical intron chain (mono reads: mono-exonic model) |
| **FSM_ends** | FSM + 5' within `end_tol_5p` (100 bp) and 3' within 50 bp |

Class size = number of compatible models, binned 0 / 1 / 2 / 3 / 4 / 5+.
"Unambiguous" means exactly 1. At the FSM levels, reads that are not FSM count as 0.

## Read categories

Spliced reads: `FSM_gencode` (chain identical to a GENCODE transcript; `strict` =
no snapping) > `FSM_fc` > `ISM` > `chain_overhang` > `novel_combination` (all
junctions known) > `novel_junction`.
Mono-exonic reads: `mono_model` > `mono_in_exon` > `mono_nomatch`.

## Mapping to the questions

| question | where |
|---|---|
| reads compatible with only one model | `_headline.tsv`: `L1_joint__1` (and the other levels' `__1`) |
| reads matching a reference splice chain exactly | `frac_exact_gencode_chain_strict` / `_incl_snapped` |
| reads that could come from 2/3/4/5+ models | `L1_joint__2` ... `__5+` (every level), `_classsize_long.tsv` |
| ambiguity among exact-chain reads, by category | `_by_category.tsv`, overview panel d |
| by gene complexity / read exon count | `_by_stratum.tsv`, stratified panels a-b |
| which model categories hold their reads uniquely | `_model_uniqueness.tsv`, stratified panel d |

## Outputs

Per sample in `results/<sample>/`: `read_cube.tsv.gz` (counts over all stratifiers,
the source of every summary), `model_support.tsv.gz` (per model: compatible reads,
unique reads, fractional share 1/|set|, unique at 3p / FSM_ends),
`accounting.tsv`, `catalogue_summary.tsv`, `run_config.json`; plus
`per_read.tsv.gz` if `write_per_read` is on (large).

## 10x later

Add `{"sample": "10x_SC", "group": "10x", "bam": ..., "fc_gtf": ...}` to both
CONFIGs. For a fair protocol comparison, score both protocols against the SAME
catalogue: GENCODE-only (already in every run) and/or one FLIGHT sample's (or a
pooled) flightcollapse GTF passed as `fc_gtf` for the 10x libraries. The 10x reads
must be oriented like FLIGHT (minimap2 `-uf`); if they are not, set
`strand_mode = "unstranded"`.

## Splice-chain-only analysis (`read_chain_ambiguity_*`)

`read_chain_ambiguity_scan.py` inherits samples, BAMs, gates, tolerances and the
cached merged catalogues from `read_ambiguity_scan.CONFIG` (nothing is re-parsed);
its own CONFIG only sets `outdir` (`results_chain/`), `workers`, `pilot_contigs`,
`samples_to_run`, `write_per_read`.

Spliced reads, ends ignored completely:

| count | a model counts if... |
|---|---|
| `n_exact_{gencode,joint}` | its intron chain is identical to the read's |
| `n_sub_{gencode,joint}` | its chain contains the read's chain as a contiguous block (pure chain test, no exon-boundary or end checks) |
| `n_subchains_{gencode,joint}` | as `n_sub`, models with identical chains counted once |

Exact = 0 is split into truncated (chain contained in a longer model), known
junctions in a new combination, and >= 1 novel junction.

Mono-exonic reads, separately: models / distinct exons that contain the read
(same containment rule as before), models whose 3' end also matches, and where
the read sits (mono-exonic model > 3'-terminal exon > other exon > intronic >
intergenic).

```bash
python test_read_chain_ambiguity_groundtruth.py   # ALL PASSED
python read_chain_ambiguity_scan.py
python read_chain_ambiguity_summary.py            # -> summary_chain/
```

## 10x libraries and read length

`10x_SC` and `10x_FL` are in `read_ambiguity_scan.CONFIG` (group `10x`, their
already-deduplicated minimap2 BAMs in `aligned/`, their own flightcollapse 0.5.0
models). `samples_to_run` there is set to the two 10x samples (FLIGHT is done for
that scan); the chain scan runs all 11 because it now records two new columns:

- `read_len`: aligned transcript length of each spliced read
- `disc5`: for reads contained in >= 2 GENCODE transcripts, the exonic bp missing at
  the read's 5' end to reach the first position where those transcripts differ
  (`0` = read already reaches it; `3p_only` = candidates identical upstream)

`read_chain_ambiguity_summary.py` then also writes `_chain_by_length.tsv`,
`_disc5.tsv`, `_group_summary.tsv` and `_length.png/.pdf`.

```bash
python test_read_chain_ambiguity_groundtruth.py   # includes the isoform A/B scheme
python read_ambiguity_scan.py                     # 10x only
python read_ambiguity_summary.py                  # 9 FLIGHT + 2 10x
python read_chain_ambiguity_scan.py               # all 11
python read_chain_ambiguity_summary.py
```

## Discriminating junctions between sister isoforms (`read_disc_junction_*`)

Closest to the original InfRV scripts' `frac_disc_bp` idea: does a read carry a
junction that some, but not all, sister isoforms of its gene use? Sister isoforms =
the distinct intron chains of the read's gene (GENCODE view, and joint view with
the sample's flightcollapse models). Per spliced read:

| column | meaning |
|---|---|
| `n_disc` | read junctions used by some but not all sister chains (global) |
| `local` | ... by some but not all of the sister chains that span the junction (includes annotated intron retention) |
| `altsplice` | a read junction has a competing, overlapping junction among the sisters (skipping, alt 5'/3', MXE) — the strictest |
| `pairres` | share of sister-chain pairs the read's junctions separate |
| `n_consistent` | sister chains that contain all the read's junctions |

Headline fractions are given of admitted, of spliced, and of spliced reads in
multi-isoform genes. Inherits samples/BAMs/gates/catalogues from
`read_ambiguity_scan.CONFIG` (all 11 samples by default).

```bash
python test_read_disc_junction_groundtruth.py   # ALL PASSED
python read_disc_junction_scan.py               # -> results_disc/
python read_disc_junction_summary.py            # -> summary_disc/
```

## December 2026 update: all libraries, GENCODE-only, ranked by read length

- `read_ambiguity_scan.CONFIG["samples"]` now holds the full roster (21 FLIGHT-seq
  cell libraries, 5 10x cell libraries, 2 nuclei libraries: BD186a, 1419), each
  pointing at its UMI-deduplicated BAM. Every library is scored against
  **GENCODE v49 only** (`fc_gtf: None`) so all are strictly comparable (the
  flightcollapse runs now span versions). The GENCODE-only catalogue is built once
  and shared (`cache/merged_GENCODEONLY_*`).
- Outputs go to new folders, the earlier results are untouched:
  `results_chain_v2/`, `results_disc_v2/`, `summary_chain_v2/`, `summary_disc_v2/`.
- `read_chain_ambiguity_scan.py` now also records read length of every admitted
  molecule in `<sample>.chain_accounting.tsv` (`len_sum_query`, `len_sum_aligned`,
  100-bp histogram `qlen_bin100_*`).
- `fig_protocol_comparison_v2.py`: main figure (selected cell libraries, ranked by
  read length; `main_samples` in its CONFIG) + supplementary figure (all
  libraries, nuclei separate) + source data for every library.

```bash
python read_chain_ambiguity_scan.py      # all 28 libraries -> results_chain_v2/
python read_disc_junction_scan.py        # all 28 libraries -> results_disc_v2/
python read_chain_ambiguity_summary.py   # -> summary_chain_v2/
python read_disc_junction_summary.py     # -> summary_disc_v2/
python fig_protocol_comparison_v2.py     # -> figures/fig_protocol_comparison_v2*
```

## Catalogue comparison: GENCODE vs pooled flightcollapse vs hybrid (`read_catalogue_compare_*`)

One pass per BAM scores every read against three catalogues (views over one merged
catalogue, same gates/tolerances; splice sites snapped only to the sites of the view
being scored):

| view | models |
|---|---|
| `gencode` | GENCODE v49, primary contigs (reproduces the v2 GENCODE-only numbers) |
| `fc` | pooled flightcollapse 0.6.3, 19 FLIGHT-seq libraries, 3' end + stage filter (`organoid_pooled_all19_063/pooled/flightcollapse_063_dedup_no3p_3endfilt_stagefilt`, 169,869 models) |
| `hybrid` | GENCODE + ALL pooled flightcollapse models = the catalogue of `hybrid_chain_matrix_3endfilt_stagefilt_fsm_ism_partial` (built there with `--keep-redundant`, then chain-collapsed) |

Per spliced read and view: `junc_*` (known/novel), `exact_*` (models with the identical
chain), `chains_*` (distinct chains containing the read's chain = chain units of the
collapsed matrix); `exact_src` and `rescue_cat` (flightcollapse category supplying an
exact chain GENCODE lacks). Mono reads: `loc_*`, `exons_*`.
Reported at chain-unit level (identical chains count once), because the hybrid keeps
flightcollapse copies of GENCODE chains with other ends. Libraries outside the 19 that
built the pooled catalogue (BD69, BD182c, 10x, nuclei) are held out and marked °.

```bash
python test_read_catalogue_compare_groundtruth.py   # ALL PASSED
python read_catalogue_compare_scan.py               # all 28 libraries -> results_catalogue_v2/
python read_catalogue_compare_summary.py            # -> summary_catalogue_v2/ (tables + supplementary figure)
```

## Why longer reads do not give more complete GENCODE chains

### 1. Junction novelty from the existing flightcollapse junction tables (`junction_novelty_summary.py`)

No BAM pass. Reads every library's own flightcollapse 0.6.3 `<sample>.junctions.tsv.gz` +
`qc.json` (paths in `read_catalogue_compare_scan.CONFIG["native_fc"]`) and the chain cubes
of `results_catalogue_v2/`. Per library: junctions per spliced molecule, share of junction
occurrences not in GENCODE (short-read supported / canonical reproducible / canonical
low-support / non-canonical), recurrence of those junctions in the earlier FLIGHT-seq
libraries, the per-junction rate that explains the reads-with-a-novel-junction share, and
for PB601 the split of the excess into "more junctions per read" vs "higher per-junction rate".

```bash
python junction_novelty_summary.py      # -> summary_junction_novelty/
```

### 2. Each library against its own flightcollapse catalogue

`read_catalogue_compare_scan.CONFIG["fc_source"] = "native"` scores every library against
GENCODE, its own flightcollapse run, and GENCODE + own run (per-library catalogue caches are
deleted after each library unless `native_drop_cache` is False). Summary with
`read_catalogue_compare_summary.CONFIG["catalogue_mode"] = "native"`.

```bash
# set fc_source = "native" in read_catalogue_compare_scan.py, then
python read_catalogue_compare_scan.py    # -> results_catalogue_native_v2/
# set catalogue_mode = "native" in read_catalogue_compare_summary.py, then
python read_catalogue_compare_summary.py # -> summary_catalogue_native_v2/
```

### 3. Where in the read the non-GENCODE junctions sit (`read_junction_position_*`)

Every junction of every admitted spliced molecule: position from the 5'/3' end, distance
from the 5' end, flanking exon block lengths, GENCODE status (known / new pairing of
annotated sites / one site / no site, distance to the nearest annotated site), hybrid
status, short-read support, splice motif (genome FASTA), intron length, sequencing errors
within +/- 20 bp (MD + CIGAR), read identity. Reuses the pooled catalogue cache.

```bash
python test_read_junction_position_groundtruth.py   # ALL PASSED
python read_junction_position_scan.py               # -> results_jpos_v2/
python read_junction_position_summary.py            # -> summary_jpos_v2/
```
