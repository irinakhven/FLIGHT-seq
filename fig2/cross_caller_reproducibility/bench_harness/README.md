# bench_050 — the caller comparison on the minimap2_junc dedup alignments

Reruns the whole-genome caller comparison against the alignments
flightcollapse 0.5.1 actually collapsed, replacing the `wg_models` run that
used the old pbmm2 dedup BAMs.

```
alignments   runs_050/preprocess/hek/<S>/<S>.dedup.untrimmed.bam
annotation   data/references/gencode.v44.annotation.gtf
genome       chosen by 00_preflight.sh, recorded in work/.reference_ok
samples      kin (BD144_kin), hm (BD144_HM), nd (BD144_ND)
callers      flightcollapse 0.5.1 (linked, not re-run)
             isoseq collapse · isoseq + pigeon · IsoQuant · bambu · FLAMES · Isosceles
output       runs/<sample>/<caller>/full/models.gtf
```

## Caller adapters

Set `SRC` to the archived `chr1_bench` folder containing `config.sh`, `tools.d/`, `lib/run_one.sh` and `lib/normalize_gtf.py`. The exact adapter snapshot and the historical Isosceles launcher are upstream dependencies. The release includes the Fig. 2d table archive and the downstream whole-genome workflow. Use `B50_BENCH` to select the working directory for the whole-genome results.

## The knobs are `B50_*`, deliberately

`B50_TOOLS`, `B50_SAMPLES`, `B50_ARM`, `B50_BENCH`. The bare names `TOOLS`,
`SAMPLES`, `ARM` and `BENCH` are set unconditionally here and **ignored**, even
though `run_wg.sh`'s own header advertises them.

This looks like a wart and is not. `chr1_bench/config.sh` has already assigned
all four by the time this file runs, so writing `TOOLS=${TOOLS:-...}` keeps
whatever the chr1 benchmark set. That exact bug has now appeared four times in
this harness — on `BENCH` (which would have overwritten the chr1 results at
identical paths), on `TOOLS` (which queued the two callers `wg_models` existed
to exclude), on `THREADS`, and on `C_GTF` (which pointed a whole-genome run at
the chr1 annotation subset, caught while testing this file). `ARM` was the
fifth, also caught in testing: a shell that had run anything in `chr1_bench`
exports `ARM=unmasked`, and the results would have gone to `runs/*/*/unmasked/`
while every later stage read `full/` — no error, just empty tables.

## Order

```bash
cd data/flightcollapse_dev/bench_050

bash 00_preflight.sh                 # ~1 min. Nothing else runs until this passes.
bash 06_link_isoseq_wg.sh            # isoseq arms, linked from wg_models. Seconds.
bash 02_fc_link.sh                   # flightcollapse 0.5.1, linked. Seconds.

bash run_wg.sh start                 # isoquant bambu flames isosceles, ~2 days
bash run_wg.sh status

bash 20_cells.sh                     # independent; run it whenever
```

`01_isoseq_collapse.sh`, `03_diagnose_isoseq.sh`, `04_isoseq_tags.sh` and
`05_isoseq_pbmm2.sh` are **not** in the live path. They are the record of why
the isoseq arm is linked rather than re-run; see the next section.

### The isoseq arm is linked, not re-run

`isoseq collapse` returns zero models from the minimap2_junc alignment — it
exits 0 and writes a GFF containing two header lines. Four explanations were
tested and all four are dead:

| hypothesis | test | result |
|---|---|---|
| pbbam rejects non-pbmm2 input | run it, read the log | reads the records fine; warns only about `im`/`is` |
| the 3′ adapter fails the coverage gate | trim the clip, re-run | admission 0.03% → 78%, models still exactly 0 |
| the bare `@RG` has no `DS` field | copy pbmm2's `DS` across, re-run | no change |
| the ~30 missing PacBio tags | strip a *working* pbmm2 slice to minimap2's exact tag set | still produced models |

The control throughout: the same command on a pbmm2 slice of the same library
produces models. So the cause is in the alignment records and we stopped
looking. `06_link_isoseq_wg.sh` brings in the completed arms from the previous
whole-genome run instead.

**What that costs.** Those GTFs differ from every other arm in two ways at
once — pbmm2 rather than minimap2 (and so without the `--junc-bed` short-read
splice hints), and the *old* dedup selection rather than the 0.5.1 one.
`05_isoseq_pbmm2.sh` would have held the molecules constant and left only the
aligner free; it is kept in the tree in case that trade is ever worth an hour
per sample. Until then:

- **reproducibility across kin/hm/nd** is unaffected — it is a within-caller
  measure and all three isoseq libraries were processed identically to each
  other.
- **composition bars, cross-caller Venn/UpSet and model counts** are
  confounded. Two inputs differ, so a gap between isoseq and another caller
  cannot be attributed to the caller. This belongs on the figure, not only in
  the methods.

`work/isoseq.provenance.txt` is the durable record.

### 00_preflight.sh decides three things

1. **Which genome.** The last whole-genome round died nine times at ~90 minutes
   each because the BAMs were aligned against a UCSC-named reference while
   `GRCh38.primary_assembly.genome.fa` names its scaffolds the Ensembl way —
   194 sequences, only 25 spelled the way the BAM spells them. The preflight
   compares each candidate genome against each BAM's actual *read-bearing*
   contigs and writes the winner to `work/.reference_ok`. Every later stage
   refuses to start without it.
2. **Where cells come from.** Either the BAM carries `CB:Z:`, or cell identity
   has to be joined from the barcode/UMI table by read name. That is a fact
   about these files, so it is measured and recorded in `work/.cells_source`
   rather than assumed by the counting pass.
3. **That the 0.5.1 output collapsed the same BAM** the other callers are being
   handed — checked against `bam` in each sample's `config.json`. If it did
   not, the comparison is between two read sets wearing one label, and the
   preflight fails rather than letting that through.

### 01_isoseq_collapse.sh smoke-tests before it commits

Both isoseq arms read a collapse GFF that must exist beforehand; in the old
tree that file was built from the *old* alignment. `isoseq collapse` reads
through pbbam, which is stricter about BAM provenance than samtools — and
these alignments came from minimap2 and flightcollapse's dedup
re-materialisation, not from pbmm2. Whether pbbam accepts them is unknown, so
the stage runs collapse on 0.2% of the reads first. If that fails, stop and
decide deliberately: realigning the isoseq arm with pbmm2 would make it a
different alignment from everyone else's and has to be said out loud in the
report.

### 02_fc_link.sh does not re-run flightcollapse

It normalises the existing 0.5.1 GTF into the benchmark's attribute contract
and writes a status row. `flightcollapse` appears in `ALL_CALLERS` but has no
adapter reachable from this tree, so the scheduler cannot recompute it with
whatever version `chr1_bench/tools.d` happens to point at.

## Scope

Comparisons are restricted to the 25 primary chromosomes (`PRIMARY_CONTIGS`).
GENCODE v44 annotates only these, so a model on a scaffold can never be
classified or matched against annotation by any caller — and the scaffolds are
exactly where the two candidate genomes disagree on naming. Including them
would put noise in the denominator of every percentage in the report.
