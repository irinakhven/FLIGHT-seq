# Provenance (not run by the pipeline)

These scripts document the historical BD144_kin workflow. The portable benchmark
entry point is [`run_all.sh`](../run_all.sh). Use `FLIGHTSEQ_DATA`, `SIRV_DATA`
and `REFDIR` to locate the legacy inputs.

- `kin_read_set/`: how the BD144_kin SIRV read set was built. The whole-library FLNC
  BAM for BD144_kin was not kept, so its SIRV reads were selected from the aligned
  segmented reads (`select_structural_sirv_reads.py`: best SIRV transcript hit,
  aligned query >= min(300, 0.8 x target length), identity >= 0.95), rebuilt as
  unaligned segment records (`reconstruct_pacbio_segment_bam.py`) and run through
  `lima --isoseq` and `isoseq refine` (`run_benchmark.sh`, which also holds the
  first FlightCollapse 0.1.18 / 0.2.0 comparison). The resulting
  `sirv_structural.flnc.bam` (110,316 segments in, 108,776 primary alignments out)
  is what `PRESELECTED_FLNC[BD144_kin]` points at. `lib/select_sirv_reads.py`
  applies the same selection rule to HM and ND from their FLNC BAMs.
- `sirv_051/`: the original single-sample BD144_kin benchmark (FlightCollapse 0.5.1
  sweep, comparators, null-GTF reruns and the first post-hoc 3' collapse).
  `02_benchmark.sh` is its per-sample generalisation; evaluating the stored
  BD144_kin caller outputs with it reproduces every sirv_051 value. The kin results
  in `results/` combine these runs with the corrected IsoQuant / FLAIR runs, which
  is exactly what `02_benchmark.sh` produces.
