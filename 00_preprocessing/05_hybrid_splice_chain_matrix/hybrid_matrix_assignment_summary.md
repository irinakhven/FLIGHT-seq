# Hybrid matrix assignment summary

This report describes the completed 13-sample joint GENCODE v49 + pooled
FlightCollapse stage-filtered assignment. Read-level statistics are aggregated
from the 13 per-sample assignment reports before the post-hoc atlas-cell filter.

## Catalogue and matrix

- GENCODE input transcripts: 533,740
- FlightCollapse stage-filtered models: 206,915
- FlightCollapse models removed as redundant with GENCODE: 36,453
- FlightCollapse models retained: 170,462
  - novel splice chain: 82,910
  - same splice chain but alternative ends: 61,975
  - novel mono-exon: 25,577
- merged catalogue: 704,202 transcripts
- transcripts after primary-chromosome filtering during assignment: 677,827
- observed rows in the pooled matrix: 494,713
- atlas-cell QC20 matrix: 116,683 isoforms x 31,583 cells

## Read assignment

| outcome | reads | % admitted | % assigned |
|---|---:|---:|---:|
| admitted | 318,621,713 | 100.000% | — |
| assigned | 318,141,494 | 99.849% | 100.000% |
| unassigned | 480,219 | 0.151% | — |
| exact snapped intron chain (FSM) | 232,914,498 | 73.101% | 73.211% |
| mono-exon strict track | 24,474,303 | 7.681% | 7.693% |
| all pass-1 splice/mono matches | 257,388,801 | 80.782% | 80.904% |
| pass-2 historical best-match | 60,752,693 | 19.067% | 19.096% |
| ISM/suffix | 0 | 0% | 0% |

`fsm_exact` means equality of the intron chain after each donor and acceptor is
snapped independently to the nearest catalogue site within 5 bp. It does not
mean that transcript ends are equal.

## Source by assignment method

| source | pass-1 reads | pass-2 reads | all assigned reads | % assigned |
|---|---:|---:|---:|---:|
| GENCODE | 138,806,381 | 43,265,300 | 182,071,681 | 57.230% |
| FlightCollapse | 118,582,420 | 17,487,393 | 136,069,813 | 42.770% |
| total | 257,388,801 | 60,752,693 | 318,141,494 | 100.000% |

Within pass 1, 53.929% of reads went to GENCODE and 46.071% to
FlightCollapse. Within best-match, 71.215% went to GENCODE and 28.785% to
FlightCollapse. The latter should not be interpreted as splice-structure
support: historical best-match does not use the read's junction chain.

After UMI collapse in the unfiltered pooled matrix, the source split is 57.299%
GENCODE and 42.701% FlightCollapse. In the final 31,583-cell QC20 matrix it is
57.322% GENCODE (136,655,233 UMIs) and 42.678% FlightCollapse (101,742,991
UMIs), total 238,398,224.

## Ambiguity and current end choice

- reads with more than one candidate: 202,473,528 (63.643% assigned)
- reads with same-chain candidates from both sources: 130,391,057 (40.985%
  assigned; 55.982% of exact spliced matches)

For a spliced read, candidates first have to share the read's snapped intron
chain. If several candidates remain, the current deterministic key is:

1. smallest absolute 3-prime-end distance;
2. smallest absolute 5-prime-end distance;
3. highest optional transcript support;
4. MANE Select, then Ensembl canonical, then basic, then other;
5. best transcript support level;
6. best annotation level;
7. transcript ID, for deterministic final resolution.

The completed run supplied neither `--support` nor `--prefer-source-on-tie`, and
set no maximum 3-prime or 5-prime distance. Thus nearest 3-prime end wins even
when every candidate end is distant. If ends are equally close, GENCODE's tags
often decide the result. Conversely, FlightCollapse ends were learned from the
same reads, so they can win the nearest-end comparison by construction.

Mono-exon reads only consider mono-exon models, require at least 50% read
overlap and a 3-prime-end distance no greater than 100 bp, then rank by 3-prime
distance, overlap and annotation support. Pass-2 best-match is different: it
ignores strand and junction compatibility and ranks transcript/exon features
overlapping the read span, which favors transcripts with more overlapping
features.

## End-audit needed for algorithm comparison

The current reports retain only the selected transcript and aggregate ambiguity
counts. They do not retain the alternative candidates or their end distances,
so those distances cannot be reconstructed from the matrix alone. All required
inputs still exist. A diagnostic reassignment pass can record, per read or
molecule:

- sample, cell and UMI;
- snapped splice-chain equivalence class;
- number and sources of compatible models;
- selected transcript and source;
- closest GENCODE and FlightCollapse candidates;
- read-to-candidate 3-prime and 5-prime distances;
- winners under source-neutral, GENCODE-preferred slack, combined-end and
  ambiguity-preserving rules.

Useful comparisons are source-preference slack values of 0, 25, 50 and 100 bp;
hard end-compatibility caps; and an ambiguity-preserving chain/end-bin matrix
instead of forcing every read onto one transcript.
