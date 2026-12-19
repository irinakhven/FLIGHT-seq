# BD144 pbmm2 versus junction-guided minimap2

## Conclusion

The unsupported BSG junction is eliminated by junction-guided minimap2. The exact ARR3 artifact is absent from both BD144 alignments, but ARR3 is too weakly represented in this sample to test the high-coverage ARR3 failure described from the earlier visualization results.

## Junction counts

Counts are occurrences of exact CIGAR `N` junctions in primary alignments only (`samtools view -F 2308`). Coordinates are the 1-based inclusive first and last intronic bases.

| Gene | Junction | Short-read unique support | pbmm2 | Junction-guided minimap2 |
|---|---|---:|---:|---:|
| BSG | Unsupported artifact, 581611–582513 | 0 | 67,678 | **0** |
| BSG | All junctions using artifact donor 581611 | 0 | 67,801 | **0** |
| BSG | Annotated upstream microexon junction, 581592–582305 | 1,060 | 113 | **68,050** |
| BSG | Annotated downstream microexon junction, 582331–582513 | 1,311 | 73 | **67,971** |
| ARR3 | Unsupported artifact, 70280831–70281675 | 0 | 0 | 0 |
| ARR3 | Annotated upstream microexon junction, 70280819–70281098 | 43 | 0 | 0 |
| ARR3 | Annotated downstream microexon junction, 70281109–70281675 | 43 | 0 | 0 |

These short-read counts are from the three BD144 STAR pass-1 alignments used to make the minimap2 junction BED. They therefore differ from counts quoted from the earlier BD67 visualization.

## BSG read-level comparison

Both BAMs have the same 69,483 primary read names at BSG, ruling out selective loss of the problematic reads.

Under pbmm2:

- 67,678 reads have the exact artifact junction.
- Another 123 use the same artifact donor with another acceptor.
- 186 contain one of the two correct microexon junctions; none contain both.

Under junction-guided minimap2:

- No read uses the artifact donor.
- 67,891 reads contain both correct microexon junctions.
- 239 contain one correct microexon junction.
- All 67,678 reads with the exact pbmm2 artifact switch to both correct microexon junctions.

For those 67,678 paired reads, alignment metrics calculated from `NM` and CIGAR are:

| Metric | pbmm2 artifact | minimap2 corrected | Change |
|---|---:|---:|---:|
| Mean alignment identity | 98.9919% | 99.5815% | +0.5896 percentage points |
| Mean query coverage | 92.0912% | 92.0827% | -0.0085 percentage points |
| Mean edit distance (`NM`) | 15.427 | 6.479 | -8.949 edits |

The untrimmed barcode, UMI, and poly-T components reduce query coverage in both BAMs, but do not explain the splice correction: coverage is essentially unchanged while identity improves substantially.

## ARR3 limitation

Only 116 pbmm2 and 117 minimap2 primary records overlap the ARR3 interval in BD144. Many merely span the region with large introns; only six align exonic sequence on both sides of the terminal microexon region. Neither BAM contains the specific 70280831 artifact, and neither contains the two correct microexon junctions.

There are a few other low-count, unsupported alignments near the microexon (for example donor 70280911), present in both results. This BD144 comparison therefore cannot establish whether junction-guided minimap2 fixes the original high-depth ARR3 artifact. The files in `data/fc_igv_out` are labelled BD67 and contain March-run read names, while the two BAMs compared here contain July-run BD144 read names. A junction-guided alignment of the original BD67 FLNC reads would be needed for a like-for-like ARR3 test.

## Interpretation

At BSG, the evidence strongly supports the original interpretation: the NNC structures were caused by alignment error around a 25 bp annotated microexon. The short-read junction bonus redirects the same long reads to the supported structure, improves identity, and removes the unsupported donor completely. Downstream isoform discovery should therefore no longer generate the BSG NNC family from this particular artifact.

The result should not be interpreted as a guarantee that every unsupported junction is removed. Rare unsupported ARR3-like junctions can remain when there is little informative long-read coverage or when a junction is not sufficiently favored by the alignment score.
