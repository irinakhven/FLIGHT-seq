# Replaying the figures

The [panel table](PANEL_RERUNS.tsv) describes all 89 lettered panels in six main figures and ten Extended Data figures. Each row gives the highest level verified, the input paths relative to the reviewer folder, the workflow names and the outstanding requirements. [Code coverage](../PANEL_COVERAGE.tsv) also lists upstream scripts that need data beyond this package.

Use Python 3.12 with the [release environment](../environment.yml) or the reviewer package’s `requirements.txt`. Set `FLIGHTSEQ_DATA` to the extracted reviewer folder. The study deposit accession is pending. From the repository root, run the following commands.

```bash
export FLIGHTSEQ_DATA=/path/to/FLIGHT-seq_reviewer_package
python reviewer/run.py verify
python reviewer/run.py --help
python reviewer/run.py ed3 --out results/ed3
python reviewer/run.py ed4-reads --out results/ed4-reads
python reviewer/run.py ed5 --out results/ed5
python reviewer/run.py ed8-examples --out results/ed8-examples
python reviewer/run.py ed4m --out results/ed4m
python reviewer/run.py microexons --out results/microexons
```

The self-contained reviewer folder uses `python run.py` with the same workflow names. Each job requires a new output directory. Multiple names on a panel row are independent commands, usually an analysis check and a plotting command. Each reads the original inputs. Verification checks the data and code snapshot in the package. Run Python with assertions enabled.

| Level | Panels | Meaning |
|---|---:|---|
| Recomputed | 41 | A panel statistic or projection was rebuilt from counts, reads, per-library summaries, QC measurements or scores. Frozen selections and structures are identified in the table. |
| Redrawn | 34 | Data displays were generated from supplied coordinates, fit outputs or summary tables. This includes analytical reconstructions and separate component plots. |
| Deferred | 10 | ED1a, Fig. 6b–d and ED10a–f are outside this audit and can be revisited on request. |
| Artwork | 4 | Workflow schematics. |

## Choosing an input

- **all19** Use `ed5` for ED5a,b, `ed8-examples` for ED8a–c, `markers` for Fig. 3c,e,f, `atlas` for Fig. 3b and ED4c–g, `ed6` for ED6a–e, `cassettes` for ED6f, `ed6g` for biotypes and `microexons` and `figure4f-counts` for Fig. 4d–f and ED8d,e. These commands use the original event, pair or chain definitions where indicated. `figure3` and `figure4` produce the corresponding plots from checked exports.
- **std13** Use `trajectories` to validate the 33,884-cell atlas and extract the six Fig. 4a–c tables from fitted trajectories. `ed7` uses 32,754 cells after label exclusions, original Scanpy scores, a five-gene joint count slice and saved transcript structures. The standalone H5AD has its own embedding and feature set.
- **Hold-outs** Use `holdout-figure` for a quick ED4i overlay or `holdout-projection` for the separate BD69 and BD182c count-based projections. `ed4-reads` compares the three catalogues from saved library classifications for ED4h,k,l. `assignment` uses pre-QC read summaries for ED4j. `ed4m` uses all barcodes from the 19 discovery libraries.
- **Other inputs** Use `figure1b`, `protocol`, `read-qc`, `figure1d`, `extended-qc`, `sirv`, `callers`, `figure2g`, `ed3`, `catalogue`, `ed8`, `figure5` and `ed9` as listed in the panel table. The plotted tables for Fig. 5 and ED9 are part of the code snapshot.

## Short reads and SIRVs

[Fig. 1b](../fig1/README.md) uses the 132 released libraries on the original unintegrated embedding. [ED2a,b](../fig1/extended_data_fig2/README.md) start from fitted PCs and MOFAcell scores. The [Fig. 2 benchmark](../fig2/README.md) rescores the three BD144 transcript holdout folds independently of the two retinal atlas holdout libraries. The [ED3 guide](../fig2/extended_data_fig3/README.md) distinguishes browser-weighted reads, saved models and organoid read tallies.

## Shared cassette-exon screen

Run `python reviewer/run.py cassettes --out results/ed6f` after setting `FLIGHTSEQ_DATA`. The [ED6f guide](../fig3/extended_data_fig6/README.md) describes the 577 distinct events, the 1,135 event–type hits behind the bars and the optional earlier rule set. All 16 Fig. 3f examples match the release screen.
