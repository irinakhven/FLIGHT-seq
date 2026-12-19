"""Check the ATP1B3 cassette event directly in the sample BAMs and UMI indexes."""

import csv
from collections import defaultdict
from pathlib import Path
import sys

import pandas as pd
import pysam

from all19_atlas import HERE, POOL, RESULTS

sys.path.insert(0, str(HERE.parent / "organoid_pooled_hybrid_matrix_pipeline"))
from isoform_matrix_builder_gencode import BarcodeIndex


# Same flanking junctions as the primary ATP1B3 cassette contrast in the notebook.
CHROM = "chr3"
LEFT, START, END, RIGHT = 141916020, 141916554, 141916574, 141921976
INCLUSION = [(LEFT, START), (END, RIGHT)]
EXCLUSION = (LEFT, RIGHT)


def junctions(record):
    cursor = record.reference_start
    result = []
    for op, length in record.cigartuples:
        if op == 3:
            result.append((cursor, cursor + length))
        if op in (0, 2, 3, 7, 8):
            cursor += length
    return result


def run():
    source = POOL / "hybrid_matrix_3endfilt_stagefilt/samples.build.tsv"
    with source.open() as handle:
        libraries = list(csv.DictReader(handle, delimiter="\t"))
    labels = pd.read_csv(RESULTS / "cell_label_audit.tsv.gz", sep="\t", index_col="cell_id")
    if set(labels["sample"]) != {row["sample"] for row in libraries}:
        raise ValueError("Cell and alignment library sets differ")
    output = []
    for lib in libraries:
        sample = lib["sample"]
        sample_labels = labels.loc[labels["sample"].eq(sample)].set_index("barcode")
        with pysam.AlignmentFile(lib["bam_dedup"], "rb") as bam:
            if not bam.has_index():
                raise ValueError(f"{sample} has no BAM index")
            reads = {}
            for record in bam.fetch(CHROM, LEFT - 1, RIGHT + 1):
                if (record.is_reverse or record.is_unmapped or record.is_secondary
                        or record.is_supplementary or record.mapping_quality < 20
                        or not record.cigartuples):
                    continue
                chain = junctions(record)
                if any(chain[i:i + 2] == INCLUSION for i in range(len(chain) - 1)):
                    reads.setdefault(record.query_name, set()).add("inclusion")
                if EXCLUSION in chain:
                    reads.setdefault(record.query_name, set()).add("exclusion")
        if not Path(lib["umi_index"]).is_file():
            raise FileNotFoundError(lib["umi_index"])
        index = BarcodeIndex().build(lib["umi_tsv"], cache=lib["umi_index"], verbose=False)
        names = list(reads)
        found, cell_codes, umi_codes = index.lookup(index.hash_names(names))
        umis = defaultdict(set)
        for name, ok, cell_code, umi_code in zip(names, found, cell_codes, umi_codes):
            if ok:
                barcode = index.cells[cell_code]
                if barcode in sample_labels.index:
                    umis[(barcode, int(umi_code))].update(reads[name])
        counts = defaultdict(lambda: defaultdict(int))
        for (barcode, _), arms in umis.items():
            label = sample_labels.at[barcode, "analysis_cell_type"]
            counts[label][next(iter(arms)) if len(arms) == 1 else "ambiguous"] += 1
        for label, n in sorted(counts.items()):
            output.append({
                "sample": sample, "week": int(lib["age_week"]), "batch": lib["organoid_batch"],
                "chemistry": lib["condition"], "analysis_cell_type": label,
                "inclusion_umi": n["inclusion"], "exclusion_umi": n["exclusion"],
                "ambiguous_umi": n["ambiguous"],
            })
        print(sample, len(reads), int(found.sum()), len(umis), flush=True)
    table = pd.DataFrame(output)
    table["informative_umi"] = table.inclusion_umi + table.exclusion_umi
    table["psi"] = table.inclusion_umi / table.informative_umi.where(table.informative_umi.gt(0))
    table.to_csv(RESULTS / "atp1b3_exact_junction_usage.tsv", sep="\t", index=False)


if __name__ == "__main__":
    run()
