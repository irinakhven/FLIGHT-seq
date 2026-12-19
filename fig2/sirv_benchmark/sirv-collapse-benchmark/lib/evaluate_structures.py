#!/usr/bin/env python3
"""Compare transcript models with the known Lexogen SIRV Set 4 structures."""

import argparse
import csv
import gzip
import os
import json
import re
import statistics
from collections import Counter, defaultdict

import pysam


ATTR_RE = re.compile(r'(\S+)\s+["\']?([^;"\']+)["\']?')


def parse_attrs(text):
    attrs = {}
    for item in text.split(";"):
        item = item.strip()
        if not item:
            continue
        match = ATTR_RE.fullmatch(item)
        if match:
            attrs[match.group(1)] = match.group(2).strip()
    return attrs


def open_text(path):
    """Open a GTF as text; reads PATH.gz when PATH itself is absent (results/ ships gzipped GTFs)."""
    path = str(path)
    if not os.path.exists(path) and os.path.exists(path + ".gz"):
        path += ".gz"
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def parse_models(path):
    models = {}
    exons = defaultdict(list)
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in {"transcript", "exon"}:
                continue
            attrs = parse_attrs(fields[8])
            tx = attrs.get("transcript_id") or attrs.get("ID")
            if not tx:
                continue
            if fields[2] == "transcript":
                models[tx] = {
                    "id": tx,
                    "gene": attrs.get("gene_id", ""),
                    "contig": fields[0],
                    "strand": fields[6],
                    "start": int(fields[3]),
                    "end": int(fields[4]),
                    "attrs": attrs,
                }
            else:
                exons[tx].append((int(fields[3]), int(fields[4])))
    for tx in set(models) | set(exons):
        if tx not in models:
            coords = exons[tx]
            models[tx] = {
                "id": tx,
                "gene": "",
                "contig": "",
                "strand": ".",
                "start": min(x[0] for x in coords),
                "end": max(x[1] for x in coords),
                "attrs": {},
            }
        model = models[tx]
        model["exons"] = sorted(exons.get(tx) or [(model["start"], model["end"])])
        model["introns"] = [
            (left[1] + 1, right[0] - 1)
            for left, right in zip(model["exons"], model["exons"][1:])
        ]
    return models


def end_coords(model):
    if model["strand"] == "-":
        return model["end"], model["start"]
    return model["start"], model["end"]


def chain_match(a, b, fuzzy):
    if a["contig"] != b["contig"] or a["strand"] != b["strand"]:
        return False
    if len(a["introns"]) != len(b["introns"]):
        return False
    return all(
        abs(x1 - y1) <= fuzzy and abs(x2 - y2) <= fuzzy
        for (x1, x2), (y1, y2) in zip(a["introns"], b["introns"])
    )


def criteria_match(pred, truth, fuzzy, end_tolerance):
    if not chain_match(pred, truth, fuzzy):
        return False
    p5, p3 = end_coords(pred)
    t5, t3 = end_coords(truth)
    return abs(p5 - t5) <= end_tolerance and abs(p3 - t3) <= end_tolerance


def maximum_matching(preds, truths, predicate):
    adjacency = {
        pid: [tid for tid, truth in truths.items() if predicate(pred, truth)]
        for pid, pred in preds.items()
    }
    truth_to_pred = {}

    def visit(pid, seen):
        for tid in adjacency[pid]:
            if tid in seen:
                continue
            seen.add(tid)
            if tid not in truth_to_pred or visit(truth_to_pred[tid], seen):
                truth_to_pred[tid] = pid
                return True
        return False

    for pid in preds:
        visit(pid, set())
    return {pid: tid for tid, pid in truth_to_pred.items()}


def metric_block(preds, truths, predicate):
    pred_matches = {
        pid: [tid for tid, truth in truths.items() if predicate(pred, truth)]
        for pid, pred in preds.items()
    }
    matched_predictions = sum(bool(x) for x in pred_matches.values())
    matching = maximum_matching(preds, truths, predicate)
    recovered_truth = len(set(matching.values()))
    precision = matched_predictions / len(preds) if preds else 0.0
    recall = recovered_truth / len(truths) if truths else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {
        "predicted_models": len(preds),
        "truth_models": len(truths),
        "matched_predictions": matched_predictions,
        "recovered_truth_models": recovered_truth,
        "precision": precision,
        "recall": recall,
        "f1": f1,
        "one_to_one_pairs": len(matching),
    }


def read_model(read, bam, annotated_introns=None, fuzzy=5):
    exons = []
    refpos = read.reference_start + 1
    block_start = refpos
    for op, length in read.cigartuples or []:
        if op in {0, 7, 8}:
            refpos += length
        elif op == 2:
            # Minimap2/pbmm2 can encode very short true introns as deletions.
            # Treat a deletion as a splice only when it matches an annotated
            # intron on this contig/strand; ordinary indels remain exonic.
            deletion = (refpos, refpos + length - 1)
            is_annotated_intron = annotated_introns and any(
                abs(deletion[0] - intron[0]) <= fuzzy
                and abs(deletion[1] - intron[1]) <= fuzzy
                for intron in annotated_introns
            )
            if is_annotated_intron:
                exons.append((block_start, refpos - 1))
                refpos += length
                block_start = refpos
            else:
                refpos += length
        elif op == 3:
            exons.append((block_start, refpos - 1))
            refpos += length
            block_start = refpos
    exons.append((block_start, refpos - 1))
    model = {
        "id": read.query_name,
        "gene": "",
        "contig": bam.get_reference_name(read.reference_id),
        "strand": "-" if read.is_reverse else "+",
        "start": min(x[0] for x in exons),
        "end": max(x[1] for x in exons),
        "exons": exons,
    }
    model["introns"] = [
        (left[1] + 1, right[0] - 1) for left, right in zip(exons, exons[1:])
    ]
    return model


def support_counts(bam_path, truths, fuzzy):
    counts = {tid: Counter() for tid in truths}
    annotated_introns = defaultdict(list)
    for truth in truths.values():
        annotated_introns[(truth["contig"], truth["strand"])].extend(truth["introns"])
    with pysam.AlignmentFile(bam_path, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            if read.is_unmapped or read.is_secondary or read.is_supplementary:
                continue
            contig = bam.get_reference_name(read.reference_id)
            strand = "-" if read.is_reverse else "+"
            observed = read_model(
                read,
                bam,
                annotated_introns[(contig, strand)],
                fuzzy,
            )
            candidates = [
                (tid, truth)
                for tid, truth in truths.items()
                if chain_match(observed, truth, fuzzy)
            ]
            if not candidates:
                continue
            o5, o3 = end_coords(observed)
            tid, truth = min(
                candidates,
                key=lambda item: sum(
                    abs(x - y)
                    for x, y in zip((o5, o3), end_coords(item[1]))
                ),
            )
            t5, t3 = end_coords(truth)
            counts[tid]["chain"] += 1
            if abs(o5 - t5) <= 100 and abs(o3 - t3) <= 100:
                counts[tid]["full100"] += 1
            if abs(o5 - t5) <= 50 and abs(o3 - t3) <= 50:
                counts[tid]["full50"] += 1
    return counts


def median_or_none(values):
    return statistics.median(values) if values else None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--truth", required=True)
    parser.add_argument("--prediction", action="append", required=True,
                        help="METHOD=GFF (repeatable)")
    parser.add_argument("--bam")
    parser.add_argument("--fuzzy", type=int, default=5)
    parser.add_argument("--out-prefix", required=True)
    args = parser.parse_args()

    truths = parse_models(args.truth)
    truth_contigs = {m["contig"] for m in truths.values()}
    predictions = {}
    for item in args.prediction:
        method, path = item.split("=", 1)
        parsed = parse_models(path)
        predictions[method] = {
            tid: model for tid, model in parsed.items() if model["contig"] in truth_contigs
        }

    support = support_counts(args.bam, truths, args.fuzzy) if args.bam else {
        tid: Counter() for tid in truths
    }
    supported_truths = {
        threshold: {
            tid: truths[tid]
            for tid in truths
            if support[tid]["full100"] >= threshold
        }
        for threshold in (1, 5)
    }
    truth_strata = {
        "conventional_SIRV": {
            tid: model for tid, model in truths.items()
            if model["contig"] in {f"SIRV{i}" for i in range(1, 8)}
        },
        "long_SIRV": {
            tid: model for tid, model in truths.items()
            if model["contig"] not in {f"SIRV{i}" for i in range(1, 8)}
        },
    }

    summary = {"fuzzy_junction_tolerance": args.fuzzy, "methods": {}}
    detail_rows = []
    pred_rows = []
    for method, preds in predictions.items():
        blocks = {}
        blocks["chain_all_truth"] = metric_block(
            preds, truths, lambda p, t: chain_match(p, t, args.fuzzy)
        )
        for tolerance in (5, 50, 100):
            blocks[f"full_model_end{tolerance}_all_truth"] = metric_block(
                preds, truths,
                lambda p, t, tol=tolerance: criteria_match(p, t, args.fuzzy, tol),
            )
        for threshold, universe in supported_truths.items():
            blocks[f"full_model_end50_truth_support_ge{threshold}"] = metric_block(
                preds, universe,
                lambda p, t: criteria_match(p, t, args.fuzzy, 50),
            )

        all_truth_junctions = defaultdict(list)
        for truth in truths.values():
            all_truth_junctions[(truth["contig"], truth["strand"])].extend(truth["introns"])
        pred_junctions = {
            (p["contig"], p["strand"], intron)
            for p in preds.values() for intron in p["introns"]
        }
        false_junctions = 0
        for contig, strand, intron in pred_junctions:
            if not any(
                abs(intron[0] - t[0]) <= args.fuzzy
                and abs(intron[1] - t[1]) <= args.fuzzy
                for t in all_truth_junctions[(contig, strand)]
            ):
                false_junctions += 1
        chain_end5 = []
        chain_end3 = []
        for pred in preds.values():
            compatible = [t for t in truths.values() if chain_match(pred, t, args.fuzzy)]
            if not compatible:
                continue
            p5, p3 = end_coords(pred)
            best = min(
                compatible,
                key=lambda t: abs(p5 - end_coords(t)[0]) + abs(p3 - end_coords(t)[1]),
            )
            t5, t3 = end_coords(best)
            chain_end5.append(abs(p5 - t5))
            chain_end3.append(abs(p3 - t3))
        summary["methods"][method] = {
            "metrics": blocks,
            "unique_predicted_junctions": len(pred_junctions),
            "false_predicted_junctions": false_junctions,
            "median_5p_error_among_chain_matches": median_or_none(chain_end5),
            "median_3p_error_among_chain_matches": median_or_none(chain_end3),
        }
        summary["methods"][method]["strata"] = {}
        for stratum, stratum_truths in truth_strata.items():
            stratum_contigs = {t["contig"] for t in stratum_truths.values()}
            stratum_preds = {
                pid: pred for pid, pred in preds.items()
                if pred["contig"] in stratum_contigs
            }
            stratum_support1 = {
                tid: truth for tid, truth in stratum_truths.items()
                if support[tid]["full100"] >= 1
            }
            stratum_support5 = {
                tid: truth for tid, truth in stratum_truths.items()
                if support[tid]["full100"] >= 5
            }
            summary["methods"][method]["strata"][stratum] = {
                "chain_all_truth": metric_block(
                    stratum_preds, stratum_truths,
                    lambda p, t: chain_match(p, t, args.fuzzy),
                ),
                "full_model_end50_all_truth": metric_block(
                    stratum_preds, stratum_truths,
                    lambda p, t: criteria_match(p, t, args.fuzzy, 50),
                ),
                "full_model_end50_truth_support_ge1": metric_block(
                    stratum_preds, stratum_support1,
                    lambda p, t: criteria_match(p, t, args.fuzzy, 50),
                ),
                "full_model_end50_truth_support_ge5": metric_block(
                    stratum_preds, stratum_support5,
                    lambda p, t: criteria_match(p, t, args.fuzzy, 50),
                ),
            }

        for tid, truth in truths.items():
            chain_models = [
                pid for pid, pred in preds.items() if chain_match(pred, truth, args.fuzzy)
            ]
            exact50 = [
                pid for pid, pred in preds.items()
                if criteria_match(pred, truth, args.fuzzy, 50)
            ]
            detail_rows.append({
                "method": method,
                "truth_transcript": tid,
                "gene": truth["gene"],
                "contig": truth["contig"],
                "strand": truth["strand"],
                "n_exons": len(truth["exons"]),
                "read_chain_support": support[tid]["chain"],
                "read_full100_support": support[tid]["full100"],
                "read_full50_support": support[tid]["full50"],
                "chain_match_models": len(chain_models),
                "end50_match_models": len(exact50),
                "chain_model_ids": ",".join(chain_models),
                "end50_model_ids": ",".join(exact50),
            })
        for pid, pred in preds.items():
            matches = [
                (tid, truth) for tid, truth in truths.items()
                if chain_match(pred, truth, args.fuzzy)
            ]
            best_tid = ""
            d5 = d3 = ""
            if matches:
                p5, p3 = end_coords(pred)
                best_tid, best_truth = min(
                    matches,
                    key=lambda item: abs(p5 - end_coords(item[1])[0])
                    + abs(p3 - end_coords(item[1])[1]),
                )
                t5, t3 = end_coords(best_truth)
                d5, d3 = abs(p5 - t5), abs(p3 - t3)
            pred_rows.append({
                "method": method,
                "model_id": pid,
                "contig": pred["contig"],
                "strand": pred["strand"],
                "start": pred["start"],
                "end": pred["end"],
                "n_exons": len(pred["exons"]),
                "best_truth_chain": best_tid,
                "abs_5p_error": d5,
                "abs_3p_error": d3,
                "category": pred["attrs"].get("category", ""),
                "n_reads": pred["attrs"].get("n_reads", ""),
            })

    summary["truth"] = {
        "all_models": len(truths),
        "full100_support_ge1": len(supported_truths[1]),
        "full100_support_ge5": len(supported_truths[5]),
        "strata": {
            name: {
                "models": len(universe),
                "full100_support_ge1": sum(
                    support[tid]["full100"] >= 1 for tid in universe
                ),
                "full100_support_ge5": sum(
                    support[tid]["full100"] >= 5 for tid in universe
                ),
            }
            for name, universe in truth_strata.items()
        },
    }
    with open(args.out_prefix + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")
    with open(args.out_prefix + ".truth_detail.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=detail_rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(detail_rows)
    with open(args.out_prefix + ".prediction_detail.tsv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=pred_rows[0].keys(), delimiter="\t")
        writer.writeheader()
        writer.writerows(pred_rows)
    print(json.dumps(summary, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
