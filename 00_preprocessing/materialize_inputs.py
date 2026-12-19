#!/usr/bin/env python3
"""Expand data-root-relative paths in a study TSV, JSON or YAML template."""

import argparse
import csv
import json
import os
from pathlib import Path
import sys


def expand_paths(value, data_root):
    if isinstance(value, str) and value.startswith("data/"):
        return str(data_root / value.removeprefix("data/"))
    if isinstance(value, list):
        return [expand_paths(item, data_root) for item in value]
    if isinstance(value, dict):
        return {key: expand_paths(item, data_root) for key, item in value.items()}
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("template", type=Path)
    default_data_root = Path(__file__).resolve().parents[1] / "data"
    parser.add_argument("--data-root", type=Path,
                        default=Path(os.environ.get("FLIGHTSEQ_DATA", default_data_root)))
    args = parser.parse_args()
    data_root = args.data_root.absolute()
    with args.template.open(encoding="utf-8", newline="") as handle:
        if args.template.suffix == ".json":
            json.dump(expand_paths(json.load(handle), data_root), sys.stdout, indent=2)
            print()
        elif args.template.suffix == ".tsv":
            reader = csv.reader(handle, delimiter="\t")
            writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
            writer.writerows(expand_paths(row, data_root) for row in reader)
        elif args.template.suffix in {".yaml", ".yml"}:
            import yaml

            yaml.safe_dump(expand_paths(yaml.safe_load(handle), data_root), sys.stdout, sort_keys=False)
        else:
            parser.error("The template must be a .json, .tsv, .yaml or .yml file")


if __name__ == "__main__":
    main()
