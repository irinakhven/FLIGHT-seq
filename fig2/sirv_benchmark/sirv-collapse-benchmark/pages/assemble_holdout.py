#!/usr/bin/env python3
"""Assemble the hold-out page: dashboard styles + holdout_body.html + build/holdout.json
-> build/sirv_holdout_benchmark.html"""
import sys
from pathlib import Path

# Standalone pages open directly in a browser; --fragment omits the document head
# (for embeddable output).
STANDALONE = '<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">\n'

REPO = Path(__file__).resolve().parent.parent
CONFIG = {"styles_from": REPO / "pages" / "dash_template.html", "body": REPO / "pages" / "holdout_body.html",
          "data": REPO / "build" / "holdout.json", "out": REPO / "build" / "sirv_holdout_benchmark.html"}

head = CONFIG["styles_from"].read_text()
head = head[:head.index("</style>") + len("</style>")].replace("<title>SIRV Collapse Benchmark</title>", "<title>SIRV Hold-out Benchmark</title>")
page = head + "\n" + CONFIG["body"].read_text().replace("/*__DATA__*/", CONFIG["data"].read_text())
if "--fragment" not in sys.argv:
    page = STANDALONE + page
CONFIG["out"].parent.mkdir(parents=True, exist_ok=True)
CONFIG["out"].write_text(page)
print(CONFIG["out"], f"{len(page)/1e3:.0f} kB")
