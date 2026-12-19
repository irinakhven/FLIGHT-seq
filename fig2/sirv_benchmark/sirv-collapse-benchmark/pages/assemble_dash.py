#!/usr/bin/env python3
"""Assemble the dashboard page: dash_template.html + build/bench.json -> build/sirv_collapse_benchmark.html"""
import sys
from pathlib import Path

# Standalone pages open directly in a browser; --fragment omits the document head
# (for embeddable output).
STANDALONE = '<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">\n'

REPO = Path(__file__).resolve().parent.parent
CONFIG = {"template": REPO / "pages" / "dash_template.html", "data": REPO / "build" / "bench.json",
          "out": REPO / "build" / "sirv_collapse_benchmark.html"}

t = CONFIG["template"].read_text().replace("/*__DATA__*/", CONFIG["data"].read_text().replace("</", "<\\/"))
if "--fragment" not in sys.argv:
    t = STANDALONE + t
CONFIG["out"].parent.mkdir(parents=True, exist_ok=True)
CONFIG["out"].write_text(t)
print(CONFIG["out"], round(len(t) / 1e6, 2), "MB")
