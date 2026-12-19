#!/usr/bin/env python3
"""Assemble the SIRV read browser: browser_template.html + build/<sample>.b64 bundles
(from build_browser_data.py) -> build/sirv_read_browser.html. A missing bundle shows
that sample as pending."""
import json
import sys
from pathlib import Path

# Standalone pages open directly in a browser; --fragment omits the document head
# (for embeddable output).
STANDALONE = '<!doctype html>\n<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">\n'

REPO = Path(__file__).resolve().parent.parent
CONFIG = {
    "template": REPO / "pages" / "browser_template.html",
    "out": REPO / "build" / "sirv_read_browser.html",
    "samples": [  # id, label, bundle
        ("BD144_kin", "BD144_kin", REPO / "build" / "BD144_kin.b64"),
        ("BD144_HM", "BD144_HM", REPO / "build" / "BD144_HM.b64"),
        ("BD144_ND", "BD144_ND", REPO / "build" / "BD144_ND.b64"),
    ],
}
t = CONFIG["template"].read_text()
meta, blobs = [], []
for sid, label, f in CONFIG["samples"]:
    ok = f.exists()
    meta.append({"id": sid, "label": label, "ready": ok})
    if ok:
        blobs.append(f'<script type="text/plain" id="data-{sid}">{f.read_text()}</script>')
t = t.replace("/*__DATA__*/", "\n".join(blobs)).replace("/*__SAMPLES__*/", json.dumps(meta))
if "--fragment" not in sys.argv:
    t = STANDALONE + t
CONFIG["out"].parent.mkdir(parents=True, exist_ok=True)
CONFIG["out"].write_text(t)
print(CONFIG["out"], f"{len(t)/1e6:.2f} MB", meta)
