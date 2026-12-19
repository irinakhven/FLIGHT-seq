#!/usr/bin/env python3
"""Assemble the SIRV read browser from export/browser/ (written by: bash run.sh browser).

  python pages/assemble_browser.py [--export export/browser] [--out build/sirv_read_browser.html] [--fragment]

Samples come from export/browser/samples.tsv ("id|platform · tissue · material · chemistry"); a
sample without export/browser/<id>.b64 is listed as pending. --fragment omits the document
head (for hosts that add their own skeleton).
"""
import argparse
import json
import re
from pathlib import Path

HERE = Path(__file__).resolve().parent
CONFIG = {"template": HERE / "browser_template.html", "export": HERE.parent / "export" / "browser",
          "out": HERE.parent / "build" / "sirv_read_browser.html"}
STANDALONE = ('<!doctype html>\n<html lang="en"><head><meta charset="utf-8">'
              '<meta name="viewport" content="width=device-width, initial-scale=1">\n')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--export", default=CONFIG["export"])
    ap.add_argument("--out", default=CONFIG["out"])
    ap.add_argument("--fragment", action="store_true")
    a = ap.parse_args()
    exp = Path(a.export)
    meta, blobs, fcv = [], [], None
    for line in (exp / "samples.tsv").read_text().splitlines():
        if not line.strip():
            continue
        sid, desc = line.split("|", 1)
        parts = [p.strip() for p in desc.split("·")]
        platform, group = parts[0], parts[1]
        extra = " · ".join(p for p in parts[2:] if p not in ("cells",))
        b64 = exp / f"{sid}.b64"
        ok = b64.exists()
        meta.append({"id": sid, "label": f"{sid} · {platform}" + (f" · {extra}" if extra else ""),
                     "group": group, "desc": desc, "ready": ok})
        if ok:
            blobs.append(f'<script type="text/plain" id="data-{sid}">{b64.read_text()}</script>')
            man = exp / f"{sid}.manifest.tsv"
            if fcv is None and man.exists():
                m = re.search(r"flightcollapse\s+(\d[\w.]*)", man.read_text())
                fcv = m.group(1) if m else None
    t = CONFIG["template"].read_text()
    t = t.replace("/*__FCV__*/", fcv or "").replace("/*__DATA__*/", "\n".join(blobs)).replace("/*__SAMPLES__*/", json.dumps(meta))
    if not a.fragment:
        t = STANDALONE + t
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    Path(a.out).write_text(t)
    print(a.out, f"{len(t)/1e6:.2f} MB", [(m["id"], m["ready"]) for m in meta])


if __name__ == "__main__":
    main()
