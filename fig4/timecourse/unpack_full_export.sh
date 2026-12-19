#!/usr/bin/env bash
# Joins transfer/*.part*, checks md5, extracts into this folder.
set -euo pipefail
cd "$(dirname "$0")"
for a in rest data; do
  cat transfer/${a}.tar.gz.part* > ${a}.tar.gz
  md5sum -c transfer/${a}.tar.gz.md5
  tar -xzf ${a}.tar.gz --strip-components=1
  rm ${a}.tar.gz
done
echo "unpacked; remove transfer/ once checked"
