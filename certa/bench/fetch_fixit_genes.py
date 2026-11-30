#!/usr/bin/env python3
"""Fetch GRCh38 coordinates of the FixItFelix collapsed/false-dup genes from
Ensembl REST and write a BED (RAM). Source of truth for b5_fixit.py gene spans.

  python3 fetch_fixit_genes.py OUT.bed
"""
import json
import sys
import urllib.request

GENES = ["KMT2C", "KCNJ18", "MAP2K3", "DUSP22", "FANCD2", "GPRIN2", "KCNJ12"]


def lookup(g):
    url = f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{g}?content-type=application/json"
    with urllib.request.urlopen(url, timeout=30) as r:
        return json.load(r)


def main():
    out = sys.argv[1]
    rows = []
    for g in GENES:
        d = lookup(g)
        c = d["seq_region_name"]
        s, e = int(d["start"]), int(d["end"])
        rows.append((c, s - 1, e, g, d.get("strand", 0), d["id"]))
        print(f"{g:8s} chr{c}:{s:,}-{e:,} strand={d.get('strand')} {d['id']}")
    with open(out, "w") as f:
        for c, s, e, g, st, gid in rows:
            f.write(f"{c}\t{s}\t{e}\t{g}\t{st}\t{gid}\n")
    print(f"wrote {out} ({len(rows)} genes)")


if __name__ == "__main__":
    main()
