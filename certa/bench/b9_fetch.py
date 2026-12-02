#!/usr/bin/env python3
"""Download a selected set of HPRC haplotypes' segdup BEDs + chains-to-GRCh38 (RAM).

Joins the segdups and chains index CSVs on (sample_id, haplotype), converts the S3
URIs to HTTPS, and downloads into /dev/shm/a2/b9/hap/<assembly>/. Small files only
(no 3 GB FASTAs): segdup BEDs give per-haplotype duplication coordinates; the chain
lifts them to GRCh38 so copy counts at the phantom loci can be tallied.

  python3 b9_fetch.py SAMPLE [SAMPLE ...]      # both haplotypes of each sample
"""
import csv
import gzip
import os
import subprocess
import sys

B9 = "/dev/shm/a2/b9"


def load_index(name):
    rows = {}
    with open(f"{B9}/{name}") as f:
        for r in csv.DictReader(f):
            rows[(r["sample_id"], r["haplotype"])] = r
    return rows


def https(u):
    return u.replace("s3://human-pangenomics/", "https://s3-us-west-2.amazonaws.com/human-pangenomics/")


def main():
    sd = load_index("segdups.index.csv")
    ch = load_index("chains.index.csv")
    samples = sys.argv[1:] or ["HG00097"]
    first = True
    for s in samples:
        for hap in ("1", "2"):
            k = (s, hap)
            if k not in sd or k not in ch:
                print(f"skip {s} hap{hap} (not in index)")
                continue
            asm = sd[k]["assembly_name"]
            d = f"{B9}/hap/{asm}"
            os.makedirs(d, exist_ok=True)
            for url, fn in [(https(sd[k]["location"]), "sd.bed"), (https(ch[k]["location"]), "ch.chain.gz")]:
                out = f"{d}/{fn}"
                if not os.path.exists(out) or os.path.getsize(out) == 0:
                    subprocess.run(["curl", "-s", "-m", "300", "-o", out, url], check=True)
            sz_sd = os.path.getsize(f"{d}/sd.bed")
            sz_ch = os.path.getsize(f"{d}/ch.chain.gz")
            print(f"{asm}: sd.bed {sz_sd/1e6:.2f} MB, chain {sz_ch/1e6:.2f} MB")
            if first:
                with open(f"{d}/sd.bed") as f:
                    print("  sd.bed head:", [next(f).strip() for _ in range(2)])
                with gzip.open(f"{d}/ch.chain.gz", "rt") as f:
                    print("  chain head:", next(f).strip())
                first = False


if __name__ == "__main__":
    main()
