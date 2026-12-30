#!/usr/bin/env python3
"""fp_site_reads.py SAMTOOLS REF SITES.tsv NAMES.txt NAME=CRAM... > READS.tsv: at each site of fp_sites.py, every
primary record of each run that covers it with an aligned base (any MAPQ): set, site, class, kind, run, qname,
mate (1, 2), flag, contig, pos, MAPQ, CIGAR, the base and its quality at the site, 1 if the base is the false
allele, and the tags XT XB XC XS AS NM (- if absent). NAMES.txt: the read names of all of them, once each, for
the truth (fp_truth.py)."""
import re
import subprocess
import sys

st, ref, sites_path, names_path = sys.argv[1:5]
runs = [a.split("=", 1) for a in sys.argv[5:]]
OP = re.compile(r"(\d+)([MIDNSHP=X])")
TAGS = ("XT", "XB", "XC", "XS", "AS", "NM")


def at(c, pos):
    """(base, quality) of the record's aligned base at 1-based pos, or None (not covered, or deleted there)."""
    r, q = int(c[3]), 0
    for ln, op in OP.findall(c[5]):
        ln = int(ln)
        if op in "M=X":
            if r <= pos < r + ln:
                i = q + pos - r
                return c[9][i], (ord(c[10][i]) - 33 if c[10] != "*" else -1)
            r += ln
            q += ln
        elif op in "IS":
            q += ln
        elif op in "DN":
            if r <= pos < r + ln:
                return None
            r += ln
    return None


names = set()
for line in open(sites_path):
    s = line.rstrip("\n").split("\t")
    if len(s) != 11:
        continue
    st_set, chrom, pos, cls, kind = s[:5]
    pos, false = int(pos), set(s[10].split(","))
    for run, cram in runs:
        out = subprocess.run([st, "view", "-T", ref, "-F", "0x904", cram, f"{chrom}:{pos}-{pos}"],
                             capture_output=True, text=True, check=True).stdout.splitlines()
        for rec in out:
            c = rec.split("\t")
            b = at(c, pos)
            if b is None:
                continue
            flag = int(c[1])
            tags = {t[:2]: t[5:] for t in c[11:]}
            names.add(c[0])
            print("\t".join([st_set, f"{chrom}:{pos}", cls, kind, run, c[0], "1" if flag & 64 else "2", str(flag), c[2],
                             c[3], c[4], c[5], b[0], str(b[1]), "1" if b[0] in false else "0"] +
                            [tags.get(t, "-") for t in TAGS]))
with open(names_path, "w") as f:
    for n in sorted(names):
        f.write(n + "\n")
print(f"{len(names)} read names", file=sys.stderr)
