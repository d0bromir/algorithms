"""Known disease variants at positions the exome could not read (ROADMAP item 62).

Table: data/build_clinvar_sites.py. A position with fewer than MIN_READS usable reads is unread: on GIAB exomes no truth
variant below 10 reads was found, and 98 % at or above it (README, section 7)."""
import collections
import gzip
import os
import re
import subprocess
import tempfile

MIN_READS = 10
FAR = 20  # bases from the exon from which a position is outside what an exome is built to read
Site = collections.namedtuple("Site", "chrom pos stars vid name")


def load(path, genes):
    """{gene: [Site]} for the genes asked for"""
    out = collections.defaultdict(list)
    if not path:
        return {}
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rt", encoding="utf-8") if gz else open(path, encoding="utf-8")) as f:
        for line in f:
            g, _, rest = line.partition("\t")
            if g in genes:
                c, p, s, v, n = rest.rstrip("\n").split("\t")
                out[g].append(Site(c, int(p), int(s), v, n))
    return dict(out)


def far_from_exon(name):
    m = re.search(r"c\.[-*]?\d+[+-](\d+)", name)
    return bool(m) and int(m.group(1)) > FAR


def depths(bam, positions, prefix):
    """{(chrom, pos): reads} with MAPQ and base quality >= 20, without duplicates; one pass over the indexed regions"""
    out = {p: 0 for p in positions}
    if not out:
        return out
    fd, bed = tempfile.mkstemp(suffix=".bed")
    try:
        with os.fdopen(fd, "w") as f:
            f.writelines(f"{prefix}{c}\t{p - 1}\t{p}\n" for c, p in sorted(out))
        view = subprocess.Popen(["samtools", "view", "-u", "-M", "-L", bed, bam], stdout=subprocess.PIPE)
        r = subprocess.run(["samtools", "depth", "-Q", "20", "-q", "20", "-b", bed, "-"], stdin=view.stdout,
                           capture_output=True, text=True)
        view.stdout.close()
        if view.wait() or r.returncode:
            raise SystemExit(f"samtools depth at known variants failed: {r.stderr.strip()[:300]}")
    finally:
        os.remove(bed)
    for line in r.stdout.splitlines():
        c, p, d = line.split("\t")[:3]
        k = (c[len(prefix):], int(p))
        if k in out:
            out[k] = int(d)
    return out


def summary(sites, depth):
    """[(gene, known, unread, far from the exons, [unread Sites, best established first])], worst gene first"""
    rows = []
    for g, ss in sites.items():
        miss = sorted((s for s in ss if depth[(s.chrom, s.pos)] < MIN_READS),
                      key=lambda s: (far_from_exon(s.name), -s.stars, s.pos))
        if miss:
            rows.append((g, len(ss), len(miss), sum(far_from_exon(s.name) for s in miss), miss))
    return sorted(rows, key=lambda r: (-sum(s.stars >= 2 and not far_from_exon(s.name) for s in r[4]), r[3] - r[2], r[0]))
