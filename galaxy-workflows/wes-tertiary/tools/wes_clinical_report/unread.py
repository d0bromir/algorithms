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


def changed(pos, ref, alt):
    """positions of the bases an allele changes (for an insertion the base before it)"""
    if len(ref) == len(alt):
        return [pos + i for i in range(len(ref)) if ref[i] != alt[i]]
    return list(range(pos + 1, pos + len(ref))) if len(ref) > len(alt) and ref[0] == alt[0] else list(range(pos, pos + len(ref)))


def chr_prefix(bam):
    head = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True, check=True).stdout
    return "chr" if "\tSN:chr1\t" in head else ""


def pileup_alleles(bases):
    """Counter of the bases column of samtools mpileup without a reference: A C G T, "*" and ("+"|"-", inserted or deleted bases)"""
    n, i = collections.Counter(), 0
    s = bases.upper()
    while i < len(s):
        c = s[i]
        if c == "^":
            i += 2
        elif c in "+-":
            j = i + 1
            while s[j].isdigit():
                j += 1
            k = j + int(s[i + 1:j])
            n[(c, s[j:k])] += 1
            i = k
        else:
            if c != "$":
                n[c] += 1
            i += 1
    return n


def allele_reads(bam, alleles, prefix, threads=4):
    """{(chrom, pos, ref, alt): (fragments with exactly this allele, fragments)}; MAPQ and base quality >= 20, no duplicates"""
    want = {(c, p + i) for c, p, r, a in alleles for i in (range(len(r)) if len(r) == len(a) else (0,))}
    out = {x: (0, 0) for x in alleles}
    if not want:
        return out
    fd, bed = tempfile.mkstemp(suffix=".bed")
    seen = {}
    try:
        with os.fdopen(fd, "w") as f:
            f.writelines(f"{prefix}{c}\t{p - 1}\t{p}\n" for c, p in sorted(want))
        view = subprocess.Popen(["samtools", "view", "-u", "-@", str(threads), "-M", "-L", bed, "-q", "20", "-F", "3844", bam], stdout=subprocess.PIPE)
        pile = subprocess.Popen(["samtools", "mpileup", "-B", "-A", "-q", "20", "-Q", "20", "-l", bed, "-"], stdin=view.stdout,
                                stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        view.stdout.close()
        for line in pile.stdout:
            t = line.split("\t")
            if t[3] != "0":
                seen[(t[0][len(prefix):], int(t[1]))] = pileup_alleles(t[4])
        err = pile.stderr.read()
        if pile.wait() or view.wait():
            raise SystemExit(f"samtools mpileup at known variants failed: {err.strip()[:300]}")
    finally:
        os.remove(bed)
    total = {k: sum(n for b, n in v.items() if isinstance(b, str)) for k, v in seen.items()}
    for x in out:
        c, p, r, a = x
        if (c, p) not in seen:
            continue
        if len(r) == len(a):
            n = min(seen.get((c, p + i), {}).get(a[i], 0) for i in range(len(r)) if r[i] != a[i])
        elif r[0] != a[0]:
            continue  # bases replaced by a block of another length: callers write it in several ways
        elif len(r) > len(a) == 1:
            n = sum(v for b, v in seen[(c, p)].items() if b[0] == "-" and len(b[1]) == len(r) - 1)  # the deleted bases are N without a reference
        elif len(a) > len(r) == 1:
            n = seen[(c, p)].get(("+", a[1:]), 0)
        else:
            continue
        out[x] = (n, total[(c, p)])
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
