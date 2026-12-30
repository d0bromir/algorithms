"""Known disease variants at positions the exome could not read (ROADMAP item 62), and those a few reads show although
the call list lacks them (item 64).

Table: data/build_clinvar_sites.py. A position with fewer than MIN_READS usable reads is unread: on GIAB exomes no truth
variant below 10 reads was found, and 98 % at or above it (README, section 7)."""
import collections
import gzip
import os
import re
import subprocess
import tempfile

MIN_READS = 10
SEEN_READS, SEEN_SHARE = 2, 0.2  # reads with exactly the known allele: chosen on HG003 and HG004 (tests/known_reads_eval.py)
AGAINST = 3  # reads of the other strand without an allele seen on one strand only: an artefact of the assay (same exomes)
FAR = 20  # bases from the exon from which a position is outside what an exome is built to read
Site = collections.namedtuple("Site", "chrom pos stars vid name")


def load(path, genes):
    """{gene: [Site]} for the genes asked for"""
    out = collections.defaultdict(list)
    if not path:
        return {}
    for t in _rows(path):
        if t[0] in genes:
            out[t[0]].append(Site(t[1], int(t[2]), int(t[3]), t[4], t[5]))
    return dict(out)


def _rows(path):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rt", encoding="utf-8") if gz else open(path, encoding="utf-8")) as f:
        for line in f:
            if line[0] != "#":
                yield line.rstrip("\n").split("\t")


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


def pileup_reads(bases):
    """[(base, "" or the insertion "+AC" / deletion "-NN" that follows it, reverse strand?)], one per read, from the bases
    column of samtools mpileup --reverse-del without a reference; "*" or "#" (reverse) where the read has the base deleted"""
    out, i, s = [], 0, bases
    while i < len(s):
        c = s[i]
        if c == "^":
            i += 2
        elif c in "+-":
            j = i + 1
            while s[j].isdigit():
                j += 1
            k = j + int(s[i + 1:j])
            out[-1] = (out[-1][0], c + s[j:k].upper(), out[-1][2])
            i = k
        else:
            if c != "$":
                out.append((c.upper(), "", c.islower() or c in ",#"))
            i += 1
    return out


def _pileup(bam, positions, prefix, names, threads):
    """yields (chrom, pos, [(base, indel, reverse)], qualities, read names or None) per position with reads; MAPQ and base quality
    >= 20, no duplicates; both mates of a pair"""
    fd, bed = tempfile.mkstemp(suffix=".bed")
    try:
        with os.fdopen(fd, "w") as f:
            f.writelines(f"{prefix}{c}\t{p - 1}\t{p}\n" for c, p in sorted(positions))
        view = subprocess.Popen(["samtools", "view", "-u", "-@", str(threads), "-M", "-L", bed, "-q", "20", "-F", "3844", bam],
                                stdout=subprocess.PIPE)
        with tempfile.TemporaryFile("w+") as err:
            pile = subprocess.Popen(["samtools", "mpileup", "-B", "-A", "-x", "--reverse-del", "-q", "20", "-Q", "20", "-l", bed]
                                    + (["--output-QNAME"] if names else []) + ["-"], stdin=view.stdout, stdout=subprocess.PIPE, stderr=err, text=True)
            view.stdout.close()
            for line in pile.stdout:
                t = line.rstrip("\n").split("\t")
                if t[3] != "0":
                    yield t[0][len(prefix):], int(t[1]), pileup_reads(t[4]), t[5], t[6].split(",") if names else None
            if pile.wait() or view.wait():
                err.seek(0)
                raise SystemExit(f"samtools mpileup at known variants failed: {err.read().strip()[:300]}")
    finally:
        os.remove(bed)


def allele_reads(bam, alleles, prefix, threads=4):
    """{(chrom, pos, ref, alt): (fragments with exactly this allele, fragments, reads against it)}: the last is 0, or, if
    reads of one strand only show the allele, the number of reads of the other strand, none of which shows it. Of two overlapping mates the better base
    counts; an insertion or deletion counts if either mate shows it (the other one is often clipped there). Where no read
    has the allele the second number counts reads."""
    at = collections.defaultdict(list)  # position -> [(allele, base or indel a read with it shows there)]
    for x in alleles:
        c, p, r, a = x
        if len(r) == len(a):
            for i in range(len(r)):
                if r[i] != a[i]:
                    at[(c, p + i)].append((x, a[i]))
        elif r[0] == a[0] and min(len(r), len(a)) == 1:  # else a block of bases is replaced: callers write it in several ways
            at[(c, p)].append((x, "+" + a[1:] if len(a) > 1 else "-" + "N" * (len(r) - 1)))
    out = {x: (0, 0, 0) for x in alleles}
    if not at:
        return out
    hits = set()
    for c, p, reads, _q, _n in _pileup(bam, at, prefix, False, threads):
        shown = {r[0] for r in reads} | {r[1] for r in reads}
        for x, b in at.get((c, p), ()):
            out[x] = (0, len(reads), 0)
            if b in shown:
                hits.add((c, p))
    got = {}
    for c, p, reads, quals, names in _pileup(bam, hits, prefix, True, threads) if hits else ():
        best, indels = {}, collections.defaultdict(set)
        for (b, i, _s), q, n in zip(reads, quals, names):
            if n not in best or q > best[n][0]:
                best[n] = (q, b)
            indels[n].add(i)
        for x, b in at[(c, p)]:
            n = sum(b in indels[m] for m in best) if b[0] in "+-" else sum(v[1] == b for v in best.values())
            strands = [s for r, i, s in reads if b == (i if b[0] in "+-" else r)]
            against = sum(s != strands[0] for _r, _i, s in reads) if len(set(strands)) == 1 else 0
            old = got.get(x, (n, len(best), 0))
            got[x] = min(old[:2], (n, len(best))) + (max(old[2], against),)
    out.update(got)
    for x in got:  # an allele of several bases: a changed base that no read shows was not looked at twice
        if len(x[2]) == len(x[3]) and any((x[0], q) not in hits for q in changed(*x[1:])):
            out[x] = (0, got[x][1], 0)
    return out


def load_alleles(path):
    """{(chrom, pos, ref, alt) as in a VCF: ([genes], stars, variation id, name)}; empty for a table without alleles (before 0.71)"""
    out = {}
    if not path:
        return out
    for t in _rows(path):
        if len(t) < 8 or " " in t[0]:
            continue
        g, c, p, stars, vid, name, ref, alt = t[:8]
        x = (c, int(p) - (len(ref) != len(alt) and ref[0] == alt[0]), ref, alt)
        if x in out:
            if g not in out[x][0]:
                out[x][0].append(g)
        else:
            out[x] = ([g], int(stars), vid, name)
    return out


def uncalled(alleles, called, bam, prefix):
    """[(allele, reads with it, reads)], left out: known alleles the reads show and no call covers, and the number of those
    left out because only one strand shows them and the other contradicts. called: [(chrom, pos, ref, alt)]"""
    cover = {(c, q) for c, p, r, a in called for q in changed(p, r, a)}
    n = allele_reads(bam, [x for x in alleles if not any((x[0], q) in cover for q in changed(*x[1:]))], prefix)
    seen = [(x, k, d, o) for x, (k, d, o) in n.items() if k >= SEEN_READS and k >= SEEN_SHARE * d]
    return [x[:3] for x in seen if x[3] < AGAINST], sum(x[3] >= AGAINST for x in seen)


def summary(sites, depth):
    """[(gene, known, unread, far from the exons, [unread Sites, best established first])], worst gene first"""
    rows = []
    for g, ss in sites.items():
        miss = sorted((s for s in ss if depth[(s.chrom, s.pos)] < MIN_READS),
                      key=lambda s: (far_from_exon(s.name), -s.stars, s.pos))
        if miss:
            rows.append((g, len(ss), len(miss), sum(far_from_exon(s.name) for s in miss), miss))
    return sorted(rows, key=lambda r: (-sum(s.stars >= 2 and not far_from_exon(s.name) for s in r[4]), r[3] - r[2], r[0]))
