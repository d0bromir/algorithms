#!/usr/bin/env python3
"""Sample identity and contamination from an exome: DNA contamination estimate, genotype fingerprint, kinship.

The reads at 5,341 common coding SNVs (data/identity_sites.tsv: gnomAD v4.1 AF 0.2-0.8, autosomal, outside
segmental duplications, >= 100 kb apart) give:
* contamination: the fraction alpha of the reads from another person that best explains the allele fractions
  (maximum likelihood; at each site the sample's genotype g1 and the contaminant's g2 are hidden, each with its
  Hardy-Weinberg prior from the gnomAD frequency, and the reads carry the alternative allele with probability
  (1 - alpha) g1 / 2 + alpha g2 / 2, plus sequencing error; VerifyBamID's FREEMIX model without ancestry);
* a fingerprint (the genotype at each site with enough reads), written as a TSV;
* kinship with other samples' fingerprints (KING-robust: (N_het,het - 2 N_opposite homozygotes) / (N_het of one +
  N_het of the other), over the sites both called): about 0.5 for the same person (duplicate or sample swap), 0.25
  for parent-child or siblings, 0.125 second degree, 0 unrelated (Manichaikul et al., Bioinformatics 2010).

    wes_identity.py --bam s.bam [--fingerprints a.tsv b.tsv ...] --fingerprint s.tsv --json summary.json
"""
import argparse
import collections
import concurrent.futures
import json
import math
import os
import subprocess
import sys
import tempfile
import time

VERSION = "0.1.1"
HERE = os.path.dirname(os.path.abspath(__file__))
SITES = os.path.join(HERE, "data", "identity_sites.tsv")
# chosen on the tuning mixtures of GIAB exomes (tests/identity_eval.py, README section 7)
MIN_DEPTH = 30     # reads for a site to count in the contamination estimate
ERROR = 0.001      # per-read error in the contamination model
GT_MIN_DEPTH = 15  # reads for a site's genotype in the fingerprint (kinship validated with 15)
HET_LOW, HET_HIGH = 0.15, 0.85  # fingerprint genotype: alt fraction below / between / above
# KING kinship cut-offs (Manichaikul et al. 2010)
KING = ((0.354, "same person (duplicate, sample swap or identical twin)"), (0.177, "first-degree relative"),
        (0.0884, "second-degree relative"), (0.0442, "third-degree relative"))
CONTAMINATED = 0.02  # estimate at which a sample is reported as contaminated (README section 7)
# fewest sites for an estimate (0.1.1, set after a 6x laboratory exome gave "44 % contaminated" from 7 sites and
# "relatives" from 259; the GIAB and laboratory exomes above 40x use 4,100-5,340)
MIN_SITES = 500


def load_sites(path=SITES):
    out = []
    for line in open(path):
        if line.startswith("#"):
            continue
        c, p, r, a, af = line.rstrip("\n").split("\t")
        out.append((c, int(p), r, a, float(af)))
    return out


def prefix_of(bam):
    h = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True, check=True).stdout
    return "chr" if "SN:chr1\t" in h else ""


def pile_chrom(bam, chrom, sites):
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for _c, p, *_ in sites:
            f.write(f"{chrom}\t{p - 1}\t{p}\n")
        bed = f.name
    lo, hi = min(s[1] for s in sites), max(s[1] for s in sites)
    res = subprocess.run(["samtools", "mpileup", "-q", "20", "-Q", "20", "--ff", "1796", "-B", "-d", "10000",
                          "-l", bed, "-r", f"{chrom}:{lo}-{hi}", bam], capture_output=True, text=True)
    os.unlink(bed)
    if res.returncode:
        raise RuntimeError(res.stderr)
    out = {}
    for line in res.stdout.splitlines():
        t = line.split("\t")
        if len(t) < 5:
            continue
        ref, bases, c, i = t[2].upper(), t[4], collections.Counter(), 0
        while i < len(bases):
            ch = bases[i]
            if ch == "^":
                i += 2
                continue
            if ch in "+-":
                j = i + 1
                while j < len(bases) and bases[j].isdigit():
                    j += 1
                i = j + int(bases[i + 1:j])
                continue
            c[ref if ch in ".," else ch.upper()] += 1
            i += 1
        out[int(t[1])] = c
    return out


def pileup(bam, sites, threads=4):
    """[(site, ref reads, alt reads)] for every site (0, 0 without reads)."""
    pfx = prefix_of(bam)
    by = collections.defaultdict(list)
    for s in sites:
        by[s[0]].append(s)
    counts = {}
    with concurrent.futures.ThreadPoolExecutor(threads) as ex:
        for c, res in zip(by, ex.map(lambda c: pile_chrom(bam, pfx + c, by[c]), by)):
            for p, cnt in res.items():
                counts[(c, p)] = cnt
    out = []
    for s in sites:
        cnt = counts.get((s[0], s[1]), collections.Counter())
        out.append((s, cnt[s[2]], cnt[s[3]]))
    return out


def site_loglik(obs, al, error):
    """Log-likelihood of contamination fraction al: the sample's genotype g1 and the contaminant's g2 are hidden,
    each with its Hardy-Weinberg prior from the gnomAD frequency (VerifyBamID's model without ancestry)."""
    ll = 0.0
    for p, n, k in obs:
        pr = ((1 - p) ** 2, 2 * p * (1 - p), p * p)
        terms = []
        for g1 in (0, 1, 2):
            for g2 in (0, 1, 2):
                q = (1 - al) * g1 / 2 + al * g2 / 2
                q = q * (1 - error) + (1 - q) * error
                terms.append(math.log(pr[g1] * pr[g2]) + k * math.log(q) + (n - k) * math.log(1 - q))
        mx = max(terms)
        ll += mx + math.log(sum(math.exp(x - mx) for x in terms))
    return ll


def contamination(data, min_depth=MIN_DEPTH, error=ERROR):
    """(alpha, log-likelihood at alpha) by golden-section search on 0-0.5 (the likelihood has one maximum)."""
    obs = [(s[4], r + a, a) for s, r, a in data if r + a >= min_depth]
    if not obs:
        return None, None
    lo, hi, gr = 0.0, 0.5, (math.sqrt(5) - 1) / 2
    x1, x2 = hi - gr * (hi - lo), lo + gr * (hi - lo)
    f1, f2 = site_loglik(obs, x1, error), site_loglik(obs, x2, error)
    while hi - lo > 2e-4:
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + gr * (hi - lo)
            f2 = site_loglik(obs, x2, error)
        else:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - gr * (hi - lo)
            f1 = site_loglik(obs, x1, error)
    al = (lo + hi) / 2
    f0 = site_loglik(obs, 0.0, error)
    fa = site_loglik(obs, al, error)
    return (0.0, f0) if f0 >= fa else (round(al, 4), fa)


def estimate_contamination(data):
    """The contamination estimate, or None with fewer than MIN_SITES sites of MIN_DEPTH reads."""
    if sum(1 for _s, r, a in data if r + a >= MIN_DEPTH) < MIN_SITES:
        return None
    return contamination(data)[0]


def genotypes(data, min_depth=GT_MIN_DEPTH):
    out = {}
    for s, r, a in data:
        n = r + a
        if n >= min_depth:
            f = a / n
            out[(s[0], s[1])] = 0 if f < HET_LOW else (2 if f > HET_HIGH else 1)
    return out


def kinship(g1, g2):
    """(KING-robust kinship, sites compared) of two fingerprints {(chrom, pos): 0/1/2}."""
    both = [k for k in g1 if k in g2]
    hh = sum(1 for k in both if g1[k] == 1 and g2[k] == 1)
    opp = sum(1 for k in both if {g1[k], g2[k]} == {0, 2})
    h1 = sum(1 for k in both if g1[k] == 1)
    h2 = sum(1 for k in both if g2[k] == 1)
    if h1 + h2 == 0:
        return None, len(both)
    return (hh - 2 * opp) / (h1 + h2), len(both)


def relation(phi):
    for cut, name in KING:
        if phi >= cut:
            return name
    return "unrelated"


def read_fingerprint(path):
    name, g = os.path.basename(path), {}
    for line in open(path):
        if line.startswith("##sample="):
            name = line.strip().split("=", 1)[1]
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        if len(t) >= 7 and t[6] in ("0", "1", "2"):
            g[(t[0], int(t[1]))] = int(t[6])
    return name, g


def sample_name(bam):
    h = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True).stdout
    for line in h.splitlines():
        if line.startswith("@RG"):
            for f in line.split("\t"):
                if f.startswith("SM:"):
                    return f[3:]
    return os.path.basename(bam)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--sample")
    ap.add_argument("--fingerprints", nargs="*", default=[], help="other samples' fingerprints (this tool's TSVs)")
    ap.add_argument("--fingerprint", required=True, help="output: this sample's fingerprint TSV")
    ap.add_argument("--json", required=True)
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args(argv)
    t0 = time.time()
    sample = a.sample or sample_name(a.bam)
    data = pileup(a.bam, load_sites(), a.threads)
    gts = genotypes(data)
    alpha = estimate_contamination(data)
    depth = sorted(r + al for _s, r, al in data)
    used = [d for d in depth if d >= MIN_DEPTH]
    het = sum(1 for g in gts.values() if g == 1)
    with open(a.fingerprint, "w") as f:
        f.write(f"##wes_identity {VERSION}\n##sample={sample}\n#chrom\tpos\tref\talt\tref_reads\talt_reads\tgenotype\n")
        for s, r, al in data:
            g = gts.get((s[0], s[1]))
            f.write(f"{s[0]}\t{s[1]}\t{s[2]}\t{s[3]}\t{r}\t{al}\t{'' if g is None else g}\n")
    rel = []
    for p in a.fingerprints:
        name, g = read_fingerprint(p)
        if name == sample and g == gts:
            continue  # this sample itself
        phi, n = kinship(gts, g)
        if phi is not None and n >= MIN_SITES:
            rel.append({"sample": name, "kinship": round(phi, 4), "sites": n, "relation": relation(phi)})
    rel.sort(key=lambda x: -x["kinship"])
    res = {"tool": f"wes_identity {VERSION}", "sample": sample, "sites": len(data), "sites_used": len(used),
           "median_depth": depth[len(depth) // 2] if depth else 0, "heterozygosity": round(het / max(1, len(gts)), 3),
           "contamination": alpha, "contaminated": alpha is not None and alpha >= CONTAMINATED,
           "compared": len(rel), "related": [r for r in rel if r["relation"] != "unrelated"],
           "closest": rel[:5], "seconds": round(time.time() - t0, 1)}
    with open(a.json, "w") as f:
        json.dump(res, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    sys.exit(main())
