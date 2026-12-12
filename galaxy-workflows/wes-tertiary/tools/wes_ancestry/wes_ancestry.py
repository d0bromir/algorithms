#!/usr/bin/env python3
"""Genetic ancestry from exome reads: similarity to the gnomAD v4.1 genetic ancestry groups.

At common coding SNVs (data/build_ancestry_sites.py: gnomAD v4.1 joint frequencies of the groups afr, amr, asj, eas,
fin, mid, nfe and sas), the reads with the reference and the alternative base give genotype likelihoods (so low depth
only widens the uncertainty). The person's genome is modelled as a mixture of the groups (Hardy-Weinberg genotypes at
the mixed frequency, sites independent); the mixture proportions are fitted by expectation-maximisation with the
group frequencies fixed (supervised admixture with genotype likelihoods, as in fastNGSadmix; Jorsboe et al. 2017).
The group is the largest proportion when it reaches --min-share. The Ashkenazi, Finnish, Middle Eastern and
non-Finnish European groups share much of their ancestry, so a southern European's shares spread over all four: when
they together reach --related-share, the largest of them is named. Everyone else is "admixed".

This is genetic similarity to reference groups, not ethnicity or nationality; gnomAD's groups are themselves broad
(amr is an admixed group; nfe spans Europe).

    wes_ancestry.py --bam sample.bam --reference GRCh38.fa --sites ancestry_sites.GRCh38.tsv.gz --json out.json
"""
import argparse
import gzip
import json
import os
import subprocess
import sys
import tempfile
import time

import numpy as np

VERSION = "0.1.0"
GROUPS = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")
NAMES = {"afr": "African / African American", "amr": "Admixed American", "asj": "Ashkenazi Jewish",
         "eas": "East Asian", "fin": "Finnish", "mid": "Middle Eastern", "nfe": "non-Finnish European",
         "sas": "South Asian"}
MAPQ = 20
BASEQ = 20
ERROR = 0.01  # base error in the genotype likelihoods
FLOOR = 0.001  # group frequencies kept in [FLOOR, 1 - FLOOR]
MIN_SHARE = 0.5  # largest proportion needed to name a group
RELATED = ("asj", "fin", "mid", "nfe")  # groups whose shares the model cannot separate well
RELATED_SHARE = 0.9  # their joint share that names the largest of them below MIN_SHARE
SPACING = 100000  # one site per this many bases (linkage)
MIN_SITES = 1000  # sites with reads needed for an estimate
ITER = 500
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, file=sys.stderr, flush=True)


def load_sites(path, spacing=SPACING):
    """[(chrom, pos, ref, alt)], frequency matrix (sites x groups), one site per `spacing` bases."""
    sites, freqs = [], []
    last = {}
    with open(path, "rb") as f:
        gz = f.read(2) == bytes((0x1F, 0x8B))  # Galaxy may hand over the sites file uncompressed
    with (gzip.open(path, "rt") if gz else open(path)) as f:
        h = f.readline().rstrip("\n").split("\t")
        col = [h.index("af_" + g) for g in GROUPS]
        for line in f:
            t = line.rstrip("\n").split("\t")
            c, p = t[0], int(t[1])
            if p - last.get(c, -spacing) < spacing:
                continue
            last[c] = p
            sites.append((c, p, t[2], t[3]))
            freqs.append([float(t[i]) for i in col])
    return sites, np.clip(np.array(freqs), FLOOR, 1 - FLOOR)


def bam_chroms(bam):
    out = subprocess.run(["samtools", "view", "-H", bam], capture_output=True, text=True, check=True).stdout
    return {line.split("\t")[1][3:] for line in out.splitlines() if line.startswith("@SQ")}


def count_reads(bam, ref, sites, threads=1):
    """(ref reads, alt reads) per site, from bcftools mpileup over the sites only (index jumps)."""
    chr_named = "chr1" in bam_chroms(bam)
    name = (lambda c: "chr" + c) if chr_named else (lambda c: c)
    idx = {(name(c), p): i for i, (c, p, _, _) in enumerate(sites)}
    with tempfile.NamedTemporaryFile("w", suffix=".tsv", delete=False) as f:
        for c, p, _, _ in sites:
            f.write(f"{name(c)}\t{p}\n")
    try:
        mp = subprocess.Popen(["bcftools", "mpileup", "-f", ref, "-R", f.name, "-a", "AD", "-I", "-q", str(MAPQ),
                               "-Q", str(BASEQ), "-d", "1000", "--threads", str(threads), "-Ou", bam],
                              stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        q = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT\t[%AD]\n"], stdin=mp.stdout,
                           capture_output=True, text=True, check=True)
        if mp.wait() != 0:
            raise RuntimeError("bcftools mpileup failed")
    finally:
        os.remove(f.name)
    n = np.zeros((len(sites), 2))
    for line in q.stdout.splitlines():
        c, p, r, alts, ad = line.split("\t")
        i = idx.get((c, int(p)))
        if i is None or r.upper() != sites[i][2]:
            continue
        ad = [int(x) for x in ad.split(",")] if ad != "." else []
        alts = alts.split(",")
        a = ad[alts.index(sites[i][3]) + 1] if sites[i][3] in alts and len(ad) > alts.index(sites[i][3]) + 1 else 0
        n[i] = (ad[0] if ad else 0, a)
    return n


def likelihoods(n, e=ERROR):
    """Genotype likelihoods (sites x 3: 0, 1, 2 alternative alleles) from the read counts."""
    r, a = n[:, 0:1], n[:, 1:2]
    p_alt = np.array([e, 0.5, 1 - e])
    return np.exp(a * np.log(p_alt) + r * np.log(1 - p_alt) - (a * np.log(p_alt) + r * np.log(1 - p_alt)).max(1,
                                                                                                    keepdims=True))


def fit(gl, f, iters=ITER, tol=1e-7):
    """Mixture proportions over the groups (EM with fixed group frequencies) and the log-likelihood."""
    k = f.shape[1]
    q = np.full(k, 1.0 / k)
    ll = -np.inf
    for _ in range(iters):
        h = f @ q  # mixed alternative-allele frequency per site
        prior = np.stack([(1 - h) ** 2, 2 * h * (1 - h), h ** 2], 1)
        post = gl * prior
        tot = post.sum(1)
        post /= tot[:, None]
        new_ll = np.log(tot).sum()
        alt = post[:, 1] + 2 * post[:, 2]  # expected alternative alleles
        ref = 2 - alt
        w = (alt[:, None] * f / h[:, None] + ref[:, None] * (1 - f) / (1 - h)[:, None]) * q
        q = w.sum(0) / (2 * len(h))
        q /= q.sum()
        if new_ll - ll < tol:
            break
        ll = new_ll
    return q, ll


def assign(q, min_share=MIN_SHARE, related_share=RELATED_SHARE):
    i = int(np.argmax(q))
    related = GROUPS[i] in RELATED and sum(q[GROUPS.index(g)] for g in RELATED) >= related_share
    return GROUPS[i] if q[i] >= min_share or related else "admixed"


def bootstrap(gl, f, n=20, seed=1):
    """Standard error of each proportion over sites resampled in blocks of 100 (linkage-robust)."""
    rng = np.random.default_rng(seed)
    blocks = np.array_split(np.arange(len(gl)), max(1, len(gl) // 100))
    qs = []
    for _ in range(n):
        pick = np.concatenate([blocks[i] for i in rng.integers(0, len(blocks), len(blocks))])
        qs.append(fit(gl[pick], f[pick], iters=200)[0])
    return np.std(qs, 0)


def run(bam, ref, sites_path, spacing=SPACING, min_share=MIN_SHARE, related_share=RELATED_SHARE, threads=1, boot=20, min_sites=MIN_SITES):
    sites, f = load_sites(sites_path, spacing)
    n = count_reads(bam, ref, sites, threads)
    covered = n.sum(1) > 0
    res = {"sites": len(sites), "sites_with_reads": int(covered.sum()),
           "mean_reads": round(float(n[covered].sum(1).mean()), 1) if covered.any() else 0.0}
    if covered.sum() < min_sites:
        res.update({"group": "not assessed", "proportions": None, "note": f"fewer than {min_sites} sites with reads"})
        return res
    gl, fc = likelihoods(n[covered]), f[covered]
    q, ll = fit(gl, fc)
    se = bootstrap(gl, fc, boot) if boot else np.zeros(len(GROUPS))
    g = assign(q, min_share, related_share)
    res.update({"group": g, "named_by": "admixed" if g == "admixed" else "share" if q.max() >= min_share else "related groups",
                "group_name": NAMES.get(g, "admixed (no group reaches %d %%)" % round(100 * min_share)),
                "proportions": {k: round(float(v), 3) for k, v in zip(GROUPS, q)},
                "standard_errors": {k: round(float(v), 3) for k, v in zip(GROUPS, se)},
                "log_likelihood": round(float(ll), 1), "min_share": min_share,
                "related_share": related_share})
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--bam", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--sites", required=True)
    ap.add_argument("--json", required=True)
    ap.add_argument("--sample", default="sample")
    ap.add_argument("--spacing", type=int, default=SPACING)
    ap.add_argument("--min-share", type=float, default=MIN_SHARE)
    ap.add_argument("--related-share", type=float, default=RELATED_SHARE,
                    help="joint share of asj, fin, mid and nfe that names the largest of them")
    ap.add_argument("--bootstrap", type=int, default=20)
    ap.add_argument("--min-sites", type=int, default=MIN_SITES)
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--version", action="version", version=VERSION)
    a = ap.parse_args(argv)
    t0 = time.time()
    res = run(a.bam, a.reference, a.sites, a.spacing, a.min_share, a.related_share, a.threads, a.bootstrap, a.min_sites)
    res = {"version": VERSION, "sample": a.sample, **res, "seconds": round(time.time() - t0, 1)}
    with open(a.json, "w") as f:
        json.dump(res, f, indent=1)
    log(res["group"], res.get("proportions"), f"{res['seconds']} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
