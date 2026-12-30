#!/usr/bin/env python3
"""Do a few reads show a real variant that the caller's list lacks? (ROADMAP item 64)

Positives: truth alleles of a GIAB sample (v4.2.1, benchmark regions) in coding exons that the workflow did not call.
Negatives: ClinVar's pathogenic / likely pathogenic alleles in the benchmark regions that the truth does not have.
For both, the reads that carry exactly this allele are counted (samtools mpileup, MAPQ and base quality >= 20, no
duplicates, one count per fragment). Prints, per rule (at least K reads and a share F of the reads), the share of the
positives found and the number of negatives shown.

    known_reads_eval.py --truth t.vcf.gz --bench bench.bed --coding cds.bed --bam a.bam --vcf calls.vcf --clinvar clinvar.vcf.gz --samtools PATH
"""
import argparse
import bisect
import collections
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import unread  # noqa: E402
from unread_sites_eval import alleles, opener, trim  # noqa: E402


def regions(path):
    iv = collections.defaultdict(list)
    for line in open(path):
        t = line.split("\t")
        iv[t[0].replace("chr", "")].append((int(t[1]), int(t[2])))
    st = {c: [x[0] for x in sorted(v)] for c, v in iv.items()}
    for v in iv.values():
        v.sort()

    def inside(c, p):
        i = bisect.bisect_right(st.get(c, []), p - 1) - 1
        return i >= 0 and p <= iv[c][i][1]
    return inside


def known(path, inside):
    """ClinVar VCF: {(chrom, pos, ref, alt)} as ClinVar writes them, P/LP, at least one star, up to 50 bp"""
    for line in opener(path):
        if line[0] == "#":
            continue
        t = line.rstrip("\n").split("\t")
        i = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
        if i.get("CLNSIG", "").lower().startswith(("pathogenic", "likely_pathogenic")) and max(len(t[3]), len(t[4])) <= 50 \
                and not i.get("CLNREVSTAT", "no_").startswith("no_") and set(t[3] + t[4]) <= set("ACGT") and inside(t[0], int(t[1])):
            yield t[0], int(t[1]), t[3], t[4]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    for o in ("truth", "bench", "coding", "bam", "vcf", "clinvar", "samtools"):
        ap.add_argument("--" + o, required=True)
    ap.add_argument("--show", action="store_true", help="list the negatives shown by the loosest rule")
    ap.add_argument("--no-overlap", action="store_true", help="leave out alleles whose bases another call covers")
    a = ap.parse_args(argv)
    os.environ["PATH"] = os.path.dirname(a.samtools) + os.pathsep + os.environ["PATH"]
    bench, coding = regions(a.bench), regions(a.coding)
    truth = {}  # trimmed allele -> as written
    for line in opener(a.truth):
        if line[0] == "#":
            continue
        t = line.rstrip("\n").split("\t")
        c, p, gt = t[0].replace("chr", ""), int(t[1]), t[9].split(":")[0].replace("|", "/").split("/")
        for k, x in enumerate(t[4].split(","), 1):
            if str(k) in gt and x not in ("*", "."):
                truth[(c,) + trim(p, t[3], x)] = (c, p, t[3], x)
    called = {x[:4] for x in alleles(a.vcf)}
    pos = {w for k, w in truth.items() if k not in called and bench(w[0], w[1]) and coding(w[0], w[1])}
    neg = {w for w in known(a.clinvar, bench) if (w[0],) + trim(*w[1:]) not in truth}
    called_neg = sum((w[0],) + trim(*w[1:]) in called for w in neg)
    neg = {w for w in neg if (w[0],) + trim(*w[1:]) not in called}
    if a.no_overlap:  # as the report does it: a call over the same bases already tells of a change there
        cover = {(c, q) for c, p, r, _x in called for q in range(p, p + max(len(r), 1))}
        before = len(pos), len(neg)
        pos, neg = ({w for w in s if not any((w[0], q) in cover for q in unread.changed(*w[1:]))} for s in (pos, neg))
        print(f"left out, another call covers the bases: {before[0] - len(pos)} real, {before[1] - len(neg)} absent")
    counts = unread.allele_reads(a.bam, pos | neg, unread.chr_prefix(a.bam))
    print(f"truth alleles in coding exons {sum(bench(w[0], w[1]) and coding(w[0], w[1]) for w in truth.values())}, not called {len(pos)}; "
          f"known disease alleles the truth lacks {len(neg) + called_neg}, of them called {called_neg}")
    for label, s in (("real", pos), ("absent", neg)):
        shown = [w for w in s if counts[w][0] >= unread.SEEN_READS and counts[w][0] >= unread.SEEN_SHARE * counts[w][1]]
        kept = [w for w in shown if counts[w][2] < unread.AGAINST]
        print(f"the report's rule, {label}: {len(kept)} of {len(s)} shown; before the strand rule {len(shown)}")
        if label == "absent":
            for w in kept:
                print("     shown though absent", *w, *counts[w])
    for lo, hi, name in ((0, 10, "below 10 reads"), (10, 10 ** 9, "10 reads or more")):
        P = [counts[w][:2] for w in pos if lo <= counts[w][1] < hi]
        N = [w for w in neg if lo <= counts[w][1] < hi]
        print(f" {name}: {len(P)} real, {len(N)} absent")
        for k in (1, 2, 3, 4, 5):
            print("   K>=%d " % k + " ".join(f"F>={f}: {sum(x >= k and x >= f * d for x, d in P)}/{sum(counts[w][0] >= k and counts[w][0] >= f * counts[w][1] for w in N)}"
                                              for f in (0.1, 0.2, 0.25, 0.3)))
        if a.show:
            for w in sorted(N):
                if counts[w][0] >= 2 and counts[w][0] >= .2 * counts[w][1]:
                    print("     absent", *w, *counts[w])


if __name__ == "__main__":
    sys.exit(main())
