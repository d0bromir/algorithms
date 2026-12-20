"""ROADMAP item 36: the report's own SNV effect (tools/wes_clinical_report/effect.py) against SnpEff on the same MANE
Select transcript, on germline SNVs of SnpEff-annotated VCFs.

    effect_eval.py --models utr_models.tsv.gz --reference GRCh38.fa --vcf A.ann.vcf[.gz] [...] [--half odd|even|all]

Counted: SNVs (one-base REF and ALT) for which either annotator gives a coding or splice effect (the terms in
effect.PROTEIN, synonymous, stop retained, splice region). Reported: agreement of the most severe term, of the HGVS p.
of the missense changes, and every disagreement (up to --show).
"""
import argparse
import collections
import gzip
import os
import re
import resource
import subprocess
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import effect  # noqa: E402
import utr  # noqa: E402

CODING = effect.PROTEIN | {"splice_region_variant", "synonymous_variant", "stop_retained_variant"}
SNPEFF_MAP = {"initiator_codon_variant": "start_lost", "start_retained_variant": "synonymous_variant",
              "5_prime_UTR_premature_start_codon_gain_variant": "5_prime_UTR_variant"}


def opener(p):
    with open(p, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(p, "rt") if gz else open(p)


def fasta_fetcher(fasta, regions):
    seqs = {}
    regions = sorted(set(regions))
    for i in range(0, len(regions), 400):
        cur = None
        out = subprocess.run(["samtools", "faidx", fasta] + [f"{c}:{a}-{b}" for c, a, b in regions[i:i + 400]],
                             capture_output=True, text=True, check=True).stdout
        for line in out.splitlines():
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            else:
                seqs[cur].append(line.strip().upper())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    return lambda c, a, b: seqs.get(f"{c}:{a}-{b}", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--models", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--vcf", nargs="+", required=True)
    ap.add_argument("--half", choices=("odd", "even", "all"), default="all")
    ap.add_argument("--show", type=int, default=40)
    a = ap.parse_args()
    t0 = time.time()
    models = utr.load_models(a.models)
    want = []   # (vcf name, chrom, pos, ref, alt, tx id, snpeff terms, snpeff hgvs_p)
    for path in a.vcf:
        name = os.path.basename(path).split(".")[0]
        seen = set()
        for line in opener(path):
            if line[0] == "#":
                continue
            t = line.split("\t", 8)
            chrom, pos, ref, alts = t[0], int(t[1]), t[3], t[4]
            if not chrom.isdigit() or (a.half == "odd") != (int(chrom) % 2 == 1) and a.half != "all":
                continue
            m = re.search(r"(?:^|;)ANN=([^;\t]+)", t[7])
            if not m:
                continue
            for alt in alts.split(","):
                if len(ref) != 1 or len(alt) != 1 or alt == "*" or (chrom, pos, alt) in seen:
                    continue
                for ann in m.group(1).split(","):
                    f = ann.split("|")
                    if len(f) > 10 and f[0] == alt and f[6].split(".")[0] in models:
                        terms = {SNPEFF_MAP.get(x, x) for x in f[1].split("&")}
                        want.append((name, chrom, pos, ref, alt, f[6].split(".")[0], terms, f[10]))
                        seen.add((chrom, pos, alt))
                        break
    txs = {w[5] for w in want}
    fetch = fasta_fetcher(a.reference, [(models[x].chrom, s, e) for x in txs for s, e in models[x].exons])
    coding = {x: effect.Coding(models[x], fetch) for x in txs}
    t1 = time.time()
    n = agree = mis_n = mis_ok = 0
    by = collections.Counter()
    bad = []
    for name, chrom, pos, ref, alt, x, sterms, shp in want:
        terms, prim, _hc, hp = effect.snv_effect(coding[x], pos, ref, alt)
        sprim = effect.primary(sterms)
        if not (CODING & sterms or CODING & terms):
            continue
        n += 1
        ok = prim == sprim
        agree += ok
        by[(sprim, ok)] += 1
        if not ok:
            bad.append((name, chrom, pos, ref, alt, x, sprim, prim, shp, hp))
        if sprim == "missense_variant" and prim == "missense_variant":
            mis_n += 1
            mis_ok += shp == hp
            if shp != hp:
                bad.append((name, chrom, pos, ref, alt, x, "HGVS", "HGVS", shp, hp))
    t2 = time.time()
    print(f"SNVs with a coding or splice effect (either annotator), half {a.half}: {n}")
    print(f"most severe term agrees: {agree}/{n} = {100 * agree / max(n, 1):.3f} %")
    print(f"missense HGVS p. agrees: {mis_ok}/{mis_n} = {100 * mis_ok / max(mis_n, 1):.3f} %")
    print("by SnpEff's term: agree / differ")
    for term in effect.SEVERITY + ("other",):
        k = [(t, ok) for (t, ok) in by if (t == term or (term == "other" and t not in effect.SEVERITY))]
        if k:
            print(f"  {term}\t{sum(by[x] for x in k if x[1])}\t{sum(by[x] for x in k if not x[1])}")
    for b in bad[:a.show]:
        print("  differs:", *b)
    mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024
    print(f"time: reading {t1 - t0:.1f} s, effects {t2 - t1:.1f} s; peak memory {mem:.2f} GB")


if __name__ == "__main__":
    main()
