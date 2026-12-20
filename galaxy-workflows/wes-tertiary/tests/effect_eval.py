"""ROADMAP items 36 and 38: the report's own effect (tools/wes_clinical_report/effect.py) against SnpEff on the same MANE
Select transcript, on germline SNVs (default) or small insertions and deletions (--indels, up to 20 bp) of
SnpEff-annotated VCFs.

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
              "5_prime_UTR_premature_start_codon_gain_variant": "5_prime_UTR_variant",
              "conservative_inframe_deletion": "inframe_deletion", "disruptive_inframe_deletion": "inframe_deletion",
              "conservative_inframe_insertion": "inframe_insertion", "disruptive_inframe_insertion": "inframe_insertion"}
FS = re.compile(r"^(p\.[A-Z][a-z]{2}\d+)(?:[A-Z][a-z]{2})?fs.*$")


def protein_key(hp, frameshift=False):
    """HGVS p. compared: frameshifts by their first changed residue (SnpEff writes p.Arg2fs, the report
    p.Arg2LeufsTer5, or p.Arg2Ter when the first new residue is a stop)."""
    m = FS.match(hp or "")
    if m:
        return m.group(1) + "fs"
    if frameshift and (hp or "").endswith("Ter"):
        return hp[:-3] + "fs"
    return hp


AA1 = {v: k for k, v in effect.AA3.items()}
HP = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)(?:_([A-Z][a-z]{2})(\d+))?(del|dup|ins|delins)((?:[A-Z][a-z]{2})*)$")


def apply_p(prot, hp):
    """The protein after an in-frame HGVS p. change (del, dup, ins, delins), or None when it cannot be read."""
    m = HP.match(hp or "")
    if not m:
        return None
    a, i, b, j, kind, seq = m.groups()
    i = int(i)
    j = int(j) if j else i
    ins = "".join(AA1.get(seq[x:x + 3], "?") for x in range(0, len(seq), 3))
    if prot[i - 1:i] != AA1.get(a) or (b and prot[j - 1:j] != AA1.get(b)):
        return None
    if kind == "del":
        return prot[:i - 1] + prot[j:]
    if kind == "dup":
        return prot[:j] + prot[i - 1:j] + prot[j:]
    if kind == "ins":
        return prot[:i] + ins + prot[i:]
    return prot[:i - 1] + ins + prot[j:]


def same_protein(c, shp, hp, fs):
    """Do the two HGVS p. describe the same change? Frameshifts by their first changed residue; in-frame changes by
    the protein they give (in a repeat SnpEff names the first unit, HGVS and the report the last)."""
    if protein_key(shp, fs) == protein_key(hp, fs):
        return True
    if fs:
        return False
    prot = effect._protein(c.seq, c.cds_s)
    x, y = apply_p(prot, shp), apply_p(prot, hp)
    return x is not None and x == y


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
    ap.add_argument("--indels", action="store_true", help="insertions and deletions up to 20 bp instead of SNVs")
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
                snv = len(ref) == 1 and len(alt) == 1
                if alt == "*" or "<" in alt or (chrom, pos, alt) in seen or snv == a.indels or \
                        (a.indels and (len(ref) > 21 or len(alt) > 21)):
                    continue
                for ann in m.group(1).split(","):
                    f = ann.split("|")
                    if len(f) > 10 and f[0] == alt and f[6].split(".")[0] in models:
                        terms = {SNPEFF_MAP.get(x, x) for x in f[1].split("&")}
                        want.append((name, chrom, pos, ref, alt, f[6].split(".")[0], terms, f[10]))
                        seen.add((chrom, pos, alt))
                        break
    txs = {w[5] for w in want}
    fetch = fasta_fetcher(a.reference, [(models[x].chrom, s, e) for x in txs for s, e in models[x].exons] +
                          ([(w[1], w[2] - 80, w[2] + 100) for w in want] if a.indels else []))
    coding = {x: effect.Coding(models[x], fetch) for x in txs}
    t1 = time.time()
    n = agree = mis_n = mis_ok = 0
    by = collections.Counter()
    bad = []
    for name, chrom, pos, ref, alt, x, sterms, shp in want:
        terms, prim, _hc, hp = effect.variant_effect(coding[x], pos, ref, alt,
                                                     (pos - 80, fetch(chrom, pos - 80, pos + 100)) if a.indels else None)
        sprim = effect.primary(sterms)
        if not (CODING & sterms or CODING & terms):
            continue
        n += 1
        ok = prim == sprim
        agree += ok
        by[(sprim, ok)] += 1
        if not ok:
            bad.append((name, chrom, pos, ref, alt, x, sprim, prim, shp, hp))
        pkind = ("frameshift_variant", "inframe_deletion", "inframe_insertion") if a.indels else ("missense_variant",)
        if ok and prim in pkind:
            mis_n += 1
            fs = prim == "frameshift_variant"
            same = same_protein(coding[x], shp, hp, fs) if a.indels else shp == hp
            mis_ok += same
            if not same:
                bad.append((name, chrom, pos, ref, alt, x, "HGVS", "HGVS", shp, hp))
    t2 = time.time()
    kind = "indels (up to 20 bp)" if a.indels else "SNVs"
    print(f"{kind} with a coding or splice effect (either annotator), half {a.half}: {n}")
    print(f"most severe term agrees: {agree}/{n} = {100 * agree / max(n, 1):.3f} %")
    what = "frameshift and in-frame" if a.indels else "missense"
    print(f"{what} HGVS p. agrees (same effect): {mis_ok}/{mis_n} = {100 * mis_ok / max(mis_n, 1):.3f} %")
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
