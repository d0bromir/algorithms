#!/usr/bin/env python3
"""Variants read together (tools/wes_clinical_report/codon.py) against phased truth and bcftools csq (ROADMAP item 32).

  groups NAME ANN.vcf MANE SAMPLE.bam REF.fa OUT.tsv
        the same-codon groups and frame-restoring indel pairs of an exome, their phase from the reads, the combined change
  score OUT.tsv TRUTH.csq.vcf [BENCHMARK.bed]
        TRUTH.csq.vcf: the truth's phased calls, split (bcftools norm -m-any), annotated with
        bcftools csq -p a -f REF -g Ensembl.gff3 (reads the haplotypes; independent of this repository). Remove calls with an
        unknown allele or ALT '*' first: bcftools 1.22 crashes on them
"""
import bisect
import collections
import importlib.util
import os
import re
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_clinical_report")
sys.path.insert(0, TOOL)


def groups(name, vcf, mane, bam, fasta, out):
    s = importlib.util.spec_from_file_location("wcr", os.path.join(TOOL, "wes_clinical_report.py"))
    R = importlib.util.module_from_spec(s)
    s.loader.exec_module(R)
    import codon as C
    t0 = time.time()
    if mane != "-":
        R.MANE = R.load_mane(mane)
    _sample, _contigs, vs, prefix = R.parse_vcf(vcf)
    ms = []
    for v in vs:
        R.apply_main_annotation(v)
        a = next((x for x in v.anns if x[6] == v.feature), None)
        m = C.member(v, v.chrom, v.pos, v.ref, v.alt, a) if a else None
        if m:
            ms.append(m)
    g = C.find_groups(ms)
    bp = R.bam_prefix(bam, prefix)
    t1 = time.time()

    def fetch(c, a, b):
        r = subprocess.run(["samtools", "faidx", fasta, f"{prefix}{c}:{a}-{b}"], capture_output=True, text=True, check=True)
        return "".join(r.stdout.split("\n")[1:])
    cache = {}

    def pair(a, b):
        k = tuple(sorted((a.v.key(), b.v.key())))
        if k not in cache:
            cache[k] = R.phase_pair(bam, bp, a.v, b.v)[0]
        return cache[k]
    n = collections.Counter()
    with open(out, "w") as o:
        o.write("kind\tgene\ttx\tmembers\tgts\tlow\tphase\tresult\thgvs_p\taa\n")
        for kind, grp in g:
            sets = C.cis_sets(grp, lambda m: m.v.zyg == "hom", pair)
            het = [m for m in grp if m.v.zyg != "hom"]
            ph = [pair(a, b) for i, a in enumerate(het) for b in het[i + 1:]]
            state = "known" if all(p in ("cis", "trans") for p in ph) else "unknown"
            n[kind, state] += 1
            low = "low" if any((m.v.qual or 0) < 30 or (m.v.dp or 0) < 10 for m in grp) else ""
            mem = lambda x: ",".join(m.v.key() for m in x)
            if not sets:
                o.write("\t".join((kind, grp[0].gene, grp[0].tx, mem(grp), ",".join(m.v.gt for m in grp), low,
                                   "trans" if state == "known" else "unknown", "", "", "")) + "\n")
            for x, _z in sets:
                r = C.combine(kind, x, fetch)
                n[kind, (r or {"result": "not rebuilt"})["result"]] += 1
                o.write("\t".join((kind, x[0].gene, x[0].tx, mem(x), ",".join(m.v.gt for m in x), low, "cis",
                                   r["result"] if r else "not rebuilt", r["hgvs_p"] if r else "", r["aa"] if r else "")) + "\n")
    print(name, len(vs), "variants;", {f"{a} {b}": c for (a, b), c in sorted(n.items())},
          f"; parse {t1 - t0:.1f} s, groups {time.time() - t1:.1f} s")


def score(tsv, truth, bed=None):
    inside = collections.defaultdict(list)
    for line in open(bed) if bed else ():
        t = line.split("\t")
        inside[t[0].replace("chr", "")].append((int(t[1]), int(t[2])))
    for x in inside.values():
        x.sort()

    def covered(c, a, b):
        if not bed:
            return True
        i = bisect.bisect_right(inside[c], (a, 1 << 40)) - 1
        return i >= 0 and inside[c][i][0] < a and b <= inside[c][i][1]
    gt, csq = {}, {}
    for line in open(truth):
        if line[0] == "#":
            continue
        t = line.rstrip("\n").split("\t")
        fmt = dict(zip(t[8].split(":"), t[9].split(":")))
        k = f"{t[0].replace('chr', '')}:{t[1]}:{t[3]}>{t[4]}"
        gt[k] = fmt["GT"], fmt.get("PS", ".")
        info = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
        csq[k] = [x.split("|") for x in info.get("BCSQ", "").split(",") if x]
    n = collections.Counter()
    bad = []
    three = dict(zip("Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr Ter".split(), "ACDEFGHIKLMNPQRSTVWY*"))
    with open(tsv) as f:
        f.readline()
        for line in f:
            kind, gene, tx, mem, gts, low, phase, result, hp, aa = line.rstrip("\n").split("\t")
            ks = mem.split(",")
            pos = [int(k.split(":")[1]) for k in ks]
            c = ks[0].split(":")[0]
            n[kind, "groups"] += 1
            if not covered(c, min(pos), max(pos) + 1):
                n[kind, "outside the benchmark regions"] += 1
                continue
            if any(k not in gt for k in ks):
                n[kind, "a member is not in the truth" + (" (low quality call)" if low else "")] += 1
                continue
            g = [gt[k] for k in ks]
            het = [x for x in g if len(set(re.split("[/|]", x[0]))) > 1]
            if len(het) > 1 and (any("|" not in x[0] for x in het) or len({x[1] for x in het}) > 1):
                n[kind, "truth not phased"] += 1
                continue
            haps = [set(i for i, a in enumerate(re.split("[/|]", x[0])) if a == "1") for x in g]
            cis = bool(set.intersection(*haps))
            if phase == "unknown":
                n[kind, "truth known, reads unclear"] += 1
                continue
            single = len(het) <= 1
            n[kind, "phase checked" if not single else "phase given by homozygotes"] += 1
            if (phase == "cis") != cis:
                n[kind, "PHASE WRONG"] += 1
                bad.append(("phase", phase, line.strip(), g))
                continue
            if phase != "cis":
                continue
            if result == "not rebuilt":
                n[kind, "not rebuilt"] += 1
                continue
            both = {"|".join(x) for k in ks for x in csq[k] if x[0][0] != "@" and len(x) > 6 and x[2].split(".")[0] == tx.split(".")[0]
                    and all(any(q.startswith(str(p)) for q in x[6].split("+")) for p in pos)}
            if not both:
                n[kind, "no joint csq entry"] += 1
                bad.append(("nocsq", result, hp, line.strip(), [csq[k][:2] for k in ks]))
                continue
            x = both.pop().split("|")
            n[kind, "compared with csq"] += 1
            n[kind, "result " + result] += 1
            if kind == "codon":
                m = re.match(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|=)", hp)
                want = re.match(r"(\d+)[A-Z*]+(?:>\d+([A-Z*]+))?$", x[5]) if ">" in x[5] else re.match(r"(\d+)([A-Z*]+)$", x[5])
                mine = m.group(2), three[m.group(1)] if m.group(3) == "=" else "*" if m.group(3) == "*" else three[m.group(3)]
                ok = (want.group(1), want.group(2)[0]) == mine  # csq numbers the new residue on the haplotype; compare the old
            else:
                ok = ("frameshift" in x[0] or "stop" in x[0]) == (result == "still truncated")
            n[kind, "same protein change" if ok else "OTHER PROTEIN CHANGE"] += 1
            if not ok:
                bad.append(("protein", result, hp, "|".join(x), mem))
    for k, v in sorted(n.items()):
        print(*k, v, sep="\t")
    for b in bad[:25]:
        print("  ", *b)


if __name__ == "__main__":
    {"groups": groups, "score": score}[sys.argv[1]](*sys.argv[2:])
