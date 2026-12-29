"""Do common P/LP variants of recessive genes stay P/LP? (ROADMAP item 59; README section 7)

    python3 tests/common_recessive_eval.py OLD_ANNOTATED.vcf clinvar_new.vcf.gz REFERENCE_DIR

OLD_ANNOTATED: the older ClinVar's P/LP records with two stars or more, with gnomAD's fields (bcftools annotate), one
pseudo-sample. BS1 and BS2 come from the report's own acmg_evidence() without the exception. One look, nothing tuned."""
import collections, gzip, math, os, resource, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import wes_clinical_report as W

t0 = time.time()
old, new, R = sys.argv[1:4]
V = W.parse_vcf(old)[2]
gencc = W.load_gencc(R + "/gencc-submissions.tsv")
W.CURATED.update(W.load_gene_disease(R + "/gene_disease.tsv")[0])
W.VCEP.update(W.load_vcep_rules(R + "/vcep_rules.tsv")[0])
W.BS_EXCEPTION = False
E = W.load_erepo(R + "/erepo_variants.tsv")
want, now = {(v.chrom, str(v.pos), v.ref, v.alt) for v in V}, {}
with gzip.open(new, "rt", encoding="utf-8") as f:
    for line in f:
        t = line.split("\t", 8)
        if line[0] != "#" and (t[0], t[1], t[3], t[4]) in want:
            i = dict(x.split("=", 1) for x in t[7].strip().split(";") if "=" in x)
            now[t[0], t[1], t[3], t[4]] = i.get("CLNSIG", ""), i.get("CLNHGVS", "")


def state(s):
    s = s.lower()
    return ("not in ClinVar" if not s else "conflicting" if "conflicting" in s else "P/LP" if "pathogenic" in s else
            "B/LB" if "benign" in s else "uncertain/other")


def wilson(k, n, z=1.96):
    p, d = k / n, 1 + z * z / n
    return (p + z * z / (2 * n) - z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))) / d


groups, panel, codes_n, bad = collections.defaultdict(collections.Counter), collections.defaultdict(collections.Counter), collections.Counter(), []
for v in V:
    v.gene = ((v.info or {}).get("GENEINFO") or ":").split(":")[0]
    moi = W.gene_moi(gencc.get(v.gene, [])) | W.curated_moi(v.gene)
    if "AR" not in moi:
        continue
    k = (v.chrom, str(v.pos), v.ref, v.alt)
    c = [x for x in W.acmg_evidence(v, v.gene, moi, {}, False, float(os.environ.get("MAX_AF", 0.01))) if x.startswith(("BS1", "BS2"))]
    s, hg = now.get(k, ("", ""))
    g = "BS1 or BS2" if c else "neither"
    groups[g][state(s)] += 1
    if c:
        codes_n["+".join(c)] += 1
        if state(s) != "P/LP":
            bad.append((v.gene, *k, "+".join(c), s))
    for r in E.get(hg, ()):
        panel[g][r["assertion"]] += 1
for g in ("BS1 or BS2", "neither"):
    n, k = sum(groups[g].values()), groups[g]["P/LP"]
    print(f"{g}: {n} variants, still P/LP {k} = {100 * k / max(n, 1):.2f} % (lower limit {100 * wilson(k, n):.1f} %)", dict(groups[g]), "| panels:", dict(panel[g]))
print(dict(codes_n))
for x in bad[:25]:
    print("  ", *x)
n, k, b = sum(groups["BS1 or BS2"].values()), groups["BS1 or BS2"]["P/LP"], groups["BS1 or BS2"]["B/LB"]
print("rule: n >= 50", n >= 50, "| >= 95 %", k >= .95 * n, "| lower limit >= 90 %", wilson(k, n) >= .9, "| no B/LB", b == 0)
print(f"{time.time() - t0:.0f} s, {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6:.2f} GB")
