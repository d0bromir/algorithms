"""What ClinVar conflicts that lean pathogenic became later (ROADMAP item 48; README section 7): the rule fixed beforehand.

    python3 tests/conflict_eval.py tune    clinvar_20230107.vcf.gz clinvar_20250106.vcf.gz
    python3 tests/conflict_eval.py holdout clinvar_20250106.vcf.gz clinvar_20261122.vcf.gz CANDIDATE
    python3 tests/conflict_eval.py couple  clinvar_20250106.vcf.gz clinvar_20261122.vcf.gz A carrier_genes.tsv   (item 49)

ClinVar's weekly VCFs: https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/. Tuning uses the odd chromosomes
and X, the held-out half the even ones; "couple" the odd ones and X in the recessive and X-linked genes of the table. The counts and candidates are the report's own code. Standard library only."""
import collections, gzip, math, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import wes_clinical_report as R


def wilson(k, n, z=1.96):
    if not n:
        return 0.0, 1.0
    p, d = k / n, 1 + z * z / n
    m, h = p + z * z / (2 * n), z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (m - h) / d, (m + h) / d


def read(path, half):
    out = {}
    for l in gzip.open(path, "rt", encoding="utf-8"):
        if l[0] == "#":
            continue
        t = l.rstrip("\n").split("\t")
        if not (t[0] == "X" or t[0].isdigit()) or (t[0] != "X" and int(t[0]) % 2 == 0) != (half == "holdout"):
            continue
        i = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
        if GENES is not None and not any(g.split(":")[0] in GENES for g in i.get("GENEINFO", "").split("|")):
            continue
        out[t[0], t[1], t[3], t[4]] = (i.get("CLNSIG", ""), i.get("CLNSIGCONF", ""))
    return out


def state(sig):
    """The later class; low penetrance and risk terms are no plain P/LP."""
    s = sig.lower().split("|")[0]
    if "conflicting" in s:
        return "still conflicting"
    if s in ("pathogenic", "likely_pathogenic", "pathogenic/likely_pathogenic"):
        return "P/LP"
    if s in ("benign", "likely_benign", "benign/likely_benign"):
        return "LB/B"
    return "VUS" if s == "uncertain_significance" else "other or withdrawn"


GENES = None
if sys.argv[1] == "couple":
    GENES = {t[0] for t in (l.split("\t") for l in open(sys.argv[5], encoding="utf-8")) if {"AR", "XL"} & set(t[1].split(","))}
half, then, now = sys.argv[1], read(sys.argv[2], sys.argv[1]), read(sys.argv[3], sys.argv[1])
conf = {k: c for k, (s, c) in then.items() if s.lower().startswith("conflicting") and c}
later = {k: state(now[k][0]) if k in now else "other or withdrawn" for k in conf}
became = sum(x == "P/LP" for x in later.values())
print(f"{half}: {len(conf)} conflicting; later {dict(collections.Counter(later.values()))}")
for name in ([sys.argv[4]] if half != "tune" else sorted(R.CONFLICT_RULES)):
    c = collections.Counter(later[k] for k in conf if R.leans_pathogenic(conf[k], name))
    n = c["P/LP"] + c["VUS"] + c["LB/B"]
    lo, hi = wilson(c["P/LP"], n)
    print(f"  {name}: flagged {sum(c.values())}, resolved {n}: P/LP {c['P/LP']} ({100 * c['P/LP'] / max(n, 1):.1f} %, "
          f"{100 * lo:.1f}-{100 * hi:.1f}), VUS {c['VUS']}, LB/B {c['LB/B']} ({100 * c['LB/B'] / max(n, 1):.2f} %); "
          f"{100 * c['P/LP'] / max(became, 1):.1f} % of the {became} that became P/LP; {dict(c)}")
    if half == "couple":
        ok = [n >= 50, lo >= .9, c["LB/B"] <= .01 * n]
        print("  rule: >= 50 resolved, P/LP lower limit >= 90 %, LB/B <= 1 %:", ok, "PASS" if all(ok) else "FAIL")
    if half == "holdout":
        ok = [n >= 50, lo >= .9, c["LB/B"] <= .01 * n, c["P/LP"] >= .25 * became]
        print("  rule: >= 50 resolved, P/LP lower limit >= 90 %, LB/B <= 1 %, >= 25 % of those that became P/LP:", ok, "PASS" if all(ok) else "FAIL")
