#!/usr/bin/env python3
"""Checks reanalyse.py on exomes refreshed to an old ClinVar (A), then the current one (B), then again (C).

    reanalyse_eval.py A_DIR B_DIR C_DIR CLINVAR_NOW.vcf.gz BCFTOOLS [--galaxy URL]

Independent of the tool's own code. Per exome, against the five conditions of ROADMAP item 60:
  1 vcf      the refreshed VCF equals the original one with its ClinVar fields taken off and added from the release by
             two separate bcftools calls (the workflow's command on a file that never had them); other content unchanged
  2 changes  listed changes = findings whose categories, ClinVar class or ACMG class differ between the reports A and B
  3 again    changes listed by C (same release): 0
  4 inputs   the sample's own inputs of B are those of the original report
  5 summary  every changed result (tier 3) is named in the plain-language summary
"""
import argparse
import collections
import concurrent.futures
import csv
import json
import os
import re
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, ".."))
from reanalysis_eval import LOW, clnsig, key  # noqa: E402

NOT_COMPARED = LOW | {"ranked_gene"}


def by_gene(k):
    """a change row does not keep the category of a gene-level finding: those are compared by gene"""
    return ("gene", k[2]) if k[0] == "gene" else k


def rows(path):
    with open(path) as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if r["category"] != "report_meta"]


def findings(path):
    cats, acmg = collections.defaultdict(set), {}
    for r in rows(path):
        if r["category"] not in NOT_COMPARED and not r["category"].startswith("change_"):
            cats[key(r)].add(r["category"])
            acmg[key(r)] = r["acmg_class"]
    return cats, acmg


def content(vcf, columns, drop):
    """multiset of records; INFO order and the number format of QUAL do not count"""
    out = collections.Counter()
    for line in open(vcf):
        if line[0] != "#":
            t = line.rstrip("\n").split("\t")
            t[5] = t[5] if t[5] == "." else str(float(t[5]))
            t[7] = ";".join(sorted(x for x in t[7].split(";") if not (drop and x.split("=")[0] in columns)))
            out["\t".join(t)] += 1
    return out


def check(job):
    name, a, b, c, orig, now, bcftools, columns, inputs = job
    ca, aa = findings(f"{a}/{name}.tsv")
    cb, ab = findings(f"{b}/{name}.tsv")
    keys = set(ca) | set(cb)
    va, vb = (json.load(open(f"{d}/reanalyse.json"))[name]["vcf_path"] for d in (a, b))
    sa, sb = clnsig(va, keys), clnsig(vb, keys)
    exp = {k for k in keys if ca.get(k, set()) != cb.get(k, set())
           or (k in ca and k in cb and aa[k] != ab[k])
           or (k[0] == "var" and sa.get(k[1:], "") != sb.get(k[1:], ""))}
    exp = {by_gene(k) for k in exp}
    diff = [r for r in rows(f"{b}/{name}.tsv") if r["category"].startswith("change_")]
    got = {by_gene(key(r)) for r in diff}
    bad = 0
    for r in diff:
        m = re.findall(r"ClinVar ([^;()]+?) \(was ([^;()]+?)\)", r["note"])
        if m and key(r)[0] == "var":
            x, y = (z.replace("not listed", "").replace(" ", "_") for z in m[-1])
            bad += (x, y) != (sb.get(key(r)[1:], ""), sa.get(key(r)[1:], ""))
    cols = columns.split(",")
    rm = ",".join("INFO/" + x for x in cols)
    with tempfile.TemporaryDirectory(dir=b) as d:
        subprocess.run(f"{bcftools} annotate -x {rm} -Oz -o {d}/x.vcf.gz {orig} && {bcftools} index {d}/x.vcf.gz && "
                       f"{bcftools} annotate -a {now} -c {columns} -o {d}/y.vcf {d}/x.vcf.gz", shell=True, check=True,
                       stderr=subprocess.DEVNULL)
        fresh = content(f"{d}/y.vcf", cols, False)
    new = content(vb, cols, False)
    rest = content(orig, cols, True) == content(vb, cols, True)
    txt = re.sub(r"\s+", "", open(f"{b}/{name}.txt").read())
    t3 = [r for r in diff if r["note"].startswith("tier 3")]
    unnamed = [r["gene"] for r in t3 if re.sub(r"\s+", "", r["hgvs_p"] or r["hgvs_c"] or r["gene"]) not in
               txt[txt.find("WHATCHANGED"):].split("WHATTHIS")[0]]
    again = sum(r["category"].startswith("change_") for r in rows(f"{c}/{name}.tsv"))
    show = [(k, sorted(ca.get(k, [])), sorted(cb.get(k, [])), aa.get(k), ab.get(k)) for k in
            sorted(exp - got, key=str)[:3] + sorted(got - exp, key=str)[:3]]
    n3 = collections.Counter(r["category"][7:] for r in t3)
    return [name, sum(new.values()), sum(((fresh - new) + (new - fresh)).values()), "same" if rest else "DIFFERS",
            len(exp), len(exp & got), len(exp - got), len(got - exp), bad, again, inputs, len(t3), len(unnamed),
            f"{n3['new']}/{n3['changed']}/{n3['removed']}",
            sum(r["note"].startswith("tier 2") for r in diff)], show


def main():
    ap = argparse.ArgumentParser()
    for x in ("a", "b", "c", "clinvar", "bcftools"):
        ap.add_argument(x)
    ap.add_argument("--galaxy", default="http://localhost")
    o = ap.parse_args()
    from bioblend.galaxy import GalaxyInstance
    import reanalyse as ra
    gi = GalaxyInstance(o.galaxy, key="".join(open(os.path.expanduser("~/.galaxy_admin_key")).read().split()))
    roles, (_, columns) = ra.workflow_knowledge()
    jobs = []
    for d in (o.a, o.b):
        st = json.load(open(f"{d}/reanalyse.json"))
        for s in st.values():
            s["vcf_path"] = gi.datasets.show_dataset(s["vcf"])["file_name"]
        json.dump(st, open(f"{d}/reanalyse.json", "w"), indent=1)
    sa, sb = (json.load(open(f"{d}/reanalyse.json")) for d in (o.a, o.b))
    for n in sb:
        first, last = (({k: v["id"] for k, v in gi.jobs.show_job(j, full_details=True)["inputs"].items()})
                       for j in (sa[n]["previous"], sb[n]["done"][0]))
        own = {k for k in set(first) | set(last) if k not in roles and k not in ("vcf", "previous_tsv")}
        same = all(first.get(k) == last.get(k) for k in own)
        orig = gi.datasets.show_dataset(first["vcf"])["file_name"]
        jobs.append((n, o.a, o.b, o.c, orig, o.clinvar, o.bcftools, columns, f"{len(own)} same" if same else "DIFFER"))
    print("sample records vcf_diff other_content expected found missed extra wrong_reason again own_inputs results unnamed "
          "new/changed/gone to_review".replace(" ", "\t"))
    with concurrent.futures.ProcessPoolExecutor(5) as ex:
        for r, show in ex.map(check, jobs):
            print(*r, sep="\t")
            for x in show:
                print("   not agreeing:", x)


if __name__ == "__main__":
    main()
