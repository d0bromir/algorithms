#!/usr/bin/env python3
"""ROADMAP item 57: two runs of the same exomes by run_fastq.py, before and after a change that must not alter any result.

    index_eval.py BEFORE_WORK AFTER_WORK --samtools samtools [--threads 4]    (Galaxy key in ~/.galaxy_admin_key)

BEFORE_WORK and AFTER_WORK are run_fastq.py's --work directories (state.json, <sample>.steps.tsv, results/). For each sample
the alignment records of the final BAM (every field, in order), the records of the raw calls and the rows of the findings
table are compared, and the seconds of the slowest steps are listed side by side."""
import argparse
import collections
import concurrent.futures
import hashlib
import json
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))


def digest(lines):
    """(number of lines, hash of them in order)"""
    h, n = hashlib.sha256(), 0
    for x in lines:
        h.update(x)
        n += 1
    return n, h.hexdigest()


def bam_digest(samtools, path, threads=4):
    p = subprocess.Popen([samtools, "view", "-@", str(threads), path], stdout=subprocess.PIPE, bufsize=1 << 22)
    out = digest(p.stdout)
    if p.wait():
        raise SystemExit(f"samtools failed on {path}")
    return out


def vcf_records(path):
    with open(path, "rb") as f:
        return [x for x in f if not x.startswith(b"#")]


def rows_differing(a, b):
    """rows (with their count) only in a, only in b"""
    a, b = collections.Counter(a), collections.Counter(b)
    return sorted((a - b).elements()), sorted((b - a).elements())


def steps(path):
    """step label -> seconds of its longest job; states of all jobs"""
    t, states = {}, []
    with open(path) as f:
        next(f)
        for line in f:
            x = line.rstrip("\n").split("\t")
            states.append(x[1])
            t[x[0]] = max(t.get(x[0], 0), int(float(x[2] or 0)))
    return t, states


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("before")
    ap.add_argument("after")
    ap.add_argument("--samtools", default="samtools")
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--galaxy", default="http://localhost")
    a = ap.parse_args(argv)
    import run_fastq as rf
    from bioblend.galaxy import GalaxyInstance
    gi = GalaxyInstance(a.galaxy, key=open(os.path.expanduser("~/.galaxy_admin_key")).read().strip())
    files = {}
    for w in (a.before, a.after):
        for s in json.load(open(os.path.join(w, "state.json")))["samples"].values():
            for label, j in rf.step_jobs(gi, s["invocation"]):
                if label in ("mark_duplicates", "variant_calling"):
                    o = gi.jobs.show_job(j["id"])["outputs"]
                    d = o["outFile" if label == "mark_duplicates" else "output_vcf"]["id"]
                    files[w, s["name"], label] = gi.datasets.show_dataset(d)["file_name"]
    names = sorted({n for _, n, _ in files})
    with concurrent.futures.ThreadPoolExecutor(6) as ex:
        bams = {(w, n): ex.submit(bam_digest, a.samtools, files[w, n, "mark_duplicates"], a.threads)
                for w in (a.before, a.after) for n in names}
        bams = {k: v.result() for k, v in bams.items()}
    ok = True
    for n in names:
        x, y = bams[a.before, n], bams[a.after, n]
        ok &= x == y
        print(n, "alignment records", x[0], y[0], "the same" if x == y else "DIFFERENT")
        x, y = (vcf_records(files[w, n, "variant_calling"]) for w in (a.before, a.after))
        ok &= x == y
        print(n, "raw calls", len(x), len(y), "the same" if x == y else f"DIFFERENT {[len(z) for z in rows_differing(x, y)]}")
        x, y = (open(os.path.join(w, "results", f"{n}.tsv")).read().splitlines() for w in (a.before, a.after))
        gone, new = rows_differing(x, y)
        ok &= not gone and not new
        print(n, "findings", len(x), len(y), f"only before {len(gone)}, only after {len(new)}")
        for mark, rows in (("-", gone), ("+", new)):
            for r in rows[:15]:
                print("   ", mark, r[:400])
        (t, s), (u, v) = (steps(os.path.join(w, f"{n}.steps.tsv")) for w in (a.before, a.after))
        ok &= set(v) == {"ok"}
        print(n, "jobs", dict(collections.Counter(s)), dict(collections.Counter(v)), "seconds before / after:",
              "; ".join(f"{k} {t[k]} / {u.get(k)}" for k in sorted(t, key=t.get, reverse=True)[:6]))
    print("identical" if ok else "NOT identical: trace every difference")


if __name__ == "__main__":
    main()
