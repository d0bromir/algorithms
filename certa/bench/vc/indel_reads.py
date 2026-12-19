#!/usr/bin/env python3
"""indel_reads.py [--all] [--scan] [--reads OUT.tsv] SAMTOOLS REF SITES.tsv A=CRAM B=CRAM: at each indel
error site of run A that run B does not share (SITES.tsv from indel_sites.py, last column 0; --all: every
site), the reads one run aligns with an indel within 5 bp of the site, and what the other run did with
each of them:
  indel   an indel within 5 bp of the site too;
  clip    soft-clipped within 10 bp of the site, no such indel;
  plain   aligned over the site with neither (the indel's bases as mismatches, or an indel further away);
  away    not over the site: with --scan, a pass over the whole CRAM tells mapped elsewhere ('away:else'),
          unmapped ('away:unmapped') or no primary record ('away:none').
Per read also the indel's length and its distance to the nearer end of the read in the run that has it.
Prints one line per site, then totals; --reads writes one line per read."""
import re
import subprocess
import sys
from collections import Counter

args = sys.argv[1:]
opts = {"--all": False, "--scan": False}
reads_out = None
while args and args[0].startswith("--"):
    a = args.pop(0)
    if a == "--reads":
        reads_out = open(args.pop(0), "w")
    else:
        opts[a] = True
st, ref, sites_path = args[:3]
(na, cram_a), (nb, cram_b) = (x.split("=", 1) for x in args[3:5])
OP = re.compile(r"(\d+)([MIDNSHP=X])")


def view(cram, region=None, flags="0x904"):
    cmd = [st, "view", "-T", ref, "-F", flags, cram] + ([region] if region else [])
    return subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.splitlines()


def walk(cig, pos):
    """Indels as (type, length, ref position, query offset), soft clips as (length, ref boundary), read length."""
    ind, clips, r, q = [], [], pos, 0
    ops = OP.findall(cig)
    for k, (ln, op) in enumerate(ops):
        ln = int(ln)
        if op in "M=X":
            r += ln
            q += ln
        elif op in "DN":
            ind.append(("D", ln, r, q))
            r += ln
        elif op == "I":
            ind.append(("I", ln, r, q))
            q += ln
        elif op == "S":
            clips.append((ln, r))
            q += ln
    return ind, clips, q


def classify(rec, site):
    flag, pos, mq, cig = int(rec[1]), int(rec[3]), int(rec[4]), rec[5]
    ind, clips, L = walk(cig, pos)
    near = [x for x in ind if abs(x[2] - site) <= 5]
    if near:
        t, ln, _, q = near[0]
        d = min(q, L - q - (ln if t == "I" else 0))
        return "indel", t, ln, d, mq
    if any(abs(b - site) <= 10 for _, b in clips):
        return "clip", "", 0, -1, mq
    return "plain", "", 0, -1, mq


def key(rec):
    return rec[0], (int(rec[1]) >> 6) & 3


def region_reads(cram, chrom, pos, span):
    out = {}
    for line in view(cram, f"{chrom}:{max(1, pos - 20)}-{pos + span + 20}"):
        rec = line.split("\t", 11)
        ind, clips, _ = walk(rec[5], int(rec[3]))
        end = int(rec[3]) + sum(int(n) for n, op in OP.findall(rec[5]) if op in "MDN=X")
        lo = int(rec[3]) - (clips[0][0] if clips and clips[0][1] == int(rec[3]) else 0)
        hi = end + (clips[-1][0] if clips and clips[-1][1] == end else 0)
        if lo <= pos + 5 and hi >= pos - 5:  # over the site, soft clips included
            out[key(rec)] = rec
    return out


sites = []
for line in open(sites_path):
    c, p, kind, r, a, shared = line.rstrip("\n").split("\t")
    if opts["--all"] or shared == "0":
        sites.append((c, int(p), kind, r, a))
# merge sites within 10 bp of each other
merged = []
for s in sites:
    if merged and merged[-1][0] == s[0] and s[1] - merged[-1][1] <= 10:
        continue
    merged.append(s)

totals = {(x, y): Counter() for x in (na, nb) for y in (na, nb) if x != y}
away = {}  # (run, read key) -> list of (site, row index) to fill by --scan
rows = []
print(f"site\tkind\tref\talt\t{nb} with the indel: n, {na}: indel/clip/plain/away\t"
      f"{na} with the indel: n, {nb}: indel/clip/plain/away")
for c, p, kind, r, a in merged:
    span = max(len(r), max(len(x) for x in a.split(",")))
    recs = {na: region_reads(cram_a, c, p, span), nb: region_reads(cram_b, c, p, span)}
    cells = []
    for has, other in ((nb, na), (na, nb)):
        cnt = Counter()
        n = 0
        for k, rec in recs[has].items():
            h = classify(rec, p)
            if h[0] != "indel":
                continue
            n += 1
            o = recs[other].get(k)
            cls = classify(o, p)[0] if o is not None else "away"
            cnt[cls] += 1
            totals[(has, other)][cls] += 1
            row = [f"{c}:{p}", kind, has, k[0], str(k[1]), f"{h[1]}{h[2]}", str(h[3]), str(h[4]),
                   f"{rec[2]}:{rec[3]}", rec[5], cls, "", "", ""]
            if o is not None:
                row[11:14] = [f"{o[2]}:{o[3]}", o[5], o[4]]
            else:
                away.setdefault((other, k), []).append(len(rows))
            rows.append(row)
        cells.append(f"{n}: " + "/".join(str(cnt[x]) for x in ("indel", "clip", "plain", "away")))
    print(f"{c}:{p}\t{kind}\t{r[:10]}\t{a[:14]}\t" + "\t".join(cells))

if opts["--scan"] and away:
    for run, cram in ((na, cram_a), (nb, cram_b)):
        want = {k for (rn, k) in away if rn == run}
        if not want:
            continue
        found = {}
        names = {k[0] for k in want}
        with subprocess.Popen([st, "view", "-T", ref, "-F", "0x900", cram], stdout=subprocess.PIPE,
                              text=True) as pr:
            for line in pr.stdout:
                if line.split("\t", 1)[0] not in names:
                    continue
                rec = line.split("\t", 11)
                k = key(rec)
                if k in want:
                    found[k] = rec
        for k in want:
            o = found.get(k)
            cls = "away:none" if o is None else ("away:unmapped" if int(o[1]) & 4 else "away:else")
            for i in away[(run, k)]:
                rows[i][10] = cls
                if o is not None:
                    rows[i][11:14] = [f"{o[2]}:{o[3]}", o[5], o[4]]
    for t in totals.values():
        t.clear()
    for row in rows:
        has = row[2]
        other = na if has == nb else nb
        totals[(has, other)][row[10]] += 1

print()
for (has, other), cnt in totals.items():
    print(f"reads {has} aligns with the indel: {sum(cnt.values())}; {other}: " +
          ", ".join(f"{k} {v}" for k, v in sorted(cnt.items())))
if reads_out:
    reads_out.write("site\tkind\trun with the indel\tread\tmate\tindel\tdistance to read end\tMAPQ\tlocus\tCIGAR\t"
                    "other run\tits locus\tits CIGAR\tits MAPQ\n")
    for row in rows:
        reads_out.write("\t".join(row) + "\n")
