#!/usr/bin/env python3
"""Checks data/harmonise_symbols.py on the real tables (ROADMAP item 50, README section 7), conditions 1 and 2.

    symbols_check.py hgnc_complete_set.txt GTF gene_symbols.tsv OLD_DIR NEW_DIR TABLE [TABLE ...]
    symbols_check.py hgnc_complete_set.txt GTF gene_symbols.tsv --clinvar clinvar.vcf.gz

1. Correct: rows whose gene name changed and that carry an HGNC, NCBI or Ensembl gene number (not used for the renaming) must
   point to the gene they were renamed to. 2. Complete: genes that HGNC resolves by any name but that still miss their entry.
Also lists genes with rows under both names before. --clinvar: the same check of the renaming on ClinVar's GENEINFO
(symbol:NCBI number), which was not looked at when the renaming was written or corrected. Standard library only."""
import collections, csv, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "data"))
import harmonise_symbols as hs

IDS = ("gene_curie", "ncbi_gene_id", "hgnc_id", "gene_id", "ncbi_gene", "Gene ID")
hgnc, gtf, smap, old, new = sys.argv[1:6]
names, m = hs.annotation_names(gtf), hs.read_map(smap)
used = set(names.values())
by_id = {}
for r in csv.DictReader(open(hgnc, encoding="utf-8"), delimiter="\t"):
    if r["status"] == "Approved" and r["ensembl_gene_id"] in names:
        n = names[r["ensembl_gene_id"]]
        by_id[r["hgnc_id"]] = n
        by_id[r["ensembl_gene_id"]] = n
        if r["entrez_id"]:
            by_id[r["entrez_id"]] = n


if old == "--clinvar":
    seen = set()
    for line in hs.opener(new):
        k = re.search(r"GENEINFO=([^;\s]+)", line) if line[0] != "#" else None
        if k:
            seen.update(tuple(x.split(":")) for x in k.group(1).split("|") if x.count(":") == 1)
    c, unknown = collections.Counter(), []
    for s, i in seen:
        if s in m:
            if i not in by_id:
                unknown.append(f"{s} -> {m[s]} ({i})")
            c["no Ensembl gene for the number" if i not in by_id else "right" if by_id[i] == m[s] else f"wrong: {s} -> {m[s]}, number says {by_id[i]}"] += 1
    print(len(seen), "genes named in ClinVar; renamed:", dict(c), "\nnot checkable:", *sorted(unknown))
    sys.exit()


def rows(path):
    head = None
    for line in hs.opener(path):
        t = [x.strip('"') for x in line.rstrip("\r\n").split("\t")]
        if head is None:
            h = [x.lstrip("#") for x in t]
            g = next((c for c in hs.COLUMNS if c in h), None)
            if g and len(t) > 2:
                head = h
                gi, ii = h.index(g), next((h.index(c) for c in IDS if c in h), None)
            continue
        if len(t) >= len(head) - 5 and len(t) > gi:
            yield t[gi], (t[ii] if ii is not None and ii < len(t) else None)


for p in sys.argv[6:]:
    good, bad, noid, left, wrong_before = 0, collections.Counter(), 0, set(), 0
    before, after = collections.defaultdict(int), set()
    for (a, i), (b, _j) in zip(rows(os.path.join(old, p)), rows(os.path.join(new, p)), strict=True):
        before[a] += 1
        after.add(b)
        if a == b:
            continue
        want = by_id.get(i)
        if want is None:
            noid += 1
        elif want == b:
            good += 1
        else:
            bad[a, b, want] += 1
    left = {b for b in after if b not in used and b in m and m[b] not in after}
    both = sorted(a for a in before if m.get(a) in before)
    n = good + sum(bad.values())
    print(f"{p[:36]:37} renamed genes {sum(a in m for a in before):5} | rows with a gene number {n:6}: right {good} ({100 * good / n if n else 100:.2f} %), wrong {dict(bad) if len(bad) < 9 else len(bad)}; "
          f"without {noid} | still missing {len(left)} | under both names before {len(both)} {both[:14]}")
