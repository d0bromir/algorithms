#!/usr/bin/env python3
"""One name per gene: writes the annotation's gene names (Ensembl, as SnpEff uses them) into the reference tables.

    harmonise_symbols.py map hgnc_complete_set.txt Homo_sapiens.GRCh38.115.gtf.gz gene_symbols.tsv
    harmonise_symbols.py apply gene_symbols.tsv TABLE [TABLE ...]

GenCC, HPO, ClinGen, PanelApp, gnomAD and the other tables name genes as HGNC did on their own date. Where that differs from the
annotation, a report finds nothing for the gene (CCDC65 in the annotation, DRC2 in GenCC). 'map' lists every other name of a gene and
the annotation's name: HGNC's approved name, else a previous name of one gene only, else an alias of one gene only (that is
nobody's approved or previous name), joined by HGNC's Ensembl gene id. A name the annotation itself uses is never renamed.
'apply' rewrites the gene column of each table (found by its header; .gz or plain) through a new file, so hard-linked copies of
an older release stay as they are; a table that needs nothing is not touched. Running it twice changes nothing. In tables with
one row per gene (gnomAD constraint, dosage scores, expression) a gene that has a row under the annotation's name keeps that one.

HGNC: https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt (CC0). Standard library only."""
import collections
import csv
import gzip
import os
import re
import sys

MISSING = {"NA", "N/A", "None", "none", ".", "-", ""}  # missing-value marks, although "NA" once named XK
# tables with one row per gene: a row that is already under the annotation's name stays the gene's only one
ONE_ROW = ("pHaplo", "Haploinsufficiency Score", "lof.oe_ci.upper", "brain")
COLUMNS = ("gene_symbol", "gene", "symbol", "Gene Symbol")


def opener(path, mode="rt"):
    kw = {"encoding": "utf-8", "errors": "surrogateescape", "newline": ""}
    if not path.endswith(".gz"):
        return open(path, mode, **kw)
    if "w" in mode:  # no timestamp: the same content gives the same file
        import io
        return io.TextIOWrapper(gzip.GzipFile(path[:-3], "wb", 6, open(path, "wb"), 0), encoding="utf-8", errors="surrogateescape", newline="")
    return gzip.open(path, mode, **kw)


def annotation_names(gtf):
    """Ensembl gene id -> gene name (the id itself where Ensembl gives none, as SnpEff does)"""
    out = {}
    with opener(gtf) as f:
        for line in f:
            t = line.split("\t", 8)
            if len(t) == 9 and t[2] == "gene":
                g = re.search(r'gene_id "([^"]+)"', t[8]).group(1).split(".")[0]
                n = re.search(r'gene_name "([^"]+)"', t[8])
                out[g] = n.group(1) if n else g
    return out


def build_map(hgnc, names):
    """{other name: (the annotation's name, how it was found)}"""
    used = set(names.values())
    kinds = {k: collections.defaultdict(set) for k in ("approved", "previous", "alias")}
    with open(hgnc, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["status"] != "Approved":
                continue
            target = names.get(r["ensembl_gene_id"])  # None: not in the annotation, but its names still count as taken
            kinds["approved"][r["symbol"]].add(target or r["symbol"] + "?")
            for k, c in (("previous", "prev_symbol"), ("alias", "alias_symbol")):
                for s in filter(None, r[c].strip('"').split("|")):
                    kinds[k][s].add(target or r["symbol"] + "?")
    out = {}
    for k in ("approved", "previous", "alias"):
        for s, targets in kinds[k].items():
            if s in used or s in MISSING or any(s in kinds[j] for j in list(kinds)[:list(kinds).index(k)]) or len(targets) > 1:
                continue
            t = next(iter(targets))
            if not t.endswith("?"):
                out[s] = (t, k)
    return out


def read_map(path):
    with open(path, encoding="utf-8") as f:
        return {r["name"]: r["annotation_name"] for r in csv.DictReader(f, delimiter="\t")}


def apply(path, names):
    """rewrite one table; returns {old name: new name} of the renamed genes"""
    done, ix, width, own = {}, None, 0, set()
    with opener(path) as f:
        for line in f:
            t = [x.lstrip("#").strip('"') for x in line.rstrip("\r\n").split("\t")]
            if ix is None:
                c = next((c for c in COLUMNS if c in t), None)
                if c and len(t) > 2:
                    if not any(x in t for x in ONE_ROW):
                        break
                    ix = t.index(c)
            elif len(t) > ix:
                own.add(t[ix])
    ix = None
    tmp = path[:-3] + ".harmonised.gz" if path.endswith(".gz") else path + ".harmonised"
    with opener(path) as f, opener(tmp, "wt") as o:
        for line in f:
            body = line.rstrip("\r\n")
            t = body.split("\t")
            if ix is None:
                head = [x.lstrip("#").strip('"') for x in t]
                c = next((c for c in COLUMNS if c in head), None)
                if c and len(t) > 2:
                    ix, width = head.index(c), len(t)
            elif len(t) > ix and len(t) >= width - 5:
                old = t[ix].strip('"')
                if old in names and names[old] not in own:
                    done[old] = names[old]
                    t[ix] = t[ix].replace(old, names[old])
                    line = "\t".join(t) + line[len(body):]
            o.write(line)
    if ix is None:
        os.remove(tmp)
        raise SystemExit(f"{path}: no gene column ({', '.join(COLUMNS)})")
    if done:
        os.replace(tmp, path)
    else:
        os.remove(tmp)
    return done


def main(argv):
    if len(argv) == 4 and argv[0] == "map":
        m = build_map(argv[1], annotation_names(argv[2]))
        with open(argv[3], "w", encoding="utf-8", newline="\n") as f:
            f.write("name\tannotation_name\tkind\n")
            for s in sorted(m):
                f.write(f"{s}\t{m[s][0]}\t{m[s][1]}\n")
        print(f"{argv[3]}: {len(m)} other names", dict(collections.Counter(k for _t, k in m.values())))
    elif len(argv) > 2 and argv[0] == "apply":
        names = read_map(argv[1])
        for p in argv[2:]:
            d = apply(p, names)
            print(f"  {os.path.basename(p)}: {len(d)} genes renamed" + (f" ({', '.join(f'{a} -> {b}' for a, b in sorted(d.items())[:4])} ...)" if d else ""))
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
