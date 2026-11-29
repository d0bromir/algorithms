#!/usr/bin/env python3
"""Literature tables for the report from the PubTator3 bulk files (NCBI, public domain; monthly).

pubtator_variants.tsv.gz: variant key -> number of articles and the 10 newest PMIDs. Keys: dbSNP rsIDs as tmVar3
normalised them (rs113488022), and gene:HGVS for the human variants tmVar3 left at the gene level
(BRAF:p.V600E, BRAF:c.1799T>A; one-letter amino acids, gene symbols from the NCBI gene IDs).
pubtator_genes.tsv.gz: gene symbol -> NCBI gene ID, number of articles that mention the gene (GNorm2), and its five
diseases most often related to it in the literature (BioREx gene-disease relations; MeSH ID, name, articles).

Inputs are the PubTator3 files mutation2pubtator3.gz, gene2pubtator3.gz, relation2pubtator3.gz and
disease2pubtator3.gz (local paths or https URLs, streamed), the gene ID -> symbol maps of MANE (#NCBI_GeneID,
symbol) and HPO phenotype_to_genes.txt (ncbi_gene_id, gene_symbol), and the MeSH names (NLM ASCII MeSH d*.bin and
c*.bin, public domain); a MeSH ID newer than those files is named by its most frequent PubTator3 mention.

    build_pubtator.py --mutation m.gz --gene g.gz --relation r.gz --disease d.gz --mane MANE.summary.txt.gz
        --hpo-genes phenotype_to_genes.txt --mesh d2025.bin --mesh c2025.bin --out DIR
"""
import argparse
import collections
import gzip
import io
import os
import re
import sys
import time
import urllib.request

TOP_PMIDS = 10
TOP_DISEASES = 5
# articles that mention more variants than this are catalogues (supplementary tables of sequencing studies,
# frequency or association screens): not counted for any variant; 500 drops the 70 largest, which made half of the
# well-reviewed benign ClinVar variants look published (tests/pubtator_eval.py, README section 7)
MAX_VARIANTS_PER_ARTICLE = 500


def stream(path):
    if path.startswith(("http://", "https://")):
        raw = urllib.request.urlopen(path, timeout=600)
        return io.TextIOWrapper(gzip.GzipFile(fileobj=raw), errors="replace")
    return gzip.open(path, "rt", errors="replace") if path.endswith(".gz") else open(path, errors="replace")


def gene_symbols(mane, hpo):
    out = {}
    if hpo:
        with stream(hpo) as f:
            f.readline()
            for line in f:
                t = line.rstrip("\n").split("\t")
                if len(t) > 3 and t[2].isdigit():
                    out.setdefault(t[2], t[3])
    if mane:
        with stream(mane) as f:
            head = f.readline().lstrip("#").rstrip("\n").split("\t")
            ix = {h: i for i, h in enumerate(head)}
            for line in f:
                t = line.rstrip("\n").split("\t")
                gid = t[ix["NCBI_GeneID"]].replace("GeneID:", "")
                if gid.isdigit():
                    out[gid] = t[ix["symbol"]]  # MANE (HGNC) symbols win
    return out


def newest(pmids):
    return sorted(pmids, key=int, reverse=True)[:TOP_PMIDS]


def drop_catalogues(keys, limit=MAX_VARIANTS_PER_ARTICLE):
    """Remove the PMIDs that mention more than limit distinct variant keys; returns (keys, catalogue PMIDs)."""
    per = collections.Counter(p for ps in keys.values() for p in ps)
    cat = {p for p, n in per.items() if n > limit}
    out = {k: ps - cat for k, ps in keys.items()}
    return {k: ps for k, ps in out.items() if ps}, cat


def variants(path, sym):
    keys = collections.defaultdict(set)
    n = 0
    with stream(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) < 3 or not t[0].isdigit():
                continue
            n += 1
            pmid, cid = t[0], t[2]
            if cid.startswith("rs"):
                keys[cid].add(pmid)
                continue
            kv = dict(x.split(":", 1) for x in cid.split(";") if ":" in x)
            hg, gene = kv.get("HGVS", ""), kv.get("CorrespondingGene", "")
            if not hg or not gene or kv.get("CorrespondingSpecies", "9606") != "9606":
                continue
            for g in gene.split(","):
                if g in sym:
                    keys[f"{sym[g]}:{hg}"].add(pmid)
    return keys, n


def genes(path):
    cnt = collections.Counter()
    with stream(path) as f:
        for line in f:
            t = line.split("\t", 4)
            if len(t) > 2 and t[1] == "Gene":
                for g in t[2].split(";"):
                    if g.isdigit():
                        cnt[g] += 1
    return cnt


def relations(path):
    """(gene ID, MeSH ID) -> articles, from gene-disease relations of any type."""
    rel = collections.defaultdict(set)
    with stream(path) as f:
        for line in f:
            t = line.rstrip("\n").split("\t")
            if len(t) < 4:
                continue
            a, b = t[2], t[3]
            if a.startswith("Disease|") and b.startswith("Gene|"):
                a, b = b, a
            if a.startswith("Gene|") and b.startswith("Disease|MESH:"):
                g = a[5:]
                if g.isdigit():
                    rel[(g, b[8:])].add(t[0])  # b[8:] = "MESH:D..."
    return rel


def disease_names(path, wanted):
    names = collections.defaultdict(collections.Counter)
    with stream(path) as f:
        for line in f:
            t = line.split("\t", 4)
            if len(t) > 3 and t[2] in wanted:
                names[t[2]][t[3].split("|")[0].strip().lower()] += 1
    return {k: c.most_common(1)[0][0] for k, c in names.items()}


def mesh_names(paths):
    """MeSH ID -> name from NLM's ASCII MeSH files (d*.bin descriptors: MH; c*.bin supplementary concepts: NM)."""
    out = {}
    for p in paths or ():
        name = None
        with (urllib.request.urlopen(p, timeout=600) if p.startswith("http") else open(p, "rb")) as raw:
            for b in raw:
                line = b.decode("utf-8", "replace").rstrip("\r\n")
                if line == "*NEWRECORD":
                    name = None
                elif line.startswith(("MH = ", "NM = ")):
                    name = line[5:]
                elif line.startswith("UI = ") and name:
                    out["MESH:" + line[5:]] = name
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("mutation", "gene", "relation", "disease"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--mesh", action="append", help="NLM ASCII MeSH file (d2025.bin, c2025.bin); repeatable")
    ap.add_argument("--mane")
    ap.add_argument("--hpo-genes")
    ap.add_argument("--out", required=True)
    ap.add_argument("--max-variants-per-article", type=int, default=MAX_VARIANTS_PER_ARTICLE)
    a = ap.parse_args(argv)
    t0 = time.time()
    sym = gene_symbols(a.mane, a.hpo_genes)
    print(f"{len(sym):,} NCBI gene IDs with a symbol", flush=True)
    keys, n = variants(a.mutation, sym)
    keys, cat = drop_catalogues(keys, a.max_variants_per_article)
    print(f"{len(cat):,} catalogue articles (> {a.max_variants_per_article} variants) not counted", flush=True)
    os.makedirs(a.out, exist_ok=True)
    with gzip.open(os.path.join(a.out, "pubtator_variants.tsv.gz"), "wt") as f:
        f.write("#key\tarticles\tnewest_pmids\n")
        for k in sorted(keys):
            f.write(f"{k}\t{len(keys[k])}\t{','.join(newest(keys[k]))}\n")
    print(f"variants: {n:,} mentions, {len(keys):,} keys ({sum(k.startswith('rs') for k in keys):,} rsIDs); "
          f"{time.time() - t0:.0f} s", flush=True)
    cnt = genes(a.gene)
    print(f"genes: {len(cnt):,} gene IDs; {time.time() - t0:.0f} s", flush=True)
    rel = relations(a.relation)
    top = collections.defaultdict(list)
    for (g, d), ps in rel.items():
        if g in sym:
            top[g].append((len(ps), d))
    for g in top:
        top[g] = sorted(top[g], reverse=True)[:TOP_DISEASES]
    print(f"relations: {len(rel):,} gene-disease pairs; {time.time() - t0:.0f} s", flush=True)
    wanted = {d for v in top.values() for _n, d in v}
    names = mesh_names(a.mesh)
    print(f"MeSH: {len(names):,} names", flush=True)
    missing = wanted - set(names)
    names.update(disease_names(a.disease, missing))  # IDs newer than the MeSH files: the most frequent mention
    with gzip.open(os.path.join(a.out, "pubtator_genes.tsv.gz"), "wt") as f:
        f.write("#symbol\tncbi_gene\tarticles\ttop_diseases (MeSH|name|articles)\n")
        for g, s in sorted(sym.items(), key=lambda x: x[1]):
            if cnt.get(g) or top.get(g):
                ds = ";".join(f"{d}|{names.get(d, '')}|{k}" for k, d in top.get(g, []))
                f.write(f"{s}\t{g}\t{cnt.get(g, 0)}\t{ds}\n")
    print(f"done in {time.time() - t0:.0f} s; {len(names):,} disease names", flush=True)


if __name__ == "__main__":
    sys.exit(main())
