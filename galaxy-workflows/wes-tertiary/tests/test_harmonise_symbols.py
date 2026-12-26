#!/usr/bin/env python3
"""Tests of data/harmonise_symbols.py on a small synthetic gene list."""
import gzip
import os
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
import harmonise_symbols as hs  # noqa: E402

HGNC = [("status", "symbol", "prev_symbol", "alias_symbol", "ensembl_gene_id"),
        ("Approved", "DRC2", "CCDC65", "", "ENSG1"), ("Approved", "AARS1", "AARS", "CMT2N|SHARED", "ENSG2"),
        ("Approved", "XK", "NA|XKR1", "", "ENSG3"), ("Approved", "OTHER", "", "SHARED|AARS", "ENSG4"),
        ("Approved", "APOLTP", "", "", "ENSG5"), ("Approved", "GONE", "", "OLDGONE", ""), ("Entry Withdrawn", "DEAD", "", "DEADALIAS", "ENSG4")]


def setup():
    d = tempfile.mkdtemp()
    h, g, m = (os.path.join(d, x) for x in ("hgnc.txt", "genes.gtf.gz", "map.tsv"))
    open(h, "w").write("\n".join("\t".join(r) for r in HGNC) + "\n")
    with gzip.open(g, "wt") as f:
        for i, n in ((1, "CCDC65"), (2, "AARS1"), (3, "XK"), (4, "OTHER"), (5, None)):
            f.write(f'1\te\tgene\t1\t9\t.\t+\t.\tgene_id "ENSG{i}"; ' + (f'gene_name "{n}";' if n else "") + "\n")
    hs.main(["map", h, g, m])
    return d, m


def test_map():
    names = hs.read_map(setup()[1])
    assert names["DRC2"] == "CCDC65", "the annotation's name wins over the approved one"
    assert names["AARS"] == "AARS1", "a previous name goes before another gene's alias"
    assert names["XKR1"] == "XK" and "NA" not in names, "a missing-value mark is no gene name"
    assert names["APOLTP"] == "ENSG5", "a gene Ensembl does not name is called by its id"
    assert not {"SHARED", "OLDGONE", "DEADALIAS", "CCDC65", "AARS1"} & set(names)


def test_apply():
    d, m = setup()
    t = os.path.join(d, "t.tsv")
    link = os.path.join(d, "older_release.tsv")
    body = 'id\tgene_symbol\tdisease\n1\t"DRC2"\tDRC2-related disease\n2\tNA\tx\n3\tAARS1\ty\n4\tAARS\tz\n'
    open(t, "w", newline="").write(body)
    os.link(t, link)
    assert hs.apply(t, hs.read_map(m)) == {"DRC2": "CCDC65", "AARS": "AARS1"}
    assert open(t, newline="").read() == body.replace('"DRC2"', '"CCDC65"').replace("\tAARS\t", "\tAARS1\t")
    assert open(link, newline="").read() == body, "a hard-linked copy of an older release stays as it is"
    assert hs.apply(t, hs.read_map(m)) == {}


def test_one_row_per_gene_tables_keep_the_genes_own_row():
    d, m = setup()
    t = os.path.join(d, "c.tsv.gz")
    with gzip.open(t, "wt") as f:
        f.write("#gene\tpHaplo\tpTriplo\nAARS\t0.1\t0.1\nAARS1\t0.9\t0.9\nDRC2\t0.5\t0.5\n")
    assert hs.apply(t, hs.read_map(m)) == {"DRC2": "CCDC65"}
    assert "AARS\t0.1" in gzip.open(t, "rt").read()
