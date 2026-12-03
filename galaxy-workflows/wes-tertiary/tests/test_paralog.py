import importlib.util
import os
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_paralog",
                                              os.path.join(HERE, "..", "tools", "wes_paralog", "wes_paralog.py"))
par = importlib.util.module_from_spec(spec)
spec.loader.exec_module(par)
SITES = par.load_sites()
NORM = {"CYP21A2": 50.0, "GBA1": 50.0}


def site(name):
    return next(s for s in SITES if name in s["name"])


def counts(healthy=2.0, pseudo=2.0, low=(), per_copy=25):
    """fragments of a person with the given healthy copies at every site; `low` = {site id: copies} are gene
    conversions (the copies lost from the gene's sequence carry the pseudogene's)"""
    out = {}
    for s in SITES:
        h = dict(low).get(s["id"], healthy)
        out[s["id"]] = {"gene": round(h * per_copy), "pseudo": round((pseudo + healthy - h) * per_copy), "other": 0}
    return {"counts": out, "norm": dict(NORM)}


def kit():
    return par.reference_from([counts()] * 25 + [counts(low={site("c.293-13C>G")["id"]: 1})] * 5)


def test_sites_table():
    names = " ".join(s["name"] for s in SITES if s["gene"] == "CYP21A2")
    for want in ("c.293-13C>G", "p.Ile173Asn", "p.Gln319Ter", "p.Val282Leu", "c.332_339del", "p.Arg357Trp"):
        assert want in names, want
    assert "p.Leu483Pro" in " ".join(s["name"] for s in SITES if s["gene"] == "GBA1"), "GBA1 L444P (L483P)"
    for s in SITES:
        assert s["gseq"] != s["pseq"] and s["gl"] < s["gr"] and s["pl"] < s["pr"]


def test_ref_to_query():
    # 5 matches, 2 deleted reference bases, 3 matches, 1 inserted base, 4 matches
    m = par.ref_to_query(100, "5M2D3M1I4M", [100, 104, 105, 106, 107, 109, 110])
    assert m == {100: 0, 104: 4, 107: 5, 109: 7, 110: 9}
    assert par.ref_to_query(100, "3S4M", [100, 103]) == {100: 3, 103: 6}


def test_reference_median_per_copy():
    k = kit()
    assert k["n"] == 30
    sid = site("p.Ile173Asn")["id"]
    assert abs(k["site"][sid] - 25 / 50.0) < 1e-9, "median of healthy fragments / control depth / 2"


def test_carrier_and_affected():
    k = kit()
    sid = site("p.Ile173Asn")["id"]
    r = par.estimate(counts(low={sid: 1}), k, cut=1.5)["CYP21A2"]
    assert [f["site"] for f in r["found"]] == [sid] and "one copy of c.518T>A (p.Ile173Asn) (carrier)" in r["status"]
    r = par.estimate(counts(low={sid: 0}), k)["CYP21A2"]
    assert r["found"][0]["copies_missing"] == 2 and r["status"].startswith("disease allele on both chromosomes")
    r = par.estimate(counts(), k)["CYP21A2"]
    assert not r["found"] and r["status"].startswith("no pseudogene-derived disease allele")
    # the default cut (1.1): one healthy copy is called, 1.2 is not
    assert par.estimate(counts(low={sid: 1}), k)["CYP21A2"]["found"]
    assert not par.estimate(counts(low={sid: 1.2}), k)["CYP21A2"]["found"]


def test_fusion_several_sites():
    k = kit()
    low = {site(n)["id"]: 1 for n in ("c.293-13C>G", "c.332_339del", "p.Ile173Asn")}
    r = par.estimate(counts(low=low), k, cut=1.5)["CYP21A2"]
    assert len(r["found"]) == 3 and "a fusion or conversion spanning them" in r["status"]


def test_gene_deletion_share_vs_depth():
    k = kit()
    one = counts(healthy=1.0)   # one healthy CYP21A2 copy at every site: a deletion of the gene on one chromosome
    assert par.estimate(one, k, cut=1.5, method="depth")["CYP21A2"]["found"], "depth sees the deletion"
    r = par.estimate(one, k, cut=1.5, method="share")["CYP21A2"]
    assert not r["found"] and "a deletion of the whole gene is not seen" in r["status"], "a share does not move"
    assert "not seen" not in par.estimate(counts(), k, method="combo")["CYP21A2"]["status"]


def test_min_fragments_and_no_kit():
    sid = site("p.Ile173Asn")["id"]
    few = counts(low={sid: 1}, per_copy=4)
    assert not par.estimate(few, kit(), cut=1.5, min_fragments=20)["CYP21A2"]["found"]
    # without a kit: the share at the site against the person's own median share
    r = par.estimate(counts(low={sid: 1}), None)["CYP21A2"]
    assert not r["calibrated"] and [f["site"] for f in r["found"]] == [sid]
    assert "a deletion of the whole gene is not seen" in par.estimate(counts(), None)["CYP21A2"]["status"]


def test_kit_skips_sites_without_values():
    """with a kit, a disease site the kit has no value for is not assessed (no fallback to the own share)"""
    k = kit()
    sid = site("p.Ile173Asn")["id"]
    del k["ratio"][sid]
    r = par.estimate(counts(low={sid: 0}), k)["CYP21A2"]
    assert sid not in [f["site"] for f in r["found"]]
    assert r["assessed"] == r["disease_sites"] - 1


def test_kit_roundtrip():
    d = tempfile.mkdtemp()
    k = kit()
    p = os.path.join(d, "kit.tsv")
    par.write_kit(p, k)
    back = par.load_kit(p)
    assert back["n"] == 30 and set(back["site"]) == set(k["site"]) and set(back["ratio"]) == set(k["ratio"])
    for key in ("site", "ratio"):
        for a, b in k[key].items():
            assert abs(back[key][a] - b) < 1e-5 * max(1, abs(b))


def test_count_sites_on_reads():
    """reads with the gene's and the pseudogene's sequence at one site, at either locus, one count per fragment"""
    s = site("p.Ile173Asn")
    d = tempfile.mkdtemp()
    # reference-free SAM: each read is 21 bases, anchored 10 bases either side of the site
    gl, gr, pl = s["gl"], s["gr"], s["pl"]
    flank_l, flank_r = "ACGTACGTAC"[:10], "GTCAGTCAGT"[:10]

    def read(name, flag, pos, middle, mate_pos=0):
        seq = flank_l[-(10 - 1):] + "A" + middle + "C" + flank_r[:9]
        # anchor bases are the 10th and the (10 + len(middle) + 1)th of the read: start 9 bases before the left anchor
        cig = f"{len(seq)}M" if len(middle) == len(s['gseq']) else None
        return f"{name}\t{flag}\t6\t{pos}\t0\t{cig}\t=\t{mate_pos or pos}\t0\t{seq}\t{'I' * len(seq)}"
    assert len(s["gseq"]) == len(s["pseq"]) == 1
    lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:6\tLN:171115067",
             read("g1", 99, gl - 9, s["gseq"], gl - 9), read("g1", 147, gl - 9, s["gseq"], gl - 9),  # one fragment
             read("g2", 0, gl - 9, s["gseq"]),
             read("p1", 0, gl - 9, s["pseq"]),        # converted copy read at the gene locus
             read("p2", 0, pl - 9, s["pseq"]),        # pseudogene read at its own locus
             read("d1", 1024, gl - 9, s["pseq"])]     # duplicate: not counted
    sam = os.path.join(d, "t.sam")
    bam = os.path.join(d, "t.bam")
    open(sam, "w").write("\n".join(sorted(lines[:2]) + sorted(lines[2:], key=lambda x: int(x.split("\t")[3])))
                         + "\n")
    subprocess.run(["samtools", "sort", "-o", bam, sam], check=True)
    subprocess.run(["samtools", "index", bam], check=True)
    c = par.count_sites(bam, None, [s], "")[s["id"]]
    assert c == {"gene": 2, "pseudo": 2, "other": 0}, c
