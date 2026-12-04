import importlib.util
import json
import os
import random
import shutil
import subprocess
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOL = os.path.join(HERE, "..", "tools", "wes_pms2", "wes_pms2.py")
spec = importlib.util.spec_from_file_location("wes_pms2", TOOL)
pms2 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pms2)
BLOCK = pms2.load_block()
EXONS = pms2.load_exons()
TD = os.path.join(HERE, "..", "tools", "wes_pms2", "test-data")


def idx(pos):
    return pos - pms2.BLOCK_START


def test_data_files():
    assert len(BLOCK) == pms2.PMS2_LOCUS[1] - pms2.PMS2_LOCUS[0] + 1
    assert [e[0] for e in EXONS] == ["exon 15", "exon 14", "exon 13", "exon 12", "exon 11"]
    # exon 15 is the leftmost (PMS2 is on the minus strand); the stop codon TGA (TCA here) lies just outside the CDS
    assert BLOCK[idx(EXONS[0][1]) - 3:idx(EXONS[0][1])] == "TCA"
    psv = pms2.load_psv()
    tg = pms2.targets(EXONS)
    inside = [p for p in psv if pms2.in_targets(p[0], tg)]
    # exons 12-15 are nearly identical in PMS2CL; exon 11 differs at many places
    assert sum(1 for p in inside if p[0] < 5986000) == 2
    assert len(inside) == 28


def test_normalize_left_aligns():
    # find a homopolymer run of >= 3 in exon 11 and delete its last base: the deletion moves to the run's start
    s = idx(EXONS[-1][1])
    i = next(j for j in range(s, s + 800) if BLOCK[j] == BLOCK[j + 1] == BLOCK[j + 2] != BLOCK[j - 1])
    run_end = i
    while BLOCK[run_end + 1] == BLOCK[i]:
        run_end += 1
    p, r, a = pms2.normalize(BLOCK, run_end - 1, BLOCK[run_end - 1:run_end + 1], BLOCK[run_end - 1])
    assert p == i - 1 and r == BLOCK[i - 1:i + 1] and a == BLOCK[i - 1]
    p, r, a = pms2.normalize(BLOCK, run_end, BLOCK[run_end], BLOCK[run_end] + BLOCK[i])
    assert p == i - 1 and a == BLOCK[i - 1] + BLOCK[i]


def test_read_events_snv_and_deletion():
    s = idx(EXONS[0][1])
    seq = list(BLOCK[s:s + 60])
    seq[10] = "A" if seq[10] != "A" else "C"
    read = "".join(seq[:30]) + "".join(seq[32:60])            # 2-bp deletion after 30 bases
    (a, b), bases, ind = pms2.read_events(BLOCK, s, "30M2D28M", read, None, 0, len(BLOCK) - 1)
    assert (a, b) == (s, s + 59)
    assert bases[s + 10] == seq[10] and s + 30 not in bases
    assert len(ind) == 1 and len(ind[0][1]) == 3 and len(ind[0][2]) == 1


def m_with(alt_pos=None, alt="T", n=400, k=100, indel=None):
    pos = {}
    for name, s, e in pms2.targets(EXONS):
        for p in range(s, e + 1):
            pos[str(p)] = {"n": n, "ref": n, "alt": {}}
    if alt_pos:
        pos[str(alt_pos)] = {"n": n, "ref": n - k, "alt": {alt: k}}
    return {"pos": pos, "indel": indel or {}, "alt_origin": {}, "exons": {}, "norm": 50.0}


def test_variants_cut_min_alt_and_psv():
    p = EXONS[2][1] + 10                                       # exon 13
    alt = "A" if BLOCK[idx(p)] != "A" else "G"
    one = pms2.variants(m_with(p, alt, 400, 100), 0.12, 4, set())
    assert [c["key"] for c in one] == [f"{p}:{BLOCK[idx(p)]}:{alt}"] and one[0]["af"] == 0.25
    assert pms2.variants(m_with(p, alt, 400, 30), 0.12, 4, set()) == []     # 7.5 %: below the cut
    assert pms2.variants(m_with(p, alt, 20, 3), 0.12, 4, set()) == []       # 3 pairs: too few
    # a PMS2CL difference is PMS2CL's own sequence, never a variant
    q, r, a = next(x for x in sorted(pms2.load_psv()) if len(x[1]) == len(x[2]) == 1
                   and pms2.in_targets(x[0], pms2.targets(EXONS)))
    assert pms2.variants(m_with(q, a, 400, 200)) == []
    ind = {f"{p}:{BLOCK[idx(p)]}{BLOCK[idx(p) + 1]}:{BLOCK[idx(p)]}": 90}
    got = pms2.variants(m_with(indel=ind), 0.12, 4, set())
    assert len(got) == 1 and got[0]["af"] == 0.225


def measured(per_copy=10.0, lost=(), copies_lost=1, rng=None):
    """an exome's pairs per exon with `copies_lost` of 4 copies gone over the `lost` exons"""
    rng = rng or random.Random(1)
    lens = {n: e - s + 1 + 200 for n, s, e in EXONS}
    ex = {}
    for n, L in lens.items():
        c = 4 - (copies_lost if n in lost else 0)
        mean = per_copy * c * L / 100
        ex[n] = {"P": 0, "C": 0, "L": max(0, round(rng.gauss(mean, mean ** 0.5)))}
    return {"pos": {}, "indel": {}, "alt_origin": {}, "exons": ex, "norm": 50.0}


def test_exon_runs_against_kit():
    rng = random.Random(3)
    kit = pms2.reference_from([measured(rng=rng) for _ in range(30)])
    assert kit["n"] == 30 and "exon 15,exon 14" in kit["runs"]
    assert pms2.exon_calls(measured(rng=rng), kit, 3.3, 3.0) == []
    got = pms2.exon_calls(measured(lost=("exon 15", "exon 14", "exon 13"), rng=rng), kit, 3.3, 3.0)
    assert got and set(got[0]["exons"]) & {"exon 15", "exon 14", "exon 13"} and got[0]["copies"] < 3.3
    copies = pms2.exon_copies(measured(rng=rng), kit)
    assert all(3.3 < v < 4.7 for v in copies.values())


def test_kit_roundtrip_and_small_kit():
    rng = random.Random(5)
    kit = pms2.reference_from([measured(rng=rng) for _ in range(6)])
    kit["variants"] = {"5973418:C:G": 4}
    with tempfile.TemporaryDirectory() as d:
        p = os.path.join(d, "kit.tsv")
        pms2.write_kit(p, kit)
        back = pms2.load_kit(p)
    assert back["n"] == 6 and back["variants"] == {"5973418:C:G": 4}
    assert set(back["runs"]) == set(kit["runs"]) and abs(back["exons"]["exon 11"] - kit["exons"]["exon 11"]) < 1e-3
    assert "exon losses not called" in pms2.status([], [], False, 6)


def test_on_reads():
    """the shipped HG001 slice, if samtools and minimap2 are installed"""
    if not (shutil.which("samtools") and shutil.which("minimap2")):
        return
    with tempfile.TemporaryDirectory() as d:
        out = os.path.join(d, "s.json")
        bam = os.path.join(d, "s.bam")
        shutil.copy(os.path.join(TD, "pms2.bam"), bam)
        subprocess.run(["samtools", "index", bam], check=True)
        subprocess.run(["python3", TOOL, "--bam", bam, "--kit-reference",
                        os.path.join(TD, "pms2_kit.tsv"), "--tsv", os.path.join(d, "c.tsv"), "--json", out],
                       check=True, capture_output=True)
        s = json.load(open(out))
    keys = {c["key"]: c for c in s["variants"]}
    assert "5973418:C:G" in keys and keys["5973418:C:G"]["common_in_kit"]
    assert 0.15 < keys["5973418:C:G"]["af"] < 0.4
    assert not s["exon_losses"] and not s["exon_losses_called"] and s["calibrated"]
