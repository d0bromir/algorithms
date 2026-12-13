import gzip
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "tools", "wes_ancestry"))
import wes_ancestry as anc  # noqa: E402


def simulate(q, n_sites=3000, depth=20, seed=0):
    rng = np.random.default_rng(seed)
    f = np.clip(rng.beta(0.5, 0.5, (n_sites, len(anc.GROUPS))), anc.FLOOR, 1 - anc.FLOOR)
    h = f @ np.array(q)
    g = rng.binomial(2, h)
    dp = rng.poisson(depth, n_sites)
    alt = rng.binomial(dp, np.choose(g, [0.01, 0.5, 0.99]))
    return np.stack([dp - alt, alt], 1).astype(float), f


def test_single_group():
    q = [0, 0, 0, 0, 0, 0, 1, 0]
    n, f = simulate(q)
    est, _ = anc.fit(anc.likelihoods(n), f)
    assert est[anc.GROUPS.index("nfe")] > 0.95 and anc.assign(est) == "nfe"


def test_mixture_low_depth():
    q = [0.4, 0, 0, 0.2, 0, 0, 0.4, 0]
    n, f = simulate(q, depth=4, seed=1)
    est, _ = anc.fit(anc.likelihoods(n), f)
    assert abs(est[0] - 0.4) < 0.08 and anc.assign(est) == "admixed"


def test_likelihoods():
    gl = anc.likelihoods(np.array([[10.0, 0.0], [5.0, 5.0], [0.0, 10.0]]))
    assert list(gl.argmax(1)) == [0, 1, 2]


def test_load_sites_spacing(tmp_path):
    p = tmp_path / "s.tsv.gz"
    with gzip.open(p, "wt") as f:
        f.write("chrom\tpos\tref\talt\t" + "\t".join("af_" + g for g in anc.GROUPS) + "\tan_min\n")
        for pos in (100, 150, 400, 1000):
            f.write(f"1\t{pos}\tA\tG\t" + "\t".join(["0.5"] * 8) + "\t5000\n")
    sites, freq = anc.load_sites(str(p), spacing=300)
    assert [s[1] for s in sites] == [100, 400, 1000] and freq.shape == (3, 8)
    plain = tmp_path / "s.tsv"
    plain.write_text(gzip.open(p, "rt").read())
    assert anc.load_sites(str(plain), spacing=300)[0] == sites, "an uncompressed sites file (Galaxy upload) is read too"


def test_related_groups():
    """a southern European's shares spread over the four related groups; the same spread elsewhere stays admixed"""
    q = dict.fromkeys(anc.GROUPS, 0.0)
    assert anc.assign([{**q, "nfe": .43, "asj": .25, "mid": .21, "fin": .08, "sas": .03}[g] for g in anc.GROUPS]) == "nfe"
    assert anc.assign([{**q, "nfe": .35, "asj": .15, "mid": .15, "amr": .30, "afr": .05}[g] for g in anc.GROUPS]) == "admixed"
    assert anc.assign([{**q, "amr": .45, "afr": .30, "nfe": .25}[g] for g in anc.GROUPS]) == "admixed"
