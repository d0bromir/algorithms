#!/usr/bin/env python3
"""Tests of the identity and contamination tool (tools/wes_identity) without samtools: simulated read counts."""
import importlib.util
import os
import random

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("wes_identity", os.path.join(HERE, "..", "tools", "wes_identity",
                                                                          "wes_identity.py"))
idt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(idt)


def person(rng, sites):
    return [sum(rng.random() < s[4] for _ in range(2)) for s in sites]


def reads(rng, sites, g1, g2=None, alpha=0.0, depth=60, error=0.002):
    """(site, ref reads, alt reads) of a sample g1 contaminated by alpha of a person g2, with sequencing errors."""
    out = []
    for s, a, b in zip(sites, g1, g2 or g1):
        q = (1 - alpha) * a / 2 + alpha * b / 2
        q = q * (1 - error) + (1 - q) * error
        alt = sum(rng.random() < q for _ in range(depth))
        out.append((s, depth - alt, alt))
    return out


def test_sites_file():
    sites = idt.load_sites()
    assert len(sites) == 5341 and all(0.2 <= s[4] <= 0.8 for s in sites)
    assert {s[0] for s in sites} == {str(i) for i in range(1, 23)}


def test_contamination_recovered():
    rng = random.Random(3)
    sites = idt.load_sites()[:1500]
    a, b = person(rng, sites), person(rng, sites)
    assert idt.contamination(reads(rng, sites, a), 15, 0.002)[0] <= 0.005
    for alpha in (0.02, 0.05, 0.10):
        est = idt.contamination(reads(rng, sites, a, b, alpha), 15, 0.002)[0]
        assert abs(est - alpha) < 0.006, (alpha, est)


def test_kinship():
    rng = random.Random(5)
    sites = idt.load_sites()[:3000]
    mom, dad, other = person(rng, sites), person(rng, sites), person(rng, sites)
    child = [(rng.random() < m / 2) + (rng.random() < d / 2) for m, d in zip(mom, dad)]
    fp = lambda g: {(s[0], s[1]): x for s, x in zip(sites, g)}
    phi, n = idt.kinship(fp(child), fp(mom))
    assert idt.relation(phi) == "first-degree relative" and n == 3000, phi
    assert idt.relation(idt.kinship(fp(mom), fp(mom))[0]).startswith("same person")
    assert idt.relation(idt.kinship(fp(mom), fp(other))[0]) == "unrelated"


def test_too_few_sites_no_estimate():
    # 0.1.1: a 6x exome gave "44 % contaminated" from 7 sites; below MIN_SITES nothing is estimated
    rng = random.Random(5)
    sites = idt.load_sites()
    a, b = person(rng, sites), person(rng, sites)
    few = reads(rng, sites[:idt.MIN_SITES - 1], a, b, alpha=0.1, depth=40)
    assert idt.estimate_contamination(few) is None
    many = reads(rng, sites[:idt.MIN_SITES + 200], a[:idt.MIN_SITES + 200], b, alpha=0.1, depth=40)
    assert 0.07 <= idt.estimate_contamination(many) <= 0.13
