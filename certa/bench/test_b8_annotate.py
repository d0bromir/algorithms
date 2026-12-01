#!/usr/bin/env python3
"""Unit tests for b8_annotate.py core logic (EM posterior, locus stats, phantom
detection) on synthetic data. Runnable: python3 test_b8_annotate.py
"""
import b8_annotate as ba


def test_em_copy_identity():
    # profiles: c0 = GRCh38 reference (empty), c1 = copy divergent at {100,200,300}
    profiles = [frozenset(), frozenset({100, 200, 300})]
    read_copy = frozenset({100, 200, 300})       # matches c1 exactly
    read_ref = frozenset()                        # matches reference
    read_phantom = frozenset({10, 20, 30, 40, 50, 60})  # many mismatches, no copy match
    mmsets = [read_copy, read_ref, read_phantom]
    assign = ba.em_locus(mmsets, profiles, 0.5, 0.5, 0.5, -2.0, 8)
    best = assign.argmax(axis=1)
    assert best[0] == 1, f"copy read should assign to c1, got {best[0]}"
    assert best[1] == 0, f"ref read should assign to c0, got {best[1]}"
    assert best[2] == 2, f"phantom read should assign to phantom (K=2), got {best[2]}"
    # posteriors are normalized
    assert abs(assign.sum(axis=1) - 1.0).max() < 1e-9
    # the copy read has low reference posterior
    assert assign[0, 0] < 0.5


def test_locus_stats():
    profiles = [frozenset(), frozenset({100, 200, 300})]
    reads = [(0, 0, frozenset({100, 200, 300})),
             (1, 0, frozenset()),
             (2, 0, frozenset({10, 20, 30, 40, 50, 60}))]
    mmsets = [mm for i, m, mm in reads]
    assign = ba.em_locus(mmsets, profiles, 0.5, 0.5, 0.5, -2.0, 8)
    st = ba.locus_stats(reads, assign)
    assert st["n_reads"] == 3
    assert st["n_missing"] == 2, st
    assert abs(st["missing_fraction"] - 2 / 3) < 1e-9
    assert 0.0 <= st["mean_missing_post"] <= 1.0


def test_detect_phantom():
    loc1 = ("1", 1000, 2000)
    loc2 = ("1", 5000, 6000)
    # loc1: 5 reads sharing 3 mismatches -> phantom; loc2: clean reads -> not
    loci = {
        loc1: [(i, 0, frozenset({1, 2, 3})) for i in range(5)],
        loc2: [(i, 0, frozenset()) for i in range(5)],
    }
    ph = ba.detect_phantom(loci, K=3, N=5, max_loci=300)
    assert ph == [loc1], ph
    # below N threshold -> not detected
    loci_small = {loc1: [(i, 0, frozenset({1, 2, 3})) for i in range(4)]}
    assert ba.detect_phantom(loci_small, 3, 5, 300) == []


if __name__ == "__main__":
    test_em_copy_identity()
    test_locus_stats()
    test_detect_phantom()
    print("b8_annotate: all tests passed")
