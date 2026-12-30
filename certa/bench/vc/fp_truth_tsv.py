#!/usr/bin/env python3
"""fp_truth_tsv.py truth.npz names_b.tsv > truth.tsv: truth_label.py's labels of the pairs b<i> as one line per
mate under the read's own name: qname, mate (1, 2), class (0 truth, 1 no linear truth, 2 excluded, 3 not
labelled), GRCh38 contig, 1-based leftmost base, strand (1 reverse), origin haplotype (0 maternal, 1 paternal,
2 both, -1 none), the label's source (1 the mate's edit certificate, 2 the pair's, 0 none)."""
import sys

import numpy as np

t = np.load(sys.argv[1])
ref = list(t["ref"])
names = {}
for line in open(sys.argv[2]):
    b, n = line.rstrip("\n").split("\t")
    names[int(b[1:])] = n
n = t["cls"].shape[0]
assert n == len(names), (n, len(names))
for i in range(n):
    for m in range(2):
        tc = int(t["tc"][i, m])
        print("\t".join([names[i], str(m + 1), str(int(t["cls"][i, m])), ref[tc] if tc >= 0 else "-",
                         str(int(t["tp"][i, m])), str(int(t["ts"][i, m])), str(int(t["hap"][i, m])),
                         str(int(t["src"][i, m]))]))
