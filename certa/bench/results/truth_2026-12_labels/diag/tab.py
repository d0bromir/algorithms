import collections, sys
# tab.py PREFIX: S - XS of PR pairs (PREFIX.mates, PREFIX.bases from pr_left.sh),
# against whether a mate's first base repeats the base before it.
pre = sys.argv[1]
bases = {}
for line in open(pre + ".bases"):
    r, s = line.split()
    bases[r] = s.upper()
pairs = collections.defaultdict(dict)
for line in open(pre + ".mates"):
    q, m, ch, pos, mq, a, x, cig = line.rstrip("\n").split("\t")
    pairs[q][m] = (ch, int(pos), int(mq), int(a), int(x), cig)
tab = collections.defaultdict(lambda: [0, 0])
for q, d in pairs.items():
    if len(d) != 2: continue
    (c1, p1, q1, a1, x1, g1), (c2, p2, q2, a2, x2, g2) = d["1"], d["2"]
    if x1 != x2: continue
    k = a1 + a2 - x1
    h = 0
    for c, p in ((c1, p1), (c2, p2)):
        s = bases.get(f"{c}:{p-1}-{p}")
        if s and len(s) == 2 and s[0] == s[1]: h += 1
    tab[k][0] += 1; tab[k][1] += h >= 1
n = sum(t[0] for t in tab.values())
print(f"{pre}: {n} PR pairs")
print("S-XS     pairs  >=1 mate after a repeated base")
for k in sorted(tab):
    t = tab[k]
    print(f"{k:4d} {t[0]:9d} {t[1]:9d} ({100*t[1]/t[0]:5.1f} %)")
