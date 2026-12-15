#!/usr/bin/env python3
"""Variants that must be read together: changes of one codon on the same chromosome copy, and small indels that restore
the reading frame. SnpEff annotates every variant alone, so both cases get a wrong protein change.

The coding sequence around the variants is rebuilt from the reference and each variant's own SnpEff annotation (CDS
position, strand from the c. name); it is used only when translating each variant alone gives SnpEff's own amino acids (so a
codon split by an intron, or a wrong transcript model, is left out, not guessed).

    groups = find_groups(members)                      # candidates: same transcript, same codon / frame-restoring pair
    r = combine(group, fetch)                          # fetch(chrom, start, end) -> reference bases, 1-based inclusive
"""
import collections
import re

CODONS = {a + b + c: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"[16 * i + 4 * j + k]
          for i, a in enumerate("TCAG") for j, b in enumerate("TCAG") for k, c in enumerate("TCAG")}
THREE = dict(zip("ACDEFGHIKLMNPQRSTVWY*", "Ala Cys Asp Glu Phe Gly His Ile Lys Leu Met Asn Pro Gln Arg Ser Thr Val Trp Tyr Ter".split()))
ONE = {v: k for k, v in THREE.items()}
COMP = str.maketrans("ACGTN", "TGCAN")
MAX_INDEL_GAP = 100  # bp between two frameshift indels read together: within reach of a read pair
Member = collections.namedtuple("Member", "v chrom pos ref alt gene tx cds strand effect hgvs_p")


def revcomp(s):
    return s.translate(COMP)[::-1]


def translate(s):
    return "".join(CODONS.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def member(v, chrom, pos, ref, alt, ann):
    """One variant with one SnpEff annotation (list of ANN fields) -> Member, or None when it is no coding change."""
    if len(ann) < 13 or ann[7] != "protein_coding" or "/" not in ann[12]:
        return None
    cds = ann[12].split("/")[0]
    if not cds.isdigit():
        return None
    strand = ""
    m = re.match(r"c\.\d+([ACGT])>([ACGT])$", ann[9])
    if m and len(ref) == len(alt) == 1:
        strand = "+" if m.group(1) == ref else ("-" if m.group(1) == ref.translate(COMP) else "")
    elif "frameshift" not in ann[1]:
        return None
    return Member(v, chrom, pos, ref, alt, ann[3], ann[6], int(cds), strand, ann[1], ann[10])


def find_groups(members):
    """Members (all with the annotation of the transcript in use) -> [(kind, [Member, ...])]: 'codon' for single-base changes
    of the same codon, 'frame' for neighbouring frameshift indels whose lengths add up to a multiple of three."""
    cod, shifts = collections.defaultdict(list), collections.defaultdict(list)
    for m in members:
        if m.strand:
            cod[m.tx, (m.cds - 1) // 3].append(m)
        else:
            shifts[m.tx].append(m)
    out = [("codon", sorted(g, key=lambda m: m.pos)) for g in cod.values() if len({m.pos for m in g}) > 1]
    for g in shifts.values():
        g.sort(key=lambda m: m.pos)
        nxt = {p: q for p, q in zip(sorted({m.pos for m in g}), sorted({m.pos for m in g})[1:])}
        for a, b in ((a, b) for a in g for b in g if b.pos == nxt.get(a.pos)):  # the next site may have two alleles
            if b.pos - a.pos <= MAX_INDEL_GAP and (len(a.alt) - len(a.ref) + len(b.alt) - len(b.ref)) % 3 == 0:
                out.append(("frame", [a, b]))
    return out


def cis_sets(members, hom, pair):
    """The variants of a group that lie on one chromosome copy -> [(members, 'hom'|'het')].
    hom(member) -> bool; pair(a, b) -> 'cis' | 'trans' | anything else (unknown). A homozygous variant is on both copies."""
    phase = pair

    def pair(a, b):
        return "trans" if a.pos == b.pos else phase(a, b)  # two alleles of one site are on different copies
    if all(hom(m) for m in members):
        return [(list(members), "hom")]
    het = [m for m in members if not hom(m)]
    homs = [m for m in members if hom(m)]
    sets = []
    for m in het:
        for s in sets:
            if all(pair(m, x) == "cis" for x in s):
                s.append(m)
                break
        else:
            sets.append([m])
    unknown = any(pair(a, b) not in ("cis", "trans") for i, a in enumerate(het) for b in het[i + 1:])
    return [] if unknown else [(sorted(homs + s, key=lambda m: m.pos), "het") for s in sets if len(homs + s) > 1]


def _apply(seq, start, ms):
    for m in sorted(ms, key=lambda m: -m.pos):
        i = m.pos - start
        if seq[i:i + len(m.ref)] != m.ref:
            return None
        seq = seq[:i] + m.alt + seq[i + len(m.ref):]
    return seq


def _snpeff_aa(hgvs_p):
    m = re.match(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|\*|=|ext|\?)?", hgvs_p or "")
    if not m:
        return None
    a = ONE.get(m.group(1))
    b = m.group(3)
    return a, int(m.group(2)), a if b == "=" else ("*" if b == "*" else ONE.get(b))


def combine(kind, ms, fetch, strand=None):
    """Protein change of the members together -> dict, or None when the sequence cannot be rebuilt safely.
    result: 'stop gained' (no member alone is a stop), 'stop avoided' (one alone is), 'changed' (another amino acid than any
    alone), 'unchanged protein' (back to the reference amino acid), 'same' (as one member alone), 'frame restored',
    'still truncated'."""
    if kind == "codon":
        s = ms[0].strand
        starts = {m.pos - (m.cds - 1) % 3 if s == "+" else m.pos + (m.cds - 1) % 3 - 2 for m in ms}
        if len(starts) != 1 or any(m.strand != s for m in ms):
            return None  # a codon split by an intron
        lo = starts.pop()
        ref = fetch(ms[0].chrom, lo, lo + 2).upper()
        tr = (lambda q: translate(q if s == "+" else revcomp(q)))
        alone = []
        for m in ms:
            q = _apply(ref, lo, [m])
            p = _snpeff_aa(m.hgvs_p)
            if q is None or p is None or _apply(ref, lo, ms) is None or (tr(ref), tr(q)) != (p[0], p[2]):
                return None
            alone.append(tr(q))
        n, a, b = _snpeff_aa(ms[0].hgvs_p)[1], tr(ref), tr(_apply(ref, lo, ms))
        if a == "*" or n == 1:
            return None  # start and stop codons: other rules
        result = ("stop gained" if b == "*" and "*" not in alone else "stop avoided" if "*" in alone and b != "*" else
                  "same" if b in alone else "unchanged protein" if b == a else "changed")
        first, last = ms[0].pos, ms[-1].pos
        g = ref[first - lo:last - lo + 1]
        return {"result": result, "ref_aa": a, "aa": b, "pos": n, "alone": alone, "ref": g,
                "alt": _apply(ref, lo, ms)[first - lo:last - lo + 1], "start": first,
                "hgvs_p": f"p.{THREE[a]}{n}" + ("=" if a == b else "*" if b == "*" else THREE[b])}
    a, b = ms
    s = strand or ("+" if b.cds > a.cds else "-" if b.cds < a.cds else "")
    if not s or abs(abs(b.cds - a.cds) - (b.pos - a.pos)) > max(len(x) for m in ms for x in (m.ref, m.alt)):
        return None  # an intron between them
    pa = _snpeff_aa((a if s == "+" else b).hgvs_p)
    if not pa:
        return None
    # the reading frame: the one whose translation gives SnpEff's first changed amino acid at its place
    lo, hi = a.pos - 12, b.pos + len(b.ref) + 12
    seq = fetch(a.chrom, lo, hi).upper()
    first = a if s == "+" else b
    frames = set()
    for f in range(3):
        for cds0 in range(first.cds - 3, first.cds + 4):  # SnpEff's CDS position of an indel: its anchor or first base
            if s == "+":
                off = (a.pos - lo) - (cds0 - 1) % 3
            else:
                off = (hi - b.pos) - (cds0 - 1) % 3
            frames.add(off % 3)
    ok = []
    for f in sorted(frames):
        q = (seq if s == "+" else revcomp(seq))[f:]
        mut = _apply(seq, lo, [first])
        if mut is None:
            return None
        one = (mut if s == "+" else revcomp(mut))[f:]
        pr, pm = translate(q), translate(one)
        d = next((i for i, (x, y) in enumerate(zip(pr, pm)) if x != y), None)
        if d is not None and pr[d] == pa[0]:
            ok.append((f, pr, d))
    if len(ok) != 1:
        return None
    f, pr, _d = ok[0]
    both = _apply(seq, lo, ms)
    pb = translate((both if s == "+" else revcomp(both))[f:])
    return {"result": "still truncated" if "*" in pb and "*" not in pr else "frame restored", "ref_aa": pr, "aa": pb, "pos": pa[1],
            "alone": [], "start": a.pos, "ref": seq[a.pos - lo:b.pos + len(b.ref) - lo],
            "alt": both[a.pos - lo:len(both) - (hi - (b.pos + len(b.ref) - 1))], "hgvs_p": ""}
