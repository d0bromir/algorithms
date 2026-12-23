"""How well the residues an in-frame insertion or deletion touches tolerate change (ROADMAP item 41): the mean
AlphaMissense score of their missense SNVs, from the per-residue table of data/build_am_residues.py. Standard library."""
import gzip
import re

NONE = "~"      # a residue without a score
STEPS = 90      # a mean score is stored as one character, chr(33 + round(score * 90))
FLANK = 2       # residues scored on each side of the affected ones (tuned, tests/inframe_eval.py)
HGVS_P = re.compile(r"^p\.([A-Z][a-z]{2})(\d+)(?:_([A-Z][a-z]{2})(\d+))?(delins|del|dup|ins)")


def encode(x):
    return NONE if x is None else chr(33 + round(x * STEPS))


def decode(c):
    return None if c == NONE else (ord(c) - 33) / STEPS


def _open(path):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def load(path, keep=None):
    """{transcript without version: one character per residue}; keep: only these transcripts."""
    out = {}
    with _open(path) as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.rstrip("\n").split("\t")
            if keep is None or t[0] in keep:
                out[t[0]] = t[2]
    return out


def residues(hgvs_p):
    """(first, last) affected residue of an in-frame change: those removed or replaced; for an insertion or duplication
    the two beside the insertion point. None for anything else, or where the stop codon is involved."""
    m = HGVS_P.match(hgvs_p or "")
    if not m or "Ter" in hgvs_p or "*" in hgvs_p or "fs" in hgvs_p:
        return None
    a, b = int(m.group(2)), int(m.group(4) or m.group(2))
    if m.group(5) == "dup":
        return b, b + 1
    return min(a, b), max(a, b)


def score(table, transcript, hgvs_p, flank=None):
    """Mean score of the affected residues, or None (another transcript, no scored residue)."""
    s, r = table.get(transcript.split(".")[0]), residues(hgvs_p)
    if not s or not r:
        return None
    flank = FLANK if flank is None else flank
    x = [decode(c) for c in s[max(0, r[0] - 1 - flank):r[1] + flank]]
    x = [y for y in x if y is not None]
    return sum(x) / len(x) if x else None
