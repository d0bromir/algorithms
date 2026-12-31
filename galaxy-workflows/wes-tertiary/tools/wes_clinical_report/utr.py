"""Start signals before the protein: upstream ATGs and their reading frames in a 5'UTR (ROADMAP item 33).

The classes follow UTRannotator (Zhang et al. 2021). For every ATG in the 5'UTR of the transcript, its reading frame is
followed into the transcript until the first stop:
  uORF          the stop is still in the 5'UTR
  oORF_out      the frame runs past the protein's start, out of frame with it (it competes with the protein's start)
  inframe_ext   in frame with the protein and no stop before it (a longer protein from an upstream start)
  no_stop       out of frame and no stop in the whole transcript
A variant is compared before and after on the same ATGs (keyed by their genomic position).

Marked (the rule fixed in ROADMAP item 33): the variant gives an ATG of type oORF_out or no_stop that was absent or a uORF
before (uAUG gained, uSTOP lost, a frameshift of an upstream frame), or removes such an ATG (uAUG lost of an overlapping uORF).
In-frame extensions and changes between uORFs are described but not marked. Kozak strength is a descriptor only.
"""
import gzip
import re

STOPS = ("TAA", "TAG", "TGA")
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
MARKED = ("oORF_out", "no_stop")


def _open(path):
    """Text lines of a plain or gzipped file, whatever its name (Galaxy keeps datasets as .dat)."""
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def revcomp(s):
    return s.translate(COMP)[::-1]


class Tx:
    """A transcript: exons in transcript order as (start, end) 1-based inclusive genomic, strand, CDS start (genomic,
    the first base of the start codon in transcript order)."""
    __slots__ = ("id", "gene", "chrom", "strand", "exons", "cds_start", "cds_end")

    def __init__(self, id, gene, chrom, strand, exons, cds_start, cds_end=None):
        self.id, self.gene, self.chrom, self.strand, self.cds_start = id, gene, chrom, strand, cds_start
        self.cds_end = cds_end  # the last coding base in transcript order (genomic), from the annotation (item 36)
        self.exons = sorted(exons, reverse=strand == "-")

    def tpos(self, g):
        """Transcript position (0-based) of genomic position g, or None when g is not in an exon."""
        n = 0
        for a, b in self.exons:
            if a <= g <= b:
                return n + (g - a if self.strand == "+" else b - g)
            n += b - a + 1
        return None

    def utr_len(self):
        return self.tpos(self.cds_start)


def load_gff(path, keep):
    """Transcripts of the GFF3 (Ensembl) whose id without version is in keep: {id: Tx}."""
    ex, cds, info = {}, {}, {}
    with _open(path) as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.rstrip("\n").split("\t")
            if len(t) < 9 or t[2] not in ("exon", "CDS", "mRNA", "transcript"):
                continue
            a = dict(x.split("=", 1) for x in t[8].split(";") if "=" in x)
            if t[2] in ("mRNA", "transcript"):
                tid = a.get("ID", "").split(":")[-1]
                if tid.split(".")[0] in keep:
                    info[tid] = (t[0], t[6], a.get("Name", ""))
                continue
            tid = a.get("Parent", "").split(":")[-1]
            if tid.split(".")[0] not in keep:
                continue
            (ex if t[2] == "exon" else cds).setdefault(tid, []).append((int(t[3]), int(t[4])))
    out = {}
    for tid, (chrom, strand, name) in info.items():
        if tid not in ex or tid not in cds:
            continue
        c = cds[tid]
        start = min(a for a, _b in c) if strand == "+" else max(b for _a, b in c)
        end = max(b for _a, b in c) if strand == "+" else min(a for a, _b in c)
        out[tid.split(".")[0]] = Tx(tid, name.rsplit("-", 1)[0], chrom, strand, ex[tid], start, end)
    return out


def spliced(tx, fetch):
    """The transcript's sequence 5' to 3'."""
    parts = [fetch(tx.chrom, a, b) for a, b in tx.exons]
    return "".join(parts) if tx.strand == "+" else "".join(revcomp(p) for p in parts)


def kozak(seq, i):
    """Kozak context of the ATG at i: strong (-3 A/G and +4 G), adequate (one of them), weak."""
    m3 = i >= 3 and seq[i - 3] in "AG"
    p4 = i + 3 < len(seq) and seq[i + 3] == "G"
    return "strong" if m3 and p4 else "adequate" if m3 or p4 else "weak"


def orfs(seq, cds):
    """{transcript position of ATG: (type, stop position or None, kozak)} for the ATGs before cds."""
    out = {}
    for m in re.finditer("(?=ATG)", seq[:cds]):
        i = m.start()
        stop = next((j for j in range(i + 3, len(seq) - 2, 3) if seq[j:j + 3] in STOPS), None)
        if stop is not None and stop + 3 <= cds:
            kind = "uORF"
        elif (cds - i) % 3 == 0:
            kind = "inframe_ext"
        else:
            kind = "oORF_out" if stop is not None else "no_stop"
        out[i] = (kind, stop, kozak(seq, i))
    return out


def apply(tx, seq, pos, ref, alt):
    """The transcript sequence with the variant, and a function from former to new transcript positions (for positions
    before the variant: the same; after it: shifted by the length change). None if the variant leaves the exons."""
    a, b = tx.tpos(pos), tx.tpos(pos + len(ref) - 1)
    if a is None or b is None or abs(b - a) != len(ref) - 1:
        return None
    if tx.strand == "+":
        lo, r, x = a, ref, alt
    else:
        lo, r, x = b, revcomp(ref), revcomp(alt)
    if seq[lo:lo + len(r)] != r.upper():
        return None
    new = seq[:lo] + x.upper() + seq[lo + len(r):]
    d = len(x) - len(r)
    return new, (lambda p: p if p < lo else p + d), lo, lo + len(r)


def annotate(tx, fetch, pos, ref, alt, seq=None):
    """What the variant does to the upstream ATGs of tx, or None when it is not in the 5'UTR exons.
    Returns {"marked": bool, "changes": [(class, ATG distance to the protein's start, type before, type after, kozak)]}."""
    seq = seq or spliced(tx, fetch)
    cds = tx.utr_len()
    if cds is None:
        return None
    r = apply(tx, seq, pos, ref, alt)
    if r is None:
        return None
    new, shift, lo, hi = r
    if not (hi <= cds):
        return None  # touches the protein's start or beyond
    before, after = orfs(seq, cds), orfs(new, shift(cds))
    mapped = {}
    for i, v in before.items():
        # an ATG the variant overlaps is gone, even if the new sequence has one at the same place
        mapped[shift(i) if not (lo <= i + 2 and i < hi) else ("touched", i)] = v
    changes, marked = [], False
    for j, (k1, _s, kz) in after.items():
        k0 = mapped.get(j, (None,))[0]  # a touched ATG is never matched: a new one there is gained
        if k0 == k1:
            continue
        cls = ("uAUG_gained" if k0 is None else "uSTOP_lost" if k0 == "uORF" and k1 != "uORF"
               else "uSTOP_gained" if k1 == "uORF" else "uFrame_changed")
        if k1 in MARKED and k0 not in MARKED:
            marked = True
        changes.append((cls, shift(cds) - j, k0, k1, kz))
    for j, (k0, _s, kz) in mapped.items():
        if j not in after:
            if k0 in MARKED:
                marked = True
            changes.append(("uAUG_lost", cds - j[1] if isinstance(j, tuple) else shift(cds) - j, k0, None, kz))
    return {"marked": marked, "changes": sorted(changes, key=lambda c: c[1])}


def describe(res):
    """Plain words for annotate()'s result."""
    words = {"uAUG_gained": "creates an upstream ATG", "uAUG_lost": "removes an upstream ATG",
             "uSTOP_lost": "removes the stop of an upstream reading frame", "uSTOP_gained": "adds a stop to an upstream reading frame",
             "uFrame_changed": "shifts an upstream reading frame"}
    kinds = {"oORF_out": "that runs out of frame into the protein's start", "no_stop": "that runs out of frame to the end",
             "inframe_ext": "in frame with the protein (a longer protein)", "uORF": "that ends before the protein's start"}
    out = []
    for cls, d, k0, k1, kz in res["changes"]:
        k = k1 if cls != "uAUG_lost" else k0
        out.append(f"{words[cls]} {d} nt before the protein's start {kinds.get(k, '')} ({kz} Kozak)".replace("  ", " "))
    return "; ".join(out)


def write_models(txs, path):
    """The transcripts as a small table (data/build_utr_models.py): id gene chrom strand cds_start exons cds_end."""
    with gzip.open(path, "wt") as f:
        f.write("#transcript\tgene\tchrom\tstrand\tcds_start\texons\tcds_end\n")
        for tx in sorted(txs.values(), key=lambda t: (t.chrom, min(a for a, _b in t.exons))):
            f.write(f"{tx.id}\t{tx.gene}\t{tx.chrom}\t{tx.strand}\t{tx.cds_start}\t"
                    + ",".join(f"{a}-{b}" for a, b in tx.exons) + f"\t{tx.cds_end}\n")


def load_models(path):
    """{transcript id without version: Tx} from write_models' table."""
    out = {}
    with _open(path) as f:
        for line in f:
            if line[0] == "#":
                continue
            t = line.rstrip("\n").split("\t")
            ex = [tuple(map(int, x.split("-"))) for x in t[5].split(",")]
            end = int(t[6]) if len(t) > 6 and t[6].isdigit() else None   # tables before release 0.52 lack it
            out[t[0].split(".")[0]] = Tx(t[0], t[1], t[2], t[3], ex, int(t[4]), end)
    return out
