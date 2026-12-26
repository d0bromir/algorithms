"""Truncating variants that escape nonsense-mediated decay (NMD), against the truncating variants ClinVar knows further
along the same protein end (ROADMAP item 51).

A stop in the last exon, or less than 50 bases before the last exon junction, leaves a shortened protein. If a truncation
FURTHER ALONG, which removes less of the protein, is known to be pathogenic, the lost end matters (the "critical region"
of the ClinGen SVI decision tree for PVS1, Abou Tayoun et al. 2018). If one that removes MORE is known to be benign, it
does not.

The same table lists the SNVs of the start codon (classes SP and SB; ROADMAP item 53). Every change of the ATG has the same
effect, so another one that is known tells whether the lost start matters."""
import gzip

ESCAPE = 50  # bases before the last exon junction


def _open(path):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def start(tx, pos, ref, alt):
    """Transcript position (0-based) of the first changed base, or None outside the exons."""
    k = 0
    while k < len(ref) - 1 and k < len(alt) and ref[k] == alt[k]:
        k += 1  # the shared base(s) before an insertion or deletion
    a = tx.tpos(pos + k) if tx.strand == "+" else tx.tpos(pos + len(ref) - 1)
    return a


def region(tx):
    """(first, end) transcript positions of the coding bases where a stop escapes NMD, or None."""
    cds, end = tx.tpos(tx.cds_start), tx.tpos(tx.cds_end) if tx.cds_end else None
    if cds is None or end is None:
        return None
    last = sum(b - a + 1 for a, b in tx.exons[:-1])  # first base of the last exon; 0 in a single-exon gene
    first = max(cds, last - ESCAPE) if last else cds
    return (first, end) if first <= end else None


def start_codon(tx):
    """Transcript positions (0-based) of the start codon, or an empty range."""
    a = tx.tpos(tx.cds_start)
    return range(a, a + 3) if a is not None else range(0)


def same_start(tx, pos, ref, alt, table):
    """(P/LP, B/LB) other SNVs of the start codon."""
    rows = [r for r in table.get(tx.id.split(".")[0], ()) if (r["pos"], r["ref"], r["alt"]) != (pos, ref, alt)]
    return [r for r in rows if r["cls"] == "SP"], [r for r in rows if r["cls"] == "SB"]


def load(path):
    """The table of data/build_clinvar_truncation.py: {transcript id: [row dict]}."""
    out = {}
    if not path:
        return out
    with _open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            out.setdefault(t[0], []).append(dict(at=int(t[2]), cls=t[3], stars=int(t[4]), vid=t[5], chrom=t[6],
                                                 pos=int(t[7]), ref=t[8], alt=t[9]))
    return out


def compare(tx, pos, ref, alt, table):
    """(pathogenic truncations further along, benign ones before) for a variant, never the variant itself. At the same
    base neither counts."""
    at = start(tx, pos, ref, alt)
    if at is None:
        return [], []
    rows = [r for r in table.get(tx.id.split(".")[0], ()) if (r["pos"], r["ref"], r["alt"]) != (pos, ref, alt)]
    return ([r for r in rows if r["cls"] == "P" and r["at"] > at], [r for r in rows if r["cls"] == "B" and r["at"] < at])
