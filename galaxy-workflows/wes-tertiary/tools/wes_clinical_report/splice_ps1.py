"""ACMG PS1 for splicing (ClinGen SVI Splicing Subgroup, Walker et al., AJHG 2023): a variant near a splice site with the
same predicted event as a known pathogenic variant of that site. ROADMAP item 40.

Motifs (GT-AG introns): donor = last 3 bases of the exon and 6 of the intron; acceptor = 20 bases of the intron and the
first of the exon. For a variant outside +-1,2 with PP3 from splicing:
  comparison at the same nucleotide:      pathogenic -> PS1,          likely pathogenic -> PS1_Moderate
  comparison elsewhere in the same motif: pathogenic -> PS1_Moderate, likely pathogenic -> PS1_Supporting
The predicted event must be the same (type and position of the largest SpliceAI delta) and at least as strong, within
TOLERANCE. ClinVar's combined "Pathogenic/Likely pathogenic" counts as likely pathogenic."""
import gzip

TOLERANCE = 0.2       # how far the variant's delta may lie below the comparison's; tuned (item 40)
MIN_DELTA = 0.2       # PP3 from SpliceAI (Walker et al. 2023)
RANK = {"PS1": 3, "PS1_Moderate": 2, "PS1_Supporting": 1}
EVENTS = ("acceptor gain", "acceptor loss", "donor gain", "donor loss")


def motifs(models, keep=None):
    """{(chrom, pos): [(motif id, +-1,2 or not, exonic or not)]} for the splice sites of the transcript models (Tx).
    keep: only these (chrom, pos); all of them take about 2 GB."""
    out = {}
    for tx in models:
        s = 1 if tx.strand == "+" else -1
        for i in range(len(tx.exons) - 1):
            a, b = tx.exons[i], tx.exons[i + 1]
            last, first = (a[1], b[0]) if s == 1 else (a[0], b[1])
            for side, edge, rng in (("donor", last, range(-2, 7)), ("acceptor", first, range(-20, 1))):
                for k in rng:  # donor: 0 is the last exon base, 1 is +1; acceptor: 0 is the first exon base, -1 is -1
                    if keep is not None and (tx.chrom, edge + s * k) not in keep:
                        continue
                    exonic = k <= 0 if side == "donor" else k == 0
                    out.setdefault((tx.chrom, edge + s * k), []).append(
                        (f"{tx.gene}:{side}:{edge}", not exonic and abs(k) <= 2, exonic))
    return out


def event(field, alt, pos):
    """(type, genomic position, delta) of the largest SpliceAI delta for this ALT, or None. The first of equal ones."""
    best = None
    if not field or field is True:
        return None
    for rec in str(field).split(","):
        t = rec.split("|")
        if len(t) < 10 or t[0] != alt:
            continue
        for i, name in enumerate(EVENTS):
            try:
                d, dp = float(t[2 + i]), int(t[6 + i])
            except ValueError:
                continue
            if best is None or d > best[2]:
                best = (name, pos + dp, d)
    return best


def load(path):
    """The table of data/build_clinvar_splice.py: {motif id: [row dict]}."""
    out = {}
    if not path:
        return out
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    with (gzip.open(path, "rt") if gz else open(path)) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            out.setdefault(t[0], []).append(dict(chrom=t[1], pos=int(t[2]), ref=t[3], alt=t[4], cls=t[5], stars=int(t[6]),
                                                 vid=t[7], type=t[8], at=int(t[9]), delta=float(t[10])))
    return out


def ps1(chrom, pos, ref, alt, ev, here, table, tolerance=None):
    """(code, comparison row) for the strongest comparison, or (None, None). here: motifs()[(chrom, pos)]."""
    tol = TOLERANCE if tolerance is None else tolerance
    best = (None, None)
    if not ev or ev[2] < MIN_DELTA:
        return best
    for mid, canonical, _exonic in here:
        if canonical:
            return None, None
        for c in table.get(mid, ()):
            if (c["pos"], c["ref"], c["alt"]) == (pos, ref, alt):
                continue  # never the variant itself
            if (c["type"], c["at"]) != ev[:2] or c["delta"] < MIN_DELTA or ev[2] < c["delta"] - tol - 1e-9:
                continue
            same = c["pos"] == pos
            code = ("PS1" if same else "PS1_Moderate") if c["cls"] == "P" else ("PS1_Moderate" if same else "PS1_Supporting")
            if best[0] is None or RANK[code] > RANK[best[0]]:
                best = (code, c)
    return best
