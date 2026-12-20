"""What an SNV does to a MANE Select transcript (ROADMAP item 36): for variants that reach the report without a SnpEff
annotation, such as the mosaic calls of wes_mosaic.

The terms are SnpEff's (Sequence Ontology), with SnpEff's splice-region sizes (3 exonic and 3-8 intronic bases at an
exon boundary inside the transcript; the donor and acceptor are the 2 intronic bases next to the exon), so the result
can be checked against the workflow's own SnpEff annotation (tests/effect_eval.py).
"""
from codon import translate
from utr import revcomp, spliced

AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His",
       "I": "Ile", "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp",
       "Y": "Tyr", "V": "Val", "*": "Ter", "X": "Xaa"}
# most severe first: the order used to name one effect per variant
SEVERITY = ("splice_acceptor_variant", "splice_donor_variant", "stop_gained", "stop_lost", "start_lost",
            "missense_variant", "splice_region_variant", "stop_retained_variant", "synonymous_variant",
            "5_prime_UTR_variant", "3_prime_UTR_variant", "intron_variant", "outside_transcript")
PROTEIN = {"splice_acceptor_variant", "splice_donor_variant", "stop_gained", "stop_lost", "start_lost",
           "missense_variant"}
LOF = {"splice_acceptor_variant", "splice_donor_variant", "stop_gained", "start_lost"}
WORDS = {"splice_acceptor_variant": "splice acceptor", "splice_donor_variant": "splice donor",
         "stop_gained": "stop gained", "stop_lost": "stop lost", "start_lost": "start lost",
         "missense_variant": "missense", "splice_region_variant": "splice region",
         "stop_retained_variant": "synonymous (stop)", "synonymous_variant": "synonymous",
         "5_prime_UTR_variant": "5′UTR", "3_prime_UTR_variant": "3′UTR", "intron_variant": "intron",
         "outside_transcript": "outside the transcript"}
SPLICE_EXON, SPLICE_INTRON = 3, 8


def primary(terms):
    """The most severe of a set of effect terms."""
    return min(terms, key=lambda t: SEVERITY.index(t) if t in SEVERITY else len(SEVERITY))


class Coding:
    """A transcript with its spliced sequence and coding part (transcript positions, 0-based, end exclusive)."""

    def __init__(self, tx, fetch):
        self.tx, self.seq = tx, spliced(tx, fetch)
        self.cds_s = tx.utr_len()
        self.cds_e = len(self.seq)
        end = tx.tpos(tx.cds_end) if tx.cds_end is not None else None
        if self.cds_s is not None and end is not None and end > self.cds_s:
            # the annotation's coding end (a selenocysteine UGA is read through); with the stop codon when the
            # annotation leaves it out
            self.cds_e = end + 1
            if self.seq[self.cds_e - 3:self.cds_e] not in ("TAA", "TAG", "TGA") and \
                    self.seq[self.cds_e:self.cds_e + 3] in ("TAA", "TAG", "TGA"):
                self.cds_e += 3
        elif self.cds_s is not None:
            for j in range(self.cds_s, len(self.seq) - 2, 3):
                if self.seq[j:j + 3] in ("TAA", "TAG", "TGA"):
                    self.cds_e = j + 3
                    break


def _splice(tx, pos):
    """Effect terms of a position at an exon boundary inside the transcript (empty when none)."""
    ex = tx.exons
    plus = tx.strand == "+"
    for i, (a, b) in enumerate(ex):
        first, last = i == 0, i == len(ex) - 1
        # 5' and 3' ends of this exon in transcript direction
        five, three = (a, b) if plus else (b, a)
        if a <= pos <= b:
            d5, d3 = abs(pos - five), abs(three - pos)
            if (not first and d5 < SPLICE_EXON) or (not last and d3 < SPLICE_EXON):
                return {"splice_region_variant"}
            return set()
        if not last:  # the intron after this exon, in transcript direction
            nxt = ex[i + 1][0] if plus else ex[i + 1][1]
            lo, hi = (three, nxt) if plus else (nxt, three)
            if lo < pos < hi:
                don = abs(pos - three)       # 1 = first intronic base after the exon
                acc = abs(nxt - pos)         # 1 = last intronic base before the next exon
                if don <= 2:
                    return {"splice_donor_variant", "intron_variant"}
                if acc <= 2:
                    return {"splice_acceptor_variant", "intron_variant"}
                if don <= SPLICE_INTRON or acc <= SPLICE_INTRON:
                    return {"splice_region_variant", "intron_variant"}
                return {"intron_variant"}
    return None


def snv_effect(c, pos, ref, alt):
    """(terms, primary term, HGVS c., HGVS p.) of an SNV on the transcript c (Coding); HGVS fields are '' when they do
    not apply. Positions outside the transcript give ({'outside_transcript'}, ...)."""
    tx = c.tx
    sp = _splice(tx, pos)
    if sp is None:
        return {"outside_transcript"}, "outside_transcript", "", ""
    t = tx.tpos(pos)
    if t is None:                       # intronic
        return sp, primary(sp), "", ""
    r, a = (ref, alt) if tx.strand == "+" else (revcomp(ref), revcomp(alt))
    terms = set(sp)
    if c.cds_s is None or t < c.cds_s:
        terms.add("5_prime_UTR_variant")
        hc = f"c.-{c.cds_s - t}{r}>{a}" if c.cds_s is not None else ""
        return terms, primary(terms), hc, ""
    if t >= c.cds_e:
        terms.add("3_prime_UTR_variant")
        return terms, primary(terms), f"c.*{t - c.cds_e + 1}{r}>{a}", ""
    k = t - c.cds_s
    i, o = divmod(k, 3)
    cod = c.seq[c.cds_s + 3 * i: c.cds_s + 3 * i + 3]
    if len(cod) < 3 or cod[o] != r:
        return terms | {"outside_transcript"}, "outside_transcript", "", ""
    new = cod[:o] + a + cod[o + 1:]
    x, y = translate(cod), translate(new)
    if i == 0 and x == "M" and y != "M":
        terms.add("start_lost")
    elif x == "*" and y != "*":
        terms.add("stop_lost")
    elif y == "*" and x != "*":
        terms.add("stop_gained")
    elif x == y:
        terms.add("stop_retained_variant" if x == "*" else "synonymous_variant")
    else:
        terms.add("missense_variant")
    hp = f"p.{AA3.get(x, x)}{i + 1}{AA3.get(y, y)}" if x != y else f"p.{AA3.get(x, x)}{i + 1}="
    return terms, primary(terms), f"c.{k + 1}{r}>{a}", hp
