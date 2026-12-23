"""What an SNV (ROADMAP item 36) or a small insertion or deletion (item 38) does to a MANE Select transcript: for
variants that reach the report without a SnpEff annotation, such as the mosaic calls of wes_mosaic.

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
SEVERITY = ("splice_acceptor_variant", "splice_donor_variant", "exon_loss_variant", "stop_gained",
            "frameshift_variant", "stop_lost", "start_lost", "inframe_deletion", "inframe_insertion", "missense_variant", "splice_region_variant", "stop_retained_variant", "synonymous_variant",
            "5_prime_UTR_variant", "3_prime_UTR_variant", "intron_variant", "outside_transcript")
PROTEIN = {"splice_acceptor_variant", "splice_donor_variant", "exon_loss_variant", "stop_gained", "frameshift_variant",
           "stop_lost", "start_lost", "inframe_deletion", "inframe_insertion", "missense_variant"}
LOF = {"splice_acceptor_variant", "splice_donor_variant", "exon_loss_variant", "stop_gained", "frameshift_variant",
       "start_lost"}
WORDS = {"splice_acceptor_variant": "splice acceptor", "splice_donor_variant": "splice donor",
         "exon_loss_variant": "exon loss", "frameshift_variant": "frameshift",
         "inframe_deletion": "in-frame deletion", "inframe_insertion": "in-frame insertion",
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


def variant_effect(c, pos, ref, alt, window=None):
    """snv_effect for single-base changes, indel_effect for the rest (window: see indel_effect)."""
    if len(ref) == 1 and len(alt) == 1:
        return snv_effect(c, pos, ref, alt)
    return indel_effect(c, pos, ref, alt, window)


def shift3(strand, p0, r, a, window):
    """Move a trimmed insertion (a before p0) or deletion (r at p0) to its 3'-most position in transcript direction
    (right on the + strand, left on the - strand) inside the genomic window (start, sequence), as SnpEff does."""
    if not window or (r and a):
        return p0, r, a
    w0, ws = window
    u = r or a

    def base(g):
        i = g - w0
        return ws[i] if 0 <= i < len(ws) else ""
    if strand == "+":
        while True:
            b = base(p0 + len(r)) if r else base(p0)
            if not b or b != u[0]:
                break
            u, p0 = u[1:] + b, p0 + 1
    else:
        while True:
            b = base(p0 - 1)
            if not b or b != u[-1]:
                break
            u, p0 = b + u[:-1], p0 - 1
    return (p0, u, "") if r else (p0, "", u)


def _cpos(c, t):
    """HGVS c. coordinate of transcript position t (0-based)."""
    if t < c.cds_s:
        return f"-{c.cds_s - t}"
    if t >= c.cds_e:
        return f"*{t - c.cds_e + 1}"
    return str(t - c.cds_s + 1)


def _protein(seq, start):
    """Translation from start to the first stop (included) or the end of the sequence."""
    out = []
    for j in range(start, len(seq) - 2, 3):
        aa = translate(seq[j:j + 3])
        out.append(aa)
        if aa == "*":
            break
    return "".join(out)


def _aa(x):
    return "".join(AA3.get(ch, ch) for ch in x)


def indel_effect(c, pos, ref, alt, window=None):
    """(terms, primary term, HGVS c., HGVS p.) of an insertion, deletion or deletion-insertion (VCF style, with or
    without an anchor base) on the transcript c (Coding). The effect is SnpEff's, with its in-frame terms joined
    (conservative and disruptive); HGVS positions are shifted 3' (in transcript direction) as HGVS asks. With window
    (start, genomic sequence around the variant), the indel is first moved 3' in transcript direction, as SnpEff
    does, so an indel in a run next to an exon is judged where its run ends."""
    tx = c.tx
    r, a, p0 = ref, alt, pos
    while r and a and r[0] == a[0]:
        r, a, p0 = r[1:], a[1:], p0 + 1
    while r and a and r[-1] == a[-1]:
        r, a = r[:-1], a[:-1]
    if not r and not a:
        return {"outside_transcript"}, "outside_transcript", "", ""
    p0, r, a = shift3(tx.strand, p0, r, a, window)
    span = list(range(p0, p0 + len(r))) if r else [p0 - 1, p0]
    # an insertion is judged by the base that follows it in transcript direction (as SnpEff does)
    # an insertion is judged by the genomic base after it, on either strand (as SnpEff does)
    sps = [_splice(tx, g) for g in span] if r else [_splice(tx, p0)]
    if all(x is None for x in sps):
        return {"outside_transcript"}, "outside_transcript", "", ""
    terms = set().union(*[x for x in sps if x is not None])
    ts = [tx.tpos(g) for g in span]
    if any(t is None for t in ts):
        ex = [t for t in ts if t is not None]
        if r and ex and c.cds_s is not None:  # across an exon boundary or the transcript's end
            if min(ex) < c.cds_s:
                terms.add("5_prime_UTR_variant")
            if max(ex) >= c.cds_e:
                terms.add("3_prime_UTR_variant")
        terms = terms or {"intron_variant"}
        return terms, primary(terms), "", ""
    plus = tx.strand == "+"
    rt, at = (r, a) if plus else (revcomp(r), revcomp(a))
    if r:
        lo, hi = min(ts), max(ts) + 1
    else:
        lo = hi = max(ts)
    if c.seq[lo:hi] != rt:
        return terms | {"outside_transcript"}, "outside_transcript", "", ""
    new = c.seq[:lo] + at + c.seq[hi:]
    hc = _hgvs_c(c, lo, hi, rt, at)
    if c.cds_s is None or (hi <= c.cds_s if r else lo <= c.cds_s):
        terms.add("5_prime_UTR_variant")
        return terms, primary(terms), hc, ""
    if lo >= c.cds_e:
        terms.add("3_prime_UTR_variant")
        return terms, primary(terms), hc, ""
    if lo < c.cds_s + 3:  # the start codon: SnpEff names a frameshift there as such
        terms.add("frameshift_variant" if (len(at) - len(rt)) % 3 else "start_lost")
        return terms, primary(terms), hc, "p.Met1?"
    old_p, new_p = _protein(c.seq, c.cds_s), _protein(new, c.cds_s)
    k = 0
    while k < min(len(old_p), len(new_p)) and old_p[k] == new_p[k]:
        k += 1
    d = len(at) - len(rt)
    if d % 3:
        terms.add("frameshift_variant")
        if hi > c.cds_e - 3:
            terms.add("stop_lost")
        if k >= len(new_p):
            return terms, primary(terms), hc, "p.="
        x = old_p[k] if k < len(old_p) else "*"
        if new_p[k] == "*":
            return terms, primary(terms), hc, f"p.{_aa(x)}{k + 1}Ter"
        stop = new_p.find("*", k)
        tail = f"Ter{stop - k + 1}" if stop >= 0 else "Ter?"
        return terms, primary(terms), hc, f"p.{_aa(x)}{k + 1}{_aa(new_p[k])}fs{tail}"
    # in frame: the protein difference, shifted 3' (common prefix first)
    if new_p.endswith("*") and len(new_p) < len(old_p) and k < len(old_p) and new_p[k] == "*":
        # the protein now ends earlier: described by the first residue lost
        terms |= {"stop_gained", "inframe_deletion" if d < 0 else "inframe_insertion" if d > 0 else "missense_variant"}
        return terms, primary(terms), hc, f"p.{_aa(old_p[k])}{k + 1}Ter"
    b = 0
    while b < min(len(old_p), len(new_p)) - k and old_p[-1 - b] == new_p[-1 - b]:
        b += 1
    dl, ins = old_p[k:len(old_p) - b], new_p[k:len(new_p) - b]
    if "*" in ins and old_p.find("*") != k + ins.find("*"):
        terms.add("stop_gained")
    if "*" in dl and "*" not in ins:
        terms.add("stop_lost")
    if d < 0:
        terms.add("inframe_deletion")
    elif d > 0:
        terms.add("inframe_insertion")
    elif dl != ins:
        terms.add("missense_variant")
    else:
        terms.add("synonymous_variant")
    return terms, primary(terms), hc, _hgvs_p(old_p, k, dl, ins)


def _hgvs_c(c, lo, hi, rt, at):
    """HGVS c. of replacing c.seq[lo:hi] (rt) by at, 3'-shifted for pure deletions and insertions."""
    s = c.seq
    if rt and not at:
        while hi < len(s) and s[lo] == s[hi]:
            lo, hi = lo + 1, hi + 1
        return f"c.{_cpos(c, lo)}del" if hi - lo == 1 else f"c.{_cpos(c, lo)}_{_cpos(c, hi - 1)}del"
    if at and not rt:
        n = len(at)
        while lo < len(s) and s[lo] == at[0]:
            at, lo = at[1:] + s[lo], lo + 1
        if s[lo - n:lo] == at and lo - n >= 0:
            return f"c.{_cpos(c, lo - n)}dup" if n == 1 else f"c.{_cpos(c, lo - n)}_{_cpos(c, lo - 1)}dup"
        return f"c.{_cpos(c, lo - 1)}_{_cpos(c, lo)}ins{at}"
    rng = _cpos(c, lo) if hi - lo == 1 else f"{_cpos(c, lo)}_{_cpos(c, hi - 1)}"
    return f"c.{rng}delins{at}"


def _hgvs_p(old_p, k, dl, ins):
    """HGVS p. of an in-frame change: dl (old residues from k) replaced by ins."""
    if not dl and not ins:
        return "p.="
    if dl and not ins:
        one = f"{_aa(dl[0])}{k + 1}"
        return f"p.{one}del" if len(dl) == 1 else f"p.{one}_{_aa(dl[-1])}{k + len(dl)}del"
    if ins and not dl:
        n = len(ins)
        if k - n >= 0 and old_p[k - n:k] == ins:
            one = f"{_aa(ins[0])}{k - n + 1}"
            return f"p.{one}dup" if n == 1 else f"p.{one}_{_aa(ins[-1])}{k}dup"
        if k == 0 or k >= len(old_p):
            return ""
        return f"p.{_aa(old_p[k - 1])}{k}_{_aa(old_p[k])}{k + 1}ins{_aa(ins)}"
    if ins[0] == "*":
        return f"p.{_aa(dl[0])}{k + 1}Ter"
    one = f"{_aa(dl[0])}{k + 1}"
    rng = one if len(dl) == 1 else f"{one}_{_aa(dl[-1])}{k + len(dl)}"
    return f"p.{rng}delins{_aa(ins)}"


def exon_skip(c, pos):
    """What skipping the exon next to a canonical splice site (intron +-1,2) does on the transcript c (Coding):
    (kind, share of the protein lost) or None when pos is not at a canonical site. kind: 'nmd' (a premature stop more
    than 50 nt before the last exon junction of the skipped transcript), 'frameshift' or 'inframe' (no NMD predicted),
    'start' (the skipped exon holds the start codon) or 'noncoding' (it has no coding bases). For the ClinGen SVI
    PVS1 decision tree (Abou Tayoun et al. 2018); cryptic splice sites are not modelled."""
    tx = c.tx
    sp = _splice(tx, pos)
    if not sp or not ({"splice_donor_variant", "splice_acceptor_variant"} & sp) or c.cds_s is None:
        return None
    ex, plus = tx.exons, tx.strand == "+"
    skip = None
    for i in range(len(ex) - 1):
        three = ex[i][1] if plus else ex[i][0]
        nxt = ex[i + 1][0] if plus else ex[i + 1][1]
        lo, hi = (three, nxt) if plus else (nxt, three)
        if lo < pos < hi:
            skip = i if abs(pos - three) <= 2 else i + 1
            break
    if skip is None:
        return None
    lens = [b - a + 1 for a, b in ex]
    es = sum(lens[:skip])
    ee = es + lens[skip]
    if ee <= c.cds_s or es >= c.cds_e:
        return "noncoding", 0.0
    if es <= c.cds_s < ee:
        return "start", None
    coding = min(ee, c.cds_e) - max(es, c.cds_s)
    new = c.seq[:es] + c.seq[ee:]
    old_p, new_p = _protein(c.seq, c.cds_s), _protein(new, c.cds_s)
    n_old = max(1, len(old_p) - 1)
    k = 0
    while k < min(len(old_p), len(new_p)) and old_p[k] == new_p[k]:
        k += 1
    rest = lens[:skip] + lens[skip + 1:]
    last_junction = sum(rest[:-1])  # first base of the last exon in the skipped transcript
    frameshift = coding % 3 != 0
    premature = new_p.endswith("*") and (frameshift or len(new_p) - 1 < n_old - coding // 3)
    stop_t = c.cds_s + 3 * (len(new_p) - 1) if new_p.endswith("*") else None
    if premature and len(rest) > 1 and stop_t is not None and stop_t < last_junction - 50:
        return "nmd", 1 - k / n_old
    if frameshift or premature:
        return "frameshift" if frameshift else "inframe", 1 - k / n_old
    b = 0
    while b < min(len(old_p), len(new_p)) - k and old_p[-1 - b] == new_p[-1 - b]:
        b += 1
    return "inframe", max(0.0, 1 - (k + max(0, b - 1)) / n_old)
