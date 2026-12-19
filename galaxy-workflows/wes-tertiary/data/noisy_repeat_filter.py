#!/usr/bin/env python3
"""Keep the noisy-site records (VCF body lines, ALT <NOISY>, INFO END) that overlap a reference repeat.

    noisy_repeat_filter.py reference.fa HOMOPOLYMER TANDEM < noisy.tsv > kept.tsv

A record is kept when its site (POS to END) overlaps a homopolymer of at least HOMOPOLYMER bases or a tandem repeat of
period 2-6 spanning at least TANDEM bases in the reference. Used by build_artefact_list.sh with NOISY_RULE=repeat
(ROADMAP item 34). The FASTA needs its .fai index.
"""
import sys

FLANK = 60


def fai(path):
    out = {}
    with open(path + ".fai") as f:
        for line in f:
            name, length, offset, bases, width = line.split("\t")[:5]
            out[name] = (int(length), int(offset), int(bases), int(width))
    return out


def fetch(fh, idx, chrom, start, end):
    """reference bases start..end (1-based, inclusive), upper case"""
    length, offset, bases, width = idx[chrom]
    start, end = max(1, start), min(length, end)
    if end < start:
        return "", start
    a, b = start - 1, end
    fh.seek(offset + a // bases * width + a % bases)
    raw = fh.read((b - a) + (b - a) // bases * (width - bases) + width)
    seq = raw.replace(b"\n", b"").replace(b"\r", b"")[: b - a]
    return seq.decode().upper(), start


def repeats(seq, period):
    """(first, last) 0-based of each maximal run where seq[i] == seq[i + period], as repeat spans"""
    out, i, n = [], 0, len(seq)
    while i + period < n:
        if seq[i] == seq[i + period] and seq[i] != "N":
            j = i
            while j + period < n and seq[j] == seq[j + period]:
                j += 1
            out.append((i, j + period - 1))
            i = j + 1
        else:
            i += 1
    return out


def in_repeat(seq, seq_start, s, e, homopolymer, tandem):
    for period in range(1, 7):
        need = homopolymer if period == 1 else tandem
        for a, b in repeats(seq, period):
            if b - a + 1 >= need and seq_start + a <= e and seq_start + b >= s:
                return True
    return False


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    ref, homopolymer, tandem = argv[0], int(argv[1]), int(argv[2])
    idx = fai(ref)
    with open(ref, "rb") as fh:
        for line in sys.stdin:
            t = line.rstrip("\n").split("\t")
            s = int(t[1])
            e = int(next(x for x in t[7].split(";") if x.startswith("END="))[4:])
            seq, start = fetch(fh, idx, t[0], s - FLANK, e + FLANK)
            if in_repeat(seq, start, s, e, homopolymer, tandem):
                sys.stdout.write(line)


if __name__ == "__main__":
    main()
