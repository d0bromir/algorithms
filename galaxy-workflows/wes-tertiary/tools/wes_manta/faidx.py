#!/usr/bin/env python
"""Write FASTA.fai (samtools faidx format) for a FASTA with equal-length lines per sequence.

Manta needs the reference index; its conda environment (Python 2.7) cannot also hold samtools, so this replaces
`samtools faidx`. Runs under Python 2.7 and 3.

    faidx.py ref.fa
"""
from __future__ import print_function

import sys


def main(path):
    out = []
    name = None
    with open(path, "rb") as f:
        offset = 0
        for line in f:
            n = len(line)
            if line.startswith(b">"):
                if name is not None:
                    out.append((name, length, start, bases, width))
                name = line[1:].split()[0].decode("ascii")
                length, start, bases, width = 0, offset + n, None, None
            else:
                s = len(line.rstrip(b"\r\n"))
                if bases is None:
                    bases, width = s, n
                length += s
            offset += n
        if name is not None:
            out.append((name, length, start, bases, width))
    with open(path + ".fai", "w") as w:
        for name, length, start, bases, width in out:
            w.write("%s\t%d\t%d\t%d\t%d\n" % (name, length, start, bases or 0, width or 0))
    print("%d sequences indexed" % len(out))


if __name__ == "__main__":
    main(sys.argv[1])
