#!/usr/bin/env python3
"""RHD presence and RHCE C/c of each haplotype from phased assemblies (truth for the Rh C/c evaluation, README
section 7).

Source: the HPRC release 2 assemblies (hifiasm, both haplotypes of each person) aligned to GRCh38 by the HPRC with
winnowmap (alignments_to_ref_grch38_winnowmap_hprc_r2_v1.1.index.csv), read remotely over the RH region only.

Per haplotype, only contigs that span the whole RH region (SPAN: from before RHD to after RHCE, through the unique
TMEM50A between them) are used, so a piece of sequence is placed by its flanks and not by its similarity to the other
gene. On such a contig:
- RHCE C/c: its bases at the RHCE exon 2 sites that tell the C allele (RHD-like exon 2) from c: c.150, 178, 201, 203
  and 307. C when c.307 carries the C allele's base (p.Ser103) and at least 3 of the 4 others agree; c when none do;
  otherwise 'other' (a hybrid or a partial exon 2).
- RHD: present when the contig's alignment covers at least 90 % of the RHD exons, absent when it spans RHD with
  under 10 % (the common whole-gene deletion), otherwise 'partial'.

    rh_truth.py --index r2_grch38.csv --samples ids.txt --out rh_truth.tsv [--jobs 8]
"""
import argparse
import csv
import multiprocessing

import pysam

S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics/"
CHROM = "chr1"
SPAN = (25262000, 25432000)  # 10 kb before RHD's first exon to 11 kb after RHCE's first exon
# RHCE (- strand) genome position, the c allele's base and the C allele's base (genome strand), by cDNA position
RHCE_C_SITES = {150: (25408868, "G", "A"), 178: (25408840, "G", "T"), 201: (25408817, "T", "C"),
                203: (25408815, "T", "C"), 307: (25408711, "G", "A")}
RHD_EXONS = [(25272548, 25272695), (25284573, 25284759), (25290641, 25290791), (25300946, 25301093),
             (25301520, 25301686), (25303322, 25303459), (25306596, 25306729), (25317000, 25317079),
             (25321889, 25321962), (25328898, 25328924)]  # CDS parts, 1-based inclusive


def haplotype(url):
    out = {"contigs": 0, "rhd": "unknown", "c": "unknown", "bases": ""}
    try:
        bam = pysam.AlignmentFile(url, index_filename=url + ".bai")
    except (OSError, ValueError) as e:
        out["error"] = str(e)[:80]
        return out
    recs = {}
    for a in bam.fetch(CHROM, SPAN[0], SPAN[1]):
        if not a.is_secondary and a.mapping_quality >= 20:
            recs.setdefault(a.query_name, []).append(a)
    for name, rs in recs.items():
        # the contig's records (winnowmap splits an alignment at large differences) must reach both ends of SPAN and
        # run collinear: same strand, query order following reference order
        rs.sort(key=lambda x: x.reference_start)
        if rs[0].reference_start > SPAN[0] or max(x.reference_end for x in rs) < SPAN[1]:
            continue
        if len({x.is_reverse for x in rs}) > 1:
            continue
        q = [x.query_alignment_start if not x.is_reverse else -x.query_alignment_end for x in rs]
        out["contigs"] += 1
        pairs = {}
        for x in rs:
            seq = x.query_sequence
            if seq is None:
                continue
            for qp, rp in x.get_aligned_pairs(matches_only=True):
                if SPAN[0] <= rp <= SPAN[1]:
                    pairs[rp] = seq[qp]
        cov = sum(1 for s_, e in RHD_EXONS for p in range(s_, e + 1) if p - 1 in pairs)
        tot = sum(e - s_ + 1 for s_, e in RHD_EXONS)
        out["rhd"] = "present" if cov >= 0.9 * tot else ("absent" if cov < 0.1 * tot else "partial")
        bases = {n: pairs.get(p - 1, "-") for n, (p, _, _) in RHCE_C_SITES.items()}
        cl = {n: (b_ == RHCE_C_SITES[n][2]) for n, b_ in bases.items()}
        cc = {n: (b_ == RHCE_C_SITES[n][1]) for n, b_ in bases.items()}
        others = [n for n in RHCE_C_SITES if n != 307]
        if cl[307] and sum(cl[n] for n in others) >= 3:
            out["c"] = "C"
        elif not any(cl.values()) and cc[307]:
            out["c"] = "c"
        else:
            out["c"] = "other"
        out["bases"] = "".join(bases[n] for n in sorted(bases))
        if q != sorted(q):  # records out of order on the contig: a rearrangement, no truth
            out["rhd"], out["c"] = "unknown", "unknown"
    if out["contigs"] != 1:  # none spans the region, or more than one does: no truth
        out["rhd"], out["c"] = "unknown", "unknown"
    return out


def one(args):
    sample, hap, url = args
    return sample, hap, haplotype(url)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--index", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--jobs", type=int, default=8)
    a = ap.parse_args(argv)
    want = {x.strip() for x in open(a.samples) if x.strip()}
    todo = []
    for r in csv.DictReader(open(a.index)):
        if r["sample_id"] in want:
            todo.append((r["sample_id"], r["haplotype"], r["location"].replace("s3://human-pangenomics/", S3)))
    with multiprocessing.Pool(a.jobs) as p, open(a.out, "w") as f:
        f.write("sample\thaplotype\tcontigs\trhd\trhce_c\tbases_150_178_201_203_307\n")
        for s, h, o in p.imap_unordered(one, todo):
            f.write(f"{s}\t{h}\t{o['contigs']}\t{o['rhd']}\t{o['c']}\t{o['bases']}\n")
            f.flush()


if __name__ == "__main__":
    main()
