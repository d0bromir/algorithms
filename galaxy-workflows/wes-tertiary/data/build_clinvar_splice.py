#!/usr/bin/env python3
"""ClinVar pathogenic and likely pathogenic SNVs in splice motifs, with their SpliceAI event, for PS1 on splicing
(tools/wes_clinical_report/splice_ps1.py; ROADMAP item 40). Two steps around one SpliceAI run:

    build_clinvar_splice.py select clinvar.GRCh38.vcf.gz utr_models.tsv.gz genome.fa.fai sites.vcf [previous.tsv.gz]
    spliceai -I sites.vcf -O scored.vcf -R genome.fa -A grch38 -D 50 -M 0        (split it to run in parallel)
    build_clinvar_splice.py table scored.vcf clinvar.GRCh38.vcf.gz utr_models.tsv.gz clinvar_splice.tsv.gz [previous.tsv.gz]

With the table of an earlier ClinVar release its SpliceAI events are reused and only new variants are scored (a full run
is about 44,000 variants, over an hour on 128 cores; install.sh data does both).

Kept: SNVs with >= 1 star, not conflicting, in a donor or acceptor motif of a MANE Select transcript; exonic ones only
when ClinVar's consequence is synonymous (a missense or nonsense variant may be pathogenic through the protein).
"Pathogenic/Likely_pathogenic" is written as LP."""
import gzip
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import splice_ps1  # noqa: E402
import utr  # noqa: E402

STARS = {"criteria_provided,_single_submitter": 1, "criteria_provided,_multiple_submitters,_no_conflicts": 2,
         "reviewed_by_expert_panel": 3, "practice_guideline": 4}
CLASS = {"Pathogenic": "P", "Likely_pathogenic": "LP", "Pathogenic/Likely_pathogenic": "LP"}


def exonic_ok(mc):
    return "synonymous_variant" in mc and not any(x in mc for x in ("missense", "nonsense", "stop_", "start_", "initiator"))


def rows(clinvar, models):
    mot = splice_ps1.motifs(utr.load_models(models).values())
    with gzip.open(clinvar, "rt") as f:
        for line in f:
            if line[0] == "#":
                continue
            c, p, vid, ref, alt, _q, _f, info = line.rstrip("\n").split("\t")[:8]
            if len(ref) != 1 or len(alt) != 1 or alt == "." or (c, int(p)) not in mot:
                continue
            d = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
            cls, st = CLASS.get(d.get("CLNSIG", "").split("|")[0]), STARS.get(d.get("CLNREVSTAT"), 0)
            if not cls or not st:
                continue
            ms = [m for m, _can, exonic in mot[(c, int(p))] if not exonic or exonic_ok(d.get("MC", ""))]
            if ms:
                yield c, int(p), ref, alt, cls, st, vid, ms


def known(path):
    """{variant: SpliceAI event} of an earlier table."""
    return {(c["chrom"], c["pos"], c["ref"], c["alt"]): (c["type"], c["at"], c["delta"])
            for cs in splice_ps1.load(path).values() for c in cs}


def main():
    if sys.argv[1] == "select":
        clinvar, models, fai, out = sys.argv[2:6]
        old = known(sys.argv[6]) if len(sys.argv) > 6 else {}
        n = 0
        with open(out, "w") as f:
            f.write("##fileformat=VCFv4.2\n")
            for line in open(fai):
                c, length = line.split("\t")[:2]
                f.write(f"##contig=<ID={c},length={length}>\n")
            f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            for c, p, ref, alt, _cls, _st, vid, _ms in rows(clinvar, models):
                if (c, p, ref, alt) in old:
                    continue
                f.write(f"{c}\t{p}\t{vid}\t{ref}\t{alt}\t.\t.\t.\n")
                n += 1
        print(f"{n} variants to score, {len(old)} scores of an earlier table")
        return
    scored, clinvar, models, out = sys.argv[2:6]
    ev = known(sys.argv[6]) if len(sys.argv) > 6 else {}
    for line in open(scored):
        if line[0] != "#":
            t = line.rstrip("\n").split("\t")
            sa = next((x[9:] for x in t[7].split(";") if x.startswith("SpliceAI=")), None)
            e = splice_ps1.event(sa, t[4], int(t[1]))
            if e:
                ev[(t[0], int(t[1]), t[3], t[4])] = e
    n = lost = 0
    with gzip.open(out, "wt") as f:
        f.write("#motif\tchrom\tpos\tref\talt\tclass\tstars\tvariation_id\tevent\tevent_pos\tdelta\n")
        for c, p, ref, alt, cls, st, vid, ms in rows(clinvar, models):
            e = ev.get((c, p, ref, alt))
            if not e:
                lost += 1
                continue
            for m in ms:
                f.write("\t".join(map(str, (m, c, p, ref, alt, cls, st, vid, e[0], e[1], f"{e[2]:.2f}"))) + "\n")
                n += 1
    print(f"{n} rows, {lost} variants without a SpliceAI score")


if __name__ == "__main__":
    main()
