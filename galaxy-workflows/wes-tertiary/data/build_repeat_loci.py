#!/usr/bin/env python3
"""Data files of tools/wes_repeats from STRchive (Dashnow lab, MIT; github.com/dashnowlab/STRchive, data/).

strchive_catalog.grch38.json: STRchive's ExpansionHunter catalogue for hg38 with Ensembl chromosome names (1, X).
repeat_loci.tsv: per repeat (ExpansionHunter variant): locus, gene, disease, inheritance, STRchive's normal maximum
and pathogenic minimum (stranger catalogue), and the status the validation gave it (--status, tests/
repeats_eval.py's repeats_eval.json: interpretable / sizes only / not assessable; without it every repeat is
"not assessable"). STRchive's version is recorded in the header.

    build_repeat_loci.py --catalog STRchive-disease-loci.hg38.expansionhunter.json
        --stranger STRchive-disease-loci.hg38.stranger.json --loci STRchive-loci.json [--status repeats_eval.json]
        --version COMMIT --out DIR
"""
import argparse
import json
import os
import re


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for k in ("catalog", "stranger", "loci", "out", "version"):
        ap.add_argument("--" + k, required=True)
    ap.add_argument("--status")
    a = ap.parse_args(argv)
    cat = json.load(open(a.catalog))
    st = {x["LocusId"]: x for x in json.load(open(a.stranger))}
    info = {x["id"]: x for x in json.load(open(a.loci))}
    status = {}
    if a.status:
        for r in json.load(open(a.status)):
            status[r["variant"]] = r["status"].split(" (")[0]
    os.makedirs(a.out, exist_ok=True)
    txt = json.dumps(cat, indent=1)
    open(os.path.join(a.out, "strchive_catalog.grch38.json"), "w").write(re.sub(r'"chr([0-9XYM]+):', r'"\1:', txt))
    n = 0
    with open(os.path.join(a.out, "repeat_loci.tsv"), "w") as f:
        f.write(f"# STRchive {a.version} (MIT): ExpansionHunter repeats, ranges from the stranger catalogue; status from "
                "tests/repeats_eval.py (README section 7)\n#variant\tlocus\tgene\tdisease\tinheritance\tnormal_max\t"
                "pathogenic_min\tstatus\tvalidation\n")
        for x in cat:
            ids = x.get("VariantId") or [x["LocusId"]]
            for vid in (ids if isinstance(ids, list) else [ids]):
                s = st.get(x["LocusId"], {})
                i = info.get(x["LocusId"], {})
                # adjacent repeats of a compound locus (HTT CCG next to CAG): the ranges belong to the first only
                first = vid == (ids[0] if isinstance(ids, list) else ids)
                f.write("\t".join(str(v) for v in (
                    vid, x["LocusId"], s.get("Gene") or i.get("gene", ""), i.get("disease") or s.get("Disease", ""),
                    ",".join(i.get("inheritance") or s.get("InheritanceMode") or []),
                    s.get("NormalMax") if first else "", s.get("PathologicMin") if first else "",
                    status.get(vid, "not assessable"), "")) + "\n")
                n += 1
    print(f"{n} repeats of {len(cat)} loci")


if __name__ == "__main__":
    main()
