"""Antigen-positive shares per 1000 Genomes super-population, exome and genome, from the TSV of
bloodgroup_eval.py score --phenotypes (README section 7, Blood groups)."""
import collections
import sys

SUP = {"GBR": "EUR", "FIN": "EUR", "CEU": "EUR", "IBS": "EUR", "TSI": "EUR", "YRI": "AFR", "LWK": "AFR", "GWD": "AFR",
       "MSL": "AFR", "ESN": "AFR", "ACB": "AFR", "ASW": "AFR", "CHB": "EAS", "JPT": "EAS", "CHS": "EAS", "CDX": "EAS",
       "KHV": "EAS", "MXL": "AMR", "PUR": "AMR", "CLM": "AMR", "PEL": "AMR", "GIH": "SAS", "PJL": "SAS", "BEB": "SAS",
       "STU": "SAS", "ITU": "SAS"}
ANTIGENS = {"RHCE": ["C+", "c+", "E+", "e+"], "KEL": ["K+", "k+"], "FY": ["Fy(a)+", "Fy(b)+"],
            "JK": ["Jk(a)+", "Jk(b)+"], "GYPB": ["S+", "s+"], "RHD": ["RhD negative"], "ABO": ["O", "A", "B", "AB"]}
c = collections.defaultdict(collections.Counter)
for line in open(sys.argv[1]):
    s, pop, sy, e, g = line.rstrip("\n").split("\t")
    if s == "sample" or sy not in ANTIGENS:
        continue
    P = SUP[pop]
    for ag in ANTIGENS[sy]:
        if e not in ("not typed",):
            c[(sy, ag, P)]["n"] += 1
            c[(sy, ag, P)]["exome"] += (e == ag) if sy in ("ABO", "RHD") else ag in e.split()
        if g:
            c[(sy, ag, P)]["gn"] += 1
            c[(sy, ag, P)]["genome"] += (g == ag) if sy in ("ABO", "RHD") else ag in g.split()
print("system\tantigen\t" + "\t".join(f"{p} exome\t{p} genome" for p in ("EUR", "AFR", "EAS", "SAS", "AMR")))
for sy in ANTIGENS:
    for ag in ANTIGENS[sy]:
        row = [sy, ag]
        for P in ("EUR", "AFR", "EAS", "SAS", "AMR"):
            x = c[(sy, ag, P)]
            row += [f"{x['exome'] / x['n']:.2f} ({x['n']})" if x["n"] else "-",
                    f"{x['genome'] / x['gn']:.2f}" if x["gn"] else "-"]
        print("\t".join(row))
