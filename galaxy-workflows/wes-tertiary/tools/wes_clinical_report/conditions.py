"""Which of ClinVar's condition names a variant is reported with (ROADMAP item 58).

ClinVar lists every name that any laboratory gave (CLNDN), in no order of importance, with their database numbers
(CLNDISDB). choose() ranks them; MODE A-E are the candidates of the test in README section 7."""
import collections
import csv
import gzip
import re

MODE = "E"  # switched on by decision: right for 79.9 % instead of 32.4 %, the bar fixed beforehand was 80 %; "": ClinVar's order
PLACEHOLDERS = {"not provided", "not specified", "see cases", "inborn genetic diseases", ""}
DRUG_RESPONSE = re.compile(r" response( - |$)", re.I)
RANK = {"Definitive": 4, "Strong": 3, "Moderate": 2, "Supportive": 1}
DISEASE_ID = re.compile(r"(?:MONDO:MONDO|OMIM|Orphanet):")


def placeholder(name):
    return name.lower() in PLACEHOLDERS or bool(DRUG_RESPONSE.search(name))


def parse(clndn, clndisdb=""):
    """[(name, database numbers)] without the placeholders, in ClinVar's order. Names may contain commas."""
    names = [x.replace("_", " ").strip() for x in (clndn or "").split("|")]
    ids = (clndisdb or "").split("|")
    if len(ids) != len(names):
        ids = [""] * len(names)
    return [(n, i) for n, i in zip(names, ids) if not placeholder(n)]


def mondo(ids):
    m = re.search(r"MONDO:MONDO:(\d+)", ids)
    return "MONDO:" + m.group(1) if m else None


def load_gencc(path, without=()):
    """gene -> {MONDO number: (validity rank, number of submitters, curated by ClinGen)}"""
    best, subs = collections.defaultdict(dict), collections.defaultdict(set)
    if not path:
        return {}
    with (gzip.open(path, "rt", encoding="utf-8") if str(path).endswith(".gz") else open(path, encoding="utf-8")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            k, d, s = RANK.get(r["classification_title"]), r.get("disease_curie") or "", r["submitter_title"]
            if k and d and s not in without:
                g = r["gene_symbol"]
                best[g][d] = max(k, best[g].get(d, 0))
                subs[g, d].add(s)
    return {g: {d: (k, len(subs[g, d]), "ClinGen" in subs[g, d]) for d, k in x.items()} for g, x in best.items()}


def choose(conditions, known=None, counts=None, mode=None):
    """The conditions, best first. known: {MONDO: (validity, submitters, ClinGen)} and counts: {MONDO: P/LP variants} of the gene."""
    mode, known, counts = MODE if mode is None else mode, known or {}, counts or {}
    if not mode:
        return list(conditions)

    def key(x):
        m = mondo(x[1])
        v, n, clingen = known.get(m, (0, 0, False))
        return (-v if mode in "BCDE" else 0, -clingen if mode == "E" else 0, -n if mode in "CD" else 0, -counts.get(m, 0) if mode == "D" else 0,
                0 if DISEASE_ID.search(x[1]) else 1)
    return sorted(conditions, key=key)
