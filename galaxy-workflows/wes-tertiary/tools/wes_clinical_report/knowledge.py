"""How old the knowledge files behind a report are (README, 'Age of the knowledge behind a report').

MANIFEST.tsv of a reference release (install.sh data) lists every file with source, date and number of lines. ClinVar
is published weekly, and several files are made from it: when they are of different dates, one report judges the same
variant by two ClinVar releases.
"""
import csv
import datetime
import gzip
import re

APART = 14  # days between the ClinVar files of one release
OLD = 90    # days from ClinVar's own date to the report
VCF = "clinvar.GRCh38.vcf.gz"
# report argument -> file name in the release
FILES = {
    "gencc": "gencc-submissions.tsv", "constraint": "gnomad.v4.1.constraint_metrics.tsv",
    "hpo_genes": "phenotype_to_genes.txt", "hpo_annotations": "phenotype.hpoa",
    "clingen_dosage": "ClinGen_gene_curation_list_GRCh38.tsv",
    "clingen_regions": "ClinGen_region_curation_list_GRCh38.tsv", "gene_disease": "gene_disease.tsv",
    "clinvar_protein": "clinvar_protein.tsv.gz", "clinvar_sites": "clinvar_sites.tsv.gz",
    "clinvar_splice": "clinvar_splice.tsv.gz", "clinvar_truncation": "clinvar_truncation.tsv.gz",
    "carrier_genes": "carrier_genes.tsv", "vcep_rules": "vcep_rules.tsv", "erepo": "erepo_variants.tsv",
}
CLINVAR = ("clinvar_protein", "clinvar_sites", "clinvar_splice", "clinvar_truncation", "carrier_genes")


def lines_of(path):
    """number of lines of a text file, plain or gzip (Galaxy unpacks .gz tables on upload), a last line without
    line end included"""
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    n, last = 0, b"\n"
    with (gzip.open if gz else open)(path, "rb") as f:
        while chunk := f.read(1 << 20):
            n += chunk.count(b"\n")
            last = chunk[-1:]
    return n + (last != b"\n")


def load(path):
    """{file: row} of a MANIFEST.tsv"""
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if not rows or not {"file", "source", "date"} <= set(rows[0]):
        raise SystemExit(f"{path}: not a MANIFEST.tsv of a reference release (columns file, source, date)")
    return {r["file"]: r for r in rows}


def day(text):
    try:
        return datetime.date.fromisoformat(text)
    except (TypeError, ValueError):
        return None


def released(row):
    """the date of ClinVar behind a file: its release where the source names it, else the day the file was made"""
    m = re.search(r"\((?:ClinVar )?(\d{4}-\d{2}-\d{2})\)", row["source"])
    return day(m.group(1)) if m else day(row["date"])


def check(manifest, given, today):
    """(ClinVar's date or None, [(file, date, source, is it the release's file: True/False/None)], [warnings]).
    given: {report argument: path} of the files this report used"""
    rows, dates, warnings, other = [], {}, [], []
    if VCF in manifest:
        r = manifest[VCF]
        dates[VCF] = released(r)
        rows.append((VCF, dates[VCF], r["source"], None))
    for arg, name in FILES.items():
        if not given.get(arg) or name not in manifest:
            continue
        r = manifest[name]
        want = r.get("lines") or ""
        same = lines_of(given[arg]) == int(want) if want.isdigit() else None
        d = released(r) if arg in CLINVAR else day(r["date"])
        rows.append((name, d, r["source"], same))
        if same is False:
            other.append(name)
        elif arg in CLINVAR:
            dates[name] = d
    if other:
        warnings.append("The list of knowledge files given with this report describes another release: "
                        + ", ".join(other) + (" is" if len(other) == 1 else " are") + " not the listed file"
                        + ("" if len(other) == 1 else "s") + ", so the dates may be wrong.")
    known = {k: d for k, d in dates.items() if d}
    if known and (max(known.values()) - min(known.values())).days > APART:
        warnings.append(f"The ClinVar files behind this report are of different dates ({min(known.values())} to "
                        f"{max(known.values())}): a variant can be judged by two ClinVar releases.")
    cv = known.get(VCF)
    if cv and (today - cv).days > OLD:
        warnings.append(f"ClinVar is of {cv}, {(today - cv).days} days before this report: newer classifications are "
                        "missing.")
    return cv, rows, warnings
