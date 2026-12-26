#!/usr/bin/env python3
"""Couple (reproductive) carrier screening from the findings tables of two exome reports.

Each partner's "Clinical findings (table)" of the clinical report (wes_clinical_report >= 0.13) lists their pathogenic
and likely pathogenic variants and their automated ACMG classes. This tool finds:
  * autosomal recessive genes where both partners carry a pathogenic or likely pathogenic allele: 1 in 4 risk per
    pregnancy of an affected child (1 in 2 if a partner already has two alleles);
  * X-linked genes where the female partner carries one: 1 in 2 sons affected, 1 in 2 daughters carriers;
  * genes where one partner is a carrier, with the other partner's chance of being an undetected carrier: the
    population carrier frequency of the gene (data/build_carrier_genes.py) times the share of carriers an exome
    misses (--miss), so that targeted follow-up can be offered where it matters;
  * for each, whether the condition is treatable: on the US newborn screening panel (RUSP) or scored by ClinGen's
    pediatric actionability curation (effectiveness of intervention 2 or 3).
High-confidence CNV deletions in the reports (exons of a recessive gene) count as carrier alleles too.

    wes_couple.py --a A.tsv --b B.tsv --carrier-genes carrier_genes.tsv --html couple.html --tsv couple.tsv
        [--a-name NAME] [--b-name NAME] [--a-sex male|female] [--b-sex male|female] [--miss 0.1]

Standard library only.
"""
import argparse
import csv
import datetime
import html
import re
import sys

VERSION = "0.4.0"
PLP_ACMG = ("pathogenic", "likely pathogenic")
SKIP_CATS = ("report_meta", "pgx", "pgx_pharmcat", "apoe", "low_penetrance", "clinvar_association",
             "clinvar_drug_response", "mito_candidate", "phenotype_match")


def esc(x):
    return html.escape(str(x), quote=True)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load_genes(path):
    out = {}
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out[r["gene"]] = r
    return out


GROUP_NAMES = {"afr": "African / African American", "amr": "Admixed American", "asj": "Ashkenazi Jewish", "eas": "East Asian",
               "fin": "Finnish", "mid": "Middle Eastern", "nfe": "non-Finnish European", "sas": "South Asian"}


def own_rate(gene_row, groups):
    """(carrier frequency, upper bound only?, group) for a person whose gnomAD group is one of `groups` (the report's
    ancestry_groups: one when confident, else the groups with a share of 5 % or more, of which the highest counts)."""
    t = dict(x.split(":", 1) for x in (gene_row.get("group_carrier_freq") or "").split(";") if ":" in x)
    r = [(float(t[g].lstrip("<")), t[g].startswith("<"), g) for g in groups if g in t]
    seen = [x for x in r if not x[1]]
    if seen or not r:
        return max(seen) if seen else None
    q, _, g = max(r)  # too few carriers seen in any of the groups: the bound, but not above the highest group's frequency
    return min(q, fnum(gene_row.get("carrier_freq_max_group")) or q), True, g


def is_plp(r):
    """A pathogenic or likely pathogenic allele: ClinVar P/LP (not conflicting, not low penetrance/risk factor) or the
    report's automated class P/LP. Low-confidence calls count too (the result then says to confirm them): carrier
    screening must not drop an allele in a paralogous gene (HBA2, VWF, CHEK2, NEB...) only because short reads are
    unreliable there."""
    cv = r.get("clinvar", "")
    clin = "athogenic" in cv and "onflicting" not in cv and not re.search(r"low_penetrance|risk_factor", cv)
    auto = r.get("acmg_class", "") in PLP_ACMG
    return clin or auto


def leans(r):
    """A ClinVar conflict that most laboratories call pathogenic (report >= 0.56.0): a carrier allele to confirm."""
    return r.get("category") == "clinvar_leans_pathogenic"


def partner_alleles(path, genes):
    """gene -> [allele dict] for one partner; and the report's meta rows."""
    meta, alleles = {}, {}
    with open(path, encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    seen = set()
    for r in rows:
        cat = r.get("category", "")
        if cat == "report_meta":
            meta[r["gene"]] = r.get("note", "")
            continue
        if cat in SKIP_CATS or cat.startswith("change_"):
            continue
        if cat.startswith("cnv_"):
            if cat not in ("cnv_pathogenic", "cnv_likely_pathogenic", "cnv_high_confidence") or "DEL" not in r["genotype"]:
                continue
            for g in r["gene"].split(","):
                if g in genes and {"AR", "XL"} & set(genes[g]["moi"].split(",")):
                    k = (g, "cnv", r["chrom"], r["pos"])
                    if k not in seen:
                        seen.add(k)
                        alleles.setdefault(g, []).append({"name": f"deletion {r['chrom']}:{r['pos']} ({r['genotype']})",
                                                          "zyg": "het", "evidence": "CNV " + cat[4:], "key": k})
            continue
        g = r.get("gene", "")
        if not g or g not in genes or not r.get("pos") or not (is_plp(r) or leans(r)):
            continue
        k = (g, r["chrom"], r["pos"], r["ref"], r["alt"])
        if k in seen:
            continue
        seen.add(k)
        ev = []
        if "athogenic" in r.get("clinvar", ""):
            ev.append("ClinVar " + r["clinvar"].replace("_", " ") + (f" ({r['clinvar_review']})" if r.get("clinvar_review") else ""))
        if r.get("acmg_class"):
            ev.append(f"automated {r['acmg_class']} ({r.get('acmg_codes', '')})")
        if leans(r):
            counts = r.get("note", "").split(" (ClinVar submissions)")[0]
            ev.append(("CONFIRM: " if not is_plp(r) else "") + "ClinVar laboratories disagree, most say pathogenic (" + counts + ")")
        zyg = "hom" if r.get("genotype", "") in ("1/1", "1|1") else "het"
        if r.get("confidence", "high").startswith("low"):
            ev.append("CONFIRM: " + r["confidence"][5:] + " (low-confidence call)")
        alleles.setdefault(g, []).append({"name": (r.get("hgvs_p") or r.get("hgvs_c") or f"{r['chrom']}:{r['pos']}"),
                                          "zyg": zyg, "evidence": "; ".join(ev), "key": k, "lean": leans(r) and not is_plp(r),
                                          "refseq": r.get("hgvs_refseq", ""), "gnomad": r.get("gnomad_af", "")})
    return alleles, meta


def treatable(gene_row):
    nbs = gene_row.get("newborn_screening", "")
    act = gene_row.get("actionability", "")
    eff = [int(m) for m in re.findall(r"(?:^|; )([0-3])[A-E]", act)]
    if nbs:
        return f"yes: newborn screening ({nbs})"
    if eff and max(eff) >= 2:
        return f"yes: ClinGen pediatric actionability, effectiveness {max(eff)} of 3"
    if eff:
        return "limited: ClinGen pediatric actionability, effectiveness " + str(max(eff))
    return ""


#  Copy-number results of the reports (wes_smn, wes_hba). Each partner's copies are split into the two chromosomes
#  (haplotypes) they can pass on; a child gets one from each partner.
SMN_RESIDUAL = (("pan-ethnic", 527), ("Caucasian", 834), ("Ashkenazi Jewish", 611), ("Asian", 806), ("Hispanic", 579),
                ("Asian Indian", 443), ("African American", 130))
#  Sugarman et al. 2012 (Eur J Hum Genet 20:27-32, doi:10.1038/ejhg.2011.134, table 3; 68,471 people tested by qPCR):
#  the chance that a person with two SMN1 copies is still a carrier (SMN1 '2+0' or an SMN1 point mutation); three or
#  more copies: 1 in 4,200 (African American) to 1 in 5,600.


def cn_results(rows):
    """SMN1 copies and alpha-globin genes from one partner's findings rows -> {"smn": ..., "hba": ...}; a key is
    missing when the report did not count the genes."""
    out = {}
    for r in rows:
        cat, gt = r.get("category", ""), r.get("genotype", "")
        if cat in ("smn_absent", "smn_carrier", "smn_copy_number"):
            m = re.match(r"(\d+)", gt)
            if m:
                out["smn"] = {"copies": int(m.group(1)), "text": "SMN1 " + gt}
        elif cat in ("hba_disease", "hba_trait", "hba_carrier", "hba_copy_number"):
            m = re.match(r"(\d+)", gt)
            if m:
                out["hba"] = {"genes": int(m.group(1)), "cis": "(cis)" in gt, "text": gt}
    return out


def smn_haplotypes(c):
    """SMN1 copies on the two chromosomes; two copies are read as 1+1 (the '2+0' silent carrier cannot be seen)."""
    return {0: (0, 0), 1: (0, 1), 2: (1, 1)}.get(c, (1, c - 1))


def hba_haplotypes(n, cis):
    """Alpha-globin genes on the two chromosomes: aa = 2, -a = 1, -- = 0, aaa = 3. Two genes without HBQ1 deleted
    are read as -a/-a (trans); the cis form (--/aa) is then possible but not shown."""
    if n == 2:
        return (0, 2) if cis else (1, 1)
    return {0: (0, 0), 1: (0, 1), 3: (1, 2), 4: (2, 2)}.get(n, (2, 3))


def child_risk(ha, hb, k):
    """Chance that a child gets k genes in all (one chromosome from each partner)."""
    return sum(1 for x in ha for y in hb if x + y == k) / 4


def fmt_frac(p):
    return {0.25: "1 in 4", 0.5: "1 in 2", 0.75: "3 in 4", 1.0: "every child"}.get(p, f"{p:.2f}")


def cn_couple(CN, name, genes):
    """Couple results for SMN1 (spinal muscular atrophy) and the alpha-globin genes (Hb Bart's hydrops fetalis, HbH
    disease) -> list of (category, gene, partner, alleles, risk, residual, treatable, condition, detail)."""
    out = []
    sma = genes.get("SMN1", {})
    a, b = CN["A"].get("smn"), CN["B"].get("smn")
    if a and b:
        p = child_risk(smn_haplotypes(a["copies"]), smn_haplotypes(b["copies"]), 0)
        txt = f"{name['A']}: {a['text']} | {name['B']}: {b['text']}"
        if p:
            out.append(("both_carriers", "SMN1", "A+B", txt, fmt_frac(p), "", treatable(sma),
                        "Spinal muscular atrophy (no SMN1 in the child)", ""))
        else:
            for p1, p2 in (("A", "B"), ("B", "A")):
                me, other = CN[p1]["smn"], CN[p2]["smn"]
                if me["copies"] <= 1 and other["copies"] == 2:
                    out.append(("one_carrier", "SMN1", p1, txt, "", f"{1 / 130:.3g}", treatable(sma),
                                "Spinal muscular atrophy",
                                f"{name[p2]} has two SMN1 copies: still a carrier ('2+0' or a point mutation) with a "
                                "chance of " + ", ".join(f"1 in {n:,} ({g})" for g, n in SMN_RESIDUAL)
                                + " (Sugarman et al. 2012); the couple's risk is that chance x "
                                + ("1/4" if me["copies"] == 1 else "1/2")))
                elif me["copies"] <= 1:
                    out.append(("one_carrier", "SMN1", p1, txt, "", "", treatable(sma), "Spinal muscular atrophy",
                                f"{name[p2]} has {other['copies']} SMN1 copies: a carrier chance of about 1 in 4,200 to 1 in 5,600 "
                                "(Sugarman et al. 2012)"))
    else:
        for p in "AB":
            q = "B" if p == "A" else "A"
            if CN[p].get("smn", {}).get("copies", 9) <= 1 and not CN[q].get("smn"):
                out.append(("one_carrier", "SMN1", p, f"{name[p]}: {CN[p]['smn']['text']}", "", "", treatable(sma),
                            "Spinal muscular atrophy", f"{name[q]}'s SMN1 copies were not counted: test them (SMA "
                            "carriers are 1 in 47 to 1 in 72 people, Sugarman et al. 2012)"))
    a, b = CN["A"].get("hba"), CN["B"].get("hba")
    hb = genes.get("HBA2", genes.get("HBA1", {}))
    if a and b:
        ha, hb_ = hba_haplotypes(a["genes"], a["cis"]), hba_haplotypes(b["genes"], b["cis"])
        txt = f"{name['A']}: {a['text']} | {name['B']}: {b['text']}"
        bart, hbh = child_risk(ha, hb_, 0), child_risk(ha, hb_, 1)
        for p, cond in ((bart, "Hb Bart's hydrops fetalis (no alpha-globin gene in the child)"),
                        (hbh, "HbH disease (one alpha-globin gene in the child)")):
            if p:
                out.append(("both_carriers", "HBA1/HBA2", "A+B", txt, fmt_frac(p), "", treatable(hb), cond, ""))
        # two genes without HBQ1 deleted are taken as -a/-a, but a --/aa whose HBQ1 estimate stayed high reads the same:
        # when the partner carries a deletion and cis would raise the risk, the couple is listed to confirm (README
        # section 7: on the tuning pairs it found 2 of 3 Hb Bart's and 48 of 60 HbH couples the calls missed)
        for p1, p2 in (("A", "B"), ("B", "A")):
            me, other = CN[p1]["hba"], CN[p2]["hba"]
            if me["genes"] == 2 and not me["cis"] and other["genes"] < 4:
                hp = hba_haplotypes(other["genes"], other["cis"])
                worst, hbh2 = child_risk((0, 2), hp, 0), child_risk((0, 2), hp, 1)
                if worst > bart or hbh2 > hbh:
                    out.append(("both_carriers_confirm", "HBA1/HBA2", "A+B", txt,
                                (f"{fmt_frac(worst)} Hb Bart's" if worst > bart else f"{fmt_frac(hbh2)} HbH disease"),
                                "", treatable(hb), "Alpha-thalassaemia, if the two genes are on one chromosome",
                                f"{name[p1]}'s two genes were read as -a/-a (HBQ1 not called deleted); if they are --/aa "
                                "the risk is higher: test by gap-PCR or MLPA"))
        if not bart and not hbh:
            for p1, p2 in (("A", "B"), ("B", "A")):
                me = CN[p1]["hba"]
                if me["genes"] < 4:
                    out.append(("one_carrier", "HBA1/HBA2", p1, txt, "", "", treatable(hb), "Alpha-thalassaemia",
                                f"{name[p2]}: {CN[p2]['hba']['genes']} alpha-globin genes; no child of this couple "
                                "can have fewer than two genes"))
                    break
    else:
        for p in "AB":
            q = "B" if p == "A" else "A"
            if CN[p].get("hba", {}).get("genes", 4) < 4 and not CN[q].get("hba"):
                out.append(("one_carrier", "HBA1/HBA2", p, f"{name[p]}: {CN[p]['hba']['text']}", "", "", treatable(hb),
                            "Alpha-thalassaemia", f"{name[q]}'s alpha-globin genes were not counted: test them "
                            "(blood count, haemoglobin analysis, gap-PCR)"))
    return out


def fmt_p(p):
    return "—" if p is None else (f"1 in {round(1 / p):,}" if p > 0 else "0")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--a", required=True, help="findings TSV of partner A")
    ap.add_argument("--b", required=True, help="findings TSV of partner B")
    ap.add_argument("--a-name")
    ap.add_argument("--b-name")
    ap.add_argument("--a-sex", choices=("male", "female"))
    ap.add_argument("--b-sex", choices=("male", "female"))
    ap.add_argument("--carrier-genes", required=True, help="data/build_carrier_genes.py table")
    ap.add_argument("--miss", type=float, default=0.10,
                    help="share of carriers an exome misses (CNVs, deep-intronic, repeats; default 0.10)")
    ap.add_argument("--html", required=True)
    ap.add_argument("--tsv", required=True)
    a = ap.parse_args(argv)
    genes = load_genes(a.carrier_genes)
    A, ma = partner_alleles(a.a, genes)
    B, mb = partner_alleles(a.b, genes)
    name = {"A": a.a_name or ma.get("sample", "partner A"), "B": a.b_name or mb.get("sample", "partner B")}
    sex = {"A": a.a_sex or ma.get("sex", ""), "B": a.b_sex or mb.get("sex", "")}
    for p in "AB":
        if sex[p] not in ("male", "female"):
            sex[p] = ""
    grps = {p: [x for x in m.get("ancestry_groups", "").split(",") if x] for p, m in (("A", ma), ("B", mb))}
    P = {"A": A, "B": B}

    def basis(p, g):
        """The alleles a result rests on: a disputed one (lean) counts only where the partner has no other."""
        return [x for x in P[p].get(g, []) if not x.get("lean")] or P[p].get(g, [])
    couple, xl, single = [], [], []
    for g in sorted(set(A) | set(B)):
        gr = genes[g]
        moi = set(gr["moi"].split(","))
        if "XL" in moi:
            for p in "AB":
                if g in P[p] and sex[p] == "female":
                    xl.append((g, p))
                elif g in P[p] and sex[p] == "male":
                    xl.append((g, p))
        if "AR" in moi:
            if g in A and g in B:
                two = any(len(basis(p, g)) > 1 or basis(p, g)[0]["zyg"] == "hom" for p in "AB")
                same = {x["key"] for x in A[g]} & {x["key"] for x in B[g]}
                rare_same = [k for k in same if (fnum(next(x["gnomad"] for x in A[g] if x["key"] == k)) or 0) < 1e-4]
                if rare_same:
                    for p in "AB":
                        for x in P[p][g]:
                            if x["key"] in rare_same:
                                x["evidence"] += ("; CHECK: the same allele, absent or < 0.01 % in gnomAD, in both "
                                                  "partners: a recurrent artefact of the assay, or relatedness")
                couple.append((g, "1 in 2" if two else "1 in 4"))
            else:
                p = "A" if g in A else "B"
                cf = fnum(gr["carrier_freq_max_group"])
                cfo = fnum(gr["carrier_freq"])
                own = own_rate(gr, grps["B" if p == "A" else "A"])  # the other partner's group
                resid = None if gr.get("undercounted") else (own[0] if own else cf or 0) * a.miss
                single.append((g, p, cfo, cf, gr["max_group"], resid, own))
    single.sort(key=lambda x: -x[5] if x[5] is not None else -1)

    # a couple risk resting on a low-confidence call or on the identical rare allele in both partners is shown
    # separately: confirm it before counselling
    def doubtful(g):
        return any(("CONFIRM" in x["evidence"] or "CHECK" in x["evidence"]) for p in "AB" for x in basis(p, g))
    def leaning_only(g, p):
        """Does the X-linked result of partner p rest only on ClinVar conflicts that lean pathogenic?"""
        return all(x.get("lean") for x in P[p][g])
    xl_confirm = {x for x in xl if leaning_only(*x)}
    confirm = [c for c in couple if doubtful(c[0])]
    couple = [c for c in couple if not doubtful(c[0])]
    CN = {}
    for p, path in (("A", a.a), ("B", a.b)):
        with open(path, encoding="utf-8") as f:
            CN[p] = cn_results(csv.DictReader(f, delimiter="\t"))
    cnr = cn_couple(CN, name, genes)
    cn_risky = [r for r in cnr if r[0] == "both_carriers"]
    today = datetime.date.today().isoformat()
    out = [f"<!doctype html><html><head><meta charset='utf-8'><title>Couple carrier screening: {esc(name['A'])} and "
           f"{esc(name['B'])}</title><style>body{{font-family:-apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;"
           "margin:24px auto;max-width:1100px;color:#1d2430;line-height:1.45;padding:0 16px}table{border-collapse:collapse;"
           "width:100%;font-size:.88em;margin:8px 0 14px}th,td{border:1px solid #d8dee8;padding:4px 6px;text-align:left;"
           "vertical-align:top}th{background:#eef2f7}.box{border:1px solid #d8dee8;border-radius:8px;padding:12px 16px;"
           "background:#f7f9fc}.alert{border-color:#d9534f;background:#fdf1f0}.small{font-size:.85em;color:#5b6576}"
           "@media print{body{max-width:none;font-size:9pt}tr{break-inside:avoid}}</style></head><body>",
           f"<h1>Couple carrier screening</h1><p class='small'>{esc(name['A'])} ({esc(sex['A'] or 'sex unknown')}) and "
           f"{esc(name['B'])} ({esc(sex['B'] or 'sex unknown')}) &middot; {today} &middot; wes_couple {VERSION}</p>"]
    risky = couple + [x for x in xl if sex[x[1]] == "female" and x not in xl_confirm] + cn_risky
    out.append(f"<div class='box{' alert' if risky else ''}'><b>{len(couple)}</b> autosomal recessive gene(s) where both "
               f"partners carry a pathogenic allele"
               + (f" (and {len(confirm)} more to confirm first: a low-confidence call, a disputed ClinVar class or the same rare allele in both)"
                  if confirm else "") + f"; <b>{len([x for x in xl if sex[x[1]] == 'female' and x not in xl_confirm])}</b> X-linked "
               f"gene(s) carried by the female partner"
               + (f" (and {len([x for x in xl_confirm if sex[x[1]] == 'female'])} to confirm first)"
                  if any(sex[x[1]] == "female" for x in xl_confirm) else "") + f"; {len(single)} gene(s) carried by one partner only"
               + "; <b>" + str(len(cn_risky)) + "</b> risk(s) from gene copy numbers (spinal muscular atrophy, "
               "alpha-thalassaemia).</div>")

    def alle(p, g):
        return "<br>".join(esc(f"{x['name']} ({x['zyg']})") + f"<br><span class='small'>{esc(x['evidence'])}</span>"
                           for x in P[p].get(g, [])) or "<span class='small'>none found</span>"
    out.append("<h2>1. Autosomal recessive: both partners carriers</h2>")
    rows = []
    for g, risk in couple:
        gr = genes[g]
        rows.append(f"<tr><td><b>{esc(g)}</b><br><span class='small'>{esc(gr['conditions'])}</span></td><td>{alle('A', g)}</td>"
                    f"<td>{alle('B', g)}</td><td><b>{risk}</b> per pregnancy</td><td>{esc(treatable(gr)) or '—'}</td></tr>")
    out.append("<table><tr><th>Gene, condition</th><th>" + esc(name["A"]) + "</th><th>" + esc(name["B"])
               + "</th><th>Risk of an affected child</th><th>Treatable</th></tr>" + "".join(rows) + "</table>"
               if rows else "<p class='small'>None.</p>")
    if confirm:
        out.append("<h3>To confirm before counselling</h3><p class='small'>One allele is a low-confidence call "
                   "(paralogous gene, low allele fraction, repeat) or both partners carry the same allele that is absent "
                   "or very rare in gnomAD, the signature of a recurrent artefact of the assay: confirm it by an "
                   "orthogonal method first. Or ClinVar's laboratories disagree on an allele and most call it pathogenic: "
                   "have its submissions reviewed first.</p>")
        out.append("<table><tr><th>Gene, condition</th><th>" + esc(name["A"]) + "</th><th>" + esc(name["B"])
                   + "</th><th>Risk if confirmed</th><th>Treatable</th></tr>" + "".join(
                       f"<tr><td><b>{esc(g)}</b><br><span class='small'>{esc(genes[g]['conditions'])}</span></td><td>"
                       f"{alle('A', g)}</td><td>{alle('B', g)}</td><td>{risk} per pregnancy</td><td>"
                       f"{esc(treatable(genes[g])) or '—'}</td></tr>" for g, risk in confirm) + "</table>")
    out.append("<h2>2. X-linked</h2>")
    rows = []
    for g, p in xl:
        gr = genes[g]
        risk = ("1 in 2 sons affected, 1 in 2 daughters carriers" if sex[p] == "female" else
                "the partner is hemizygous (possibly affected); all daughters will be carriers")
        if (g, p) in xl_confirm:
            risk = "to confirm first (ClinVar laboratories disagree); if pathogenic: " + risk
        rows.append(f"<tr><td><b>{esc(g)}</b><br><span class='small'>{esc(gr['conditions'])}</span></td><td>"
                    f"{esc(name[p])} ({esc(sex[p])})</td><td>{alle(p, g)}</td><td>{risk}</td><td>{esc(treatable(gr)) or '—'}</td></tr>")
    out.append("<table><tr><th>Gene, condition</th><th>Carrier</th><th>Allele</th><th>Risk</th><th>Treatable</th></tr>"
               + "".join(rows) + "</table>" if rows else "<p class='small'>None.</p>")
    out.append(f"<h2>3. One partner a carrier</h2><p class='small'>The other partner's chance of being an undetected carrier "
               f"= the gene's carrier frequency (gnomAD v4.1 and ClinVar) &times; the share of carriers an exome misses ({a.miss:.0%}). The couple's risk is then that chance "
               f"&times; 1/4. Genes with a carrier frequency &ge; 1/200 (ACMG 2021 tier 3) first. "
               + " ".join(f"For {esc(name[p])} the frequency of the " + (
                   "gnomAD group closest in genetic ancestry is used (" + esc(GROUP_NAMES.get(grps[p][0], grps[p][0])) + ")."
                   if len(grps[p]) == 1 else "highest of the reference groups that their DNA resembles is used (" + esc(", ".join(
                       GROUP_NAMES.get(x, x) for x in grps[p])) + ").") if grps[p] else
                   f"The genetic ancestry of {esc(name[p])} is not known: the most affected group is used, an upper bound."
                   for p in "AB") + "</p>")
    rows = []
    for g, p, cfo, cf, grp, resid, own in single:
        gr = genes[g]
        rows.append(f"<tr><td><b>{esc(g)}</b>{' (tier 3)' if gr.get('tier3') else ''}<br><span class='small'>"
                    f"{esc(gr['conditions'])}</span></td><td>{esc(name[p])}</td><td>{alle(p, g)}</td>"
                    f"<td>{fmt_p(cfo)} overall; most affected group {fmt_p(cf)} ({esc(grp.upper())})"
                    + (f"<br><b>partner's group ({esc(own[2].upper())}): {'less than ' if own[1] else ''}{fmt_p(own[0])}</b>" if own else "")
                    + f"</td><td>{fmt_p(resid) if resid is not None else 'not given: usual carrier alleles not in the frequency data (' + esc(gr['undercounted']) + '); test the partner directly'}</td>"
                    f"<td>{fmt_p(resid / 4) if resid else '—'}</td><td>{esc(treatable(gr)) or '—'}</td></tr>")
    out.append("<table><tr><th>Gene, condition</th><th>Carrier</th><th>Allele</th><th>Carrier frequency</th><th>Other "
               "partner: residual carrier chance</th><th>Couple risk</th><th>Treatable</th></tr>" + "".join(rows)
               + "</table>" if rows else "<p class='small'>None.</p>")
    out.append("<h2>4. Gene copy numbers: spinal muscular atrophy and alpha-thalassaemia</h2><p class='small'>From the "
               "SMN1 copies (wes_smn) and alpha-globin gene count (wes_hba) in each report. Each partner passes one "
               "chromosome 5 and one chromosome 16 to a child: SMN1 copies are read as split evenly between the two "
               "chromosomes (a '2+0' carrier looks like two copies), alpha-globin genes as aa (2), -a (1) or -- (0) per "
               "chromosome, two genes as -a/-a unless HBQ1 is deleted too (--/aa, cis). Confirm any result by MLPA, "
               "qPCR or gap-PCR before counselling.</p>")
    seen = {p: [k for k in ("smn", "hba") if k in CN[p]] for p in "AB"}
    out.append("<p class='small'>" + "; ".join(
        f"{esc(name[p])}: " + (", ".join(esc(CN[p][k]["text"]) for k in seen[p]) or "not counted") for p in "AB")
        + ".</p>")
    if cnr:
        out.append("<table><tr><th>Gene, condition</th><th>Result</th><th>Partners</th><th>Risk of an affected child"
                   "</th><th>Treatable</th></tr>" + "".join(
                       f"<tr><td><b>{esc(g)}</b><br><span class='small'>{esc(cond)}</span></td><td>"
                       + {"both_carriers": "<b>both partners carriers</b>", "both_carriers_confirm": "to confirm",
                          "one_carrier": "one partner a carrier"}[cat]
                       + f"</td><td>{esc(txt)}" + (f"<br><span class='small'>{esc(detail)}</span>" if detail else "")
                       + f"</td><td>{(esc(risk) + ' per pregnancy') if risk else '—'}</td><td>{esc(tr) or '—'}</td></tr>"
                       for cat, g, p, txt, risk, resid, tr, cond, detail in cnr) + "</table>")
    else:
        both = [k for k in ("smn", "hba") if k in CN["A"] and k in CN["B"]]
        out.append("<p class='small'>"
                   + ("No couple risk from " + " or ".join({"smn": "SMN1", "hba": "the alpha-globin genes"}[k] for k in both)
                      + " (counted in both partners). " if both else "")
                   + "".join({"smn": "SMN1", "hba": "Alpha-globin genes"}[k] + " not counted in both partners: no "
                             "couple risk can be stated; test them if needed. " for k in ("smn", "hba") if k not in both)
                   + "</p>")
    out.append("<h2>5. Methods and limits</h2><ul class='small'>"
               "<li>Carrier alleles: ClinVar pathogenic/likely pathogenic (not conflicting, not low-penetrance or risk "
               "factor) or the report's automated P/LP class, high-confidence calls; high-confidence CNV deletions of a "
               "recessive gene's exons. Alleles that ClinVar lists as conflicting count, marked CONFIRM, when more "
               "laboratories call them pathogenic than uncertain and none benign (report 0.56.0 or later).</li>"
               "<li>Recessive and X-linked genes: ClinGen, Gene2Phenotype and Orphanet curations (moderate or stronger). "
               "Carrier frequencies: 2 &times; summed gnomAD v4.1 frequency of the gene's ClinVar P/LP alleles "
               "(data/build_carrier_genes.py).</li>"
               "<li>SMN1 copies and alpha-globin genes come from the reports (section 4); where a report did not count "
               "them (no kit reference, too few reads) they are not screened. SMN1 '2+0' carriers and cis alpha-globin "
               "deletions that spare HBQ1 are not seen.</li>"
               "<li>Not detected by an exome: FMR1 repeats (fragile X), CYP21A2 and other pseudogene-rich genes, "
               "deep-intronic variants. Couples may need dedicated tests for these.</li>"
               "<li>Risk figures assume the variants are pathogenic and fully penetrant; variants of uncertain "
               "significance are not listed. Genetic counselling is needed before acting on the results.</li></ul>")
    out.append("</body></html>")
    with open(a.html, "w", encoding="utf-8") as f:
        f.write("\n".join(out))
    with open(a.tsv, "w", encoding="utf-8", newline="\n") as f:
        f.write("category\tgene\tpartner\talleles\trisk\tcarrier_freq\tresidual\ttreatable\tconditions\n")
        for g, risk in couple:
            f.write("\t".join(["both_carriers", g, "A+B", " | ".join(x["name"] for p in "AB" for x in P[p][g]), risk, "",
                               "", treatable(genes[g]), genes[g]["conditions"]]) + "\n")
        for g, risk in confirm:
            f.write("\t".join(["both_carriers_confirm", g, "A+B", " | ".join(x["name"] for p in "AB" for x in P[p][g]),
                               risk, "", "", treatable(genes[g]), genes[g]["conditions"]]) + "\n")
        for g, p in xl:
            f.write("\t".join(["x_linked_confirm" if (g, p) in xl_confirm else "x_linked", g, p, " | ".join(x["name"] for x in P[p][g]),
                               "1 in 2 sons" if sex[p] == "female" else "daughters carriers", "", "",
                               treatable(genes[g]), genes[g]["conditions"]]) + "\n")
        for g, p, cfo, cf, grp, resid, own in single:
            f.write("\t".join(["one_carrier", g, p, " | ".join(x["name"] for x in P[p][g]), "", f"{own[0] if own else cf or 0:.3g}",
                               f"{resid:.3g}" if resid is not None else "not given", treatable(genes[g]), genes[g]["conditions"]]) + "\n")
        for cat, g, p, txt, risk, resid, tr, cond, detail in cnr:
            f.write("\t".join(x.replace("\t", " ") for x in (cat, g, p, txt, risk, "", resid, tr,
                                                             cond + ("; " + detail if detail else ""))) + "\n")
    print(f"{len(couple)} shared recessive genes ({len(confirm)} more to confirm), {len(xl)} X-linked, {len(single)} "
          f"single-carrier genes, {len(cn_risky)} copy-number couple risks", file=sys.stderr)


if __name__ == "__main__":
    main()
