"""The report's automated ACMG classification against ClinVar >= 2-star assertions (README section 7).

    python3 tests/acmg_clinvar_eval.py ANNOTATED.vcf clinvar_truth.tsv REF_DIR [--split tune|holdout|all] [--tsv OUT]
        [--mane MANE.summary.txt.gz] [--gene-disease gene_disease.tsv] [--vcep-rules vcep_rules.tsv]
        [--mave mave_evidence.tsv.gz] [--missense-policy alphamissense|revel|concordant|revel_cadd|cadd]
        [--gnomad-coverage cov.tsv --cov-min X] [--pext pext.tsv --pext-low X --pext-action drop|moderate]

ANNOTATED.vcf is the VCF workflow's annotated_vcf for tests/acmg_clinvar_set.py's pseudo-sample; REF_DIR holds the
reference files install.sh downloads (GenCC, gnomAD constraint, ClinGen dosage, ClinVar residue table, FASTA).
Odd chromosomes (and X) are the tuning half, even chromosomes the held-out half. The classifier never sees CLNSIG
(classification without phenotype terms, so PP4, PM3 and PS2/PM6 are not used). Standard library plus samtools."""
import argparse, collections, os, resource, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
import wes_clinical_report as R

ap = argparse.ArgumentParser()
ap.add_argument("vcf"); ap.add_argument("truth"); ap.add_argument("ref")
ap.add_argument("--split", default="tune"); ap.add_argument("--tsv")
ap.add_argument("--mane", help="MANE summary: classify on MANE transcripts (report >= 0.11)")
ap.add_argument("--gene-disease", help="data/build_gene_disease.py table: curated inheritance and mechanism")
ap.add_argument("--missense-policy", choices=("alphamissense", "revel", "concordant", "revel_cadd", "cadd"),
                help="how AlphaMissense and REVEL are combined (default: the report's MISSENSE_POLICY)")
ap.add_argument("--mave", help="data/build_mavedb.py evidence: calibrated PS3/BS3 (needs --mane for protein matches)")
ap.add_argument("--vcep-keep", default=None, help="comma-separated codes whose strength VCEP caps do not reduce "
                "(default: the report's VCEP_KEEP_STRENGTH; '' = apply all caps)")
ap.add_argument("--gnomad-coverage", help="data/build_gnomad_sites.py coverage runs: PM2 only where gnomAD is covered")
ap.add_argument("--pext", help="data/build_gnomad_sites.py pext runs: no PVS1 in little-expressed exons")
ap.add_argument("--cov-min", type=float, help="COVERAGE_MIN_OVER20 (default: the report's)")
ap.add_argument("--pext-low", type=float, help="PEXT_LOW (default: the report's)")
ap.add_argument("--pext-measure", choices=("mean", "max"), help="PEXT_MEASURE (default: the report's)")
ap.add_argument("--pext-action", choices=("drop", "moderate"), help="PEXT_ACTION (default: the report's)")
ap.add_argument("--utr-models", help="data/build_utr_models.py table: exon skips of canonical splice sites (item 39)")
ap.add_argument("--clinvar-splice", help="data/build_clinvar_splice.py table: PS1 for splicing (item 40; needs --utr-models)")
ap.add_argument("--tolerance", type=float, help="splice_ps1.TOLERANCE (default: the report's)")
ap.add_argument("--pvs1-splice", choices=("tree", "always"), help="PVS1_SPLICE_TREE (default: the report's)")
ap.add_argument("--am-residues", help="data/build_am_residues.py table (item 41); alone, only adds the scores to --tsv")
ap.add_argument("--pm4-cuts", help="LOWER,UPPER mean score of the affected residues: PM4_CUTS (needs --am-residues)")
ap.add_argument("--flank", type=int, help="inframe.FLANK (default: the report's)")
ap.add_argument("--clinvar-protein", help="data/build_clinvar_protein.py table (default: REF_DIR's), e.g. of an older release")
ap.add_argument("--pp2", choices=("z_only", "z", "share", "either"), help="PP2_MODE (item 42; default: the report's)")
ap.add_argument("--pp2-share", type=float, help="PP2_SHARE (default: the report's)")
ap.add_argument("--bp7", choices=("old", "pair"), help="item 43: BP7 instead of BP4 for silent variants only (old), or on "
                "top of BP4 for silent and intronic ones (pair); adds the kind and SpliceAI to --tsv")
ap.add_argument("--pm1", choices=("supporting", "moderate"), help="item 44: strength of PM1 (default: the report's)")
ap.add_argument("--pm5", choices=("moderate", "any", "no_benign"), help="item 45: PM5_STRONG (default: the report's)")
ap.add_argument("--bp1", type=float, help="item 46: BP1_SHARE, negative for no BP1; adds what BP1 looks at to --tsv")
ap.add_argument("--plus-clinical", choices=("off", "on"), help="item 47: PLUS_CLINICAL; adds the transcript and its effect to --tsv")
ap.add_argument("--truncations", help="data/build_clinvar_truncation.py table (item 51; needs --utr-models); adds to --tsv the "
                "PVS1 strength by size and ClinVar's P/LP truncations further along and B/LB ones before")
ap.add_argument("--trunc-mode", choices=("off", "A", "B", "C"), help="TRUNC_MODE (default: the report's)")
ap.add_argument("--trunc-benign", choices=("off", "on"), help="TRUNC_BENIGN (default: the report's)")
ap.add_argument("--start-mode", choices=("off", "on"), help="START_MODE (item 53; default: the report's)")
ap.add_argument("--start-benign", choices=("off", "on"), help="START_BENIGN (default: the report's)")
ap.add_argument("--gene-choice", choices=("off", "A", "B"), help="GENE_CHOICE (item 54); adds a column with the disease genes")
ap.add_argument("--vcep-rules", help="data/build_vcep.py rules: ClinGen expert-panel cut-offs, codes and strengths")
a = ap.parse_args()
t0 = time.time()
truth = {}
for l in open(a.truth):
    t = l.rstrip("\n").split("\t")
    if t[0] != "chrom":
        truth[(t[0], int(t[1]), t[2], t[3])] = (t[5], int(t[6]), t[7])
gencc = R.load_gencc(f"{a.ref}/gencc-submissions.tsv")
constraint = R.load_constraint(f"{a.ref}/gnomad.v4.1.constraint_metrics.tsv")
dosage = R.load_dosage(f"{a.ref}/ClinGen_gene_curation_list_GRCh38.tsv")
cvp = R.load_clinvar_protein(a.clinvar_protein or f"{a.ref}/clinvar_protein.tsv.gz")
R.GENE_MISSENSE.update(R.gene_missense(cvp))
if a.pp2:
    R.PP2_MODE = a.pp2
if a.pm1:
    R.PM1_CODE = {"supporting": "PM1_Supporting", "moderate": "PM1"}[a.pm1]
if a.pm5:
    R.PM5_STRONG = None if a.pm5 == "moderate" else a.pm5
if a.plus_clinical:
    R.PLUS_CLINICAL = a.plus_clinical == "on"
if a.bp1 is not None:
    R.BP1_SCORED, R.BP1_SHARE = a.bp1 >= 0, abs(a.bp1)  # the test of item 46; the report only shows it
if a.bp7:
    R.BP7_PAIR = {"synonymous", "intronic"} if a.bp7 == "pair" else set()
if a.pp2_share is not None:
    R.PP2_SHARE = a.pp2_share
R.MANE.update(R.load_mane(a.mane))
R.CURATED.update(R.load_gene_disease(a.gene_disease)[0])
R.VCEP.update(R.load_vcep_rules(a.vcep_rules)[0])
if a.vcep_keep is not None:
    R.VCEP_KEEP_STRENGTH = {c for c in a.vcep_keep.split(",") if c}
if a.missense_policy:
    R.MISSENSE_POLICY = a.missense_policy
_s, _c, variants, prefix = R.parse_vcf(a.vcf)


def half(c):
    odd = c == "X" or (c.isdigit() and int(c) % 2 == 1)
    return "tune" if odd else "holdout"


variants = [v for v in variants if (v.chrom, v.pos, v.ref, v.alt) in truth and (a.split == "all" or half(v.chrom) == a.split)]
def moi_of(g):
    m = R.gene_moi(gencc.get(g, [])) | R.curated_moi(g)
    if not m and g in R.ACMG_SF:
        m = {"AR"} if R.ACMG_SF[g] in ("biallelic", "hfe") else ({"XL"} if R.ACMG_SF[g] == "xl" else {"AD"})
    return m


if a.gene_choice:
    R.GENE_CHOICE = None if a.gene_choice == "off" else a.gene_choice
DISEASE = lambda g: g in gencc or g in R.ACMG_SF or g in R.CURATED
for v in variants:
    R.choose_gene(v, DISEASE, lambda g: R.lof_mechanism(g, moi_of(g), constraint, dosage))
    R.apply_main_annotation(v)
R.load_mave(a.mave, variants)
R.load_runs(a.gnomad_coverage, variants, "coverage")
R.load_runs(a.pext, variants, "pext")
for k, attr in (("cov_min", "COVERAGE_MIN_OVER20"), ("pext_low", "PEXT_LOW"), ("pext_action", "PEXT_ACTION"), ("pext_measure", "PEXT_MEASURE")):
    if getattr(a, k) is not None:
        setattr(R, attr, getattr(a, k))
if a.pvs1_splice:
    R.PVS1_SPLICE_TREE = a.pvs1_splice == "tree"
if a.clinvar_splice:
    R.PS1_SPLICE = True  # the test of item 40; the report only shows the known variant
if a.utr_models:
    print("exon skips of canonical splice sites:", dict(R.splice_skips(
        variants, a.utr_models, f"{a.ref}/GRCh38.ensembl115.primary_assembly.fa", prefix)))
if a.truncations:
    R.truncation_evidence(variants, R.truncation.load(a.truncations), a.utr_models)
if a.trunc_mode:
    R.TRUNC_MODE = None if a.trunc_mode == "off" else a.trunc_mode
if a.start_mode:
    R.START_MODE = a.start_mode == "on"
if a.start_benign:
    R.START_BENIGN = a.start_benign == "on"
if a.trunc_benign:
    R.TRUNC_BENIGN = a.trunc_benign == "on"
if a.clinvar_splice:
    if a.tolerance is not None:
        R.splice_ps1.TOLERANCE = a.tolerance
    print("PS1 for splicing:", dict(R.splice_ps1_evidence(variants, R.splice_ps1.load(a.clinvar_splice), a.utr_models)))
R.PM4_CUTS = None
if a.am_residues:
    R.AM_RESIDUES.update(R.inframe.load(a.am_residues))
    if a.flank is not None:
        R.inframe.FLANK = a.flank
    if a.pm4_cuts:
        R.PM4_CUTS = tuple(map(float, a.pm4_cuts.split(",")))
inframe = [v for v in variants if any(e in (v.anns[0][1] if v.anns else "") for e in R.INFRAME_EFFECTS)]
ctx = R.reference_contexts(f"{a.ref}/GRCh38.ensembl115.primary_assembly.fa", prefix, inframe)
for v in inframe:
    if v.key() in ctx:
        v.repeat = R.repeat_flag(ctx[v.key()][0], ctx[v.key()][1], len(v.ref))


def kind(v, g):
    e = (R.ann_for_gene(v, g) or v.anns[0])[1] if v.anns else ""
    if R.is_lof(v, g):
        return "LoF"
    if "missense" in e:
        return "missense"
    if any(x in e for x in R.INFRAME_EFFECTS):
        return "in-frame/stop-lost"
    if "synonymous" in e:
        return "synonymous"
    if "splice_region" in e or "intron" in e:
        return "intronic/splice region"
    return "other (UTR, non-coding)"


def fbin(v):
    p = R.freq(v)
    return "absent" if p is None else ("< 0.01 %" if p < 1e-4 else ("< 1 %" if p < 0.01 else ">= 1 %"))


out = open(a.tsv, "w") if a.tsv else None
rows = []
for v in variants:
    cls_true, stars, tg = truth[(v.chrom, v.pos, v.ref, v.alt)]
    gs = R.genes_of(v)
    g = tg if tg in gs else next((x for x in gs[:3] if x in gencc), v.gene)
    moi = moi_of(g)
    pc, _pn = R.protein_evidence(v, g, cvp)
    ev = R.acmg_evidence(v, g, moi, constraint, False, 0.01, dosage, pc)
    cls, pts = R.acmg_classify(ev)
    auto = R.ACMG_ABBR[cls]
    side = "P/LP" if cls_true in ("P", "LP") else "B/LB"
    ma = R.main_ann(v, g) or (v.anns[0] if v.anns else [""] * 16)
    canon = "splice_acceptor" in ma[1] or "splice_donor" in ma[1]
    pv = next((c for c in ev if c.startswith("PVS1")), "none")
    rows.append((side, cls_true, stars, auto, pts, ev, kind(v, g), fbin(v), bool(moi), canon, pv,
                 (getattr(v, "skip", None) or ("no model",))[0], g in R.VCEP))
    if out:
        cols = [v.chrom, v.pos, v.ref, v.alt, g, cls_true, stars, auto, pts, ",".join(ev), kind(v, g), fbin(v)]
        if a.am_residues:
            cols += [ma[1], ma[10]] + [R.inframe.score(R.AM_RESIDUES, ma[6], ma[10], f) for f in (0, 2)]
        if a.pp2:
            cols += [constraint.get(g, (None,) * 3)[2], *R.missense_counts(v, g),
                     "PP2" in R.vcep_adjust(g, ["PP2"], None)[0]]  # does the gene's panel use PP2?
        if a.gene_choice:
            cols += [";".join(sorted(x for x in gs if DISEASE(x))) or "-"]
        if a.pm5:
            cols += ["hotspot" if R.PM1_CODE in pc else "-"]  # before the panels and PM5_Strong take PM1 away
        if a.bp1 is not None:
            keep, R.BP1_SHARE = R.BP1_SHARE, 1.0  # could BP1 be given, whatever the share?
            cols += [*R.missense_counts(v, g), R.is_missense(v, g) and R.bp1(v, g, ev, R.lof_mechanism(g, moi, constraint, dosage))]
            R.BP1_SHARE = keep
        if a.plus_clinical:
            cols += [(R.mane_of(ma) or {}).get("status", "-"), ma[1]]
        if a.truncations:
            esc = any(e in ma[1] for e in ("stop_gained", "frameshift", "start_lost")) and R.lof_mechanism(g, moi, constraint, dosage) \
                and not R.pext_low(v, g)
            here = v.trunc if v.trunc and v.trunc[0] == ma[6].split(".")[0] else ("", [], [])
            cols += [R.pvs1_code(v, g) if esc else "-", len(here[1]), len(here[2])]
        if a.bp7:
            cols += [R.bp7_kind(ma), v.sai, ma[1], ma[9], R.bp7_needs_conservation(g)]
        out.write("\t".join(map(str, cols)) + "\n")
secs = time.time() - t0
mem = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2
AUTO = ["P", "LP", "VUS", "LB", "B"]


def table(title, sel):
    print(f"\n{title}")
    print(f"  {'ClinVar':6} {'n':>6}  " + "  ".join(f"{x:>6}" for x in AUTO) + "   correct side  wrong side")
    for side in ("P/LP", "B/LB"):
        rs = [r for r in rows if r[0] == side and sel(r)]
        if not rs:
            continue
        c = collections.Counter(r[3] for r in rs)
        right = sum(c[x] for x in (("P", "LP") if side == "P/LP" else ("LB", "B"))) / len(rs)
        wrong = sum(c[x] for x in (("LB", "B") if side == "P/LP" else ("P", "LP"))) / len(rs)
        print(f"  {side:6} {len(rs):6}  " + "  ".join(f"{100 * c[x] / len(rs):5.1f}%" for x in AUTO)
              + f"   {100 * right:9.1f}%  {100 * wrong:8.1f}%")


print(f"split {a.split}: {len(rows)} ClinVar variants after the workflow's target and quality filters; "
      f"{secs:.0f} s, peak {mem:.2f} GiB")
table("All", lambda r: True)
table("Expert panel / practice guideline (3-4 stars)", lambda r: r[2] >= 3)
table("Rare (gnomAD < 1 % or absent)", lambda r: r[7] != ">= 1 %")
for k in ("LoF", "missense", "in-frame/stop-lost", "synonymous", "intronic/splice region", "other (UTR, non-coding)"):
    table(f"Rare, {k}", lambda r, k=k: r[6] == k and r[7] != ">= 1 %")
if any(r[9] for r in rows):
    table("Canonical splice sites (+-1,2)", lambda r: r[9])
    table("Canonical splice sites, rare", lambda r: r[9] and r[7] != ">= 1 %")
    table("Canonical splice sites, genes without an expert-panel specification", lambda r: r[9] and not r[12])
    table("Canonical splice sites, genes with an expert-panel specification", lambda r: r[9] and r[12])
    print("\nCanonical splice sites: PVS1 strength and predicted exon skip per ClinVar side")
    for side in ("P/LP", "B/LB"):
        rs = [r for r in rows if r[0] == side and r[9]]
        print(f"  {side}: n={len(rs)} PVS1 {dict(collections.Counter(r[10] for r in rs))} skip "
              f"{dict(collections.Counter(r[11] for r in rs))}")
print("\nEvidence codes: share of ClinVar P/LP and B/LB variants with the code, and the likelihood ratio")
print("(P/LP share / B/LB share; ACMG point system expects ~2.1 Supporting, 4.3 Moderate, 19 Strong, 350 Very strong)")
nP, nB = sum(r[0] == "P/LP" for r in rows), sum(r[0] == "B/LB" for r in rows)
cc = collections.defaultdict(lambda: [0, 0])
for r in rows:
    for c in set(r[5]):
        cc[c][r[0] == "B/LB"] += 1
for c, (p, b) in sorted(cc.items(), key=lambda x: -sum(x[1])):
    lr = (p / nP) / (b / nB) if b else float("inf")
    print(f"  {c:16} P/LP {100 * p / nP:5.1f}%  B/LB {100 * b / nB:5.1f}%  LR {lr:8.2f}")
