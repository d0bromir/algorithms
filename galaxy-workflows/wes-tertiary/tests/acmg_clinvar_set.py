"""ClinVar test set for the report's automated ACMG classification (README section 7): >= 2-star P/LP and B/LB
SNVs/indels (<= 50 bp) on 1-22 and X, 15,000 per side with up to 5,000 expert-panel/practice-guideline (3-4 star)
variants each, as one heterozygous pseudo-sample VCF (clinvar_set.vcf) plus the truth table (clinvar_truth.tsv).

    python3 tests/acmg_clinvar_set.py clinvar.GRCh38.vcf.gz GRCh38.ensembl115.primary_assembly.fa.fai OUTDIR [--splice]

--splice (ROADMAP item 39): every >= 2-star P/LP and B/LB canonical splice-site SNV instead (ClinVar MC
splice_donor_variant or splice_acceptor_variant), no sampling.
--motif utr_models.tsv.gz (item 40): >= 2-star SNVs in the splice motifs of MANE Select transcripts outside +-1,2 instead,
exonic ones only when synonymous: every P/LP and 10,000 B/LB at random.
--inframe (item 41): every >= 2-star in-frame insertion, deletion or delins and stop loss (ClinVar MC) instead;
--one-star: the 1-star ones of the even chromosomes.
--missense-since OLD NEW (item 42): two data/build_clinvar_protein.py tables; the missense SNVs that are P/LP or B/LB with
>= 1 star in NEW and were neither in OLD: every P/LP and 15,000 B/LB at random.
--silent (item 43): SNVs with >= 1 star whose ClinVar MC is only silent, or only intronic outside +-1,2: every P/LP and
4,000 B/LB of each kind at random.
--plus-clinical MANE_SUMMARY MANE_GTF (item 47): every variant with >= 1 star in the CDS +-2 of a MANE Plus Clinical transcript
and not in that of a MANE Select one.
--couple-conflicts CARRIER_GENES (item 49): recessive genes of the table on the even chromosomes with both kinds: up to 2 P/LP
variants with >= 2 stars and up to 2 conflicting ones that lean pathogenic (class LEAN in the truth table) per gene.
--truncating OLD NEW (item 51): two data/build_clinvar_truncation.py tables; the truncating variants that escape NMD and are
P/LP or B/LB with >= 1 star in NEW and were neither in OLD, and every other B/LB one of NEW.

Run clinvar_set.vcf through the VCF workflow, then tests/acmg_clinvar_eval.py on its annotated VCF."""
import gzip, random, sys, collections
cv, fai, out = sys.argv[1:4]
SPLICE = "--splice" in sys.argv[4:]
INFRAME = "--inframe" in sys.argv[4:]
SINCE = None
if "--missense-since" in sys.argv[4:]:
    k = sys.argv.index("--missense-since")
    old, new = ({tuple(t[7:11]) for t in (l.rstrip("\n").split("\t") for l in gzip.open(f, "rt")) if t[5] != "0" or f == sys.argv[k + 1]}
                for f in sys.argv[k + 1:k + 3])
    SINCE = new - old
if "--truncating" in sys.argv[4:]:
    k = sys.argv.index("--truncating")
    old, new = ([l.rstrip("\n").split("\t") for l in gzip.open(f, "rt") if l[0] != "#"] for f in sys.argv[k + 1:k + 3])
    was = {tuple(t[6:10]) for t in old}
    SINCE = {tuple(t[6:10]) for t in new if t[3] == "B" or tuple(t[6:10]) not in was}
MOTIF = None
if "--motif" in sys.argv[4:]:
    import os
    HERE = os.path.dirname(os.path.abspath(__file__))
    sys.path[:0] = [os.path.join(HERE, "..", "data"), os.path.join(HERE, "..", "tools", "wes_clinical_report")]
    import build_clinvar_splice, splice_ps1, utr
    MOTIF = splice_ps1.motifs(utr.load_models(sys.argv[sys.argv.index("--motif") + 1]).values())
TWO = {"criteria_provided,_multiple_submitters,_no_conflicts": 2, "reviewed_by_expert_panel": 3, "practice_guideline": 4}
SILENT = "--silent" in sys.argv[4:]
CODING = ("missense", "nonsense", "frameshift", "inframe", "splice_donor", "splice_acceptor", "stop_lost", "initiat")
ONE_STAR = "--one-star" in sys.argv[4:]
if ONE_STAR:
    TWO = {"criteria_provided,_single_submitter": 1}
PLUS = None
if "--plus-clinical" in sys.argv[4:]:
    import re
    k = sys.argv.index("--plus-clinical")
    status = {t[7]: t[9] for t in (l.rstrip("\n").split("\t") for l in gzip.open(sys.argv[k + 1], "rt"))}
    at = {"MANE Select": set(), "MANE Plus Clinical": set()}
    for l in gzip.open(sys.argv[k + 2], "rt"):
        t = l.split("\t")
        if len(t) > 8 and t[2] == "CDS":
            s = status.get(re.search(r'transcript_id "([^"]+)', t[8]).group(1))
            if s in at:
                at[s].update((t[0].replace("chr", ""), p) for p in range(int(t[3]) - 2, int(t[4]) + 3))
    PLUS = at["MANE Plus Clinical"] - at["MANE Select"]
if SINCE is not None or SILENT or PLUS is not None:
    TWO["criteria_provided,_single_submitter"] = 1
CLS = {"Pathogenic": "P", "Likely_pathogenic": "LP", "Pathogenic/Likely_pathogenic": "P",
       "Benign": "B", "Likely_benign": "LB", "Benign/Likely_benign": "B"}
COUPLE = None
if "--couple-conflicts" in sys.argv[4:]:
    import os
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report"))
    from wes_clinical_report import leans_pathogenic
    COUPLE = {t[0] for t in (l.split("\t") for l in open(sys.argv[sys.argv.index("--couple-conflicts") + 1], encoding="utf-8"))
              if "AR" in t[1].split(",")}
CHR = {str(i) for i in range(1, 23)} | {"X"}
pool = collections.defaultdict(list)
for line in gzip.open(cv, "rt"):
    if line[0] == "#":
        continue
    t = line.split("\t", 8)
    if t[0] not in CHR or len(t[3]) > 51 or len(t[4]) > 51 or t[4] in (".", "") or "," in t[4]:
        continue
    info = dict(kv.split("=", 1) for kv in t[7].split(";") if "=" in kv)
    st, sig = TWO.get(info.get("CLNREVSTAT")), CLS.get(info.get("CLNSIG"))
    if COUPLE is not None:
        gene = info.get("GENEINFO", "").split(":")[0]
        if t[0] == "X" or int(t[0]) % 2 or gene not in COUPLE:
            continue
        if info.get("CLNSIG", "").startswith("Conflicting") and leans_pathogenic(info.get("CLNSIGCONF"), "A"):
            st, sig = 1, "LEAN"
        elif sig not in ("P", "LP") or not st or st < 2:
            continue
    if not st or not sig or "GENEINFO" not in info:
        continue
    if SINCE is not None and (t[0], t[1], t[3], t[4]) not in SINCE:
        continue
    if PLUS is not None and (t[0], int(t[1])) not in PLUS:
        continue
    if SPLICE and not (len(t[3]) == 1 and len(t[4]) == 1 and
                       ("splice_donor_variant" in info.get("MC", "") or "splice_acceptor_variant" in info.get("MC", ""))):
        continue
    if ONE_STAR and (t[0] == "X" or int(t[0]) % 2):
        continue
    if INFRAME and not any(x in info.get("MC", "") for x in ("inframe_", "stop_lost")):
        continue
    if MOTIF is not None:
        here = MOTIF.get((t[0], int(t[1])))
        if not here or len(t[3]) != 1 or len(t[4]) != 1 or any(can for _m, can, _e in here) or \
                (any(e for _m, _c, e in here) and not build_clinvar_splice.exonic_ok(info.get("MC", ""))):
            continue
    side = "P" if sig in ("P", "LP") else "B"
    if SILENT:
        mc = info.get("MC", "")
        if len(t[3]) != 1 or len(t[4]) != 1 or any(x in mc for x in CODING) or not ("synonymous" in mc or "intron_variant" in mc):
            continue
        side += "s" if "synonymous" in mc else "i"
    pool[(side, st >= 3)].append((t[0], int(t[1]), t[2], t[3], t[4], sig, st, info["GENEINFO"].split(":")[0]))
random.seed(1)
keep = []
if COUPLE is not None:
    by = collections.defaultdict(lambda: ([], []))
    for x in (x for k in sorted(pool) for x in pool[k]):
        by[x[7]][x[5] == "LEAN"].append(x)
    both = {g: v for g, v in sorted(by.items()) if v[0] and v[1]}
    keep = [x for v in both.values() for w in v for x in random.sample(sorted(w), min(2, len(w)))]
    print(len(both), "recessive genes with P/LP and leaning variants")
if MOTIF is not None:
    every = {s: sorted(x for k in pool if k[0] == s for x in pool[k]) for s in "PB"}
    keep = every["P"] + random.sample(every["B"], min(10000, len(every["B"])))
    print("splice-motif SNVs:", {s: len(x) for s, x in every.items()})
if SINCE is not None:
    every = {s: sorted(x for k in pool if k[0] == s for x in pool[k]) for s in "PB"}
    keep = every["P"] + random.sample(every["B"], min(15000, len(every["B"])))
    print("newly classified variants:", {s: len(x) for s, x in every.items()})
if SILENT:
    every = {s: sorted(x for k in pool if k[0] == s for x in pool[k]) for s in ("Ps", "Pi", "Bs", "Bi")}
    keep = every["Ps"] + every["Pi"] + random.sample(every["Bs"], 4000) + random.sample(every["Bi"], 4000)
    print("silent (s) and intronic (i) SNVs:", {s: len(x) for s, x in every.items()})
for side in ("PB" if not SPLICE and not INFRAME and MOTIF is None and SINCE is None and not SILENT and PLUS is None and COUPLE is None else ""):
    ex = pool[(side, True)]
    keep += random.sample(ex, min(5000, len(ex)))
    rest = pool[(side, False)]
    keep += random.sample(rest, min(15000 - min(5000, len(ex)), len(rest)))
    print(side, "pool: expert", len(ex), "multi-submitter", len(rest))
if SPLICE or INFRAME or PLUS is not None:
    keep = [x for k in pool for x in pool[k]]
    print("exons of Plus Clinical only:" if PLUS is not None else "in-frame changes and stop losses:" if INFRAME else "canonical splice SNVs:", {k: len(v) for k, v in pool.items()})
order = {c: i for i, c in enumerate([l.split("\t")[0] for l in open(fai)])}
keep.sort(key=lambda x: (order[x[0]], x[1]))
with open(f"{out}/clinvar_set.vcf", "w") as f, open(f"{out}/clinvar_truth.tsv", "w") as g:
    f.write("##fileformat=VCFv4.2\n")
    for l in open(fai):
        c, n = l.split("\t")[:2]
        f.write(f"##contig=<ID={c},length={n}>\n")
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n'
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCLINVAR_SET\n")
    g.write("chrom\tpos\tref\talt\tclinvar_id\tclass\tstars\tgene\n")
    seen = set()
    for c, p, i, r, a, sig, st, gene in keep:
        if (c, p, r, a) in seen:
            continue
        seen.add((c, p, r, a))
        f.write(f"{c}\t{p}\t{i}\t{r}\t{a}\t100\tPASS\t.\tGT:DP:AD:GQ\t0/1:40:20,20:99\n")
        g.write(f"{c}\t{p}\t{r}\t{a}\t{i}\t{sig}\t{st}\t{gene}\n")
print("written", len(seen))
