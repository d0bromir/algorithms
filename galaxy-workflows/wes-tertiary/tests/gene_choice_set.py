"""Test set for variants in two disease genes (ROADMAP item 54).

    python3 tests/gene_choice_set.py REF_DIR OUTDIR

ClinVar P/LP and B/LB (>= 1 star) within 5,000 bases (SnpEff's neighbour distance) of the MANE Select transcripts of at least two
disease genes, on 1-22 and X. P/LP only where ClinVar's diseases belong to exactly one of these genes by gene_disease.tsv and
GenCC. Per half (odd chromosomes and X; even ones) at most 15,000 P/LP and 5,000 B/LB at random. Truth table: gene '-', so that
acmg_clinvar_eval.py takes the report's gene; column 9: the genes of ClinVar's diseases (B/LB: '-')."""
import collections, gzip, os, random, re, sys
H = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(H, "..", "tools", "wes_clinical_report"), os.path.join(H, "..", "data")]
import utr
import wes_clinical_report as R
from build_clinvar_truncation import CLASS, STARS
NEAR = 5000
CHR = [str(i) for i in range(1, 23)] + ["X"]


def disease_ids(text):
    """MONDO, OMIM and Orphanet numbers in any of the tables' spellings, as MONDO:n, OMIM:n, ORPHA:n."""
    out = {f"MONDO:{int(x)}" for x in re.findall(r"MONDO[:_](\d+)", text)}
    out |= {f"OMIM:{x}" for x in re.findall(r"(?:OMIM|MIM):(\d{6})\b", text)}
    return out | {f"ORPHA:{x}" for x in re.findall(r"(?:Orphanet|ORPHA|ORPHANET):(\d+)", text)}


def disease_genes(ref):
    """disease number -> genes"""
    out = collections.defaultdict(set)
    for g, rows in R.CURATED.items():
        for r in rows:
            for i in disease_ids(" ".join(str(r.get(k, "")) for k in ("disease_id", "xref", "ref"))):
                out[i].add(g)
    with R.opener(f"{ref}/gencc-submissions.tsv") as f:
        head = [h.strip('"') for h in f.readline().rstrip("\n").split("\t")]
        ix = {h: i for i, h in enumerate(head)}
        for l in f:
            t = [x.strip('"') for x in l.rstrip("\n").split("\t")]
            if len(t) >= len(head) - 3 and t[ix["classification_title"]] in R.GENCC_VALID:
                for i in disease_ids(" ".join(t[ix[c]] for c in ("disease_curie", "disease_original_curie") if c in ix)):
                    out[i].add(t[ix["gene_symbol"]])
    return out


def main(ref, out):
    gencc = R.load_gencc(f"{ref}/gencc-submissions.tsv"); R.CURATED.update(R.load_gene_disease(f"{ref}/gene_disease.tsv")[0])
    spans = collections.defaultdict(list)
    for tx in utr.load_models(f"{ref}/utr_models.tsv.gz").values():
        if tx.gene in gencc or tx.gene in R.ACMG_SF or tx.gene in R.CURATED:
            e = sorted(tx.exons)
            for b in range((e[0][0] - NEAR) // 100000, (e[-1][1] + NEAR) // 100000 + 1):
                spans[tx.chrom, b].append((e[0][0] - NEAR, e[-1][1] + NEAR, tx.gene))
    ids = disease_genes(ref)
    pool, n = collections.defaultdict(list), collections.Counter()
    for l in gzip.open(f"{ref}/clinvar.GRCh38.vcf.gz", "rt"):
        if l[0] == "#":
            continue
        t = l.rstrip("\n").split("\t"); p = int(t[1])
        if t[0] not in CHR or t[4] == "." or len(t[3]) > 51 or len(t[4]) > 51:
            continue
        here = {g for a, b, g in spans.get((t[0], p // 100000), ()) if a <= p <= b}
        if len(here) < 2:
            continue
        d = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
        c, s = CLASS.get(d.get("CLNSIG", "").split("|")[0]), STARS.get(d.get("CLNREVSTAT"))
        if not c or not s:
            continue
        side = "P" if c in ("P", "LP") else "B"; n[side, "in two disease genes"] += 1
        genes = {g for i in disease_ids(d.get("CLNDISDB", "")) for g in ids.get(i, ())}
        if side == "P" and len(genes & here) != 1:
            continue
        n[side, "used"] += 1
        half = "tune" if t[0] == "X" or int(t[0]) % 2 else "holdout"
        pool[half, side].append((t[0], p, t[3], t[4], c, s, ";".join(sorted(genes)) if side == "P" else "-"))
    rnd = random.Random(54); keep = []
    for (half, side), v in sorted(pool.items()):
        cap = 15000 if side == "P" else 5000
        print(half, side, len(v)); keep += v if len(v) <= cap else rnd.sample(v, cap)
    print(dict(n))
    fai = [l.split("\t")[:2] for l in open(f"{ref}/GRCh38.ensembl115.primary_assembly.fa.fai")]
    order = {c: i for i, (c, _n) in enumerate(fai)}
    with open(f"{out}/clinvar_set.vcf", "w") as f, open(f"{out}/clinvar_truth.tsv", "w") as g:
        f.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length={x}>\n" for c, x in fai))
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSET\n")
        g.write("chrom\tpos\tref\talt\tid\tclass\tstars\tgene\tdisease_genes\n")
        for c, p, r, x, cls, s, genes in sorted(keep, key=lambda k: (order[k[0]], k[1], k[2], k[3])):
            f.write(f"{c}\t{p}\t.\t{r}\t{x}\t100\tPASS\t.\tGT:DP:AD:GQ\t0/1:40:20,20:99\n")
            g.write("\t".join(map(str, (c, p, r, x, ".", cls, s, "-", genes))) + "\n")
    print("written", len(keep))


if __name__ == "__main__":
    main(*sys.argv[1:3])
