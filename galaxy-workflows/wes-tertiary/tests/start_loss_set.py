"""Test set for start-loss variants (ROADMAP item 53): SNVs of the start codon of the MANE Select transcripts.

    python3 tests/start_loss_set.py REF_DIR OLD_CLINVAR.vcf.gz GNOMAD.bcf OUTDIR        (bcftools in PATH)

P/LP and B/LB of REF_DIR's ClinVar (>= 1 star), and variants of gnomAD v4.1 (joint, PASS) too frequent for the disease and
neither P/LP nor B/LB in ClinVar: gene with loss of function as a mechanism (the report's rule), >= 2 homozygotes in
autosomal genes with a recessive disease, joint allele frequency >= 1e-4 in the others. Truth table, column 9: 'new' or
'old' (P/LP or B/LB in OLD_CLINVAR already), or 'gnomad'."""
import collections, gzip, os, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(H, "..", "tools", "wes_clinical_report"), os.path.join(H, "..", "data")]
import utr
import wes_clinical_report as R
from build_clinvar_truncation import CLASS, STARS
ref, oldvcf, gnomad, out = sys.argv[1:5]
CHR = [str(i) for i in range(1, 23)] + ["X"]
codon = collections.defaultdict(list)
for tx in utr.load_models(f"{ref}/utr_models.tsv.gz").values():
    t0, n = tx.tpos(tx.cds_start), 0
    for a, b in tx.exons:
        for i in range(max(t0, n), min(t0 + 3, n + b - a + 1)):
            codon[(tx.chrom, a + i - n if tx.strand == "+" else b - i + n)].append(tx)
        n += b - a + 1


def clinvar(f):
    o = {}
    for l in gzip.open(f, "rt"):
        if l[0] == "#":
            continue
        t = l.rstrip("\n").split("\t")
        if t[0] not in CHR or len(t[3]) != 1 or len(t[4]) != 1 or t[4] == "." or (t[0], int(t[1])) not in codon:
            continue
        d = dict(x.split("=", 1) for x in t[7].split(";") if "=" in x)
        c, s = CLASS.get(d.get("CLNSIG", "").split("|")[0]), STARS.get(d.get("CLNREVSTAT"))
        if c and s:
            o[(t[0], int(t[1]), t[3], t[4])] = (c, s, d.get("GENEINFO", "").split(":")[0])
    return o


now, was = clinvar(f"{ref}/clinvar.GRCh38.vcf.gz"), clinvar(oldvcf)
gencc = R.load_gencc(f"{ref}/gencc-submissions.tsv"); constraint = R.load_constraint(f"{ref}/gnomad.v4.1.constraint_metrics.tsv")
dosage = R.load_dosage(f"{ref}/ClinGen_gene_curation_list_GRCh38.tsv"); R.CURATED.update(R.load_gene_disease(f"{ref}/gene_disease.tsv")[0])
moi = lambda g: R.gene_moi(gencc.get(g, [])) | R.curated_moi(g)
lof = {g: R.lof_mechanism(g, moi(g), constraint, dosage) for g in {tx.gene for v in codon.values() for tx in v}}
keep = {k: (*v, "old" if k in was else "new") for k, v in now.items()}
with open(f"{out}/codon.bed", "w") as f:
    f.writelines(f"{c}\t{p - 1}\t{p}\n" for c, p in sorted(codon) if c in CHR and any(lof[t.gene] for t in codon[(c, p)]))
q = subprocess.run(["bcftools", "query", "-R", f"{out}/codon.bed", "-i", 'TYPE="snp" && INFO/gnomAD_filter="PASS" && (INFO/gnomAD_AF>=1e-4 || INFO/gnomAD_nhomalt>=2)',
                    "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/gnomAD_AF\t%INFO/gnomAD_nhomalt\n", gnomad], capture_output=True, text=True, check=True).stdout
for l in q.splitlines():
    c, p, r, a, af, hom = l.split("\t")
    k = (c, int(p), r, a)
    for tx in codon.get(k[:2], ()):
        ar = "AR" in moi(tx.gene) and c != "X"
        if lof[tx.gene] and k not in now and (int(hom) >= 2 if ar else float(af) >= 1e-4):
            keep[k] = ("B", 1, tx.gene, "gnomad")
print(collections.Counter((v[0], v[3], "loss of function a mechanism" if any(lof[t.gene] for t in codon[k[:2]]) else "not") for k, v in keep.items()))
fai = [l.split("\t")[:2] for l in open(f"{ref}/GRCh38.ensembl115.primary_assembly.fa.fai")]
order = {c: i for i, (c, _n) in enumerate(fai)}
with open(f"{out}/clinvar_set.vcf", "w") as f, open(f"{out}/clinvar_truth.tsv", "w") as g:
    f.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c},length={n}>\n" for c, n in fai))
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSET\n")
    g.write("chrom\tpos\tref\talt\tid\tclass\tstars\tgene\tsource\n")
    for k in sorted(keep, key=lambda k: (order[k[0]], k[1], k[3])):
        c, s, gene, src = keep[k]
        f.write(f"{k[0]}\t{k[1]}\t.\t{k[2]}\t{k[3]}\t100\tPASS\t.\tGT:DP:AD:GQ\t0/1:40:20,20:99\n")
        g.write("\t".join(map(str, (*k, ".", c, s, gene, src))) + "\n")
print("written", len(keep))
