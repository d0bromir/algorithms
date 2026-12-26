"""Benign truncations from gnomAD, independent of ClinVar's reasoning, and older ClinVar P/LP ones (ROADMAP item 52).

    python3 tests/truncation_gnomad_set.py REF_DIR OLD_TABLE NEW_TABLE GENOME.fa.fai GNOMAD.bcf OUTDIR
                                                                          (bcftools and samtools in PATH)

Benign by frequency: gnomAD v4.1 joint variants (PASS) in the NMD escape region of a MANE Select transcript whose gene has loss of
function as a mechanism (the report's rule), with >= 2 homozygotes (autosomal genes with any recessive disease) or a
joint allele frequency >= 1e-4 (all other genes); frameshift by length, or an SNV that turns its codon into a stop; left out:
the B/LB variants of NEW_TABLE (used in item 51). P/LP: 4,000 random P/LP rows of OLD_TABLE (item 51 used them only as
evidence). Class B or P in the truth table; column 9: ClinVar's class in NEW_TABLE or '-'."""
import collections, gzip, os, random, subprocess, sys
H = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(H, "..", "tools", "wes_clinical_report"))
import truncation, utr
import wes_clinical_report as R
ref, old, new, fai, gnomad, out = sys.argv[1:7]
gencc = R.load_gencc(f"{ref}/gencc-submissions.tsv"); constraint = R.load_constraint(f"{ref}/gnomad.v4.1.constraint_metrics.tsv")
dosage = R.load_dosage(f"{ref}/ClinGen_gene_curation_list_GRCh38.tsv"); R.CURATED.update(R.load_gene_disease(f"{ref}/gene_disease.tsv")[0])
rows = lambda f: [l.rstrip("\n").split("\t") for l in gzip.open(f, "rt") if l[0] != "#"]
O, N = rows(old), rows(new)
known = {tuple(t[6:10]): t[3] for t in N}
CHR = {str(i) for i in range(1, 23)} | {"X"}
sites = collections.defaultdict(list)
for tx in utr.load_models(f"{ref}/utr_models.tsv.gz").values():
    r = truncation.region(tx)
    moi = R.gene_moi(gencc.get(tx.gene, [])) | R.curated_moi(tx.gene)
    if not r or tx.chrom not in CHR or not R.lof_mechanism(tx.gene, moi, constraint, dosage):
        continue
    n = 0
    for a, b in tx.exons:
        lo, hi = max(r[0], n), min(r[1], n + b - a)
        if lo <= hi:
            g = (a + lo - n, a + hi - n) if tx.strand == "+" else (b - hi + n, b - lo + n)
            sites[tx.chrom].append((*g, tx, "AR" in moi))
        n += b - a + 1
with open(f"{out}/escape.bed", "w") as f:
    for c in sites:
        f.writelines(f"{c}\t{a - 1}\t{b}\n" for a, b, _t, _r in sorted(sites[c], key=lambda x: x[:2]))
seqs = {}
def seq(tx):
    if tx.id not in seqs:
        fa = f"{ref}/GRCh38.ensembl115.primary_assembly.fa"
        txt = subprocess.run(["samtools", "faidx", fa] + [f"{tx.chrom}:{a}-{b}" for a, b in tx.exons], capture_output=True, text=True, check=True).stdout
        parts = ["".join(x.split("\n")[1:]).upper() for x in txt.split(">")[1:]]
        seqs[tx.id] = "".join(parts if tx.strand == "+" else map(utr.revcomp, parts))
    return seqs[tx.id]
def truncating(tx, pos, r, a):
    if len(r) != len(a):
        return (len(r) - len(a)) % 3 != 0
    if len(r) != 1:
        return False
    s, at, cds = seq(tx), tx.tpos(pos), tx.tpos(tx.cds_start)
    k = at - (at - cds) % 3
    cod = s[k:k + 3]
    x = a if tx.strand == "+" else utr.revcomp(a)
    return cod not in utr.STOPS and cod[:at - k] + x + cod[at - k + 1:] in utr.STOPS
q = subprocess.Popen(["bcftools", "query", "-R", f"{out}/escape.bed", "-i", 'INFO/gnomAD_filter="PASS" && (INFO/gnomAD_AF>=1e-4 || INFO/gnomAD_nhomalt>=2)',
                      "-f", "%CHROM\t%POS\t%REF\t%ALT\t%INFO/gnomAD_AF\t%INFO/gnomAD_nhomalt\n", gnomad], stdout=subprocess.PIPE, text=True)
keep, c = {}, collections.Counter()
for l in q.stdout:
    ch, p, r, a, af, hom = l.rstrip("\n").split("\t")
    p = int(p)
    if "," in a or len(r) > 51 or len(a) > 51 or a == "*":
        continue
    af, hom = (float(x) if x not in (".", "") else 0 for x in (af, hom))
    if hom < 2 and af < 1e-4:
        continue
    for lo, hi, tx, ar in sites[ch]:
        if lo <= p <= hi and (hom >= 2 if ar and ch != "X" else af >= 1e-4) and truncating(tx, p, r, a):
            k = (ch, str(p), r, a)
            if known.get(k) == "B":
                c["left out, used in item 51"] += 1
            else:
                keep[k] = ("B", tx.gene); c["P/LP in ClinVar" if known.get(k) == "P" else "not in ClinVar's table"] += 1
            break
assert q.wait() == 0
print("benign by frequency:", dict(c), "in", len({g for _, g in keep.values()}), "genes")
random.seed(1)
pool = sorted({(tuple(t[6:10]), t[1]) for t in O if t[3] == "P" and t[6] in CHR} - {(k, v[1]) for k, v in keep.items()})
for k, g in random.sample([x for x in pool if x[0] not in keep], 4000):
    keep[k] = ("P", g)
order = {l.split("\t")[0]: i for i, l in enumerate(open(fai))}
with open(f"{out}/clinvar_set.vcf", "w") as f, open(f"{out}/clinvar_truth.tsv", "w") as g:
    f.write("##fileformat=VCFv4.2\n" + "".join("##contig=<ID={},length={}>\n".format(*l.split("\t")[:2]) for l in open(fai)))
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">\n##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSET\n")
    g.write("chrom\tpos\tref\talt\tid\tclass\tstars\tgene\tclinvar\n")
    for k in sorted(keep, key=lambda k: (order[k[0]], int(k[1]))):
        cl, gene = keep[k]
        f.write(f"{k[0]}\t{k[1]}\t.\t{k[2]}\t{k[3]}\t100\tPASS\t.\tGT:DP:AD:GQ\t0/1:40:20,20:99\n")
        g.write("\t".join((*k, ".", cl, "1", gene, known.get(k, "-"))) + "\n")
print("written", len(keep))
