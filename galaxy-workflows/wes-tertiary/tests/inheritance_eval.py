"""Inheritance of genes known only from a disease group (ROADMAP item 67).

inheritance_eval.py REFERENCE_DIR first|second [A] [B]: genes to which other submitters give one Strong or Definitive mode, with only
their Orphanet entries (and, for B, HPO) shown. today: GenCC's mode as it stands; A: the group's modes possible on the
chromosome; B: the gene's OMIM diseases in HPO first, then A. Prints how often the modes hold the established one."""
import sys,os,collections,csv,hashlib,gzip
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "tools", "wes_clinical_report")); import wes_clinical_report as W
R, half = sys.argv[1:3]
opts = sys.argv[3:] or ["A","B"]
cur,_=W.load_gene_disease(R+"/gene_disease.tsv")
chrom={}
for l in gzip.open(R+"/genes.GRCh38.115.gtf.gz","rt"):
    t=l.split("\t")
    if len(t)>8 and t[2]=="gene" and 'gene_name "' in t[8]: chrom.setdefault(t[8].split('gene_name "')[1].split('"')[0],t[0].replace("chr",""))
hpoa=W.load_hpoa(R+"/phenotype.hpoa"); hpoa=hpoa[0] if isinstance(hpoa,tuple) else hpoa
gd=collections.defaultdict(set)
for l in open(R+"/phenotype_to_genes.txt",encoding="utf-8"):
    t=l.rstrip("\n").split("\t")
    if len(t)>4 and t[4].startswith("OMIM"): gd[t[3]].add(t[4])
norm=lambda m:{"XLD":"XL","XLR":"XL","SD":"AD"}.get(m,m)
def possible(ms,g):
    c=chrom.get(g); ms={norm(m) for m in ms}&{"AD","AR","XL","MT"}
    if c is None: return ms-{"XL","MT"} or ms
    k={"XL"} if c=="X" else {"MT"} if c in("MT","M") else {"AD","AR"}
    return ms&k or ms
by=collections.defaultdict(list)
for r in csv.DictReader(open(R+"/gencc-submissions.tsv",encoding="utf-8"),delimiter="\t"):
    if r["classification_title"] in W.GENCC_VALID: by[r["gene_symbol"]].append(r)
def groups(g): return {r["disease_id"].split(":")[-1]:r["mois"] for r in cur.get(g,()) if r["source"]=="Orphanet"}
S={k:collections.Counter() for k in ["today"]+opts}; n=0; lost=collections.Counter(); domn=0; ntouch=0
for g,rs in by.items():
    if (int(hashlib.sha256(g.encode()).hexdigest(),16)%2==0)!=(half=="first"): continue
    truth={W.moi_code(r["moi_title"]) for r in rs if r["submitter_title"]!="Orphanet" and W.GENCC_RANK[r["classification_title"]]>=3}-{None}
    if len(truth)!=1: continue
    t=next(iter(truth)); G=groups(g)
    es=[(r,G.get(r["submitted_as_disease_id"].split(":")[-1],())) for r in rs if r["submitter_title"]=="Orphanet"]
    tup=lambda rr:[(r["disease_title"],r["moi_title"],r["classification_title"],r["submitter_title"]) for r in rr]
    if not es: continue
    # curated Orphanet rows stay visible (single mode only, as today); ClinGen/G2P hidden
    c=set()
    for r in cur.get(g,()):
        if r["source"]=="Orphanet" and W.curated_valid(r) and len(r["mois"])==1: c|={norm(m) for m in r["mois"]}&{"AD","AR","XL","MT"}
    today=W.gene_moi(tup([r for r,_ in es]))|c
    single=[r for r,ms in es if len(ms)<2]; grp=[ms for _,ms in es if len(ms)>1]
    n+=1; touch=bool(grp); ntouch+=touch
    base=W.gene_moi(tup(single))|c
    lst=possible({m for ms in grp for m in ms},g) if grp else set()
    h={W.HPO_MOI[x] for d in gd.get(g,()) for x in hpoa.get(d,{}).get("inheritance",()) if x in W.HPO_MOI}
    res={"today":today,"A":base or lst,"B":base or h or lst}
    if t=="AD" and "AD" in today: domn+=1
    for k in S:
        m=res[k]; S[k]["none" if not m else "exact" if m=={t} else "with others" if t in m else "LACKS TRUTH"]+=1
        if touch: S[k]["touched: "+("none" if not m else "exact" if m=={t} else "with others" if t in m else "LACKS TRUTH")]+=1
        if t=="AD" and "AD" in today and "AD" not in m: lost[k]+=1
print(half,"genes",n,"with a group entry",ntouch)
for k in S: print(k,dict(S[k]),"dominant lost",lost[k],"of",domn)
