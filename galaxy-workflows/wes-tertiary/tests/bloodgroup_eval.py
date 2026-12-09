#!/usr/bin/env python3
"""Evaluate blood-group typing from exomes (wes_bloodgroup) against the same people's genomes.

Truth: the 1000 Genomes 30x genomes (NYGC, Byrska-Bishop et al., Cell 2022): the phased SNV, indel and SV panel over
the blood-group genes, typed with the same ISBT allele tables one haplotype at a time (phased: no pairing ambiguity),
and RHD copies from the genome's read depth (below).
Exomes: the 1000 Genomes GRCh38 exome CRAMs of the same people (several capture kits, 76-101 bp reads), read
remotely over the blood-group genes with 1 kb flanks; the slices are kept (small) so the method can be tuned
repeatedly. Samples sorted by name: even positions tuning, odd positions held out.

    bloodgroup_eval.py regions --targets exonic_annotation.hg38.BGStarget.txt --out regions.bed
    bloodgroup_eval.py genomes --regions regions.bed --out genomes.bcf
    bloodgroup_eval.py panel --index exome.index --genomes genomes.bcf (--per-pop N | --samples ids.txt) --out panel.tsv
    bloodgroup_eval.py slices --panel panel.tsv --regions regions.bed --reference hs38DH.fa --dir slices [--jobs 16]
    bloodgroup_eval.py genome-rhd --panel panel.tsv --index hc.sequence.index [--index related.index]
        --reference hs38DH.fa --out genome_rhd.tsv [--jobs 16]
    bloodgroup_eval.py measure --tool wes_bloodgroup.py --panel panel.tsv --dir slices --reference hs38DH.fa
        --cache measured.jsonl [--jobs 16]
    bloodgroup_eval.py rhc --tool wes_bloodgroup.py --panel panel_hprc.tsv --dir slices --reference hs38DH.fa
        --truth rh_truth.tsv --cache rhc.jsonl [--half tuning]
    bloodgroup_eval.py score --tool wes_bloodgroup.py --panel panel.tsv --genomes genomes.bcf --genome-rhd genome_rhd.tsv
        --reference hs38DH.fa --cache measured.jsonl [--mapq 20] [--min-depth 8] [--half tuning] [--detail out.tsv]

RHD copies in the genome (the common RHD deletion lies between the Rhesus boxes and is not in the genome SV calls):
reads with MAPQ >= 20 per kb over RHD against the single-copy TMEM50A next to it and a flanking region beyond RHCE,
read remotely from the 30x CRAM on the AWS mirror; copies = 2 x RHD rate / control rate.
"""
import argparse
import collections
import importlib.util
import json
import multiprocessing
import os
import random
import subprocess
import sys
import time

S3 = "https://1000genomes.s3.amazonaws.com"
PANEL_VCF = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/"
             "20220422_3202_phased_SNV_INDEL_SV/"
             "1kGP_high_coverage_Illumina.{c}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz")


def regions(a):
    out = []
    for line in open(a.targets):
        t = line.rstrip("\n").split("\t")
        if line.startswith("knownToRefSeq") or len(t) < 6 or "_" in t[2]:
            continue
        out.append((t[2], max(0, int(t[4]) - 1000), int(t[5]) + 1000))
    out.sort(key=lambda x: (x[0], x[1]))
    merged = []
    for c, s, e in out:
        if merged and merged[-1][0] == c and s <= merged[-1][2]:
            merged[-1][2] = max(merged[-1][2], e)
        else:
            merged.append([c, s, e])
    with open(a.out, "w") as f:
        for c, s, e in merged:
            f.write(f"{c}\t{s}\t{e}\n")
    print(len(merged), "regions,", sum(e - s for _, s, e in merged), "bp")


def genomes(a):
    chroms = sorted({line.split("\t")[0] for line in open(a.regions)})
    parts = []
    for c in chroms:
        p = f"{a.out}.{c}.bcf"
        reg = f"{a.out}.{c}.bed"
        with open(reg, "w") as f:
            f.writelines(x for x in open(a.regions) if x.split("\t")[0] == c)
        if not os.path.exists(p):
            url = PANEL_VCF.format(c=c)
            if c == "chrX":
                url = url.replace(".vcf.gz", ".v2.vcf.gz")  # the chrX panel was re-released as v2
            subprocess.run(["bcftools", "view", "-R", reg, "-Ob", "-o", p + ".tmp", url], check=True)
            os.rename(p + ".tmp", p)
            subprocess.run(["bcftools", "index", "-f", p], check=True)
        parts.append(p)
        print(c, "done", flush=True)
    subprocess.run(["bcftools", "concat", "-a", "-D", "-Ob", "-o", a.out] + parts, check=True)
    subprocess.run(["bcftools", "index", "-f", a.out], check=True)
    for p in parts:
        for x in (p, p + ".csi", p[:-4] + ".bed"):
            if os.path.exists(x):
                os.remove(x)


def panel(a):
    in_genomes = set(subprocess.run(["bcftools", "query", "-l", a.genomes], capture_output=True, text=True,
                                    check=True).stdout.split())
    urls, pops = {}, {}
    for line in open(a.index):
        if line.startswith("#"):
            continue
        t = line.rstrip("\n").split("\t")
        u = t[0]
        if not u.endswith(".cram"):
            continue
        s = u.split("/")[-1].split(".")[0]
        if s in in_genomes:
            urls[s] = u.replace("ftp://", "ftp:/").replace("ftp:/ftp.", "https://ftp.")
            pops[s] = u.split("/")[-1].split(".")[3] if u.count(".") > 4 else "NA"
    by = collections.defaultdict(list)
    for s in sorted(urls):
        by[pops[s]].append(s)
    chosen = []
    if a.samples:  # a given list (the HPRC people with an exome, for Rh C/c): all of them
        want = {x.strip() for x in open(a.samples) if x.strip()}
        chosen = [s for s in urls if s in want]
    else:
        for p in sorted(by):
            r = random.Random(p)
            chosen += sorted(r.sample(by[p], min(a.per_pop, len(by[p]))))
    chosen.sort()
    with open(a.out, "w") as f:
        f.write("sample\tpopulation\thalf\turl\n")
        for i, s in enumerate(chosen):
            f.write(f"{s}\t{pops[s]}\t{'tuning' if i % 2 == 0 else 'held_out'}\t{urls[s]}\n")
    print(len(chosen), "samples from", len(by), "populations")


def slice_one(x):
    s, url, reg, ref, d = x
    bam = os.path.join(d, s + ".bam")
    if os.path.exists(bam + ".bai"):
        return s, "cached"
    r = subprocess.run(["samtools", "view", "-b", "-M", "-L", reg, "-T", ref, "-o", bam + ".tmp", url],
                       capture_output=True, text=True)
    if r.returncode != 0:
        return s, "failed: " + r.stderr.strip()[-200:]
    os.rename(bam + ".tmp", bam)
    subprocess.run(["samtools", "index", bam], check=True)
    for f in os.listdir("."):
        if f.endswith(".crai") and s in f:
            os.remove(f)
    return s, "ok"


def slices(a):
    os.makedirs(a.dir, exist_ok=True)
    rows = [line.rstrip("\n").split("\t") for line in open(a.panel)][1:]
    reg, ref = os.path.abspath(a.regions), os.path.abspath(a.reference)
    os.chdir(a.dir)  # samtools writes the remote CRAM indexes into the working directory
    todo = [(r[0], r[3], reg, ref, ".") for r in rows]
    with multiprocessing.Pool(a.jobs) as p:
        for s, st in p.imap_unordered(slice_one, todo):
            print(s, st, flush=True)


RHD = ("chr1", 25272393, 25330445)
CONTROLS = (("chr1", 25345000, 25360000), ("chr1", 25470000, 25530000))


def count(url, ref, region):
    c, s, e = region
    r = subprocess.run(["samtools", "view", "-c", "-q", "20", "-F", "0xF04", "-T", ref, url, f"{c}:{s}-{e}"],
                       capture_output=True, text=True)
    return int(r.stdout) if r.returncode == 0 and r.stdout.strip() else None


def rhd_one(x):
    s, url, ref = x
    rhd = count(url, ref, RHD)
    ctl = [count(url, ref, c) for c in CONTROLS]
    if rhd is None or None in ctl:
        return s, None, None
    rate = lambda n, reg: n / ((reg[2] - reg[1]) / 1000)  # noqa: E731
    ctl_rate = sum(ctl) / sum((c[2] - c[1]) / 1000 for c in CONTROLS)
    return s, round(rate(rhd, RHD), 1), round(2 * rate(rhd, RHD) / ctl_rate, 3) if ctl_rate else None


def genome_rhd(a):
    urls = {}
    for idx in a.index:
        base = (S3 + "/1000G_2504_high_coverage/" + ("additional_698_related/" if "698" in idx else "") + "data/")
        for line in open(idx):
            if line.startswith("#"):
                continue
            t = line.split("\t")
            run, name = t[2], t[9]
            urls[name] = f"{base}{run}/{name}.final.cram"
    rows = [line.rstrip("\n").split("\t") for line in open(a.panel)][1:]
    done = set()
    if os.path.exists(a.out):
        done = {line.split("\t")[0] for line in open(a.out)}
    todo = [(r[0], urls[r[0]], a.reference) for r in rows if r[0] in urls and r[0] not in done]
    print(len(todo), "genomes to read;", sum(r[0] not in urls for r in rows), "panel samples without a 30x CRAM",
          flush=True)
    a.out = os.path.abspath(a.out)
    os.makedirs(a.tmp, exist_ok=True)
    os.chdir(a.tmp)  # remote CRAM indexes land here
    with open(a.out, "a") as f, multiprocessing.Pool(a.jobs) as p:
        for s, rate, cn in p.imap_unordered(rhd_one, todo):
            f.write(f"{s}\t{rate}\t{cn}\n")
            f.flush()
            for x in os.listdir("."):
                if x.startswith(s) and x.endswith(".crai"):
                    os.remove(x)


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_bloodgroup", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


MAPQS = (20, 1)
W = {}


def measure_init(tool, ref):
    W["tool"], W["ref"] = load_tool(tool), ref
    t = W["tool"]
    W["sites"] = set(t.load_variants(os.path.join(t.DATA, "variation_annotation.dat")).values())


def measure_one(x):
    s, bam = x
    t, t0 = W["tool"], time.time()
    rec = {"sample": s}
    for q in MAPQS:
        g = t.genotype_sites(bam, W["ref"], W["sites"], 1, mapq=q)
        rec[str(q)] = {"|".join(map(str, k)): v for k, v in g.items() if v[0]}
    rec["rhd_ratio"] = t.rhd_copies(bam, os.path.join(t.DATA, "exonic_annotation.hg38.BGStarget.txt"))[0]
    rec["seconds"] = round(time.time() - t0, 1)
    return rec


def measure(a):
    done = set()
    if os.path.exists(a.cache):
        done = {json.loads(line)["sample"] for line in open(a.cache)}
    rows = [line.rstrip("\n").split("\t") for line in open(a.panel)][1:]
    todo = [(r[0], os.path.join(a.dir, r[0] + ".bam")) for r in rows
            if r[0] not in done and os.path.exists(os.path.join(a.dir, r[0] + ".bam.bai"))]
    print(len(done), "cached,", len(todo), "to measure", flush=True)
    with open(a.cache, "a") as f, multiprocessing.Pool(a.jobs, measure_init, (a.tool, a.reference)) as p:
        for rec in p.imap_unordered(measure_one, todo):
            f.write(json.dumps(rec) + "\n")
            f.flush()


def genome_haplotypes(t, genomes, ref, samples):
    """{sample: {table site: (allele on haplotype 1, on haplotype 2)}} at the ISBT sites (absent = reference)."""
    sites = set(t.load_variants(os.path.join(t.DATA, "variation_annotation.dat")).values())
    chroms = set(subprocess.run(["bcftools", "index", "-s", genomes], capture_output=True, text=True,
                                check=True).stdout.split()[0::3])
    normed = t.normalise(ref, sites, chroms | {"chr1"})
    back = collections.defaultdict(list)
    for k, nk in normed.items():
        back[nk].append(k)
    bed = genomes + ".isbt.bed"
    with open(bed, "w") as f:
        for c, p, r, x in sorted(set(normed.values()), key=lambda z: (z[0], z[1])):
            f.write(f"{c}\t{max(0, p - 1)}\t{p + max(len(r), len(x))}\n")
    view = subprocess.run(["bcftools", "view", "-R", bed, "-s", ",".join(samples), "--force-samples", "-Ou",
                           genomes], capture_output=True, check=True).stdout
    split = subprocess.run(["bcftools", "norm", "-f", ref, "-m", "-", "-Ou", "-"], input=view, capture_output=True,
                           check=True).stdout
    q = subprocess.run(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n"], input=split,
                       capture_output=True, check=True).stdout.decode()
    names = subprocess.run(["bcftools", "query", "-l", "-"], input=split, capture_output=True,
                           check=True).stdout.decode().split()
    out = {s: {} for s in names}
    for line in q.splitlines():
        t_ = line.split("\t")
        nk = (t_[0], int(t_[1]), t_[2], t_[3])
        for k in back.get(nk, ()):
            for s, gt in zip(names, t_[4:]):
                al = gt.replace("/", "|").split("|")
                h = tuple(int(x) if x in "01" else 0 for x in al) if len(al) == 2 else (int(al[0] == "1"),) * 2
                out[s][k] = h
    return out, set(normed)


def truth_types(t, alleles, variants, haps, typed_sites, copies, inverted=frozenset()):
    """Genome types: each haplotype matched to its best single allele, then combined like the exome's."""
    rows = {}
    for system, al in alleles.items():
        best = []
        for h in (0, 1):
            d = {}
            for v in {v for a in al for v in a["variants"]}:
                site = variants.get((system, v))
                if site in typed_sites:
                    x = haps.get(site, (0, 0))[h]
                    d[v] = 1 - x if (system, v) in inverted else x
            r = t.fit(al, d, single=True)
            best.append(r[0][3][0] if r else None)
        if None in best:
            continue
        if system == "RHD" and copies is not None:
            null = next(a for a in al if a["name"] == "RHD*01N.01")
            if copies == 0:
                best = [null, null]
            elif copies == 1:
                best = [null, max(best, key=lambda a: a["name"] != "RHD*01")]
        rows[system] = (t.phenotype(system, best), "/".join(sorted(a["name"] for a in best)))
    return rows


def rhc_one(x):
    tool, s, bam, ref = x
    t = load_tool(tool)
    t0 = time.time()
    d, tot = t.rhc_share(bam, ref)
    ratio, cn = t.rhd_copies(bam, os.path.join(t.DATA, "exonic_annotation.hg38.BGStarget.txt"))
    return {"sample": s, "dlike": d, "total": tot, "rhd_ratio": ratio, "rhd_copies": cn,
            "seconds": round(time.time() - t0, 2)}


def rhc(a):
    """Rh C/c and RHD copies from the exome slices against the HPRC assemblies (rh_truth.py)."""
    t = load_tool(a.tool)
    rows = [line.rstrip("\n").split("\t") for line in open(a.panel)][1:]
    half = {r[0]: r[2] for r in rows}
    cache = {}
    if os.path.exists(a.cache):
        for line in open(a.cache):
            r = json.loads(line)
            cache[r["sample"]] = r
    todo = [(a.tool, r[0], os.path.join(a.dir, r[0] + ".bam"), a.reference) for r in rows
            if r[0] not in cache and os.path.exists(os.path.join(a.dir, r[0] + ".bam.bai"))]
    with multiprocessing.Pool(a.jobs) as p, open(a.cache, "a") as f:
        for r in p.imap_unordered(rhc_one, todo):
            cache[r["sample"]] = r
            f.write(json.dumps(r) + "\n")
    truth = collections.defaultdict(list)
    for line in open(a.truth):
        x = line.rstrip("\n").split("\t")
        if x[0] != "sample":
            truth[x[0]].append((x[3], x[4]))
    st = collections.Counter()
    detail = []
    for s, r in sorted(cache.items()):
        if half.get(s) not in a.half.split(",") or s not in truth:
            continue
        hs = truth[s]
        if len(hs) != 2 or any(h[0] in ("unknown", "partial") for h in hs):
            st["rhd_no_truth"] += 1
        else:
            nd = sum(h[0] == "present" for h in hs)
            st["rhd_n"] += 1
            st["rhd_exact"] += r["rhd_copies"] == nd
            st["neg_true"] += nd == 0
            st["neg_called"] += r["rhd_copies"] == 0
            st["neg_both"] += nd == 0 and r["rhd_copies"] == 0
        if len(hs) != 2 or any(h[1] not in ("C", "c") for h in hs):
            st["c_no_truth"] += 1
            continue
        nc = sum(h[1] == "C" for h in hs)
        share, call = t.rhc_alleles(r["dlike"], r["total"], r["rhd_copies"])
        st["c_n"] += 1
        if call is None:
            st["c_not_counted"] += 1
            continue
        st["c_counted"] += 1
        st["c_exact"] += call == nc
        st["C_true"] += nc >= 1
        st["C_called"] += call >= 1
        st["C_both"] += nc >= 1 and call >= 1
        st["c_true"] += nc <= 1
        st["c_called"] += call <= 1
        st["c_both"] += nc <= 1 and call <= 1
        st["phen_ok"] += (nc >= 1) == (call >= 1) and (nc <= 1) == (call <= 1)
        if call != nc:
            detail.append((s, half[s], share, r["total"], r["rhd_copies"], call, nc, hs))
    print(f"half {a.half}  min reads {t.RHC_MIN_READS}")
    print(f"RHD copies vs assemblies: {st['rhd_exact']}/{st['rhd_n']} exact ({st['rhd_no_truth']} without truth); "
          f"RhD negative: assemblies {st['neg_true']}, called {st['neg_called']}, both {st['neg_both']}")
    print(f"Rh C/c: {st['c_n']} with truth ({st['c_no_truth']} without), {st['c_counted']} counted, "
          f"{st['c_not_counted']} too few reads; C alleles exact {st['c_exact']}; phenotype (C, c) agrees "
          f"{st['phen_ok']}/{st['c_counted']}")
    print(f"C+: assemblies {st['C_true']}, called {st['C_called']}, both {st['C_both']};  "
          f"c+: assemblies {st['c_true']}, called {st['c_called']}, both {st['c_both']}")
    secs = sorted(r["seconds"] for r in cache.values())
    print(f"time per exome slice (C/c pileup and RHD depth) median {secs[len(secs) // 2]} s")
    for x in detail:
        print("\t".join(str(y) for y in x))


def score(a):
    t = load_tool(a.tool)
    t.MIN_DEPTH = a.min_depth
    if a.rhd_cuts:
        t.RHD_CUTS = tuple(float(x) for x in a.rhd_cuts.split(","))
    variants = t.load_variants(os.path.join(t.DATA, "variation_annotation.dat"))
    inverted = t.load_inverted(os.path.join(t.DATA, "variation_annotation.dat"))
    alleles = t.load_alleles(os.path.join(t.DATA, "genotype_to_phenotype_annotation.dat"))
    panel = {r[0]: r for r in (line.rstrip("\n").split("\t") for line in open(a.panel)) if r[0] != "sample"}
    meas = {}
    for line in open(a.cache):
        rec = json.loads(line)
        if panel.get(rec["sample"], [None, None, None])[2] in a.half.split(","):
            meas[rec["sample"]] = rec
    gcn = {}
    for line in open(a.genome_rhd):
        s, _, cn = line.rstrip("\n").split("\t")
        if cn != "None":
            gcn[s] = float(cn)
    haps, typed_sites = genome_haplotypes(t, a.genomes, a.reference, sorted(meas))
    # no genome record usually means reference; but where GRCh38 carries the variant (inverted sites) a site without
    # any record was not callable in the genomes (e.g. RHD c.1136, paralogous): untyped in the truth
    recorded = set().union(*(h.keys() for h in haps.values()))
    inv_sites = {variants[k] for k in inverted if k in variants}
    typed_sites = {x for x in typed_sites if x in recorded or x not in inv_sites}
    stats = collections.defaultdict(lambda: collections.Counter())
    rhd = collections.Counter()
    detail, phens = [], []
    for s, rec in sorted(meas.items()):
        if s not in haps or s not in gcn:
            continue
        g_cn = 0 if gcn[s] < 0.5 else (1 if gcn[s] < 1.5 else 2)
        truth = truth_types(t, alleles, variants, haps[s], typed_sites, g_cn, inverted)
        geno = {tuple(int(x) if i == 1 else x for i, x in enumerate(k.split("|"))): tuple(v)
                for k, v in rec[str(a.mapq)].items()}
        ratio = rec["rhd_ratio"]
        cn = None if ratio is None else (0 if ratio < t.RHD_CUTS[0] else 1 if ratio < t.RHD_CUTS[1] else 2)
        rows = t.type_systems(alleles, variants, geno, (ratio, cn), inverted)
        for r in rows:
            if r["system"] in t.CLINICAL:
                phens.append((s, panel[s][1], r["system"], r["phenotype"], truth.get(r["system"], ("",))[0]))
        rhd["n"] += 1
        rhd["copies_exact"] += cn == g_cn
        rhd["neg_true"] += g_cn == 0
        rhd["neg_called"] += cn == 0
        rhd["neg_found"] += cn == 0 and g_cn == 0
        for r in rows:
            sy = r["system"]
            if sy not in truth:
                continue
            st = stats[sy]
            st["n"] += 1
            if r["phenotype"] == t.NOT_TYPED or sy in t.NOT_ASSESSABLE:
                st["not_typed"] += 1
                continue
            # the genome can check the call only where it typed every variant of both answers' alleles
            names = set(r["alleles"].split("/")) | set(truth[sy][1].split("/"))
            need = {variants.get((sy, v)) for a in alleles[sy] if a["name"] in names for v in a["variants"]}
            if any(x is not None and x not in typed_sites for x in need):
                st["uncheckable"] += 1
                continue
            ex = r["phenotype"]
            if sy == "RHCE":  # the genomes cannot type C/c (the rhc command checks it against assemblies): E/e
                ex = " ".join(x for x in ex.split() if x[0] in "Ee")
            ok = ex == truth[sy][0]
            st["typed"] += 1
            st["phen_ok"] += ok
            st["allele_ok"] += "/".join(sorted(r["alleles"].split("/"))) == truth[sy][1]
            st["ambiguous"] += r["ambiguous"]
            if not ok:
                detail.append((s, panel[s][1], sy, r["phenotype"], truth[sy][0], r["alleles"], truth[sy][1],
                               r["note"]))
    print(f"half {a.half}  mapq {a.mapq}  min depth {a.min_depth}  RHD cuts {t.RHD_CUTS}")
    print("system\tsamples\tnot_typed\tgenome_cannot_check\tcompared\tphenotype_agrees\tshare\talleles_agree\tambiguous")
    for sy in sorted(stats, key=lambda x: (x not in t.CLINICAL, x)):
        st = stats[sy]
        sh = st["phen_ok"] / st["typed"] if st["typed"] else 0
        print(f"{sy}\t{st['n']}\t{st['not_typed']}\t{st['uncheckable']}\t{st['typed']}\t{st['phen_ok']}\t{sh:.3f}\t"
              f"{st['allele_ok']}\t{st['ambiguous']}")
    print(f"RHD copies exact {rhd['copies_exact']}/{rhd['n']}; RhD negative (no RHD): genome {rhd['neg_true']}, "
          f"called {rhd['neg_called']}, both {rhd['neg_found']}")
    secs = [m["seconds"] for m in meas.values()]
    print(f"measure time per exome (two pileups) median {sorted(secs)[len(secs) // 2]} s")
    if a.phenotypes:  # every sample's exome and genome phenotype: antigen frequencies against published ones
        with open(a.phenotypes, "w") as f:
            f.write("sample\tpopulation\tsystem\texome\tgenome\n")
            for x in phens:
                f.write("\t".join(x) + "\n")
    if a.detail:
        with open(a.detail, "w") as f:
            f.write("sample\tpopulation\tsystem\texome\tgenome\texome_alleles\tgenome_alleles\tnote\n")
            for d in detail:
                f.write("\t".join(map(str, d)) + "\n")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("regions")
    p.add_argument("--targets", required=True)
    p.add_argument("--out", required=True)
    p = sp.add_parser("genomes")
    p.add_argument("--regions", required=True)
    p.add_argument("--out", required=True)
    p = sp.add_parser("panel")
    p.add_argument("--index", required=True)
    p.add_argument("--genomes", required=True)
    p.add_argument("--per-pop", type=int, default=12)
    p.add_argument("--samples", help="take exactly these samples (one per line) instead of --per-pop per population")
    p.add_argument("--out", required=True)
    p = sp.add_parser("slices")
    p.add_argument("--panel", required=True)
    p.add_argument("--regions", required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--dir", required=True)
    p.add_argument("--jobs", type=int, default=16)
    p = sp.add_parser("genome-rhd")
    p.add_argument("--panel", required=True)
    p.add_argument("--index", action="append", required=True)
    p.add_argument("--reference", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--tmp", default="crai")
    p.add_argument("--jobs", type=int, default=16)
    p = sp.add_parser("measure")
    for x in ("--tool", "--panel", "--dir", "--reference", "--cache"):
        p.add_argument(x, required=True)
    p.add_argument("--jobs", type=int, default=16)
    p = sp.add_parser("rhc")
    for x in ("--tool", "--panel", "--dir", "--reference", "--truth", "--cache"):
        p.add_argument(x, required=True)
    p.add_argument("--half", default="tuning")
    p.add_argument("--jobs", type=int, default=16)
    p = sp.add_parser("score")
    for x in ("--tool", "--panel", "--genomes", "--genome-rhd", "--reference", "--cache"):
        p.add_argument(x, required=True)
    p.add_argument("--mapq", type=int, default=20)
    p.add_argument("--min-depth", type=int, default=8)
    p.add_argument("--phenotypes", help="write each sample's exome and genome phenotypes (TSV)")
    p.add_argument("--rhd-cuts")
    p.add_argument("--half", default="tuning")
    p.add_argument("--detail")
    a = ap.parse_args()
    {"regions": regions, "genomes": genomes, "panel": panel, "slices": slices, "genome-rhd": genome_rhd,
     "measure": measure, "score": score, "rhc": rhc}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
