#!/usr/bin/env python3
"""Evaluate wes_paralog (pseudogene-derived disease alleles of CYP21A2 and GBA1) against phased-assembly truth.

Truth: tests/paralog_truth.py on the HPRC release 2 assemblies: per person, the gene copies of both haplotypes, the
ClinVar pathogenic alleles each carries, and each copy's sequence at every wes_paralog site. Healthy copies at a
site = copies without the pseudogene's sequence there; a disease haplotype has no copy free of pathogenic alleles.
Exomes: the 1000 Genomes GRCh38 exome CRAMs (several capture kits) of the same people, read remotely over the
gene and pseudogene loci and the control exons (measure: each slice is measured and deleted; the cache keeps the
measurements). Exomes of other 1000 Genomes people (no truth) are measured too, as kit-reference material only.
Each exome is calibrated against the K most similar exomes by control-exon depth profile (never itself, never a
held-out exome), as a laboratory builds one kit reference from its own exomes of one kit; the kit reference assumes
two healthy copies at each site, which most people have.
People with truth are split by their position in the sorted list (even: tuning, odd: held out).
Few of these people carry a disease allele, so carriers are also simulated in the exome counts of the people without
one (their truth: two healthy copies at every disease site), with a fixed random seed:
  conversion  at one disease site, each healthy fragment becomes a pseudogene fragment with probability 1/2 (one of
              the two healthy copies converted);
  fusion      the CYP21A2 30-kb deletion (a CYP21A1P/CYP21A2 fusion gene, junction after exon 3): healthy fragments
              halved (binomial) at the sites 5' of the junction, pseudogene fragments halved 3' of it;
  deletion    the gene lost on one chromosome: healthy fragments halved at every site.
Settings (METHOD, K, CUT, MIN_FRAGMENTS) are chosen on the tuning half: people called without a disease allele at
<= MAX_FALSE_PEOPLE of the real negatives first, then the most simulated carriers found, then the fewest false calls.
Every result is reported on the held-out half: real disease sites and people found, false calls (sites, people),
simulated carriers found by kind and site, and the healthy-copy estimates against the truth.

    paralog_eval.py panel --tool wes_paralog.py --samples hprc_ids.txt --exome-index exome.index --extra 300
        --out panel.tsv
    paralog_eval.py measure --tool wes_paralog.py --panel panel.tsv --reference ref.fa --regions regions.bed
        --cache c.jsonl [--jobs 12]
    paralog_eval.py score --tool wes_paralog.py --panel panel.tsv --truth-dir dir --cache c.jsonl
"""
import argparse
import collections
import importlib.util
import itertools
import json
import math
import multiprocessing
import os
import random
import resource
import statistics
import subprocess
import tempfile
import time

GRID = {"method": ("share", "depth", "combo"), "k": (20, 40, 80), "cut": (0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4),
        "min_fragments": (10, 20, 40)}
MAX_FALSE_PEOPLE = 0.02
GENES = ("CYP21A2", "GBA1")
FUSION_JUNCTION = 32039140   # CYP21A2 sites 5' of this position (through exon 3) take the CYP21A1P sequence
SEED = 7


def thin(n, p, rng):
    return sum(1 for _ in range(n) if rng.random() < p)


def spike(m, sites, kind, rng, site_id=None, gene="CYP21A2"):
    """a copy of the measurement with a simulated carrier (see the module help)"""
    counts = {k: dict(v) for k, v in m["counts"].items()}
    for s in sites:
        if s["gene"] != gene:
            continue
        c = counts.get(s["id"])
        if c is None:
            continue
        if kind == "conversion" and s["id"] == site_id:
            g, o = thin(c["gene"], 0.5, rng), thin(c["other"], 0.5, rng)
            c["pseudo"] += (c["gene"] - g) + (c["other"] - o)
            c["gene"], c["other"] = g, o
        elif kind == "fusion":
            if s["gl"] <= FUSION_JUNCTION:
                c["gene"], c["other"] = thin(c["gene"], 0.5, rng), thin(c["other"], 0.5, rng)
            else:
                c["pseudo"] = thin(c["pseudo"], 0.5, rng)
        elif kind == "deletion":
            c["gene"], c["other"] = thin(c["gene"], 0.5, rng), thin(c["other"], 0.5, rng)
    return {"counts": counts, "norm": m["norm"]}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_paralog", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def truth_table(d, tool):
    """{sample: {gene: {"haps": n haplotypes with truth, "disease_haps": n, "healthy": {site id: copies},
    "alleles": [...]}}}; people need both haplotypes for a gene"""
    out = collections.defaultdict(dict)
    sites = tool.load_sites()
    for gene in GENES:
        ids = [s["id"] for s in sites if s["gene"] == gene]
        haps = collections.defaultdict(dict)
        path = os.path.join(d, f"truth_{gene}.jsonl")
        if not os.path.exists(path):
            continue
        for line in open(path):
            x = json.loads(line)
            if "copies" in x:
                haps[x["sample"]][x["hap"]] = x["copies"]
        for s, h in haps.items():
            if len(h) < 2:
                continue
            healthy = {i: 0 for i in ids}
            alleles, disease = [], 0
            for copies in h.values():
                if not any(not c["pathogenic"] for c in copies):
                    disease += 1
                for c in copies:
                    for i, k in zip(ids, c["sites"]):
                        healthy[i] += k in "go"   # not the pseudogene's sequence (a common gene variant is healthy)
                gene_like = [c for c in copies if len(c["pathogenic"]) <= 3]
                for c in gene_like:
                    alleles += c["pathogenic"]
            out[s][gene] = {"disease_haps": disease, "healthy": healthy, "alleles": sorted(set(alleles)),
                            "copies": [len(c) for c in h.values()]}
    return out


def panel(a):
    tool = load_tool(a.tool)
    urls, pops = {}, {}
    for line in open(a.exome_index):
        if line.startswith("#"):
            continue
        u = line.split("\t")[0]
        if u.endswith(".exome.cram"):
            s = u.split("/")[-3]
            urls[s] = u.replace("ftp:/ftp.", "https://ftp.").replace("ftp://ftp.", "https://ftp.")
            pops[s] = u.split(".")[-3]
    assembled = set(open(a.samples).read().split())
    with_truth = sorted(s for s in assembled if s in urls)
    rest = sorted(s for s in urls if s not in assembled)
    random.Random(1).shuffle(rest)
    with open(a.out, "w") as f:
        for s in with_truth:
            f.write(f"{s}\t{pops[s]}\ttruth\t{urls[s]}\n")
        for s in rest[:a.extra]:
            f.write(f"{s}\t{pops[s]}\tkit\t{urls[s]}\n")
    print(len(with_truth), "exomes of assembled people;", min(a.extra, len(rest)), "kit-reference exomes")


W = {}


def init(tool, ref, regions):
    W.update(tool=load_tool(tool), ref=ref, regions=regions)


def profile(norm_regions):
    vals = [v for _k, v in sorted(norm_regions.items())]
    med = statistics.median([v for v in vals if v > 0] or [1])
    return [round(math.log((v + 1) / (med + 1)), 3) for v in vals]


def measure_one(x):
    s, url = x
    tool = W["tool"]
    d = tempfile.mkdtemp(dir=os.path.expanduser("~/eh/pseudo/slices"))
    bam = os.path.join(d, s + ".bam")
    try:
        for _try in range(3):
            t0 = time.time()
            r = subprocess.run(["samtools", "view", "-b", "-M", "-L", W["regions"], "-T", W["ref"], "-o", bam, url],
                               capture_output=True, text=True)
            if r.returncode == 0 and subprocess.run(["samtools", "index", bam]).returncode == 0:
                break
            time.sleep(10)
        else:
            return {"sample": s, "error": r.stderr[-300:]}
        fetch = time.time() - t0
        t1 = time.time()
        m = tool.measure(bam)
        prof = profile(control_profile(tool, bam))
        return {"sample": s, "counts": m["counts"], "norm": m["norm"], "profile": prof,
                "fetch_s": round(fetch, 1), "measure_s": round(time.time() - t1, 2),
                "rss_mb": round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)}
    finally:
        for fn in os.listdir(d):
            os.remove(os.path.join(d, fn))
        os.rmdir(d)


def control_profile(tool, bam):
    """depth of every control exon (the capture kit's fingerprint, for choosing similar exomes)"""
    pfx = tool.prefix_of(bam, None)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for line in open(tool.CONTROLS):
            c, s, e, g, gene = line.rstrip("\n").split("\t")
            f.write(f"{pfx}{c}\t{s}\t{e}\t{s}\n")
        bed = f.name
    res = subprocess.run(["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j", bed, bam],
                         capture_output=True, text=True, check=True)
    os.unlink(bed)
    out = {}
    for line in res.stdout.splitlines():
        c, s, e, n, tot = line.split("\t")[:5]
        out[f"{c}:{s}"] = int(tot) / max(1, int(e) - int(s))
    return out


def measure(a):
    os.makedirs(os.path.expanduser("~/eh/pseudo/slices"), exist_ok=True)
    done = set()
    if os.path.exists(a.cache):
        for line in open(a.cache):
            j = json.loads(line)
            if "error" not in j:
                done.add(j["sample"])
    todo = [(t[0], t[3]) for t in (l.rstrip("\n").split("\t") for l in open(a.panel)) if t[0] not in done]
    print(f"{len(done)} cached, {len(todo)} to measure", flush=True)
    t0 = time.time()
    with open(a.cache, "a") as out, multiprocessing.Pool(a.jobs, initializer=init,
                                                         initargs=(a.tool, a.reference, a.regions)) as pool:
        for k, r in enumerate(pool.imap_unordered(measure_one, todo), 1):
            out.write(json.dumps(r) + "\n")
            out.flush()
            if k % 50 == 0:
                print(f"  {k}/{len(todo)}, {time.time() - t0:.0f} s", flush=True)


def corr(a, b):
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num / den if den else 0.0


def score(a):
    tool = load_tool(a.tool)
    sites = {s["id"]: s for s in tool.load_sites()}
    truth = truth_table(a.truth_dir, tool)
    kind, pop = {}, {}
    for t in (l.rstrip("\n").split("\t") for l in open(a.panel)):
        kind[t[0]], pop[t[0]] = t[2], t[1]
    cache = {}
    for line in open(a.cache):
        j = json.loads(line)
        if "error" not in j:
            cache[j["sample"]] = j
    ids = sorted(s for s in cache if kind.get(s) == "truth" and s in truth)
    tune, held = ids[0::2], ids[1::2]
    pool = [s for s in cache if s not in set(held)]   # kit material: tuning and kit-only exomes, never held out
    print(f"exomes: {len(tune)} tuning, {len(held)} held out (with truth); kit pool {len(pool)}")
    for gene in GENES:
        for part, xs in (("tuning", tune), ("held-out", held)):
            have = [s for s in xs if gene in truth[s]]
            print(f"  {gene} {part}: truth for {len(have)}; disease haplotypes "
                  f"{dict(collections.Counter(truth[s][gene]['disease_haps'] for s in have))}; alleles on gene-like "
                  f"copies: {dict(collections.Counter(x for s in have for x in truth[s][gene]['alleles']))}")
    sim = {}

    def neighbours(s, k):
        if s not in sim:
            sim[s] = [t for _c, t in sorted(((corr(cache[s]["profile"], cache[t]["profile"]), t)
                                             for t in pool if t != s), reverse=True)]
        return sim[s][:k]

    kits = {}

    def kit_for(s, k):
        if (s, k) not in kits:
            kits[(s, k)] = tool.reference_from([cache[t] for t in neighbours(s, k)])
        return kits[(s, k)]

    def evaluate(xs, p):
        out = []
        for s in xs:
            est = tool.estimate(cache[s], kit_for(s, p["k"]), p["cut"], p["min_fragments"], method=p["method"])
            out.append((s, est))
        return out

    def site_stats(out, gene):
        """disease sites: (true positive, positives, false positive, negatives, not called)"""
        tp = pos = fp = neg = nc = 0
        for s, est in out:
            if gene not in truth[s]:
                continue
            found = {f["site"] for f in est[gene]["found"]}
            for r in est[gene]["sites"]:
                if not r["disease"]:
                    continue
                t = truth[s][gene]["healthy"][r["site"]]
                if r["healthy_copies"] is None or r["healthy"] + r["pseudogene"] < p_now["min_fragments"]:
                    nc += 1
                    continue
                if t < 2:
                    pos += 1
                    tp += r["site"] in found
                else:
                    neg += 1
                    fp += r["site"] in found
        return tp, pos, fp, neg, nc

    def person_stats(out, gene):
        """people: (disease haplotype found, people with one, false calls among people without)"""
        tp = pos = fp = neg = 0
        for s, est in out:
            if gene not in truth[s]:
                continue
            called = bool(est[gene]["found"])
            if truth[s][gene]["disease_haps"]:
                pos += 1
                tp += called
            else:
                neg += 1
                fp += called
        return tp, pos, fp, neg

    site_list = list(tool.load_sites())

    def negatives(xs):
        return [s for s in xs if all(g in truth[s] and not truth[s][g]["disease_haps"]
                                     and min(truth[s][g]["healthy"][i] for i in truth[s][g]["healthy"]
                                             if sites[i]["clinvar"]) >= 2 for g in GENES)]

    def simulate(xs, p, detail=None):
        """simulated carriers among the people without a disease allele: {kind: [found, total]}"""
        rng = random.Random(SEED)
        res = collections.defaultdict(lambda: [0, 0])
        for s in negatives(xs):
            kit = kit_for(s, p["k"])
            base = tool.estimate(cache[s], kit, p["cut"], p["min_fragments"], method=p["method"])
            for gene in GENES:
                for r in base[gene]["sites"]:
                    if not r["disease"] or r["healthy_copies"] is None:
                        continue
                    est = tool.estimate(spike(cache[s], site_list, "conversion", rng, r["site"], gene), kit,
                                        p["cut"], p["min_fragments"], method=p["method"])
                    hit = r["site"] in {f["site"] for f in est[gene]["found"]}
                    res[f"{gene} conversion"][0] += hit
                    res[f"{gene} conversion"][1] += 1
                    if detail is not None:
                        detail[(gene, r["name"][:40])].append(hit)
                for kind in (("fusion", "deletion") if gene == "CYP21A2" else ("deletion",)):
                    est = tool.estimate(spike(cache[s], site_list, kind, rng, gene=gene), kit, p["cut"],
                                        p["min_fragments"], method=p["method"])
                    res[f"{gene} {kind}"][0] += bool(est[gene]["found"])
                    res[f"{gene} {kind}"][1] += 1
        return res

    def people_false(out):
        return sum(1 for s, est in out if any(g in truth[s] and not truth[s][g]["disease_haps"]
                                              and est[g]["found"] for g in GENES))

    best = None
    for vals in itertools.product(*GRID.values()):
        p_now = dict(zip(GRID, vals))
        out = evaluate(tune, p_now)
        tot = [0, 0, 0, 0, 0]
        for gene in GENES:
            tot = [x + y for x, y in zip(tot, site_stats(out, gene))]
        tp, pos, fp, neg, nc = tot
        pf = people_false(out)
        sim_res = simulate(tune, p_now)
        found = sum(v[0] for v in sim_res.values())
        total = sum(v[1] for v in sim_res.values())
        key = (pf <= MAX_FALSE_PEOPLE * len(tune), found / max(1, total), -pf, -fp)
        print(f"   tuning {p_now}: people falsely called {pf}/{len(tune)}; real disease sites found {tp}/{pos}, "
              f"false {fp}/{neg}, not called {nc}; simulated carriers found {found}/{total} "
              + ", ".join(f"{k} {v[0]}/{v[1]}" for k, v in sorted(sim_res.items())), flush=True)
        if best is None or key > best[0]:
            best = (key, p_now)
    p_now = best[1]
    print(f"chosen on the tuning half: {p_now} (tool defaults: METHOD {tool.METHOD}, CUT {tool.CUT}, "
          f"MIN_FRAGMENTS {tool.MIN_FRAGMENTS})")
    for part, xs in (("tuning", tune), ("held-out", held)):
        detail = collections.defaultdict(list)
        sim_res = simulate(xs, p_now, detail)
        print(f"== simulated carriers, {part} ({len(negatives(xs))} people without a disease allele): "
              + ", ".join(f"{k} {v[0]}/{v[1]} ({100 * v[0] / max(1, v[1]):.0f} %)" for k, v in sorted(sim_res.items())))
        print("   conversions found by site: " + "; ".join(f"{g} {n} {sum(v)}/{len(v)}"
                                                         for (g, n), v in sorted(detail.items())))
    for part, xs in (("tuning", tune), ("held-out", held)):
        out = evaluate(xs, p_now)
        for gene in GENES:
            tp, pos, fp, neg, nc = site_stats(out, gene)
            ptp, ppos, pfp, pneg = person_stats(out, gene)
            print(f"== {gene} {part}: disease sites with < 2 healthy copies found {tp}/{pos}; false calls {fp}/{neg} "
                  f"({100 * fp / max(1, neg):.2f} %); not called (few reads) {nc}")
            print(f"   people with a disease haplotype found {ptp}/{ppos}; people called without one {pfp}/{pneg}")
            err = collections.Counter()
            for s, est in out:
                if gene not in truth[s]:
                    continue
                for r in est[gene]["sites"]:
                    if r["disease"] and r["healthy_copies"] is not None:
                        t = truth[s][gene]["healthy"][r["site"]]
                        err[(min(t, 3), min(3, round(r["healthy_copies"])))] += 1
                for f in est[gene]["found"]:
                    t = truth[s][gene]["healthy"][f["site"]]
                    print(f"   call {s} {pop[s]} {f['name'][:50]} est {f['healthy_copies']} share {f['healthy_share']}"
                          f" truth healthy {t} disease haps {truth[s][gene]['disease_haps']}")
                for r in est[gene]["sites"]:
                    t = truth[s][gene]["healthy"][r["site"]]
                    if r["disease"] and t < 2 and r["site"] not in {f["site"] for f in est[gene]["found"]}:
                        print(f"   missed {s} {pop[s]} {r['name'][:50]} est {r['healthy_copies']} "
                              f"fragments {r['healthy']}+{r['pseudogene']} truth healthy {t}")
            print("   healthy copies at disease sites, truth -> estimate rounded:", dict(sorted(err.items())))
    f = [cache[s]["fetch_s"] for s in ids]
    m = [cache[s]["measure_s"] for s in ids]
    print(f"remote slice fetch median {statistics.median(f):.0f} s; measurement median {statistics.median(m):.2f} s; "
          f"worker peak memory max {max(cache[s]['rss_mb'] for s in ids)} MB")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("panel")
    for k in ("tool", "samples", "exome-index", "out"):
        p.add_argument("--" + k, required=True)
    p.add_argument("--extra", type=int, default=300)
    m = sub.add_parser("measure")
    for k in ("tool", "panel", "reference", "regions", "cache"):
        m.add_argument("--" + k, required=True)
    m.add_argument("--jobs", type=int, default=12)
    s = sub.add_parser("score")
    for k in ("tool", "panel", "truth-dir", "cache"):
        s.add_argument("--" + k, required=True)
    a = ap.parse_args(argv)
    {"panel": panel, "measure": measure, "score": score}[a.cmd](a)


if __name__ == "__main__":
    main()
