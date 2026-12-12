#!/usr/bin/env python3
"""Evaluate wes_ancestry on 1000 Genomes exomes against gnomAD's genetic ancestry group of the same people.

Truth: the group gnomAD assigned to each 1000 Genomes genome (gnomAD v3.1.2 HGDP + 1000 Genomes subset sample
metadata, `gnomad_population_inference.pop`, a random forest on the genomes' principal components). People gnomAD
left without a group ("oth") are counted apart.

Main panel (`simulate`): every 1000 Genomes person with a gnomAD group, from the 30x genomes' phased calls (NYGC,
3,202 genomes) at the ancestry sites, as exome reads: each person gets the per-site read depth of one laboratory
exome (same capture), and alternative reads drawn from the genotype. Halves by family, alternating within each
population. `--depth-scale 0` writes the genome itself (exact genotypes at every site) for `score --compare`.

Real exomes (`panel`, `counts`): the 1000 Genomes GRCh38 exome CRAMs read remotely at the ancestry sites (about
2 GB per exome over the network, so only a few are counted, as a check of the simulation).

    ancestry_eval.py truth --meta hgdp_1kg_subset_sample_meta.tsv.bgz --out truth.tsv
    ancestry_eval.py simulate --tool wes_ancestry.py --sites ancestry_sites.tsv.gz --truth truth.tsv
        --genotypes dir_with_chrN.bcf --depth lab_counts_dir --ped 3202_samples_ped_population.txt --out sim
        [--depth-scale 1]
    ancestry_eval.py panel --index exome.index --truth truth.tsv --per-pop 12 --out panel.tsv
    ancestry_eval.py counts --tool wes_ancestry.py --panel panel.tsv --sites ancestry_sites.tsv.gz
        --reference hs38DH.fa --dir counts [--jobs 16]
    ancestry_eval.py score --tool wes_ancestry.py --panel sim/panel.tsv --sites ancestry_sites.tsv.gz --dir sim
        [--half tuning] [--spacing 100000] [--min-share 0.5] [--grid] [--detail out.tsv] [--compare genome_dir]
"""
import argparse
import collections
import gzip
import importlib.util
import json
import multiprocessing
import os
import random
import sys
import time

import numpy as np

EBI = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/"  # the GRCh38 exome CRAMs are not on the S3 mirror


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_ancestry", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def truth(a):
    with open(a.out, "w") as out:
        out.write("sample\tpopulation\tgnomad_group\tprob\n")
        f = gzip.open(a.meta, "rt")
        h = f.readline().rstrip("\n").split("\t")
        for line in f:
            t = dict(zip(h, line.rstrip("\n").split("\t")))
            try:
                m = json.loads(t["hgdp_tgp_meta"])
                p = json.loads(t["gnomad_population_inference"])
            except (ValueError, KeyError):
                continue
            if m.get("project") != "1000 Genomes":
                continue
            g = p.get("pop") or "none"
            out.write(f"{t['s']}\t{m.get('population')}\t{g}\t{p.get('prob_' + g, '')}\n")


def panel(a):
    tr = {r[0]: r for r in (line.rstrip("\n").split("\t") for line in open(a.truth)) if r[0] != "sample"}
    urls = {}
    for line in open(a.index):
        if line.startswith("#"):
            continue
        u = line.split("\t")[0]
        s = u.split("/")[-1].split(".")[0]
        if u.endswith(".cram") and s in tr:
            urls[s] = EBI + u.split("/vol1/ftp/", 1)[1] if "/vol1/ftp/" in u else u
    by = collections.defaultdict(list)
    for s in sorted(urls):
        by[tr[s][1]].append(s)
    chosen = []
    for p in sorted(by):
        chosen += sorted(random.Random(p).sample(by[p], min(a.per_pop, len(by[p]))))
    chosen.sort()
    with open(a.out, "w") as f:
        f.write("sample\tpopulation\tgnomad_group\thalf\turl\n")
        for i, s in enumerate(chosen):
            f.write(f"{s}\t{tr[s][1]}\t{tr[s][2]}\t{'tuning' if i % 2 == 0 else 'held_out'}\t{urls[s]}\n")
    print(len(chosen), "people from", len(by), "populations")


def counts_one(x):
    tool, s, url, sites_path, ref, d = x
    out = os.path.join(d, s + ".npy")
    if os.path.exists(out):
        return s, "cached", 0
    t = load_tool(tool)
    sites, _ = t.load_sites(sites_path, spacing=0)
    t0 = time.time()
    cwd = os.getcwd()
    os.chdir(d)  # samtools writes remote CRAM indexes into the working directory
    try:
        n = t.count_reads(url, ref, sites)
    except Exception as e:  # noqa: BLE001
        return s, f"failed: {e}", 0
    finally:
        for f in os.listdir("."):
            if f.endswith(".crai") and s in f:
                os.remove(f)
        os.chdir(cwd)
    np.save(out, n.astype(np.int32))
    return s, "ok", round(time.time() - t0, 1)


def counts(a):
    os.makedirs(a.dir, exist_ok=True)
    rows = [line.rstrip("\n").split("\t") for line in open(a.panel)][1:]
    todo = [(os.path.abspath(a.tool), r[0], r[4], os.path.abspath(a.sites), os.path.abspath(a.reference),
             os.path.abspath(a.dir)) for r in rows]
    with multiprocessing.Pool(a.jobs) as p:
        for s, st, sec in p.imap_unordered(counts_one, todo):
            print(s, st, sec, flush=True)


def families(ped):
    """{sample: family} from the 1000 Genomes 3,202-sample pedigree (relatives stay in the same half)."""
    fam = {}
    for line in open(ped):
        t = line.split()
        if t and t[0] != "FamilyID":
            fam[t[1]] = t[0]
    return fam


def simulate(a):
    """Exome read counts simulated from the 30x genome genotypes of every 1000 Genomes person with a gnomAD group.

    Each person gets the per-site read depth of one lab exome (the same capture, so sites the kit misses stay
    empty), times --depth-scale, and alternative reads drawn binomially from the genotype with the tool's error
    rate. The halves are by family, alternating within each population in family order."""
    import subprocess
    t = load_tool(a.tool)
    sites, _ = t.load_sites(a.sites, spacing=0)
    idx = {(c, p): i for i, (c, p, _, _) in enumerate(sites)}
    tr = {r[0]: r for r in (line.rstrip("\n").split("\t") for line in open(a.truth)) if r[0] != "sample"}
    samples = None
    dose = None
    for c in range(1, 23):
        bcf = os.path.join(a.genotypes, f"chr{c}.bcf")
        if samples is None:
            samples = subprocess.run(["bcftools", "query", "-l", bcf], capture_output=True, text=True,
                                     check=True).stdout.split()
            dose = np.full((len(sites), len(samples)), -1, np.int8)
        q = subprocess.Popen(["bcftools", "query", "-f", "%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n", bcf],
                             stdout=subprocess.PIPE, text=True)
        for line in q.stdout:
            x = line.rstrip("\n").split("\t")
            i = idx.get((x[0].removeprefix("chr"), int(x[1])))
            if i is None:
                continue
            _, _, r, alt = sites[i]
            if (x[2], x[3]) == (r, alt):
                flip = False
            elif (x[2], x[3]) == (alt, r):
                flip = True
            else:
                continue
            g = np.array([-1 if "." in gt else int(gt[0]) + int(gt[-1]) for gt in x[4:]], np.int8)
            dose[i] = np.where(g < 0, -1, 2 - g) if flip else g
        q.wait()
    depth_files = sorted(f for f in os.listdir(a.depth) if f.endswith(".npy"))
    depths = [np.load(os.path.join(a.depth, f)).sum(1) for f in depth_files]
    fam = families(a.ped)
    keep = [j for j, s in enumerate(samples) if s in tr]
    os.makedirs(a.out, exist_ok=True)
    e = t.ERROR
    for j in keep:
        s = samples[j]
        rng = np.random.default_rng(int.from_bytes(s.encode(), "little") % 2**32)
        g = dose[:, j]
        if a.depth_scale <= 0:  # the genome itself: every genotyped site, as 30 reads with the exact genotype
            d = np.where(g < 0, 0, 30)
            alt = np.where(g < 0, 0, 15 * g)
        else:
            d = rng.binomial(depths[rng.integers(len(depths))].astype(np.int64), min(1.0, a.depth_scale))
            p = np.where(g == 0, e, np.where(g == 1, 0.5, 1 - e))
            d = np.where(g < 0, 0, d)
            alt = rng.binomial(d, p)
        np.save(os.path.join(a.out, s + ".npy"), np.stack([d - alt, alt], 1).astype(np.int32))
    by = collections.defaultdict(list)
    for j in keep:
        s = samples[j]
        by[tr[s][1]].append(fam.get(s, s))
    half = {}
    for p, fs in by.items():
        for k, f_ in enumerate(sorted(set(fs))):
            half[(p, f_)] = "tuning" if k % 2 == 0 else "held_out"
    with open(os.path.join(a.out, "panel.tsv"), "w") as o:
        o.write("sample\tpopulation\tgnomad_group\thalf\tsource\n")
        for j in keep:
            s = samples[j]
            o.write(f"{s}\t{tr[s][1]}\t{tr[s][2]}\t{half[(tr[s][1], fam.get(s, s))]}\tsimulated\n")
    print(len(keep), "people;", int((dose >= 0).any(1).sum()), "of", len(sites), "sites genotyped;",
          len(depths), "depth profiles; depth scale", a.depth_scale)


def thin_mask(sites, spacing):
    last, m = {}, np.zeros(len(sites), bool)
    for i, (c, p, _, _) in enumerate(sites):
        if p - last.get(c, -spacing) >= spacing:
            m[i] = True
            last[c] = p
    return m


_W = {}


def _fit_one(item):
    s, n = item
    t, fs = _W["t"], _W["f"]
    cov = n.sum(1) > 0
    if cov.sum() < t.MIN_SITES:
        return s, None, int(cov.sum())
    q, _ = t.fit(t.likelihoods(n[cov]), fs[cov])
    return s, q, int(cov.sum())


def evaluate(t, data, f, mask, min_shares, jobs=16):
    """{min_share: {sample: (call, q, sites)}} for one site set."""
    _W.update(t=t, f=f[mask])
    out = {m: {} for m in min_shares}
    with multiprocessing.get_context("fork").Pool(jobs) as p:
        for s, q, k in p.imap_unordered(_fit_one, ((s, n[mask]) for s, n in data.items()), chunksize=8):
            for m in min_shares:
                out[m][s] = ("not assessed", None, k) if q is None else (t.assign(q, m), q, k)
    return out


def summary(res, truth):
    c = collections.Counter()
    for s, (call, q, _) in res.items():
        g = truth[s]
        if g in ("oth", "none"):
            c["no_truth"] += 1
            c["no_truth_admixed"] += call == "admixed"
            continue
        c["n"] += 1
        c["right"] += call == g
        c["admixed"] += call == "admixed"
        c["wrong"] += call not in (g, "admixed", "not assessed")
    return c


def score(a):
    t = load_tool(a.tool)
    sites, f = t.load_sites(a.sites, spacing=0)
    rows = [line.rstrip("\n").split("\t") for line in open(a.panel)][1:]
    rows = [r for r in rows if r[3] in a.half.split(",") and os.path.exists(os.path.join(a.dir, r[0] + ".npy"))]
    truth = {r[0]: r[2] for r in rows}
    pop = {r[0]: r[1] for r in rows}
    data = {r[0]: np.load(os.path.join(a.dir, r[0] + ".npy")) for r in rows}  # int32: 3,202 people fit in memory
    print(f"half {a.half}: {len(data)} exomes, {len(sites)} sites before thinning")
    if a.grid:
        shares = [0.5, 0.6, 0.7, 0.75, 0.8, 0.9]
        for sp in (0, 10000, 30000, 100000, 300000):
            mask = thin_mask(sites, sp)
            res = evaluate(t, data, f, mask, shares)
            for m in shares:
                c = summary(res[m], truth)
                print(f"spacing {sp:>6} sites {mask.sum():>6} min_share {m:.2f}: right {c['right']}/{c['n']}, "
                      f"admixed {c['admixed']}, wrong {c['wrong']}; no truth {c['no_truth']}")
        return
    mask = thin_mask(sites, a.spacing)
    t0 = time.time()
    res = evaluate(t, data, f, mask, [a.min_share])[a.min_share]
    fit_s = (time.time() - t0) / max(1, len(data))
    c = summary(res, truth)
    print(f"spacing {a.spacing}, {mask.sum()} sites, min share {a.min_share}")
    print(f"group agrees with gnomAD: {c['right']}/{c['n']}; admixed {c['admixed']}; wrong group {c['wrong']}; "
          f"gnomAD without a group: {c['no_truth']} ({c['no_truth_admixed']} called admixed)")
    conf = collections.Counter((truth[s], r[0]) for s, r in res.items())
    groups = sorted({g for g, _ in conf})
    calls = sorted({k for _, k in conf})
    print("gnomAD \\ exome\t" + "\t".join(calls))
    for g in groups:
        print(g + "\t" + "\t".join(str(conf[(g, k)]) for k in calls))
    sites_used = sorted(r[2] for r in res.values())
    print(f"sites with reads: median {sites_used[len(sites_used) // 2]}; fit {fit_s:.2f} s per exome")
    if a.compare:
        # the same model on the person's genome (exact genotypes at every site): its group against gnomAD's, and
        # the distance of the exome's shares from the genome's (half the summed absolute differences)
        gdata = {s: np.load(os.path.join(a.compare, s + ".npy")) for s in data}
        gres = evaluate(t, gdata, f, np.ones(len(sites), bool), [a.min_share])[a.min_share]
        gc = summary(gres, truth)
        dist = sorted(0.5 * float(np.abs(res[s][1] - gres[s][1]).sum()) for s in data
                      if res[s][1] is not None and gres[s][1] is not None)
        same = sum(res[s][0] == gres[s][0] for s in data)
        print(f"genome (all sites, exact genotypes): group agrees with gnomAD {gc['right']}/{gc['n']}, admixed "
              f"{gc['admixed']}, wrong {gc['wrong']}; exome call = genome call {same}/{len(data)}")
        print(f"distance of the exome shares from the genome's: median {dist[len(dist) // 2]:.3f}, 95th percentile "
              f"{dist[int(0.95 * (len(dist) - 1))]:.3f}, max {dist[-1]:.3f}")
    if a.detail:
        with open(a.detail, "w") as o:
            o.write("sample\tpopulation\tgnomad_group\tcall\tsites\t" + "\t".join(t.GROUPS) + "\n")
            for s, (call, q, nsites) in sorted(res.items()):
                qs = "\t".join(f"{v:.3f}" for v in q) if q is not None else "\t".join("" for _ in t.GROUPS)
                o.write(f"{s}\t{pop[s]}\t{truth[s]}\t{call}\t{nsites}\t{qs}\n")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    p = sp.add_parser("truth")
    p.add_argument("--meta", required=True)
    p.add_argument("--out", required=True)
    p = sp.add_parser("panel")
    p.add_argument("--index", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--per-pop", type=int, default=12)
    p.add_argument("--out", required=True)
    p = sp.add_parser("counts")
    for x in ("--tool", "--panel", "--sites", "--reference", "--dir"):
        p.add_argument(x, required=True)
    p.add_argument("--jobs", type=int, default=16)
    p = sp.add_parser("simulate")
    for x in ("--tool", "--sites", "--truth", "--genotypes", "--depth", "--ped", "--out"):
        p.add_argument(x, required=True)
    p.add_argument("--depth-scale", type=float, default=1.0)
    p = sp.add_parser("score")
    for x in ("--tool", "--panel", "--sites", "--dir"):
        p.add_argument(x, required=True)
    p.add_argument("--half", default="tuning")
    p.add_argument("--spacing", type=int, default=100000)
    p.add_argument("--min-share", type=float, default=0.5)
    p.add_argument("--grid", action="store_true")
    p.add_argument("--detail")
    p.add_argument("--compare", help="directory of the same people's genome counts (simulate --depth-scale 0)")
    a = ap.parse_args()
    {"truth": truth, "panel": panel, "counts": counts, "simulate": simulate, "score": score}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
