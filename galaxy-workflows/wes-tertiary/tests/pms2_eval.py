#!/usr/bin/env python3
"""Evaluate wes_pms2 (PMS2 exons 11-15) against phased-assembly truth, with FreeBayes as the workflow's baseline.

Truth: tests/pms2_truth.py on the HPRC release 2 assemblies: per haplotype, each copy of PMS2's block (PMS2 and
PMS2CL windows), its differences from the block over the targets and the exons it covers. A person's pooled truth is
every difference carried by any of their copies, less PMS2CL's own reference sequence (data/pms2_psv.tsv), split into
those carried by a PMS2 copy and those on PMS2CL only.
Exomes: the 1000 Genomes GRCh38 exome CRAMs of the same people (and 300 others as kit-reference material), sliced
remotely over both loci and the control exons; the slices are kept for the simulations.
Per exome: the tool's measurement, and FreeBayes as the workflow runs it (--min-mapping-quality 30
--min-base-quality 20, then QUAL >= 20 and DP >= 10; bcftools norm -m -any -a).
Simulated variants (people with truth only; fixed seed): SPIKES ClinVar pathogenic or likely pathogenic SNVs of the
targets per person (not PMS2CL differences, not where the person has a variant), in batches of sites >= SPACING bp
apart, written into the reads of the slice: a read pair placed on PMS2 with mapping quality >= 30 carries the variant
with probability 1/2 (it comes from PMS2, one of whose two copies has it), one placed on PMS2CL with mapping quality
>= 30 never, any other with 1/4 (one of four copies). The tool and FreeBayes are run on each spiked slice.
Simulated exon losses (count level): over the lost exons, the read pairs placed on PMS2 with mapping quality >= 30
are halved, those of mapping quality < 30 lose a quarter; kinds: exon 15, 14-15, 13-15, 12-15, 11-15.
Kit references: the K exomes with the most similar control-exon depth profile (never itself, never a held-out exome).
Split: people with truth by position in the sorted list (even: tuning, odd: held out).
Settings chosen on the tuning half by a rule fixed before scoring:
  variants   at most MAX_FALSE_PER_PERSON calls per person that no copy carries, then the most simulated variants
             found, then the most real PMS2 variants found;
  exons      people with a simulated or real loss excluded, at most MAX_FALSE_PEOPLE of the others called, then the
             most simulated losses found.

    pms2_eval.py measure --tool wes_pms2.py --panel panel.tsv --reference ref.fa --clinvar cv.vcf.gz
        --freebayes /path/freebayes --cache c.jsonl [--jobs 12]
    pms2_eval.py score --tool wes_pms2.py --panel panel.tsv --truth truth_pms2.jsonl --cache c.jsonl
"""
import argparse
import collections
import gzip
import hashlib
import importlib.util
import itertools
import json
import math
import multiprocessing
import os
import random
import re
import resource
import statistics
import subprocess
import tempfile
import time

import pysam

SLICES = os.path.expanduser("~/pms2/slices")
SPIKES = 40
SPACING = 700
SEED = 11
K = 20
GRID_AF = (0.05, 0.08, 0.10, 0.12, 0.15, 0.18, 0.20)
GRID_ALT = (2, 3, 4, 6, 8)
GRID_DEL = (3.0, 3.2, 3.4, 3.6)
GRID_Z = (2.0, 2.5, 3.0, 3.5, 4.0, 5.0)
MAX_FALSE_PER_PERSON = 0.1
MAX_FALSE_PEOPLE = 0.02
LOSSES = {"exon 15": ["exon 15"], "exons 14-15": ["exon 14", "exon 15"],
          "exons 13-15": ["exon 13", "exon 14", "exon 15"], "exons 12-15": ["exon 12", "exon 13", "exon 14", "exon 15"],
          "exons 11-15": ["exon 11", "exon 12", "exon 13", "exon 14", "exon 15"]}
PATHOGENIC = re.compile(r"CLNSIG=(Pathogenic|Likely_pathogenic|Pathogenic/Likely_pathogenic)[;|]")
W = {}


def load_tool(path):
    spec = importlib.util.spec_from_file_location("wes_pms2", path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


# ---------------------------------------------------------------- measuring

def cl_map(T, ref):
    """block index -> PMS2CL GRCh38 position (the copy is inverted: bases are complementary)"""
    with pysam.FastaFile(ref) as fa:
        c = "chr7" if "chr7" in fa.references else "7"
        cl = fa.fetch(c, T.PMS2CL_LOCUS[0] - 1, T.PMS2CL_LOCUS[1]).upper()
    with tempfile.TemporaryDirectory() as d:
        q = os.path.join(d, "cl.fa")
        open(q, "w").write(">cl\n" + cl + "\n")
        sam = subprocess.run(["minimap2", "-ax", "asm20", "--secondary=no", T.BLOCK_FA, q],
                             capture_output=True, text=True, check=True).stdout
    out = {}
    for line in sam.splitlines():
        if line.startswith("@"):
            continue
        t = line.split("\t", 11)
        flag = int(t[1])
        if flag & 0x904:
            continue
        L = len(cl)
        r, q = int(t[3]) - 1, 0
        for n, op in re.findall(r"(\d+)([MIDNSHP=X])", t[5]):
            n = int(n)
            if op in "M=X":
                for j in range(n):
                    qi = q + j
                    orig = L - 1 - qi if flag & 16 else qi
                    out[r + j] = T.PMS2CL_LOCUS[0] + orig
                r += n
                q += n
            elif op in "IS":
                q += n
            elif op in "DN":
                r += n
    return out


def clinvar_snvs(T, path):
    tg, psv = T.targets(T.load_exons()), T.load_psv()
    out = []
    with pysam.TabixFile(path) as tb:
        c = "7" if "7" in tb.contigs else "chr7"
        for line in tb.fetch(c, T.PMS2_LOCUS[0] - 1, T.PMS2_LOCUS[1]):
            t = line.split("\t")
            p = int(t[1])
            if not (T.in_targets(p, tg) and PATHOGENIC.search(t[7] + ";")):
                continue
            for alt in t[4].split(","):
                if len(t[3]) == 1 and len(alt) == 1 and alt in "ACGT" and (p, t[3], alt) not in psv:
                    out.append((p, t[3], alt, t[2]))
    return sorted(set(out))


def init(tool, ref, clinvar, freebayes, regions):
    T = load_tool(tool)
    W.update(T=T, ref=ref, freebayes=freebayes, regions=regions, map=cl_map(T, ref), snvs=clinvar_snvs(T, clinvar),
             tg=T.targets(T.load_exons()))


def comp(b):
    return {"A": "T", "C": "G", "G": "C", "T": "A"}.get(b, "N")


def freebayes(bam):
    """keys pos:ref:alt of FreeBayes' calls over the targets, filtered as the workflow filters them"""
    T = W["T"]
    pfx = T.prefix_of(bam, W["ref"])
    lo = min(s for _n, s, _e in W["tg"])
    hi = max(e for _n, _s, e in W["tg"])
    fb = subprocess.run([W["freebayes"], "-f", W["ref"], "--min-mapping-quality", "30", "--min-base-quality", "20",
                         "--min-supporting-allele-qsum", "0", "--genotype-variant-threshold", "0",
                         "-r", f"{pfx}7:{lo}-{hi}", bam], capture_output=True, text=True, check=True).stdout
    norm = subprocess.run(["bcftools", "norm", "-m", "-any", "-a", "-f", W["ref"], "-Ou", "-"], input=fb.encode(),
                          capture_output=True, check=True).stdout
    vcf = subprocess.run(["bcftools", "view", "-H", "-i", "QUAL>=20 && INFO/DP>=10", "-"], input=norm,
                         capture_output=True, check=True).stdout.decode()
    out = []
    for line in vcf.splitlines():
        t = line.split("\t")
        p = int(t[1])
        if (T.in_targets(p, W["tg"]) or T.in_targets(p + 1, W["tg"])) and t[4] not in ("*", "."):
            out.append(f"{p}:{t[3]}:{t[4]}")
    return sorted(set(out))


def frag_u(seed, name):
    return int(hashlib.md5(f"{seed}:{name}".encode()).hexdigest()[:8], 16) / 0xFFFFFFFF


def spike_bam(src, dst, spikes, seed):
    """write the spiked SNVs into the reads (see the module help); returns {site: fragments changed}"""
    T, mp = W["T"], W["map"]
    want = {}
    for p, r, a, _id in spikes:
        i = p - T.BLOCK_START
        want[("P", p)] = (p, r, a, False)
        if i in mp:
            want[("C", mp[i])] = (p, r, a, True)
    # pass 1: the placement classes of each fragment covering each site
    cls = collections.defaultdict(set)
    with pysam.AlignmentFile(src) as f:
        reads = list(f.fetch(until_eof=True))
        header = f.header
    for rd in reads:
        if rd.is_unmapped or rd.flag & 0xF04:
            continue
        side = "P" if rd.reference_start < T.PMS2_LOCUS[1] + 1000 else "C"
        for _q, rp in rd.get_aligned_pairs(matches_only=True):
            w = want.get((side, rp + 1))
            if w:
                cls[(w[0], rd.query_name)].add(side + ("30" if rd.mapping_quality >= 30 else ""))
    chosen = set()
    for (p, name), c in cls.items():
        prob = 0.5 if "P30" in c else 0.0 if "C30" in c else 0.25
        if frag_u(f"{seed}:{p}", name) < prob:
            chosen.add((p, name))
    with pysam.AlignmentFile(dst, "wb", header=header) as out:
        for rd in reads:
            if not rd.is_unmapped and not rd.flag & 0xF04:
                side = "P" if rd.reference_start < T.PMS2_LOCUS[1] + 1000 else "C"
                edits = []
                for q, rp in rd.get_aligned_pairs(matches_only=True):
                    w = want.get((side, rp + 1))
                    if w and (w[0], rd.query_name) in chosen:
                        p, r, a, inv = w
                        if rd.query_sequence[q] == (comp(r) if inv else r):
                            edits.append((q, comp(a) if inv else a))
                if edits:
                    s, qq = list(rd.query_sequence), rd.query_qualities
                    for q, b in edits:
                        s[q] = b
                    rd.query_sequence = "".join(s)
                    rd.query_qualities = qq
            out.write(rd)
    pysam.index(dst)
    return {p: sum(1 for (pp, _n) in chosen if pp == p) for p, *_ in spikes}


def batches(snvs, rng, n=SPIKES):
    pool = list(snvs)
    rng.shuffle(pool)
    pool = pool[:n]
    out = []
    for s in sorted(pool):
        for b in out:
            if all(abs(s[0] - x[0]) >= SPACING for x in b):
                b.append(s)
                break
        else:
            out.append([s])
    return out


def control_profile(T, bam):
    pfx = T.prefix_of(bam, None)
    with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as f:
        for line in open(T.CONTROLS):
            c, s, e = line.split("\t")[:3]
            f.write(f"{pfx}{c}\t{s}\t{e}\n")
        bed = f.name
    res = subprocess.run(["samtools", "bedcov", "-Q", "0", "-G", "1796", "-j", bed, bam],
                         capture_output=True, text=True, check=True)
    os.unlink(bed)
    vals = []
    for line in res.stdout.splitlines():
        c, s, e, tot = line.split("\t")[:4]
        vals.append(int(tot) / max(1, int(e) - int(s)))
    med = statistics.median([v for v in vals if v > 0] or [1])
    return [round(math.log((v + 1) / (med + 1)), 3) for v in vals]


def slice_of(s, url):
    bam = os.path.join(SLICES, s + ".bam")
    if os.path.exists(bam + ".bai"):
        return bam, 0.0
    for _try in range(3):
        t0 = time.time()
        r = subprocess.run(["samtools", "view", "-b", "-M", "-L", W["regions"], "-T", W["ref"], "-o", bam, url],
                           capture_output=True, text=True)
        if r.returncode == 0 and subprocess.run(["samtools", "index", bam]).returncode == 0:
            return bam, time.time() - t0
        time.sleep(10)
    raise RuntimeError(r.stderr[-300:])


def measure_one(x):
    s, kind, url, truth_snv_pos = x
    T = W["T"]
    try:
        bam, fetch = slice_of(s, url)
    except RuntimeError as e:
        return {"sample": s, "error": str(e)}
    t1 = time.time()
    m = T.measure(bam, W["ref"])
    out = {"sample": s, "kind": kind, "m": m, "profile": control_profile(T, bam), "fetch_s": round(fetch, 1),
           "measure_s": round(time.time() - t1, 2)}
    if kind != "truth":
        out["rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
        return out
    t2 = time.time()
    out["freebayes"] = freebayes(bam)
    out["freebayes_s"] = round(time.time() - t2, 2)
    rng = random.Random(f"{SEED}:{s}")
    snvs = [v for v in W["snvs"] if v[0] not in truth_snv_pos]
    sp = []
    with tempfile.TemporaryDirectory(dir=SLICES) as d:
        for k, b in enumerate(batches(snvs, rng)):
            dst = os.path.join(d, f"{k}.bam")
            n = spike_bam(bam, dst, b, f"{SEED}:{s}:{k}")
            ms = T.measure(dst, W["ref"])
            fb = set(freebayes(dst))
            for p, r, a, cid in b:
                c = ms["pos"].get(str(p), {"n": 0, "ref": 0, "alt": {}})
                sp.append({"site": f"{p}:{r}:{a}", "clinvar": cid, "pairs_spiked": n[p], "alt": c["alt"].get(a, 0),
                           "tot": c["ref"] + sum(c["alt"].values()), "freebayes": f"{p}:{r}:{a}" in fb})
            for fn in os.listdir(d):
                os.remove(os.path.join(d, fn))
    out["spikes"] = sp
    out["rss_mb"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)
    return out


def truth_positions(path):
    """sample -> positions of all their differences (spikes avoid them)"""
    out = collections.defaultdict(set)
    for line in open(path):
        x = json.loads(line)
        for w in ("PMS2", "PMS2CL"):
            for c in x.get(w, {}).get("copies", []):
                for v in c["variants"]:
                    out[x["sample"]].add(int(v.split(":")[0]))
    return out


def measure(a):
    os.makedirs(SLICES, exist_ok=True)
    done = set()
    if os.path.exists(a.cache):
        for line in open(a.cache):
            j = json.loads(line)
            if "error" not in j:
                done.add(j["sample"])
    tp = truth_positions(a.truth)
    todo = [(t[0], t[2], t[3], tp.get(t[0], set())) for t in (l.rstrip("\n").split("\t") for l in open(a.panel))
            if t[0] not in done]
    if a.limit:
        todo = todo[:a.limit]
    print(f"{len(done)} cached, {len(todo)} to measure", flush=True)
    t0 = time.time()
    with open(a.cache, "a") as out, multiprocessing.Pool(
            a.jobs, initializer=init, initargs=(a.tool, a.reference, a.clinvar, a.freebayes, a.regions)) as pool:
        for k, r in enumerate(pool.imap_unordered(measure_one, todo), 1):
            out.write(json.dumps(r) + "\n")
            out.flush()
            if k % 20 == 0:
                print(f"  {k}/{len(todo)}, {time.time() - t0:.0f} s", flush=True)


# ---------------------------------------------------------------- scoring

def truth_table(path, psv, ref_exons):
    """sample -> {"pms2": set, "cl_only": set, "all": set, "copies": {variant: n}, "exons": {exon: copies},
    "loss": [exons with fewer copies than the reference genome]}; people need both haplotypes of both windows"""
    haps = collections.defaultdict(dict)
    for line in open(path):
        x = json.loads(line)
        if all("copies" in x.get(w, {}) for w in ("PMS2", "PMS2CL")):
            haps[x["sample"]][x["hap"]] = x
    out = {}
    for s, h in haps.items():
        if len(h) < 2:
            continue
        pms2, cl, n, ex = set(), set(), collections.Counter(), collections.Counter()
        for x in h.values():
            for w in ("PMS2", "PMS2CL"):
                for c in x[w]["copies"]:
                    vs = {v for v in c["variants"] if tuple_of(v) not in psv}
                    (pms2 if w == "PMS2" else cl).update(vs)
                    n.update(vs)
                    ex.update(c["exons"])
        out[s] = {"pms2": pms2, "cl_only": cl - pms2, "all": pms2 | cl, "copies": n, "exons": dict(ex),
                  "loss": [e for e, k in ref_exons.items() if ex.get(e, 0) < k]}
    return out


def tuple_of(v):
    p, r, a = v.split(":")
    return int(p), r, a


def corr(a, b):
    ma, mb = statistics.fmean(a), statistics.fmean(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    den = math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))
    return num / den if den else 0.0


def thin(n, p, rng):
    return sum(1 for _ in range(n) if rng.random() < p)


def score(a):
    T = load_tool(a.tool)
    psv = T.load_psv()
    ref_exons = {e: 4 for e in ("exon 12", "exon 13", "exon 14", "exon 15")}
    ref_exons["exon 11"] = 2     # PMS2CL's exon 11 is not whole (a 2-bp deletion): the truth rule counts PMS2 only
    truth = truth_table(a.truth, psv, ref_exons)
    meas = {}
    for line in open(a.cache):
        j = json.loads(line)
        if "error" not in j:
            meas[j["sample"]] = j
    panel = [l.rstrip("\n").split("\t") for l in open(a.panel)]
    people = sorted(s for s, _p, kind, _u in panel if kind == "truth" and s in truth and s in meas)
    tune, held = people[0::2], people[1::2]
    pool_ids = [s for s in meas if s not in held]
    print(f"{len(people)} people with truth and an exome: tuning {len(tune)}, held out {len(held)}; "
          f"kit pool {len(pool_ids)}")

    def neighbours(s):
        p = meas[s]["profile"]
        cand = [(corr(p, meas[o]["profile"]), o) for o in pool_ids if o != s]
        return [o for _c, o in sorted(cand, reverse=True)[:K]]

    kits = {s: T.reference_from([meas[o]["m"] for o in neighbours(s)]) for s in people}

    # ---- variants
    def var_stats(xs, af, alt, detail=False):
        r = collections.Counter()
        rows = []
        for s in xs:
            m, t = meas[s]["m"], truth[s]
            calls = {c["key"] for c in T.variants(m, af, alt, psv)}
            fb = set(meas[s]["freebayes"])
            r["people"] += 1
            r["false"] += len(calls - t["all"])
            r["fb_false"] += len(fb - t["pms2"] - t["cl_only"])
            r["fb_misplaced"] += len(fb & t["cl_only"])
            for v in t["pms2"]:
                r["pms2"] += 1
                r["pms2_found"] += v in calls
                r["pms2_fb"] += v in fb
            for v in t["cl_only"]:
                r["cl"] += 1
                r["cl_found"] += v in calls
            for sp in meas[s]["spikes"]:
                r["spikes"] += 1
                ok = sp["alt"] >= alt and sp["tot"] and sp["alt"] / sp["tot"] >= af
                r["spike_found"] += bool(ok)
                r["spike_fb"] += sp["freebayes"]
                if detail:
                    rows.append((sp["site"], ok, sp["freebayes"], sp["tot"]))
        return r, rows

    best = None
    print("\nvariant grid (tuning): af, min_alt, false calls/person, spikes found, real PMS2 variants found")
    for af, alt in itertools.product(GRID_AF, GRID_ALT):
        r, _ = var_stats(tune, af, alt)
        fpp = r["false"] / r["people"]
        key = (fpp <= MAX_FALSE_PER_PERSON, r["spike_found"], r["pms2_found"], -r["false"])
        print(f"  {af:.2f} {alt:2d}  {fpp:.2f}  {r['spike_found']}/{r['spikes']}  {r['pms2_found']}/{r['pms2']}")
        if best is None or key > best[0]:
            best = (key, af, alt)
    _k, AF, ALT = best
    print(f"chosen: af {AF}, min_alt {ALT}")
    for name, xs in (("tuning", tune), ("held out", held)):
        r, rows = var_stats(xs, AF, ALT, detail=True)
        print(f"\n{name}: {r['people']} people")
        print(f"  real variants carried by a PMS2 copy: tool {r['pms2_found']}/{r['pms2']}, "
              f"FreeBayes {r['pms2_fb']}/{r['pms2']}")
        print(f"  real variants on PMS2CL only: tool {r['cl_found']}/{r['cl']} (reported as PMS2 or PMS2CL); "
              f"FreeBayes placed {r['fb_misplaced']} of them on PMS2")
        print(f"  calls no copy carries: tool {r['false']} ({r['false'] / r['people']:.2f}/person), "
              f"FreeBayes {r['fb_false']}")
        print(f"  simulated one-copy ClinVar SNVs: tool {r['spike_found']}/{r['spikes']}, "
              f"FreeBayes {r['spike_fb']}/{r['spikes']}")
        by_ex = collections.defaultdict(lambda: [0, 0, 0])
        for site, ok, fbk, _tot in rows:
            e = T.exon_of(int(site.split(":")[0]), T.load_exons()).split(" (")[0]
            by_ex[e][0] += 1
            by_ex[e][1] += ok
            by_ex[e][2] += fbk
        for e in sorted(by_ex, key=lambda x: int(x.split()[-1])):
            n, ok, fbk = by_ex[e]
            print(f"    {e}: tool {ok}/{n} ({100 * ok / n:.0f} %), FreeBayes {fbk}/{n} ({100 * fbk / n:.0f} %)")

    # ---- exon losses
    def exon_stats(xs, cut, z, detail=False):
        r = collections.Counter()
        for s in xs:
            m, t, kit = meas[s]["m"], truth[s], kits[s]
            called = T.exon_calls(m, kit, cut, z)
            if t["loss"]:
                r["real"] += 1
                r["real_found"] += bool(called)
                if detail:
                    print("    real loss", s, t["loss"], t["exons"], T.exon_copies(m, kit), called)
                continue
            r["neg"] += 1
            r["neg_called"] += bool(called)
            for kind, lost in LOSSES.items():
                rng = random.Random(f"{SEED}:{s}:{kind}")
                mm = dict(m)
                mm["exons"] = {e: ({"P": thin(c["P"], 0.5, rng), "C": c["C"], "L": thin(c["L"], 0.75, rng)}
                                   if e in lost else c) for e, c in m["exons"].items()}
                got = T.exon_calls(mm, kit, cut, z)
                r[kind] += 1
                r[kind + " found"] += any(set(g["exons"]) & set(lost) for g in got)
        return r

    best = None
    print("\nexon grid (tuning): cut, z, people falsely called, simulated losses found")
    for cut, z in itertools.product(GRID_DEL, GRID_Z):
        r = exon_stats(tune, cut, z)
        found = sum(r[k + " found"] for k in LOSSES)
        key = (r["neg_called"] <= MAX_FALSE_PEOPLE * r["neg"], found, -r["neg_called"])
        print(f"  {cut:.1f} {z:.1f}  {r['neg_called']}/{r['neg']}  {found}/{sum(r[k] for k in LOSSES)}")
        if best is None or key > best[0]:
            best = (key, cut, z)
    _k, CUT, Z = best
    print(f"chosen: cut {CUT}, z {Z}")
    for name, xs in (("tuning", tune), ("held out", held)):
        r = exon_stats(xs, CUT, Z, detail=True)
        print(f"\n{name}: people falsely called {r['neg_called']}/{r['neg']}; real losses found "
              f"{r['real_found']}/{r['real']}")
        for k in LOSSES:
            print(f"  simulated {k}: {r[k + ' found']}/{r[k]}")

    # ---- time and memory
    ms = [meas[s] for s in meas]
    print("\ntime: fetch median", statistics.median([x["fetch_s"] for x in ms if x["fetch_s"]] or [0]),
          "s; measure median", statistics.median([x["measure_s"] for x in ms]), "s; FreeBayes median",
          statistics.median([x["freebayes_s"] for x in ms if "freebayes_s" in x] or [0]), "s; max RSS",
          max(x["rss_mb"] for x in ms), "MB")


def giab_one(bam):
    """every ClinVar SNV of the targets spiked into one GIAB slice (batches as above): tool counts and FreeBayes"""
    T = W["T"]
    s = os.path.basename(bam).split(".")[0]
    m = T.measure(bam, W["ref"])
    own = {c["pos"] for c in T.variants(m, 0.05, 2)}
    snvs = [v for v in W["snvs"] if v[0] not in own]
    rng = random.Random(f"{SEED}:{s}")
    out = []
    with tempfile.TemporaryDirectory(dir=os.path.dirname(bam)) as d:
        for k, b in enumerate(batches(snvs, rng, len(snvs))):
            dst = os.path.join(d, f"{k}.bam")
            n = spike_bam(bam, dst, b, f"{SEED}:{s}:{k}")
            ms = T.measure(dst, W["ref"])
            fb = set(freebayes(dst))
            for p, r, a, cid in b:
                c = ms["pos"].get(str(p), {"n": 0, "ref": 0, "alt": {}})
                out.append({"sample": s, "site": f"{p}:{r}:{a}", "pairs_spiked": n[p], "alt": c["alt"].get(a, 0),
                            "tot": c["ref"] + sum(c["alt"].values()), "freebayes": f"{p}:{r}:{a}" in fb})
    return out


def giab(a):
    """GIAB IDT exomes (a recent capture kit, 60x): simulated one-copy ClinVar SNVs, tool against FreeBayes"""
    T = load_tool(a.tool)
    init(a.tool, a.reference, a.clinvar, a.freebayes, None)
    with multiprocessing.Pool(len(a.bams), initializer=init,
                              initargs=(a.tool, a.reference, a.clinvar, a.freebayes, None)) as pool:
        rows = [r for rs in pool.map(giab_one, a.bams) for r in rs]
    json.dump(rows, open(a.out, "w"))
    af, alt = a.af or T.AF_CUT, a.min_alt or T.MIN_ALT
    by = collections.defaultdict(lambda: [0, 0, 0])
    for r in rows:
        e = T.exon_of(int(r["site"].split(":")[0]), T.load_exons()).split(" (")[0]
        ok = r["alt"] >= alt and r["tot"] and r["alt"] / r["tot"] >= af
        for k in (e, "all"):
            by[k][0] += 1
            by[k][1] += bool(ok)
            by[k][2] += r["freebayes"]
    for e in sorted(by, key=lambda x: int(x.split()[-1]) if x != "all" else 99):
        n, ok, fb = by[e]
        print(f"  {e}: tool {ok}/{n} ({100 * ok / n:.0f} %), FreeBayes {fb}/{n} ({100 * fb / n:.0f} %)")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    m = sub.add_parser("measure")
    for k in ("tool", "panel", "reference", "clinvar", "freebayes", "regions", "truth", "cache"):
        m.add_argument("--" + k, required=True)
    m.add_argument("--jobs", type=int, default=12)
    m.add_argument("--limit", type=int)
    s = sub.add_parser("score")
    for k in ("tool", "panel", "truth", "cache"):
        s.add_argument("--" + k, required=True)
    g = sub.add_parser("giab")
    for k in ("tool", "reference", "clinvar", "freebayes", "out"):
        g.add_argument("--" + k, required=True)
    g.add_argument("--af", type=float)
    g.add_argument("--min-alt", type=int)
    g.add_argument("bams", nargs="+")
    a = ap.parse_args(argv)
    {"measure": measure, "score": score, "giab": giab}[a.cmd](a)


if __name__ == "__main__":
    main()
