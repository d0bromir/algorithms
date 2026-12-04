#!/usr/bin/env python3
"""Structural variants near the capture targets from Manta's split and discordant reads, filtered and annotated.

Input: Manta 1.6.0 diploidSV.vcf.gz of an exome (wes_manta: configManta.py --exome, no call regions). Kept: calls of
at least MIN_LEN bp (or breakpoints) with a breakpoint within PAD bp of a capture target, Manta's filter PASS, Manta
quality >= MIN_QUAL and at least MIN_SUPPORT alternate read pairs plus split reads. Deletions whose two ends are exon
edges of one gene (to EDGE bp) are not deletions: reads of a processed copy of that gene's mRNA (a retrocopy)
inserted elsewhere in the genome align across its introns. Such genes are listed as retrocopies, with every other
call lying inside them. Each call gets the genes and coding exons it touches (the workflow's canonical coding-exon
BED), whether a breakpoint lies in a segmental duplication or tandem repeat (GIAB v3.6 stratifications, data/), and
its gnomAD-SV v4.1 frequency (data/). Confidence is low for calls in segmental duplications, imprecise calls and
deletions or duplications over MAX_LEN. With a kit reference (Manta calls of the laboratory's other exomes of the
same capture kit, --build-reference), a call made in at least KIT_RECURRENT of them is marked recurrent: rare in
gnomAD-SV yet common in the laboratory, it is most likely an artefact of the kit or of the reference.

    wes_sv.py --vcf manta.vcf.gz --targets targets.bed --exons cds.bed [--kit-reference kit.tsv]
        --tsv calls.tsv --json summary.json
    wes_sv.py --build-reference kit.tsv a.vcf.gz b.vcf.gz ...

Validation: README section 7 (GIAB HG002 v5.0q for tuning; HG005's phased assembly held out).
"""
import argparse
import bisect
import collections
import gzip
import json
import os
import re
import sys
import time

VERSION = "0.1.0"
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
GNOMAD = os.path.join(DATA, "gnomad_sv_coding.tsv.gz")
REPEATS = os.path.join(DATA, "tandem_repeats_coding.bed.gz")
SEGDUPS = os.path.join(DATA, "segdups_coding.bed.gz")
PAD = 150              # a breakpoint this close to a target is "near" it
MIN_LEN = 50
EDGE = 10              # retrocopy: both deletion ends within EDGE bp of exon edges of one gene
COMMON_AF = 0.01       # gnomAD-SV frequency above which a call is common
MAX_LEN = 1_000_000    # longer deletions and duplications: low confidence (read depth, wes_cnv, sees them better)
MATCH_DIST = 200       # gnomAD and kit matching: breakpoints within this, sizes within a factor 2
MIN_KIT = 3            # kit references of fewer exomes are not used
KIT_RECURRENT = 2      # fixed, not tuned
# chosen on HG002 (tests/sv_eval.py tune, README section 7)
MIN_SUPPORT = 2
MIN_QUAL = 50
BND_RE = re.compile(r"[\[\]]([^:\[\]]+):(\d+)[\[\]]")


def chrom_name(c):
    return c[3:] if c.startswith("chr") else c


def opener(path):
    with open(path, "rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt") if gz else open(path)


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1]:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def load_bed(path, pad=0):
    by = collections.defaultdict(list)
    with opener(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            t = line.rstrip("\n").split("\t")
            by[chrom_name(t[0])].append((max(0, int(t[1]) - pad), int(t[2]) + pad))
    return {c: merge(v) for c, v in by.items()}


def inside(reg, c, p):
    iv = reg.get(c)
    if not iv:
        return False
    i = bisect.bisect_right(iv, [p, float("inf")]) - 1
    return i >= 0 and iv[i][0] <= p < iv[i][1]


def load_exons(path):
    """canonical coding-exon BED (chrom, start, end, gene) -> {chrom: sorted [(start, end, gene, exon number)]}"""
    by = collections.defaultdict(list)
    with opener(path) as f:
        for line in f:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            t = line.rstrip("\n").split("\t")
            by[chrom_name(t[0])].append((int(t[1]), int(t[2]), t[3] if len(t) > 3 else "."))
    out = {}
    for c, v in by.items():
        v.sort()
        num = collections.Counter()
        out[c] = []
        for s, e, g in v:
            num[g] += 1
            out[c].append((s, e, g, num[g]))
    return out


def exons_in(exons, c, s, e):
    v = exons.get(c, [])
    i = bisect.bisect_left(v, (s - 2_000_000,))
    out = []
    for x in v[i:]:
        if x[0] >= e:
            break
        if x[1] > s:
            out.append(x)
    return out


def gene_spans(exons):
    spans = collections.defaultdict(lambda: [None, None, None])
    for c, v in exons.items():
        for s, e, g, _n in v:
            x = spans[g]
            x[0] = c
            x[1] = s if x[1] is None else min(x[1], s)
            x[2] = e if x[2] is None else max(x[2], e)
    by = collections.defaultdict(list)
    for g, (c, s, e) in spans.items():
        by[c].append((s, e, g))
    return {c: sorted(v) for c, v in by.items()}


def genes_at(spans, c, p):
    return [g for s, e, g in spans.get(c, ()) if s <= p < e]


def fmt_num(x):
    if isinstance(x, tuple):
        return x
    return tuple(int(v) for v in x.split(",")) if x not in (None, ".") else None


def read_vcf(path):
    """Manta diploidSV VCF -> list of call dicts (first sample)"""
    calls = []
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n").split("\t")
            info = {}
            for kv in t[7].split(";"):
                k, _, v = kv.partition("=")
                info[k] = v if _ else True
            fmt = dict(zip(t[8].split(":"), t[9].split(":"))) if len(t) > 9 else {}
            typ = info.get("SVTYPE", "BND")
            c = chrom_name(t[0])
            pos = int(t[1])
            end = int(info.get("END", pos))
            ln = info.get("SVLEN")
            ln = abs(int(ln.split(",")[0])) if ln not in (None, True) else None
            if typ == "INS" and ln is None:
                alt = t[4]
                ln = len(alt) - len(t[3]) if not alt.startswith("<") else None
            if ln is None and typ in ("DEL", "DUP", "INV"):
                ln = end - pos
            mate = None
            if typ == "BND":
                m = BND_RE.search(t[4])
                if m:
                    mate = (chrom_name(m.group(1)), int(m.group(2)))
            pr = fmt_num(fmt.get("PR")) or (0, 0)
            sr = fmt_num(fmt.get("SR")) or (0, 0)
            calls.append({"chrom": c, "pos": pos, "end": end, "type": typ, "len": ln, "id": t[2],
                          "filter": t[6], "qual": float(t[5]) if t[5] != "." else 0.0, "gt": fmt.get("GT", "."),
                          "pairs": pr[1] if len(pr) > 1 else 0, "split": sr[1] if len(sr) > 1 else 0,
                          "ref_pairs": pr[0], "ref_split": sr[0], "mate": mate,
                          "inv": "INV3" in info or "INV5" in info, "mateid": info.get("MATEID"),
                          "imprecise": "IMPRECISE" in info})
    # a translocation is two BND records: keep the first of each mate pair
    seen, out = set(), []
    for x in calls:
        if x["type"] == "BND" and x["mateid"] in seen:
            continue
        seen.add(x["id"])
        out.append(x)
    return out


def breakpoints(x):
    bps = [(x["chrom"], x["pos"])]
    if x.get("mate"):
        bps.append(x["mate"])
    elif x["type"] in ("DEL", "DUP", "INV"):
        bps.append((x["chrom"], x["end"]))
    return bps


def kind(t):
    return {"DEL": "DEL", "INS": "INS", "DUP": "INS", "INV": "BP", "BND": "BP"}.get(t, "BP")


def same_sv(a, b, dist=MATCH_DIST):
    if kind(a["type"]) != kind(b["type"]):
        return False
    if not any(c1 == c2 and abs(p1 - p2) <= dist for c1, p1 in breakpoints(a) for c2, p2 in breakpoints(b)):
        return False
    if a.get("len") and b.get("len") and kind(a["type"]) != "BP":
        return 0.5 <= a["len"] / b["len"] <= 2.0
    return True


def index(xs):
    by = collections.defaultdict(list)
    for x in xs:
        by[x["chrom"]].append(x)
    for v in by.values():
        v.sort(key=lambda x: x["pos"])
    return by


def lookup(idx, x, dist=MATCH_DIST):
    v = idx.get(x["chrom"], [])
    lo = bisect.bisect_left([y["pos"] for y in v], x["pos"] - max(dist, x.get("len") or 0) - 50_000)
    return [y for y in v[lo:] if y["pos"] <= x["pos"] + dist + (x.get("len") or 0) and same_sv(x, y, dist)]


def load_gnomad(path=GNOMAD):
    if not os.path.exists(path):
        return {}
    out = []
    with opener(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c, s, e, t, ln, af = line.rstrip("\n").split("\t")[:6]
            out.append({"chrom": c, "pos": int(s), "end": int(e), "type": t,
                        "len": int(ln) if ln not in ("", "NA", "-1") else None, "af": float(af)})
    return index(out)


def build_reference(out, vcfs):
    """Manta calls of several exomes -> distinct calls with the number of exomes that have each"""
    keep, count = [], []
    for v in vcfs:
        idx = index(keep)
        hit = set()
        for x in read_vcf(v):
            if x["type"] != "BND" and (x["len"] or 0) < MIN_LEN:
                continue
            m = lookup(idx, x)
            if m:
                hit.add(m[0]["n"])
            else:
                y = dict(x, n=len(keep))
                keep.append(y)
                count.append(0)
                hit.add(y["n"])
        for n in hit:
            count[n] += 1
    with open(out, "w") as f:
        f.write(f"#wes_sv kit reference\texomes={len(vcfs)}\n")
        for y in sorted(keep, key=lambda y: (y["chrom"], y["pos"])):
            mate = f"{y['mate'][0]}:{y['mate'][1]}" if y.get("mate") else ""
            f.write(f"{y['chrom']}\t{y['pos']}\t{y['end']}\t{y['type']}\t{y['len'] or ''}\t{mate}\t{count[y['n']]}\n")
    print(f"kit reference: {len(vcfs)} exomes, {len(keep)} distinct calls -> {out}")


def load_kit(path):
    """kit reference -> (index of calls with "count", number of exomes)"""
    if not path:
        return None, 0
    n, out = 0, []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                m = re.search(r"exomes=(\d+)", line)
                n = int(m.group(1)) if m else n
                continue
            c, p, e, t, ln, mate, k = line.rstrip("\n").split("\t")
            out.append({"chrom": c, "pos": int(p), "end": int(e), "type": t, "len": int(ln) if ln else None,
                        "mate": (mate.rsplit(":", 1)[0], int(mate.rsplit(":", 1)[1])) if mate else None,
                        "count": int(k)})
    return index(out), n


def retrocopy(x, exons):
    """a deletion whose two ends are edges of exons of the same gene (an intron, or several, cut out exactly)"""
    if x["type"] != "DEL":
        return None
    left = {g for s, e, g, _n in exons_in(exons, x["chrom"], x["pos"] - EDGE - 1, x["pos"] + EDGE + 1)
            if abs(e - x["pos"]) <= EDGE}
    right = {g for s, e, g, _n in exons_in(exons, x["chrom"], x["end"] - EDGE - 1, x["end"] + EDGE + 1)
             if abs(s - x["end"]) <= EDGE}
    both = left & right
    return sorted(both)[0] if both else None


def exon_totals(exons):
    n = collections.Counter()
    for v in exons.values():
        for _s, _e, g, _n in v:
            n[g] += 1
    return n


def annotate(x, exons, spans, totals):
    """genes and coding exons touched: deleted / duplicated exons (k of the gene's n; the BED has no strand, so
    exons are counted, not numbered), or the gene a breakpoint falls in"""
    c = x["chrom"]
    hit, effect = [], ""
    if x["type"] in ("DEL", "DUP") and x["end"] > x["pos"]:
        ex = exons_in(exons, c, x["pos"], x["end"])
        by = collections.Counter(g for _s, _e, g, _n in ex)
        for g, k in by.items():
            hit.append(f"{g} {k} of {totals[g]} coding exons")
        if ex:
            effect = "coding exons deleted" if x["type"] == "DEL" else "coding exons duplicated"
    if not hit:
        for ch, p in breakpoints(x):
            ex = exons_in(exons, ch, p - 1, p + 1)
            for _s, _e, g, _n in ex:
                hit.append(f"{g} coding exon")
                effect = effect or ("insertion in a coding exon" if x["type"] == "INS"
                                    else "breakpoint in a coding exon")
            if not ex:
                for g in genes_at(spans, ch, p):
                    hit.append(f"{g} intron")
                    effect = effect or "breakpoint in an intron"
    genes = sorted({h.split(" ")[0] for h in hit})
    return genes, sorted(set(hit), key=hit.index), effect or "outside coding genes"


def analyse(calls, targets, exons, gnomad=None, repeats=None, segdups=None, kit=None, kit_n=0,
            min_support=MIN_SUPPORT, min_qual=MIN_QUAL):
    spans = gene_spans(exons)
    totals = exon_totals(exons)
    gene_span = {g: (c, s, e) for c, v in spans.items() for s, e, g in v}
    near = [x for x in calls if (x["type"] == "BND" or (x["len"] or 0) >= MIN_LEN)
            and any(inside(targets, c, p) for c, p in breakpoints(x))]
    retro = collections.defaultdict(list)
    for x in near:
        if x["filter"] == "PASS":
            g = retrocopy(x, exons)
            if g:
                retro[g].append(x)

    def in_retro(x):
        """a call inside a retrocopy gene, or a breakpoint joining it to elsewhere (the copy's insertion site)"""
        for g in retro:
            c, s, e = gene_span[g]
            at = [ch == c and s - EDGE <= p <= e + EDGE for ch, p in breakpoints(x)]
            if all(at) or (x["type"] == "BND" and any(at)):
                return g
        return None

    rows = []
    for x in near:
        why = []
        if x["filter"] != "PASS":
            why.append("Manta filter " + x["filter"])
        if x["pairs"] + x["split"] < min_support:
            why.append(f"support {x['pairs'] + x['split']} < {min_support}")
        if x["qual"] < min_qual:
            why.append(f"quality {x['qual']:.0f} < {min_qual}")
        g = in_retro(x)
        if g and not why:
            why.append(f"retrocopy of {g}")
            if x not in retro[g]:
                retro[g].append(x)
        genes, hits, effect = annotate(x, exons, spans, totals)
        af = None
        if gnomad:
            m = lookup(gnomad, x)
            af = max(y["af"] for y in m) if m else 0.0
        tr = any(inside(repeats, c, p) for c, p in breakpoints(x)) if repeats else False
        sd = any(inside(segdups, c, p) for c, p in breakpoints(x)) if segdups else False
        k = max([y["count"] for y in lookup(kit, x)] or [0]) if kit is not None and kit_n >= MIN_KIT else None
        conf = "low" if sd or x["imprecise"] or (x["type"] in ("DEL", "DUP") and (x["len"] or 0) > MAX_LEN) else "high"
        rows.append(dict(x, kept=not why, why="; ".join(why), genes=genes, hits=hits, effect=effect,
                         gnomad_af=af, tandem_repeat=tr, segdup=sd, confidence=conf, kit_count=k))
    return rows, retro


CODING = ("coding exons deleted", "coding exons duplicated", "insertion in a coding exon", "breakpoint in a coding exon")


def category(x):
    """kept calls: of interest (rare, high confidence, outside tandem repeats, touching a coding exon), tandem-repeat
    length change, common, low confidence, or no coding exon"""
    if not x["kept"]:
        return "not kept"
    if x["effect"] not in CODING:
        return "no coding exon"
    if x["confidence"] != "high":
        return "low confidence"
    if x["gnomad_af"] is not None and x["gnomad_af"] >= COMMON_AF:
        return "common"
    if x.get("kit_count") is not None and x["kit_count"] >= KIT_RECURRENT:
        return "recurrent in the kit"
    if x["tandem_repeat"]:
        return "tandem repeat"
    return "of interest"


def zygosity(gt):
    return {"0/1": "heterozygous", "1/1": "homozygous", "1": "hemizygous"}.get(gt, gt)


def describe(x):
    loc = f"{x['chrom']}:{x['pos']:,}" + (f"-{x['end']:,}" if x["end"] > x["pos"] else "")
    if x["type"] == "BND" and x.get("mate"):
        loc += f" joined to {x['mate'][0]}:{x['mate'][1]:,}"
    size = f", {x['len']:,} bp" if x.get("len") else ""
    name = {"DEL": "deletion", "DUP": "tandem duplication", "INS": "insertion", "INV": "inversion",
            "BND": "translocation or complex breakpoint"}.get(x["type"], x["type"])
    if x["type"] == "BND" and x.get("inv"):
        name = "inversion breakpoint"
    return f"{name} {loc}{size}"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=f"wes_sv {VERSION}")
    ap.add_argument("--vcf")
    ap.add_argument("--targets")
    ap.add_argument("--exons")
    ap.add_argument("--tsv")
    ap.add_argument("--json")
    ap.add_argument("--kit-reference")
    ap.add_argument("--build-reference", metavar="KIT_TSV")
    ap.add_argument("vcfs", nargs="*")
    a = ap.parse_args(argv)
    if a.build_reference:
        build_reference(a.build_reference, a.vcfs)
        return 0
    if not (a.vcf and a.targets and a.exons and a.tsv and a.json):
        ap.error("--vcf, --targets, --exons, --tsv and --json are required")
    t0 = time.time()
    calls = read_vcf(a.vcf)
    targets = load_bed(a.targets, PAD)
    exons = load_exons(a.exons)
    gnomad = load_gnomad()
    repeats = load_bed(REPEATS) if os.path.exists(REPEATS) else {}
    segdups = load_bed(SEGDUPS) if os.path.exists(SEGDUPS) else {}
    kit, kit_n = load_kit(a.kit_reference)
    rows, retro = analyse(calls, targets, exons, gnomad, repeats, segdups, kit, kit_n)
    cols = ["chrom", "start", "end", "type", "length", "genotype", "alt_pairs", "alt_split_reads", "quality", "filter",
            "kept", "reason_not_kept", "genes", "coding_exons", "effect", "gnomad_sv_af", "segmental_duplication",
            "tandem_repeat", "kit_exomes_with_call", "confidence", "category", "mate"]
    with open(a.tsv, "w") as f:
        f.write("\t".join(cols) + "\n")
        for x in rows:
            f.write("\t".join(str(v) for v in [
                x["chrom"], x["pos"], x["end"], x["type"], x["len"] or "", x["gt"], x["pairs"], x["split"],
                x["qual"], x["filter"], "yes" if x["kept"] else "no", x["why"], ",".join(x["genes"]),
                "; ".join(x["hits"]), x["effect"], "" if x["gnomad_af"] is None else f"{x['gnomad_af']:.4g}",
                "yes" if x["segdup"] else "no", "yes" if x["tandem_repeat"] else "no", "" if x["kit_count"] is None else x["kit_count"], x["confidence"],
                category(x),
                f"{x['mate'][0]}:{x['mate'][1]}" if x.get("mate") else ""]) + "\n")
    kept = [x for x in rows if x["kept"]]
    cat = collections.defaultdict(list)
    for x in kept:
        cat[category(x)].append(x)

    def brief(x):
        return {"description": describe(x), "type": x["type"], "chrom": x["chrom"], "start": x["pos"],
                "end": x["end"], "length": x["len"], "zygosity": zygosity(x["gt"]), "genes": x["genes"],
                "coding_exons": x["hits"], "effect": x["effect"], "support": x["pairs"] + x["split"],
                "gnomad_sv_af": x["gnomad_af"], "segmental_duplication": x["segdup"],
                "tandem_repeat": x["tandem_repeat"], "kit_exomes_with_call": x["kit_count"],
                "confidence": x["confidence"]}
    summary = {
        "tool": "wes_sv", "version": VERSION, "caller": "Manta 1.6.0 (--exome)",
        "status": "analysed", "calls_in_vcf": len(calls), "near_targets": len(rows), "kept": len(kept),
        "kept_by_type": dict(collections.Counter(x["type"] for x in kept)),
        "categories": {k: len(v) for k, v in sorted(cat.items())},
        "of_interest": [brief(x) for x in cat["of interest"]],
        "coding_other": [dict(brief(x), category=k) for k in ("tandem repeat", "common", "recurrent in the kit",
                                                               "low confidence")
                         for x in cat[k]],
        "retrocopies": [{"gene": g, "introns_spliced": len(v), "support": sum(y["pairs"] + y["split"] for y in v)}
                        for g, v in sorted(retro.items())],
        "kit_exomes": kit_n, "kit_used": kit is not None and kit_n >= MIN_KIT,
        "gnomad_sv": os.path.exists(GNOMAD), "tandem_repeats": bool(repeats), "segmental_duplications": bool(segdups),
        "settings": {"min_support": MIN_SUPPORT, "min_qual": MIN_QUAL, "pad": PAD, "min_len": MIN_LEN},
        "seconds": round(time.time() - t0, 1),
    }
    json.dump(summary, open(a.json, "w"), indent=1)
    print(f"wes_sv {VERSION}: {len(kept)} of {len(rows)} calls near targets kept; {len(cat['of interest'])} of interest; "
          f"{len(retro)} retrocopies", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
