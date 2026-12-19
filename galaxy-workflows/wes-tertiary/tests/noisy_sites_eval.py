"""Leave-one-out check of the artefact list's noisy sites (data/build_artefact_list.sh, release 0.41).

For each sample, the list is built from the other samples' VCFs; the sample's calls that the report would mark (rare
in gnomAD, inside a noisy site, passing the quality filter given) are counted, and, with --truth/--bench, split into
real (in the truth VCF) and false calls inside the benchmark regions. Prints a TSV row per sample: sites, calls marked,
in the benchmark, real, false, build time (s) and peak memory (MB) of the build.

    noisy_sites_eval.py --fasta ref.fa --gnomad gnomad.bcf --vcf S1=a.vcf.gz --vcf S2=b.vcf.gz ...
                        [--truth S1=t1.vcf.gz --bench S1=b1.bed ...] [--quality EXPR] [--keep DIR]
                        [--list artefacts.vcf.gz]

With --list, every sample is checked against that one list (e.g. the laboratory's, built from another kit's exomes)
instead of a leave-one-out list; build time and memory are then left empty. Peak memory is GNU time's maximum
resident size of the build and its subprocesses.
"""
import argparse
import os
import subprocess
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BUILD = os.path.join(HERE, "..", "data", "build_artefact_list.sh")
QUALITY = '(FILTER="PASS" || FILTER=".") && QUAL>=20 && FMT/DP>=10'


def kv(items):
    return dict(x.split("=", 1) for x in items)


def noisy(path):
    out = {}
    for line in subprocess.run(["bcftools", "view", "-H", path], capture_output=True, text=True, check=True).stdout.splitlines():
        t = line.split("\t")
        if t[4] == "<NOISY>":
            end = int(next(x for x in t[7].split(";") if x.startswith("END="))[4:])
            out.setdefault(t[0], []).append((int(t[1]), end))
    return out


def calls(fasta, gnomad, vcf, quality):
    """normalised calls passing the quality filter: (chrom, pos, ref, alt, gnomAD AF or None)"""
    with tempfile.TemporaryDirectory() as d:   # bcftools annotate needs an indexed file, not a stream
        cmd = (f"bcftools norm --no-version -m -any --atomize -c x -f '{fasta}' -Ou '{vcf}' 2>/dev/null"
               f" | bcftools view -i '{quality}' -Ob -o {d}/c.bcf --write-index"
               f" && bcftools annotate --no-version -x INFO/gnomAD_AF -Ob -o {d}/x.bcf --write-index {d}/c.bcf"
               f" && bcftools annotate --no-version -a '{gnomad}' -c INFO/gnomAD_AF -Ou {d}/x.bcf"
               " | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/gnomAD_AF[\\t%GT]\\n'")
        lines = subprocess.run(cmd, shell=True, capture_output=True, text=True, check=True).stdout.splitlines()
    out = []
    for line in lines:
        c, p, r, a, af, gt = line.split("\t")[:6]
        if any(x not in "0./|" for x in gt):
            a, af = a.split(",")[0], af.split(",")[0]   # atomised records keep a '*' allele after the real one
            out.append((c, int(p), r, a, None if af == "." else float(af)))
    return out


def truth_set(fasta, vcf):
    cmd = (f"bcftools norm --no-version -m -any --atomize -c x -f '{fasta}' '{vcf}' 2>/dev/null"
           " | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n'")
    return {tuple(x.split("\t")) for x in subprocess.run(cmd, shell=True, capture_output=True, text=True,
                                                          check=True).stdout.splitlines()}


def bench(path):
    out = {}
    for line in open(path):
        t = line.split("\t")
        if len(t) >= 3 and not line.startswith(("#", "track")):
            out.setdefault(t[0], []).append((int(t[1]), int(t[2])))
    for v in out.values():
        v.sort()
    return out


def inside(regions, c, p, end, closed=True):
    return any(s <= end and p <= e for s, e in regions.get(c, ())) if closed else \
        any(s < p <= e for s, e in regions.get(c, ()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gnomad", required=True)
    ap.add_argument("--vcf", action="append", required=True, metavar="SAMPLE=VCF")
    ap.add_argument("--truth", action="append", default=[], metavar="SAMPLE=VCF")
    ap.add_argument("--bench", action="append", default=[], metavar="SAMPLE=BED")
    ap.add_argument("--quality", default=QUALITY)
    ap.add_argument("--keep", help="keep the leave-one-out lists here")
    ap.add_argument("--list", help="check every sample against this artefact list instead of leave-one-out lists")
    a = ap.parse_args()
    vcfs, truths, benches = kv(a.vcf), kv(a.truth), kv(a.bench)
    work = a.keep or tempfile.mkdtemp()
    os.makedirs(work, exist_ok=True)
    print("\t".join(["sample", "built_from", "noisy_sites", "calls_marked", "in_benchmark", "real", "false",
                     "build_s", "build_peak_MB"]))
    for s, vcf in vcfs.items():
        if a.list:
            out, built, cost = a.list, os.path.basename(a.list), ["", ""]
        else:
            out, built = os.path.join(work, f"loo.{s}.vcf.gz"), ",".join(k for k in vcfs if k != s)
            t0, mem = time.time(), os.path.join(work, f"loo.{s}.mem")
            subprocess.run(["/usr/bin/time", "-f", "%M", "-o", mem, "bash", BUILD, a.fasta, a.gnomad, out]
                           + [v for k, v in vcfs.items() if k != s], check=True, stdout=subprocess.DEVNULL,
                           env=dict(os.environ, QUALITY=a.quality))
            cost = [f"{time.time() - t0:.0f}", f"{int(open(mem).read().split()[-1]) / 1024:.0f}"]
        sites = noisy(out)
        marked = [c for c in calls(a.fasta, a.gnomad, vcf, a.quality)
                  if (c[4] is None or c[4] < 1e-3) and inside(sites, c[0], c[1], c[1] + max(len(c[2]) - 1, 0))]
        row = [s, built, sum(map(len, sites.values())), len(marked)]
        if s in truths and s in benches:
            t, b = truth_set(a.fasta, truths[s]), bench(benches[s])
            inb = [c for c in marked if inside(b, c[0], c[1], c[1], closed=False)]
            real = [c for c in inb if c[:4] in t]
            row += [len(inb), len(real), len(inb) - len(real)]
            for c in real:
                print("#real", s, *c[:4], sep="\t")
        else:
            row += ["", "", ""]
        row += cost
        print("\t".join(map(str, row)), flush=True)


if __name__ == "__main__":
    main()
