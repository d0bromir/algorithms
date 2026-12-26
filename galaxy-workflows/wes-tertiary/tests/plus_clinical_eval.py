"""Exons that only the MANE Plus Clinical transcript has (ROADMAP item 47; README section 7): the rule fixed beforehand.

    python3 tests/plus_clinical_eval.py OFF.tsv ON.tsv clinvar.GRCh38.vcf.gz

The tables are tests/acmg_clinvar_eval.py --plus-clinical off|on --tsv for the variants of tests/acmg_clinvar_set.py
--plus-clinical. The consequence of a moved variant is compared with ClinVar's molecular consequences (MC).
Standard library only."""
import collections, gzip, sys
PL, BL = ("P", "LP"), ("LB", "B")
# SnpEff's effect -> words of the Sequence Ontology terms ClinVar uses for it
SAME = {"stop_gained": ("nonsense", "stop_gained"), "missense_variant": ("missense",), "frameshift_variant": ("frameshift",),
        "synonymous_variant": ("synonymous",), "splice_donor_variant": ("splice_donor",), "splice_acceptor_variant": ("splice_acceptor",),
        "start_lost": ("initiat", "start_lost", "missense"), "stop_lost": ("stop_lost",), "splice_region_variant": ("intron", "synonymous", "splice"),
        "inframe_insertion": ("inframe",), "inframe_deletion": ("inframe",), "disruptive_inframe_insertion": ("inframe",),
        "disruptive_inframe_deletion": ("inframe",), "conservative_inframe_insertion": ("inframe",),
        "conservative_inframe_deletion": ("inframe",), "stop_retained_variant": ("synonymous",),
        "initiator_codon_variant": ("initiat", "synonymous", "missense")}


def load(p):
    return {tuple(t[:4]): t for t in (l.rstrip("\n").split("\t") for l in open(p))}


old, new = load(sys.argv[1]), load(sys.argv[2])
assert old.keys() == new.keys()
moved = [k for k in new if new[k][12] != old[k][12]]
mc = {}
for l in gzip.open(sys.argv[3], "rt"):
    if l[0] != "#":
        t = l.rstrip("\n").split("\t")
        k = (t[0], t[1], t[3], t[4])
        if k in new:
            mc[k] = next((x[3:] for x in t[7].split(";") if x.startswith("MC=")), "")
print(len(new), "variants;", len(moved), "moved to Plus Clinical")
d = {}
for lab, side, cl in (("P/LP -> P/LP", PL, PL), ("B/LB -> P/LP", BL, PL), ("P/LP -> LB/B", PL, BL), ("B/LB -> LB/B", BL, BL)):
    ks = [k for k in new if new[k][5] in side]
    x, y = (sum(t[k][7] in cl for k in ks) for t in (old, new))
    d[lab] = 100 * (y - x) / len(ks)
    print(f"  {lab}: {x} -> {y} of {len(ks)} ({100 * x / len(ks):.1f} -> {100 * y / len(ks):.1f} %)")
known = [k for k in moved if mc.get(k)]
bad = [k for k in known if not any(w in mc[k] for e in new[k][13].split("&") for w in SAME.get(e, (e,)))]
agree = 100 * (1 - len(bad) / len(known)) if known else 0
print(f"  consequence among ClinVar's: {len(known) - len(bad)} of {len(known)} ({agree:.1f} %)")
for k in bad[:8]:
    print("    differs:", new[k][4], ":".join(k)[:60], new[k][13], "|", mc[k][:120])
print("  moved, effects:", collections.Counter((new[k][5] in PL and "P/LP" or "B/LB", new[k][13].split("&")[0]) for k in moved).most_common(12))
print("  genes with a P/LP variant newly P/LP:", len({new[k][4] for k in new if new[k][5] in PL and new[k][7] in PL and old[k][7] not in PL}))
ok = [d["P/LP -> P/LP"] >= 10, d["B/LB -> P/LP"] <= 1, d["P/LP -> LB/B"] <= 1, d["B/LB -> LB/B"] >= -5, agree >= 95]
print("rule: P/LP -> P/LP +10, B/LB -> P/LP at most +1, P/LP -> LB/B at most +1, B/LB -> LB/B at most -5, consequence >= 95 %:",
      ok, "PASS" if all(ok) else "FAIL")
