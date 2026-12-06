"""Extract the consensus sequences of the human mobile-element families that are still active (Alu, L1 5' end, ORF2 and 3' end, SVA, HERV-K)
from Dfam's curated EMBL release (CC0): 
    curl -O https://www.dfam.org/releases/current/families/Dfam-curated_only-1.embl.gz   (Dfam 4.0, 31 MB)
    python3 build_consensus.py Dfam-curated_only-1.embl.gz > data/mei_consensus.fa"""
import gzip, re, sys
KEEP = re.compile(r"^(AluY\w*|AluS\w*|AluJ\w*|L1HS_\w+|L1PA[1-8]_\w+|L1P1_orf2|SVA_[A-F]|LTR5_Hs|HERVK)$")
name, acc, seq, inseq, n = None, None, [], False, 0
for line in gzip.open(sys.argv[1], "rt"):
    if line.startswith("ID "):
        acc = line.split()[1].rstrip(";"); name, seq, inseq = None, [], False
    elif line.startswith("NM "):
        name = line.split()[1]
    elif line.startswith("SQ "):
        inseq = True
    elif line.startswith("//"):
        if name and KEEP.match(name):
            s = "".join(seq).upper()
            print(f">{name} {acc}\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80))); n += 1
        inseq = False
    elif inseq:
        seq.append("".join(c for c in line if c.isalpha()))
print(n, "families", file=sys.stderr)
