"""For every blind complex whose PDB entry is NOT in the training set, find the
closest training complex by chain sequence identity.

This answers what the 99% clustering in families_0.99.json cannot: whether a
complex counted as a new family is actually a different protein, or merely one
that fell below the threshold. Same identity definition as analyse_homology.py --
global BLOSUM62 alignment, matches / min(len) -- so the two agree by construction.
Run time is a few minutes; the result is committed as data/identity_to_training.json."""
import sys, csv, glob, os, json
from collections import defaultdict
from Bio import Align
from Bio.Align import substitution_matrices

USAGE = """usage: identity_to_training.py <release dir> <fasta dir> [out.json]

<release dir> holds train_set.raw and blindtest.raw as fetch_data.py leaves them;
<fasta dir> holds one <pdbid>.fasta per complex. Needs biopython."""
if len(sys.argv) < 3: sys.exit(USAGE)
D, FA = sys.argv[1], sys.argv[2]
OUT = sys.argv[3] if len(sys.argv) > 3 else os.path.join(
    os.path.dirname(os.path.abspath(__file__)), "data", "identity_to_training.json")
pid = lambda s: s.split("-")[0].strip().lower()

def fasta(p):
    out, cur = [], []
    for ln in open(p):
        if ln.startswith(">"):
            if cur: out.append("".join(cur)); cur = []
        else: cur.append(ln.strip())
    if cur: out.append("".join(cur))
    return [s for s in out if len(s) >= 20]

chains = {os.path.basename(p)[:-6].lower(): fasta(p) for p in glob.glob(f"{FA}/*.fasta")}
rows = lambda p: [r for r in list(csv.reader(open(p)))[1:] if r]
train_pdb = {pid(r[0]) for r in rows(f"{D}/train_set.raw")}
blind_pdb = {pid(r[0]) for r in rows(f"{D}/blindtest.raw")}
new_pdb = sorted(p for p in blind_pdb if p not in train_pdb and p in chains)
HERE = os.path.dirname(os.path.abspath(__file__))
NEW_FAM = set(json.load(open(f"{HERE}/data/families_0.99.json"))["blind_new_family_pdbs"])

# every distinct training chain, with the complexes it belongs to
tr = defaultdict(set)
for p in train_pdb:
    for c in chains.get(p, []):
        tr[c].add(p)
print(f"{len(train_pdb)} training complexes, {len(tr)} distinct chains; "
      f"{len(new_pdb)} blind complexes whose PDB entry is new")

al = Align.PairwiseAligner(mode="global")
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
al.open_gap_score, al.extend_gap_score = -11, -1

def ident(a, b):
    aln = al.align(a, b)[0]
    m = sum(1 for x, y in zip(aln[0], aln[1]) if x == y and x != "-")
    return m / min(len(a), len(b))

res = []
for q in new_pdb:
    best = (0.0, None, None)
    for qc in chains[q]:
        for tc, owners in tr.items():
            if not 0.5 <= len(qc) / len(tc) <= 2.0: continue
            v = ident(qc, tc)
            if v > best[0]:
                best = (v, sorted(owners)[0], len(qc))
    res.append((q, best[0], best[1], best[2], q in NEW_FAM))
    print(f"  {q}  max identity {best[0]*100:5.1f}%  to {best[1]}  "
          f"(query chain {best[2]} aa)  {'[counted NEW FAMILY]' if q in NEW_FAM else ''}",
          flush=True)

print("\n--- summary ---")
nf = [r for r in res if r[4]]
other = [r for r in res if not r[4]]
for label, group in [("counted as a new family", nf), ("new PDB entry only", other)]:
    if group:
        v = sorted(r[1] for r in group)
        print(f"{label:26s} n={len(group)}  max identity to training: "
              f"min {v[0]*100:.1f}%  median {v[len(v)//2]*100:.1f}%  max {v[-1]*100:.1f}%")
json.dump([{"pdb": r[0], "max_identity": r[1], "closest_training": r[2],
            "new_family": r[4]} for r in res],
          open(OUT, "w"), indent=1)
print(f"wrote {OUT}")
