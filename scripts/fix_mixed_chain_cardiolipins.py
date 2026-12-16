"""Write a corrected toppar_all36_lipid_cardiolipin.str for the 12 mixed-chain residues.

This is the script that generated
pestifer/resources/charmmff/feb26/patches/toppar_all36_lipid_cardiolipin.patch.  Regenerate with

    python scripts/fix_mixed_chain_cardiolipins.py orig.str fixed.str
    diff -u orig.str fixed.str    # (relabeled) is the patch body

where orig.str is the release's toppar_all36_lipid_cardiolipin.str.  The per-residue free
torsions in CHOSEN were picked by building each residue from its ICs with psfgen at each
staggered value and keeping the one with the largest closest non-bonded contact.

Each mixed residue's odd chain carries the tetralinoleoyl ICs unchanged.  Edit only the values
that encode the wrong chemistry and keep every other torsion as shipped, so the corrected chain
stays where the shipped one was relative to the other three.

LOACL1/2, LOCCL1/2, oleoyl chain X (A or C): C12-C13 is single (CTL2-CTL2) but its ICs carry
linoleoyl's C12=C13.  Set the C11-C12, C12-C13, C13-C14 bonds and the angles at C12, C13 to
CHARMM36 sp3 values, place H12/H13 pairs as sp3 methylene hydrogens (each second hydrogen from
its partner -- in the -2 residues both were built from one IC, at one point), and set the
C11-C12-C13-C14 torsion to a staggered value chosen per residue (shipped: ~3, eclipsed).
LN[A-D]CL1/2, linolenoyl chain X: C15=C16 (CEL1=CEL1) carries a single-bond torsion, trans in
seven of eight.  Give C14-C15=C16-C17 the residue's own C11-C12=C13-C14 values (cis), and C15, C16
their H placement and bond/angle values the same way.
"""
import json, sys
src, dst = sys.argv[1], sys.argv[2]
# per-residue free torsions: {"LOACL1": 180, ...} sets C11-C12-C13-C14 (oleoyl residues) or
# C15-C16-C17-C18 (linolenoyl residues); a residue not named keeps the shipped torsion
CHOSEN = {"LOACL1": 180.0, "LOACL2": 180.0, "LOCCL1": -60.0, "LOCCL2": -60.0, "LNACL2": -60.0, "LNBCL2": 180.0, "LNCCL1": 180.0, "LNCCL2": -60.0, "LNDCL2:CH3": 60.0}
FREE = json.loads(sys.argv[3]) if len(sys.argv) > 3 else CHOSEN
L = open(src).read().split('\n')
HP = {'A': ('A', 'B', 'C'), 'B': ('D', 'E', 'F'), 'C': ('R', 'S', 'T'), 'D': ('X', 'Y', 'Z')}
B_CC, A_CCC = 1.5300, 113.60          # par_all36_lipid CTL2-CTL2 b0, CTL2-CTL2-CTL2 theta0

def block(name):
    i = next(n for n, l in enumerate(L) if l.split()[:2] == ['RESI', name])
    j = next(n for n in range(i + 1, len(L)) if L[n].startswith(('RESI ', 'PRES ', 'END')))
    return i, j

def fmt(atoms, vals):
    a, b, c, d = atoms
    return (f'IC  {a:<5} {b:<5} {c:<6} {d:<5} {vals[0]:10.4f} {vals[1]:7.2f} '
            f'{vals[2]:7.2f} {vals[3]:7.2f} {vals[4]:8.4f}')

def find(name, atoms):
    """the IC line in `name` whose four atom fields are exactly `atoms` ('*' included)"""
    i, j = block(name)
    hits = [n for n in range(i, j) if L[n].startswith('IC ') and L[n].split()[1:5] == atoms]
    assert len(hits) == 1, (name, atoms, hits)
    return hits[0]

def get(name, atoms):
    return [float(x) for x in L[find(name, atoms)].split()[5:10]]

def put(name, old_atoms, new_atoms, vals):
    L[find(name, old_atoms)] = fmt(new_atoms, vals)

def C(X, n): return f'C{X}{n}'
def H(X, n, k): return f'H{n}{HP[X][k]}'

for name, X in [('LOACL1', 'A'), ('LOACL2', 'A'), ('LOCCL1', 'C'), ('LOCCL2', 'C')]:
    c = lambda n: C(X, n); h = lambda n, k: H(X, n, k)
    # sp3 methylene H placement: the residue's own C14 pair (a CTL2 between C13 and C15)
    hA = get(name, [c(15), c(13), '*' + c(14), h(14, 0)])
    hB = get(name, [h(14, 0), c(13), '*' + c(14), h(14, 1)])
    v = get(name, [c(10), c(11), c(12), c(13)])
    put(name, [c(10), c(11), c(12), c(13)], [c(10), c(11), c(12), c(13)], [v[0], v[1], v[2], A_CCC, B_CC])
    v = get(name, [c(11), c(12), c(13), c(14)])
    put(name, [c(11), c(12), c(13), c(14)], [c(11), c(12), c(13), c(14)], [B_CC, A_CCC, FREE.get(name, v[2]), A_CCC, B_CC])
    v = get(name, [c(12), c(13), c(14), c(15)])
    put(name, [c(12), c(13), c(14), c(15)], [c(12), c(13), c(14), c(15)], [B_CC, A_CCC, v[2], v[3], v[4]])
    for n in (12, 13):
        # shipped: 'C(n+1) C(n-1) *Cn Hn_a' and 'C(n+1) C(n-1) *Cn Hn_b' (-2: identical values)
        # or 'Hn_a C(n-1) *Cn Hn_b'; normalize to the C14 pattern
        put(name, [c(n + 1), c(n - 1), '*' + c(n), h(n, 0)], [c(n + 1), c(n - 1), '*' + c(n), h(n, 0)],
            [B_CC, A_CCC, hA[2], hA[3], hA[4]])
        i, j = block(name)
        k = next(m for m in range(i, j) if L[m].startswith('IC ') and L[m].split()[4] == h(n, 1))
        L[k] = fmt([h(n, 0), c(n - 1), '*' + c(n), h(n, 1)], hB)

for name, X in [(f'LN{x}CL{q}', x) for x in 'ABCD' for q in '12']:
    c = lambda n: C(X, n); h = lambda n, k: H(X, n, k)
    cis = get(name, [c(11), c(12), c(13), c(14)])              # C11-C12=C13-C14
    hc12 = get(name, [c(13), c(11), '*' + c(12), h(12, 0)])
    hc13 = get(name, [c(14), c(12), '*' + c(13), h(13, 0)])
    v = get(name, [c(13), c(14), c(15), c(16)])
    put(name, [c(13), c(14), c(15), c(16)], [c(13), c(14), c(15), c(16)], [v[0], v[1], v[2], cis[1], hc12[0]])
    put(name, [c(14), c(15), c(16), c(17)], [c(14), c(15), c(16), c(17)], cis)
    put(name, [c(16), c(14), '*' + c(15), h(15, 0)], [c(16), c(14), '*' + c(15), h(15, 0)], hc12)
    put(name, [c(17), c(15), '*' + c(16), h(16, 0)], [c(17), c(15), '*' + c(16), h(16, 0)], hc13)
    v = get(name, [c(15), c(16), c(17), c(18)])
    put(name, [c(15), c(16), c(17), c(18)], [c(15), c(16), c(17), c(18)], [hc12[0], cis[3], FREE.get(name, v[2]), v[3], v[4]])
    v = get(name, [c(16), c(17), c(18), h(18, 0)])
    # FREE[name + ':CH3'] rotates the terminal methyl by that many degrees
    put(name, [c(16), c(17), c(18), h(18, 0)], [c(16), c(17), c(18), h(18, 0)],
        [cis[4], v[1], v[2] + FREE.get(name + ':CH3', 0.0), v[3], v[4]])

open(dst, 'w').write('\n'.join(L))
