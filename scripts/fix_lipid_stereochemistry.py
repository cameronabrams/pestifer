"""Correct the stereochemistry of CHARMM36 residues whose internal coordinates build the wrong isomer.

This is the script that generated the stereochemistry hunks of the patches in
pestifer/resources/charmmff/feb26/patches/.  Regenerate a patch with

    python scripts/fix_lipid_stereochemistry.py <file> base.str fixed.str
    diff -u orig.str fixed.str    # (relabeled) is the patch body

where base.str is the release file with any earlier fix applied (for the cardiolipin stream, the
output of fix_mixed_chain_cardiolipins.py; for every other file, the release file itself) and
orig.str is the release file.  toppar_all36_lipid_inositol.str has CRLF line endings, which this
script writes as LF; diff it with --strip-trailing-cr (pestifer's patch reader ignores line
endings).  Only IC values change, and the "(cis)" labels of CYSF/CYSG's atom comments: no atom,
type, charge, bond or parameter.

Found by building every lipid residue from its own ICs with psfgen and reading each C=C and each
stereocenter off the build (see the CHANGELOG entry).  The fixes, by kind:

  cis       A C=C typed CEL1=CEL1 whose ICs are a saturated chain's (bond 1.53 A, angles 112,
            torsion 180), so it builds trans.  The ICs placing Cn, Cn+1 and their hydrogens take the
            residue's own C9=C10 values in the same chain, the way fix_mixed_chain_cardiolipins.py
            treats the linolenoyl cardiolipins.  Torsions not across the bond are kept as shipped.
  invert    One stereocenter built as its mirror image: every improper IC centered on it has the
            opposite sign from the residue's correct siblings.  Negating them swaps the two
            substituents those ICs place.
  mirror    Every torsion among the named atoms negated: the mirror image of that fragment in the
            same conformation, so a correct ring stays a chair (PYPI's inositol).
  set       One IC value replaced (CER3E's H2S, built at a 76 degree angle on the wrong face).
  prenyl-E  A prenyl C=C built Z: CHARMM measures it to the methyl, so 180 puts the chain cis.  Set
            to 0 (chain trans, E), as biological farnesyl and geranylgeranyl are.
"""
import re
import sys

INOSITOL = (['C11', 'C12', 'C13', 'C14', 'C15', 'C16', 'O12'] + [f'O{i}' for i in range(2, 7)]
            + [f'H{i}' for i in range(1, 7)] + [f'HO{i}' for i in range(2, 7)])

PI_HEADS = ['', '13', '14', '15', '24', '25', '2A', '2B', '2C', '2D', '33', '34', '35']

FIXES = {
    'toppar_all36_lipid_inositol.str':
        [(f'PLPI{h}', 'cis', 'C2', 12) for h in PI_HEADS]
        + [(f'PNPI{h}', 'cis', 'C2', n) for h in PI_HEADS for n in (12, 15)]
        + [('PYPI', 'mirror', INOSITOL)],
    'toppar_all36_lipid_miscellaneous.str':
        [('DUPC', 'cis', c, 12) for c in ('C2', 'C3')],
    'top_all36_lipid.rtf':
        [(r, 'invert', 'C12') for r in ('POPS', 'DLPS', 'POPG', 'DOPG', 'DLPG')],
    'toppar_all36_lipid_sphingo.str':
        # CER2's H2S, 120 degrees from C3S on the face away from NF: 2S
        [('CER3E', 'set', ['C3S', 'C1S', '*C2S', 'H2S'], {2: -114.50, 3: 108.00})],
    'toppar_all36_lipid_cardiolipin.str':
        # all three glycerol centers are mirrored; its cyclopropane (CA9, CA10) matches PMCL2's
        [('PMCL1', 'invert', c) for c in ('C12', 'C2', 'C32')],
    'toppar_all36_lipid_prot.str':
        [('CYSF', 'prenyl-E', [(1, 4), (6, 9)]),
         ('CYSG', 'prenyl-E', [(1, 4), (6, 9), (11, 14)])],
}

NUM = re.compile(r'\S+')


def block(L, name):
    i = next(n for n, l in enumerate(L) if l.split()[:2] == ['RESI', name])
    j = next((n for n in range(i + 1, len(L))
              if L[n].split()[:1] and L[n].split()[0].upper() in ('RESI', 'PRES', 'END')), len(L))
    return i, j


def ics(L, name):
    i, j = block(L, name)
    return [n for n in range(i, j) if L[n].split()[:1] == ['IC']]


def find(L, name, atoms):
    hits = [n for n in ics(L, name) if L[n].split()[1:5] == atoms]
    assert len(hits) == 1, (name, atoms, hits)
    return hits[0]


def get(L, name, atoms):
    return [float(x) for x in L[find(L, name, atoms)].split()[5:10]]


def setval(L, n, k, value):
    """replace value k (0..4: r, theta, phi, theta, r) of IC line n in place, keeping its width"""
    toks = list(NUM.finditer(L[n]))
    m = toks[5 + k]
    old = m.group()
    dec = len(old.split('.')[1]) if '.' in old else 2
    new = f'{value:.{dec}f}'.rjust(len(old))
    L[n] = L[n][:m.start()] + new + L[n][m.end():]


def put(L, name, atoms, vals):
    n = find(L, name, atoms)
    for k, v in enumerate(vals):
        if v is not None:
            setval(L, n, k, v)


def h_ic(L, name, c, prev, nxt):
    """the IC 'C(n+1) C(n-1) *Cn H' placing the vinyl hydrogen of Cn"""
    hits = [L[n].split()[1:5] for n in ics(L, name)
            if L[n].split()[1:4] == [nxt, prev, '*' + c] and L[n].split()[4].startswith('H')]
    assert len(hits) == 1, (name, c, hits)
    return hits[0]


def fix_cis(L, name, p, n, m=9):
    c = lambda k: f'{p}{k}'
    cis = get(L, name, [c(m - 1), c(m), c(m + 1), c(m + 2)])
    h1 = get(L, name, h_ic(L, name, c(m), c(m - 1), c(m + 1)))
    h2 = get(L, name, h_ic(L, name, c(m + 1), c(m), c(m + 2)))
    assert abs(cis[2]) < 20 and abs(h1[0] - 1.35) < 0.05, (name, 'reference is not a cis C=C', cis, h1)
    tgt = get(L, name, [c(n - 1), c(n), c(n + 1), c(n + 2)])
    assert abs(abs(tgt[2]) - 180) < 20, (name, n, 'target is not built trans', tgt)
    put(L, name, [c(n - 2), c(n - 1), c(n), c(n + 1)], [None, None, None, cis[1], h1[0]])
    put(L, name, [c(n - 1), c(n), c(n + 1), c(n + 2)], cis)
    put(L, name, h_ic(L, name, c(n), c(n - 1), c(n + 1)), h1)
    put(L, name, h_ic(L, name, c(n + 1), c(n), c(n + 2)), h2)
    put(L, name, [c(n), c(n + 1), c(n + 2), c(n + 3)], [h1[0], cis[3], None, None, None])


def fix_invert(L, name, center):
    hits = [n for n in ics(L, name) if L[n].split()[3] == '*' + center]
    assert len(hits) >= 2, (name, center, hits)
    for n in hits:
        setval(L, n, 2, -float(L[n].split()[7]))


def fix_mirror(L, name, atoms):
    for n in ics(L, name):
        four = [a.lstrip('*') for a in L[n].split()[1:5]]
        if atoms is None or set(four) <= set(atoms):
            phi = float(L[n].split()[7])
            if abs(abs(phi) - 180) > 1e-6:      # -180 and 180 are the same torsion
                setval(L, n, 2, -phi)


def fix_set(L, name, atoms, vals):
    put(L, name, atoms, [vals.get(k) for k in range(5)])


def fix_prenyl_e(L, name, pairs):
    for a, b in pairs:
        atoms = [f'C{a}', f'C{a + 1}', f'C{a + 2}', f'C{b}']
        assert abs(get(L, name, atoms)[2]) == 180.0, (name, atoms)
        put(L, name, atoms, [None, None, 0.0, None, None])
        # the atom comment drawing this unit's C=C says "(cis)"; a terminal unit (two methyls) is
        # neither and is left alone
        i, j = block(L, name)
        k = next(k for k in range(i, j) if L[k].split()[:2] == ['ATOM', f'C{a + 1}'])
        assert '(cis)' in L[k], (name, L[k])
        L[k] = L[k].replace('(cis)', '(trans)')


OPS = {'cis': fix_cis, 'invert': fix_invert, 'mirror': fix_mirror, 'set': fix_set,
       'prenyl-E': fix_prenyl_e}


def fix_text(filename, text):
    L = text.split('\n')
    for name, op, *args in FIXES[filename]:
        OPS[op](L, name, *args)
    return '\n'.join(L)


if __name__ == '__main__':
    filename, src, dst = sys.argv[1:4]
    open(dst, 'w').write(fix_text(filename, open(src).read()))
