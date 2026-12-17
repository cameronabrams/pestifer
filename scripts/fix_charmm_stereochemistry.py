"""Correct the stereochemistry of CHARMM36 residues whose internal coordinates build the wrong isomer.

This is the script that generated the stereochemistry hunks of the patches in
pestifer/resources/charmmff/feb26/patches/.  Regenerate a patch with

    python scripts/fix_charmm_stereochemistry.py <file> base.str fixed.str
    diff -u orig.str fixed.str    # (relabeled) is the patch body

where base.str is the release file with any earlier fix applied (for the cardiolipin stream, the
output of fix_mixed_chain_cardiolipins.py; for every other file, the release file itself) and
orig.str is the release file.  toppar_all36_lipid_inositol.str has CRLF line endings, which this
script writes as LF; diff it with --strip-trailing-cr (pestifer's patch reader ignores line
endings).  Only IC values change, the "(cis)" labels of CYSF/CYSG's atom comments, and one RESI
name (see rename): no atom, type, charge, bond or parameter.

Found by building every lipid residue from its own ICs with psfgen and reading each C=C and each
stereocenter off the build (see the CHANGELOG entry), then the same for the protein, carbohydrate and
nucleic-acid streams, checked against the PDB Chemical Component Dictionary, each residue's own
comment, and its correct siblings.  The fixes, by kind:

  cis       A C=C typed CEL1=CEL1 whose ICs are a saturated chain's (bond 1.53 A, angles 112,
            torsion 180), so it builds trans.  The ICs placing Cn, Cn+1 and their hydrogens take the
            residue's own C9=C10 values in the same chain, the way fix_mixed_chain_cardiolipins.py
            treats the linolenoyl cardiolipins.  Torsions not across the bond are kept as shipped.
  invert    One stereocenter built as its mirror image: every improper IC centered on it has the
            opposite sign from the residue's correct siblings.  Negating them swaps the two
            substituents those ICs place.
  mirror    Every torsion among the named atoms negated: the mirror image of that fragment in the
            same conformation, so a correct ring stays a chair (PYPI's inositol; with no atoms named,
            the whole residue, as for ALIDNA/BLIDNA).
  set       One IC value replaced (CER3E's H2S, built at a 76 degree angle through the plane of
            C2S's other substituents; the cis-hydroxyisopentenyl adenosines, whose CH2OH carbon is
            built trans to the chain).
  copy      Every IC among the named atoms takes a correct sibling's values (the nucleoside
            diphosphates' ribose, from the triphosphates).
  swap      One center inverted in Cartesian space (see fix_swap), for residues whose propers as
            well as impropers place its substituents.
  rotate    A torsion turned, to clear a contact another fix leaves.
  prenyl-E  A prenyl C=C built Z: CHARMM measures it to the methyl, so 180 puts the chain cis.  Set
            to 0 (chain trans, E), as biological farnesyl and geranylgeranyl are.
  rename    A RESI renamed, the one change here that is not an IC value.  CGenFF's NAD is the
            nucleotide stream's pre-2015 definition (old atom names AC1', NC1' ..., CGenFF types),
            which the stream itself renamed NAD1 when it gave NAD PDB atom names.  Loaded first, it
            hides the stream's NAD, so a deposited NAD matches 1 of its 44 heavy atoms and psfgen
            leaves 67 of 70 atoms at the origin.  Renamed NADC, so NAD is the stream's.

A RESI that appears in two files psfgen reads is built from whichever file is loaded FIRST
(psfgen: "duplicate residue key ... will be ignored"), and pestifer loads its default topologies,
top_all36_cgenff.rtf among them, before any residue-specific stream.  So a fix in a stream does
not reach a residue CGenFF also defines; check top_all36_cgenff.rtf for each residue fixed.
"""
import re
import sys

INOSITOL = (['C11', 'C12', 'C13', 'C14', 'C15', 'C16', 'O12'] + [f'O{i}' for i in range(2, 7)]
            + [f'H{i}' for i in range(1, 7)] + [f'HO{i}' for i in range(2, 7)])

RIBOSE = ["C1'", "C2'", "C3'", "C4'", "O4'", "C5'", "O2'", "O3'",
          "H1'", "H2'", "H2''", "H3'", "H4'", "H5'", "H5''", 'H3T', 'H2T']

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
        # CER2's H2S, 120 degrees from C3S on the face away from NF, as in every 2S ceramide
        [('CER3E', 'set', ['C3S', 'C1S', '*C2S', 'H2S'], {2: -114.50, 3: 108.00})],
    'toppar_all36_lipid_cardiolipin.str':
        # all three glycerol centers are mirrored; its cyclopropane (CA9, CA10) matches PMCL2's
        [('PMCL1', 'invert', c) for c in ('C12', 'C2', 'C32')],
    'toppar_all36_lipid_prot.str':
        [('CYSF', 'prenyl-E', [(1, 4), (6, 9)]),
         ('CYSG', 'prenyl-E', [(1, 4), (6, 9), (11, 14)])],
    'toppar_all36_na_nad_ppi.str':
        # the diphosphates' ribose is built xylo (ADP, GDP also arabino) while AMP/ATP/GMP/GTP... in
        # the same file are right; their ribose ICs take the triphosphate's values.  The NAD family
        # has every center the PDB Chemical Component Dictionary disagrees with inverted, and no
        # correctly built sibling with its atom names.
        [(dp, 'copy', tp, RIBOSE) for dp, tp in (('ADP', 'ATP'), ('GDP', 'GTP'), ('CDP', 'CTP'),
                                                  ('TDP', 'TTP'), ('UDP', 'UTP'))]
        + [(r, 'swap', c, x, h) for r in ('NAD', 'NAI', 'NAP', 'NDP')
           for c, x, h in (('C4B', 'C5B', 'H4B'), ('C3B', 'O3B', 'H3B'),
                           ('C3D', 'O3D', 'H3D'), ('C2D', 'O2D', 'H2D'))]
        # inverting C4B swings the pyrophosphate half; in NAP's IC conformation it lands on H3B
        # (1.2 A from O2A).  gamma trans (C3B C4B C5B O5B ~180) clears it.
        + [('NAP', 'rotate', ('C4B', 'C5B'), -155.0)],
    'toppar_all36_prot_modify_res.str':
        # DMK's C-alpha improper is written 'C N *CA CB' with the sign of 'N C *CA CB'; B2H's
        # threonyl CB1 has the opposite sign from THR's CB; LYX C21 against the CCD
        [('DMK', 'invert', 'CA'), ('B2H', 'invert', 'CB1'), ('LYX', 'swap', 'C21', 'C22', 'H21'),
         # the swap puts the C22 methyl on the amide N17-H17 and O38; C23 C21 S20 C19 trans clears it
         ('LYX', 'rotate', ('C21', 'S20'), 120.0)],
    'toppar_all36_carb_imlab.str':
        [('BGULA', 'invert', 'C1')]                                       # built alpha
        + [(r, 'invert', 'C5') for r in ('ALALNA', 'BLALNA')]            # built D-GalNAc
        + [(r, 'invert', 'C4') for r in ('AGLAA', 'ALGLAA')]             # built galacto
        + [(r, 'invert', 'C2') for r in ('ARIBP', 'BRIBP')]              # built arabino
        + [(r, 'invert', c) for r in ('ALYXP', 'BLYXP') for c in ('C2', 'C4')]
        + [(r, 'invert', c) for r in ('BARBP', 'BDARBP') for c in ('C1', 'C2', 'C4')]
        + [(r, 'mirror', None) for r in ('ALIDNA', 'BLIDNA')],          # built D, named and commented L
}

# HIA/SIA are commented "cis-hydroxyisopentenyl" (io6A, Z) but put the CH2OH carbon C16 trans to C12.
# Their nucleoside forms BHIA/BSIA also appear in both RNA streams, but after the streams' RETURN,
# where neither CHARMM nor psfgen reads them; the copies that build are top_all36_cgenff.rtf's.
CIS_HYDROXYISOPENTENYL = ['C12', 'C13', 'C14', 'C16']
RNA_MODIFIED = (
    # wybutosine's side-chain C15 is built D; it is L (S), as in the CCD.  The nucleoside BYYG has the
    # same inversion, here (after RETURN, read only by pestifer) and in CGenFF (the copy psfgen builds);
    # its C15 is placed by impropers alone, so negating them suffices
    [('YYG', 'swap', 'C15', 'C16', 'H15'), ('BYYG', 'invert', 'C15')]
    # HIA, SIA; and BHIA, BSIA, which sit after the file's RETURN: psfgen builds CGenFF's copies,
    # but pestifer's own reader (and so its double-bond reference) reads these
    + [(r, 'set', CIS_HYDROXYISOPENTENYL, {2: 0.0}) for r in ('HIA', 'SIA', 'BHIA', 'BSIA')])
FIXES['toppar_all36_na_rna_modified.str'] = RNA_MODIFIED
FIXES['toppar_all36_na_rna_modified_for_new_psf_gen_code_2022.str'] = RNA_MODIFIED
FIXES['top_all36_cgenff.rtf'] = ([(r, 'set', CIS_HYDROXYISOPENTENYL, {2: 0.0}) for r in ('BHIA', 'BSIA')]
                                 + [('BYYG', 'invert', 'C15')]
                                 # the stream's pre-2015 NAD under its old name: hides the stream's NAD
                                 + [('NAD', 'rename', 'NADC')])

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


def fix_copy(L, name, sibling, atoms):
    """Every IC of ``name`` whose four atoms are all in ``atoms`` takes all five values of the
    sibling's IC with the same atom fields (an IC the sibling lacks is left alone)."""
    sib = {tuple(L[n].split()[1:5]): [float(x) for x in L[n].split()[5:10]] for n in ics(L, sibling)}
    hits = 0
    for n in ics(L, name):
        four = tuple(L[n].split()[1:5])
        if set(a.lstrip('*') for a in four) <= set(atoms) and four in sib:
            for k, v in enumerate(sib[four]):
                setval(L, n, k, v)
            hits += 1
    assert hits, (name, sibling)


# --- swap: a small IC builder, so a center can be inverted in Cartesian space --------------------

def _place(a, b, c, r, theta, phi):
    """the point d bonded to c with |cd| = r, angle b-c-d = theta and dihedral a-b-c-d = phi"""
    import numpy as np
    theta, phi = np.radians(theta), np.radians(phi)
    bc = (c - b) / np.linalg.norm(c - b)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    d2 = np.array([-r * np.cos(theta), r * np.sin(theta) * np.cos(phi), r * np.sin(theta) * np.sin(phi)])
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def _dihedral(p0, p1, p2, p3):
    import numpy as np
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - b0 @ b1 * b1, b2 - b2 @ b1 * b1
    return float(np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w)))


def _ic_table(L, name):
    out = []
    for n in ics(L, name):
        f = L[n].split()
        out.append((n, f[1], f[2], f[3].lstrip('*'), f[4], f[3].startswith('*'), [float(x) for x in f[5:10]]))
    return out


def _build(table):
    """Coordinates from the ICs alone: seed the first IC whose lengths and angle are all nonzero,
    then place forward (L from I, J, K) and, for a proper, backward (I from L, K, J) until nothing
    new can be placed.  Every IC of a residue is self-consistent where it matters for this script:
    the fixes below are verified by psfgen builds, not by this builder."""
    import numpy as np
    x = {}
    for n, i, j, k, l, imp, v in table:
        if not imp and min(v[0], v[1], v[3], v[4]) > 0:
            x[j] = np.zeros(3)
            x[i] = np.array([v[0], 0.0, 0.0])
            t = np.radians(v[1])
            # |JK| is not on this IC line; take it from an IC that has J-K as its first bond
            r_jk = next((w[0] for _, i2, j2, k2, l2, imp2, w in table if not imp2 and (i2, j2) == (j, k)), 1.53)
            x[k] = r_jk * np.array([np.cos(t), np.sin(t), 0.0])
            break
    changed = True
    while changed:
        changed = False
        for n, i, j, k, l, imp, v in table:
            if i in x and j in x and k in x and l not in x and v[4] > 0 and v[3] > 0:
                x[l] = _place(x[i], x[j], x[k], v[4], v[3], v[2])
                changed = True
            elif not imp and l in x and k in x and j in x and i not in x and v[0] > 0 and v[1] > 0:
                x[i] = _place(x[l], x[k], x[j], v[0], v[1], v[2])
                changed = True
    return x


def _bonds(L, name):
    i, j = block(L, name)
    out = []
    for n in range(i, j):
        f = L[n].split('!')[0].split()
        if f[:1] and f[0].upper() in ('BOND', 'DOUB', 'DOUBLE', 'TRIP', 'TRIPLE'):
            out += list(zip(f[1::2], f[2::2]))
    return out


def fix_swap(L, name, center, heavy, hydrogen):
    """Invert ``center`` by exchanging its substituent ``heavy`` (with everything beyond it) and
    its hydrogen, as a rigid rotation about the center, in coordinates built from the residue's
    own ICs; then every IC dihedral the move changed is rewritten from the new coordinates.  Bond
    lengths and angles are kept as written.  Where a center's substituents are placed by proper
    ICs as well as impropers (the diphosphates' and NADs' riboses), negating the impropers alone
    makes the two disagree and psfgen breaks the ring; this rewrites both."""
    import numpy as np
    bonds = _bonds(L, name)
    table = _ic_table(L, name)
    x = _build(table)
    nbr = {}
    for a, b in bonds:
        nbr.setdefault(a, set()).add(b)
        nbr.setdefault(b, set()).add(a)
    sub, todo = {heavy}, [heavy]
    while todo:
        for y in nbr.get(todo.pop(), ()):
            if y != center and y not in sub:
                sub.add(y)
                todo.append(y)
    assert hydrogen not in sub, (name, center, 'the substituent is in a ring with the hydrogen')
    c = x[center]
    u, w = (x[heavy] - c), (x[hydrogen] - c)
    u, w = u / np.linalg.norm(u), w / np.linalg.norm(w)
    def rot(p, a, b):            # rotate p about c taking direction a onto b
        ax = np.cross(a, b)
        s, co = np.linalg.norm(ax), a @ b
        if s < 1e-9:
            return p
        ax /= s
        v = p - c
        return c + v * co + np.cross(ax, v) * s + ax * (ax @ v) * (1 - co)
    new = dict(x)
    for a in sub:
        new[a] = rot(x[a], u, w)
    new[hydrogen] = rot(x[hydrogen], w, u)
    for n, i, j, k, l, imp, v in table:
        if all(a in new for a in (i, j, k, l)):
            phi = _dihedral(new[i], new[j], new[k], new[l])
            old = _dihedral(x[i], x[j], x[k], x[l])
            if abs(((phi - old) + 180) % 360 - 180) > 0.5:
                # shift the written value by the change in the built geometry, so an IC the
                # builder did not reproduce exactly keeps its own offset
                written = v[2]
                setval(L, n, 2, ((written + phi - old) + 180) % 360 - 180)


def fix_rotate(L, name, bond, offset):
    """Rotate about ``bond``: every proper IC whose middle two atoms are that bond, either way
    round, has ``offset`` degrees added to its dihedral.  For a clash a fix leaves in the residue's
    IC conformation; it changes no configuration."""
    hits = 0
    for n in ics(L, name):
        f = L[n].split()
        if not f[3].startswith('*') and {f[2], f[3]} == set(bond):
            setval(L, n, 2, ((float(f[7]) + offset) + 180) % 360 - 180)
            hits += 1
    assert hits, (name, bond)


OPS = {'cis': fix_cis, 'invert': fix_invert, 'mirror': fix_mirror, 'set': fix_set,
       'prenyl-E': fix_prenyl_e, 'copy': fix_copy, 'swap': fix_swap,
       'rotate': fix_rotate}


def fix_rename(L, name, new):
    hits = [n for n, ln in enumerate(L) if ln.split()[:2] == ['RESI', name]]
    assert len(hits) == 1, (name, hits)
    assert not any(ln.split()[:2] == ['RESI', new] for ln in L), new
    L[hits[0]] = L[hits[0]].replace(f'RESI {name} ', f'RESI {new}' + ' ' * (len(name) - len(new) + 1), 1)


OPS['rename'] = fix_rename


def fix_text(filename, text):
    L = text.split('\n')
    for name, op, *args in FIXES[filename]:
        OPS[op](L, name, *args)
    return '\n'.join(L)


if __name__ == '__main__':
    filename, src, dst = sys.argv[1:4]
    open(dst, 'w').write(fix_text(filename, open(src).read()))
