"""Draw a lipid's 2D structure in the conventional orientation: headgroup up, tails hanging down.

Open Babel lays out from the 3D conformer and offers no control over orientation, so a POPC came
out lying on its side.  Here obabel supplies only the connectivity; bond orders and charges come
from valence (every hydrogen is in the conformer), stereochemistry from the 3D coordinates, and
RDKit does the depiction, which can then be rotated deliberately.

What is drawn: every double bond's cis/trans and every real stereocenter's wedge, as the
conformer has them; no hydrogen on carbon; hydrogens on O and N as part of their labels.

The orientation rule is derived from the molecule rather than tuned per species, so one routine
serves every lipid in the collection.  A sterol has no acyl chain, but CHARMM names its side
chain C20-C27, which the chain pattern reads as one, so it hangs below the rings like a tail.

Usage:  python lipid2d.py <conformer.pdb> <out.svg>     (also writes <out.png>)
"""
import os
import re
import subprocess
import sys
import tempfile

import numpy as np
from rdkit import Chem
from rdkit.Chem import rdDepictor
from rdkit.Chem.Draw import rdMolDraw2D

MIN_CHAIN_CARBONS = 6
SUGAR_RING_SIZE = 5
_IDX = 'pdb_row'

# CHARMM names acyl carbons two different ways and both must be read:
#   C21/C318/CA16  -- glycerophospholipids and cardiolipins: chain tag, then position
#   C10S/C16F      -- sphingolipids: position, THEN chain tag (S = sphingoid base, F = N-acyl)
# A single pattern catches only the first, which is why sphingomyelin and the ceramides came back
# as "no acyl chains found".
_CHAIN_PATTERNS = (re.compile(r'C(?P<tag>[0-9A-Z])(?P<pos>[0-9]+)$'),
                   re.compile(r'C(?P<pos>[0-9]+)(?P<tag>[SF])$'))


def pdb_atom_names(pdb):
    return [ln[12:16].strip() for ln in open(pdb) if ln.startswith(('ATOM', 'HETATM'))]


def _element_of(name):
    """CHARMM atom name -> element symbol: the first alphabetic character, and only that.

    Deliberately not a longest-match against the periodic table.  A cardiolipin's arm carbons are
    named CA1..CA18, and two-letter matching reads `CA16` as CALCIUM -- which is exactly what
    happened when the element was left for Open Babel to guess, giving a structure drawn with
    `CaH3` groups hanging off it.  Lipid topologies use only C, H, O, N, P and S, so the first
    letter is unambiguous here.
    """
    for ch in name:
        if ch.isalpha():
            return ch.upper()
    return 'C'


def _with_element_column(pdb):
    """A copy of the conformer PDB with columns 77-78 filled in.

    pestifer's conformer PDBs stop at the occupancy/B columns, leaving the element field blank,
    so any reader has to guess the element from the atom NAME -- and guessing is what produced
    the calcium.  Writing the column makes the element explicit before bond perception runs,
    rather than correcting it afterwards when it has already influenced the perceived bonds.
    """
    fh = tempfile.NamedTemporaryFile('w', suffix='.pdb', delete=False)
    for ln in open(pdb):
        if ln.startswith(('ATOM', 'HETATM')):
            row = ln.rstrip('\n').ljust(78)
            ln = row[:76] + f'{_element_of(row[12:16].strip()):>2s}' + '\n'
        fh.write(ln)
    fh.close()
    return fh.name


def _aliphatic_suffix(mol, ordered):
    """Split a named carbon run into (pivot, moving tail) at the last substituted carbon.

    A chain is only safe to swing rigidly where it is a plain hydrocarbon.  In a
    glycerophospholipid it already is -- C21 carries the carbonyl and ester oxygens and
    everything past it is CH2 -- but a sphingoid base is not: C1S, C2S and C3S carry the backbone
    oxygen, the amide nitrogen and a hydroxyl.  Rotating from C1S dragged the whole polar head
    with it and the ceramide came out with its hydroxyls crossing the backbone.

    So walk inward from the tip while each carbon has only carbon neighbours, and pivot on the
    first substituted one found.
    """
    cut = len(ordered) - 1
    while cut > 0:
        atom = mol.GetAtomWithIdx(ordered[cut])
        if any(nb.GetSymbol() not in ('C', 'H') for nb in atom.GetNeighbors()):
            break
        cut -= 1
    return ordered[cut], ordered[cut + 1:]


def acyl_chains(mol, names_by_index):
    """Ordered carbon runs, one per acyl chain, in the index space of ``names_by_index``.

    ``pivot`` is the chain's first carbon -- the ester or amide carbonyl -- and the moving set is
    every carbon beyond it.  Rotating that set about the pivot swings the tail rigidly: bond
    lengths and angles within the chain are untouched, and so is the carbonyl oxygen, which hangs
    off the pivot rather than moving with it.

    Two filters, and the second is the one that is easy to get wrong.

    A short run is not a chain: a glycerophosphocholine's C11-C15 parse as a five-member
    "chain 1" whose tip sits up in the headgroup, so a length floor keeps the headgroup out.
    But the floor cannot be the only filter.  At eight it also excluded dihexanoyl PC, whose
    chains are genuinely six carbons; dropping it to six to admit them pulled in every
    INOSITOL RING, six carbons that would then be swung downwards as though they were a tail,
    which would have wrecked all 81 PI drawings.

    So runs touching a ring are rejected -- but only a sugar-sized one.  Rejecting every ring
    costs the bacterial cardiolipins their cyclopropane arm: PMCL1 carries a real CA9-CA17-CA10
    cyclopropane and lost a whole chain under a blanket rule.
    """
    groups = {}
    for idx, nm in names_by_index.items():
        for pat in _CHAIN_PATTERNS:
            m = pat.fullmatch(nm or '')
            if m:
                groups.setdefault(m.group('tag'), []).append((int(m.group('pos')), idx))
                break
    in_sugar_ring = {i for ring in mol.GetRingInfo().AtomRings()
                     if len(ring) >= SUGAR_RING_SIZE for i in ring}
    out = []
    for members in groups.values():
        if len(members) >= MIN_CHAIN_CARBONS and not any(i in in_sugar_ring for _, i in members):
            members.sort()
            out.append([i for _, i in members])
    return out


def head_indices(mol):
    """Headgroup reference atoms, chosen by ELEMENT so no name list has to be maintained.

    Phosphorus first -- every glycerophospholipid and sphingomyelin has it, a cardiolipin has two
    -- then nitrogen, which carries the ceramides and other N-headed lipids, then oxygen for a
    neutral glycerolipid.  Taken from what the molecule has rather than from its resname, so a
    species nobody enumerated still stands up the right way.
    """
    phosphorus = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == 'P']
    if phosphorus:
        return phosphorus
    # No phosphate: the polar region IS the head, so take nitrogen and oxygen together.  Using
    # nitrogen alone put a ceramide's reference on its mid-backbone amide and left the molecule
    # leaning; the hydroxyls are as much of its headgroup as the amide is.
    polar = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in ('N', 'O')]
    return polar


def _rotate(xy, theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.atleast_2d(xy) @ np.array([[c, s], [-s, c]])


def _read_molecule(pdb, charge=None):
    """Parse the conformer, strip hydrogens, and keep each surviving atom's PDB row.

    obabel is run WITHOUT its hydrogen-delete flag so that mol-block atom order matches the PDB
    exactly; the hydrogens come off afterwards in RDKit.  Deleting them in obabel instead left
    polar hydrogens behind on some lipids -- a cardiolipin arrived with 102 atoms against 100
    heavy ones -- which silently shifted a positional name mapping.  Tagging every atom with its
    PDB row before the strip removes the need for the counts to agree at all.

    Open Babel supplies only the CONNECTIVITY.  Bond orders and formal charges are then derived
    from valence (``_bond_orders_from_valence``), because Open Babel's own perception from
    geometry was wrong on 27 of the collection's 219 entries, and silently: it missed a C=C in
    eleven (ergosterol's 5,7-diene came out as one C6=C7, leaving C5 and C8 as false
    stereocenters) and drew every phosphatidylserine's carboxylate as a neutral COOH.
    """
    tmp = _with_element_column(pdb)
    try:
        block = subprocess.run(['obabel', tmp, '-omol'], capture_output=True, text=True,
                               check=True).stdout
    finally:
        os.unlink(tmp)
    mol = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if mol is None:
        raise RuntimeError(f'could not read a molecule from {pdb}')
    names = pdb_atom_names(pdb)
    if mol.GetNumAtoms() != len(names):
        raise RuntimeError(f'{pdb}: {len(names)} PDB atoms but {mol.GetNumAtoms()} in the mol '
                           f'block; the name mapping would be wrong')
    for atom in mol.GetAtoms():
        atom.SetIntProp(_IDX, atom.GetIdx())
    mol = _bond_orders_from_valence(mol, _net_charge(pdb) if charge is None else charge, pdb)
    # Open Babel writes wedge flags into the mol block (it wedged a phosphate P=O), and those
    # survive as bond directions whatever the atoms' stereo tags say.  Only perceived stereo is
    # drawn, so clear them all.
    for b in mol.GetBonds():
        b.SetBondDir(Chem.BondDir.NONE)
        b.ClearProp('_MolFileBondStereo') if b.HasProp('_MolFileBondStereo') else None
    _keep_real_stereo(mol)
    # Hydrogens come off only now, after stereo perception: perceived without them, every CH2
    # looks like a stereocenter (POPC arrived with 40), which is why an earlier version stripped
    # all stereochemistry.  RemoveAllHs, not RemoveHs, which keeps an H that defines a stereocenter
    # (cholesterol C8/C9/C14) and so drew C-H.  Polar H survive as the O/N labels' H counts.
    mol = Chem.RemoveAllHs(mol)
    return mol, {a.GetIdx(): names[a.GetIntProp(_IDX)] for a in mol.GetAtoms()}


def _net_charge(pdb):
    """The entry's net charge, from the ``info.yaml`` that sits beside every collection conformer."""
    import yaml
    info = os.path.join(os.path.dirname(os.path.abspath(pdb)), 'info.yaml')
    if not os.path.exists(info):
        raise RuntimeError(f'{pdb}: no info.yaml beside it; pass the net charge explicitly')
    return float(yaml.safe_load(open(info))['charge'])


def _bond_orders_from_valence(mol, charge, pdb):
    """Bond orders and formal charges from connectivity, explicit hydrogens and the net charge.

    Every hydrogen of a collection conformer is present, so the heavy atoms' valences fix the
    bond orders up to resonance (which phosphate oxygen carries the double bond).  Checked on all
    219 entries: the carbons this puts in a C=C are exactly the ones the entry's PSF types CEL1
    or CEL3, and no atom is left with an implicit hydrogen.  Both are asserted here, the second
    because an implicit H on any atom means the valence fit failed.
    """
    from rdkit.Chem import rdDetermineBonds
    q = int(round(charge))
    if abs(q - charge) > 1e-3:
        raise RuntimeError(f'{pdb}: net charge {charge} is not an integer')
    rw = Chem.RWMol(mol)
    for b in rw.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE)
    for a in rw.GetAtoms():
        a.SetFormalCharge(0)
        a.SetNoImplicit(True)
        a.SetNumExplicitHs(0)
    rdDetermineBonds.DetermineBondOrders(rw, charge=q, embedChiral=False)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    stray = [a.GetIdx() for a in out.GetAtoms() if a.GetNumImplicitHs()]
    if stray or sum(a.GetFormalCharge() for a in out.GetAtoms()) != q:
        raise RuntimeError(f'{pdb}: bond orders from valence failed (implicit H on {stray})')
    return out


def _phosphate_symmetric(mol):
    """A copy in which every phosphate's terminal oxygens are identical: single-bonded, uncharged,
    no hydrogen.  P=O against P-O(-) against P-OH is a resonance and protonation distinction,
    not a constitutional one, and it must not decide whether a carbon is a stereocenter."""
    rw = Chem.RWMol(mol)
    drop = []
    for p in [a for a in rw.GetAtoms() if a.GetSymbol() == 'P']:
        p.SetFormalCharge(1)
        p.SetNoImplicit(True)
        for o in p.GetNeighbors():
            if o.GetSymbol() != 'O' or o.GetDegree() - sum(n.GetSymbol() == 'H' for n in o.GetNeighbors()) != 1:
                continue
            rw.GetBondBetweenAtoms(p.GetIdx(), o.GetIdx()).SetBondType(Chem.BondType.SINGLE)
            o.SetFormalCharge(0)
            o.SetNoImplicit(True)
            o.SetNumRadicalElectrons(1)
            drop += [n.GetIdx() for n in o.GetNeighbors() if n.GetSymbol() == 'H']
    for i in sorted(drop, reverse=True):
        rw.RemoveAtom(i)
    out = rw.GetMol()
    Chem.SanitizeMol(out, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
    return out


def _keep_real_stereo(mol):
    """Assign stereochemistry from the 3D conformer, then keep only what is real.

    Kept: every double bond's cis/trans, and every carbon that is a stereocenter with an R/S
    label.  Dropped: phosphorus (its terminal oxygens are equivalent by resonance), centers
    RDKit cannot label, and centers that exist only because of protonation -- a cardiolipin's
    central glycerol carbon is prochiral, but in the -1 residues one phosphate carries the
    proton and RDKit calls it R.  The test for that is a copy with every phosphate's terminal
    oxygens made identical; a carbon that is no longer a labeled center there is dropped.
    """
    Chem.AssignStereochemistryFrom3D(mol)
    sym = _phosphate_symmetric(mol)
    Chem.AssignStereochemistryFrom3D(sym)
    real_sym = {sym.GetAtomWithIdx(i).GetIntProp(_IDX) for i, lab in
                Chem.FindMolChiralCenters(sym, useLegacyImplementation=False) if lab in ('R', 'S')}
    keep = {i for i, lab in Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)
            if lab in ('R', 'S') and mol.GetAtomWithIdx(i).GetSymbol() == 'C'
            and mol.GetAtomWithIdx(i).GetIntProp(_IDX) in real_sym}
    for a in mol.GetAtoms():
        if a.GetIdx() not in keep:
            a.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            if a.HasProp('_CIPCode'):
                a.ClearProp('_CIPCode')


def stereo_signature(pdb, charge=None):
    """``({atom name: 'R'|'S'}, {frozenset(two names): 'CIS'|'TRANS'})`` as the drawing shows it.
    Keyed by atom names, so conformers of one entry can be compared."""
    mol, names = _read_molecule(pdb, charge)
    centers = {names[i]: lab for i, lab in Chem.FindMolChiralCenters(mol, useLegacyImplementation=False)}
    bonds = {}
    for b in mol.GetBonds():
        st = b.GetStereo()
        if st in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ):
            bonds[frozenset((names[b.GetBeginAtomIdx()], names[b.GetEndAtomIdx()]))] = 'CIS'
        elif st in (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOE):
            bonds[frozenset((names[b.GetBeginAtomIdx()], names[b.GetEndAtomIdx()]))] = 'TRANS'
    return centers, bonds


def _lay_out_chain(mol, xy, pivot, moving, axis):
    """Lay ``moving`` out as a zigzag hanging from ``pivot`` along ``axis`` (radians).

    Every bend is +-60 degrees.  A double bond fixes the pair of bends at its two ends -- the
    same sign for cis, which puts both substituents on one side, opposite signs for trans -- and
    every other bend is chosen to bring the chain back toward the axis.  A cis bond therefore
    draws as a short sideways jog and the chain carries on downward, however many there are.
    Returns False (layout untouched) if ``moving`` is not a simple path from ``pivot``."""
    path = [int(pivot)] + [int(i) for i in moving]
    if any(mol.GetBondBetweenAtoms(a, b) is None for a, b in zip(path, path[1:])):
        return False
    n = len(path)
    stereo = {}                     # index k of the bond path[k]-path[k+1] -> 'cis' | 'trans'
    for k in range(1, n - 2):
        st = mol.GetBondBetweenAtoms(path[k], path[k + 1]).GetStereo()
        if st in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ):
            stereo[k] = 'cis'
        elif st in (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOE):
            stereo[k] = 'trans'
    length = float(np.linalg.norm(xy[path[1]] - xy[path[0]])) or 1.5
    turn = np.deg2rad(60.0)
    dev = lambda a: abs((a - axis + np.pi) % (2 * np.pi) - np.pi)
    heading = axis + turn / 2          # first bond leaves the carbonyl 30 degrees off the axis
    bends = {}                         # bend at path[k], between bond k-1 and bond k
    out = {path[0]: xy[path[0]].copy()}
    out[path[1]] = out[path[0]] + length * np.array([np.cos(heading), np.sin(heading)])
    for k in range(1, n - 1):
        if k not in bends:
            if k in stereo:            # bends at path[k] and path[k+1] bracket the double bond
                pick = min((+1, -1), key=lambda sg: dev(heading + sg * turn
                                                         + (sg if stereo[k] == 'cis' else -sg) * turn))
                bends[k] = pick
                bends[k + 1] = pick if stereo[k] == 'cis' else -pick
            else:
                bends[k] = min((+1, -1), key=lambda sg: dev(heading + sg * turn))
        heading += bends[k] * turn
        out[path[k + 1]] = out[path[k]] + length * np.array([np.cos(heading), np.sin(heading)])
    for i, p in out.items():
        xy[i] = p
    return True


def _check_drawn_double_bonds(mol, xy):
    """Every cis/trans double bond must be DRAWN that way.  The stereo tag does not move atoms;
    the depiction's coordinates do, so a layout that put a cis bond's substituents on opposite
    sides would draw trans under a cis tag.  Checked on the final coordinates, after the tails
    have been swung."""
    for b in mol.GetBonds():
        st = b.GetStereo()
        if st == Chem.BondStereo.STEREONONE:
            continue
        a, c = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        s1, s2 = b.GetStereoAtoms()
        axis = xy[c] - xy[a]
        side = lambda p, o: np.sign(axis[0] * (xy[p] - xy[o])[1] - axis[1] * (xy[p] - xy[o])[0])
        drawn_cis = side(s1, a) == side(s2, a)
        want_cis = st in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ)
        if drawn_cis != want_cis:
            raise RuntimeError(f'double bond {a}-{c} is tagged {st} but drawn '
                               f'{"cis" if drawn_cis else "trans"}')


def draw(pdb, out_svg, width=420, height=560, fan_degrees=12.0, charge=None):
    mol, names_by_index = _read_molecule(pdb, charge)
    runs, heads = acyl_chains(mol, names_by_index), head_indices(mol)
    chains = []
    for ordered in runs:
        pivot, moving = _aliphatic_suffix(mol, ordered)
        if moving:
            chains.append((pivot, moving[-1], moving))
    if not chains:
        raise RuntimeError(f'{pdb}: no acyl chains found -- a sterol, or an unknown naming scheme')
    if not heads:
        raise RuntimeError(f'{pdb}: no headgroup atom found')

    rdDepictor.Compute2DCoords(mol)
    conf = mol.GetConformer()
    xy = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
                   for i in range(mol.GetNumAtoms())])

    # 1. Stand it up: headgroup above the chain attachments.
    #
    # NOT on the head->tips vector, which was the first attempt and does not work: RDKit's
    # depiction sends the two tails in opposite directions, so their centroid lands almost on the
    # headgroup, the vector is near zero and its direction is noise.  The attachments are a stable
    # reference because they sit on the backbone.
    pivots = [p for p, _, _ in chains]
    up = xy[heads].mean(axis=0) - xy[pivots].mean(axis=0)
    # rotate `up` onto +y.  Written as "quarter turn minus the current angle" rather than packed
    # into one arctan2 call: the compact form had its sign inverted, which stood the headgroup
    # DOWN, and that is invisible in the expression but obvious the moment it is drawn.
    xy = _rotate(xy, np.pi / 2 - np.arctan2(up[1], up[0]))

    # 2. Hang each tail from its own carbonyl, fanned slightly so that two chains leaving nearby
    # attachments do not draw on top of one another.  A plain chain is laid out afresh as a
    # zigzag (_lay_out_chain) whose double bonds are drawn as tagged; one with a ring in it (a
    # bacterial cardiolipin's cyclopropane) is swung rigidly instead, which keeps the ring.
    #
    # The rigid swing alone was enough while no stereo was drawn, since a stereo-free depiction
    # draws every chain as a straight zigzag.  With cis bonds drawn cis, a polyunsaturated chain
    # curls, its tip no longer marks its direction, and SAPI25's arachidonoyl was drawn across
    # its own glycerol.
    fan = np.deg2rad(fan_degrees)
    order = np.argsort([xy[p][0] for p, _, _ in chains])
    ring_atoms = {i for ring in mol.GetRingInfo().AtomRings() for i in ring}
    for rank, ci in enumerate(order):
        pivot, tip, moving = chains[ci]
        lean = -fan + 2 * fan * (rank / max(len(chains) - 1, 1))
        want = -np.pi / 2 + lean
        if not ring_atoms & set(moving) and _lay_out_chain(mol, xy, pivot, moving, want):
            continue
        have = np.arctan2(*(xy[tip] - xy[pivot])[::-1])
        xy[moving] = _rotate(xy[moving] - xy[pivot], want - have) + xy[pivot]

    # 3. Re-seat each chain's carbonyl oxygen trigonally, bisecting away from the chain and the
    # attachment.  The swing moves the chain and leaves the oxygen where the depiction put it,
    # which can be exactly where the chain now hangs: with stereo-aware layout, PSM's amide
    # oxygen ended up under its carbonyl and the N-acyl chain was drawn straight through it.
    for pivot, _, moving in chains:
        p_atom = mol.GetAtomWithIdx(int(pivot))
        first = moving[0]
        for nb in p_atom.GetNeighbors():
            j = nb.GetIdx()
            bond = mol.GetBondBetweenAtoms(int(pivot), j)
            if nb.GetSymbol() != 'O' or bond.GetBondType() != Chem.BondType.DOUBLE or nb.GetDegree() != 1:
                continue
            others = [n.GetIdx() for n in p_atom.GetNeighbors() if n.GetIdx() not in (j, first)]
            if len(others) != 1:
                continue
            u = lambda k: (xy[k] - xy[pivot]) / np.linalg.norm(xy[k] - xy[pivot])
            d = -(u(first) + u(others[0]))
            if np.linalg.norm(d) < 1e-3:
                d = np.array([-u(first)[1], u(first)[0]])
            xy[j] = xy[pivot] + np.linalg.norm(xy[j] - xy[pivot]) * d / np.linalg.norm(d)

    for i, (x, y) in enumerate(xy):
        conf.SetAtomPosition(i, (float(x), float(y), 0.0))
    _check_drawn_double_bonds(mol, xy)

    for drawer, path in ((rdMolDraw2D.MolDraw2DSVG(width, height), out_svg),
                         (rdMolDraw2D.MolDraw2DCairo(width, height),
                          out_svg[:-4] + '.png' if out_svg.endswith('.svg') else None)):
        if path is None:
            continue
        opts = drawer.drawOptions()
        opts.addStereoAnnotation = False
        opts.explicitMethyl = False
        # addChiralHs=False: RDKit otherwise adds a wedged explicit H at each ring-fusion
        # stereocenter (cholesterol's C8, C9, C14), and the drawings show no C-H at all.  The
        # fusion's configuration is then carried by a wedge on one of its ring bonds.
        # ...and the drawer then prepares the molecule AGAIN, with its default addChiralHs=True,
        # unless told it has been done.  Missing this put the fusion Hs straight back.
        opts.prepareMolsBeforeDrawing = False
        prepared = rdMolDraw2D.PrepareMolForDrawing(mol, addChiralHs=False)
        if any(a.GetSymbol() == 'H' for a in prepared.GetAtoms()):
            raise RuntimeError(f'{pdb}: the drawing would show a hydrogen atom')
        drawer.DrawMolecule(prepared)
        drawer.FinishDrawing()
        txt = drawer.GetDrawingText()
        with open(path, 'wb' if isinstance(txt, bytes) else 'w') as fh:
            fh.write(txt)
    return mol.GetNumAtoms(), len(chains), len(heads)


if __name__ == '__main__':
    n, c, h = draw(sys.argv[1], sys.argv[2])
    print(f'{sys.argv[1]}: {n} heavy atoms, {c} chain(s), {h} head atom(s) -> {sys.argv[2]}')
