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
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D

MIN_CHAIN_CARBONS = 6
SUGAR_RING_SIZE = 5
_IDX = 'pdb_row'

# CHARMM names acyl carbons two different ways and both must be read:
#   C21/C318/CA16  -- glycerophospholipids and cardiolipins: chain tag, then position
#   C10S/C16F      -- sphingolipids: position, THEN chain tag (S = sphingoid base, F = N-acyl)
# A single pattern catches only the first, which is why sphingomyelin and the ceramides came back
# as "no acyl chains found".
# A cardiolipin backbone layout, in bond lengths, keyed by CHARMM atom name: TOCL1's, as
# _hang_parallel left it.  Offered to draw() as one more starting layout, the way cd4mcs depicts
# every compound by matching a core template: TYCL1/TYCL2 share this backbone and every name in
# it, but none of the 20 depictions RDKit gave them left room for four parallel tails.
CARDIOLIPIN_TEMPLATE = {
    'C1': (0.845, 3.074), 'C11': (3.845, 1.343), 'C12': (4.345, 0.477), 'C13': (5.345, 0.477),
    'C2': (0.345, 3.94), 'C3': (-0.655, 3.94), 'C31': (-3.655, 5.672), 'C32': (-4.655, 5.672),
    'C33': (-5.155, 4.806), 'CA1': (2.845, -0.389), 'CB1': (5.345, -1.255), 'CC1': (-6.155, 6.538),
    'CD1': (-4.155, 3.074), 'O12': (3.845, -0.389), 'O13': (5.845, -0.389), 'O32': (-5.155, 6.538),
    'O33': (-4.655, 3.94), 'OA1': (2.345, 0.477), 'OB1': (4.345, -1.255), 'OC1': (-6.655, 7.404),
    'OD1': (-3.155, 3.074), 'OG12': (0.845, 4.806), 'OP11': (1.845, 3.074), 'OP12': (2.845, 1.343),
    'OP13': (1.479, 1.709), 'OP14': (3.211, 2.709), 'OP31': (-1.155, 4.806), 'OP32': (-3.155, 4.806),
    'OP33': (-2.155, 3.806), 'OP34': (-2.155, 5.806), 'P1': (2.345, 2.208), 'P3': (-2.155, 4.806),
}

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


def _trigonal_headings(mol, xy, pivot, first):
    """The two directions (radians) 120 degrees from the bond joining the carbonyl carbon ``pivot``
    to its ester O or amide N, i.e. where ``first`` (the chain's first carbon) sits if the
    carbonyl is drawn trigonal.  Empty if that anchor is not unique."""
    anchors = [nb.GetIdx() for nb in mol.GetAtomWithIdx(int(pivot)).GetNeighbors()
               if nb.GetIdx() != int(first) and not (nb.GetSymbol() == 'O' and nb.GetDegree() == 1)]
    if len(anchors) != 1:
        return []
    d = xy[anchors[0]] - xy[int(pivot)]
    a0 = np.arctan2(d[1], d[0])
    return [a0 + 2 * np.pi / 3, a0 - 2 * np.pi / 3]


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
    # The first bond leaves the carbonyl carbon 120 degrees from its bond to the ester O (or amide
    # N), on whichever side is nearer the axis, so the carbonyl is drawn trigonal.  It used to
    # leave at a fixed 30 degrees off the axis wherever that O sat, which drew POPC's sn-2 O-C-C
    # at 51 degrees and its sn-1 at 153; step 3 of draw() then bisected the C=O into the gap left
    # over, at 155 or 103.  Fall back to the old rule only if both 120-degree headings point 90
    # degrees or more off the axis, i.e. not downward at all; short of that the zigzag's first
    # bends turn it back to the axis (TSPC's sn-2 needs about 60).
    heading = axis + turn / 2
    cands = _trigonal_headings(mol, xy, path[0], path[1])
    if cands:
        best = min(cands, key=dev)
        if dev(best) < np.pi / 2:
            heading = best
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


def _tail_path(mol, pivot, moving):
    """(path, extras): the longest simple route from ``pivot`` out through the tail, and the tail
    atoms off it -- a methyl branch, or a cyclopropane's third carbon.  None if an off-path atom
    is anything _zigzag_tail cannot place (a branch longer than one atom)."""
    moving = [int(i) for i in moving]
    inside = set(moving) | {int(pivot)}
    # farthest tail atom from the pivot by bond count; its shortest route is the main path
    dist = {int(pivot): 0}
    prev = {}
    frontier = [int(pivot)]
    while frontier:
        nxt = []
        for a in frontier:
            for nb in mol.GetAtomWithIdx(a).GetNeighbors():
                j = nb.GetIdx()
                if j in inside and j not in dist:
                    dist[j] = dist[a] + 1
                    prev[j] = a
                    nxt.append(j)
        frontier = nxt
    tip = max(moving, key=lambda i: dist.get(i, -1))
    if tip not in dist:
        return None
    path = [tip]
    while path[-1] != int(pivot):
        path.append(prev[path[-1]])
    path.reverse()
    on = set(path)
    extras = [i for i in moving if i not in on]
    for i in extras:
        nbs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(i).GetNeighbors() if nb.GetIdx() in inside]
        if any(j not in on for j in nbs) or not 1 <= len(nbs) <= 2:
            return None
    return path, extras


def _zigzag_tail(mol, xy, path, extras, heading, length):
    """Lay ``path`` (pivot first) as a 120-degree zigzag whose first bond points along ``heading``
    and whose mean direction is straight down, then hang each extra atom off it: a one-atom
    branch on the outside of its bend, a cyclopropane apex on the outside of its ring bond.
    Double bonds are drawn as tagged, exactly as in _lay_out_chain.  Returns the new coordinates
    of every atom placed, as a dict, without touching ``xy``."""
    turn = np.deg2rad(60.0)
    axis = -np.pi / 2
    dev = lambda a: abs((a - axis + np.pi) % (2 * np.pi) - np.pi)
    n = len(path)
    stereo = {}
    for k in range(1, n - 2):
        st = mol.GetBondBetweenAtoms(path[k], path[k + 1]).GetStereo()
        if st in (Chem.BondStereo.STEREOCIS, Chem.BondStereo.STEREOZ):
            stereo[k] = 'cis'
        elif st in (Chem.BondStereo.STEREOTRANS, Chem.BondStereo.STEREOE):
            stereo[k] = 'trans'
    out = {path[0]: xy[path[0]].copy()}
    out[path[1]] = out[path[0]] + length * np.array([np.cos(heading), np.sin(heading)])
    bends = {}
    for k in range(1, n - 1):
        if k not in bends:
            if k in stereo:
                pick = min((+1, -1), key=lambda sg: dev(heading + sg * turn
                                                         + (sg if stereo[k] == 'cis' else -sg) * turn))
                bends[k] = pick
                bends[k + 1] = pick if stereo[k] == 'cis' else -pick
            else:
                bends[k] = min((+1, -1), key=lambda sg: dev(heading + sg * turn))
        heading += bends[k] * turn
        out[path[k + 1]] = out[path[k]] + length * np.array([np.cos(heading), np.sin(heading)])
    pos = {a: k for k, a in enumerate(path)}
    for e in extras:
        on = sorted(pos[nb.GetIdx()] for nb in mol.GetAtomWithIdx(e).GetNeighbors() if nb.GetIdx() in pos)
        if len(on) == 1:
            k = on[0]
            if k == 0 or k == n - 1:
                return None
            u = lambda j: (out[path[j]] - out[path[k]]) / length
            d = -(u(k - 1) + u(k + 1))
            out[e] = out[path[k]] + length * d / np.linalg.norm(d)
        else:
            k, k2 = on
            if k2 != k + 1:
                return None
            a, b = out[path[k]], out[path[k2]]
            mid = (a + b) / 2
            normal = np.array([-(b - a)[1], (b - a)[0]]) / length
            # outside: away from the path's neighbours of the ring bond
            near = [out[path[j]] for j in (k - 1, k2 + 1) if 0 <= j < n]
            if near and np.dot(np.mean(near, axis=0) - mid, normal) > 0:
                normal = -normal
            out[e] = mid + normal * length * np.sqrt(3) / 2
    return out


def _hang_parallel(mol, xy, chains):
    """Hang every tail straight down and parallel, keeping every drawn angle at 120 degrees.

    A 120-degree zigzag whose mean direction is vertical has bonds at 240 and 300 degrees, so
    the carbonyl carbon (the pivot) it hangs from must see its anchor -- the ester O or amide N
    -- at 0, 60, 120 or 180 degrees: beside or above it, never below.  An anchor bonded to only
    two heavy atoms leaves the pivot free to sit in any of four places around it, so for every
    chain those four are tried, together, and the combination kept is the one with the ester or
    amide angle nearest 120 degrees and no tail drawn into another atom.  A pivot whose anchor
    is pinned (a sphingoid C3S, hanging off the backbone C2S) keeps its place.

    The whole molecule is first turned (by at most 30 degrees) so RDKit's own 120-degree lattice
    runs through the vertical, which is what lets the backbone's angles stay exact too.

    Returns False, leaving ``xy`` untouched, if no combination works; the caller then falls
    back to aiming each tail separately.
    """
    import itertools
    plans = []
    for pivot, _, moving in chains:
        tp = _tail_path(mol, pivot, moving)
        if tp is None:
            return False
        path, extras = tp
        p_atom = mol.GetAtomWithIdx(int(pivot))
        first = path[1]
        terminal = [nb.GetIdx() for nb in p_atom.GetNeighbors()
                    if nb.GetIdx() != first and nb.GetSymbol() != 'C' and nb.GetDegree() == 1]
        anchors = [nb.GetIdx() for nb in p_atom.GetNeighbors()
                   if nb.GetIdx() != first and nb.GetIdx() not in terminal]
        if len(anchors) != 1 or len(terminal) > 1:
            return False
        a = anchors[0]
        a_atom = mol.GetAtomWithIdx(a)
        others = [nb.GetIdx() for nb in a_atom.GetNeighbors() if nb.GetIdx() != int(pivot)]
        free = len(others) == 1 and not a_atom.IsInRing()
        plans.append(dict(pivot=int(pivot), path=path, extras=extras, anchor=a,
                          g=others[0] if free else None, terminal=terminal))
    length = float(np.median([np.linalg.norm(xy[b.GetBeginAtomIdx()] - xy[b.GetEndAtomIdx()])
                              for b in mol.GetBonds()]))
    ang = lambda v: np.arctan2(v[1], v[0])
    # reference directions that should land on the 60-degree lattice
    refs = [ang(xy[p['g']] - xy[p['anchor']]) if p['g'] is not None
            else ang(xy[p['anchor']] - xy[p['pivot']]) for p in plans]
    sixty = np.pi / 3
    best_theta, best_n = 0.0, -1
    for r in refs:
        theta = (-r) % sixty
        if theta > sixty / 2:
            theta -= sixty
        n_al = sum(abs(((q + theta + sixty / 2) % sixty) - sixty / 2) < 1e-2 for q in refs)
        if n_al > best_n or (n_al == best_n and abs(theta) < abs(best_theta)):
            best_theta, best_n = theta, n_al
    n_atoms = mol.GetNumAtoms()
    adjacent = np.eye(n_atoms, dtype=bool)
    for bd in mol.GetBonds():
        i, j = bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()
        adjacent[i, j] = adjacent[j, i] = True
    bond_list = np.array([(bd.GetBeginAtomIdx(), bd.GetEndAtomIdx()) for bd in mol.GetBonds()])
    down = lambda h: abs(((h + np.pi / 2 + np.pi) % (2 * np.pi)) - np.pi) < np.deg2rad(31)
    level = lambda h: abs(np.sin(h)) < 1e-3
    SIDEWAYS = 15.0          # cost of starting a tail with a horizontal bond, in degrees of strain

    def crossings(trial, placed):
        """True if any bond touching a placed atom crosses any bond sharing no atom with it."""
        mine = np.array([k for k, (i, j) in enumerate(bond_list) if i in placed or j in placed])
        if len(mine) == 0:
            return False
        P1, P2 = trial[bond_list[mine, 0]], trial[bond_list[mine, 1]]
        Q1, Q2 = trial[bond_list[:, 0]], trial[bond_list[:, 1]]
        cross = lambda o, a, b: ((a[..., 0] - o[..., 0]) * (b[..., 1] - o[..., 1])
                                 - (a[..., 1] - o[..., 1]) * (b[..., 0] - o[..., 0]))
        p1, p2 = P1[:, None, :], P2[:, None, :]
        q1, q2 = Q1[None, :, :], Q2[None, :, :]
        d1, d2 = cross(q1, q2, p1), cross(q1, q2, p2)
        d3, d4 = cross(p1, p2, q1), cross(p1, p2, q2)
        hit = (d1 * d2 < -1e-9) & (d3 * d4 < -1e-9)
        shared = ((bond_list[mine, 0][:, None] == bond_list[None, :, 0])
                  | (bond_list[mine, 0][:, None] == bond_list[None, :, 1])
                  | (bond_list[mine, 1][:, None] == bond_list[None, :, 0])
                  | (bond_list[mine, 1][:, None] == bond_list[None, :, 1]))
        return bool((hit & ~shared).any())

    def search(theta):
        base = _rotate(xy, theta)
        options = []
        for p in plans:
            opts = []
            if p['g'] is not None:
                A = base[p['anchor']]
                gdir = base[p['g']] - A
                pivots = []
                for k in range(6):                 # anchor direction seen from the pivot
                    a0 = k * sixty
                    piv = A - length * np.array([np.cos(a0), np.sin(a0)])
                    v = piv - A
                    cosang = np.dot(v, gdir) / (np.linalg.norm(v) * np.linalg.norm(gdir))
                    angle = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
                    if angle >= 95:
                        pivots.append((abs(angle - 120), a0, piv))
            else:
                pivots = [(0.0, ang(base[p['anchor']] - base[p['pivot']]), base[p['pivot']].copy())]
            for strain, a0, piv in pivots:
                for h in (a0 + 2 * sixty, a0 - 2 * sixty):
                    if down(h):
                        opts.append((strain, a0, piv, h))
                    elif level(h):
                        opts.append((strain + SIDEWAYS, a0, piv, h))
            if not opts:
                return None
            options.append(sorted(opts, key=lambda o: o[0]))
        best = None
        combos = sorted(itertools.product(*options), key=lambda c: sum(o[0] for o in c))
        for combo in combos:
            cost = sum(o[0] for o in combo)
            if best is not None and cost >= best[0]:
                break                              # sorted: nothing later can win
            trial = base.copy()
            placed = set()
            ok = True
            for p, (strain, a0, piv, h) in zip(plans, combo):
                trial[p['pivot']] = piv
                laid = _zigzag_tail(mol, trial, p['path'], p['extras'], h, length)
                if laid is None:
                    ok = False
                    break
                for i, q in laid.items():
                    trial[i] = q
                # terminal hetero atom (=O, OH) in the remaining trigonal slot
                for t in p['terminal']:
                    d = -(np.array([np.cos(a0), np.sin(a0)]) + np.array([np.cos(h), np.sin(h)]))
                    trial[t] = piv + length * d / np.linalg.norm(d)
                placed |= set(laid) | set(p['terminal'])
            if not ok:
                continue
            # nothing a tail placed may sit on anything it is not bonded to, or cross a bond
            idx = np.array(sorted(placed))
            dist = np.linalg.norm(trial[idx][:, None, :] - trial[None, :, :], axis=2)
            if (dist[~adjacent[idx]] < 0.8 * length).any() or crossings(trial, placed):
                continue
            # prefer tails at least 1.3 bond lengths apart, then a compact drawing
            tails = [np.array(p['path'][1:] + p['extras']) for p in plans]
            for ti in range(len(tails)):
                for tj in range(ti + 1, len(tails)):
                    gap = np.linalg.norm(trial[tails[ti]][:, None] - trial[tails[tj]][None], axis=2).min()
                    cost += 20.0 * max(0.0, 1.3 - gap / length)
            xs = [np.mean([trial[i][0] for i in p['path']]) for p in plans]
            cost += 0.01 * (max(xs) - min(xs)) / length
            if best is None or cost < best[0]:
                best = (cost, trial)
        return best

    # The lattice-aligned turn nearest upright first; a further sixty degrees either way keeps
    # the lattice and is tried only if that fails -- a cardiolipin's second glycerol can sit
    # where a straight-down tail from the first would run through it.
    best = None
    for extra, penalty in ((0.0, 0.0), (sixty, 5.0), (-sixty, 5.0)):
        r = search(best_theta + extra)
        if r is not None and (best is None or r[0] + penalty < best[0]):
            best = (r[0] + penalty, r[1])
        if best is not None and extra == 0.0:
            break
    if best is None:
        return False
    xy[:] = best[1]
    return True


# The depiction style is cd4mcs's: RDKit's ACS 1996 mode on a canvas sized to the molecule, so
# every drawing in the gallery has the same bond length and the same font size whatever the
# lipid's size, black, in FreeSans.  cd4mcs scales ACS mode by 2.5; a lipid has 50-130 heavy
# atoms against a drug's 20-40, so the gallery uses 1.5 to keep the widest one on a page.
ACS_SCALE = 1.5
_FREESANS = os.path.join(os.path.dirname(Chem.__file__), 'Draw', 'FreeSans.ttf')


def _render(mol, pdb, out_svg):
    """Write ``out_svg`` (and a PNG preview beside it) from ``mol``'s current 2D coordinates."""
    # addChiralHs=False: RDKit otherwise adds a wedged explicit H at each ring-fusion
    # stereocenter (cholesterol's C8, C9, C14), and the drawings show no C-H at all.  The
    # fusion's configuration is then carried by a wedge on one of its ring bonds.
    # ...and the drawer then prepares the molecule AGAIN, with its default addChiralHs=True,
    # unless told it has been done.  Missing this put the fusion Hs straight back.
    prepared = rdMolDraw2D.PrepareMolForDrawing(mol, addChiralHs=False)
    if any(a.GetSymbol() == 'H' for a in prepared.GetAtoms()):
        raise RuntimeError(f'{pdb}: the drawing would show a hydrogen atom')
    png = out_svg[:-4] + '.png' if out_svg.endswith('.svg') else None
    for drawer, path in ((rdMolDraw2D.MolDraw2DSVG(-1, -1), out_svg),
                         (rdMolDraw2D.MolDraw2DCairo(-1, -1), png)):
        if path is None:
            continue
        opts = drawer.drawOptions()
        rdMolDraw2D.SetACS1996Mode(opts, Draw.MeanBondLength(prepared))
        opts.fixedBondLength *= ACS_SCALE
        opts.bondLineWidth *= ACS_SCALE
        opts.scalingFactor *= ACS_SCALE
        opts.fixedFontSize = int(round(opts.fixedFontSize * ACS_SCALE))
        if os.path.isfile(_FREESANS):
            opts.fontFile = _FREESANS
        # Set after ACS mode, which resets them.
        opts.addStereoAnnotation = False
        opts.explicitMethyl = False
        opts.prepareMolsBeforeDrawing = False
        drawer.DrawMolecule(prepared)
        drawer.FinishDrawing()
        txt = drawer.GetDrawingText()
        with open(path, 'wb' if isinstance(txt, bytes) else 'w') as fh:
            fh.write(txt)


def _draw_plain(mol, pdb, out_svg):
    """A molecule with no tail to hang (CHM1, the charged cholesterol headgroup analog): RDKit's
    own CoordGen depiction, unrotated, in the same style as the rest."""
    was = rdDepictor.GetPreferCoordGen()
    rdDepictor.SetPreferCoordGen(True)
    try:
        rdDepictor.Compute2DCoords(mol)
    finally:
        rdDepictor.SetPreferCoordGen(was)
    _check_drawn_double_bonds(mol, mol.GetConformer().GetPositions()[:, :2])
    _render(mol, pdb, out_svg)


def draw(pdb, out_svg, fan_degrees=12.0, charge=None):
    mol, names_by_index = _read_molecule(pdb, charge)
    runs, heads = acyl_chains(mol, names_by_index), head_indices(mol)
    chains = []
    for ordered in runs:
        pivot, moving = _aliphatic_suffix(mol, ordered)
        if moving:
            chains.append((pivot, moving[-1], moving))
    if not chains or not heads:
        _draw_plain(mol, pdb, out_svg)
        return mol.GetNumAtoms(), len(chains), len(heads)

    def start(coordgen, mirror, seed=0, template=None):
        """A fresh 2D depiction, stood up (step 1).  ``coordgen`` picks RDKit's CoordGen engine
        over its default one; ``mirror`` reflects it, which keeps every angle and every
        double-bond geometry, and the stereo wedges are recomputed from the 3D configuration at
        drawing time.  A nonzero ``seed`` (default engine only) samples layouts that permute the
        substituents of four-coordinate atoms -- the phosphates, which decide where a
        cardiolipin's two glycerols land."""
        was = rdDepictor.GetPreferCoordGen()
        rdDepictor.SetPreferCoordGen(coordgen)
        try:
            if template:
                from rdkit.Geometry import Point2D
                by_name = {nm: i for i, nm in names_by_index.items()}
                rdDepictor.Compute2DCoords(mol, coordMap={by_name[nm]: Point2D(1.5 * x, 1.5 * y)
                                                          for nm, (x, y) in template.items()})
            elif seed:
                rdDepictor.Compute2DCoords(mol, nSample=10, sampleSeed=seed, permuteDeg4Nodes=True)
            else:
                rdDepictor.Compute2DCoords(mol)
        finally:
            rdDepictor.SetPreferCoordGen(was)
        conf = mol.GetConformer()
        xy = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y]
                       for i in range(mol.GetNumAtoms())])
        if mirror:
            xy[:, 0] *= -1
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
        return xy

    # Where a tail hung straight down from one glycerol runs through the other half of the
    # molecule depends on the backbone's layout, which the two engines draw differently: CoordGen
    # lays out 230 of the 263 hangable drawings cleanly and the default engine none of the
    # cardiolipins, so CoordGen goes first.  Each is also tried mirrored.
    parallel = False
    layouts = [(True, False, 0, None), (True, True, 0, None), (False, False, 0, None),
               (False, True, 0, None)]
    layouts += [(False, m, seed, None) for seed in range(1, 9) for m in (False, True)]
    if set(CARDIOLIPIN_TEMPLATE) <= set(names_by_index.values()):
        layouts.append((False, False, 0, CARDIOLIPIN_TEMPLATE))
    for coordgen, mirror, seed, template in layouts:
        xy = start(coordgen, mirror, seed, template)
        if _hang_parallel(mol, xy, chains):
            parallel = True
            break
    else:
        xy = start(False, False)
    conf = mol.GetConformer()

    # 2. Hang the tails straight down and parallel (_hang_parallel).  Only if that finds no
    # clash-free layout, aim each tail on its own, fanned -- the old drawing.
    if not parallel:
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
            # A rigid swing aims the tip, and so leaves the first bond wherever the depiction's chain
            # shape puts it -- TSPC's sn-2 O-C-C came out at 28 degrees.  Prefer a rotation that puts
            # the first bond trigonal, choosing the side that leaves the tip nearer straight down;
            # aim the tip only if neither does within 45 degrees.
            have = np.arctan2(*(xy[tip] - xy[pivot])[::-1])
            first_now = np.arctan2(*(xy[moving[0]] - xy[pivot])[::-1])
            off = lambda a: abs((a - want + np.pi) % (2 * np.pi) - np.pi)
            rot = want - have
            rots = [h - first_now for h in _trigonal_headings(mol, xy, pivot, moving[0])]
            if rots:
                r = min(rots, key=lambda r: off(have + r))
                if off(have + r) <= np.deg2rad(45):
                    rot = r
            xy[moving] = _rotate(xy[moving] - xy[pivot], rot) + xy[pivot]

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

    _render(mol, pdb, out_svg)
    return mol.GetNumAtoms(), len(chains), len(heads)


if __name__ == '__main__':
    n, c, h = draw(sys.argv[1], sys.argv[2])
    print(f'{sys.argv[1]}: {n} heavy atoms, {c} chain(s), {h} head atom(s) -> {sys.argv[2]}')
