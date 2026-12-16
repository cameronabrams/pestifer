"""Patches in ``charmmff/<release>/patches/`` must reach every reader of a release file.

The patches were applied only in ``copy_charmmfile_local``, the copy psfgen loads.  The mass
table, the residue map, ``find_resis_and_patches`` (provisioning) and ``read_resi`` parsed the
tarball raw, so a patched residue was built one way and described another.

The case that found it is ``RESI UNDPP`` (undecaprenyl pyrophosphate) in
``toppar_all36_carb_glycolipid.str``.  Undecaprenyl is omega, di-trans, octa-cis, but the shipped
residue builds THREE trans units (8, 9 and 10, counted from the pyrophosphate): unit 8's proper IC
``C8A C8B C8C C8D`` reads 0.00 where every cis unit reads 180.00 (the torsion is to the methyl,
CnD, so 180 puts the chain cis).  The same file's dolichyl residues get their di-trans end right.
The 0.00 is not a typo: it implements Kern et al., Biophys J 107:1885 (2014), the paper the file
credits for DOL/UND, whose Fig. 1 legend gives undecaprenyl seven cis units and three trans.
``patches/toppar_all36_carb_glycolipid.patch`` sets it to 180.00.  With the patch reaching psfgen
only, the double-bond check (whose reference comes from ``read_resi``) would have held a correctly
built cis unit 8 toward trans and stopped the build.
"""
import os
import shutil
import subprocess
import tempfile
import unittest

import numpy as np
import pytest

from pestifer.core.resourcemanager import ResourceManager
from pestifer.psfutil.isomers import isomer_reference

GLYCOLIPID = 'toppar_all36_carb_glycolipid.str'
UNIT8_IC = 'IC C8A    C8B   C8C    C8D'
# per isoprene unit, 1..10 (11 is the omega end, two methyls, no E/Z): Z = chain cis
UNDECAPRENYL = 'ZZZZZZZZEE'


def _content():
    return ResourceManager().charmmff_content


def _unit8_torsion(text):
    """Unit 8's IC torsion inside RESI UNDPP (the file has other residues with a C8A C8B ...)."""
    block = text[text.index('RESI UNDPP'):]
    block = block[:block.index('\nRESI ', 1)] if '\nRESI ' in block[1:] else block
    line = next(ln for ln in block.splitlines() if ln.startswith(UNIT8_IC))
    return float(line.split()[7])


class TestTheShippedFileIsWrongAndThePatchFixesIt(unittest.TestCase):
    def test_the_raw_release_builds_unit_8_trans(self):
        # documents the defect; if a CHARMM release fixes it the patch will stop applying anyway
        cc = _content()
        with cc.toppar_fs.open(cc.fs_resolver[GLYCOLIPID]) as f:
            raw = f.read().decode()
        self.assertEqual(_unit8_torsion(raw), 0.0)

    def test_release_file_text_is_patched(self):
        self.assertEqual(_unit8_torsion(_content().release_file_text(GLYCOLIPID)), 180.0)


class TestEveryReaderSeesThePatch(unittest.TestCase):
    """One assertion per reader.  Each read the tarball raw before the fix."""

    def test_read_resi(self):
        resi = _content().read_resi('UNDPP')
        deg = [ic.dihedral.degrees for ic in resi.ICs if list(ic.atoms) == ['C8A', 'C8B', 'C8C', 'C8D']]
        self.assertEqual(deg, [180.0])

    def test_the_double_bond_reference(self):
        ref = isomer_reference(_content(), ['UNDPP'])['UNDPP']
        got = ''.join('Z' if abs(ref[frozenset({f'C{u}B', f'C{u}C'})][4]) > 90 else 'E'
                      for u in range(1, 11))
        self.assertEqual(got, UNDECAPRENYL)

    def test_provisioning(self):
        # find_resis_and_patches, on both patched files: UNDPP's unit 8, and cardiolipin LOACL2,
        # whose second hydrogen on CA12 is defined from the first rather than duplicating its IC
        cc = _content()
        cc.provision(resnames=['UNDPP', 'LOACL2'])
        try:
            deg = [ic.dihedral.degrees for ic in cc.get_resi('UNDPP').ICs
                   if list(ic.atoms) == ['C8A', 'C8B', 'C8C', 'C8D']]
            self.assertEqual(deg, [180.0])
            h12b = [list(ic.atoms) for ic in cc.get_resi('LOACL2').ICs if list(ic.atoms)[-1] == 'H12B']
            self.assertEqual(h12b, [['H12A', 'CA11', 'CA12', 'H12B']])
        finally:
            cc.deprovision()

    def test_the_copy_psfgen_loads(self):
        cc = _content()
        here = os.getcwd()
        d = tempfile.mkdtemp()
        try:
            os.chdir(d)
            fn = cc.copy_charmmfile_local(GLYCOLIPID)
            self.assertEqual(_unit8_torsion(open(fn).read()), 180.0)
        finally:
            os.chdir(here)
            shutil.rmtree(d, ignore_errors=True)


def _dihedral(p0, p1, p2, p3):
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return np.degrees(np.arctan2(np.cross(b1, v) @ w, v @ w))


@pytest.mark.needs_tools
class TestPsfgenBuildsUndecaprenyl(unittest.TestCase):
    """The built coordinates, not the IC text, are what has to come out di-trans, octa-cis."""

    def test_built_undpp_is_di_trans_octa_cis(self):
        vmd = shutil.which('vmd')
        if vmd is None:
            self.skipTest('vmd not on PATH')
        cc = _content()
        here = os.getcwd()
        d = tempfile.mkdtemp()
        try:
            os.chdir(d)
            tops = ['top_all36_cgenff.rtf', 'top_all36_carb.rtf', 'top_all36_lipid.rtf',
                    'top_all36_prot.rtf', GLYCOLIPID]
            for t in tops:
                cc.copy_charmmfile_local(t)

            class _W:
                lines = []

                def addline(self, line):
                    self.lines.append(line)
            w = _W()
            self.assertEqual(cc.read_resi('UNDPP').to_psfgen(w), 0)
            script = ('package require psfgen\npsfcontext mixedcase\n'
                      + ''.join(f'topology {t}\n' for t in tops)
                      + '\n'.join(w.lines) + '\nguesscoord\nwritepdb undpp.pdb\nexit\n')
            subprocess.run([vmd, '-dispdev', 'text'], input=script, text=True,
                           capture_output=True, timeout=300)
            xyz = {}
            for ln in open('undpp.pdb'):
                if ln.startswith('ATOM'):
                    xyz[ln[12:16].strip()] = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
        finally:
            os.chdir(here)
            shutil.rmtree(d, ignore_errors=True)
        # the chain runs CnA-CnB=CnC-CnE (CnD is the methyl): |dihedral| < 90 is cis (Z)
        got = ''.join('Z' if abs(_dihedral(xyz[f'C{u}A'], xyz[f'C{u}B'], xyz[f'C{u}C'], xyz[f'C{u}E'])) < 90
                      else 'E' for u in range(1, 11))
        self.assertEqual(got, UNDECAPRENYL)



CARDIOLIPIN = 'toppar_all36_lipid_cardiolipin.str'
# the odd chain of each mixed-chain residue, which carried the tetralinoleoyl ICs
LINOLENOYL = {f'LN{x}CL{q}': x for x in 'ABCD' for q in '12'}
OLEOYL = {'LOACL1': 'A', 'LOACL2': 'A', 'LOCCL1': 'C', 'LOCCL2': 'C'}


def _resi_lines(text, name):
    block = text[text.index(f'RESI {name} '):]
    end = min(block.find(k, 1) for k in ('\nRESI ', '\nPRES ', '\nEND') if block.find(k, 1) > 0)
    return [ln.split() for ln in block[:end].splitlines() if ln.startswith('IC ')]


class TestMixedChainCardiolipins(unittest.TestCase):
    """
    Each mixed-chain cardiolipin's odd chain kept the tetralinoleoyl residue's ICs while its atom
    types say what it is.  A linolenoyl chain's C15=C16 got linoleoyl's single-bond torsion --
    trans in seven of the eight LN*CL residues, and the double-bond check takes its reference from
    the same ICs, so it held the bond trans.  An oleoyl chain got linoleoyl's C12=C13 on saturated
    carbons, and in LOACL2/LOCCL2 two hydrogens built from one IC, at the same point.
    """

    def test_the_raw_release_builds_linolenoyl_c15_c16_trans(self):
        # documents the defect, against the tarball text
        cc = _content()
        with cc.toppar_fs.open(cc.fs_resolver[CARDIOLIPIN]) as f:
            raw = f.read().decode()
        trans = [n for n, x in LINOLENOYL.items()
                 if any(ic[1:5] == [f'C{x}14', f'C{x}15', f'C{x}16', f'C{x}17'] and abs(float(ic[7])) > 90
                        for ic in _resi_lines(raw, n))]
        self.assertEqual(len(trans), 7, trans)

    def test_the_double_bond_reference_is_cis(self):
        ref = isomer_reference(_content(), list(LINOLENOYL) + list(OLEOYL))
        for name, x in LINOLENOYL.items():
            for a, b in ((9, 10), (12, 13), (15, 16)):
                n1, n2, n3, n4, deg = ref[name][frozenset({f'C{x}{a}', f'C{x}{b}'})]
                self.assertEqual((n1, n4), (f'C{x}{a - 1}', f'C{x}{b + 1}'), name)
                self.assertLess(abs(deg), 90, f'{name} C{x}{a}=C{x}{b} reference is trans')

    def test_no_two_hydrogens_from_one_ic(self):
        text = _content().release_file_text(CARDIOLIPIN)
        for name in OLEOYL:
            seen = {}
            for ic in _resi_lines(text, name):
                if ic[3].startswith('*'):
                    key = (ic[1], ic[2], ic[3], tuple(ic[5:10]))
                    self.assertNotIn(key, seen, f'{name}: {seen.get(key)} and {ic[4]} built from one IC')
                    seen[key] = ic[4]

    def test_oleoyl_c12_c13_is_built_single(self):
        text = _content().release_file_text(CARDIOLIPIN)
        for name, x in OLEOYL.items():
            ic = next(ic for ic in _resi_lines(text, name)
                      if ic[1:5] == [f'C{x}11', f'C{x}12', f'C{x}13', f'C{x}14'])
            self.assertAlmostEqual(float(ic[9]), 1.53, places=2)     # C13-C14
            self.assertGreater(abs(float(ic[7])), 30, f'{name}: eclipsed sp3 torsion')


class TestShippedCardiolipinConformersAreCis(unittest.TestCase):
    """The membrane builder places lipids from the prebuilt conformers in ``pdbrepository/``, not
    from the ICs, so the conformers need their own check: every shipped conformer of seven of the
    eight LN*CL residues had C15=C16 trans until they were regenerated from the corrected ICs."""

    def test_linolenoyl_c15_c16(self):
        import tarfile
        from pathlib import Path
        import pestifer
        tgz = Path(pestifer.__file__).parent / 'resources/charmmff/feb26/pdbrepository/lipid.tgz'
        trans = []
        with tarfile.open(tgz) as tar:
            for m in tar.getmembers():
                parts = m.name.split('/')
                if len(parts) != 3 or parts[1] not in LINOLENOYL or not m.name.endswith('.pdb') \
                        or m.name.endswith('-init.pdb'):
                    continue
                x = LINOLENOYL[parts[1]]
                xyz = {}
                for ln in tar.extractfile(m).read().decode().splitlines():
                    if ln.startswith(('ATOM', 'HETATM')):
                        xyz[ln[12:16].strip()] = np.array([float(ln[30:38]), float(ln[38:46]), float(ln[46:54])])
                d = _dihedral(*(xyz[f'C{x}{n}'] for n in (14, 15, 16, 17)))
                if abs(d) >= 90:
                    trans.append(parts[2])
        self.assertEqual(trans, [])


@pytest.mark.needs_tools
class TestPsfgenBuildsEveryCardiolipin(unittest.TestCase):
    """All 22 residues built from their ICs: every C=C cis, and no two atoms that are not bonded
    to each other closer than 1.3 A (the shipped LOACL2/LOCCL2 had hydrogens at 0.00 A; the
    tetra-acyl residues' closest such pair is 1.62 A)."""

    def test_built_cardiolipins(self):
        vmd = shutil.which('vmd')
        if vmd is None:
            self.skipTest('vmd not on PATH')
        cc = _content()
        text = cc.release_file_text(CARDIOLIPIN)
        names = [ln.split()[1] for ln in text.splitlines() if ln.startswith('RESI ')]
        self.assertEqual(len(names), 22)
        here = os.getcwd()
        d = tempfile.mkdtemp()
        try:
            os.chdir(d)
            tops = ['top_all36_cgenff.rtf', 'top_all36_lipid.rtf', CARDIOLIPIN]   # PMCL needs CGenFF types
            for t in tops:
                cc.copy_charmmfile_local(t)
            segs = []
            for k, name in enumerate(names):
                class _W:
                    lines = []

                    def addline(self, line):
                        self.lines.append(line)
                w = _W()
                w.lines = []
                self.assertEqual(cc.read_resi(name).to_psfgen(w), 0)
                # to_psfgen always names its segment A; give each residue its own
                seg = f'S{k:02d}'
                segs.append('\n'.join(ln.replace('segment A {', f'segment {seg} {{')
                                         .replace('psfset coord A 1 ', f'psfset coord {seg} 1 ')
                                       for ln in w.lines))
            script = ('package require psfgen\npsfcontext mixedcase\n'
                      + ''.join(f'topology {t}\n' for t in tops) + '\n'.join(segs)
                      + '\nguesscoord\nwritepsf cl.psf\nwritepdb cl.pdb\nexit\n')
            subprocess.run([vmd, '-dispdev', 'text'], input=script, text=True,
                           capture_output=True, timeout=600)
            psf = open('cl.psf').read().split('\n')
            pdb = [ln for ln in open('cl.pdb') if ln.startswith('ATOM')]
        finally:
            os.chdir(here)
            shutil.rmtree(d, ignore_errors=True)
        i = next(k for k, ln in enumerate(psf) if '!NATOM' in ln)
        nat = int(psf[i].split()[0])
        atoms = [ln.split() for ln in psf[i + 1:i + 1 + nat]]   # serial seg resid resname name type
        xyz = np.array([[float(ln[30:38]), float(ln[38:46]), float(ln[46:54])] for ln in pdb])
        self.assertEqual(len(xyz), nat)
        j = next(k for k, ln in enumerate(psf) if '!NBOND' in ln)
        v = []
        for ln in psf[j + 1:]:
            if '!' in ln:
                break
            v += [int(t) - 1 for t in ln.split()]
        bonded = {(min(a, b), max(a, b)) for a, b in zip(v[::2], v[1::2])}
        nbr = {}
        for a, b in bonded:
            nbr.setdefault(a, set()).add(b)
            nbr.setdefault(b, set()).add(a)
        by_seg = {}
        for k, a in enumerate(atoms):
            by_seg.setdefault(a[1], []).append(k)
        self.assertEqual(len(by_seg), 22)
        for seg, idx in by_seg.items():
            name = atoms[idx[0]][3]
            for a in idx:                       # every CEL1=CEL1, through its chain carbons
                for b in nbr[a]:
                    if a < b and atoms[a][5] == atoms[b][5] == 'CEL1':
                        sa = next(x for x in nbr[a] if x != b and atoms[x][5].startswith('C'))
                        sb = next(x for x in nbr[b] if x != a and atoms[x][5].startswith('C'))
                        self.assertLess(abs(_dihedral(xyz[sa], xyz[a], xyz[b], xyz[sb])), 90,
                                        f'{name} {atoms[a][4]}={atoms[b][4]} built trans')
            P = xyz[idx]
            D = np.linalg.norm(P[:, None] - P[None], axis=2)
            for p in range(len(idx)):
                D[p, p] = 9
                for q in nbr.get(idx[p], ()):
                    if q in idx:
                        D[p, idx.index(q)] = 9
            self.assertGreater(D.min(), 1.3, f'{name}: two atoms {D.min():.2f} A apart')

if __name__ == '__main__':
    unittest.main()
