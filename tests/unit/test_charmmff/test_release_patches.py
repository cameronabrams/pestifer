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


if __name__ == '__main__':
    unittest.main()
