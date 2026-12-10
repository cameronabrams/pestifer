"""
A segment whose PDB records carry a blank chain ID must not stop a Molecule from being rebuilt
from its PSF/PDB pair.

``ChainIDManager.touch`` used to ``list.remove`` the chain ID from ``Unused`` unconditionally.
A blank is not in the PDB alphabet, so it is in neither ``Used`` nor ``Unused`` and the remove
raised a bare ``ValueError: list.remove(x): x not in list`` -- naming neither the chain ID nor
the segment.  ``terminate`` rebuilds the system this way to write its chain map, caught the
error, and logged only that message.  Reported 2026-12-09 from a build whose prep script wrote
fill waters with column 22 blank; any VMD-merged PDB with a blank chain column does the same.
"""
import os
import tempfile
import unittest
from pathlib import Path

from pestifer.molecule.chainidmanager import ChainIDManager
from pestifer.molecule.molecule import Molecule

INPUTS = Path(__file__).parents[2] / 'inputs'


def _blank_chain_of_segment(src: Path, dst: Path, segname: str) -> int:
    """Copy ``src`` to ``dst`` with column 22 (chainID) blanked on every record of ``segname``."""
    n = 0
    with open(src) as fi, open(dst, 'w') as fo:
        for line in fi:
            if line.startswith(('ATOM', 'HETATM')) and line[72:76].strip() == segname:
                line = line[:21] + ' ' + line[22:]
                n += 1
            fo.write(line)
    return n


class TestTouchAcceptsAnIdOutsideThePool(unittest.TestCase):

    def test_blank_and_empty_are_recorded_as_used(self):
        for cid in (' ', ''):
            m = ChainIDManager()
            n_unused = len(m.Unused)
            m.touch(cid)
            self.assertIn(cid, m.Used)
            self.assertEqual(len(m.Unused), n_unused)   # the assignable pool is untouched

    def test_an_id_in_the_pool_is_still_moved_out_of_it(self):
        m = ChainIDManager()
        m.touch('A')
        self.assertIn('A', m.Used)
        self.assertNotIn('A', m.Unused)

    def test_a_reserved_id_is_moved_out_of_the_reserve(self):
        m = ChainIDManager(transform_reserves={'A': ['E']})
        self.assertIn('E', m.ReservedUnused)
        m.touch('E')
        self.assertIn('E', m.Used)
        self.assertNotIn('E', m.ReservedUnused)


class TestMoleculeFromPsfWithABlankChainSegment(unittest.TestCase):
    """The call path terminate's chain map takes: a prebuilt PSF/PDB pair rebuilt as a Molecule."""

    def setUp(self):
        self._cwd = os.getcwd()
        self._tmp = tempfile.TemporaryDirectory()
        os.chdir(self._tmp.name)
        self.addCleanup(self._cleanup)
        os.symlink(INPUTS / 'existing.psf', 'existing.psf')
        n = _blank_chain_of_segment(INPUTS / 'existing.pdb', Path('existing.pdb'), 'C')
        self.assertGreater(n, 0)   # the fixture really has a segment C to blank

    def _cleanup(self):
        os.chdir(self._cwd)
        self._tmp.cleanup()

    def test_rebuild_and_chainmap(self):
        mol = Molecule(source={'prebuilt': {'psf': 'existing.psf', 'pdb': 'existing.pdb'}},
                       molid=0).activate_biological_assembly(0)
        segs = mol.asymmetric_unit.segments
        blank = [s for s in segs.data if s.segname == 'C']
        self.assertEqual(len(blank), 1)
        self.assertEqual(blank[0].residues[0].chainID.strip(), '')   # the blank reached the segment
        self.assertIn('C', mol.get_chainmaps())


if __name__ == '__main__':
    unittest.main()
