"""
A molecule rebuilt from a PSF/PDB pair (the path every post-psfgen task uses, cleave included)
must register its segments the way the from-residues path does, and a segment created by
cleavage after the assembly is activated must still be built.

The two defects these pin canceled each other.  ``build_from_psf_and_pdb_data`` never filled
``SegmentList.segnames``, so the identity transform's chain map came out empty and
``Transform.includes`` -- which treats an empty map as "everything belongs" -- passed every
segment.  ``AsymmetricUnit.add_segment`` never registered a cleavage daughter either, which
the empty map hid.  Filling the segnames alone makes the map authoritative and drops the
daughters; registering the daughters alone changes nothing.
"""
import os
import tempfile
import unittest
from pathlib import Path

from pestifer.core.config import Config
from pestifer.molecule.molecule import Molecule
from pestifer.objs.cleavagesite import CleavageSite, CleavageSiteList
from pestifer.scripters import PsfgenScripter

INPUTS = Path(__file__).parents[2] / 'inputs'


class TestPsfPathSegments(unittest.TestCase):

    def setUp(self):
        self._cwd = os.getcwd()
        self._tmp = tempfile.TemporaryDirectory()
        os.chdir(self._tmp.name)
        self.addCleanup(self._cleanup)
        for ext in ('psf', 'pdb'):
            os.symlink(INPUTS / f'existing.{ext}', f'existing.{ext}')
        self.mol = Molecule(source={'prebuilt': {'psf': 'existing.psf', 'pdb': 'existing.pdb'}},
                            molid=0).activate_biological_assembly(0)

    def _cleanup(self):
        os.chdir(self._cwd)
        self._tmp.cleanup()

    def test_segnames_are_registered(self):
        segs = self.mol.asymmetric_unit.segments
        self.assertEqual(segs.segnames, ['A', 'B', 'C'])
        self.assertEqual(segs.segtype_of_segname['A'], 'protein')
        T = self.mol.active_biological_assembly.transforms[0]
        self.assertEqual(T.chainIDmap, {'A': 'A', 'B': 'B', 'C': 'C'})
        # removing a segment reads the bookkeeping; with it unfilled this raised ValueError
        segs.remove(segs.get(lambda s: s.segname == 'B'))
        self.assertEqual(segs.segnames, ['A', 'C'])

    def test_cleaved_daughter_is_still_built(self):
        self.mol.cleave_chains(CleavageSiteList([CleavageSite('A:40-41')]))
        segs = self.mol.asymmetric_unit.segments
        daughter = segs.data[-1]
        self.assertNotIn(daughter.segname, ('A', 'B', 'C'))
        self.assertEqual(daughter.residues[0].resid.resid, 41)
        self.assertIn(daughter.segname, segs.segnames)
        self.assertEqual(segs.segtype_of_segname[daughter.segname], 'protein')

        T = self.mol.active_biological_assembly.transforms[0]
        c = Config().configure_new()
        self.addCleanup(c.RM.charmmff_content.clean_local_charmmff_files)
        p: PsfgenScripter = c.get_scripter('psfgen')
        p.newscript('cleave-psf-path')
        written, lines = [], []
        p.write_segment = lambda segment, transform=None: written.append(segment.segname)
        p.addline = lambda line, *a, **k: lines.append(line)
        p.write_segments(segs, T, special=set())
        self.assertEqual(written, ['A', 'B', 'C', daughter.segname])
        # the disulfide that now spans parent and daughter is still patched
        ssbonds = self.mol.objmanager.get('topol', {}).get('ssbonds')
        p.write_ssbonds(ssbonds, T)
        self.assertIn(f'patch DISU A:5 {daughter.segname}:55', lines)
