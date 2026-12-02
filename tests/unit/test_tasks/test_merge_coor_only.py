"""Two coor-only systems in one merge keep their own coordinates.

``coor_to_pdb`` wrote ``{basename}.pdb``, and a merge's basename is fixed for the whole loop over
its systems, so the second coor-only system's PDB overwrote the first's and both systems were
merged from the second one's coordinates.  catdcd is stubbed: it writes a PDB naming the coor
file it was given, so each output can be traced back to its input.
"""
import os
import shutil
import tempfile
import unittest
from unittest import mock

from pestifer.tasks.merge import MergeTask


class _FakeCatdcd:
    def __init__(self, cmd):
        self.tokens = cmd.split()

    def run(self, *a, **k):
        out = self.tokens[self.tokens.index('-o') + 1]
        coor = self.tokens[self.tokens.index('-namdbin') + 1]
        with open(out, 'w') as f:
            f.write(f'REMARK from {coor}\nATOM      1  CA  ALA A   1   {coor}\n')
        return 0


class _Stop(Exception):
    pass


class TestCoorOnlySystemsKeepTheirOwnCoordinates(unittest.TestCase):

    def setUp(self):
        self.cwd = os.getcwd()
        self.d = tempfile.mkdtemp()
        os.chdir(self.d)
        for f in ('a.psf', 'a.coor', 'b.psf', 'b.coor'):
            open(f, 'w').close()

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.d, ignore_errors=True)

    def test_each_system_gets_its_own_pdb(self):
        t = MergeTask.__new__(MergeTask)
        t.specs = {'systems': [{'psf': 'a.psf', 'coor': 'a.coor'}, {'psf': 'b.psf', 'coor': 'b.coor'}]}
        t.next_basename = lambda *a: setattr(t, 'basename', '00-01-000_merge')
        t.get_current_artifact = lambda key: None
        seen = {}

        def capture(systems, strategy):
            seen['systems'] = systems
            raise _Stop()
        t._resolve_collisions = capture
        with mock.patch('pestifer.tasks.basetask.Command', _FakeCatdcd):
            with self.assertRaises(_Stop):
                t.do()
        pdbs = [s['pdb'] for s in seen['systems']]
        self.assertEqual(len(set(pdbs)), 2, f'both coor-only systems were given the same PDB: {pdbs}')
        for pdb, coor in zip(pdbs, ('a.coor', 'b.coor')):
            with open(pdb) as f:
                self.assertIn(coor, f.read(), f'{pdb} does not hold the coordinates of {coor}')


if __name__ == '__main__':
    unittest.main()
