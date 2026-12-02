"""psfgen's coordinate mods must move the coordinates.

psfgen used to dispatch the non-torsion coord mods through a VMD script whose ``match`` had
one case, ``'rottrans'``, while ``RotTrans`` mods are stored under their YAML header
``'transrot'``; ``align`` and ``transfer_coords`` had no case at all.  All three wrote the
structure back unchanged, with no error.  They now go through the same numpy applier the
``manipulate`` task uses (``CoordModsMixin``).
"""
import os
import shutil
import tempfile
import types
import unittest
from pathlib import Path

import numpy as np

from pestifer.objs.rottrans import RotTrans, RotTransList
from pestifer.tasks.psfgen import PsfgenTask

FIX = Path(__file__).parent / 'fixtures' / 'continuation_inputs'


def _xyz(pdb):
    return np.array([(float(l[30:38]), float(l[38:46]), float(l[46:54]))
                     for l in open(pdb) if l.startswith(('ATOM', 'HETATM'))])


class TestPsfgenTransrotMoves(unittest.TestCase):
    def setUp(self):
        self.cwd = os.getcwd()
        self.d = tempfile.mkdtemp()
        for f in ('my_6pti.psf', 'my_6pti.pdb'):
            shutil.copy(FIX / f, self.d)
        os.chdir(self.d)

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.d, ignore_errors=True)

    def _task(self, coord):
        t = PsfgenTask.__new__(PsfgenTask)
        t.objmanager = {'coord': coord}
        t.result = 0
        state = types.SimpleNamespace(psf=types.SimpleNamespace(name='my_6pti.psf'),
                                      pdb=types.SimpleNamespace(name='my_6pti.pdb'), xsc=None)
        t.get_current_artifact = lambda key: state

        class _UnchangedVMD:
            """What the old VMD route amounted to for these objtypes: the input written back."""
            def __getattr__(self, name):
                return lambda *a, **k: None
            def write_pdb(self, basename, molid):
                shutil.copy('my_6pti.pdb', f'{basename}.pdb')
        t.scripters = {'vmd': _UnchangedVMD()}
        t.registered = []
        t.register = lambda *a, **k: t.registered.append((a, k))
        def next_basename(label=''):
            t.basename = f'out-{label}'
        t.next_basename = next_basename
        return t

    def test_transrot_translates_the_structure(self):
        t = self._task({'transrot': RotTransList([RotTrans(movetype='TRANS', x=10.0, y=-3.0, z=2.5)])})
        t.coormods()
        self.assertEqual(t.result, 0)
        moved = _xyz('out-transrot.pdb') - _xyz('my_6pti.pdb')
        np.testing.assert_allclose(moved, np.tile([10.0, -3.0, 2.5], (len(moved), 1)), atol=2e-3)
        self.assertEqual(len(t.registered), 1, 'the moved structure must become the new state')

    def test_an_unknown_objtype_fails_the_task(self):
        t = self._task({'nonsense': [object()]})
        t.coormods()
        self.assertEqual(t.result, 1)


class TestAFailedCoormodFailsTheTask(unittest.TestCase):
    """coormods() reports failure through self.result; do() must return it, not overwrite it
    with declash()'s result and carry on from the unmodified structure."""

    def test_do_returns_the_coormod_failure(self):
        t = PsfgenTask.__new__(PsfgenTask)
        t.result = 0
        calls = []
        t._validate_patch_names = lambda: None
        t._incoming_state_without_source = lambda: False
        t.ingest_molecules = lambda: None
        t.base_molecule = types.SimpleNamespace(num_images=lambda: 1)
        t._check_ion_aliases = lambda: None
        t._widen_unclosable_gaps = lambda: None
        t.psfgen = lambda: 0
        def coormods():
            t.result = 1
        t.coormods = coormods
        t.track_stereochemistry = lambda baseline=False: calls.append('track')
        t.declash = lambda: calls.append('declash') or 0
        self.assertEqual(t.do(), 1, 'a failed coormod is overwritten by declash and the task succeeds')
        self.assertNotIn('declash', calls)


if __name__ == '__main__':
    unittest.main()
