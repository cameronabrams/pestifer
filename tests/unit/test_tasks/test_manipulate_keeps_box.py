"""manipulate's coordinate mods keep the box.

The state it registered after each mod carried only ``pdb`` and ``psf``; ``StateArtifacts``
sets every field it is not given to None, so the ``xsc`` -- and with it a periodic system's cell
-- was dropped, and the next MD stage ran without one.  psfgen's coormods already carried it.
"""
import os
import shutil
import tempfile
import types
import unittest
from pathlib import Path

from pestifer.objs.rottrans import RotTrans, RotTransList
from pestifer.tasks.manipulate import ManipulateTask

FIX = Path(__file__).parent / 'fixtures' / 'continuation_inputs'


class TestManipulateKeepsTheBox(unittest.TestCase):
    def setUp(self):
        self.cwd = os.getcwd()
        self.d = tempfile.mkdtemp()
        for f in ('my_6pti.psf', 'my_6pti.pdb'):
            shutil.copy(FIX / f, self.d)
        os.chdir(self.d)

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.d, ignore_errors=True)

    def test_the_registered_state_keeps_the_xsc(self):
        t = ManipulateTask.__new__(ManipulateTask)
        t.objmanager = {'coord': {'transrot': RotTransList([RotTrans(movetype='TRANS', x=1.0, y=0.0, z=0.0)])}}
        xsc = types.SimpleNamespace(name='my_6pti.xsc')
        state = types.SimpleNamespace(psf=types.SimpleNamespace(name='my_6pti.psf'),
                                      pdb=types.SimpleNamespace(name='my_6pti.pdb'), xsc=xsc)
        t.get_current_artifact = lambda key: state
        t.registered = []
        t.register = lambda data, **k: t.registered.append(data)
        t.next_basename = lambda label='': setattr(t, 'basename', f'out-{label}')
        self.assertEqual(t.coormods(), 0)
        self.assertEqual(len(t.registered), 1)
        self.assertIs(t.registered[0].get('xsc'), xsc, 'manipulate drops the box from the state')


if __name__ == '__main__':
    unittest.main()
