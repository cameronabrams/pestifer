"""``ligate.connect.cleanup`` reaches the psfgen run that heals the loops.

The key was declared and documented, and ``connect()`` logged its specs as "(unused)": nothing
read it, so ``cleanup: false`` could not keep psfgen's temporary files for debugging.
"""
import types
import unittest
from unittest import mock

from pestifer.tasks.ligate import LigateTask


def _task():
    t = LigateTask.__new__(LigateTask)
    t.write_connect_patches = lambda: None
    t.next_basename = lambda *a: setattr(t, 'basename', 'heal')
    t.pg = mock.Mock()
    t.pg.runscript.return_value = 1        # stop before the post-run file handling
    t.get_scripter = lambda name: t.pg
    cc = mock.Mock()
    t.resource_manager = types.SimpleNamespace(charmmff_content=cc)
    t.get_current_artifact_data = lambda key: []
    t.get_current_artifact_path = lambda key: types.SimpleNamespace(name='patches.inp')
    state = types.SimpleNamespace(psf=types.SimpleNamespace(name='a.psf'),
                                  pdb=types.SimpleNamespace(name='a.pdb'))
    t.get_current_artifact = lambda key: state
    t.register = lambda *a, **k: None
    return t


class TestConnectCleanup(unittest.TestCase):

    def _keep(self, connect_specs):
        t = _task()
        t.connect(connect_specs)
        return t.pg.runscript.call_args.kwargs.get('keep_tempfiles', False)

    def test_cleanup_false_keeps_the_temporary_files(self):
        self.assertTrue(self._keep({'cleanup': False}), 'connect.cleanup: false is ignored')

    def test_cleanup_defaults_to_removing_them(self):
        self.assertFalse(self._keep({}))
        self.assertFalse(self._keep({'cleanup': True}))


class TestSteerWithoutASteerBlock(unittest.TestCase):
    """`method: steer` with an empty `steer:` logged "this is a bug; bypassing" at DEBUG and
    returned success with every loop still open."""

    def test_it_is_an_error(self):
        from pestifer.core.errors import PestiferBuildError
        t = LigateTask.__new__(LigateTask)
        t.specs = {'method': 'steer', 'steer': {}}
        mol = types.SimpleNamespace(has_protein_loops=True, loops_closed_by=None)
        t.get_current_artifact_data = lambda key: mol
        t.write_gaps = lambda: None
        with self.assertRaises(PestiferBuildError):
            t.do()


if __name__ == '__main__':
    unittest.main()
