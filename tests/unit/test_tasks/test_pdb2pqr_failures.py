"""A failing stage of the pdb2pqr task fails the task.

``psfgen()`` and ``Command.run`` both report failure by return code, not by raising; the task used
to discard both and return the VMD prep script's result, so a failed pdb2pqr run or a failed
psfgen rebuild registered a state that did not exist.  No pdb2pqr executable is needed here.
"""
import types
import unittest
from unittest import mock

import pandas as pd

from pestifer.tasks.pdb2pqr import PDB2PQRTask


def _task(psfgen_result=0, pdb2pqr_result=0):
    t = PDB2PQRTask.__new__(PDB2PQRTask)
    t.specs = {}
    t.calls = []
    t.next_basename = lambda *a: setattr(t, 'basename', 'x')
    t.get_current_artifact_data = lambda key: None
    t.prep_input = lambda: 0
    t.run_pdb2pqr = lambda pH=7.0: pdb2pqr_result
    t.prep_mods = lambda: t.calls.append('prep_mods')
    t.update_molecule = lambda: t.calls.append('update_molecule')
    t.psfgen = lambda: t.calls.append('psfgen') or psfgen_result
    t.pdb_to_coor = lambda *a: t.calls.append('pdb_to_coor')
    t.register = lambda *a, **k: t.calls.append('register')
    return t


class TestDoStopsOnAFailedStage(unittest.TestCase):

    def test_a_failed_psfgen_fails_the_task(self):
        t = _task(psfgen_result=1)
        self.assertEqual(t.do(), 1, 'a failed psfgen rebuild is ignored and the task succeeds')
        self.assertNotIn('register', t.calls)

    def test_a_failed_pdb2pqr_run_fails_the_task(self):
        t = _task(pdb2pqr_result=3)
        self.assertEqual(t.do(), 3, 'a failed pdb2pqr run is ignored and the task succeeds')
        self.assertNotIn('psfgen', t.calls)

    def test_success_returns_zero_and_registers(self):
        t = _task()
        self.assertEqual(t.do(), 0)
        self.assertIn('register', t.calls)


class TestRunPdb2pqrReportsTheExitCode(unittest.TestCase):

    def test_nonzero_exit_is_returned(self):
        t = PDB2PQRTask.__new__(PDB2PQRTask)
        t.basename = 'x'
        t.provisions = {'progress-flag': False}
        t.register = lambda *a, **k: None
        # what an empty pdb2pqr log would parse to, so an unchecked failure runs on to the end
        parser = types.SimpleNamespace(metadata={'pka_table': pd.DataFrame(
            {'resname': [], 'resnum': [], 'reschain': [], 'respka': []})})
        with mock.patch('pestifer.tasks.pdb2pqr.shutil.which', return_value='/bin/pdb2pqr'), \
             mock.patch('pestifer.tasks.pdb2pqr.Command') as C, \
             mock.patch('pestifer.tasks.pdb2pqr.PDB2PQRLogParser', return_value=parser):
            C.return_value.run.return_value = 2
            self.assertEqual(t.run_pdb2pqr(pH=7.0), 2,
                             'run_pdb2pqr drops the exit code of a failed pdb2pqr run')


if __name__ == '__main__':
    unittest.main()
