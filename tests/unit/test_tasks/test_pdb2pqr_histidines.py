"""PDB2PQR's histidine assignments must reach the build.

Until 3.33.0 they never did: the pKa table keys residues by ``int`` and the code compared that
column to a ``ResID``, which never equals an int, so every histidine stayed HSD.  Example 20
(methylmalonyl-CoA mutase) was built that way in every release through 3.32.0, with PROPKA's
three HSE and one HSP silently dropped.  No pdb2pqr executable is needed here: the table and the
atoms are what PDB2PQR's log and PQR-derived PDB would hand the task.
"""
import types
import unittest

import pandas as pd

from pestifer.tasks.pdb2pqr import PDB2PQRTask, assign_histidines


def _table():
    # the shape PDB2PQRLogParser.process_summary builds: PROPKA lists every histidine as HIS
    return pd.DataFrame([
        dict(resname='HIS', resnum=14, reschain='A', respka=6.1, resmodelpka=6.5, resatomtype=None),
        dict(resname='HIS', resnum=34, reschain='A', respka=5.2, resmodelpka=6.5, resatomtype=None),
        dict(resname='HIS', resnum=627, reschain='A', respka=7.9, resmodelpka=6.5, resatomtype=None),
        dict(resname='HIS', resnum=34, reschain='B', respka=6.0, resmodelpka=6.5, resatomtype=None),
        dict(resname='ASP', resnum=10, reschain='A', respka=3.9, resmodelpka=3.8, resatomtype=None),
    ])


def _atoms():
    # several atoms per residue, as in the PQR-derived PDB; chain B's 34 shares A's number
    out = []
    for resname, chain, resnum in (('HSD', 'A', 14), ('HSE', 'A', 34), ('HSP', 'A', 627),
                                   ('HSD', 'B', 34), ('ASP', 'A', 10)):
        out += [(resname, chain, resnum)] * 5
    return out


class TestAssignHistidines(unittest.TestCase):
    def test_assigned_names_reach_the_table(self):
        t = _table()
        assign_histidines(t, _atoms())
        got = {(r.reschain, r.resnum): r.resname for r in t.itertuples()}
        self.assertEqual(got[('A', 34)], 'HSE')
        self.assertEqual(got[('A', 627)], 'HSP')
        self.assertEqual(got[('A', 14)], 'HSD')
        self.assertEqual(got[('B', 34)], 'HSD', 'chain must be part of the key')
        self.assertEqual(got[('A', 10)], 'ASP')

    def test_each_residue_is_listed_once(self):
        assigned = assign_histidines(_table(), _atoms())
        self.assertEqual(assigned['HSE'], [('A', 34)])
        self.assertEqual(assigned['HSP'], [('A', 627)])
        self.assertEqual(sorted(assigned['HSD']), [('A', 14), ('B', 34)])

    def test_a_histidine_missing_from_the_table_is_reported(self):
        t = _table()
        with self.assertLogs('pestifer.tasks.pdb2pqr', level='WARNING') as cm:
            assign_histidines(t, [('HSE', 'C', 99)])
        self.assertIn('C:99', cm.output[0])


class TestPrepModsMutatesFromHSD(unittest.TestCase):
    def _mods(self):
        task = PDB2PQRTask.__new__(PDB2PQRTask)
        t = _table()
        t['protonated'] = t['respka'] > 7.0
        assign_histidines(t, _atoms())
        task.log_parser = types.SimpleNamespace(metadata={'pka_table': t})
        task.prep_mods()
        return task.objmanager

    def test_hse_and_hsp_become_mutations_from_hsd(self):
        muts = [m for cat in self._mods().values() for lst in cat.values() for m in lst.data
                if type(m).__name__ == 'Mutation']
        got = sorted((m.chainID, m.resid.resseqnum, m.origresname, m.newresname) for m in muts)
        self.assertEqual(got, [('A', 34, 'HSD', 'HSE'), ('A', 627, 'HSD', 'HSP')])


if __name__ == '__main__':
    unittest.main()
