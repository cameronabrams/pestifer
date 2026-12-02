"""``constraints`` without ``atoms`` constrains all atoms, as documented.

``make_constraint_pdb`` read ``specs.get('atoms', 'all')`` and then logged ``specs["atoms"]`` in
an f-string, which is evaluated whatever the log level -- and the schema gives
``constraints.atoms`` no default, so ``constraints: {k: 5}`` raised KeyError.
"""
import types
import unittest
from unittest import mock

from pestifer.tasks.mdtask import MDTask


class TestConstraintAtomsDefault(unittest.TestCase):

    def test_atoms_defaults_to_all(self):
        t = MDTask.__new__(MDTask)
        t.basename = 'b'
        t.namd_global_config = {'harmonic': {'spring_constant': 10.0}}
        state = types.SimpleNamespace(pdb=types.SimpleNamespace(name='x.pdb'))
        t.get_current_artifact = lambda key: state
        vm = mock.Mock()
        vm.runscript.return_value = 0
        t.get_scripter = lambda name: vm
        t.register = lambda *a, **k: None
        t.make_constraint_pdb({'k': 5.0})
        lines = [c.args[0] for c in vm.addline.call_args_list]
        self.assertIn('set c [atomselect top "all"]', lines)
        self.assertIn('$c set occupancy 5.0', lines)


if __name__ == '__main__':
    unittest.main()
