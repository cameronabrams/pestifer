import unittest
from types import SimpleNamespace

from pestifer.scripters.vmd import VMDScripter


def _mol():
    return SimpleNamespace(molid=0, rcsb_file_format='PDB',
                           sourcespecs={'source_id': '1abc'},
                           set_coords=lambda f: None)


class TestSetMoleculeAltcoords(unittest.TestCase):
    """The altcoords branch of set_molecule used to emit
    ``animate delete beg 0 end [expr $nf - 2] $m0 }`` -- a stray close-brace, which is a Tcl
    syntax error, and no guard, so a single-frame file would delete with a negative end."""

    def _lines(self, **kw):
        vm = VMDScripter()
        vm.newscript('x')
        vm.set_molecule(_mol(), **kw)
        return [l.strip() for l in vm.B.byte_collector.split('\n')]

    def test_every_frame_deletion_is_guarded_and_brace_balanced(self):
        lines = self._lines(altcoords='alt.pdb')
        self.assertIn('mol addfile alt.pdb waitfor all', lines)
        deletes = [l for l in lines if 'animate delete' in l]
        self.assertEqual(len(deletes), 2)
        for l in deletes:
            self.assertTrue(l.startswith('if { $nf > 1 }'), l)
            self.assertEqual(l.count('{'), l.count('}'), l)


if __name__ == '__main__':
    unittest.main()
