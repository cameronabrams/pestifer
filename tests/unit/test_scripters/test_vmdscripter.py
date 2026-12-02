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


class TestRunscriptKeepsProgressOptionsOffTheCommandLine(unittest.TestCase):
    """progress_title/progress_color configure the progress bar; passed on to Command they became
    '-progress_title solvate -progress_color ...' in VMD's argv after -args (audit core-cli #17)."""

    def test_progress_options_are_not_vmd_arguments(self):
        from unittest import mock
        from pestifer.scripters.vmd import VMDScripter
        vm = VMDScripter.__new__(VMDScripter)
        vm.scriptname, vm.basename = 'x.tcl', 'x'
        vm.vmd, vm.vmd_startup, vm.tcl_root = 'vmd', 'vmdrc.tcl', '/tcl'
        vm.progress = False
        seen = {}

        class _Cmd:
            def __init__(self, command, *args, **options):
                seen['options'] = options

            def run(self, **kw):
                return self
        with mock.patch('pestifer.scripters.vmd.Command', _Cmd):
            vm.runscript(progress_title='solvate', progress_color='fluorescent_blue', bilayer='b.pdb')
        self.assertEqual(seen['options'], {'bilayer': 'b.pdb'})
