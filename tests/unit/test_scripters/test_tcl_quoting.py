"""User selection text reaches VMD intact, and a VMD script that errors stops the task.

Reported by lipid-builder, 2026-12-09: ``z_tail_group: 'resname L2UP and name "C.*"'`` (ordinary VMD
regex syntax) was written into the orient script as

    set _va [atomselect $mOR "resname L2UP and name "C.*""]

which Tcl rejects ("extra characters after close-quote").  VMD ran on past it, every line that
needed ``$_va`` failed too, the PDB was written unrotated, VMD exited 0 -- and a 3 h 14 min build
finished normally with the embedded molecule upside down.  Three layers now stand in the way: the
text is quoted so Tcl hands VMD exactly what the user wrote; a Tcl error in a VMD log fails the
task; and an ALIGN of the whole molecule re-measures its source vector and exits non-zero if it
does not lie along the target.
"""
import os
import tempfile
import unittest

import numpy as np
import pytest

from pestifer.objs.rottrans import RotTrans
from pestifer.scripters.tcl import tcl_quote
from pestifer.scripters.vmd import VMDScripter, first_tcl_error

try:
    import tkinter
    _TCL = tkinter.Tcl()
except Exception:  # no Tcl in this Python
    _TCL = None

SELECTIONS = [
    'resname L2UP and name "C.*"',          # the reported one
    r'name "C\d+" and not name "H.*"',     # backslash inside a regex
    'resname LIG and x > $a',               # a dollar sign Tcl would substitute
    'index [1 2 3]',                        # brackets Tcl would run as a command
    'name {C1} or name C2',                 # braces
    'all',
]


@unittest.skipIf(_TCL is None, 'no Tcl interpreter in this Python (tkinter)')
class TestQuotedTextRoundTripsThroughRealTcl(unittest.TestCase):
    """Judged by a Tcl interpreter, not by reading the string: the word must evaluate to exactly
    the text that went in."""

    def test_every_selection_survives(self):
        for sel in SELECTIONS:
            with self.subTest(sel=sel):
                self.assertEqual(_TCL.eval(f'set x {tcl_quote(sel)}'), sel)

    def test_the_old_form_did_not(self):
        # negative control: the raw interpolation the scripters used to emit
        with self.assertRaises(Exception):
            _TCL.eval(f'set x "{SELECTIONS[0]}"')


class TestFirstTclError(unittest.TestCase):

    def _log(self, text):
        fd, name = tempfile.mkstemp(suffix='.log')
        with os.fdopen(fd, 'w') as f:
            f.write(text)
        self.addCleanup(os.remove, name)
        return name

    def test_finds_the_cause_not_the_cascade(self):
        # the reported log, lines 51-55
        name = self._log('Info) Opened coordinate file\natomselect0\n'
                         'extra characters after close-quote\natomselect1\n'
                         'can\'t read "_va": no such variable\n')
        self.assertEqual(first_tcl_error(name), (3, 'extra characters after close-quote'))

    def test_a_healthy_log_is_clean(self):
        name = self._log('Info) VMD for LINUXAMD64\natomselect0\n0.0 0.0 1.0\n'
                         'Info) Exiting normally.\n')
        self.assertIsNone(first_tcl_error(name))

    def test_a_missing_log_is_not_an_error(self):
        self.assertIsNone(first_tcl_error('/nonexistent/x.log'))


class TestAlignEmitsItsPostcheck(unittest.TestCase):

    def _script(self, rt):
        vm = VMDScripter()
        vm.newscript('x')
        vm.write_rottrans(rt, molid='m')
        return vm.B.byte_collector

    def test_whole_molecule_align_with_selection_source_is_checked(self):
        s = self._script(RotTrans(movetype='ALIGN', source=['name A', 'name B'], target=[0, 0, 1]))
        self.assertIn('PESTIFER-ERROR: ALIGN did not carry', s)

    def test_literal_source_cannot_be_remeasured_so_is_not(self):
        s = self._script(RotTrans(movetype='ALIGN', source=[1, 0, 0], target=[0, 0, 1]))
        self.assertNotIn('PESTIFER-ERROR: ALIGN did not carry', s)


_PDB = (
    'ATOM      1  C1  LIG X   1       0.000   0.000   0.000  1.00  0.00      X\n'
    'ATOM      2  C2  LIG X   1       1.000   0.000   0.000  1.00  0.00      X\n'
    'ATOM      3  N1  LIG X   1       0.000   5.000   0.000  1.00  0.00      X\n'
    'END\n'
)


def _read_xyz(pdb):
    return np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                     for l in open(pdb) if l.startswith('ATOM')])


@pytest.mark.needs_tools
class TestInRealVMD(unittest.TestCase):

    def setUp(self):
        from pestifer.core.config import Config
        self.cwd = os.getcwd()
        self.tmp = tempfile.TemporaryDirectory()
        os.chdir(self.tmp.name)
        with open('lig.pdb', 'w') as f:
            f.write(_PDB)
        self.vm = Config().configure_new().get_scripter('vmd')

    def tearDown(self):
        os.chdir(self.cwd)
        self.tmp.cleanup()

    def test_a_quoted_regex_selection_orients_the_molecule(self):
        vm = self.vm
        vm.newscript('orient')
        vm.addline('set m [mol new lig.pdb]')
        vm.write_rottrans(RotTrans(movetype='ALIGN', source=['name "C.*"', 'name "N.*"'],
                                   target=[0, 0, 1]), molid='m')
        vm.addline('[atomselect $m all] writepdb out.pdb')
        vm.writescript()
        vm.runscript()
        xyz = _read_xyz('out.pdb')
        v = xyz[2] - xyz[:2].mean(axis=0)     # C-center -> N, as the selections define it
        self.assertGreater(v[2] / np.linalg.norm(v), 0.9999)

    def test_a_tcl_error_fails_the_run(self):
        from pestifer.core.errors import PestiferBuildError
        vm = self.vm
        vm.newscript('broken')
        vm.addline('mol new lig.pdb')
        vm.addline('set _va [atomselect top "name "C.*""]')    # the reported line, verbatim shape
        vm.addline('puts [$_va num]')
        vm.writescript()
        with self.assertRaises(PestiferBuildError) as cm:
            vm.runscript()
        self.assertIn('extra characters after close-quote', str(cm.exception))

    def test_the_postcheck_fires_on_a_molecule_that_is_not_aligned(self):
        vm = self.vm
        vm.newscript('unaligned')
        vm.addline('set m [mol new lig.pdb]')
        vm.addline('set _tgt [list 0 0 1]')     # as _write_align leaves it; no rotation done
        vm._write_align_postcheck(RotTrans(movetype='ALIGN', source=['name "C.*"', 'name "N.*"'],
                                           target=[0, 0, 1]), '$m')
        vm.writescript()
        # VMD exits 0 after the guard's `exit 1`; the log scan is what stops the task
        from pestifer.core.errors import PestiferBuildError
        with self.assertRaises(PestiferBuildError) as cm:
            vm.runscript()
        self.assertIn('PESTIFER-ERROR: ALIGN did not carry', str(cm.exception))
