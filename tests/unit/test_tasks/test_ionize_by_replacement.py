"""``PestiferIonize::ionize_by_replacement`` gives up after ``-maxtries`` instead of hanging.

The candidate loop used to redraw a random solvent molecule until it had ``nIons`` mutually
separated ones, and its only exit was an empty candidate list.  When fewer than ``nIons``
candidates can be separated by ``-between`` -- a dense salt request in a small non-aqueous box --
it redrew forever, and the ``-maxtries`` error was unreachable.

These tests run the real proc in VMD on a hand-built row of four TIP3 molecules (the proc is
solvent-agnostic; TIP3 is just a residue with a topology at hand), under a timeout, so a hang
reads as a failure rather than as a suite that never finishes.
"""
import os
import shutil
import signal
import subprocess
import tempfile
import unittest

import pytest

from pestifer.core.config import Config

TIMEOUT = 120


def _water_row(spacing):
    """psfgen commands for four TIP3 whose oxygens sit ``spacing`` A apart along x."""
    lines = ['segment W {', '  first NONE', '  last NONE', '  auto none']
    lines += [f'  residue {i + 1} TIP3' for i in range(4)]
    lines += ['}']
    for i in range(4):
        x = i * spacing
        lines += [f'coord W {i + 1} OH2 {{{x:.3f} 0.0 0.0}}',
                  f'coord W {i + 1} H1 {{{x + 0.957:.3f} 0.0 0.0}}',
                  f'coord W {i + 1} H2 {{{x - 0.240:.3f} 0.927 0.0}}']
    return lines


@pytest.mark.needs_tools
class TestIonizeByReplacement(unittest.TestCase):

    def setUp(self):
        self.config = Config().configure_new()
        self.cwd = os.getcwd()
        self.d = tempfile.mkdtemp()
        os.chdir(self.d)
        self.topfile = self.config.RM.charmmff_content.copy_charmmfile_local('toppar_water_ions.str')

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.d, ignore_errors=True)

    def _run(self, spacing, nions, between):
        vt = self.config.scripters['vmd']
        script = ['package require psfgen', 'package require PestiferIonize',
                  'psfcontext mixedcase', f'topology {self.topfile}']
        script += _water_row(spacing)
        script += ['writepsf solv.psf', 'writepdb solv.pdb', 'resetpsf',
                   'if {[catch {PestiferIonize::ionize_by_replacement solv.psf solv.pdb '
                   f'-o ionized -solvent TIP3 -keyatom OH2 -ions {{SOD {nions}}} '
                   f'-between {between} -maxtries 3 -topology {self.topfile}}} msg]}} {{',
                   '  puts "IONIZE-ERROR: $msg"', '}',
                   'puts "IONIZE-DONE"', 'exit']
        open('ion.tcl', 'w').write('\n'.join(script) + '\n')
        cmd = (f'{vt.vmd} -dispdev text -startup {vt.vmd_startup} -e ion.tcl '
               f'-args --tcl-root {vt.tcl_root}')
        env = dict(os.environ, VMDNORLWRAP='1')
        # own process group, so a hung VMD (a grandchild of the shell) is killed with it
        p = subprocess.Popen(cmd, shell=True, env=env, stdin=subprocess.DEVNULL,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                             start_new_session=True)
        try:
            out, err = p.communicate(timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.communicate()
            self.fail(f'ionize_by_replacement did not return within {TIMEOUT} s: '
                      'the candidate loop never reaches -maxtries')
        self.assertIn('IONIZE-DONE', out, f'VMD did not run the script:\n{out}\n{err}')
        return out

    def test_an_impossible_request_errors_after_maxtries(self):
        """Oxygens at 0, 3, 6, 9 A with a 5 A separation: no three are mutually clear."""
        out = self._run(spacing=3.0, nions=3, between=5.0)
        self.assertIn('IONIZE-ERROR: PestiferIonize) could not place 3 ions', out)
        self.assertFalse(os.path.exists('ionized.psf'))

    def test_a_feasible_request_still_places_every_ion(self):
        """POSITIVE CONTROL: oxygens 6 A apart, so any three are mutually clear of 5 A."""
        out = self._run(spacing=6.0, nions=3, between=5.0)
        self.assertNotIn('IONIZE-ERROR', out)
        self.assertTrue(os.path.exists('ionized.psf'), out)
        resnames = [l[17:21].strip() for l in open('ionized.pdb') if l.startswith('ATOM')]
        self.assertEqual(resnames.count('SOD'), 3)
        self.assertEqual(resnames.count('TIP3'), 3)   # one water left, three atoms


if __name__ == '__main__':
    unittest.main()
