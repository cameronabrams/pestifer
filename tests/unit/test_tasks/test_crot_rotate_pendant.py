"""``PestiferCRot::rotate_pendant`` rotates the pendant group about the i-j bond.

It passed the two atom INDICES to VMD's ``trans bond``, which takes two coordinate vectors and
rotates about their difference, so every call failed.  Nothing in pestifer calls it today (the
glycan-pendant irotation is not supported), but ``molecule/graft_geom.py`` documents its pendant
set as reproducing this proc, so the proc should do what it says.

Driven through VMD on one TIP3 water: rotating about the H1-OH2 bond moves H2 (the only pendant
atom) and, being a rotation about an axis through both bond atoms, preserves H2's distance to
each of them.
"""
import os
import shutil
import signal
import subprocess
import tempfile
import unittest

import numpy as np
import pytest

from pestifer.core.config import Config

TIMEOUT = 120


@pytest.mark.needs_tools
class TestRotatePendant(unittest.TestCase):

    def setUp(self):
        self.config = Config().configure_new()
        self.cwd = os.getcwd()
        self.d = tempfile.mkdtemp()
        os.chdir(self.d)
        self.topfile = self.config.RM.charmmff_content.copy_charmmfile_local('toppar_water_ions.str')

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.d, ignore_errors=True)

    def test_the_pendant_atom_rotates_about_the_bond(self):
        vt = self.config.scripters['vmd']
        lines = ['package require psfgen', 'package require PestiferCRot',
                 'psfcontext mixedcase', f'topology {self.topfile}',
                 'segment W {', ' first NONE', ' last NONE', ' auto none', ' residue 1 TIP3', '}',
                 'coord W 1 OH2 {0 0 0}', 'coord W 1 H1 {0.957 0 0}', 'coord W 1 H2 {-0.24 0.927 0}',
                 'writepsf w.psf', 'writepdb w.pdb', 'resetpsf',
                 'set m [mol new w.psf waitfor all]', 'mol addfile w.pdb waitfor all molid $m',
                 'set h1 [atomselect $m "name H1"]', 'set o [atomselect $m "name OH2"]',
                 'set h2 [atomselect $m "name H2"]',
                 'puts "ROT-BEFORE: [lindex [$h2 get {x y z}] 0]"',
                 'if {[catch {PestiferCRot::rotate_pendant $m [$h1 get index] [$o get index] 90} msg]} '
                 '{ puts "ROT-ERROR: $msg" }',
                 'puts "ROT-AFTER: [lindex [$h2 get {x y z}] 0]"', 'exit']
        open('rot.tcl', 'w').write('\n'.join(lines) + '\n')
        cmd = (f'{vt.vmd} -dispdev text -startup {vt.vmd_startup} -e rot.tcl '
               f'-args --tcl-root {vt.tcl_root}')
        p = subprocess.Popen(cmd, shell=True, env=dict(os.environ, VMDNORLWRAP='1'),
                             stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE, text=True, start_new_session=True)
        try:
            out, err = p.communicate(timeout=TIMEOUT)
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, signal.SIGKILL)
            p.communicate()
            self.fail('VMD did not finish')
        self.assertIn('ROT-AFTER', out, f'VMD did not run the script:\n{out}\n{err}')
        get = lambda t: next(l.split(':', 1)[1].strip() for l in out.splitlines() if l.startswith(t))
        self.assertFalse('ROT-ERROR' in out, get('ROT-ERROR') if 'ROT-ERROR' in out else '')
        before = np.array(get('ROT-BEFORE').split(), dtype=float)
        after = np.array(get('ROT-AFTER').split(), dtype=float)
        o, h1 = np.zeros(3), np.array([0.957, 0.0, 0.0])
        self.assertGreater(np.linalg.norm(after - before), 0.5, 'H2 did not move')
        for anchor in (o, h1):
            self.assertAlmostEqual(np.linalg.norm(after - anchor), np.linalg.norm(before - anchor),
                                   places=2)


if __name__ == '__main__':
    unittest.main()
