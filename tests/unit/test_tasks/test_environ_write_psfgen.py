"""``PestiferEnviron::write_psfgen`` splits a segtype into segments of at most ``maxr_per_seg``
residues, and must not create an empty segment when the count is an exact multiple.

It computed ``nseg = nres / max + 1``, so 2 x 9999 waters made three segments, the third with
no residues -- whose selection ``"water and residue "`` is a VMD syntax error, killing the
build.  It also reported the remainder modulo the wrong number and returned a next-segment
index one past the next unused one.

Driven through VMD with ``maxr_per_seg`` set to 2, so four waters are an exact multiple.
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


@pytest.mark.needs_tools
class TestWritePsfgenSegmentCount(unittest.TestCase):

    def setUp(self):
        self.config = Config().configure_new()
        self.cwd = os.getcwd()
        self.d = tempfile.mkdtemp()
        os.chdir(self.d)
        self.topfile = self.config.RM.charmmff_content.copy_charmmfile_local('toppar_water_ions.str')

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.d, ignore_errors=True)

    def _run(self, nwater, maxr):
        vt = self.config.scripters['vmd']
        lines = ['package require psfgen', 'package require PestiferEnviron',
                 'psfcontext mixedcase', f'topology {self.topfile}',
                 'segment W {', ' first NONE', ' last NONE', ' auto none']
        lines += [f' residue {i + 1} TIP3' for i in range(nwater)]
        lines += ['}']
        for i in range(nwater):
            x = 4.0 * i
            lines += [f'coord W {i + 1} OH2 {{{x} 0 0}}', f'coord W {i + 1} H1 {{{x + 0.957} 0 0}}',
                      f'coord W {i + 1} H2 {{{x - 0.24} 0.927 0}}']
        lines += ['writepdb wat.pdb', 'resetpsf', 'mol new wat.pdb waitfor all',
                  'if {[catch {PestiferEnviron::write_psfgen [molinfo top get id] '
                  f'{{water}} {{WT}} {{1}} {maxr}}} r]}} {{ puts "ENV-ERROR: $r" }} '
                  'else { puts "ENV-RESULT: [lindex $r 0]" }',
                  'puts "ENV-SEGIDS: [segment segids]"', 'exit']
        open('env.tcl', 'w').write('\n'.join(lines) + '\n')
        cmd = (f'{vt.vmd} -dispdev text -startup {vt.vmd_startup} -e env.tcl '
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
        self.assertIn('ENV-SEGIDS', out, f'VMD did not run the script:\n{out}\n{err}')
        tag = lambda t: next(l.split(':', 1)[1].strip() for l in out.splitlines() if l.startswith(t))
        self.assertFalse('ENV-ERROR' in out, tag('ENV-ERROR') if 'ENV-ERROR' in out else '')
        return tag('ENV-RESULT'), tag('ENV-SEGIDS').split()

    def test_an_exact_multiple_makes_no_empty_segment(self):
        nxt, segids = self._run(nwater=4, maxr=2)
        self.assertEqual(segids, ['WT1', 'WT2'])
        self.assertEqual(nxt, '3', 'the next unused segment index after WT1, WT2 is 3')

    def test_a_remainder_gets_its_own_segment(self):
        """POSITIVE CONTROL: five waters at two per segment still need a third segment."""
        nxt, segids = self._run(nwater=5, maxr=2)
        self.assertEqual(segids, ['WT1', 'WT2', 'WT3'])
        self.assertEqual(nxt, '4')


if __name__ == '__main__':
    unittest.main()
