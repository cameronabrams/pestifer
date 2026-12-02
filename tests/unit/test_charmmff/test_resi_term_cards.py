"""A RESI written back out must keep its impropers.

psfgen builds IMPR and CMAP terms only from the topology it reads, so ``CharmmResi.to_file``
dropping them removes them from every molecule built from its output.  ``solvate`` builds its
replica solvent from exactly that output: through 3.32.0 every acetone in example 24 (1,758 of
them) came out with no carbonyl improper, though CGenFF's ``RESI ACO`` defines one.
"""
import io
import os
import shutil
import subprocess
import tarfile
import tempfile
import unittest
from importlib import resources
from unittest import mock

import pytest

from pestifer.charmmff.charmmfftop import CharmmResi
from pestifer.tasks.solvate import SolvateTask


def _shipped_resi(resname: str, member: str = 'toppar/top_all36_cgenff.rtf') -> str:
    """The RESI block as the shipped force-field release spells it (no pestifer parsing)."""
    tgz = resources.files('pestifer') / 'resources' / 'charmmff' / 'feb26' / 'toppar_c36_feb26.tgz'
    with tarfile.open(str(tgz)) as tf:
        text = tf.extractfile(member).read().decode()
    lines, keep = [], False
    for line in text.splitlines():
        tok = line.split()
        if tok[:1] and tok[0].upper() in ('RESI', 'PRES', 'END'):
            if keep:
                break
            keep = tok[0].upper() == 'RESI' and len(tok) > 1 and tok[1] == resname
        if keep:
            lines.append(line)
    assert lines, f'{resname} not found in {member}'
    return '\n'.join(lines)


class TestToFileKeepsImpropers(unittest.TestCase):
    def setUp(self):
        self.resi = CharmmResi.from_blockstring(_shipped_resi('ACO'))

    def test_acetone_improper_is_written(self):
        buf = io.StringIO()
        self.resi.to_file(buf)
        impr = [ln.split() for ln in buf.getvalue().splitlines() if ln.startswith('IMPR')]
        self.assertEqual(impr, [['IMPR', 'C1', 'C2', 'C3', 'O1']])

    def test_comments_and_acceptors_are_not_carried(self):
        buf = io.StringIO()
        self.resi.to_file(buf)
        out = buf.getvalue()
        self.assertNotIn('ACCE', out)
        self.assertEqual(self.resi.term_cards(), ['IMPR    C1 C2 C3 O1'])

    def test_solvent_topology_carries_it(self):
        cc = mock.Mock(); cc.get_resi.return_value = self.resi
        t = SolvateTask.__new__(SolvateTask)
        t.resource_manager = mock.Mock(); t.resource_manager.charmmff_content = cc
        out = os.path.join(tempfile.mkdtemp(), 'ACO.rtf')
        t._write_solvent_topology('ACO', out)
        self.assertIn('IMPR    C1 C2 C3 O1', open(out).read())


@pytest.mark.needs_tools
class TestPsfgenBuildsTheImproper(unittest.TestCase):
    """The built PSF, not the topology text, is where the term has to appear."""

    def test_one_acetone_has_one_improper(self):
        vmd = shutil.which('vmd')
        if vmd is None:
            self.skipTest('vmd not on PATH')
        resi = CharmmResi.from_blockstring(_shipped_resi('ACO'))
        cc = mock.Mock(); cc.get_resi.return_value = resi
        t = SolvateTask.__new__(SolvateTask)
        t.resource_manager = mock.Mock(); t.resource_manager.charmmff_content = cc
        d = tempfile.mkdtemp()
        t._write_solvent_topology('ACO', os.path.join(d, 'ACO.rtf'))
        script = ('package require psfgen\npsfcontext mixedcase\ntopology ACO.rtf\n'
                  'segment S {residue 1 ACO}\nwritepsf aco.psf\nexit\n')
        subprocess.run([vmd, '-dispdev', 'text'], input=script, text=True, cwd=d,
                       capture_output=True, timeout=120)
        psf = open(os.path.join(d, 'aco.psf')).read().splitlines()
        nimphi = next(int(ln.split()[0]) for ln in psf if '!NIMPHI' in ln)
        self.assertEqual(nimphi, 1)


if __name__ == '__main__':
    unittest.main()
