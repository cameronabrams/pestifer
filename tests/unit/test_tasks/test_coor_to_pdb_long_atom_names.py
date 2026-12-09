"""A regenerated PDB keeps correct coordinates for atoms with five-character names.

catdcd writes a CHARMM atom name of five or more characters in full -- UNDPP's ``H10A1`` in
``toppar_all36_carb_glycolipid.str``; the LPS stream has many more -- and every later column on that
line moves right by one.  A fixed-column reader then took ``'9  56.61'`` for a coordinate: the
double-bond isomer check skipped itself, and the next ``ring_check`` crashed on an ``EmptyField``
after a 1 h 32 min membrane build (lipid-builder, 2026-12-09).

catdcd is stubbed with the exact text it wrote in that build, so this needs no tools.  The
assertion is on what the checks read -- :func:`coorddf_from_pdb` -- not on the line's text.
"""
import os
import shutil
import tempfile
import unittest
from unittest import mock

import numpy as np

from pestifer.tasks.basetask import VMDTask
from pestifer.util.coord import coorddf_from_pdb

# verbatim from bilayer03/00-04-000_md-minimize.pdb (catdcd output), REMARK/CRYST dropped
_CATDCD = (
    'REMARK catdcd\n'
    'CRYST1   80.000   80.000   80.000  90.00  90.00  90.00 P 1           1\n'
    'ATOM    127 C10A UNDPL   1      33.920  56.912  73.103  0.00  0.00      L     \n'
    'ATOM    128 H10A1 UNDPL   1      33.559  56.618  72.137  0.00  0.00      L     \n'
    'ATOM    129 H10A2 UNDPL   1      33.685  57.380  73.728  0.00  0.00      L     \n'
    'ATOM    130 C10B UNDPL   1      35.441  56.723  73.205  0.00  0.00      L     \n'
    'END\n'
)
_EXPECTED = np.array([[33.920, 56.912, 73.103],
                      [33.559, 56.618, 72.137],
                      [33.685, 57.380, 73.728],
                      [35.441, 56.723, 73.205]])


class _FakeCatdcd:
    def __init__(self, cmd):
        self.tokens = cmd.split()

    def run(self, *a, **k):
        with open(self.tokens[self.tokens.index('-o') + 1], 'w') as f:
            f.write(_CATDCD)
        return 0


class _Task(VMDTask):
    def do(self):
        pass


class TestFiveCharacterAtomNames(unittest.TestCase):

    def setUp(self):
        self.cwd = os.getcwd()
        self.d = tempfile.mkdtemp()
        os.chdir(self.d)
        open('x.coor', 'w').close()

    def tearDown(self):
        os.chdir(self.cwd)
        shutil.rmtree(self.d, ignore_errors=True)

    def test_coordinates_survive_the_regeneration(self):
        t = _Task.__new__(_Task)
        t.basename = 'x'
        with mock.patch('pestifer.tasks.basetask.Command', _FakeCatdcd):
            out = t.coor_to_pdb('x.coor', 'x.psf')
        xyz = coorddf_from_pdb(out)[['x', 'y', 'z']].values.astype(float)
        np.testing.assert_allclose(xyz, _EXPECTED, atol=1e-3)
