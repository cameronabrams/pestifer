"""``embed.z_ref_group.z_value`` puts the reference group's COM at the bilayer midplane PLUS
z_value, as the schema, the docs and the script's own header say.

``bilayer_embed.tcl`` subtracted it, so a positive z_value put the group below the midplane.
Every example uses 0, which is why no build showed it.  The script writes
``<o>_embedded.pdb`` right after placing the protein; this reads that file and does not care
whether the rest of the script (solvation, ionization) succeeds on the toy inputs.
"""
import os
import shutil
import tempfile
import unittest

import numpy as np
import pytest

from pestifer.core.config import Config
from pestifer.util.util import protect_str_arg

INPUTS = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'inputs'))


def _com_z(psf, pdb):
    L = open(psf).read().splitlines()
    i = next(k for k, l in enumerate(L) if '!NATOM' in l)
    m = np.array([float(L[i + 1 + k].split()[7]) for k in range(int(L[i].split()[0]))])
    z = np.array([float(l[46:54]) for l in open(pdb) if l.startswith(('ATOM', 'HETATM'))])
    return float((m * z).sum() / m.sum())


@pytest.mark.needs_tools
class TestEmbedZValueSign(unittest.TestCase):
    def test_reference_com_lands_at_midplane_plus_z_value(self):
        config = Config().configure_new()
        cwd = os.getcwd()
        d = tempfile.mkdtemp()
        try:
            os.chdir(d)
            for role in ('pro', 'bil'):
                shutil.copy(os.path.join(INPUTS, 'existing.psf'), f'{role}.psf')
                shutil.copy(os.path.join(INPUTS, 'existing.pdb'), f'{role}.pdb')
            open('bil.xsc', 'w').write('# NAMD extended system\n'
                                       '0 120 0 0 0 120 0 0 0 120 0 0 0\n')
            pg = config.scripters['psfgen']
            pg.newscript('embedtest')
            pg.usescript('bilayer_embed')
            pg.writescript('embedtest', guesscoord=False, regenerate=False, force_exit=True,
                           writepsf=False, writepdb=False)
            pg.runscript(psf='pro.psf', pdb='pro.pdb', bilayer_psf='bil.psf',
                         bilayer_pdb='bil.pdb', bilayer_xsc='bil.xsc',
                         z_ref_group=protect_str_arg('all'), z_lo_dum=0.0, z_hi_dum=0.0,
                         z_value=5.0, zdist=10.0, o='embedtest')
            self.assertTrue(os.path.exists('embedtest_embedded.pdb'),
                            'the script must get as far as placing the protein')
            placed = _com_z('pro.psf', 'embedtest_embedded.pdb')
            midplane = _com_z('bil.psf', 'bil.pdb')
            self.assertAlmostEqual(placed - midplane, 5.0, delta=0.05)
        finally:
            os.chdir(cwd)
            shutil.rmtree(d, ignore_errors=True)


if __name__ == '__main__':
    unittest.main()
