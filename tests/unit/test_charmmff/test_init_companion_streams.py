"""The single-molecule build of a collection residue loads the streams its residue leans on.

The inositol case tested ``endswith('initosol.str')``, a typo that matched nothing, so inositol
lipids were built without ``toppar_all36_carb_glycolipid.str``.  The shipped stream's real name
is checked against the release, so a rename there cannot quietly reopen the gap.
"""
import tarfile
import unittest
from importlib import resources

from pestifer.charmmff.make_pdb_collection import init_companion_streams


class TestInitCompanionStreams(unittest.TestCase):
    def test_inositol_lipids_get_the_glycolipid_stream(self):
        tgz = resources.files('pestifer') / 'resources' / 'charmmff' / 'feb26' / 'toppar_c36_feb26.tgz'
        with tarfile.open(str(tgz)) as tf:
            names = [n.split('/')[-1] for n in tf.getnames()]
        inositol = [n for n in names if n.endswith('inositol.str')]
        self.assertTrue(inositol, 'the release must ship an inositol lipid stream')
        for n in inositol:
            self.assertEqual(init_companion_streams(n), ['toppar_all36_carb_glycolipid.str'])

    def test_detergents_get_sphingo_and_others_get_nothing(self):
        self.assertEqual(init_companion_streams('toppar_all36_lipid_detergent.str'),
                         ['toppar_all36_lipid_sphingo.str'])
        self.assertEqual(init_companion_streams('toppar_all36_lipid_cholesterol.str'), [])


if __name__ == '__main__':
    unittest.main()
