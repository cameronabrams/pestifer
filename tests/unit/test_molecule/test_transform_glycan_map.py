"""A transform maps only the glycans of the chains it applies to.

``generate_chainIDmap`` added every glycan segname to every transform's map; for a parent chain
the transform excludes, the glycan mapped to itself, and ``includes()`` -- which treats a
non-empty map as the exact list of the image's chains -- then said the glycan belonged.  An
assembly built from a subset of chains would have built the excluded chains' glycans with no
protein under them.
"""
import unittest

import numpy as np

from pestifer.molecule.chainidmanager import ChainIDManager
from pestifer.molecule.transform import Transform


def _transform(chains, identity=False):
    tmat = np.identity(4)
    if not identity:
        tmat[0, 3] = 50.0
    return Transform(index=0, tmat=tmat, applies_chainIDs=list(chains))


def _cm():
    cm = ChainIDManager()
    for c in ('A', 'B'):        # the asymmetric unit's chains are taken, as in a real build
        cm.touch(c)
    return cm


class TestGlycanMapFollowsItsParent(unittest.TestCase):
    GLYCANS = {'AG01': 'A', 'BG01': 'B'}

    def test_excluded_chains_glycan_is_not_in_the_image(self):
        t = _transform(['A'])
        t.generate_chainIDmap(['A', 'B'], {}, _cm(), glycan_segment_parents=self.GLYCANS)
        self.assertTrue(t.includes('AG01', 'A'))
        self.assertFalse(t.includes('B'))
        self.assertFalse(t.includes('BG01', 'B'), "chain B is excluded, so is its glycan")
        self.assertNotIn('BG01', t.chainIDmap)

    def test_an_included_chains_glycan_follows_its_new_id(self):
        t = _transform(['A', 'B'])
        t.generate_chainIDmap(['A', 'B'], {}, _cm(), glycan_segment_parents=self.GLYCANS)
        for g, parent in self.GLYCANS.items():
            self.assertEqual(t.chainIDmap[g], t.chainIDmap[parent] + g[1:])


if __name__ == '__main__':
    unittest.main()
