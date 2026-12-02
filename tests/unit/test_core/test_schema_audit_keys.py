# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""Schema keys the 2026-12-02 audit found out of step with the code that reads them.

Two directions, both silent until somebody tries the key:

* ``make_membrane_system.bilayer.rotation_pm`` and ``.xy_aspect_ratio`` are READ by the task
  (``bilayer_specs.get(...)``) but were not declared, so ycleptic rejected them from YAML and
  the code's fallbacks were effectively constants.
* ``md.vacuum``, ``make_membrane_system.bilayer.dims`` and ``terminate.statefile`` were
  DECLARED and read by nothing, so setting one validated and did nothing.  They are removed,
  so setting one is now an error instead of a no-op.

These walk the real ``base.yaml`` with ycleptic's ``dwalk``, which is what config loading does.
"""
import copy
import unittest
from importlib.resources import files as pkg_files

import yaml
from ycleptic.walkers import dwalk

_BASE = yaml.safe_load(open(str(pkg_files('pestifer.schema').joinpath('base.yaml'))))


def _walk(task):
    user = {'tasks': [copy.deepcopy(task)]}
    dwalk(copy.deepcopy(_BASE), user)
    return user['tasks'][0]


class TestReadKeysAreDeclared(unittest.TestCase):

    def test_bilayer_accepts_rotation_pm_and_xy_aspect_ratio(self):
        got = _walk({'make_membrane_system': {'bilayer': {'rotation_pm': 20.0,
                                                          'xy_aspect_ratio': 1.5}}})
        bilayer = got['make_membrane_system']['bilayer']
        self.assertEqual(bilayer['rotation_pm'], 20.0)
        self.assertEqual(bilayer['xy_aspect_ratio'], 1.5)

    def test_their_schema_defaults_are_the_code_fallbacks(self):
        """make_membrane_system.py falls back to 10.0 and 1.0; the declared defaults must agree,
        or declaring the keys would change every build that does not set them."""
        bilayer = _walk({'make_membrane_system': {'bilayer': {}}})['make_membrane_system']['bilayer']
        self.assertEqual(bilayer['rotation_pm'], 10.0)
        self.assertEqual(bilayer['xy_aspect_ratio'], 1.0)


class TestUnreadKeysAreRejected(unittest.TestCase):

    def test_md_vacuum(self):
        with self.assertRaises(Exception) as cm:
            _walk({'md': {'vacuum': True}})
        self.assertIn('vacuum', str(cm.exception))

    def test_bilayer_dims(self):
        with self.assertRaises(Exception) as cm:
            _walk({'make_membrane_system': {'bilayer': {'dims': [80, 80, 100]}}})
        self.assertIn('dims', str(cm.exception))

    def test_terminate_statefile(self):
        with self.assertRaises(Exception) as cm:
            _walk({'terminate': {'statefile': 'state.yaml'}})
        self.assertIn('statefile', str(cm.exception))

    def test_a_declared_key_in_the_same_places_still_walks(self):
        """POSITIVE CONTROL: the rejections above are about those keys, not about the walk."""
        _walk({'md': {'ensemble': 'NVT'}})
        _walk({'make_membrane_system': {'bilayer': {'npatch': [2, 2]}}})
        _walk({'terminate': {'chainmapfile': 'cm.yaml'}})


if __name__ == '__main__':
    unittest.main()
