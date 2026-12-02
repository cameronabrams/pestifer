import unittest
from pestifer.scripters import *
import logging
import os
logger=logging.getLogger(__name__)

class TestColvars(unittest.TestCase):
    def test_write_colvars(self):
        pdb='DPPC.pdb'
        colvar_specs={
            'groups': {
                'head1': {'atomnames': ['C2']},
                'head2': {'atomnames': ['N']},
                'tail1': {'atomnames': ['C216']},
                'tail2': {'atomnames': ['C316']}
                },
            'distances': {
                'tail1_tail2': {'groups': ['tail1','tail2']},
                'head1_tail1': {'groups': ['head1','tail1']},
                'head1_tail2':{'groups': ['head1','tail2']}
                },
            'harmonics': {
                'tail1_tail2_attract': {
                    'colvars': ['tail1_tail2'],
                    'forceConstant': [1.0],
                    'distance':[4.0]},
                'head1_tail12_repulse': {
                    'colvars': ['head1_tail1','head1_tail2'],
                    'forceConstant': [-1.0, -1.0],
                    'distance':[20.0,20.0]}
            }
        }
        writer=NAMDColvarInputScripter()
        writer.newfile(f'cv.inp')
        writer.construct_on_pdb(specs=colvar_specs, pdb=pdb)
        writer.writefile()
        self.assertTrue(os.path.isfile('cv.inp'))
        os.remove('cv.inp')


def _specs():
    return {
        'groups': {
            'tail1': {'atomnames': ['C216']},
            'tail2': {'atomnames': ['C316']},
        },
        'distances': {'tail1_tail2': {'groups': ['tail1', 'tail2']}},
        'harmonics': {
            'attract': {'colvars': ['tail1_tail2'], 'forceConstant': [1.0], 'distance': [4.0]},
        },
    }


def _written(specs, fname):
    writer = NAMDColvarInputScripter()
    writer.newfile(fname)
    writer.construct_on_pdb(specs=specs, pdb='DPPC.pdb')
    writer.writefile()
    with open(fname) as f:
        text = f.read()
    os.remove(fname)
    return text


class TestColvarSpecsAreNotMutated(unittest.TestCase):

    def test_the_callers_specs_are_left_alone(self):
        import copy
        specs = _specs()
        before = copy.deepcopy(specs)
        _written(specs, 'cv-a.inp')
        self.assertEqual(specs, before)

    def test_the_same_specs_can_be_written_twice(self):
        specs = _specs()
        first = _written(specs, 'cv-b.inp')
        second = _written(specs, 'cv-c.inp')
        self.assertEqual(first.split('colvar {', 1)[1], second.split('colvar {', 1)[1])


class TestHarmonicForceConstantIsAScalar(unittest.TestCase):

    def test_a_one_element_list_is_written_as_its_value(self):
        text = _written(_specs(), 'cv-d.inp')
        self.assertIn('forceConstant 1.0\n', text)
        self.assertNotIn('[', text)

    def test_disagreeing_values_are_refused(self):
        specs = _specs()
        specs['distances']['other'] = {'groups': ['tail2', 'tail1']}
        specs['harmonics']['attract'] = {'colvars': ['tail1_tail2', 'other'],
                                         'forceConstant': [1.0, 2.0], 'distance': [4.0, 4.0]}
        with self.assertRaises(ValueError):
            _written(specs, 'cv-e.inp')
        