"""The loop writers emit nothing for a chain the assembly does not build.

``write_gaps`` (ligate's gap list) and ``write_connect_patches`` (the peptide-bond LINK
patches) fell back to the asymmetric-unit name for an unmapped chain, where their siblings
``protein_loop_gaps``/``protein_terminal_tails`` skip it via ``Transform.includes``.  With a
subset assembly, a loop in an excluded chain got gap lines and LINK patches for a segment that
was never built.
"""
import unittest
from types import SimpleNamespace as NS

from pestifer.molecule.molecule import Molecule


class _W:
    def __init__(self):
        self.lines = []

    def addline(self, l):
        self.lines.append(l)


def _residues(n):
    return [NS(resid=NS(resid=k + 1), resname='ALA') for k in range(n)]


def _segment(chain):
    sub = [NS(state='RESOLVED', bounds=(0, 9), builds_as_loop=lambda m: False),
           NS(state='MISSING', bounds=(10, 14), builds_as_loop=lambda m: True),
           NS(state='RESOLVED', bounds=(15, 20), builds_as_loop=lambda m: False)]
    return NS(segtype='protein', segname=chain, chainID=chain, subsegments=sub, residues=_residues(21))


def _molecule(transform_chains):
    t = NS(chainIDmap={c: c for c in transform_chains},
           includes=lambda *labels: any(l in transform_chains for l in labels))
    return NS(active_biological_assembly=NS(transforms=[t]),
              asymmetric_unit=NS(segments=[_segment('A'), _segment('B')]), min_loop_length=2)


class TestExcludedChainsGetNoLoopRecords(unittest.TestCase):
    def test_write_gaps(self):
        w = _W()
        Molecule.write_gaps(_molecule(['A']), w, min_length=2)
        body = [l for l in w.lines if not l.startswith('#')]
        self.assertEqual([l.split()[0] for l in body], ['A'])

    def test_write_connect_patches(self):
        w = _W()
        Molecule.write_connect_patches(_molecule(['A']), w, min_length=2)
        self.assertTrue(w.lines, 'chain A is built and has an interior loop')
        self.assertFalse([l for l in w.lines if ' B:' in l], w.lines)


if __name__ == '__main__':
    unittest.main()
