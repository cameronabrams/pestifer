import unittest
from pestifer.psfutil.psfbond import PSFBond
from pestifer.psfutil.psfangle import PSFAngle
from pestifer.psfutil.psfdihedral import PSFDihedral


class TestPSFTopoelements(unittest.TestCase):

    def test_psf_bond_eq(self):
        b1 = PSFBond([1, 2])
        b2 = PSFBond([2, 1])
        self.assertEqual(b1, b2)

    def test_psf_angle_eq(self):
        a1 = PSFAngle([1, 2, 3])
        a2 = PSFAngle([3, 2, 1])
        self.assertEqual(a1, a2)

    def test_psf_dihedral_eq(self):
        d1 = PSFDihedral([1, 2, 3, 4])
        d2 = PSFDihedral([4, 3, 2, 1])
        self.assertEqual(d1, d2)



class TestValidateImage(unittest.TestCase):
    """``validate_image`` compared the Frobenius norm of ALL point offsets to a per-axis half
    box, so a compact element in a box only a little wider than it, or a long box axis,
    was judged by the wrong quantity.  It is a per-point, per-axis test."""

    def _bond(self, P):
        import numpy as np
        b = PSFBond([1, 2])
        b.P = np.array(P, dtype=float)
        b.COM = b.P.mean(axis=0)
        return b

    def test_each_axis_is_tested_against_its_own_half_box(self):
        import numpy as np
        box = np.diag([10.0, 10.0, 10.0])
        # each atom is 4 A from the COM along x: within half the box (5 A) per axis, while the
        # Frobenius norm of the two offsets is sqrt(32) = 5.66
        self.assertTrue(self._bond([[0, 0, 0], [8, 0, 0]]).validate_image(box))
        # 6 A from the COM along x: a wrapped bond, in two images
        self.assertFalse(self._bond([[0, 0, 0], [12, 0, 0]]).validate_image(box))


class TestAngleListWithSegtypeFilter(unittest.TestCase):
    """With ``topology_segtypes`` set, ``PSFAngleList`` built PSFBond objects from atom triples."""

    def test_filtered_angles_are_angles(self):
        from pestifer.psfutil.psfangle import PSFAngleList
        from pestifer.psfutil.psftopoelement import LineList
        lines = LineList(['         1         2         3         2         3         4'])
        angles = PSFAngleList(lines, include_serials=[True, True, True, True])
        self.assertEqual(len(angles), 2)
        for a in angles:
            self.assertIsInstance(a, PSFAngle)
        self.assertEqual((angles[1].serial1, angles[1].serial2, angles[1].serial3), (2, 3, 4))
