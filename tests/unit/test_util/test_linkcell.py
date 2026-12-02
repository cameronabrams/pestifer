from pestifer.util.linkcell import Linkcell
from pestifer.util.util import cell_from_xsc
import unittest
import numpy as np

class TestLinkcell(unittest.TestCase):
    def test_linkcell_create(self):
        box,orig=cell_from_xsc('test.xsc')
        sidelengths=np.diagonal(box)
        ll=orig-0.5*sidelengths
        ur=orig+0.5*sidelengths
        LC=Linkcell(np.array([ll,ur]),10.0)
        self.assertEqual(LC.cells_per_dim[0],8)
        self.assertEqual(LC.cells_per_dim[1],8)
        self.assertEqual(LC.cells_per_dim[2],11)

    def test_wrap(self):
        box=np.array([[100,0,0],[0,100,0],[0,0,100]],dtype=float)
        orig=np.array([0,0,0],dtype=float)
        sidelengths=np.diagonal(box)
        ll=orig-0.5*sidelengths
        ur=orig+0.5*sidelengths
        LC=Linkcell(np.array([ll,ur]),10.0)
        p=np.array([-52,-52,-52])
        pp,bl=LC.wrap_point(p)
        self.assertEqual(pp[0],48)
        self.assertEqual(pp[1],48)
        self.assertEqual(pp[2],48)
        self.assertEqual(bl[0],1)
    
    def test_linkcell_indexing(self):
        box=np.array([[100,0,0],[0,100,0],[0,0,100]],dtype=float)
        orig=np.array([0,0,0],dtype=float)
        sidelengths=np.diagonal(box)
        ll=orig-0.5*sidelengths
        ur=orig+0.5*sidelengths
        LC=Linkcell(np.array([ll,ur]),10.0)
        for p in np.random.random(3000).reshape(1000,3)*(100)-52:
            c=LC.cellndx_of_point(p)
            lc=LC.ldx_of_cellndx(c)
            cc=LC.cellndx_of_ldx(lc)
            # logger.debug(f'{c} {lc} {cc}')
            assert all(c==cc)
    def test_wrap_point_raises_on_nonfinite_coordinates(self):
        """NaN coordinates used to call exit(-1), terminating pestifer with only a DEBUG line;
        an infinite one never left the wrapping loop."""
        LC = Linkcell(np.array([[0, 0, 0], [100, 100, 100]], dtype=float), 10.0)
        with self.assertRaises(ValueError):
            LC.wrap_point(np.array([np.nan, 1.0, 1.0]))
        with self.assertRaises(ValueError):
            LC.wrap_point(np.array([1.0, np.inf, 1.0]))

    def test_searchlist_has_no_duplicate_cells(self):
        """With fewer than three cells along a dimension the -1 and +1 neighbors wrap to the
        same cell; the search list repeated it, so every pair in it was tested twice."""
        for side, cutoff in ((25.0, 10.0), (15.0, 10.0), (40.0, 10.0)):
            LC = Linkcell(np.array([[0, 0, 0], [side, side, side]], dtype=float), cutoff)
            nc = int(LC.cells_per_dim[0])
            for i in range(int(LC.ncells)):
                sl = LC.ldx_searchlist_of_ldx(i)
                with self.subTest(nc=nc, i=i):
                    self.assertEqual(len(sl), len(set(sl)))
                    self.assertEqual(len(sl), min(nc, 3) ** 3)
                    self.assertIn(i, sl)

    # def test_populate(self):
    #     box,orig=cell_from_xsc('test.xsc')
    #     sidelengths=np.diagonal(box)
    #     ll=orig-0.5*sidelengths
    #     ur=orig+0.5*sidelengths
    #     LC=Linkcell(np.array([ll,ur]),10.0,atidxlabel=None)
    #     coorddf=coorddf_from_pdb('test')
    #     self.assertFalse(coorddf.isnull().values.any())
    #     LC.populate(coorddf,ncpu=os.cpu_count())
    #     self.assertEqual(np.round(LC.avg_cell_pop,0),109.0)
    #     self.assertTrue('linkcell_idx' in coorddf)

