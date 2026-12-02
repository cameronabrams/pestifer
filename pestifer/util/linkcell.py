# Author: Cameron F. Abrams, <cfa22@drexel.edu>
""" 
Custom link-cell algorithm for pair-wise searches in 3D space
The :class:`Linkcell` object is used by the :class:`RingCheck algorithm <pestifer.tasks.ringcheck.RingCheckTask>` to detect pierced rings
"""
import logging

import numpy as np

from itertools import product

logger = logging.getLogger(__name__)

class Linkcell:
    """ 
    A class for implementing the link-cell algorithm for pairwise distance calculations in 3D space.
    
    Parameters
    ----------
    corners : np.ndarray, optional
        A 2x3 array defining the lower left and upper right corners of the simulation box in Angstroms. Default is a box from (0,0,0) to (100,100,100).
    cutoff : float, optional
        The cutoff distance for the link-cell algorithm in Angstroms. Default is 10.0.
    atidxlabel : str, optional
        The label for the atom index in the link-cell structure. Default is 'serial'.
    atposlabel : list, optional
        A list of labels for the atom positions in the link-cell structure. Default is ['x', 'y', 'z'].
    """
    def __init__(self, corners: np.ndarray = np.array([[0, 0, 0], [100, 100, 100]], dtype=float), 
                       cutoff: float = 10.0, atidxlabel: str = 'serial', 
                       atposlabel: list[str] = ['x', 'y', 'z']):
        self.cutoff = cutoff
        self.lower_left_corner, self.upper_right_corner = corners
        self.sidelengths = self.upper_right_corner - self.lower_left_corner
        self.atidxlabel = atidxlabel
        self.atposlabel = atposlabel
        # number of cells along x, y, and z directions
        self.cells_per_dim = np.floor(self.sidelengths / self.cutoff).astype(int)
        self.ncells = np.prod(self.cells_per_dim)
        # dimensions of one cell
        self.celldim = self.sidelengths / self.cells_per_dim
        logger.debug(f'Linkcell structure: {self.ncells} cells ({self.cells_per_dim}) size {self.celldim} A^3')

    def wrap_point(self, ri: np.ndarray):
        """
        Wraps point ri into the base periodic image

        Parameters
        ----------
        ri : np.ndarray
            A 3-element array representing the coordinates of the point to be wrapped.

        Returns
        -------
        tuple
            A tuple containing:
            
            - ``R``: The wrapped coordinates of the point.
            - ``box_lengths``: An array indicating how many times the point was wrapped in each dimension.
        """
        if not np.all(np.isfinite(ri)):
            # a NaN or infinite coordinate cannot be wrapped (an infinite one would never leave
            # the loops below); this used to call exit(-1), killing pestifer with only a DEBUG line
            raise ValueError(f'non-finite coordinate {ri} in Linkcell.wrap_point')
        R = ri.copy()
        box_lengths = np.array([0, 0, 0], dtype=int)
        for i in range(3):
            while R[i] < self.lower_left_corner[i]:
                R[i] += self.sidelengths[i]
                box_lengths[i] += 1
            while R[i] >= self.upper_right_corner[i]:
                R[i] -= self.sidelengths[i]
                box_lengths[i] -= 1
        return R, box_lengths

    def cellndx_of_point(self, R: np.ndarray):
        """
        Returns the (i,j,k) cell index of point R

        Parameters
        ----------
        R : np.ndarray
            A 3-element array representing the coordinates of the point.

        Returns
        -------
        np.ndarray
            A 3-element array representing the (i,j,k) index of the cell containing the point R.
        """
        wrapR, bl = self.wrap_point(R)
        # logger.debug(f'{R} {wrapR}')
        wrapR -= self.lower_left_corner
        C = np.floor(wrapR * np.reciprocal(self.celldim)).astype(int)
        lowdim = (C < np.zeros(3).astype(int)).astype(int)  # will never happen if R is wrapped
        hidim = (C >= self.cells_per_dim).astype(int)  # could happen if exactly there
        if (any(lowdim) or any(hidim)):
            logger.warning(f'Warning: point {R} maps to out-of-bounds-cell {C} ({self.cells_per_dim})')
            logger.warning(f'lower-left: {self.lower_left_corner}')
            logger.warning(f'upper-right: {self.upper_right_corner}')
        C += lowdim
        C -= hidim
        return C

    def ldx_of_cellndx(self, C: np.ndarray):
        """
        Returns scalar index of cell with (i,j,k)-index C

        Parameters
        ----------
        C : np.ndarray
            A 3-element array representing the (i,j,k) index of the cell

        Returns
        -------
        int
            The scalar index of the cell with (i,j,k)-index C.
        """
        nc = self.cells_per_dim
        # logger.debug(f'{C} {nc}')
        # row-major scalar index: cx fastest (stride 1), cy stride nc[0], cz stride nc[0]*nc[1].
        # The cy stride MUST be nc[0] (not nc[1]); they coincide only for a square-lateral box, so
        # the old nc[1] silently broke the encode/decode round-trip for non-cubic cell grids.
        xc = C[2] * nc[0] * nc[1] + C[1] * nc[0] + C[0]
        return xc

    def cellndx_of_ldx(self, i: int):
        """
        Returns (i,j,k)-index of cell with scalar index i

        Parameters
        ----------
        i : int
            The scalar index of the cell.

        Returns
        -------
        np.ndarray
            A 3-element array representing the (i,j,k) index of the cell with scalar index i.
        """
        nc = self.cells_per_dim
        t1 = i // (nc[0] * nc[1])
        r1 = i - t1 * (nc[0] * nc[1])
        t2 = r1 // nc[0]          # cy stride is nc[0] (must match ldx_of_cellndx)
        t3 = r1 - t2 * nc[0]
        return np.array([t3, t2, t1])

    def ldx_searchlist_of_ldx(self, i: int):
        """
        Returns the list of cells to search around and including central cell i.

        Parameters
        ----------
        i : int
            The scalar index of the central cell.
        """
        # assert i!=-1
        C = self.cellndx_of_ldx(i)
        nc = self.cells_per_dim
        d = np.array([-1, 0, 1])
        searchlist = [self.ldx_of_cellndx(np.mod(C + p, nc)) for p in product(d, d, d)]
        assert i in searchlist
        # with fewer than 3 cells along a dimension, -1 and +1 wrap to the same cell (and with
        # 1, all 27 offsets coincide); each cell must be searched once, or every pair in it is
        # reported more than once
        return list(dict.fromkeys(searchlist))
