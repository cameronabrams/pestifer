# Author: Cameron F. Abrams <cfa22@drexel.edu>.
""" 
Some calculations based on atom coordinates
"""
import logging
import re

import numpy as np
import pandas as pd

from pidibble.pdbparse import PDBParser

from ..core.labels import Labels

logger = logging.getLogger(__name__)

def lawofcos(a: np.ndarray, b: np.ndarray) -> float:
    """
    return the cosine of the angle defined by vectors a and b if they share a vertex (the LAW OF COSINES)

    Parameters
    ----------
    a : np.ndarray
        First vector
    b : np.ndarray
        Second vector
    """
    return np.dot(a, b) / np.sqrt(np.dot(a, a) * np.dot(b, b))

def build_tmat(RotMat: np.ndarray, TransVec: np.ndarray) -> np.ndarray:
    """
    Builds a 4 x 4 homogeneous transformation matrix 
    
    Parameters
    ----------
    RotMat: numpy.ndarray
        3 x 3 rotation matrix
    TransVec: numpy.ndarray
        translation vector
    """
    tmat = np.identity(4, dtype=float)
    for i in range(3):
        for j in range(3):
            tmat[i][j] = RotMat[i][j]
        tmat[i][3] = TransVec[i]
    return tmat

def apply_tmat(tmat: np.ndarray, coords: np.ndarray) -> np.ndarray:
    """
    Apply a 4 x 4 homogeneous transformation matrix to one or more points.

    This is the numpy equivalent of VMD's ``$sel move {tmat}``: each point ``p`` is mapped to
    ``R @ p + t`` where ``R`` is the upper-left 3 x 3 block of ``tmat`` and ``t`` its top-three
    translation column.  The input is not modified.

    Parameters
    ----------
    tmat : numpy.ndarray
        4 x 4 homogeneous transformation matrix.
    coords : numpy.ndarray
        A single point of shape ``(3,)`` or an ``(N, 3)`` array of points.

    Returns
    -------
    numpy.ndarray
        The transformed point(s), same shape as ``coords``.
    """
    tmat = np.asarray(tmat, dtype=float)
    pts = np.asarray(coords, dtype=float)
    single = pts.ndim == 1
    if single:
        pts = pts[None, :]
    out = pts @ tmat[:3, :3].T + tmat[:3, 3]
    return out[0] if single else out


def kabsch(mobile: np.ndarray, ref: np.ndarray) -> tuple[np.ndarray, np.ndarray, float]:
    """
    Least-squares rigid-body superposition of ``mobile`` onto ``ref`` (the Kabsch algorithm).

    Returns the rotation ``R`` and translation ``t`` that minimize the RMSD of
    ``R @ mobile[i] + t`` against ``ref[i]`` over all corresponding rows, together with that
    RMSD.  This reproduces VMD's ``measure fit $mobile $ref`` (whose returned matrix, applied
    via ``$sel move``, carries ``mobile`` onto ``ref``); build a 4 x 4 with
    :func:`build_tmat` (or ``Transform(R, t)``) to apply it.

    The reflection correction (using ``det`` of the covariance via the sign of ``det(V @ U^T)``)
    guarantees a proper rotation, never a mirror, even when the point sets are degenerate or
    nearly coplanar.

    Parameters
    ----------
    mobile : numpy.ndarray
        ``(N, 3)`` array of source points (moved onto ``ref``).
    ref : numpy.ndarray
        ``(N, 3)`` array of target points, row-aligned with ``mobile``.

    Returns
    -------
    R : numpy.ndarray
        3 x 3 proper-rotation matrix.
    t : numpy.ndarray
        Length-3 translation vector.
    rmsd : float
        Root-mean-square deviation after the optimal superposition.
    """
    P = np.asarray(mobile, dtype=float)
    Q = np.asarray(ref, dtype=float)
    if P.shape != Q.shape or P.ndim != 2 or P.shape[1] != 3:
        raise ValueError(f'kabsch expects two matching (N, 3) arrays, got {P.shape} and {Q.shape}')
    if P.shape[0] == 0:
        raise ValueError('kabsch needs at least one point')
    p0 = P.mean(axis=0)
    q0 = Q.mean(axis=0)
    Pc = P - p0
    Qc = Q - q0
    H = Pc.T @ Qc
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    t = q0 - R @ p0
    rmsd = float(np.sqrt(np.mean(np.sum((Pc @ R.T - Qc) ** 2, axis=1))))
    return R, t, rmsd


def orient_peptide_fusion(donor_coords, donor_N, donor_CA, base_C, base_CA, base_O,
                          bond_length=1.33):
    """
    Rigid-body orient a donor domain so its first-residue amide N forms an ideal peptide bond
    with a base chain's C-terminal carbonyl.

    This is the numpy port of the Cfusion presegment orientation (formerly VMD/Tcl): place the
    donor's N at the sp2-planar amide site ``bond_length`` off the base carbonyl C (bisecting away
    from the base CA and O), then rotate the whole donor about that N so its first N->CA points
    along the new C-N bond -- an extended, non-backfolded junction that relaxes in minimization.

    Parameters
    ----------
    donor_coords : numpy.ndarray
        ``(N, 3)`` coordinates of every donor atom to be moved.
    donor_N, donor_CA : array-like
        Coordinates of the donor's first-fused-residue N and CA (pre-move).
    base_C, base_CA, base_O : array-like
        Coordinates of the base attachment residue's C, CA, and O.
    bond_length : float, optional
        Ideal C-N peptide bond length in angstroms (default 1.33).

    Returns
    -------
    numpy.ndarray
        The transformed ``(N, 3)`` donor coordinates (input not modified).
    """
    def _unit(v):
        v = np.asarray(v, dtype=float)
        n = np.linalg.norm(v)
        return v / n if n else v

    base_C = np.asarray(base_C, dtype=float)
    donor_N = np.asarray(donor_N, dtype=float)
    donor_CA = np.asarray(donor_CA, dtype=float)
    # sp2-planar bisector off the carbonyl C, pointing away from CA and O
    dirN = _unit(-(_unit(base_CA - base_C) + _unit(base_O - base_C)))
    Nideal = base_C + bond_length * dirN
    coords = np.asarray(donor_coords, dtype=float) + (Nideal - donor_N)
    # rotate the donor N->CA onto the new C->N bond axis (translation-invariant directions)
    u = _unit(donor_CA - donor_N)
    v = _unit(Nideal - base_C)
    axis = np.cross(u, v)
    if np.linalg.norm(axis) > 1.0e-6:
        c = float(np.clip(np.dot(u, v), -1.0, 1.0))
        ang = np.degrees(np.arccos(c))
        coords = rotate_points_about_axis(coords, Nideal, axis, ang)
    return coords


def dihedral_degrees(p0, p1, p2, p3):
    """
    Signed dihedral angle, in degrees in (-180, 180], of the points p0-p1-p2-p3.

    The sign follows the IUPAC convention, which is also VMD's ``measure dihed`` and the one
    CHARMM internal coordinates use: looking down p1->p2, a clockwise turn from p0 to p3 is
    positive.  Each argument is a (3,) point or an (n, 3) array of points, in which case the
    result is an (n,) array, one angle per row.  This is pestifer's one dihedral routine;
    :func:`measure_dihedral`, :func:`pestifer.psfutil.loop_ccd.dihedral_deg` and the stereo
    and isomer checkers all call it.
    """
    p0, p1, p2, p3 = (np.asarray(p, dtype=float) for p in (p0, p1, p2, p3))
    b0, b1, b2 = p0 - p1, p2 - p1, p3 - p2
    b1 = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - np.sum(b0 * b1, axis=-1, keepdims=True) * b1
    w = b2 - np.sum(b2 * b1, axis=-1, keepdims=True) * b1
    x = np.sum(v * w, axis=-1)
    y = np.sum(np.cross(b1, v) * w, axis=-1)
    return np.degrees(np.arctan2(y, x))


def measure_dihedral(a1, a2, a3, a4):
    """
    Measure dihedral angle IN RADIANS of a1->a2--a3->a4, in the IUPAC/VMD/CHARMM sign
    convention (see :func:`dihedral_degrees`).

    An earlier version returned the opposite sign, so its one caller,
    :func:`pestifer.objs.link.ic_reference_closest`, compared measured values against CHARMM IC
    reference values of the other sign; it also returned pi for a cis (0 degree) quartet, 0 for
    a 90 degree one, and raised on integer coordinates.

    Parameters
    ----------
    a1, a2, a3, a4: Atom
       Atom objects with x, y, z attributes

    Returns
    -------
    float
         Dihedral angle in radians between the four atoms a1, a2, a3, a4, in (-pi, pi].
    """
    pts = [(a.x, a.y, a.z) for a in (a1, a2, a3, a4)]
    return float(np.radians(dihedral_degrees(*pts)))


def positionN(res, tmat):
    """
    Given residue res, calculate the nominal position of the amide nitrogen
    in the next residue based on the positions of CA, C, and O.
       
    Parameters
    ----------
    res: Residue
       Residue object with atoms CA, C, and O (or OT1)
    tmat: numpy.ndarray
       4x4 homogeneous transformation matrix

    Returns
    -------
    numpy.ndarray
        Coordinates of the N atom, shape (3,).
    """
    CA = res.atoms.get(lambda x: x.name == 'CA')
    C = res.atoms.get(lambda x: x.name == 'C')
    O = res.atoms.get(lambda x: x.name == 'O')
    if not O:
        logger.debug(f'Is this a C-terminus?')
        O = res.atoms.get(lambda x: x.name == 'OT1')
    rCA = np.dot(tmat, np.array([CA.x, CA.y, CA.z, 1.0]))[:3]
    rC = np.dot(tmat, np.array([C.x, C.y, C.z, 1.0]))[:3]
    rO = np.dot(tmat, np.array([O.x, O.y, O.z, 1.0]))[:3]
    R21 = rC - rCA
    r21 = R21 / np.linalg.norm(R21)
    R32 = rO - rC
    r32 = R32 / np.linalg.norm(R32)
    c = np.cross(r21, r32)
    mat = np.array([c, r21, r32])
    b = np.array([0, -np.cos(np.pi / 180.0 * 114.44), np.cos(np.pi / 180.0 * 123.04)])
    amat = np.linalg.inv(mat)
    rnd = np.dot(amat, b)
    rN = rC + rnd * 1.355
    R34 = rC - rN
    logger.debug(f'positionN: C-N bond length {np.linalg.norm(R34):.4f}')
    return rN

def coorddf_from_pdb(pdb, segtypes=False):
    """
    Read a PDB file and return a DataFrame with atom coordinates and other information.

    Parameters
    ----------
    pdb : str
        Path to the PDB file.
    segtypes : bool, optional
        If True, include segment types in the DataFrame. Default is False.

    Returns
    -------
    pd.DataFrame
        DataFrame with atom coordinates and other information.
    """
    p=PDBParser(filepath=pdb).parse()
    atlist=p.parsed['ATOM']+p.parsed.get('HETATM',[])
    serial = [x.serial for x in atlist]
    name = [x.name for x in atlist]
    x = [x.x for x in atlist]
    y = [x.y for x in atlist]
    z = [x.z for x in atlist]
    alt = [x.altLoc for x in atlist]
    resname = [x.residue.resName for x in atlist]
    resid = [x.residue.seqNum for x in atlist]
    chain = [x.residue.chainID for x in atlist]
    ins = [x.residue.iCode for x in atlist]
    basedict = {'name': name, 'x': x, 'y': y, 'z': z, 'resname': resname, 'resid': resid, 'chain': chain, 'altloc': alt, 'insertion': ins}
    if segtypes:
        basedict['segtype'] = [Labels.segtype_of_resname[x] for x in resname]
    return pd.DataFrame(basedict, index=serial)

def mic_shift(point, ref, box):
    """
    Given a point, a reference point, and a box, return the point shifted
    into the periodic box defined by the reference point.

    Parameters
    ----------
    point : np.ndarray
        The point to be shifted, as a 3-element array.
    ref : np.ndarray
        The reference point, as a 3-element array.
    box : np.ndarray
        The box dimensions, as a 3x3 array where each row is a basis vector
        defining the periodic box.
    """
    hbox = np.diagonal(box) / 2
    cpoint = point.copy()
    d = cpoint - ref
    boxlengths = np.zeros(3, dtype=int)
    for i in range(3):
        while d[i] < -hbox[i]:
            cpoint[i] += box[i][i]
            d = cpoint - ref
            boxlengths[i] += 1
        while d[i] >= hbox[i]:
            cpoint[i] -= box[i][i]
            d = cpoint - ref
            boxlengths[i] -= 1
    return cpoint, boxlengths


def rotate_points_about_axis(points, pivot, axis, degrees):
    """Rotate ``points`` (N x 3) by ``degrees`` about the line through ``pivot`` along
    ``axis`` (right-handed).  Returns the rotated points; the input is not modified."""
    axis = np.asarray(axis, dtype=float)
    n = np.linalg.norm(axis)
    if n == 0.0:
        return np.array(points, dtype=float)
    k = axis / n
    theta = np.radians(degrees)
    c, s = np.cos(theta), np.sin(theta)
    p = np.asarray(points, dtype=float) - pivot
    # Rodrigues' rotation formula, vectorized over rows of p
    kxp = np.cross(np.broadcast_to(k, p.shape), p)
    kdotp = p @ k
    rotated = p * c + kxp * s + np.outer(kdotp, k) * (1.0 - c)
    return rotated + pivot


class PDBSerialDecoder:
    """Decode the atom-serial field (columns 7-11) of successive ATOM/HETATM records.

    VMD and psfgen write serials up to 99999 in decimal and larger ones in **hexadecimal**
    (100000 is ``186a0``), then ``*****`` past 0xfffff = 1,048,575.  ``int(line[6:11])`` reads a
    hex serial made only of digits as decimal -- atom 100096 is written ``18700`` and comes back
    as atom 18700 -- and raises on one with a letter.  On a 138,488-atom example-17 system an
    identity rewrite through that parse moved 3,300 atoms by up to 142 A (2026-10-25).

    The format cannot be decoded one line at a time, since ``18700`` is valid in both bases, so
    this is stateful: call it on **every** ATOM/HETATM record, in file order, before filtering.
    Once a serial reaches 99999 the rest are hex; a ``*****`` serial is the previous one plus one.
    """

    def __init__(self):
        self.prev = None

    def __call__(self, line: str):
        field = line[6:11].strip()
        if not field or set(field) == {'*'}:
            serial = self.prev + 1 if self.prev is not None else None
        elif self.prev is not None and self.prev >= 99999:
            serial = int(field, 16)
        else:
            try:
                serial = int(field)
            except ValueError:
                serial = int(field, 16)   # a file whose first records are already past 99999
        self.prev = serial
        return serial


def pdb_replace_coords(src_pdb, out_pdb, coords, row_of_serial):
    """Write ``out_pdb`` identical to ``src_pdb`` except that every ATOM/HETATM record's
    x/y/z columns are replaced with ``coords[row_of_serial[serial]]``.

    ``coords`` is an (Natoms x 3) array; ``row_of_serial`` maps a PDB atom serial to its row.
    Records whose serial is absent from the map are copied verbatim.  Non-coordinate columns
    are preserved byte-for-byte, so the result stays congruent with the companion PSF.
    """
    with open(src_pdb) as fh:
        lines = fh.readlines()
    out = []
    serial_of = PDBSerialDecoder()
    for line in lines:
        if line.startswith(('ATOM', 'HETATM')):
            serial = serial_of(line)
            row = row_of_serial.get(serial) if serial is not None else None
            if row is not None:
                x, y, z = coords[row]
                line = f'{line[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{line[54:]}'
        out.append(line)
    with open(out_pdb, 'w') as fh:
        fh.writelines(out)


# a coordinate written by psfgen/VMD as %8.3f -- exactly three decimals.  occupancy/beta are
# %6.2f (two decimals) so they never match, which is what lets us pick out x/y/z unambiguously.
_COORD3 = re.compile(r'-?\d+\.\d{3}(?!\d)')


def standardize_pdb_columns(pdb_in, pdb_out=None):
    """Re-anchor every ATOM/HETATM record's x/y/z into the standard PDB coordinate columns
    (31-54, i.e. ``[30:54]``), returning the number of records that had to be shifted.

    psfgen's ``writepdb`` emits CHARMM residue names verbatim, and carbohydrate names such as
    ``BGLCNA``/``ANE5AC`` are six characters -- two more than the four-column PDB resName field.
    That overflow pushes the chainID, resSeq, and *coordinate* columns right by a few characters,
    so a downstream fixed-column reader (VMD's own PDB reader, or :func:`coorddf_from_pdb`) reads
    the wrong substring and silently corrupts the glycan coordinates (and the corruption becomes
    permanent the moment such a reader rewrites the file).  This pass finds the coordinate triplet
    by value (the only three-decimal fields on the line) and rewrites the record with the triplet
    back in columns 31-54, leaving the (still-wide) name/resid portion and the trailing
    occupancy/beta/segname columns intact.  Records already in standard columns are unchanged, so
    it is a safe no-op on well-formed PDBs and idempotent.

    Parameters
    ----------
    pdb_in : str
        Path to the PDB to standardize.
    pdb_out : str, optional
        Where to write the result; defaults to ``pdb_in`` (in-place).
    """
    if pdb_out is None:
        pdb_out = pdb_in
    with open(pdb_in) as fh:
        lines = fh.readlines()
    out = []
    shifted = 0
    for line in lines:
        if line.startswith(('ATOM', 'HETATM')):
            m = list(_COORD3.finditer(line))
            if len(m) >= 3:
                prefix = line[:m[0].start()].rstrip()
                suffix = line[m[2].end():]
                if len(prefix) > 30:
                    # only a resName of 8+ chars could do this; keep coords parseable rather
                    # than let them spill, and flag it since it means truncating identity columns
                    logger.warning(f'standardize_pdb_columns: prefix >30 cols, truncating: {prefix!r}')
                    prefix = prefix[:30]
                x, y, z = (float(mm.group()) for mm in m[:3])
                newline = f'{prefix:<30}{x:8.3f}{y:8.3f}{z:8.3f}{suffix}'
                if newline != line:
                    shifted += 1
                line = newline
        out.append(line)
    with open(pdb_out, 'w') as fh:
        fh.writelines(out)
    if shifted:
        logger.debug(f'standardize_pdb_columns: re-anchored {shifted} record(s) in {pdb_out}')
    return shifted