# Author: Cameron F. Abrams, <cfa22@drexel.edu>

"""
A Transform class for handling homogeneous coordinate transformations of segments in a molecular structure.
This class represents a transformation that can be applied to segments in an asymmetric unit,
including rotation and translation.
"""
import logging
logger = logging.getLogger(__name__)
import numpy as np

from pidibble.pdbrecord import PDBRecord, PDBRecordList
from pidibble.pdbparse import get_symm_ops
from pydantic import Field
from typing import ClassVar

from .chainidmanager import ChainIDManager
from ..util.coord import build_tmat, apply_tmat, kabsch
from ..core.baseobj import BaseObj, BaseObjList

class Transform(BaseObj):
    """
    A class for handling transformations of segments in a molecular structure.
    This class represents a transformation that can be applied to segments
    in an asymmetric unit, including rotation and translation.

    This method used the :func:`pidibble.pdbparse.get_symm_ops` function to extract the rotation matrix and translation vector from a PDB record.
    It constructs a 4 x 4 transformation matrix from these components.
    """

    _required_fields = {'index', 'tmat', 'applies_chainIDs'}
    _optional_fields = {'chainIDmap', 'segname_by_type_map'}

    index: int = Field(..., description="Index of the transformation")
    tmat: np.ndarray = Field(..., description="4 x 4 transformation matrix")
    applies_chainIDs: list[str] = Field(..., description="List of chain IDs to which this transformation applies")
    chainIDmap: dict[str, str] | None = Field(None, description="Mapping of chain IDs for the transformation")
    segname_by_type_map: dict[str, str] | None = Field(None, description="Mapping of segment names by type for the transformation")

    _count: ClassVar[int] = 0

    @classmethod
    def _adapt(cls, *args, **kwargs) -> dict:
        """
        Adapts the input to a dictionary format suitable for Transform instantiation.
        This method is used to convert various input types into a dictionary of parameters.
        """

        if args and isinstance(args[0], PDBRecord):
            ba_record = args[0]
            RotMat, TransVec = get_symm_ops(ba_record)
            tmat = build_tmat(RotMat, TransVec)
            # mmCIF assemblies: prefer the raw label asym_id_list (`header_label`), which
            # matches pestifer's label-primary chain identity. pidibble's `header` is the
            # author-mapped list (correct for PDB, which has no label chains), but it
            # collapses the many label chains onto fewer author chains and would leave
            # non-protein label chains (waters/ions/glycans) unremapped in assembly copies.
            if hasattr(ba_record, 'header_label'):
                applies_chainIDs = ba_record.header_label
            elif hasattr(ba_record, 'header'):
                applies_chainIDs = ba_record.header
            else:
                applies_chainIDs = []
            input_dict = dict(index=Transform._count, 
                              tmat=tmat, 
                              applies_chainIDs=applies_chainIDs)
            Transform._count += 1
            return input_dict
        elif args and isinstance(args[0], np.ndarray):
            rot = args[0]
            trans = args[1] if len(args) > 1 else np.zeros(3, dtype=float)
            if rot.shape != (3, 3):
                raise ValueError(f'Rotation matrix must be 3x3, got {rot.shape}')
            tmat = build_tmat(rot, trans)
            input_dict = dict(index=Transform._count, 
                              tmat=tmat, applies_chainIDs=[])
            Transform._count += 1
            return input_dict
        return super()._adapt(*args, **kwargs)
        
    @classmethod
    def identity(cls):
        """
        Creates an identity transformation.
        This method returns a Transform object with an identity transformation matrix and no chain ID mappings.
        """
        tmat = np.identity(4, dtype=float)
        input_dict = dict(index=cls._count, tmat=tmat, applies_chainIDs=[])
        cls._count += 1
        return cls(**input_dict)

    @classmethod
    def superpose(cls, mobile, ref) -> tuple["Transform", float]:
        """
        Build the transform that least-squares superposes ``mobile`` onto ``ref`` (Kabsch).

        This is the numpy replacement for VMD's ``measure fit``: the returned Transform, applied
        to ``mobile`` via :meth:`apply`, carries it onto ``ref``.

        Parameters
        ----------
        mobile : numpy.ndarray or AtomList
            Source points as an ``(N, 3)`` array, or any object exposing an ``(N, 3)`` ``coords``.
        ref : numpy.ndarray or AtomList
            Row-aligned target points, same accepted forms as ``mobile``.

        Returns
        -------
        transform : Transform
            The rigid-body transform mapping ``mobile`` onto ``ref``.
        rmsd : float
            RMSD after the optimal superposition.
        """
        mob = mobile.coords if hasattr(mobile, 'coords') else mobile
        rf = ref.coords if hasattr(ref, 'coords') else ref
        R, t, rmsd = kabsch(mob, rf)
        return cls(R, t), rmsd

    def apply(self, target):
        """
        Apply this transformation to coordinates.

        This is the numpy equivalent of VMD's ``$sel move {tmat}``.

        Parameters
        ----------
        target : numpy.ndarray or AtomList
            Either a point ``(3,)`` / points ``(N, 3)`` array, returned transformed without
            mutating the input; or an :class:`~pestifer.molecule.atom.AtomList` (anything with a
            writable ``coords`` property), whose atom positions are overwritten in place.

        Returns
        -------
        numpy.ndarray or AtomList
            The transformed array (for array input), or ``target`` itself (mutated in place).
        """
        if isinstance(target, np.ndarray):
            return apply_tmat(self.tmat, target)
        if hasattr(target, 'coords'):
            target.coords = apply_tmat(self.tmat, target.coords)
            return target
        return apply_tmat(self.tmat, np.asarray(target, dtype=float))

    def set_chainIDmap(self, chainIDmap: dict[str, str]):
        """
        Sets the chain ID mapping for the transformation.
        
        Parameters
        ----------
        chainIDmap : dict
            A dictionary mapping original chain IDs to new chain IDs.
        """
        self.chainIDmap = chainIDmap

    def is_identity(self):
        """
        Checks if the transformation is an identity transformation.
        An identity transformation is one where the transformation matrix is
        an identity matrix and the translation vector is zero.
        
        Returns
        -------
        bool
            True if the transformation is an identity transformation, False otherwise.
        """
        return np.array_equal(np.identity(4,dtype=float), self.tmat)

    def includes(self, *labels) -> bool:
        """
        Report whether this image is built from the named asymmetric-unit chain or segment.

        ``chainIDmap`` is generated by :meth:`generate_chainIDmap` from ``applies_chainIDs``
        (plus resolved daughters and structured glycan segnames), so when it is non-empty it
        names *exactly* the A.U. chains this image consists of -- it is authoritative, not
        advisory.  A biological assembly that selects a subset of the A.U. therefore omits the
        unselected chains from every transform's map, and a consumer that falls back to the
        A.U. name for an unmapped label (``chainIDmap.get(x, x)``) silently builds material the
        assembly excludes.

        An *empty* map carries no information -- no assembly is active, or the map has not been
        generated yet -- so every label is taken to belong.

        Parameters
        ----------
        *labels : str
            Candidate A.U. labels for one piece of structure, most specific first, e.g. a
            segment's ``segname`` and its ``chainID``.  Glycan segments are mapped under their
            structured segname (``AG01``) while their ``chainID`` is the parent protein chain,
            and either naming is sufficient.

        Returns
        -------
        bool
            True if this image contains the named structure.
        """
        chainIDmap = self.chainIDmap or {}
        if not chainIDmap:
            return True
        return any(label in chainIDmap for label in labels if label)

    def register_mapping(self, segtype, chainID, seglabel):
        """
        Registers a mapping of segment type to chain ID and segment label.
        This method updates the `segname_by_type_map` attribute with the provided
        segment type, chain ID, and segment label.

        Parameters
        ----------
        segtype : str
            The type of the segment (e.g., 'protein', 'nucleic').
        chainID : str
            The chain ID associated with the segment.
        seglabel : str
            The label for the segment.
        """
        if not self.segname_by_type_map:
            self.segname_by_type_map = {}
        if not segtype in self.segname_by_type_map:
            self.segname_by_type_map[segtype] = {}
        self.segname_by_type_map[segtype][chainID] = seglabel

    def write_TcL(self):
        """
        Generates a Tcl command string that represents the transformation.
        This method constructs a string that can be used in a Tcl script to apply
        the transformation to a segment in VMD.

        Returns
        -------
        str
            A string containing the Tcl command to apply the transformation.
        """
        retstr=r'{ '
        for i in range(4):
            retstr+=r'{ '
            for j in range(4):
               retstr+='{} '.format(self.tmat[i][j])
            retstr+=r' } '
        retstr+=r' }'
        return retstr
    
    def __eq__(self,other):
        """
        Checks if this Transform instance is equal to another Transform instance.
        Two Transform instances are considered equal if their transformation matrices are the same.
        
        Parameters
        ----------
        other : Transform
            The other Transform instance to compare with.

        Returns
        -------
        bool
            True if the transformation matrices are equal, False otherwise.
        """
        return np.array_equal(self.tmat, other.tmat)

    def generate_chainIDmap(self, auChainIDs: list[str], daughters: dict, CM: ChainIDManager,
                            glycan_segment_parents: dict | None = None):
        """
        Generates a mapping of chain IDs for the transformation.
        This method creates a mapping of chain IDs that this transformation applies to,
        based on the asymmetric unit's chain IDs and the daughters of segments.
        If the transformation is an identity transformation, it applies a "thru map" to the chain IDs.
        Otherwise, it generates a new mapping for the chain IDs.

        Parameters
        ----------
        auChainIDs : list
            The list of chain IDs in the asymmetric unit.
        daughters : dict
            A dictionary mapping parent segment IDs to their daughter segment IDs.
        CM : ChainIDManager
            The ChainIDManager instance used to manage chain IDs.
        glycan_segment_parents : dict, optional
            Maps glycan segname → parent protein chainID (e.g. 'AG01' → 'A').
            Used to generate structured image segnames (e.g. AG01→CG01 when A→C).
        """
        glycan_segment_parents = glycan_segment_parents or {}
        applies_to=self.applies_chainIDs[:]
        for d,v in daughters.items():
            if d in self.applies_chainIDs:
                applies_to.extend(v)
        logger.debug(f'Transform applies to {applies_to}')
        if self.is_identity():
            logger.debug(f'Identity transform gets a thru map applied to {applies_to}')
            self.chainIDmap = CM.thru_map(auChainIDs, applies_to)
        else:
            logger.debug(f'Transform gets a new map applied to {applies_to}')
            self.chainIDmap = CM.generate_next_map(auChainIDs, applies_to)
        # Add structured glycan segname mappings: AG01→CG01 when A→C.
        # Only for glycans whose parent chain this transform applies to: a glycan of an excluded
        # chain used to map to itself here, which includes() then read as "in this image", so the
        # glycan was built without its protein (twice, under one name, if several images did it).
        for glycan_seg, parent_chain in glycan_segment_parents.items():
            if parent_chain not in self.chainIDmap:
                continue
            new_parent = self.chainIDmap[parent_chain]
            suffix = glycan_seg[len(parent_chain):]  # e.g. 'G01' from 'AG01'
            self.chainIDmap[glycan_seg] = new_parent + suffix
        if glycan_segment_parents:
            logger.debug(f'Glycan segname mappings added: '
                         f'{ {k: self.chainIDmap[k] for k in glycan_segment_parents if k in self.chainIDmap} }')

class TransformList(BaseObjList[Transform]):
    """
    A class for handling lists of Transform objects.
    This class inherits from AncestorAwareObjList and provides methods to manage
    collections of Transform instances.
    """

    def describe(self):
        return f'<TransformList: {len(self)} items>'

    def __init__(self, initlist: list[Transform] | PDBRecordList = [], *args, **kwargs):
        if isinstance(initlist, PDBRecordList):
            # If the first argument is a PDBRecordList, convert it to a list of Transform objects
            initlist = [Transform(x) for x in initlist]
        super().__init__(initlist)

    @classmethod
    def identity(cls, length: int = 1):
        """
        Creates a TransformList containing a `length` identity transformations.
        """
        return cls([Transform.identity() for _ in range(length)])

