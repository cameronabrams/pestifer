# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""
A Link is a covalent bond between two residues in a protein structure.
"""
from __future__ import annotations

import logging

import numpy as np

from pidibble.pdbrecord import PDBRecord, PDBRecordDict
from pydantic import Field
from typing import ClassVar, TYPE_CHECKING

from .mutation import MutationList
from .resid import ResID

from ..core.baseobj import BaseObj, BaseObjList
from ..core.labels import Labels
from ..util.coord import measure_dihedral

if TYPE_CHECKING:
    from ..molecule.atom import Atom
    from ..molecule.residue import Residue, ResidueList
    from ..molecule.segment import Segment, SegmentList

from ..psfutil.psfpatch import PSFLinkPatch

from ..util.util import symmetry_str

logger = logging.getLogger(__name__)

class Link(BaseObj):
    """
    A class for handling covalent bonds between residues where at least one residue is non-protein
    """
    _required_fields = {'chainID1', 'resid1', 'name1',
                        'chainID2', 'resid2', 'name2'}

    _optional_fields = {'altloc1', 'altloc2', 'resname1', 'resname2', 'sym1', 'sym2', 'link_distance', 'segname1', 'segname2', 'residue1', 'residue2', 'atom1', 'atom2', 'empty', 'segtype1', 'segtype2', 'ptnr1_label_asym_id', 'ptnr2_label_asym_id', 'ptnr1_label_seq_id', 'ptnr2_label_seq_id', 'ptnr1_label_comp_id', 'ptnr2_label_comp_id', 'ptnr1_auth_asym_id', 'ptnr2_auth_asym_id', 'ptnr1_auth_seq_id', 'ptnr2_auth_seq_id', 'ptnr1_auth_comp_id', 'ptnr2_auth_comp_id','patchname','patchhead'}

    _attr_choices = {'patchhead': {1, 2}}

    chainID1: str = Field(..., description="Chain ID of the first residue in the link")
    resid1: ResID = Field(..., description="Residue ID of the first residue in the link")
    name1: str = Field(..., description="Name of the first atom in the link")
    chainID2: str = Field(..., description="Chain ID of the second residue in the link")
    resid2: ResID = Field(..., description="Residue ID of the second residue in the link")
    name2: str = Field(..., description="Name of the second atom in the link")
    """
    Required attributes for a Link object.
    These attributes must be provided when creating a Link object.

    - ``chainID1``: The chain ID of the first residue in the link.
    - ``resid1``: The residue ID of the first residue in the link.
    - ``name1``: The name of the first atom in the link.
    - ``chainID2``: The chain ID of the second residue in the link.
    - ``resid2``: The residue ID of the second residue in the link.
    - ``name2``: The name of the second atom in the link.
    """
    altloc1: str | None = Field(None, description="Alternate location identifier for the first atom")
    altloc2: str | None = Field(None, description="Alternate location identifier for the second atom")
    resname1: str | None = Field(None, description="Residue name of the first residue in the link")
    resname2: str | None = Field(None, description="Residue name of the second residue in the link")
    sym1: str | None = Field(None, description="Symmetry operator for the first residue")
    sym2: str | None = Field(None, description="Symmetry operator for the second residue")
    link_distance: float | None = Field(None, description="Distance between the two atoms in the link")
    segname1: str | None = Field(None, description="Segment name of the first residue")
    segname2: str | None = Field(None, description="Segment name of the second residue")
    residue1: "Residue" = Field(None, description="First residue object in the link")
    residue2: "Residue" = Field(None, description="Second residue object in the link")
    atom1: "Atom" = Field(None, description="First atom object in the link")
    atom2: "Atom" = Field(None, description="Second atom object in the link")
    empty: bool | None = Field(None, description="Indicates if the link is empty")
    segtype1: str | None = Field(None, description="Segment type of the first residue")
    segtype2: str | None = Field(None, description="Segment type of the second residue")
    ptnr1_label_asym_id: str | None = Field(None, description="Asym ID of the first partner in the link (mmCIF)")
    ptnr2_label_asym_id: str | None = Field(None, description="Asym ID of the second partner in the link (mmCIF)")
    ptnr1_label_seq_id: str | None = Field(None, description="Sequence ID of the first partner in the link (mmCIF)")
    ptnr2_label_seq_id: str | None = Field(None, description="Sequence ID of the second partner in the link (mmCIF)")
    ptnr1_label_comp_id: str | None = Field(None, description="Component ID of the first partner in the link (mmCIF)")
    ptnr2_label_comp_id: str | None = Field(None, description="Component ID of the second partner in the link (mmCIF)")
    ptnr1_auth_asym_id: str | None = Field(None, description="Author asym ID of the first partner in the link (mmCIF)")
    ptnr2_auth_asym_id: str | None = Field(None, description="Author asym ID of the second partner in the link (mmCIF)")
    ptnr1_auth_seq_id: str | None = Field(None, description="Author sequence ID of the first partner in the link (mmCIF)")
    ptnr2_auth_seq_id: str | None = Field(None, description="Author sequence ID of the second partner in the link (mmCIF)")
    ptnr1_auth_comp_id: str | None = Field(None, description="Author component ID of the first partner in the link (mmCIF)")
    ptnr2_auth_comp_id: str | None = Field(None, description="Author component ID of the second partner in the link (mmCIF)")
    patchname: str | None = Field(None, description="Name of the patch applied to the link")
    patchhead: int | None = Field(None, description="1 = residue1 is the first residue in the link, 2 = residue2 is the first residue in the link")

    """
    Optional attributes for a Link object.
    These attributes can be provided to modify the behavior of the link.
    - ``residue1``: The first residue object in the link.
    - ``residue2``: The second residue object in the link.
    - ``atom1``: The first atom object in the link.
    - ``atom2``: The second atom object in the link.
    - ``empty``: A boolean indicating if the link is empty.
    - ``segtype1``: The segment type of the first residue.
    - ``segtype2``: The segment type of the second residue.
    - ``ptnr1_label_asym_id``: The asym ID of the first partner in the link (mmCIF).
    - ``ptnr2_label_asym_id``: The asym ID of the second partner in the link (mmCIF).
    - ``ptnr1_label_seq_id``: The sequence ID of the first partner in the link (mmCIF).
    - ``ptnr2_label_seq_id``: The sequence ID of the second partner in the link (mmCIF).
    - ``ptnr1_label_comp_id``: The component ID of the first partner in the link (mmCIF).
    - ``ptnr2_label_comp_id``: The component ID of the second partner in the link (mmCIF).
    - ``ptnr1_auth_asym_id``: The author asym ID of the first partner in the link (mmCIF).
    - ``ptnr2_auth_asym_id``: The author asym ID of the second partner in the link (mmCIF).
    - ``ptnr1_auth_seq_id``: The author sequence ID of the first partner in the link (mmCIF).
    - ``ptnr2_auth_seq_id``: The author sequence ID of the second partner in the link (mmCIF).
    - ``ptnr1_auth_comp_id``: The author component ID of the first partner in the link (mmCIF).
    - ``ptnr2_auth_comp_id``: The author component ID of the second partner in the link (mmCIF).
    - ``patchname``: The name of the patch applied to the link.
    - ``patchhead``: 1 = residue1 is the first residue in the link, 2 = residue2 is the first residue in the link.
    """
    
    _yaml_header: ClassVar[str] = 'links'
    """
    YAML header for Link objects.
    This header is used to identify Link objects in YAML files.
    """

    _PDB_keyword: ClassVar[str] = 'LINK'
    """
    PDB keyword for Link objects.
    """

    _CIF_CategoryName: ClassVar[str] = 'struct_conn'
    """
    Name of the CIF category that contains information for Link objects.
    """
    _CIF_CategoryElementTypes: ClassVar[dict[str, set]] = {'conn_type_id': {'covale', 'metalc'}}
    """
    CIF category element types for Link objects; a CIF Category is effectively a list of dictionaries, and _CIF_CategoryElementTypes[keyname] is a set of values that are valid for that key, indicating the element is to be interpreted as a Link.
    """

    _objcat: ClassVar[str] = 'topol'
    """
    Category of the Link object.
    This categorization is used to group Link objects in the object manager.
    """

    _patch_atomnames: ClassVar[dict[str, list[str]]] = {
        'NGLA':['ND2','C1'],
        'NGLB':['ND2','C1'],
        'SGPA':['OG','C1'],
        'SGPB':['OG','C1'],
        'TGPA':['OG1','C1'],   # threonine's hydroxyl is OG1, not serine's OG
        'TGPB':['OG1','C1'],
        '11aa':['O1','C1'],
        '11ab':['O1','C1'],
        '11bb':['O1','C1'],
        '12aa':['O2','C1'],
        '12ab':['O2','C1'],
        '12ba':['O2','C1'],
        '12bb':['O2','C1'],
        '13aa':['O3','C1'],
        '13ab':['O3','C1'],
        '13ba':['O3','C1'],
        '13bb':['O3','C1'],
        '14aa':['O4','C1'],
        '14ab':['O4','C1'],
        '14ba':['O4','C1'],
        '14bb':['O4','C1'],
        '16AT':['O6','C1'],
        '16BT':['O6','C1'],
        'SA26AT':['O6','C2'],
        'SA28AA':['O8','C2'],
        'SA29AT':['O9','C2'],
        # partner order is the PRES's: residue 1 is the histidine (BOND 1NE2 2ZN, 1ND1 2ZN, 1NE2 2FE)
        'ZNHE':['NE2','ZN'],
        'ZNHD':['ND1','ZN'],
        'PHEM':['NE2','FE'],
    }
    """
    A dictionary mapping atom names to their corresponding CHARMM36 patch names.
    """

    @classmethod
    def _adapt(cls, *args, **kwargs) -> dict:
        """
        Adapts the input to a dictionary format suitable for Link instantiation.
        This method is used to convert various input types into a dictionary of parameters.
        """
        if args and isinstance(args[0], str):
            input_dict = Link._from_shortcode(args[0])
            return input_dict
        elif args and isinstance(args[0], PDBRecord):
            return Link._from_pdbrecord(args[0])
        elif args and isinstance(args[0], PSFLinkPatch):
            return Link._from_psflinkpatch(args[0])
        return super()._adapt(*args, **kwargs)

    @staticmethod
    def _from_pdbrecord(rec: PDBRecord) -> dict:
        # pidibble mmCIF LINK records carry both a label (`residue*`) and an author
        # (`residue*_auth`) identity; PDB records carry only `residue*`.
        if hasattr(rec, 'residue1_auth'):
            # mmCIF: label numbering primary; non-polymer partners have a blank label
            # seq id, so fall back to the author number. Insertion code from *_auth.
            r1, r2 = rec.residue1, rec.residue2
            a1, a2 = rec.residue1_auth, rec.residue2_auth
            seq1 = r1.seqNum if r1.seqNum not in ('', '.') else a1.seqNum
            seq2 = r2.seqNum if r2.seqNum not in ('', '.') else a2.seqNum
            return {
                'name1': rec.name1,
                'altloc1': rec.altLoc1,
                'resname1': r1.resName,
                'chainID1': str(r1.chainID),
                'resid1': ResID(seq1, a1.iCode),
                'name2': rec.name2,
                'altloc2': rec.altLoc2,
                'resname2': r2.resName,
                'chainID2': str(r2.chainID),
                'resid2': ResID(seq2, a2.iCode),
                'sym1': symmetry_str(rec.sym1),
                'sym2': symmetry_str(rec.sym2),
                'link_distance': rec.length,
                'segname1': str(r1.chainID),
                'segname2': str(r2.chainID),
                'empty': False
            }
        return {
            'name1': rec.name1,
            'resname1': rec.residue1.resName,
            'chainID1': rec.residue1.chainID,
            'resid1': ResID(rec.residue1.seqNum, rec.residue1.iCode),
            'name2': rec.name2,
            'resname2': rec.residue2.resName,
            'chainID2': rec.residue2.chainID,
            'resid2': ResID(rec.residue2.seqNum, rec.residue2.iCode),
            'altloc2': rec.altLoc2,
            'altloc1': rec.altLoc1,
            'sym1': rec.sym1,
            'sym2': rec.sym2,
            'link_distance': rec.length,
            'segname1': rec.residue1.chainID,
            'segname2': rec.residue2.chainID,
            'empty': False
        }

    @staticmethod
    def _from_psflinkpatch(L: PSFLinkPatch) -> dict:
        idict = {
            'chainID1': L.seg1,
            'resid1': L.resid1,
            'chainID2': L.seg2,
            'resid2': L.resid2,
            'segname1': L.seg1,
            'segname2': L.seg2,
            'patchname': L.patchname if hasattr(L, 'patchname') else '',
            'patchhead': 1,  # default order
            'name1': Link._patch_atomnames[L.patchname][0],
            'name2': Link._patch_atomnames[L.patchname][1],
            'empty': False,
            }
        return idict

    @staticmethod
    def _from_shortcode(raw: str) -> dict:
        """
        Create a Link.Adapter instance from a string representation of a link.
        The string should be in the format 'C1_R1_A1-C2_R2_A2', where:
        - C1 is the chain ID of the first residue
        - R1 is the residue ID of the first residue
        - A1 is the atom name of the first residue that is part of the link
        - C2 is the chain ID of the second residue
        - R2 is the residue ID of the second residue
        - A2 is the atom name of the second residue that is linked to A1 of R1 of C1
        """
        I, J = raw.split('-')
        s1, ri1, a1 = I.split('_')
        resid1 = ResID(ri1)
        s2, ri2, a2 = J.split('_')
        resid2 = ResID(ri2)
        input_dict = {
            'chainID1': s1,
            'resid1': resid1,
            'name1': a1,
            'chainID2': s2,
            'resid2': resid2,
            'name2': a2,
            'empty': False
        }
        return input_dict

    def shortcode(self) -> str:
        """
        Returns a string representation of the link in the format 'C1_R1_A1-C2_R2_A2'.
        """
        return f"{self.chainID1}_{self.resid1.resid}_{self.name1}-{self.chainID2}_{self.resid2.resid}_{self.name2}"

    def set_patchname(self, force=False):
        """
        Set the charmmff patch name for this link.
        This method assigns a patch name based on the residues involved in the link.
        If the patch name is already set and ``force`` is False, it will not change the patch name.
        This method does not return any value. It modifies the ``patchname`` attribute of the Link object.
        It checks the residues involved in the link and assigns a patch name based on predefined mappings.
        
        Parameters
        ----------
        force : bool, optional
            If True, forces the patch name to be set even if it is already assigned.
            Default is False.
        """
        if hasattr(self,'patchname') and (self.patchname and len(self.patchname)>0) and not force:
            logger.debug(f'Patchname for {str(self)} already set to {self.patchname}')
            return
        self.patchname=''
        self.patchhead=1
        logger.debug(f'patch assignment for link {str(self)}')
        if not self.residue1 and not self.residue2:
            logger.debug(f'missing residue')
            logger.debug(f'1 {self.residue1}')
            logger.debug(f'2 {self.residue2}')
            return
        logger.debug(f'resname1 {self.resname1} segtype2 {self.segtype2}')
        my_res12 = [self.residue1, self.residue2]
        if self.resname1 in _PROTEIN_GLYCOSYLATION and self.segtype2 == 'glycan':
            # N- or O-linked glycosylation (toppar_all36_carb_glycopeptide).  The patch letter is the
            # configuration at the sugar's anomeric carbon: A = axial (alpha for a D-pyranose in its
            # 4C1 chair), B = equatorial (beta).  THR takes TGPA/TGPB, not SGPA/SGPB: the serine
            # patches retype 1CB to CT2 and bond 1OG, threonine's CB is a CH (CT1) bonded through
            # OG1, and the serine patch asks NAMD for a CT1 CT2 HA1 angle that does not exist.
            family, x_atom, fallback = _PROTEIN_GLYCOSYLATION[self.resname1]
            at_c1 = _link_label(self.residue2, '1', _atom(self.residue1, x_atom))
            self.patchname = (f'{family}{at_c1.upper()}' if at_c1
                              else ic_reference_closest(my_res12, fallback()))
        elif self.name2 == 'C1' and self.segtype2 == 'glycan' and self.segtype1 == 'glycan':
            # Sugar-sugar links, top_all36_carb.rtf.  CHARMM names them by GEOMETRY, and says so in
            # every PRES comment -- "(i)1->4(i-1) axial at C1 and equatorial at C4" is 14ab: first
            # letter at the donor's anomeric C1, second at the acceptor carbon.
            n = self.name1[1:] if self.name1[:1] == 'O' else ''
            donor_c1 = _link_label(self.residue2, '1', _atom(self.residue1, self.name1))
            if n == '6':
                self.patchname = (f"16{'AT' if donor_c1 == 'a' else 'BT'}" if donor_c1
                                  else ic_reference_closest(my_res12, _SUGAR_FALLBACK_ICS['6']))
            elif n in ('1', '2', '3', '4'):
                acceptor = _link_label(self.residue1, n, _atom(self.residue1, self.name1))
                if not (donor_c1 and acceptor):
                    name = None
                elif n == '1':
                    # 1<->1 is named from RESIDUE 1 first ("axial to C1 and equat to C1'" is 11ab with
                    # residue 1, which keeps O1, axial) -- the reverse of the other links' order
                    name = f'11{acceptor}{donor_c1}'
                else:
                    name = f'1{n}{donor_c1}{acceptor}'
                if name == '11ba':
                    # CHARMM has 11aa, 11ab and 11bb only: the mixed patch puts the axial end on
                    # residue 1, which keeps O1 and cannot be swapped here
                    logger.warning(f'{self.residue1.resname}-{self.residue2.resname} 1<->1 link is '
                                   f'equatorial/axial, which CHARMM has no patch for in this '
                                   f'orientation; falling back to the reference-dihedral choice')
                    name = None
                self.patchname = name or ic_reference_closest(my_res12, _SUGAR_FALLBACK_ICS[n])
        elif self.name2 == 'C2' and self.segtype2 == 'glycan' and self.segtype1 == 'glycan':
            if self.name1 == 'O6':
                self.patchname = 'SA26AT'
            elif self.name1 == 'O8':
                self.patchname = 'SA28AA'
            elif self.name1 == 'O9':
                self.patchname = 'SA29AT'
        elif self.name1 == 'O6' and self.name2 == 'C2':
            self.patchname = 'SA26AT'
        elif 'ZN' in self.resname1 and 'HIS' in self.resname2:
                if self.name2 == 'NE2':
                    self.patchname = 'ZNHE'
                else:
                    self.patchname = 'ZNHD'
                self.patchhead = 2
        elif 'HIS' in self.resname1 and 'ZN' in self.resname2:
                if self.name1 == 'NE2':
                    self.patchname = 'ZNHE'
                else:
                    self.patchname = 'ZNHD'
        elif 'HIS' in self.resname1 and 'HEM' in self.resname2:
                if self.name1 == 'NE2':
                    self.patchname = 'PHEM'
                else:
                    self.patchname = 'UNFOUND'
        elif 'HEM' in self.resname1 and 'HIS' in self.resname2:
                if self.name2 == 'NE2':
                    self.patchname = 'PHEM'
                else:
                    self.patchname = 'UNFOUND'
                self.patchhead = 2
        else:
            logger.warning(f'Could not identify patch for link {self.resname1}-{self.resname2}')
            self.patchname = 'UNFOUND'

    _anomeric_carbon_names: ClassVar[set] = {'C1', 'C2'}
    """
    Atom names of the anomeric carbon: ``C1`` for hexoses and hexosamines, ``C2`` for sialic
    acids.  In a glycosidic linkage the anomeric carbon is the donor, and both the PDB LINK
    convention and the CHARMM ``PRES`` definitions place it on the *second* partner.  See
    :meth:`canonicalize_glycan_orientation`.
    """

    @classmethod
    def _paired_fields(cls) -> list[tuple[str, str]]:
        """
        Return every ``(field1, field2)`` pair of partner-indexed attributes, derived from the
        model's own field list rather than a hand-written table -- so a partner field added
        later cannot be forgotten by :meth:`reverse`, which is how a swap silently corrupts
        atom identity.

        Two naming shapes are in use: a trailing index (``chainID1``/``chainID2``) and the
        mmCIF partner prefix (``ptnr1_label_asym_id``/``ptnr2_label_asym_id``).
        """
        names = set(cls.model_fields)
        pairs = []
        for n in sorted(names):
            if n.startswith('ptnr1_'):
                partner = 'ptnr2_' + n[len('ptnr1_'):]
            elif n.endswith('1'):
                partner = n[:-1] + '2'
            else:
                continue
            if partner in names:
                pairs.append((n, partner))
        return pairs

    def reverse(self):
        """
        Exchange the two partners of this link, moving *every* partner-indexed attribute
        together so the link still describes the same bond between the same two atoms.
        """
        for a, b in self._paired_fields():
            self.swap_attr(a, b)

    def canonicalize_glycan_orientation(self) -> bool:
        """
        Put a glycan link into the orientation the rest of pestifer assumes, reversing it if
        the source file listed the two partners the other way round.

        Both the PDB ``LINK`` convention and the CHARMM carbohydrate ``PRES`` definitions put
        the **anomeric carbon second**: ``O4 -> C1``, ``ND2 -> C1``, ``O6 -> C2``.  Files
        written by other producers -- Rosetta output is the case that prompted this --
        sometimes emit the reverse, ``C1 -> O4``.  Nothing about the bond changes, but two
        things downstream depend on the order and both go wrong silently:

        - :meth:`set_patchname` keys every glycan branch on ``name2`` being the anomeric
          carbon, so a reversed link matches nothing, ends as ``UNFOUND``, and no ``patch``
          line is written.  The build then *succeeds* with the glycosidic bond simply absent
          from the PSF.
        - :meth:`~pestifer.molecule.residue.Residue.link_to` is directional -- partner 1
          becomes the parent, partner 2 the child -- so a reversed link builds that branch of
          the glycan tree upside down, and anything walking it with ``get_down_group()``
          (notably the mutation-driven pruning in
          :meth:`~pestifer.molecule.segment.SegmentList.injest_mutations`) works from the
          wrong end.  That one does not even warn.

        The test is the convention itself, not a guess: reverse only when partner 1 is a
        glycan whose named atom is an anomeric carbon and partner 2 is not.  A canonical link
        never satisfies it, and neither does any non-glycan link (metal coordination, heme),
        so links that work today are untouched.

        Returns
        -------
        bool
            True if the link was reversed.
        """
        if self.segtype1 != 'glycan':
            return False
        if self.name1 not in self._anomeric_carbon_names:
            return False
        if self.segtype2 == 'glycan' and self.name2 in self._anomeric_carbon_names:
            # Anomeric carbon on both sides is not a glycosidic linkage; there is no basis for
            # choosing a direction, so leave it alone and let patch assignment report it.
            return False
        was = self.shortcode()
        self.reverse()
        logger.info(f'Link {was} lists the anomeric carbon first; reversed to {self.shortcode()} '
                    f'to match the LINK/PRES convention')
        return True

    def update_residue(self, idx, **fields):
        """
        Updates the chainID of the residue in the link based on the index provided
        
        Parameters
        ----------
        idx: int
            1 for residue1, 2 for residue2
        fields: dict
            a dictionary of fields to update; currently only 'chainID' is supported
        """
        if idx==1:
            if 'chainID' in fields:
                new_chainID=fields['chainID']
                if self.chainID1!=new_chainID:
                    logger.debug(f'updating link residue1 chainID from {self.chainID1} to {new_chainID}')
                    if self.segname1 is not None and self.segname1 == self.chainID1:
                        self.segname1 = new_chainID
                    self.chainID1=new_chainID
                    self.residue1.set(chainID=new_chainID)
        elif idx==2:
            if 'chainID' in fields:
                new_chainID=fields['chainID']
                if self.chainID2!=new_chainID:
                    logger.debug(f'updating link residue2 chainID from {self.chainID2} to {new_chainID}')
                    if self.segname2 is not None and self.segname2 == self.chainID2:
                        self.segname2 = new_chainID
                    self.chainID2=new_chainID
                    self.residue2.set(chainID=new_chainID)

    def __str__(self):
        # if this a nascent link object that hasn't been processed by assigning residue objects to it,
        # just regurgitate the chainID and residue ID information that was used to create it.
        if not hasattr(self,'residue1') or not self.residue1 or not hasattr(self,'residue2') or not self.residue2:
            return f'{self.chainID1}_{self.resname1}{self.resid1.resid}-{self.chainID2}_{self.resname2}{self.resid2.resid}'
        # otherwise, access the string representation of the residues
        return f'{str(self.residue1)}-{str(self.residue2)}'

class LinkList(BaseObjList[Link]):
    """
    A class for handling lists of Links
    """

    @classmethod
    def from_pdb(cls, pdb: PDBRecordDict) -> 'LinkList':
        """
        Create a LinkList from a PDBRecordDict.
        """
        if Link._PDB_keyword not in pdb:
            return cls([])
        return cls([Link(x) for x in pdb[Link._PDB_keyword]])

    @classmethod
    def from_cif(cls, parsed: PDBRecordDict) -> 'LinkList':
        """
        Create a LinkList from mmCIF data.

        pidibble filters mmCIF `struct_conn` by ``conn_type_id`` and folds covalent and
        metal-coordination links into the LINK key (disulfides go to SSBOND), so this
        delegates to :meth:`from_pdb`.

        Parameters
        ----------
        parsed : PDBRecordDict
            The parsed mmCIF data.

        Returns
        -------
        LinkList
            An instance of LinkList created from the mmCIF data.
        """
        return cls.from_pdb(parsed)

    def describe(self) -> str:
        """
        Returns a string description of the LinkList.
        
        Returns
        -------
        str
            A string describing the number of links in the list.
        """
        return f'<LinkList with {len(self)} links>'

    def assign_residues(self, Residues: "ResidueList") -> tuple["ResidueList", "LinkList"]:
        """
        Assigns residue and atom pointers to each link; sets up the up and down links of both
        residues so that linked residue objects can reference one another; flags residues from
        list of residues passed in that are not assigned to any links

        Parameters
        ----------
        Residues: ResidueList
            list of residues to assign to links; this is typically a list of all residues in the
            structure, but it can also be a list of residues that are not linked to any other
            residues, such as when reading in a set of links from a pre-built psf file.

        Returns
        -------
        Residues: ResidueList
            list of residues from Residues that are not used for any assignments
        """
        logger.debug(f'Links: Assigning residues from list of {len(Residues)} residues')
        # PSF-loaded links store the psfgen segname as chainID1/chainID2. When atoms carry
        # their biological chainID (not their segname), the primary chainID match would fail.
        # Pre-normalise: if no residue matches chainIDN but one matches by segname, update chainIDN.
        segname_map = {(getattr(r, 'segname', None), r.resid): r.chainID
                       for r in Residues if getattr(r, 'segname', None)}
        for link in self.data:
            if not Residues.get(lambda x, _l=link: x.chainID == _l.chainID1 and x.resid == _l.resid1):
                mapped = segname_map.get((link.chainID1, link.resid1))
                if mapped:
                    link.chainID1 = mapped
            if not Residues.get(lambda x, _l=link: x.chainID == _l.chainID2 and x.resid == _l.resid2):
                mapped = segname_map.get((link.chainID2, link.resid2))
                if mapped:
                    link.chainID2 = mapped
        ignored_by_ptnr1 = self.assign_objs_to_attr('residue1', Residues, chainID='chainID1', resid='resid1')
        ignored_by_ptnr2 = self.assign_objs_to_attr('residue2', Residues, chainID='chainID2', resid='resid2')
        for link in self.data:
            link.segtype1 = link.residue1.segtype
            link.segtype2 = link.residue2.segtype
            # shortcodes don't provide resnames, so set them here
            if link.residue1 is not None and link.resname1 is None:
                link.resname1 = link.residue1.resname
            if link.residue2 is not None and link.resname2 is None:
                link.resname2 = link.residue2.resname
            # Orientation must be settled BEFORE link_to, which is directional and builds the
            # glycan tree, and before set_patchname, which keys on the anomeric carbon being
            # partner 2.  Both are downstream of this point, so one canonicalization fixes both.
            link.canonicalize_glycan_orientation()
            try:
                link.residue1.link_to(link.residue2, link)
            except Exception as e:
                raise ValueError(f'Bad residue in link') from e
            if link.patchname is not None and len(link.patchname) > 0:
            # this link was most likely created when reading in patch records from a set of REMARKS in a pre-built psf file.
            # we need to get the precise atom names for this patch
                continue

            link.atom1 = link.residue1.atoms.get(lambda x: x.name == link.name1 and x.altloc == link.altloc1)
            link.atom2 = link.residue2.atoms.get(lambda x: x.name == link.name2 and x.altloc == link.altloc2)
            link.set_patchname()
        # do cross-assignment to find true orphan links and dangling links
        orphan_1 = ignored_by_ptnr1.assign_objs_to_attr('residue2', Residues, chainID='chainID2', resid='resid2')
        orphan_2 = ignored_by_ptnr2.assign_objs_to_attr('residue1', Residues, chainID='chainID1', resid='resid1')
        orphans = orphan_1 + orphan_2
        # each link whose first partner is absent orphans its second partner and everything
        # downstream of it; collect every such group, not just the last one
        rlist = []
        for link in ignored_by_ptnr1:
            grp, _ = link.residue2.get_down_group()
            grp.insert(0, link.residue2)
            for r in grp:
                if any(r is x for x in rlist):
                    continue
                rlist.append(r)
                Residues.remove(r)
        return Residues.__class__(rlist), self.__class__(ignored_by_ptnr1 + ignored_by_ptnr2)

    def remove_links_to(self, r) -> 'LinkList':
        """
        Remove all links to a specific residue.

        Parameters
        ----------
        Residue: Residue
            The residue to remove links to.

        Returns
        -------
        LinkList
            A new LinkList containing the removed links.
        """
        removed_links = self.__class__([])
        for link in self.data:
            if link.residue1 == r or link.residue2 == r:
                removed_links.append(link)
        for badlink in removed_links:
            self.remove(badlink)
        logger.debug(f'Removed {len(removed_links)} links to residue {str(r)}')
        return removed_links

    # def prune_mutations(self, Mutations: 'MutationList', Segments: 'SegmentList'):
    #     """
    #     Prune off any links and associated objects as a result of mutations

    #     Parameters
    #     ----------
    #     Mutations: MutationList
    #         list of mutations to prune off links; these are typically the mutations that were applied
    #         to the structure before the links were created, so they are not part of the original
    #         structure, but they are part of the current structure.
    #     Segments: SegmentList
    #         Current list of segments in the structure; it is from this list that segments are removed if they become empty as a result of pruning off links that are pruned off due to mutations.

    #     Returns
    #     -------
    #     pruned: dict
    #         A dictionary containing lists of pruned residues, links, and segments.
        
    #         - ``residues``: list of Residue objects that were pruned
    #         - ``links``: list of Link objects that were pruned
    #         - ``segments``: list of Segment objects that were pruned
    #     """
    #     pruned = {'residues': [], 'links': self.__class__([]), 'segments': []}
    #     for m in Mutations.data:
    #         left = self.get(lambda x: x.chainID1 == m.chainID and x.resid1 == m.resid) # links for which partner 1 is the mutation
    #         right = self.get(lambda x: x.chainID2 == m.chainID and x.resid2 == m.resid) # links for which partner 2 is the mutation
    #         if left:  # this is a link in which this mutation is the partner 1
    #             self.remove(left) # get rid of this link
    #             # we need to remove residue2 and everything downstream
    #             # remove downstream residues!
    #             rlist, llist = left.residue2.get_down_group()
    #             rlist.insert(0, left.residue2)
    #         elif right: # this is a link in which this mutation is the right member (should be very rare)
    #             self.remove(right)
    #             rlist, llist = right.residue2.get_down_group()
    #             rlist.insert(0, right.residue2)
    #         if rlist and llist:
    #             # logger.debug(f'Deleting residues down from and including {str(rlist[0])} due to a mutation')
    #             S = Segments.get_segment_of_residue(rlist[0])
    #             for r in rlist:
    #                 # logger.debug(f'...{str(r)}')
    #                 S.residues.remove(r)
    #                 pruned['residues'].append(r)
    #             if len(S.residues) == 0:
    #                 # logger.debug(f'All residues of {S.psfgen_segname} are deleted; {S.psfgen_segname} is deleted')
    #                 Segments.remove(S)
    #                 pruned['segments'].append(S)
    #             for l in llist:
    #                 self.data.remove(l)
    #                 pruned['links'].append(l)
    #     return pruned

    def apply_segtypes(self, map):
        """
        Apply segtype values to each of the two residues using the map
        
        Parameters
        ----------
        map: dict
            map of segtypes for given resnames
        """
        self.map_attr('segtype1','resname1', map)
        self.map_attr('segtype2','resname2', map)

    def report(self) -> str:
        """
        Report the string representation of each link in the list.
        """
        return "\n".join([str(l) for l in self])
    

# --- glycan link patch selection -------------------------------------------------------------------
#
# CHARMM names every glycosidic patch by whether the linking bond is AXIAL or EQUATORIAL on the sugar
# ring in its standard chair -- at the anomeric C1 of the donor and, for sugar-sugar links, at the
# acceptor carbon.  Its PRES comments say so: 14ab is "(i)1->4(i-1) axial at C1 and equatorial at C4".
#
# That is fixed by WHICH sugar each residue is, so it is read from residue identity first
# (_AXIAL_POSITIONS, generated from CHARMM's own geometry) and from the coordinates only for a
# residue the table does not know.  Both beat what this replaced -- choosing the patch whose
# reference DIHEDRAL is nearest the deposit's.  A torsion about the glycosidic bond is conformation;
# it cannot say which face of C1 the bond is on.  On 4zmj it gave 45 of 54 beta-GlcNAc-Asn links the
# alpha patch and every alpha(1->6) mannose the beta patch.
#
# Identity comes first rather than geometry because deposited glycans are not always chairs: 4zmj's
# Man A5 has alpha handedness at C1 (the same signed volume as the known alpha-mannoses) in a
# boat-like ring, where "axial" means nothing and the measurement reads equatorial.  When a
# measurement disagrees with the residue's identity, that is reported.
#
# Within a family the patches are topologically identical (same atoms, charges, bonds, impropers;
# only their IC tables differ), so a wrong choice mislabels the link and seeds any atom built from
# ICs with the wrong geometry -- it does not change the force field of a fully resolved glycan.

_RING_ATOMS = ('C1', 'C2', 'C3', 'C4', 'C5', 'O5')
_AXIAL_COS = 0.73                 # midway between the measured equatorial max and axial min
_AMBIGUOUS_COS = (0.60, 0.85)     # a deposit this far from a chair is reported, not trusted silently


def _atom(residue, name):
    if residue is None or not hasattr(residue, 'atoms'):
        return None
    a = residue.atoms.get(lambda x: x.name == name)
    return a if (a is not None and not isinstance(a, list) and hasattr(a, 'x')) else None


def _anomeric_label(ring_residue, carbon, substituent) -> str | None:
    """
    Return ``'a'`` if the bond from ``carbon`` of ``ring_residue`` to ``substituent`` is axial on
    that residue's pyranose ring, ``'b'`` if equatorial, or ``None`` when the geometry cannot be
    measured (a non-pyranose ring, or missing atoms/coordinates).
    """
    ring = [_atom(ring_residue, n) for n in _RING_ATOMS]
    center = _atom(ring_residue, carbon)
    if substituent is None or center is None or any(r is None for r in ring):
        return None
    pts = np.array([[r.x, r.y, r.z] for r in ring], dtype=float)
    normal = np.linalg.svd(pts - pts.mean(axis=0))[2][-1]
    bond = np.array([substituent.x - center.x, substituent.y - center.y, substituent.z - center.z])
    length = np.linalg.norm(bond)
    if length == 0.0:
        return None
    c = abs(float(bond @ normal)) / length
    if _AMBIGUOUS_COS[0] < c < _AMBIGUOUS_COS[1]:
        logger.warning(f'{ring_residue.resname} {ring_residue.chainID}{ring_residue.resid.resid} '
                       f'{carbon}-{substituent.name}: |cos| to the ring normal is {c:.2f}, between '
                       f'axial and equatorial; the ring is far from a chair -- check this glycan')
    return 'a' if c > _AXIAL_COS else 'b'


# Generated 2026-09-13 by building each CHARMM residue from its internal coordinates alone
# (psfgen guesscoord, top_all36_carb.rtf, February2026 release) and measuring which ring
# substituents are axial.  Keys: CHARMM residue; value: ring positions carrying an axial
# substituent in that residue's standard chair.  Position 1 is the anomeric carbon.
_AXIAL_POSITIONS = {
    'AGLC': '1',
    'BGLC': '',
    'AALT': '123',
    'BALT': '23',
    'AALL': '13',
    'BALL': '3',
    'AGAL': '14',
    'BGAL': '4',
    'AGUL': '134',
    'BGUL': '34',
    'AIDO': '1234',
    'BIDO': '234',
    'AMAN': '12',
    'BMAN': '2',
    'ATAL': '124',
    'BTAL': '24',
    'AXYL': '1',
    'BXYL': '',
    'AFUC': '14',
    'BFUC': '4',
    'ARHM': '12',
    'BRHM': '2',
    'AGLCA': '1',
    'BGLCA': '',
    'BGLCA0': '',
    'AIDOA': '1234',
    'BIDOA': '234',
    'AGLCNA': '1',
    'BGLCNA': '',
    'BGLCN0': '',
    'AGALNA': '14',
    'BGALNA': '4',
    'ABEQ': '14',
    'ARHMOA': '12',
}


def _identity_label(residue, position: str) -> str | None:
    """'a'/'b' for ring position ``position`` of ``residue`` from its CHARMM identity, or None."""
    if residue is None or not hasattr(residue, 'resname'):
        return None
    charmm = Labels.charmm_resname_of_pdb_resname.get(residue.resname, residue.resname)
    axial = _AXIAL_POSITIONS.get(charmm)
    return None if axial is None else ('a' if position in axial else 'b')


def _link_label(ring_residue, position: str, substituent) -> str | None:
    """
    Axial (``'a'``) or equatorial (``'b'``) for the bond from ring ``position`` of ``ring_residue``
    to ``substituent``: residue identity first, measured geometry for an unknown residue.  A
    disagreement between the two is reported -- it means a distorted ring or a mislabelled residue.
    """
    ident = _identity_label(ring_residue, position)
    geom = _anomeric_label(ring_residue, f'C{position}', substituent)
    if ident and geom and ident != geom:
        logger.warning(f'{ring_residue.resname} {ring_residue.chainID}{ring_residue.resid.resid} C{position}: '
                       f'{"axial" if ident == "a" else "equatorial"} by residue identity but '
                       f'{"axial" if geom == "a" else "equatorial"} in the coordinates -- the ring is '
                       f'distorted from its chair, or the residue is mislabelled; using identity')
    return ident or geom


def _ics(atomnames, mapping):
    return [{'ICatomnames': atomnames.split(), 'mapping': mapping}]


# The former reference-dihedral tables, used only when geometry cannot be measured.
_PROTEIN_GLYCOSYLATION = {
    'ASN': ('NGL', 'ND2', lambda: _ics('1CG 1ND2 2C1 2O5', {'NGLA': 168.99, 'NGLB': -70.91})),
    'SER': ('SGP', 'OG', lambda: _ics('1CB 1OG 2C1 2O5', {'SGPA': 45.37, 'SGPB': 19.87})),
    'THR': ('TGP', 'OG1', lambda: _ics('1CB 1OG1 2C1 2O5', {'TGPA': 69.9, 'TGPB': 33.16})),
}
_SUGAR_FALLBACK_ICS = {
    '1': [{'ICatomnames': '1O5 1C1 1O1 2C1'.split(), 'mapping': {'11aa': 103.46, '11ab': 121.75, '11bb': -56.58}},
          {'ICatomnames': '1C1 1O1 2C1 2O5'.split(), 'mapping': {'11aa': 103.54, '11ab': 51.80, '11bb': -79.64}},
          {'ICatomnames': '1O1 2C1 2O5 2C5'.split(), 'mapping': {'11aa': 64.56, '11ab': 167.51, '11bb': 172.18}}],
    '2': [{'ICatomnames': '1C1 1C2 1O2 2C1'.split(), 'mapping': {'12aa': -132.81, '12ab': 115.32, '12ba': -133.78, '12bb': 117.14}},
          {'ICatomnames': '1C2 1O2 2C1 2O5'.split(), 'mapping': {'12aa': 47.16, '12ab': 86.93, '12ba': 168.07, '12bb': -168.07}}],
    '3': [{'ICatomnames': '1C2 1C3 1O3 2C1'.split(), 'mapping': {'13aa': 113.19, '13ab': -141.32, '13ba': -131.68, '13bb': -141.32}},
          {'ICatomnames': '1C3 1O3 2C1 2O5'.split(), 'mapping': {'13aa': 65.46, '13ab': 65.46, '13ba': -100.16, '13bb': -130.16}}],
    '4': [{'ICatomnames': '1C3 1C4 1O4 2C1'.split(), 'mapping': {'14aa': -86.29, '14ab': 72.71, '14ba': -86.3, '14bb': 81.86}},
          {'ICatomnames': '1C4 1O4 2C1 2O5'.split(), 'mapping': {'14aa': 133.57, '14ab': 48.64, '14ba': -130.97, '14bb': -130.97}}],
    '6': [{'ICatomnames': '1C6 1O6 2C1 2O5'.split(), 'mapping': {'16AT': 71.24, '16BT': -63.49}}],
}

def ic_reference_closest(res12: list["Residue"], ICmaps: list[dict]) -> str:
    """
    Given the two Residues in res12 and the maps in ICmaps, 
    return the mapping key to which the given IC values are
    closest in a Euclidean sense.

    This method will identify the four atoms of the IC and reference
    them directly when calling the measure_dihedral function. 
    
    The list of computed dihedral values from the set of atoms is a "point"
    in "IC-space", and each patch has its own "reference point" in this space.

    The reference point to which the point is closest is identified as the 
    desired result.

    Parameters
    ----------
    res12: list
       exactly two Residue objects which must have lists of atoms attributes
    ICMaps : list of dict
        A list of dictionaries, each with the following structure:

        +--------------+-----------------------------------------------------------+
        | Key          | Description                                               |
        +==============+===========================================================+
        | ICatomnames  | List of 4 atom names as they appear in the CHARMM FF IC.  |
        +--------------+-----------------------------------------------------------+
        | mapping      | Dictionary mapping patch names to IC values.              |
        +--------------+-----------------------------------------------------------+
    """
    for ic in ICmaps:
        # logger.debug(f'icmap {ic}')
        ic['atoms'] = []
        for n in ic['ICatomnames']:
            r = int(n[0])-1
            an = n[1:]
            at = res12[r].atoms.get(lambda x: x.name == an)
            ic['atoms'].append(at)
            # logger.debug(f'Assigned atom {at.name} of {at.resname}{at.resseqnum}')
    map_points = {}
    the_point = []
    for ic in ICmaps:
        value = measure_dihedral(*(ic['atoms'])) * 180.0 / np.pi
        # logger.debug(f'{ic["ICatomnames"]} value {value:.2f}')
        the_point.append(value)
        for m, v in ic['mapping'].items():
            if not m in map_points:
                map_points[m] = []
            map_points[m].append(v)
    for k, v in map_points.items():
        map_points[k] = np.array(v)
    the_point = np.array(the_point)
    # logger.debug(f'ic the point: {the_point}')
    # calculate Euclidean distance adhering to the periodicity
    # of dihedral-angle space
    # Wrap each displacement into (-180, 180].  This was two SEQUENTIAL ifs -- `if d < 180:
    # d += 180` then `if d > 180: d -= 180` -- which is a 180-degree shift, not a wrap: it sends
    # a perfect match (d = 0) to 180, the largest per-component distance there is, and sends a
    # 170-degree error to 10.  Fed each patch's own reference geometry, the old form picked a
    # different patch for all 23 reference points across every family; this form picks the right
    # one for all 23.
    displacements = {k: (the_point - v) for k, v in map_points.items()}
    for n, d in displacements.items():
        for i in range(len(d)):
            d[i] = (d[i] + 180.0) % 360.0 - 180.0
    norms = {k: np.linalg.norm(d) for k, d in displacements.items()}
    # logger.debug(f'norms {norms}')
    the_one = [k for (k, v) in sorted(norms.items(), key=lambda x: x[1])][0]
    # logger.debug(f'returning {the_one}')
    return the_one

