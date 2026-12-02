#Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""
A class for handling molecules
"""
import logging
import os

import numpy as np

from pathlib import Path
from pidibble.pdbparse import PDBParser

from .asymmetricunit import AsymmetricUnit
from .atom import AtomList
from .bioassemb import BioAssembList, BioAssemb
from .chainidmanager import ChainIDManager
from .segment import Segment

from ..core.errors import PestiferBuildError
from ..core.objmanager import ObjManager

from ..objs.cleavagesite import CleavageSiteList
from ..objs.graft import Graft

from ..util.stringthings import my_logger
from ..util.util import strip_cif_category

logger=logging.getLogger(__name__)

class Molecule:
    """
    A class for handling molecules, including their asymmetric unit and biological assemblies.
    This class is initialized with a source dictionary that can contain various specifications
    such as PDB or mmCIF identifiers, prebuilt structures, or AlphaFold predictions
    and manages the parsing of these structures into an asymmetric unit and biological assemblies.
    
    Parameters
    ----------
    source : dict
        A dictionary containing the source specifications for the molecule. It can include:

        - ``id``: PDB or mmCIF identifier (e.g., {``id``: ``1ABC``, ``file_format``: ``PDB``})
        - ``prebuilt``: A dictionary with ``psf`` and ``pdb`` keys for prebuilt structures (e.g., {``prebuilt``: {``psf``: ``structure.psf``, ``pdb``: ``structure.pdb``}})
        - ``alphafold``: A dictionary with AlphaFold specifications (e.g., {``alphafold``: {``model``: ``AF-1234``}})
    
    objmanager : ObjManager, optional
        An instance of ObjManager to manage objects within the molecule. If not provided,
        a new ObjManager will be created.
    chainIDmanager : ChainIDManager, optional
        An instance of ChainIDManager to manage chain IDs within the molecule. If not provided,
        a new ChainIDManager will be created.
    reset_counter : bool, optional
        If True, resets the molecule counter to 0. This is useful for testing or reinitialization purposes.
        Default is False.

    Attributes
    ----------
    molid : int
        Unique identifier for the molecule instance, automatically incremented with each new instance.
    objmanager : ObjManager
        An instance of ObjManager that manages objects within the molecule.
    chainIDmanager : ChainIDManager
        An instance of ChainIDManager that manages chain IDs within the molecule.
    sourcespecs : dict
        A dictionary containing the source specifications for the molecule, such as PDB or mmCIF identifiers,
        prebuilt structures, or AlphaFold predictions.
    asymmetric_unit : AsymmetricUnit
        An instance of AsymmetricUnit representing the asymmetric unit of the molecule.
    biological_assemblies : BioAssembList
        An instance of BioAssembList containing the biological assemblies derived from the asymmetric unit.
    parsed_struct : dict
        A dictionary containing the parsed structure of the molecule, which may include atoms, residues, and
        segments parsed from the source specifications.
    rcsb_file_format : str
        The file format of the source specifications, either ``PDB`` or ``mmCIF``.
    """

    """
    Optional attributes for the Molecule class.
    
    Attributes
    ----------
    active_biological_assembly : BioAssemb
        An instance of BioAssemb representing the currently active biological assembly.
        This assembly is derived from the asymmetric unit and can be activated based on user requests.
    """

    _molcounter: int = 0

    #: the basename of the stage that closed and bonded every interior loop (psfgen, when a ligate
    #: task follows; see LoopClosureMixin), so a later ligate knows not to close them again
    loops_closed_by: str | None = None

    #: most resolved residues :meth:`widen_unclosable_gaps` releases on each side of one gap.
    #: Across 38 interior gaps of seven structures, the four that could not close as deposited
    #: needed one per side (8FAD B/D/E 108..112, 5FYL H 126..131, 6B0N G 62..64) or two (6B0N G
    #: 140..150).
    WIDEN_MAX_PER_SIDE: int = 3

    def __init__(self, source: dict = {}, objmanager: ObjManager = None, chainIDmanager: ChainIDManager=None, **kwargs):
        psf = None
        reset = kwargs.get('reset_counter', False)
        file_format = source.get('file_format', 'PDB')
        if reset:
            Molecule._molcounter = 0
        else:
            Molecule._molcounter += 1
        if not source:
            logger.debug('Molecule initialized without source.')
            p_struct = None
        else:
            # logger.debug('Molecule initialization')
            if 'source_id' in source and 'source_db' in source:
                ext = '.pdb' if file_format in ['PDB', 'pdb'] else '.cif'
                source_name = source['source_id'] + ext
                source_path = Path(source_name)
                if source_path.exists():
                    if file_format in ['PDB', 'pdb']:
                        p_struct = PDBParser(filepath=source_path).parse().parsed
                    elif file_format in ['mmCIF', 'cif']:
                        logger.debug(f'CIF source {source['source_id']}')
                        p_struct = PDBParser(filepath=source_path, input_format='mmCIF').parse().parsed
                else:
                    if file_format in ['PDB', 'pdb']:
                        p_struct = PDBParser(source_id=source['source_id'], source_db=source['source_db']).parse().parsed
                    elif file_format in ['mmCIF', 'cif']:
                        logger.debug(f'CIF source {source['source_id']}')
                        p_struct = PDBParser(source_id=source['source_id'], source_db=source['source_db'], input_format='mmCIF').parse().parsed
                if file_format in ['mmCIF', 'cif'] and source_path.exists():
                    # VMD's pdbx plugin mis-parses the pdbx_audit_revision_item loop
                    # ("coordinate fields not found"), so strip it from the on-disk .cif
                    # that the psfgen task later loads with `mol new`. (Formerly a side
                    # effect of util.cifutil.CIFload, removed in the pidibble migration.)
                    strip_cif_category(source_path)
            elif 'prebuilt' in source:
                logger.debug(f'Prebuilt record:')
                my_logger(source["prebuilt"], logger.debug)
                psf = source['prebuilt']['psf']
                pdb = source['prebuilt']['pdb']
                xsc = source['prebuilt'].get('xsc', '')
                logger.debug(f'Using prebuilt psf {psf} and pdb {pdb}')
                p_struct = PDBParser(filepath=pdb).parse().parsed
            else:
                logger.debug(f'Neither "source_id/source_db" or "prebuilt" specified; initializing an empty molecule')
                p_struct = None
        if objmanager is None:
            logger.debug(f'Making an empty ObjManager')
            objmanager = ObjManager()
        if chainIDmanager is None:
            logger.debug(f'Molecule instantiating its own ChainIDManager')
            chainIDmanager = ChainIDManager()
        self.sourcespecs = source
        self.objmanager = objmanager
        self.chainIDmanager = chainIDmanager
        self.rcsb_file_format = file_format
        self.molid = kwargs.get('molid', Molecule._molcounter)
        self.parsed_struct = p_struct
        self.asymmetric_unit = AsymmetricUnit(parsed=p_struct,
                                              sourcespecs=source,
                                              objmanager=objmanager,
                                              chainIDmanager=chainIDmanager,
                                              psf=psf,
                                              source_format=file_format)
        self.asymmetric_unit.set_parent_molecule(self)
        self.biological_assemblies = BioAssembList(p_struct)
        self.biological_assemblies.set_parent_molecule(self)

    def __repr__(self):
        """
        Return a string representation of the Molecule instance.
        This method provides a concise description of the molecule, including its ID and the number of atoms.
        
        Returns
        -------
        str
            A string representation of the Molecule instance.
        """
        return f'Molecule(molid={self.molid}, num_atoms={self.num_atoms()})'

    def set_coords(self, altcoordsfile):
        """
        Set the coordinates of the asymmetric unit from an alternate coordinates file.
        This method reads the alternate coordinates from a PDB file and updates the asymmetric unit's coordinates.
        
        Parameters
        ----------
        altcoordsfile : str
            The path to the alternate coordinates file in PDB format.
        
        Raises
        ------
        AssertionError
            If the provided file is not in PDB format or if the file does not exist.
        """
        nm, ext = os.path.splitext(altcoordsfile)
        assert ext == '.pdb', f'Alt-coords file must be PDB format'
        altstruct = PDBParser(filepath=altcoordsfile).parse().parsed
        self.asymmetric_unit.set_coords(altstruct)

    def activate_biological_assembly(self, index):
        """
        Activate a biological assembly by its index.
        This method sets the active biological assembly based on the provided index.
        
        Parameters
        ----------
        index : int
            The index of the biological assembly to activate. If the index is 0 or if no biological assemblies are specified,
            the asymmetric unit will be used as the biological assembly.
        
        Returns
        -------
        self : Molecule
            Returns the instance of the Molecule with the active biological assembly set.
            
        Raises
        ------
        AssertionError
            If the specified biological assembly index is invalid.
        """
        if index == 0 or len(self.biological_assemblies) == 0: # we will use the unadulterated A.U. as the B.A.
            self.active_biological_assembly = BioAssemb(self.asymmetric_unit)
            if index != 0:
                logger.warning(f'No biological assemblies specified in input structure.  Using A.U.; ignoring your request of B.A. "{index}"')
        else:
            self.active_biological_assembly = self.biological_assemblies.get(index=index)
            assert self.active_biological_assembly != None, f'No biological assembly "{index:d}" found.'
            logger.info(f'Activating biological assembly {self.active_biological_assembly.name} (idx {index})')
        self.active_biological_assembly.activate(self.asymmetric_unit, self.chainIDmanager)
        return self

    def get_chainmaps(self):
        """
        Get a mapping of chain IDs in the active biological assembly.
        This method returns a dictionary where keys are original chain IDs and values are lists of dictionaries
        containing the transform index and the mapped chain ID.
        
        Returns
        -------
        maps : dict
            A dictionary mapping original chain IDs to lists of dictionaries with transform index and mapped chain ID.
            Each entry in the list corresponds to a transformation applied to the asymmetric unit.
        """
        ba=self.active_biological_assembly
        maps={}
        for transform in ba.transforms:
            for oc,mc in transform.chainIDmap.items():
                if not oc in maps:
                    maps[oc]=[]
                maps[oc].append({'transform':transform.index,'mappedchain':mc})
        return maps

    def loop_counts(self,min_loop_length=1):
        """
        Check if the asymmetric unit contains loops (missing residues) of a specified minimum length.
        This method iterates through the segments of the asymmetric unit and counts the number of loops
        that are in the ``MISSING`` state and have a length greater than or equal to the specified minimum length.

        Parameters
        ----------
        min_loop_length : int
            The minimum length of loops to consider.

        Returns
        -------
        nloops : dict
            A dictionary containing the counts of loops in the asymmetric unit, categorized by segment type.
            The keys are segment types (e.g., ``protein``, ``nucleicacid``) and the values are the counts of loops.
            For example, ``{'protein': 3, 'nucleicacid': 2}`` indicates that there are 3 loops in protein segments
            and 2 loops in nucleic acid segments.
        """
        self.min_loop_length=min_loop_length
        self.has_protein_loops=False
        nloops={}
        nloops['protein']=0
        nloops['nucleicacid']=0
        au=self.asymmetric_unit
        for S in au.segments:
            if S.segtype=='protein':
                for b in S.subsegments:
                    if b.builds_as_loop(min_loop_length):
                        nloops['protein']+=1
            elif S.segtype=='nucleicacid':
                for b in S.subsegments:
                    if b.builds_as_loop(min_loop_length):
                        nloops['nucleicacid']+=1
        if nloops['protein']>0:
            self.has_protein_loops=True
        return nloops

    def nglycans(self):
        """
        Count the number of glycan segments in the asymmetric unit.
        This method iterates through the segments of the asymmetric unit and counts the number of segments
        that are of type ``glycan``.

        Returns
        -------
        nglycans : int
            The number of glycan segments found in the asymmetric unit.
        """
        nglycans=0
        au=self.asymmetric_unit
        for S in au.segments:
            if S.segtype=='glycan':
                nglycans+=1
        return nglycans

    def num_images(self):
        """
        Count the number of images in the active biological assembly.
        This method returns the number of transforms applied to the asymmetric unit in the active biological assembly.
        
        Returns
        -------
        num_images : int
            The number of images (transforms) in the active biological assembly."""
        return len(self.active_biological_assembly.transforms)

    def obstacle_coords(self):
        """Heavy-atom coordinates of ``source.obstacles``, placed by every transform of the
        active biological assembly whose chain list includes them, as an ``(N, 3)`` array.
        ``None`` when no obstacles were declared."""
        obs = self.asymmetric_unit.obstacles
        if not obs:
            return None
        xyz = np.array([[a.x, a.y, a.z] for a in obs.data], dtype=float)
        chains = np.array([a.chainID for a in obs.data])
        placed = []
        for T in self.active_biological_assembly.transforms:
            mask = np.isin(chains, T.applies_chainIDs) if T.applies_chainIDs else np.ones(len(obs), bool)
            if mask.any():
                placed.append(T.apply(xyz[mask]))
        return np.vstack(placed) if placed else None

    def num_atoms(self):
        """
        Count the number of atoms in the asymmetric unit.
        This method returns the total number of atoms present in the asymmetric unit.
        
        Returns
        -------
        num_atoms : int
            The total number of atoms present in the asymmetric unit.
        """
        return len(self.asymmetric_unit.atoms)
    
    def num_residues(self):
        """
        Count the number of residues in the asymmetric unit.
        This method returns the total number of residues present in the asymmetric unit.

        Returns
        -------
        num_residues : int
            The total number of residues present in the asymmetric unit.
        """
        return len(self.asymmetric_unit.residues)

    def num_segments(self):
        """
        Count the number of segments in the asymmetric unit.
        This method returns the total number of segments present in the asymmetric unit.
        
        Returns
        -------
        num_segments : int
            The total number of segments present in the asymmetric unit.
        """
        return len(self.asymmetric_unit.segments)

    # def write_protein_loop_lines(self,writer,cycles=100,**options):
    #     """
    #     Write Tcl commands to declare loops in the asymmetric unit that are in the ``MISSING``
    #     state and have a length greater than or equal to the specified minimum length.
    #     This method iterates through the segments of the asymmetric unit and generates Tcl commands
    #     to declare the loops.
        
    #     Parameters
    #     ----------
    #     writer : scriptwriter
    #         An instance of a script writer that will be used to write the Tcl commands.
    #     cycles : int, optional
    #         The number of cycles for the loop declaration. Default is 100.
    #     options : dict, optional
    #         Additional options for loop declaration. It can include:

    #         - ``min_length``: The minimum length of loops to consider. Default is 4.
    #         - ``include_c_termini``: If True, includes C-terminal loops in the declaration. If False, skips C-terminal loops. Default is False.
    #     """
    #     ba=self.active_biological_assembly
    #     au=self.asymmetric_unit
    #     min_length=self.min_loop_length
    #     include_c_termini=options.get('include_c_termini',False)
    #     for S in au.segments:
    #         # chainID=S.chainID
    #         if S.segtype in 'protein':
    #             asymm_segname=S.segname
    #             n_subsegs=len(S.subsegments)
    #             for b in S.subsegments:
    #                 is_c_terminus=(S.subsegments.index(b)==(n_subsegs-1))
    #                 is_processible=b.state=='MISSING' and b.num_items()>=min_length
    #                 if is_processible and (not include_c_termini) and is_c_terminus:
    #                     logger.debug(f'A.U. C-terminal loop (state={b.state}, bounds={b.bounds}) declashing is skipped')
    #                     is_processible=False
    #                 if is_processible:
    #                     reslist=[f'{r.resid.resid}' for r in S.residues[b.bounds[0]:b.bounds[1]+1]]
    #                     tcllist='[list '+' '.join(reslist)+']'
    #                     for transform in ba.transforms:
    #                         cm=transform.chainIDmap
    #                         act_segID=cm.get(asymm_segname,asymm_segname)
    #                         writer.addline(f'declash_loop $mLL {act_segID} {tcllist} {cycles}')

    def write_gaps(self,writer,min_length=None):
        """
        Write Tcl commands to declare gaps in the asymmetric unit that are in the ``MISSING``
        state and have a length greater than or equal to the specified minimum length.
        This method iterates through the segments of the asymmetric unit and generates Tcl commands
        to declare the gaps.

        Parameters
        ----------
        writer : scriptwriter
            An instance of a script writer that will be used to write the Tcl commands.
        min_length : int, optional
            The minimum length of gaps to consider. Defaults to ``self.min_loop_length`` (set
            by :meth:`loop_counts` from ``loops.min_loop_length``), so the loops declared here
            match the loops the ``has_protein_loops`` gate counted.
        """
        if min_length is None:
            min_length = getattr(self, 'min_loop_length', 4)
        ba=self.active_biological_assembly
        au=self.asymmetric_unit
        writer.addline('# fields: segname loop-begin-res loop-end-res connect-to-res')
        for S in au.segments:
            # chainID=S.chainID
            if S.segtype=='protein':
                asymm_segname=S.segname
                for i,b in enumerate(S.subsegments):
                    if b.state=='MISSING':
                        # Only interior loops get healed. psfgen builds an interior missing
                        # loop with a terminus break (sacrificial residue + CTER/GLYP) that
                        # ligate must re-close. A terminal loop is different: if built (via
                        # build_zero_occupancy_[NC]_termini) it is bonded contiguously to its
                        # resolved neighbor with no break, and if not built it has no residues
                        # -- either way healing it would duplicate/dangle a peptide bond. The
                        # upper bound already excludes the C-terminal loop; require 0<i to also
                        # exclude the N-terminal loop.
                        if b.builds_as_loop(min_length) and 0<i<(len(S.subsegments)-1):
                            reslist=[f'{r.resid.resid}' for r in S.residues[b.bounds[0]:b.bounds[1]+1]]
                            bpp=S.subsegments[i+1]
                            nreslist=[f'{r.resid.resid}' for r in S.residues[bpp.bounds[0]:bpp.bounds[1]+1]]
                            assert bpp.state=='RESOLVED'
                            for transform in ba.transforms:
                                if not transform.includes(asymm_segname, S.chainID):
                                    continue    # this image does not build that chain
                                cm=transform.chainIDmap
                                act_segID=cm.get(asymm_segname,asymm_segname)
                                writer.addline(f'{act_segID} {reslist[0]} {reslist[-1]} {nreslist[0]}')

    def write_connect_patches(self,writer,min_length=None):
        """
        Write Tcl commands to create connect patches (``LINK``s) for gaps in the asymmetric unit.
        This method iterates through the segments of the asymmetric unit and generates Tcl commands
        to create connect patches for gaps that are in the ``MISSING`` state and have a length
        greater than or equal to the specified minimum length.

        Parameters
        ----------
        writer : scriptwriter
            An instance of a script writer that will be used to write the Tcl commands.
        min_length : int, optional
            The minimum length of gaps to consider. Defaults to ``self.min_loop_length`` so the
            connect patches cover exactly the loops :meth:`write_gaps` declared (and the
            ``has_protein_loops`` gate counted).
        """
        if min_length is None:
            min_length = getattr(self, 'min_loop_length', 4)
        ba=self.active_biological_assembly
        au=self.asymmetric_unit
        for S in au.segments:
            # chainID=S.chainID
            if S.segtype=='protein':
                asymm_segname=S.segname
                for i,b in enumerate(S.subsegments):
                    if b.state=='MISSING':
                        # See write_gaps: heal only interior loops. A built N-terminal loop is
                        # bonded contiguously to its neighbor (no CTER/GLYP break), so re-linking
                        # it here would duplicate the peptide bond (NAMD then reports a degenerate
                        # C-N-C angle). Require 0<i; the upper bound already excludes the C-terminus.
                        if b.builds_as_loop(min_length) and 0<i<(len(S.subsegments)-1):
                            llres=S.residues[b.bounds[1]-1]
                            lres=S.residues[b.bounds[1]]
                            nextb=S.subsegments[i+1]
                            rres=S.residues[nextb.bounds[0]]
                            rrres=S.residues[nextb.bounds[0]+1]
                            for transform in ba.transforms:
                                if not transform.includes(asymm_segname, S.chainID):
                                    continue    # as in write_gaps: no patches for an unbuilt chain
                                cm=transform.chainIDmap
                                act_segID=cm.get(asymm_segname,asymm_segname)
                                ll=f'{act_segID}:{llres.resid.resid}'
                                l= f'{act_segID}:{ lres.resid.resid}'
                                r= f'{act_segID}:{ rres.resid.resid}'
                                rr=f'{act_segID}:{rrres.resid.resid}'
                                # undo the C-terminus on the left residue
                                writer.addline(f'patch XCTR {l}')
                                # under the N-terminus on the right residue
                                rname=rres.resname
                                if rname=='GLY':
                                    writer.addline(f'patch XGLP {r}')
                                elif rname=='PRO':
                                    writer.addline(f'patch XPRP {r}')
                                else:
                                    writer.addline(f'patch XNTR {r}')
                                # re-establish the peptide bond linkage
                                writer.addline(f'patch LINK {ll} {l} {r} {rr}')
                                # writer.addline(f'patch HEAL {ll} {l} {r} {rr}')

    def protein_loop_gaps(self, min_length=None):
        """
        Enumerate interior protein loop gaps for the CCD loop closer.

        Returns one dict per built loop copy (each biological-assembly transform of each
        asymmetric-unit gap): ``{'segname', 'loop_resids': [int, ...], 'n_anchor_resid',
        'c_anchor_resid'}`` where ``segname`` is the transform-mapped (actual) segid,
        ``loop_resids`` are the model-built loop residues (N->C), ``n_anchor_resid`` is the
        last resolved residue before the loop, and ``c_anchor_resid`` is the first resolved
        residue after it (the closure target). Uses the same interior-loop gating as
        :meth:`write_gaps`.

        Every copy is listed independently: the closer builds each loop against the actual
        surrounding structure (including any copies already closed), so the copies may adopt
        different conformations. Symmetry of the modeled-in residues is not preserved -- which
        is deliberate: it lets copies converging at an assembly axis interleave and avoid one
        another rather than being forced into an identical, mutually clashing conformation.
        """
        if min_length is None:
            min_length = getattr(self, 'min_loop_length', 4)
        ba = self.active_biological_assembly
        au = self.asymmetric_unit
        gaps = []
        for S in au.segments:
            if S.segtype != 'protein':
                continue
            asymm_segname = S.segname
            for i, b in enumerate(S.subsegments):
                if b.builds_as_loop(min_length) and 0 < i < (len(S.subsegments) - 1):
                    loop_res = S.residues[b.bounds[0]:b.bounds[1] + 1]
                    n_anchor = S.residues[b.bounds[0] - 1]
                    nextb = S.subsegments[i + 1]
                    c_anchor = S.residues[nextb.bounds[0]]
                    for transform in ba.transforms:
                        if not transform.includes(asymm_segname, S.chainID):
                            continue    # this image does not build that chain
                        act = transform.chainIDmap.get(asymm_segname, asymm_segname)
                        gaps.append({
                            'segname': act,
                            'loop_resids': [r.resid.resid for r in loop_res],
                            'n_anchor_resid': n_anchor.resid.resid,
                            'c_anchor_resid': c_anchor.resid.resid,
                        })
        return gaps

    def widen_unclosable_gaps(self, max_per_side=None, seed=0, release=True):
        """
        Find interior protein gaps that cannot close against their resolved anchors as deposited,
        and widen each by releasing flanking resolved residues into the loop until it can.

        Each gap is first tested with its anchors fixed (:func:`~pestifer.psfutil.loop_ccd.gap_closes`).
        One that fails is widened a residue at a time, from whichever side's next residue has the
        higher B-factor (the less certain coordinates), never past :attr:`WIDEN_MAX_PER_SIDE` on a
        side, never releasing a residue in a disulfide or a link (a glycosylated Asn), and never
        consuming the last residue of a resolved run.  A released residue keeps its identity and
        loses its coordinates, so the loop is rebuilt through it; the widened gap is marked
        ``force_loop`` so it is built and closed as a loop whatever ``min_loop_length`` is.

        The deposited anchors of a gap that cannot close are usually only slightly misplaced in
        weak density: 8FAD's B 108/112 (gp120 I140/S144, V1) had to be released for N141-S143 to
        fit, and the rebuilt 108 and 112 sit within 0.3-0.9 A of where they were deposited.

        Parameters
        ----------
        max_per_side : int, optional
            Defaults to :attr:`WIDEN_MAX_PER_SIDE`.
        seed : int
            Seeds the trial closures, so the decision is reproducible.
        release : bool
            When False, only report what would be released.

        Returns
        -------
        list of dict
            One per gap that could not close as deposited: ``{'segment', 'gap', 'released',
            'closes'}``, where ``gap`` and ``released`` are lists of residues (the original missing
            ones, and the resolved ones released, in sequence order) and ``closes`` says whether the
            widened gap can close.  Nothing is released for a gap that still cannot.
        """
        from ..psfutil.loop_ccd import gap_closes
        if max_per_side is None:
            max_per_side = self.WIDEN_MAX_PER_SIDE
        rng = np.random.default_rng(seed)
        topol = self.asymmetric_unit.objmanager.get('topol', {})
        bonded = set()
        for key in ('ssbonds', 'links'):
            for o in topol.get(key, []):
                bonded.add((o.chainID1, o.resid1.resid))
                bonded.add((o.chainID2, o.resid2.resid))

        def backbone(r):
            if not r.resolved:
                return None
            d = {a.name: np.array([a.x, a.y, a.z]) for a in r.atoms.data}
            return d if all(k in d for k in ('N', 'CA', 'C', 'O')) else None

        def beta(r):
            return np.mean([a.beta for a in r.atoms.data]) if len(r.atoms.data) else 0.0

        found = []
        for S in self.asymmetric_unit.segments:
            if S.segtype != 'protein':
                continue
            res = S.residues
            widened = []
            for i, b in enumerate(S.subsegments):
                if b.state != 'MISSING' or not 0 < i < (len(S.subsegments) - 1):
                    continue
                lo, hi = b.bounds[0] - 1, S.subsegments[i + 1].bounds[0]
                if backbone(res[lo]) is None or backbone(res[hi]) is None:
                    continue
                if gap_closes(backbone(res[lo]), backbone(res[hi]), hi - lo - 1, rng)[0]:
                    continue
                gap = list(res[lo + 1:hi])
                taken = {'N': 0, 'C': 0}
                closes = False
                while not closes:
                    # a side can give up its anchor only if a resolved residue stands behind it
                    side = {'N': (lo, lo - 1), 'C': (hi, hi + 1)}
                    ok = {s: (taken[s] < max_per_side and 0 <= nxt < len(res)
                              and backbone(res[nxt]) is not None
                              and (S.chainID, res[cur].resid.resid) not in bonded)
                          for s, (cur, nxt) in side.items()}
                    if not any(ok.values()):
                        break
                    pick = max((s for s in ok if ok[s]), key=lambda s: beta(res[side[s][0]]))
                    taken[pick] += 1
                    if pick == 'N':
                        lo -= 1
                    else:
                        hi += 1
                    closes = gap_closes(backbone(res[lo]), backbone(res[hi]), hi - lo - 1, rng)[0]
                released = [r for r in res[lo + 1:hi] if r.resolved]
                found.append(dict(segment=S, gap=gap, released=released, closes=closes))
                if closes and release:
                    widened.append((lo + 1, hi - 1))
            if widened:
                for r in (r for a, z in widened for r in res[a:z + 1] if r.resolved):
                    r.resolved = False
                    r.atoms = AtomList([])
                S.subsegments = res.state_bounds(lambda x: 'RESOLVED' if x.resolved else 'MISSING')
                for b in S.subsegments:
                    if b.state == 'MISSING' and any(b.bounds[0] <= a and z <= b.bounds[1] for a, z in widened):
                        b.force_loop = True
        return found

    def protein_terminal_tails(self, min_length=1):
        """
        Enumerate model-built protein *terminal tails* for the free-tail modeler.

        A terminal tail is a ``MISSING`` subsegment at a chain end (subsegment index 0 =
        N-terminal, index ``len-1`` = C-terminal) that was actually built (``build`` set by
        the psfgen scripter's ``declare_buildable``; unbuilt terminal missing runs are dropped
        by the scripter, so only opted-in tails survive). Unlike an interior gap it has only a
        *single* resolved anchor and no downstream closure target, so it is modeled by
        sample-and-declash rather than CCD closure -- the terminal analogue of
        :meth:`protein_loop_gaps`.

        Must be called *after* the psfgen stanza has been written (that is when the scripter
        sets ``build`` and pops unbuilt terminal runs); :meth:`~pestifer.tasks.psfgen.PsfgenTask.declash`
        runs at that point.

        Returns one dict per built tail copy (each biological-assembly transform):
        ``{'segname', 'tail_resids': [int, ...] (N->C), 'anchor_resid', 'end': 'N'|'C'}`` where
        ``segname`` is the transform-mapped (actual) segid, ``tail_resids`` are the model-built
        residues in N->C order, ``anchor_resid`` is the adjoining *resolved* residue (the fixed
        peptide junction), and ``end`` is which terminus the tail extends.
        """
        ba = self.active_biological_assembly
        au = self.asymmetric_unit
        tails = []
        for S in au.segments:
            if S.segtype != 'protein':
                continue
            asymm_segname = S.segname
            n = len(S.subsegments)
            if n < 2:
                # a lone run has no resolved anchor to attach a tail to
                continue
            for i, b in enumerate(S.subsegments):
                if b.state != 'MISSING' or not getattr(b, 'build', False):
                    continue
                if b.num_items() < min_length:
                    continue
                if i == 0:
                    end = 'N'
                    anchor = S.residues[S.subsegments[i + 1].bounds[0]]
                elif i == n - 1:
                    end = 'C'
                    anchor = S.residues[S.subsegments[i - 1].bounds[1]]
                else:
                    continue  # interior -> handled by protein_loop_gaps
                tail_res = S.residues[b.bounds[0]:b.bounds[1] + 1]
                for transform in ba.transforms:
                    if not transform.includes(asymm_segname, S.chainID):
                        continue        # this image does not build that chain
                    act = transform.chainIDmap.get(asymm_segname, asymm_segname)
                    tails.append({
                        'segname': act,
                        'tail_resids': [r.resid.resid for r in tail_res],
                        'anchor_resid': anchor.resid.resid,
                        'end': end,
                    })
        return tails

    def _map_daughter_into_active_assembly(self, parent: Segment, daughter: Segment):
        """
        Put a segment created by cleavage into the chain maps of the already-activated
        biological assembly, wherever its parent is.

        The maps are generated once, at activation, from the A.U.'s segnames; a daughter created
        afterwards is in none of them, and a non-empty map is authoritative about which segments
        an image contains (:meth:`~pestifer.molecule.transform.Transform.includes`), so without
        this the daughter would not be built.  Cleavage runs on the identity image of a rebuilt
        state; a daughter for a non-identity image would need a fresh chain ID per image, which
        nothing here assigns, so that case is refused rather than built wrongly.
        """
        ba = getattr(self, 'active_biological_assembly', None)
        if ba is None:
            return
        for T in ba.transforms:
            if not T.chainIDmap or parent.segname not in T.chainIDmap:
                continue
            if not T.is_identity():
                raise PestiferBuildError(f'cannot cleave segment {parent.segname}: biological-assembly '
                                         f'transform {T.index} is not the identity, and a cleavage '
                                         f'daughter has no chain ID assigned in its image')
            T.chainIDmap[daughter.segname] = daughter.segname

    def cleave_chains(self, clv_list: CleavageSiteList):
        """
        Cleave segments in the asymmetric unit based on a list of cleavage specifications.
        This method iterates through the list of cleavage specifications, finds the corresponding segments in the asymmetric unit,
        and performs the cleavage operation. It also updates the chain IDs of disulfide bonds and links that are affected by the cleavage.

        Parameters
        ----------
        clv_list : list
            A list of cleavage specifications to apply to the asymmetric unit.
        """
        au = self.asymmetric_unit
        cm = self.chainIDmanager
        topomods = self.objmanager.get('topol', {})
        for clv in clv_list:
            chainID = clv.chainID
            matching = au.segments.filter(lambda x, cid=chainID: x.chainID == cid)
            if not matching:
                logger.debug(f'No segment with chainID {chainID} found; no cleavage performed.')
                continue
            for S in matching:
                if not S.residues.filter(lambda x, clv=clv: x.resid == clv.resid1):
                    continue
                DchainID = cm.next_unused_chainID()
                # On a PSF-rebuilt molecule the chainID manager knows the atoms' chain IDs, not the
                # segment names, which may be single letters too (e.g. a water segment 'B' whose
                # atoms carry chain 'A'); a daughter must not take an existing segment's name.
                while DchainID in au.segments.segnames:
                    DchainID = cm.next_unused_chainID()
                logger.debug(f'Cleaving segment {S.segname} at {clv} to make new segment with chainID {DchainID}')
                D = S.cleave(clv, DchainID)
                au.add_segment(D)
                self._map_daughter_into_active_assembly(S, D)

                ssbonds = topomods.get('ssbonds', [])
                if ssbonds:
                    for c in ssbonds.filter(lambda x, seg=S: x.chainID1 == seg.segname):
                        for d in D.residues.filter(lambda x, c=c: x.resid == c.resid1):
                            c.chainID1 = d.chainID
                    for c in ssbonds.filter(lambda x, seg=S: x.chainID2 == seg.segname):
                        for d in D.residues.filter(lambda x, c=c: x.resid == c.resid2):
                            c.chainID2 = d.chainID
                links = topomods.get('links', [])
                if links:
                    logger.debug(f'Examining {len(links)} links for ones needing chainID update from {S.segname} to {DchainID} due to cleavage')
                    for c in links.filter(lambda x, seg=S: x.chainID1 == seg.segname):
                        logger.debug(f'...link {str(c)}')
                        for d in D.residues.filter(lambda x, c=c: x.resid == c.resid1):
                            logger.debug(f'...hit! {c.chainID1}->{d.chainID}')
                            c.update_residue(1,chainID=d.chainID)
                    for c in links.filter(lambda x, seg=S: x.chainID2 == seg.segname):
                        logger.debug(f'...link {str(c)}')
                        for d in D.residues.filter(lambda x, c=c: x.resid == c.resid2):
                            logger.debug(f'...hit! {c.chainID2}->{d.chainID}')
                            c.update_residue(2,chainID=d.chainID)
                    for c in links:
                        logger.debug(str(c))

Graft.model_rebuild()
Segment.model_rebuild()
