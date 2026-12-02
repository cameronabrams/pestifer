# Author: Cameron F. Abrams, <cfa22@drexel.edu>

import logging
import os
import subprocess

import numpy as np

from .vmd import VMDScripter

from ..core.command import Command
from ..core.labels import Labels
from ..core.objmanager import ObjManager
from ..util.stringthings import ByteCollector

from ..molecule.asymmetricunit import AsymmetricUnit
from ..molecule.atom import Atom, AtomList
from ..molecule.bioassemb import BioAssemb
from ..molecule.molecule import Molecule
from ..molecule.residue import Residue, ResidueList
from ..molecule.segment import Segment, SegmentList
from ..molecule.transform import Transform

from ..objs.cfusion import Cfusion, CfusionList
from ..objs.graft import Graft, GraftList
from ..objs.link import Link, LinkList
from ..objs.mutation import Mutation, MutationList
from ..objs.patch import Patch, PatchList
from ..objs.resid import ResID
from ..objs.ssbond import SSBond, SSBondList

from pidibble.pdbparse import PDBParser

from ..logparsers import PsfgenLogParser
from ..util.coord import standardize_pdb_columns, orient_peptide_fusion
from ..util.psf import dedupe_psf_topology
from ..util.progress import PsfgenProgress
from ..util.stringthings import my_logger

from ..charmmff import fileset

logger = logging.getLogger(__name__)

# Tolerance (angstrom) for deciding that a transformed atom lands back on itself.  Crystallographic
# special positions are exact, so this only needs to absorb rounding in the deposited BIOMT matrix.
_SPECIAL_POSITION_TOL = 0.5
# Segments larger than this are never tested: a special position holds an ion, a water or a small
# ligand, and the pairwise test is not worth running over a whole protein chain.
_SPECIAL_POSITION_MAX_ATOMS = 200


def _segment_on_special_position(segment, transform):
    """True if *transform* maps *segment* onto itself, i.e. the segment sits on the symmetry
    element the transform describes.

    An atom on a rotation axis is shared by every image of that axis, so the deposited entry holds
    one copy (conventionally at 1/N occupancy for an N-fold) and applying the assembly's operators
    to it manufactures N copies of a single physical atom -- e.g. the two axial zincs of insulin
    2ins become six, adding four spurious Zn(2+).  Detecting the invariance directly is more robust
    than trusting the occupancy convention to have been followed.
    """
    if transform is None:
        return False
    T = np.asarray(transform.tmat, dtype=float)
    if T.shape != (4, 4) or np.allclose(T, np.eye(4), atol=1e-8):
        return False   # identity image is the one we keep
    coords = np.array([[a.x, a.y, a.z]
                       for r in segment.residues.data for a in r.atoms.data], dtype=float)
    if coords.shape[0] == 0 or coords.shape[0] > _SPECIAL_POSITION_MAX_ATOMS:
        return False
    image = coords @ T[:3, :3].T + T[:3, 3]
    # every imaged atom must land on some original atom of the same segment
    d = np.linalg.norm(image[:, None, :] - coords[None, :, :], axis=-1).min(axis=1)
    return bool(np.all(d < _SPECIAL_POSITION_TOL))


class PsfgenScripter(VMDScripter):
    """
    This class extends the VMDScripter class to provide functionality for creating and managing psfgen scripts.

    Parameters
    ----------
    config : Config
        The configuration object containing settings for the script.
    """
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.charmmff = kwargs.get('charmmff_content')
        self.charmmff_config = kwargs.get('charmmff_config')
        self.psfgen_config = kwargs.get('psfgen_config')
        self.postregencommands = ByteCollector()

    def addpostregenerateline(self,line):
        """
        Add a line to the post-regenerate commands section of the psfgen script.

        Parameters
        ----------
        line : str
            The line of Tcl code to be added to the post-regenerate commands.
        """
        self.postregencommands.addline(line)

    def fetch_standard_charmm_topologies(self):
        """
        Fetch the standard CHARMM topologies from the configuration and copy them to the local directory.
        This method retrieves the topologies defined in the CHARMM force field configuration and copies them to 
        the local directory for use in the psfgen script.

        Returns
        -------
        list
            A list of topology files that have been copied to the local directory.
        """
        # charmmff.files is one ordered list; `topologies` takes the .rtf/.top then the
        # .str from it without reordering, because load order fixes terminal patches
        # (psfgen applies the DEFA in force when a residue's definition is read).
        topology_local = []
        for t in fileset.topologies(fileset.resolve(self.charmmff_config)):
            if not t in topology_local:
                self.charmmff.copy_charmmfile_local(t)
                topology_local.append(t)
        logger.debug(f'Local CHARMMFF topologies:')
        my_logger(topology_local, logger.debug)
        return topology_local

    def newscript(self, basename: str = '', packages: list[str] = [], additional_topologies: list[str] = []):
        """
        Initialize a new psfgen script with a specified basename and packages.
        If no basename is provided, a default script name is used.

        Parameters
        ----------
        basename : str, optional
            The base name for the script file. If not provided, a default name is used.
        packages : list, optional
            A list of Tcl packages to be imported in the script.
        additional_topologies : list, optional
            A list of additional topology files to be included in the script. These files should not contain
            a path (i.e., they should be in the current working directory).  These can be either 'rtf' 
            or 'str' extension files.
        """
        super().newscript(basename=basename, packages=packages)
        # A scripter instance is reused across tasks; clear the previous script's declared
        # outputs so runscript's post-processing and its did-psfgen-actually-run guard never
        # test a stale basename from an earlier task.
        self._written_psf = None
        self._written_pdb = None
        # Post-regenerate patches (PHEM/FHEM) belong to the script whose segments declared them.
        # Not clearing them here replayed one build's heme patches in every later psfgen script
        # of the run -- ligate, ring_check, merge, membrane -- on a PSF that already has them.
        self.postregencommands.reset()
        self.addline('package require psfgen')
        self.addline('psfcontext mixedcase')
        self.topologies = self.fetch_standard_charmm_topologies()
        for at in sorted(additional_topologies):
            assert os.sep not in at, f'Topology file {at} must not contain a path.'
            if not at in self.topologies:
                self.charmmff.copy_charmmfile_local(at)
                self.topologies.append(at)
        # self.topologies=list(set(self.topologies))  # remove duplicates
        # if 'top_all35_ethers.rtf' in self.topologies:
        #     self.topologies.remove('top_all35_ethers.rtf')
        #     self.topologies.append('top_all35_ethers.rtf')
        for t in self.topologies:
            self.addline(f'topology {t}')
            # self.addfile(t) # appends this file to the scripters FileCollector for later cleanup
        # logger.debug(f'psfgen aliases: {self.psfgen_config["aliases"]}')
        for alias_type,alias_list in self.psfgen_config['aliases'].items():
            logger.debug(f'Adding {len(alias_list)} {alias_type} aliases to psfgen script')
            for pdba in alias_list:
                alias_tokens = pdba.split()
                if alias_tokens[1] == '*':  # wild-card for all protein residues
                    for protein_resname in self.psfgen_config['segtypes']['protein']['resnames']:
                        this_pdba = f'{alias_tokens[0]} {protein_resname} {alias_tokens[2]} {alias_tokens[3]}'
                        self.addline(f'pdbalias {alias_type} {this_pdba}')
                else:
                    self.addline(f'pdbalias {alias_type} {pdba}')

    def load_project(self,*objs):
        """
        Load a project into psfgen by reading the PSF and PDB files.
        This method takes one or two objects (PSF and PDB files) and loads them into psfgen.
        If only one object is provided, it is assumed to be the basename of both the PSF and PDB files.
        If two objects are provided, the first is treated as the PSF file and the second as the PDB file.
        
        Parameters
        ----------
        objs : tuple
            A tuple containing either one or two objects:

            - If one object, it should be the basename of both the PSF and PDB files.
            - If two objects, the first should be the PSF file and the second should be the PDB file.
        
        """
        logger.debug(f'load_project called with {len(objs)} arguments')
        for _ in objs:
            logger.debug(f'   {_}')
        if len(objs) == 1:
            basename = objs[0]
            self.addline(f'readpsf {basename}.psf pdb {basename}.pdb')
        else:
            psf, pdb = objs
            self.addline(f'readpsf {psf} pdb {pdb}')

    def describe_molecule(self, mol: Molecule):
        """
        Describe a molecule in the psfgen script.
        This method sets up the molecule in the psfgen script by writing the necessary Tcl commands
        to create a new molecule and load its topology and coordinates.
        
        Parameters
        ----------
        mol : Molecule
            The molecule object to be described in the psfgen script.
        """
        self.molid_varname = f'm{mol.molid}'
        self.addline(f'mol top ${self.molid_varname}')
        self.write_mol_tcl(mol)

    def write_mol_tcl(self, mol: Molecule):
        au: AsymmetricUnit = mol.asymmetric_unit
        segments: SegmentList = au.segments
        topomods = au.objmanager.get('topol', {})
        ssbonds: SSBondList = topomods.get('ssbonds', [])
        links: LinkList = topomods.get('links', [])
        ba: BioAssemb = mol.active_biological_assembly
        identity_transform = next(
            (t for t in ba.transforms.data
             if np.allclose(np.asarray(t.tmat, dtype=float), np.eye(4), atol=1e-8)),
            ba.transforms.data[0])
        identity_map = identity_transform.chainIDmap or {}
        for transform in ba.transforms.data:
            self.banner(f'Transform {transform.index} begins')
            self.banner('The following mappings of A.U. asym ids is used:')
            for k,v in transform.chainIDmap.items():
                self.comment(f'A.U. chain {k}: Image chain {v}')
            self.banner('Segments follow')
            special = {S.segname for S in segments.data
                       if _segment_on_special_position(S, transform)}
            self.write_segments(segments, transform, special=special)
            # A segment on the symmetry element is built only once, by the identity image, so
            # this image's patches must point at that copy -- otherwise every link from a
            # non-identity image (each HisB10 reaching the shared axial zinc) names a segment
            # that was never built and is silently dropped, leaving the retained ion with a
            # single ligand instead of the full coordination.
            saved_map = transform.chainIDmap
            if special:
                effective = dict(saved_map)
                for segname in special:
                    effective[segname] = identity_map.get(segname, segname)
                transform.chainIDmap = effective
            try:
                self.banner('DISU patches follow')
                if ssbonds:
                    self.write_ssbonds(ssbonds, transform)
                self.banner('LINK patches follow')
                if links:
                    self.write_links(links, transform)
            finally:
                transform.chainIDmap = saved_map
            self.banner(f'Transform {transform.index} ends')

    def write_segments(self, segments: SegmentList, transform: Transform = None, special=None):
        if special is None:
            special = {S.segname for S in segments.data
                       if _segment_on_special_position(S, transform)}
        for segment in segments.data:
            if transform is not None and not transform.includes(segment.segname, segment.chainID):
                # This biological assembly omits the segment's chain.  The stanza writers
                # translate names with chainIDmap.get(seglabel, seglabel), so without this
                # guard an unmapped segment falls through under its own A.U. name and the
                # image silently gains material the assembly excludes.
                logger.debug(f'segment {segment.segname} is not in transform '
                             f'{getattr(transform, "index", "?")}\'s chain map; not built')
                self.comment(f'Segment {segment.segname} is not part of this biological '
                             f'assembly image; not built')
                continue
            if segment.segname in special:
                # already emitted by the identity image; replicating it would duplicate one
                # physical atom into N coincident copies
                logger.debug(f'segment {segment.segname} lies on the symmetry element of '
                             f'transform {getattr(transform, "index", "?")}; not replicated')
                self.comment(f'Segment {segment.segname} lies on this transform\'s symmetry '
                             f'element; already built by the identity image')
                continue
            self.comment(f'Segment {segment.segname} begins')
            self.write_segment(segment, transform)
            self.comment(f'Segment {segment.segname} ends')

    def write_segment(self, segment: Segment, transform: Transform = None):
        """
        Write a segment to the psfgen script.
        This method generates the Tcl commands to define a segment in the psfgen script,
        including its name, type, and any associated patches.

        Parameters
        ----------
        segment : Segment
            The segment object to be written to the psfgen script.
        transform : Transform, optional
            A transform object that may be applied to the segment. Default is None.
        """
        
        if segment.segtype == 'protein':
            self.write_polymer_stanza(segment, transform)
        elif segment.segtype == 'nucleicacid':
            self.write_nucleicacid_stanza(segment, transform)
        elif segment.segtype == 'glycan':
            self.write_glycan_stanza(segment, transform)
        else:
            self.write_generic_stanza(segment, transform)

    @staticmethod
    def _write_segment_pdb(atoms, path):
        """
        Write a coordinate PDB for psfgen's ``pdb``/``coordpdb``, from copies of ``atoms``.

        Standard columns keep four characters of a residue name, so a CHARMM name such as BGLCNA is
        written as the PDB code aliased to it (NAG) rather than cut to BGLC -- which psfgen built as
        glucose once the BGLC -> BGLCNA alias was removed.  The atoms are copied first: graft movers
        and C-terminal fusions hand over the donor's own atom objects.
        """
        from ..molecule.resname_repair import psfgen_segment_resname
        out = AtomList([a.copy() for a in atoms])
        for a in out:
            a.resname = psfgen_segment_resname(a.resname)
        out.write_pdb(path, dialect='standard')

    def _author_subsegment_pdb(self, source_atoms, pdb, image_seglabel, chainID, transform, is_image):
        """
        Author a subsegment coordinate PDB directly from asymmetric-unit atoms -- the numpy
        replacement for the VMD ``atomselect ... [set chain] [move {tmat}] writepdb`` path.

        The AU atoms are *copied* (they are reused across every biological-assembly image), then
        relabeled with the image segname/chain, transformed by the image ``tmat`` when this is an
        image copy, and written in ascending-serial order with standard PDB columns (matching what
        psfgen's ``pdb``/``coordpdb`` read, and VMD's atomselect write order).  Copying the atoms
        is what makes the former backup/restore bracketing of the shared AU unnecessary.

        Parameters
        ----------
        source_atoms : iterable of Atom
            The asymmetric-unit atoms of this subsegment (their coords/resids are the source of
            truth; each atom already carries the resid the segment expects).
        pdb : str
            Destination path.
        image_seglabel : str
            segname to stamp on every atom.
        chainID : str or None
            chainID to stamp on every atom; ``None`` leaves each atom's own chain unchanged.
        transform : Transform
            The image transform; its ``tmat`` is applied only when ``is_image`` is True.
        is_image : bool
            True for a non-identity assembly image (apply the transform); False for the AU copy.
        """
        sub = AtomList([a.copy() for a in source_atoms])
        sub.sort(by=['serial'])
        for a in sub:
            a.segname = image_seglabel
            if chainID is not None:
                a.chainID = chainID
        if is_image:
            transform.apply(sub)
        self._write_segment_pdb(sub, pdb)

    def write_polymer_stanza(self, segment: Segment, transform: Transform = None):
        """
        Write a polymer segment stanza to the psfgen script.
        This method generates the Tcl commands to define a polymer segment in the psfgen script,
        including its name, type, and any associated patches.

        Parameters
        ----------
        segment : Segment
            The polymer segment object to be written to the psfgen script.
        transform : Transform, optional
            A transform object that may be applied to the segment. Default is None.
        """
        
        chainIDmap: dict = transform.chainIDmap
        seglabel: str = segment.segname
        image_seglabel: str = chainIDmap.get(seglabel, seglabel)
        is_image: bool = image_seglabel != seglabel
        segtype: str = segment.segtype
        objmanager: ObjManager = segment.objmanager
        seqmods: dict = objmanager.get('seq', {})
        logger.debug(f'polymer_stanza {segtype} {seglabel}->{image_seglabel}')

        transform.register_mapping(segtype, image_seglabel, seglabel)

        loopspecs: dict = segment.specs.get('loops', {})
        sac_rn: str = loopspecs.get('sac_res_name', 'NOSAC')
        min_loop_length: int = loopspecs.get('min_loop_length', 0)
        build_all_terminal_loops: bool = segment.specs.get('include_terminal_loops', False)
        build_N_terminal_loop: bool = seglabel in segment.specs.get('build_zero_occupancy_N_termini', [])
        build_C_terminal_loop: bool = seglabel in segment.specs.get('build_zero_occupancy_C_termini', [])

        seg_mutations: MutationList = seqmods.get('mutations', MutationList([]))
        logger.debug(f'polymer_stanza for {segtype} segname {seglabel}; init mutations:')
        for m in seg_mutations:
            logger.debug(str(m))
        seg_Cfusions: CfusionList = seqmods.get('Cfusions', CfusionList([]))
        seg_patches: PatchList = seqmods.get('patches', PatchList([]))
        self.banner(f'Segment {image_seglabel} begins')
        logger.debug(f'Segment {image_seglabel} begins')
        # C-terminal fusions append after the base chain's last residue; renumber each so it
        # continues past the previous end rather than colliding with the base chain's numbering.
        cfusion_next_resid = (segment.residues[-1].resid.resid + 1) if len(segment.residues) else 1
        for sf in seg_Cfusions.data:
            self.write_cfusion_presegment(sf, cfusion_next_resid, segment, image_seglabel, transform)
            cfusion_next_resid += sf.resid2.resid - sf.resid1.resid + 1
        for i, b in enumerate(segment.subsegments.data):
            if b.state == 'RESOLVED':
                """ for a resolved subsegment, author its coordinate pdb directly in Python """
                run = ResidueList(segment.residues[b.bounds[0]:b.bounds[1] + 1])
                b.pdb = f'segtype_polymer_{image_seglabel}_{run.data[0].resid.resid}_to_{run.data[-1].resid.resid}.pdb'
                logger.debug(f'Writing resolved subsegment {repr(b)} to {b.pdb}')
                self.addfile(b.pdb)
                # The AU atoms already carry the resid/name/coords VMD's writepdb would emit; an
                # image copy gets the image chain label and the assembly transform, the AU copy
                # keeps its own chain and coordinates.
                run_atoms = [a for r in run.data for a in r.atoms]
                self._author_subsegment_pdb(run_atoms, b.pdb, image_seglabel,
                                            image_seglabel if is_image else None, transform, is_image)
            elif b.state == 'MISSING':
                if i == 0:
                    if build_N_terminal_loop or build_all_terminal_loops:
                        b.declare_buildable()
                elif i == (len(segment.subsegments) - 1):
                    if build_C_terminal_loop or build_all_terminal_loops:
                        b.declare_buildable()
                else:
                    b.declare_buildable()
        self.addline(f'segment {image_seglabel} '+'{')
        if segment.subsegments.data[0].state == 'MISSING' and not segment.subsegments.data[0].build:
            Nterminal_missing_subsegment = segment.subsegments.pop(0)
            logger.debug(f'Since terminal loops are not included, ignoring {str(Nterminal_missing_subsegment)}')
        if segment.subsegments.data[-1].state == 'MISSING' and not segment.subsegments.data[-1].build:
            Cterminal_missing_subsegment = segment.subsegments.pop(-1)
            logger.debug(f'Since terminal loops are not included, ignoring {str(Cterminal_missing_subsegment)}')
        for b in segment.subsegments.data:
            if b.state == 'RESOLVED':
                self.addline(f'pdb {b.pdb}', indents=1)
            elif b.state == 'MISSING' and b.build:
                for r in segment.residues[b.bounds[0]:b.bounds[1]+1]:
                    rname = Labels.charmm_resname_of_pdb_resname.get(r.resname, r.resname)
                    self.addline(f'residue {r.resid.resid} {rname} {image_seglabel}', indents=1)
                if b.builds_as_loop(min_loop_length) and not b in [segment.subsegments[0], segment.subsegments[-1]]:
                    lrr = segment.residues[b.bounds[1]]
                    sac_resid = lrr.resid.increment()
                    b.sacres = Residue({'resname': sac_rn, 'resid': sac_resid, 'chainID': seglabel, 'segtype': segtype, 'segname': seglabel, 'resolved': False, 'atoms': AtomList([])})
                    logger.debug(f'Adding sac residue {str(b.sacres)}')
                    self.addline(f'residue {sac_resid.resid} {sac_rn} {image_seglabel}', indents=1)
        for cf in seg_Cfusions.data:
            self.write_cfusion_insegment(cf)
        self.write_mutations(seg_mutations)
        if not any(p.use_in_segment == 'first' for p in seg_patches.data):
            first_resname = self._first_built_resname(segment, seg_mutations)
            if first_resname in Labels.backbone_acylated_resnames:
                # see Labels.backbone_acylated_resnames: correct by construction, not load order
                self.comment(f'{first_resname} acylates its own backbone N: no N-terminal patch')
                self.addline('first none', indents=1)
        for p in seg_patches.data:
            if p.use_in_segment == 'first':
                self.addline(f'first {p.patchname}', indents=1)
            elif p.use_in_segment == 'last':
                self.addline(f'last {p.patchname}', indents=1)
        self.addline('}')
        self.banner(f'End segment {image_seglabel}')
        self.banner('Coordinate-specification commands')
        for b in segment.subsegments.data:
            if b.state == 'RESOLVED':
                self.comment(f'Subsegment {[segment.subsegments.index(b)]} is a resolved run')
                self.addline(f'coordpdb {b.pdb} {image_seglabel}')
        for b in segment.subsegments.data:
            if b.state == 'MISSING' and b.build:
                if segment.subsegments.index(b) > 0:  # only seed orientation for a loop that is not at the N-terminus
                    self.comment(f'Subsegment {[segment.subsegments.index(b)]}/{len(segment.subsegments)} is a missing loop')
                    this_run = ResidueList(segment.residues[b.bounds[0]:b.bounds[1] + 1])
                    prior_b = segment.subsegments[segment.subsegments.index(b) - 1]
                    self.comment(f'...attached to subsegment {segment.subsegments.index(prior_b)}')
                    prior_run = ResidueList(segment.residues[prior_b.bounds[0]:prior_b.bounds[1] + 1])
                    if segtype =='protein':
                        self.comment(f'Seeding orientation of model-built loop starting at {str(this_run[0])} from {str(prior_run[-1])}')
                        self.addline(f'{this_run.caco_str(prior_run, image_seglabel, transform.tmat)}')
        if len(seg_patches) > 0:
            self.banner(f'Patches for segment {image_seglabel}')
        for patch in seg_patches.data:
            if patch.use_in_segment == '' and not patch.use_after_regenerate:
                self.addline(f'patch {patch.patchname} {image_seglabel}:{patch.resid.resid}')
            if patch.use_after_regenerate:
                self.addpostregenerateline(f'patch {patch.patchname} {image_seglabel}:{patch.resid.resid}')
        for sc in seg_Cfusions:
            self.write_cfusion_postsegment(sc, image_seglabel)
        self.banner('Intra-segmental terminal patches')
        if segtype == 'protein':
            for i, b in enumerate(segment.subsegments):
                # only non-terminal loops get the terminal patches
                if b.state == 'MISSING' and 0 < i < (len(segment.subsegments) - 1) and b.sacres is not None:
                    Cterm = segment.residues[b.bounds[1]]
                    self.addline(f'patch CTER {image_seglabel}:{Cterm.resid.resid}')
                    nextb = segment.subsegments.data[i + 1]
                    Nterm = segment.residues.data[nextb.bounds[0]]
                    # choose by what psfgen builds there, which a mutation may have changed
                    Nterm_resname = self._built_resname(Nterm, seg_mutations)
                    patchname = 'NTER'
                    if Nterm_resname == 'PRO':
                        patchname = 'PROP'
                    elif Nterm_resname == 'GLY':
                        patchname = 'GLYP'
                    self.addline(f'patch {patchname} {image_seglabel}:{Nterm.resid.resid}')
                    logger.debug(f'deleting sacrificial residue {str(b.sacres)}')
                    self.addline(f'delatom {image_seglabel} {b.sacres.resid.resid}')
        # No A.U. restore needed: the subsegment PDBs were authored from copies of the AU atoms,
        # so the asymmetric unit was never mutated.
        self.banner(f'Segment {image_seglabel} ends')

    def write_glycan_stanza(self, segment: Segment, transform: Transform = None):
        """
        Write a glycan segment stanza to the psfgen script.
        This method generates the Tcl commands to define a glycan segment in the psfgen script,
        including its name, type, and any associated patches.

        Parameters
        ----------
        segment : Segment
            The glycan segment object to be written to the psfgen script.
        transform : Transform, optional
            A transform object that may be applied to the segment. Default is None.
        """
        self.write_generic_stanza(segment, transform)
    
    def write_nucleicacid_stanza(self, segment: Segment, transform: Transform = None):
        """
        Write a nucleic acid segment stanza to the psfgen script.
        This method generates the Tcl commands to define a nucleic acid segment in the psfgen script,
        including its name, type, and any associated patches.

        Parameters
        ----------
        segment : Segment
            The nucleic acid segment object to be written to the psfgen script.
        transform : Transform, optional
            A transform object that may be applied to the segment. Default is None.
        """
        self.write_polymer_stanza(segment, transform)

    def write_generic_stanza(self, segment: Segment, transform: Transform = None):
        """
        Write a generic segment stanza to the psfgen script.
        This method generates the Tcl commands to define a generic segment in the psfgen script,
        including its name, type, and any associated patches.

        Parameters
        ----------
        segment : Segment
            The generic segment object to be written to the psfgen script.
        transform : Transform, optional
            A transform object that may be applied to the segment. Default is None.
        """
        chainIDmap: dict = transform.chainIDmap if transform else {}
        seglabel: str = segment.segname
        image_seglabel: str = chainIDmap.get(seglabel, seglabel)
        is_image: bool = image_seglabel != seglabel
        segtype: str = segment.segtype
        objmanager: ObjManager = segment.objmanager
        seqmods: dict = objmanager.get('seq', {})
        topomods: dict = objmanager.get('topol', {})
        seg_grafts: GraftList = seqmods.get('grafts', GraftList([]))

        transform.register_mapping(segment.segtype, image_seglabel, seglabel)

        self.banner(f'Segment {image_seglabel} begins as image of {seglabel}')
        for g in seg_grafts:
            # g.write_pre_segment(W)
            self.write_graft_presegment(g, segment)
        pdb = f'segtype_generic_{image_seglabel}.pdb'
        self.addfile(pdb)  # appends this file to the scripters FileCollector for later cleanup
        # Author the generic-segment coordinate pdb directly in Python.  Each atom already carries
        # the (possibly BFS-renumbered) resid the segment expects -- the former `$sel set resid
        # [list ...]` only existed to push those resids into VMD's copy, which held the source
        # resids -- so gathering the atoms and writing them (the helper sorts by serial, VMD's
        # atomselect order) reproduces the same coordinate PDB.  This keeps the glycan resid/serial
        # alignment intact because the resid travels with its own atom rather than being applied
        # positionally.
        if is_image:
            seg_chainID = chainIDmap.get(segment.chainID, segment.chainID)
        elif segment.chainID != image_seglabel:
            seg_chainID = segment.chainID
        else:
            seg_chainID = None
        seg_atoms = [a for r in segment.residues.data for a in r.atoms]
        self._author_subsegment_pdb(seg_atoms, pdb, image_seglabel, seg_chainID, transform, is_image)
        self.addline(f'segment {image_seglabel} '+'{')
        self.addline(f'first none', indents=1)
        self.addline(f'last none', indents=1)
        self.addline(f'pdb {pdb}', indents=1)
        for g in seg_grafts.data:
            self.addline(f'pdb {g.segfile}', indents=1)
        self.addline('}')
        self.addline(f'coordpdb {pdb} {image_seglabel}')
        for g in seg_grafts.data:
            self.addline(f'coordpdb {g.segfile} {image_seglabel}')
        # No A.U. restore needed: the coordinate pdb was authored from copies of the AU atoms.
        self.banner(f'Segment {image_seglabel} ends')

    def write_graft_presegment(self, G: Graft, segment: Segment):
        """
        Author the aligned graft segment PDB in pure Python (no VMD).

        The donor is parsed fresh from ``{source_pdbid}.pdb`` (original resids / file order,
        matching VMD's ``mol new``); its glycosidic dihedrals are pre-conditioned to match the
        target stub by rotating each pendant sub-branch (bond-graph BFS over distance-guessed
        bonds -- :mod:`pestifer.molecule.graft_geom`); the index residues are least-squares fit
        (Kabsch = ``measure fit``) onto the base receiver stub; and the non-index "mover" residues,
        carried by that fit, are relabeled and written to ``G.segfile``.

        Parameters
        ----------
        G : Graft
            The Graft object; its ``segfile`` is set here.
        segment : Segment
            The generic segment being built (its parent molecule's asymmetric unit is the base).
        """
        from ..objs.graft import _linkage_dihedrals, _patchname_to_linkage_key
        from ..molecule.graft_geom import guess_bonds, pendant_indices
        from ..psfutil.loop_ccd import dihedral_deg
        from ..util.coord import rotate_points_about_axis

        G.segfile = f'graft{G.obj_id}.pdb'
        self.addfile(G.segfile)
        src_chain = G.source_chainID
        all_src_index_resids = [G.source_root] + list(G.source_partners)
        idx_resseqs = {r.resseqnum for r in all_src_index_resids}

        # Fresh donor load -- original resids and file order (as VMD's `mol new` would present).
        donor = AtomList([a for a in AtomList.from_pdb(PDBParser(filepath=f'{G.source_pdbid}.pdb').parse().parsed)
                          if a.chainID == src_chain])
        coords = donor.coords
        adj = guess_bonds(coords, [a.elem for a in donor.data])

        def d_idx(resseq, name):
            for k, a in enumerate(donor.data):
                if a.resid.resseqnum == resseq and a.name == name:
                    return k
            return None

        def t_xyz(res_obj, name):
            got = res_obj.atoms.get(lambda a: a.name == name)
            return np.array([got.x, got.y, got.z]) if isinstance(got, Atom) else None

        # --- Pre-conditioning: rotate each source glycosidic dihedral to its target value ---
        if G.index_internal_links and len(G.index_internal_links) > 0:
            for link in G.index_internal_links.data:
                lk = _patchname_to_linkage_key.get(link.patchname or '')
                if lk is None:
                    logger.warning(f'Graft {G.obj_id}: no linkage key for patch {link.patchname!r}; skipping')
                    continue
                dihed_def = _linkage_dihedrals[lk]
                patchhead = link.patchhead if link.patchhead is not None else 1
                acc_res, don_res = (link.residue1, link.residue2) if patchhead == 1 else (link.residue2, link.residue1)
                acc_resseq, don_resseq = acc_res.resid.resseqnum, don_res.resid.resseqnum
                src_acc_idx = next((j for j, r in enumerate(all_src_index_resids) if r.resseqnum == acc_resseq), None)
                if src_acc_idx is None or src_acc_idx + 1 >= len(G.residues):
                    logger.warning(f'Graft {G.obj_id}: cannot map link to target residues; skipping')
                    continue
                # G.residues[k] is the base receiver residue paired with source index residue k
                role_tgt = {'acc': G.residues[src_acc_idx], 'don': G.residues[src_acc_idx + 1]}
                role_src = {'acc': acc_resseq, 'don': don_resseq}
                for angle_name in ('phi', 'psi', 'omega'):
                    if angle_name not in dihed_def:
                        continue
                    adef = dihed_def[angle_name]
                    tgt_pts = [t_xyz(role_tgt[role], atm) for role, atm in adef['dihed']]
                    src_ix = [d_idx(role_src[role], atm) for role, atm in adef['dihed']]
                    if any(p is None for p in tgt_pts) or any(k is None for k in src_ix):
                        continue
                    delta = dihedral_deg(*tgt_pts) - dihedral_deg(*(coords[k] for k in src_ix))
                    (bi_role, bi_atm), (bj_role, bj_atm) = adef['bond']
                    ii, jj = d_idx(role_src[bi_role], bi_atm), d_idx(role_src[bj_role], bj_atm)
                    if ii is None or jj is None:
                        continue
                    pend = pendant_indices(adj, ii, jj)
                    if not pend:
                        logger.warning(f'Graft {G.obj_id}: empty pendant for {angle_name}; skipping rotation')
                        continue
                    mask = np.zeros(len(donor), dtype=bool)
                    mask[list(pend)] = True
                    coords[mask] = rotate_points_about_axis(coords[mask], coords[ii], coords[jj] - coords[ii], delta)
            donor.coords = coords

        # --- Alignment: Kabsch-fit the index-residue heavy atoms onto the base receiver stub ---
        src_fit = np.array([coords[k] for k, a in enumerate(donor.data)
                            if a.resid.resseqnum in idx_resseqs and a.elem != 'H'])
        tgt_fit = np.array([[a.x, a.y, a.z] for res in G.residues for a in res.atoms if a.elem != 'H'])
        if len(src_fit) != len(tgt_fit):
            logger.warning(f'Graft {G.obj_id}: source-fit {len(src_fit)} vs target-fit {len(tgt_fit)} atoms differ')
        transform, _ = Transform.superpose(src_fit, tgt_fit)

        # --- Movers: non-index residues (capped by source_end), transformed and relabeled ---
        src_end = G.source_end.resseqnum if G.source_end is not None else None
        movers = AtomList([a for a in donor.data if a.resid.resseqnum not in idx_resseqs
                           and (src_end is None or a.resid.resseqnum <= src_end)])
        transform.apply(movers)
        new_resids = [y.resid for y in G.donor_residues for _ in y.atoms]
        if len(new_resids) == len(movers):
            for a, rid in zip(movers.data, new_resids):
                a.resid = rid.copy(deep=True)
        else:
            logger.warning(f'Graft {G.obj_id}: mover count {len(movers)} != donor-residue atom count {len(new_resids)}; resids left as-is')
        for a in movers.data:
            a.chainID = G.residues[0].chainID
            a.segname = G.graft_segname
        self._write_segment_pdb(movers, G.segfile)

    def write_cfusion_presegment(self, C: Cfusion, newstart: int, segment: Segment,
                                 image_seglabel: str | None = None, transform: Transform | None = None):
        """
        Author the oriented fusion-domain PDB for a Cfusion, in pure Python (no VMD).

        The donor structure is parsed from ``C.sourcefile`` (loaded fresh; never merged into the
        base molecule), its fusion-domain residues are selected and renumbered to append after the
        base chain's C-terminus, and the domain is rigid-body oriented so its N-terminus forms an
        ideal peptide bond with the base chain's last residue.  The result is written to
        ``C.segfile`` (standard PDB columns, matching what psfgen's ``pdb``/``coordpdb`` read); the
        companion :meth:`write_cfusion_insegment`/:meth:`write_cfusion_postsegment` reference it.

        Parameters
        ----------
        C : Cfusion
            The Cfusion object; its ``segfile`` attribute is set here.
        newstart : int
            The resid at which the fused block begins (one past the base chain's C-terminus).
        segment : Segment
            The base segment being built; its parent molecule's asymmetric unit supplies the
            attachment residue's backbone coordinates.
        image_seglabel : str, optional
            The segname this copy of the segment is built under.  When it differs from the
            segment's own name, this is a biological-assembly image: the fusion is oriented onto
            the asymmetric-unit chain as usual, then moved by ``transform`` and relabeled, and it
            is written to a file of its own -- every image's file must survive until psfgen runs,
            so they cannot share one name.
        transform : Transform, optional
            The image transform; applied only for an image copy.
        """
        image_seglabel = image_seglabel or segment.segname
        is_image = image_seglabel != segment.segname
        image_tag = f'_{image_seglabel}' if is_image else ''
        C.segfile = f'Cfusion{C.obj_id}_{C.sourceseg}_{C.resid1.resid}_to_{C.resid2.resid}{image_tag}.pdb'

        # Parse the donor and select the whole fusion domain over the residue range on the source
        # chain, excluding solvent/ions -- mirrors VMD's `chain S and resid a to b and not water
        # and not ions`.  Selecting the whole chain (minus solvent/ions) rather than a `protein`
        # macro keeps in-chain modified residues (e.g. a GFP CRO chromophore) that psfgen needs.
        donor = AtomList.from_pdb(PDBParser(filepath=C.sourcefile).parse().parsed)
        r1, r2 = C.resid1.resseqnum, C.resid2.resseqnum
        fusres = AtomList([
            a for a in donor
            if a.chainID == C.sourceseg and r1 <= a.resid.resseqnum <= r2
            and Labels.segtype_of_resname.get(a.resname) not in ('water', 'ion')
        ])
        # Recover file/sequence order: `from_pdb` appends all HETATM after all ATOM records, which
        # would move an in-chain modified residue (e.g. a GFP CRO chromophore, a HETATM) out of
        # sequence to the tail; psfgen infers backbone connectivity from residue order, so the
        # chain would be mis-wired.  VMD's atomselect emits atoms in serial order -- match that.
        fusres.sort(by=['serial'])
        if len(fusres) == 0:
            logger.warning(f'Cfusion {C.sourcefile}:{C.sourceseg} resid {r1}-{r2} selected no atoms')
            self._write_segment_pdb(fusres, C.segfile)
            return
        # Renumber so the fused block appends after the base C-terminus (starts at newstart),
        # avoiding a resid collision that would make psfgen overwrite/merge residues.
        for a in fusres:
            a.resid = ResID(resseqnum=a.resid.resseqnum - r1 + newstart, insertion=a.resid.insertion)

        # Orient the domain so its N-terminus forms a real peptide bond with the base chain's
        # C-terminus (otherwise the donor sits at its crystal coordinates tens of angstroms away
        # and psfgen's topological peptide bond spans that gap -- an unphysical junction that blows
        # up in MD).  The base attachment residue's backbone comes from the Python AU (the same
        # coordinates VMD's $topid held); the donor N/CA from the first fused residue.
        attach_resid = newstart - 1
        au = segment.parent_molecule.asymmetric_unit.atoms

        def _one(objlist, pred):
            m = objlist.get(pred)
            return m if isinstance(m, Atom) else None

        bC = _one(au, lambda a: a.chainID == C.chainID and a.resid.resseqnum == attach_resid and a.name == 'C')
        bCA = _one(au, lambda a: a.chainID == C.chainID and a.resid.resseqnum == attach_resid and a.name == 'CA')
        bO = _one(au, lambda a: a.chainID == C.chainID and a.resid.resseqnum == attach_resid and a.name == 'O')
        dN = _one(fusres, lambda a: a.resid.resseqnum == newstart and a.name == 'N')
        dCA = _one(fusres, lambda a: a.resid.resseqnum == newstart and a.name == 'CA')
        if all(x is not None for x in (bC, bCA, bO, dN, dCA)):
            fusres.coords = orient_peptide_fusion(
                fusres.coords,
                donor_N=[dN.x, dN.y, dN.z], donor_CA=[dCA.x, dCA.y, dCA.z],
                base_C=[bC.x, bC.y, bC.z], base_CA=[bCA.x, bCA.y, bCA.z], base_O=[bO.x, bO.y, bO.z])
        else:
            logger.warning(f'Could not orient Cfusion {C.sourcefile}:{C.sourceseg}; using raw donor coordinates')
        if is_image:
            # oriented against the AU chain above; an image copy then moves with its chain
            for a in fusres:
                a.segname = image_seglabel
                a.chainID = image_seglabel
            transform.apply(fusres)
        self._write_segment_pdb(fusres, C.segfile)

    def write_cfusion_insegment(self, C: Cfusion):
        """
        Writes the Tcl commands to add the fusion into the active segment of the base molecule.

        Parameters
        ----------
        C : Cfusion
            The Cfusion object representing the fusion segment to be added.
        """
        self.addline(f'    pdb {C.segfile}')

    def write_cfusion_postsegment(self, C: Cfusion, image_seglabel: str | None = None):
        """
        Writes the Tcl commands to finalize the fusion segment in the Psfgen script.

        Parameters
        ----------
        C : Cfusion
            The Cfusion object representing the fusion segment to be finalized.
        image_seglabel : str, optional
            The segname the fusion was built into; for a biological-assembly image this is the
            image's segname, not the asymmetric-unit chain the Cfusion names.  Defaults to
            ``C.chainID``.
        """
        self.addline(f'coordpdb {C.segfile} {image_seglabel or C.chainID}')

    @staticmethod
    def _first_built_resname(segment: Segment, mutations: MutationList) -> str:
        """CHARMM resname of the first residue this segment stanza actually builds, after any
        mutation at that position."""
        if not segment.subsegments.data:
            return ''
        first = segment.residues[segment.subsegments.data[0].bounds[0]]
        return PsfgenScripter._built_resname(first, mutations)

    @staticmethod
    def _built_resname(residue: Residue, mutations: MutationList) -> str:
        """CHARMM resname psfgen builds at ``residue``'s position, after any mutation there.

        Mutations reach psfgen only as ``mutate`` lines; the residue object keeps its
        asymmetric-unit name, so anything choosing by residue identity must ask here."""
        resname = residue.resname
        for m in mutations:
            if m.resid.resid == residue.resid.resid and getattr(m, 'chainID', residue.chainID) == residue.chainID:
                resname = m.newresname
        return Labels.charmm_resname_of_pdb_resname.get(resname, resname)

    def write_mutations(self, mutations: MutationList):
        for mutation in mutations:
            self.write_mutation(mutation)

    def write_mutation(self, mutation: Mutation):
        self.addline(f'mutate {mutation.resid.resid} {mutation.newresname}', indents=1)

    def write_ssbonds(self, ssbonds: SSBondList, transform: Transform = None):
        for S in ssbonds:
            self.write_ssbond(S, transform)

    def write_ssbond(self, S: SSBond, transform: Transform = None):
        """
        Writes the Tcl commands to create a disulfide bond in the Psfgen script.

        Parameters
        ----------
        S : SSBond
            The SSBond object representing the disulfide bond to be created.
            This method generates the Tcl commands to create a disulfide bond in the Psfgen script,
            including the selection of atoms and writing the bond to a PDB file.
        """
        chainIDmap=transform.chainIDmap 
        # ok since these are only going to reference protein segments; protein segment names are the chain IDs
        if not (transform.includes(S.chainID1) and transform.includes(S.chainID2)):
            logger.debug(f'skipping patch for {str(S)}: a partner chain is not in transform '
                         f'{getattr(transform, "index", "?")}\'s chain map')
            return
        logger.debug(f'writing patch for {str(S)}')
        c1 = chainIDmap.get(S.chainID1, S.chainID1)
        c2 = chainIDmap.get(S.chainID2, S.chainID2)
        r1 = S.resid1.resid
        r2 = S.resid2.resid
        self.addline(f'patch DISU {c1}:{r1} {c2}:{r2}')

    def write_links(self, links: LinkList, transform: Transform = None):
        for L in links:
            self.write_link(L, transform)

    def write_link(self, L: Link, transform: Transform = None):
        """
        Writes the Tcl commands to create a link in the Psfgen script.

        Parameters
        ----------
        L : Link
            The Link object representing the link to be created.
            This method generates the Tcl commands to create a link in the Psfgen script,
            including the selection of atoms and writing the link to a PDB file.
        """
        chainIDmap = transform.chainIDmap
        seg1 = L.segname1 if L.segname1 else L.residue1.chainID
        seg2 = L.segname2 if L.segname2 else L.residue2.chainID
        if not (transform.includes(seg1, L.residue1.chainID) and
                transform.includes(seg2, L.residue2.chainID)):
            logger.debug(f'skipping link patch {seg1}-{seg2}: a partner segment is not in '
                         f'transform {getattr(transform, "index", "?")}\'s chain map')
            return
        seg1 = chainIDmap.get(seg1, seg1)
        seg2 = chainIDmap.get(seg2, seg2)
        resid1 = L.residue1.resid
        resid2 = L.residue2.resid
        logger.debug(f'Link: {L.residue1.chainID}->{seg1}:{resid1} {L.residue2.chainID}->{seg2}:{resid2}')
        if not L.patchname == 'UNFOUND':
            write_post_regenerate = L.patchname in Patch._after_regenerate_patches
            if L.patchhead == 1:
                if write_post_regenerate:
                    self.addpostregenerateline(f'patch {L.patchname} {seg1}:{resid1} {seg2}:{resid2}')
                else:
                    self.addline(f'patch {L.patchname} {seg1}:{resid1} {seg2}:{resid2}')
            elif L.patchhead == 2:
                if write_post_regenerate:
                    self.addpostregenerateline(f'patch {L.patchname} {seg2}:{resid2} {seg1}:{resid1}')
                else:
                    self.addline(f'patch {L.patchname} {seg2}:{resid2} {seg1}:{resid1}')
        else:
            logger.warning(f'Could not identify patch for link: {str(L)}')
            self.comment(f'No patch found for {str(L)}')


    def writescript(self, statename, guesscoord=True, regenerate=True, writepsf=True, writepdb=True, force_exit=False):
        """
        Finalize the psfgen script by adding commands to write the PSF and PDB
        files, and optionally regenerate angles and dihedrals, and guess coordinates.
        This method checks if an exit statement is already present in the script; if not, it adds one.

        Parameters
        ----------
        statename : str
            The name of the state to be used for writing the PSF and PDB files.
        guesscoord : bool, optional
            If True, the script will include a command to guess coordinates. Default is True.
        regenerate : bool, optional
            If True, the script will include a command to regenerate angles and dihedrals. Default is True.
        writepsf : bool, optional
            If True, the script will include a command to write the PSF file. Default is True.
        writepdb : bool, optional
            If True, the script will include a command to write the PDB file. Default is True.
        force_exit : bool, optional
            If True, the script will include an exit statement even if one is already present. Default is False.
        """
        if guesscoord:
            self.addline('guesscoord')
        if regenerate:
            self.addline('regenerate angles dihedrals')
        if len(self.postregencommands.byte_collector)>0:
            self.B.write(self.postregencommands.byte_collector)
        if writepsf:
            self.addline(f'writepsf cmap {statename}.psf')
            # In-chain CHARMM modified residues (GFP-type chromophores, beta-amino acids, etc.)
            # declare a redundant backward peptide bond, so psfgen emits a duplicate junction
            # bond that regenerate turns into a degenerate, unparameterizable angle.  Clean the
            # written PSF after the run (see runscript).
            self._written_psf = f'{statename}.psf'
        if writepdb:
            self.addline(f'writepdb {statename}.pdb')
            # psfgen writes CHARMM resnames verbatim; 6-char carbohydrate names (BGLCNA, ANE5AC)
            # overflow the PDB resName field and shift the coordinate columns, which every
            # downstream fixed-column reader (VMD, coorddf_from_pdb) then misparses -- corrupting
            # glycan coordinates.  Re-anchor the coordinate columns after the run (see runscript).
            self._written_pdb = f'{statename}.pdb'
        super().writescript(force_exit=force_exit)

    def runscript(self, *args, **options):
        """
        Run the psfgen script using the VMD command line interface.
        This method constructs a command to execute VMD with the specified script and options.
        
        Parameters
        ----------
        args : tuple
            Additional arguments to be passed to the VMD command.
        options : dict
            A dictionary of options to be passed to the VMD command.
        
        Returns
        -------
        Command
            The command object that was constructed to run the psfgen script, after it has been executed.
        """
        assert hasattr(self, 'scriptname'), f'No scriptname set.'
        self.logname = f'{self.basename}.log'
        self.logparser = PsfgenLogParser(basename=self.basename)
        logger.debug(f'Log file: {self.logname}')
        clean_options = options.copy()
        # keep_tempfiles is consumed here, not by VMD; leaving it in would append a bogus
        # '-keep_tempfiles False' to the command line.
        clean_options.pop('keep_tempfiles', None)
        for k, v in options.items():
            if v == '' and k in clean_options:
                clean_options.pop(k)
        c = Command(f'VMDNORLWRAP=1 {self.vmd} -dispdev text -startup {self.vmd_startup} -e {self.scriptname} -args --tcl-root {self.tcl_root}', **clean_options)
        progress_struct = None
        if self.progress:
            progress_struct = PsfgenProgress()
            self.logparser.enable_progress_bar(progress_struct)
        else:
            logger.debug('Progress bar is disabled for psfgen script')
        # Same launch conditions as VMDScripter.runscript: VMD stays in pestifer's session and
        # gets /dev/null on stdin, and VMDNORLWRAP=1 is set, or an rlwrap-wrapping VMD launcher
        # never runs the psfgen script (see the guard below): with a controlling terminal it
        # exits rc 0 and silent, without one it errors.  The stock VMD 2.x launcher takes rlwrap
        # on `hash rlwrap` alone -- it tests no terminal and no stdin -- so VMDNORLWRAP, its own
        # opt-out, is the only thing that reliably keeps us out of it.
        result = c.run(logfile=self.logname, logparser=self.logparser,
                       new_session=False, stdin=subprocess.DEVNULL)
        logger.debug(f'FileCollector:')
        my_logger(self.F, logger.debug)
        # psfgen writes wide (column-shifted) coordinate records for 6-char CHARMM carbohydrate
        # resnames; re-anchor them into standard columns so VMD and the numpy coordinate readers
        # ingest the glycan coordinates correctly instead of silently corrupting them.
        written_pdb = getattr(self, '_written_pdb', None)
        if written_pdb and os.path.exists(written_pdb):
            standardize_pdb_columns(written_pdb)
        # Remove duplicate bonds / degenerate angles left by in-chain modified residues that
        # declare a redundant backward peptide bond (e.g. GFP chromophores); NAMD rejects the
        # resulting degenerate angles.  No-op for structures that are already clean.
        written_psf = getattr(self, '_written_psf', None)
        if written_psf and os.path.exists(written_psf):
            dedupe_psf_topology(written_psf)
        # VMD can exit 0 having done nothing at all: an rlwrap-wrapping launcher that bails out
        # when it has no controlling terminal leaves an empty log and no output files.  Without
        # this check the caller trusts rc 0 and blows up further downstream trying to open a
        # structure psfgen never wrote -- a FileNotFoundError that points nowhere near the real
        # failure.  Checked before the file collector flushes so a swept temp file cannot mask it.
        declared = [f for f in (written_psf, written_pdb) if f]
        missing = [f for f in declared if not os.path.exists(f)]
        if result == 0 and missing:
            logger.error(f'psfgen script {self.scriptname} exited with returncode 0 but did not '
                         f'write {", ".join(missing)}.')
            if not os.path.exists(self.logname) or os.path.getsize(self.logname) == 0:
                logger.error(f'{self.logname} is empty, so VMD exited without running the script at '
                             f'all.  Check that "{self.vmd}" is a real VMD binary and not a launcher '
                             f'wrapper (e.g. rlwrap) that quits when it has no terminal; running '
                             f'"{c.c}" by hand will show what it does.')
            else:
                logger.error(f'See {self.logname} for what psfgen reported.')
            result = 1
        if not options.get('keep_tempfiles', False):
            self.F.flush()
        if os.path.exists(self.logname):
            with open(self.logname) as fh:
                for line in fh:
                    if 'MOLECULE DESTROYED BY FATAL ERROR' in line:
                        logger.error(f'psfgen fatal error detected in {self.logname}: {line.rstrip()}')
                        return 1
        return result

