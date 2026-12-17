# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""
Definition of the :class:`PsfgenTask` class for handling invocations of psfgen which create a molecule from a base PDB/mmCIF file.

Usage is described in the :ref:`subs_buildtasks_psfgen` documentation.

"""
import logging
import networkx as nx
import numpy as np
import os
import shutil

from copy import deepcopy
from pathlib import Path
from typing import ClassVar


from .basetask import VMDTask, topology_files_from_psf
from .loopclosure import LoopClosureMixin
from .manipulate import CoordModsMixin
from ..molecule.chainidmanager import ChainIDManager
from ..molecule.molecule import Molecule
from difflib import get_close_matches

from ..core.objmanager import ObjManager
from ..core.artifacts import *
from ..core.errors import PestiferBuildError
from pidibble.pdbparse import PDBParser

from ..objs.cfusion import CfusionList
from ..objs.graft import GraftList
from ..psfutil.psfatom import PSFAtomList
from ..psfutil.psfcontents import PSFContents
from ..scripters import VMDScripter, PsfgenScripter
from ..util.util import write_residue_map
from ..util.bondrules import element_of_mass, is_multiple_bond

logger = logging.getLogger(__name__)


def _resid_seqnum(r):
    """Coerce a resid (int, or a ``'<seqnum><icode>'`` string) to its integer sequence number."""
    try:
        return int(r)
    except (TypeError, ValueError):
        import re
        m = re.match(r'\s*(-?\d+)', str(r))
        return int(m.group(1)) if m else None


class PsfgenTask(LoopClosureMixin, CoordModsMixin, VMDTask):
    """
    A class for handling invocations of psfgen which create a molecule from a base PDB/mmCIF file
    or from a PSF file generated previously by psfgen
    This class is a descendant of the :class:`BaseTask <pestifer.tasks.basetask.BaseTask>` class, and as such it has one parameter.

    Parameters
    ----------
    config_specs : dict
        Configuration specifications for the task.
    """
    _closure_tag = 'psfgen'

    _yaml_header: ClassVar[str] = 'psfgen'
    """
    YAML header for the PsfgenTask, used to identify the task in configuration files as part of a ``tasks`` list.
    """

    @classmethod
    def pipeline_contract(cls, specs, available=frozenset()):
        from .pipeline_contract import TaskContract, SOURCE, STATE, MOLECULE
        # Pipeline-aware: with a STATE already established and no fetched SOURCE, psfgen edits the
        # incoming topology in place (readpsf-preserve) -- it consumes the STATE and does NOT discard
        # it.  Otherwise it builds a fresh system from a fetched SOURCE (and running that on top of an
        # existing state would discard it).
        if SOURCE not in available and STATE in available:
            return TaskContract(requires=(), provides=(STATE, MOLECULE), discards_state=False)
        return TaskContract(requires=(SOURCE,), provides=(STATE, MOLECULE), discards_state=True)

    def provision(self, packet: dict = {}):
        """
        Provision the task with the standard packet, and initialize molecule dict and base molecule placeholders.
        """
        super().provision(packet=packet)
        self.molecules = {}
        self.base_molecule: Molecule = None

    def do(self):
        """
        Execute the psfgen task.
        This method initializes the task, ingests the base molecule, and runs the psfgen process.
        It also handles any necessary coormods and declashing of loops and glycans based on the task specifications.
        The results of the psfgen process are saved as a PSF/PDB fileset, and the state is updated accordingly.
        """
        self._validate_patch_names()
        incoming = self._incoming_state_without_source()
        incoming_xsc = None
        if incoming:
            _st: StateArtifacts = self.get_current_artifact('state')
            incoming_xsc = getattr(_st, 'xsc', None) if _st else None
        if incoming and not self._has_resegmenting_mods():
            # readpsf-preserve mode (P2): a prior task (continuation/merge) established a STATE and no
            # SOURCE was fetched, and the requested edits are additive -- so edit the incoming topology
            # in place rather than rebuilding it from segments (which would discard patches / custom
            # residues).
            self.result = self._psfgen_preserve()
            if self.result == 0:
                self.track_stereochemistry(baseline=True)
            return self.result
        # Build mode: from a fetched SOURCE, or (P3) an incoming STATE carrying a re-segmenting edit
        # (mutation/deletion/insertion) that requires rebuilding the topology from CHARMM RESIs.  The
        # incoming-state case reconstructs a Molecule from the prebuilt PSF+coords with the mods.
        if incoming:
            # verify re-buildability from the PSF *before* ingesting -- an unknown residue would
            # otherwise crash the molecule build with a cryptic error rather than a clear one.
            self._assert_incoming_rebuildable()
        logger.debug('ingesting molecule(s)')
        self.ingest_molecules()
        logger.debug(f'base mol num images {self.base_molecule.num_images()}')
        self._check_ion_aliases()
        self._widen_unclosable_gaps()
        logger.debug('Running first psfgen')
        self.result = self.psfgen()
        if self.result != 0:
            return self.result
        # we now have a full coordinate set, so we can do coormods
        self.coormods()
        if self.result != 0:
            return self.result
        # The baseline is the structure as built and as asked for, before declash: closing loops,
        # placing tails and clearing piercings all move atoms nobody specified, so what they do is
        # tracked like any later stage's.  Taken at the end of psfgen, it filed a cis junction made
        # by the closure (ex11 D:52-53) as inherited.
        self.track_stereochemistry(baseline=True)
        self.result = self.declash()
        if self.result != 0:
            return self.result
        if incoming and incoming_xsc:
            # a re-segment reproduces the same cell, so carry the incoming box (xsc) forward -- the
            # build-mode psfgen registers only psf/pdb, and downstream MD of a boxed system needs it.
            self._carry_incoming_xsc(incoming_xsc)
        self.track_stereochemistry()
        return self.result

    #: seq mods that require rebuilding a segment's topology (they cannot be layered onto a readpsf'd
    #: system); their presence on an incoming STATE routes psfgen to build-mode re-segmentation (P3).
    _RESEGMENTING_MODS: ClassVar[tuple] = ('mutations', 'deletions', 'insertions', 'substitutions')

    def _validate_patch_names(self) -> None:
        """Refuse a ``patches:`` entry whose name is not a CHARMM ``PRES``.

        ``patches`` takes a raw patch name and hands it to psfgen, which ignores one it does not
        recognize.  A typo therefore costs a modification silently: the build succeeds, the log
        looks normal, and the system simply does not carry the change that was asked for -- the
        same shape as the schema defect recorded in this repo's CLAUDE.md, where a mistyped
        ``measure:`` emitted no check and a test that never ran looked exactly like one that
        passed.

        The force field is the authority and it is already indexed: ``lookup_resname`` reports
        ``kind == 'patch (PRES)'`` and covers every file in ``charmmff.files``, a user's own included,
        so a user's own stream is validated on the same terms.  Names are only rejected when the
        index is actually available; a lookup that cannot answer is not evidence of a typo.
        """
        patches = (self.specs.get('mods', {}) or {}).get('patches', []) or []
        if not patches:
            return
        # `resource_manager` is the canonical accessor, provisioned onto every task; a task
        # constructed outside a pipeline has none, and that is not evidence of a typo.
        RM = getattr(self, 'resource_manager', None)
        if RM is None or not hasattr(RM, 'lookup_resname'):
            return
        bad = []
        for p in patches:
            name = (p.split(':')[0] if isinstance(p, str) else getattr(p, 'patchname', '')).strip()
            if not name:
                continue
            try:
                info = RM.lookup_resname(name)
            except Exception as exc:                       # an index that cannot answer is not a typo
                logger.debug(f'patch name check skipped for {name!r}: {exc}')
                return
            kind = info.get('kind')
            if kind == 'patch (PRES)':
                continue
            if kind == 'residue (RESI)':
                # the likeliest real mistake, not a typo: many modified amino acids ship as whole
                # residues (SEP, TPO, PTR, TYS, MLZ ...), which are reached by `mutations`, not here
                bad.append(f'{name!r} is a CHARMM residue (RESI), not a patch (PRES); '
                           f'a whole modified residue is applied as a mutation, not a patch')
            else:
                near = get_close_matches(name.upper(), sorted(RM.all_resnames()), n=3, cutoff=0.6)
                hint = f'; closest known names are {", ".join(near)}' if near else ''
                bad.append(f'{name!r} is not defined in the force field{hint}')
        if bad:
            raise PestiferBuildError('unknown patch name(s) in this task\'s `patches`: ' + '; '.join(bad))

    def _has_resegmenting_mods(self) -> bool:
        mods = self.specs.get('mods', {}) or {}
        return any(mods.get(k) for k in self._RESEGMENTING_MODS)

    def _assert_incoming_rebuildable(self):
        """Hard-error if any residue in the incoming PSF has no CHARMM RESI.

        A re-segmenting edit rebuilds the whole incoming topology from RESIs, so an unknown residue
        (e.g. a custom ligand psfgen cannot build) would be silently dropped or crash the molecule
        build -- stop first with a clear, actionable message.  Read the PSF directly (before the
        molecule ingest) so the check runs regardless of whether the residue also lacks a segtype.
        """
        state: StateArtifacts = self.get_current_artifact('state')
        CC = self.resource_manager.charmmff_content
        release = getattr(getattr(CC, 'charmmff_path', None), 'name', 'unknown')
        # Parse resnames straight from the PSF ATOM records (segname, resid, resname = tokens 1,2,3),
        # deduped -- lightweight and robust to unknown residues (no PSFContents segtype validation).
        rep = {}   # resname -> representative residue label
        with open(state.psf.name) as f:
            in_atoms, remaining = False, 0
            for line in f:
                if '!NATOM' in line:
                    in_atoms, remaining = True, int(line.split()[0])
                    continue
                if in_atoms:
                    t = line.split()
                    if len(t) >= 4 and t[0].isdigit():
                        rep.setdefault(t[3], f'{t[1]}{t[2]}')
                        remaining -= 1
                    if remaining <= 0:
                        break
        # a residue is re-buildable iff some topology/stream file defines its RESI (the same lookup
        # the build path uses to resolve topologies) -- no provisioning required.
        unbuildable = {rn: where for rn, where in rep.items() if CC.get_topfile_of_resname(rn) is None}
        if unbuildable:
            listing = '; '.join(f'{rn} (e.g. {where})' for rn, where in sorted(unbuildable.items()))
            raise PestiferBuildError(
                f'A re-segmenting edit (mutation/deletion/insertion) rebuilds the whole incoming '
                f'topology from CHARMM RESIs, but {len(unbuildable)} residue name(s) have no RESI in '
                f'charmmff {release} and cannot be rebuilt: {listing}. Remove the edit, or exclude '
                f'those residue(s) from the build.')

    def _carry_incoming_xsc(self, incoming_xsc):
        """Register the incoming STATE's xsc on the rebuilt state (a re-segment preserves the cell)."""
        current: StateArtifacts = self.get_current_artifact('state')
        if current is None or getattr(current, 'xsc', None):
            return
        self.register(dict(pdb=current.pdb, psf=current.psf, xsc=incoming_xsc),
                      key='state', artifact_type=StateArtifacts)

    def _incoming_state_without_source(self) -> bool:
        """True when a prior task established a STATE (psf+pdb) and no SOURCE was fetched --
        the signal to edit the incoming topology in place (readpsf-preserve) rather than build."""
        if self.get_current_artifact_path('base_coordinates'):
            return False
        state: StateArtifacts = self.get_current_artifact('state')
        return bool(state and state.psf and state.pdb)

    #: mods the readpsf-preserve path can apply today, as (objcat, header) pairs. Additive edits are
    #: being brought online in stages (P2.1 patches; P2.2 ssbonds; P2.3 coord torsion rotations; P2.4
    #: links; P2.5 grafts). A graft that would *replace* an existing glycan (its receiver has a
    #: downstream group) is rejected as re-segmenting (P3) -- only additive (terminal-receiver) grafts fit.
    _PRESERVE_SUPPORTED_MODS: ClassVar[set] = {('seq', 'patches'), ('topol', 'ssbonds'), ('topol', 'links'),
                                               ('coord', 'irotations'), ('coord', 'crotations'),
                                               ('seq', 'grafts')}

    def _incoming_stream_files(self, psf: str) -> list:
        """Topology stream files the incoming PSF needs, resolved into the CWD.  Prefer the set a
        prior continuation/merge already registered; fall back to parsing the PSF's topology remarks."""
        arts = self.get_current_artifact('charmmff_streamfiles')
        if arts:
            return [fa.name for fa in arts if os.path.exists(fa.name)]
        CC = self.resource_manager.charmmff_content
        streamfiles = []
        for toponame in topology_files_from_psf(psf):
            if toponame.endswith('.str'):
                CC.copy_charmmfile_local(toponame)
                if os.path.exists(toponame):
                    streamfiles.append(toponame)
        return streamfiles

    def _psfgen_preserve(self) -> int:
        """readpsf-preserve build: carry an incoming STATE through psfgen with its topology intact,
        optionally applying supported additive mods on top.

        Supported mods (see ``_PRESERVE_SUPPORTED_MODS``): ``patches`` (P2.1), emitted as psfgen
        ``patch`` commands on the loaded project followed by ``regenerate angles dihedrals`` (and
        ``guesscoord`` to place any atoms a patch adds).  With no mods it is a readpsf pass-through.
        Any unsupported mod hard-errors rather than being silently dropped.
        """
        from ..objs.patch import PatchList
        from ..objs.ssbond import SSBondList
        from ..objs.link import LinkList
        from ..objs.graft import GraftList
        self.objmanager = ObjManager(self.specs.get('mods', {}))
        unsupported = sorted({header
                              for objcat, catdict in self.objmanager.data.items()
                              for header, objlist in catdict.items()
                              if len(objlist) > 0 and (objcat, header) not in self._PRESERVE_SUPPORTED_MODS})
        if unsupported:
            raise PestiferBuildError(
                f'psfgen is editing an incoming topology (readpsf-preserve mode, because a prior task '
                f'established a state with no fetched source). These requested mods are not yet '
                f'supported on a pre-built topology: {", ".join(unsupported)}. Currently supported: '
                f'patches, ssbonds, links, irotations/crotations, grafts. Remove the unsupported mods, '
                f'or begin from a fetched source.')
        patches: PatchList = self.objmanager.data.get('seq', {}).get('patches', PatchList([]))
        ssbonds: SSBondList = self.objmanager.data.get('topol', {}).get('ssbonds', SSBondList([]))
        links: LinkList = self.objmanager.data.get('topol', {}).get('links', LinkList([]))
        grafts: GraftList = self.objmanager.data.get('seq', {}).get('grafts', GraftList([]))
        coord = self.objmanager.data.get('coord', {})

        # links (their patch is resolved from residue geometry), grafts (aligned/linked against the
        # receiver), and coord torsion rotations (applied per biological-assembly image) all need the
        # base molecule -- which continuation deferred; build it lazily now (identity single-image
        # assembly for a pre-built system).
        needs_molecule = (len(links) > 0 or len(grafts) > 0
                          or any(len(coord.get(h, [])) for h in ('irotations', 'crotations')))
        if needs_molecule:
            self.base_molecule = self.ensure_base_molecule()

        self.next_basename('build')
        state: StateArtifacts = self.get_current_artifact('state')
        psf, pdb = state.psf.name, state.pdb.name
        pg: PsfgenScripter = self.scripters['psfgen']
        streamfiles = self._incoming_stream_files(psf)
        pg.newscript(self.basename, additional_topologies=streamfiles)
        pg.load_project(psf, pdb)
        for p in patches.data:
            if p.use_after_regenerate:
                pg.addpostregenerateline(p.return_TcL())
            else:
                pg.addline(p.return_TcL())
        for S in ssbonds.data:
            # a disulfide is the DISU patch between the two CYS; in preserve mode the ssbond's
            # chainIDs are the PSF segids (no biological-assembly transform to remap through).
            pg.addline(f'patch DISU {S.chainID1}:{S.resid1.resid} {S.chainID2}:{S.resid2.resid}')
        identity_transform = None
        if needs_molecule:
            identity_transform = self.base_molecule.active_biological_assembly.transforms.data[0]
        if len(links) > 0:
            # a link's patch (e.g. NGLB for an N-glycan) is resolved from the residues' internal
            # coordinates; assign the base molecule's residues, then emit via the scripter using the
            # identity assembly transform (single-image, chainIDmap == identity for a pre-built system).
            _, ignored_links = links.assign_residues(self.base_molecule.asymmetric_unit.residues)
            if ignored_links:
                logger.warning(f'psfgen preserve: {len(ignored_links)} link(s) referenced residues not '
                               f'found in the incoming structure and were skipped: '
                               f'{", ".join(str(L) for L in ignored_links)}')
            pg.write_links(links, identity_transform)
        if len(grafts) > 0:
            self._emit_grafts_preserve(pg, grafts, identity_transform)
        # any edit that adds atoms (guesscoord) or changes connectivity (regenerate); a bare
        # pass-through needs neither.
        touch = len(patches) > 0 or len(ssbonds) > 0 or len(links) > 0 or len(grafts) > 0
        pg.writescript(self.basename, guesscoord=touch, regenerate=touch)
        result = pg.runscript(keep_tempfiles=True)
        if result != 0:
            self.result = result
            return result
        self.register(self.basename, key='tcl', artifact_type=PsfgenInputScriptArtifact)
        self.register(self.basename, key='log', artifact_type=PsfgenLogFileArtifact)
        self.register(dict(
            pdb=PDBFileArtifact(self.basename, pytestable=True),
            psf=PSFFileArtifact(self.basename, pytestable=True)), key='state', artifact_type=StateArtifacts)
        self.strip_remarks()
        self.result = 0
        # coord torsion rotations run in numpy on the just-written state via coormods() (base
        # molecule already built above when present).
        self.coormods()
        return self.result

    def _emit_grafts_preserve(self, pg, grafts, identity_transform):
        """Emit additive grafts onto a readpsf-loaded system.

        A graft extends a glycan by aligning its source *index* residues onto the target *receiver*
        and carrying the source *donor* residues onto it.  In the build path the donor residues join
        the receiver's segment; a readpsf'd segment is immutable, so here they go into a **fresh
        segment** and the receiver->graft bond is patched across.  Only *additive* grafts fit: if the
        receiver has a downstream group in the base, the graft would *replace* it (removing residues =
        re-segmenting) -- that is rejected as P3.
        """
        from copy import deepcopy
        from ..molecule.molecule import Molecule
        from ..objs.link import LinkList
        from ..objs.resid import ResID

        base_residues = self.base_molecule.asymmetric_unit.residues
        # The prebuilt base molecule (parsed from the PDB) leaves atom.elem unset; the graft aligner
        # (write_graft_presegment) fits heavy atoms via `elem != 'H'`, and the donor -- loaded fresh
        # via from_pdb -- does have elem set.  Populate elem from the atom name here so the receiver
        # (tgt_fit) and donor (src_fit) exclude hydrogens consistently (otherwise the Kabsch fit sees
        # mismatched atom counts).
        for r in base_residues.data:
            for a in r.atoms:
                if not a.elem:
                    stripped = a.name.lstrip('0123456789')
                    a.elem = 'H' if stripped[:1] == 'H' else (stripped[:1] if stripped else '')
        used_segnames = set(self.base_molecule.asymmetric_unit.segments.segnames)
        graft_links = LinkList([])
        for i, g in enumerate(grafts.data):
            # 1. donor coordinates: use a local <source_pdbid>.pdb if present, else fetch from RCSB
            if g.source_pdbid not in self.molecules:
                self.molecules[g.source_pdbid] = Molecule(source={
                    'source_db': 'rcsb', 'source_id': g.source_pdbid, 'file_format': 'PDB',
                    'sequence': {'skip_glycan_renaming': True}})
            g.activate(deepcopy(self.molecules[g.source_pdbid]))
            # 2. resolve the receiver in the base; guard the additive-only constraint
            g.assign_receiver_residues(base_residues)
            outermost = g.residues[-1]
            downstream, _ = outermost.get_down_group()
            if downstream:
                raise PestiferBuildError(
                    f'Graft {g.shortcode()} targets receiver {g.chainID}:{g.target_root.resid}, which has '
                    f'{len(downstream)} residue(s) downstream in the incoming structure. Applying it would '
                    f'*replace* that existing glycan -- removing residues, i.e. re-segmenting, which the '
                    f'readpsf-preserve path cannot do (planned as P3). Only additive grafts (onto a '
                    f'terminal receiver with no downstream group) are supported here.')
            # 3. fresh segment for the donor residues; promote their resids
            graft_segname = f'GRF{i}'
            while graft_segname in used_segnames:
                graft_segname += 'X'
            used_segnames.add(graft_segname)
            g.graft_segname = graft_segname
            g.set_internal_resids(ResID(1))
            # 4. author the aligned donor PDB (segname == graft_segname; unused `segment` arg -> None)
            pg.write_graft_presegment(g, None)
            # 5. build the fresh segment from that PDB and load its coordinates
            pg.addline(f'segment {graft_segname} ' + '{')
            pg.addline(f'pdb {g.segfile}', indents=1)
            pg.addline('}')
            pg.addline(f'coordpdb {g.segfile} {graft_segname}')
            # 6. collect the glycan's internal bonds and the receiver->graft bond; set their segids
            #    (donor side -> the fresh segment; receiver side -> the receiver residue's segment).
            recv_seg = getattr(g.residues[0], 'segname', None) or g.residues[0].chainID
            for L in g.donor_internal_links.data:
                L.segname1 = graft_segname
                L.segname2 = graft_segname
            for L in g.donor_external_links.data:
                if L.residue1 in g.residues.data:
                    L.segname1, L.segname2 = recv_seg, graft_segname
                else:
                    L.segname1, L.segname2 = graft_segname, recv_seg
            graft_links.data.extend(g.donor_internal_links.data)
            graft_links.data.extend(g.donor_external_links.data)
        if len(graft_links) > 0:
            pg.write_links(graft_links, identity_transform)

    def coormods(self):
        """
        Perform coordinate modifications based on the specifications provided in the task.
        """
        coormods = self.objmanager.get('coord',{})
        logger.debug(f'psfgen task has {len(coormods)} coormods:')
        logger.debug(';'.join([str(_) for _ in coormods]))

        if coormods:
            logger.debug(f'performing coormods')
            for objtype, objlist in coormods.items():
                if len(objlist) == 0:
                    continue
                self.next_basename(objtype)
                state: StateArtifacts = self.get_current_artifact('state')
                if objtype in ('irotations', 'crotations'):
                    # internal-coordinate (torsion) rotations -- applied in pure numpy, once per
                    # biological-assembly image (chainIDmap remaps the crotation onto each copy).
                    if self._apply_python_crotations(objlist, state) != 0:
                        self.result = 1
                        return
                    self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf,
                                       xsc=state.xsc), key='state', artifact_type=StateArtifacts)
                    continue
                if objtype == 'orient':
                    if self.base_molecule.obstacle_coords() is not None:
                        # obstacles stay in the source frame; orienting the build would leave
                        # every modeler steering clear of where they no longer are
                        raise PestiferBuildError('source.obstacles cannot be combined with an '
                                                 'orient coormod: the obstacles are not moved '
                                                 'with the structure')
                    # principal-axis reorientation of the whole molecule -- pure numpy
                    if self._apply_python_orient(objlist, state) != 0:
                        self.result = 1
                        return
                    self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf,
                                       xsc=state.xsc), key='state', artifact_type=StateArtifacts)
                    continue
                # transrot / align / transfer_coords: the same numpy applier manipulate uses
                if self._apply_python_coormods(objtype, objlist, state) != 0:
                    self.result = 1
                    return
                self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf,
                                   xsc=state.xsc), key='state', artifact_type=StateArtifacts)

    def _apply_python_crotations(self, objlist, state: StateArtifacts) -> int:
        """Apply irotations/crotations to the built psf/pdb in numpy, once per assembly image, and
        write ``{basename}.pdb``.  Returns 0 on success, 1 if a rotation could not be applied."""
        from ..molecule.coordmanip import CoordManipulator, CoordManipulateError
        cm = CoordManipulator(state.psf.name, state.pdb.name)
        try:
            for transform in self.base_molecule.active_biological_assembly.transforms.data:
                for crot in objlist:
                    cm.apply_crot(crot, chainIDmap=transform.chainIDmap)
        except CoordManipulateError as e:
            logger.error(f'psfgen crotations: {e}')
            return 1
        cm.write_pdb(f'{self.basename}.pdb')
        return 0

    def _apply_python_orient(self, objlist, state: StateArtifacts) -> int:
        """Apply principal-axis orient(s) to the built psf/pdb in numpy, writing ``{basename}.pdb``."""
        from ..molecule.coordmanip import CoordManipulator, CoordManipulateError
        cm = CoordManipulator(state.psf.name, state.pdb.name)
        try:
            for orient in objlist:
                cm.apply_orient(orient)
        except CoordManipulateError as e:
            logger.error(f'psfgen orient: {e}')
            return 1
        cm.write_pdb(f'{self.basename}.pdb')
        return 0

    def declash(self):
        """
        Manages the declashing of protein loops and glycans
        """
        self.min_loop_length = self.specs['source'].get('sequence',{}).get('loops',{}).get('min_loop_length',0)
        self.declash_counts = self.base_molecule.loop_counts(min_loop_length=self.min_loop_length)
        num_images = self.base_molecule.num_images()
        for segtype in ['protein','nucleicacid']:
            self.declash_counts[segtype] *= num_images
        self.declash_counts['glycan'] = self.base_molecule.nglycans() * num_images
        # Close interior loops now, with the following ligate task's settings, rather than leave
        # guesscoord's placement for the first minimize to pull out of whatever it was built
        # through (LoopClosureMixin).  A closed loop needs no random declash, which would only
        # undo the closure.
        ligate = self.next_specs('ligate')
        close_now = (self.declash_counts['protein'] > 0 and ligate is not None
                     and str(ligate.get('method', 'ccd')).casefold() == 'ccd')
        if close_now:
            ccd = ligate.get('ccd', {}) or {}
            logger.info(f'psfgen: closing and bonding {self.declash_counts["protein"]} interior '
                        f'loop(s) now, with the following ligate task\'s ccd settings (ensemble '
                        f'{ccd.get("ensemble", 10)}, refine {ccd.get("refine", 250)}), so the first '
                        f'minimize sees them closed instead of as built')
            result = self.close_and_connect_loops(ligate)
            if result != 0:
                return result
        for segtype,speckey in zip(['protein','nucleicacid','glycan'],['loops','loops','glycans']):
            if segtype == 'protein' and close_now:
                continue
            if self.declash_counts[segtype]>0 and self.specs['source']['sequence'][speckey]['declash']['maxcycles']>0:
                logger.debug(f'Declashing {self.declash_counts[segtype]} {segtype} segments')
                self.declash_segtype(self.specs['source']['sequence'][speckey]['declash'], segtype=segtype)
        # Model built terminal tails (opted in via build_zero_occupancy_*/include_terminal_loops)
        # with the free-tail modeler, so a tail gets the same realistic, clash-filtered backbone the
        # interior CCD closer gives a loop instead of guesscoord's extended arm.
        self.model_terminal_tails()
        # A grafted glycan bond can thread through a protein/glycan ring with no atomic clash, so
        # the clash-count declash above cannot see it.  Detect such topological piercings and
        # rotate the glycan pendant out of the ring here, before the structure is written --
        # ideally making a downstream ring_check task unnecessary.
        self.resolve_glycan_piercings()
        return 0

    def model_terminal_tails(self):
        """
        Model built protein terminal tails with the free-tail modeler -- the terminal analogue
        of the interior-loop CCD closer.

        A tail opted in via ``build_zero_occupancy_[NC]_termini`` / ``include_terminal_loops`` is
        emitted by psfgen as an arbitrary extended ``guesscoord`` arm. Here each such tail's
        backbone is replaced by a Ramachandran-seeded, clash-filtered conformation (rigidly
        anchored at its resolved junction; no closure, since a tail has a free end), so terminal
        residues are modeled to the same standard as interior loops. Best-effort and
        coordinate-only (the PSF is unchanged); a downstream ``minimize`` relaxes residual soft
        overlaps, exactly as for interior loops. Toggle ``loops.declash.model_tails`` (default on).
        """
        specs = self.specs['source']['sequence']['loops']['declash']
        if not specs.get('model_tails', True):
            return
        tails = self.base_molecule.protein_terminal_tails()
        if not tails:
            return
        # A user who explicitly positions a tail (e.g. an `alpha` crotation folding it into a
        # helix) must get that conformation: crotations run before this step, so skip remodeling
        # any tail a crotation targets rather than silently overwriting it with a coil.
        targeted = self._crotation_targeted_resids()
        if targeted:
            kept = []
            for t in tails:
                tset = targeted.get(t['segname'], set())
                if tset and any(_resid_seqnum(r) in tset for r in t['tail_resids']):
                    logger.info(f"psfgen/model-tails: tail {t['segname']}:{t['tail_resids'][0]}-"
                                f"{t['tail_resids'][-1]} is positioned by a user crotation; leaving "
                                f"its conformation as built.")
                    continue
                kept.append(t)
            tails = kept
        if not tails:
            return
        import numpy as np
        from ..psfutil.tail_model import model_one_tail
        from ..psfutil.loop_ccd import loop_atoms_from_pdb
        from ..util.coord import pdb_replace_coords
        self.next_basename('model-tails')
        state: StateArtifacts = self.get_current_artifact('state')
        src_pdb = state.pdb.name
        ensemble = int(specs.get('tail_ensemble', 10))
        # Every model-built residue (interior loops + all tails) holds throwaway guesscoord
        # coords at this point, so exclude all of them from every tail's clash environment --
        # only the resolved structure is a real steric backdrop.
        modeled_specs = [(g['segname'], g['loop_resids']) for g in self.base_molecule.protein_loop_gaps()]
        modeled_specs += [(t['segname'], t['tail_resids']) for t in tails]
        all_modeled_serials = set()
        for segname, resids in modeled_specs:
            _o, _c, ser = loop_atoms_from_pdb(src_pdb, resids, segname=segname)
            all_modeled_serials.update(ser)
        all_modeled_serials = sorted(all_modeled_serials)
        new_coords = {}
        placed_tails = []      # heavy coords of tails already modeled this pass
        rotation_report = []   # (tag, segname, rotation rows) per tail, for the provenance file
        tail_serials = set()   # all model-built tail atom serials (movers for piercing resolution)
        for k, t in enumerate(tails):
            extra_env = np.vstack(placed_tails) if placed_tails else None
            res = model_one_tail(src_pdb, t['segname'], t['tail_resids'], t['anchor_resid'],
                                 t['end'], all_modeled_serials,
                                 seed=self.declash_seed() + k, ensemble=ensemble,
                                 extra_env=self.with_obstacles(extra_env))
            placed_tails.append(res['heavy'])
            rep = res['rep']
            tag = (f"{t['segname']}:{t['tail_resids'][0]}-{t['tail_resids'][-1]} "
                   f"({t['end']}-term, len {len(t['tail_resids'])})")
            rotation_report.append((tag, t['segname'], res.get('rotations', [])))
            deep = rep['n_deep'] + rep['n_env_deep']
            soft = rep['n_soft'] + rep['n_env_soft']
            if deep:
                logger.info(f'psfgen/model-tails: tail {tag} modeled with {deep} deep + {soft} soft '
                            f'overlaps (worst {rep["worst"]:.2f} A) -- a downstream minimize relaxes these.')
            else:
                logger.debug(f'psfgen/model-tails: tail {tag} modeled clash-free ({soft} soft).')
            for j, serial in enumerate(res['serials']):
                new_coords[serial] = res['modeled'][j]
            tail_serials.update(res['serials'])
        out_pdb = f'{self.basename}.pdb'
        serial_list = sorted(new_coords)
        coords_arr = np.array([new_coords[s] for s in serial_list])
        row_of_serial = {s: i for i, s in enumerate(serial_list)}
        pdb_replace_coords(src_pdb, out_pdb, coords_arr, row_of_serial)
        self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf,
                           xsc=getattr(state, 'xsc', None)), key='state', artifact_type=StateArtifacts)
        self.write_rotation_report(rotation_report, kind='terminal tail modeling')
        logger.info(f'psfgen: modeled {len(tails)} terminal tail(s) -> {self.basename}.pdb')
        if specs.get('check_piercings', True):
            self.resolve_tail_piercings(sorted(tail_serials))

    def _crotation_targeted_resids(self):
        """
        ``{segname: {resid_seqnum, ...}}`` that user backbone crotations explicitly position,
        expanded over the biological-assembly images (``chainIDmap``).

        Crotations run before the tail modeler, so a residue a user positioned (e.g. an ``ALPHA``
        crotation folding a tail into a helix) must be left as built -- the modeler consults this to
        skip such tails. Only chain/resid-range backbone rotations (PHI/PSI/OMEGA/ALPHA) contribute;
        side-chain (CHI) and glycan-pendant rotations do not target tail backbones.
        """
        out = {}
        objmgr = getattr(self, 'objmanager', None)
        if objmgr is None:
            return out
        coormods = objmgr.get('coord', {}) or {}
        crots = list(coormods.get('crotations', []) or []) + list(coormods.get('irotations', []) or [])
        if not crots:
            return out
        ba = self.base_molecule.active_biological_assembly
        for transform in ba.transforms:
            cm = transform.chainIDmap
            for crot in crots:
                chain = getattr(crot, 'chainID', None)
                r1 = getattr(crot, 'resid1', None)
                if not chain or r1 is None:
                    continue
                seg = cm.get(chain, chain)
                lo = r1.resseqnum
                r2 = getattr(crot, 'resid2', None)
                hi = r2.resseqnum if r2 is not None else lo
                for r in range(min(lo, hi), max(lo, hi) + 1):
                    out.setdefault(seg, set()).add(r)
        return out

    def resolve_tail_piercings(self, tail_serials):
        """Detect and clear any ring piercing caused by a model-built terminal-tail backbone bond,
        by rotating the offending tail sub-branch out of the ring.

        A threading has no atomic clash, so the tail modeler's declash cannot see it; this scan
        catches the rare case where a modeled tail spears a proline/aromatic/sugar ring. A tail has
        a free end, so swinging its distal portion about a backbone bridge is unconstrained. Shares
        the glycan-graft resolution engine (:func:`~pestifer.psfutil.ring_resolve.resolve_model_built_piercings`);
        best-effort and non-fatal (toggle ``loops.declash.check_piercings``).
        """
        if not tail_serials:
            return
        from ..psfutil.ring_resolve import resolve_model_built_piercings
        state: StateArtifacts = self.get_current_artifact('state')
        xsc = state.xsc.name if getattr(state, 'xsc', None) else None
        self.next_basename('tail-piercing-check')
        fixed_pdb, unresolved = resolve_model_built_piercings(
            state.psf.name, state.pdb.name, xsc, self.basename, tail_serials,
            segtypes=['protein', 'glycan'], mover_kind='tail')
        if fixed_pdb is not None:
            shutil.copy(fixed_pdb, f'{self.basename}.pdb')
            self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf,
                               xsc=getattr(state, 'xsc', None)),
                          key='state', artifact_type=StateArtifacts)
            logger.info(f'Resolved terminal-tail ring-piercing(s) -> {self.basename}.pdb')
        if unresolved:
            logger.warning(f'{len(unresolved)} terminal-tail ring-piercing(s) could not be cleared '
                           f'by rotation.  Unless a later ring_check clears it, terminate will '
                           f'refuse to package the result -- after all the MD.  Rebuilding with a '
                           f'different --seed models the tail differently:')
            for p in unresolved:
                ee, er = p['piercee'], p['piercer']
                logger.warning(f'  ring of {ee.get("resname", "?")} {ee["segname"]}-{ee["resid"]} '
                               f'pierced by a bond in tail {er["segname"]}-{er["resid"]}')

    def resolve_glycan_piercings(self):
        """Detect ring piercings caused by grafted/model-built glycan bonds and clear each by
        rotating the offending glycan sub-branch out of the ring (see
        :func:`~pestifer.psfutil.ring_resolve.resolve_glycan_piercings`).

        Runs whenever the base molecule carries glycans, independent of the clash-count declash
        cycles (a piercing has no atomic clash).  Disabled with
        ``glycans.declash.check_piercings: false``.  Best-effort and non-fatal: a piercing no
        rotation clears is reported as a warning, leaving a downstream ``ring_check`` (if any) to
        attempt further resolution.
        """
        declash_specs = self.specs.get('source', {}).get('sequence', {}).get('glycans', {}).get('declash', {})
        if not declash_specs.get('check_piercings', True):
            return
        if self.declash_counts.get('glycan', 0) <= 0:
            return
        from ..psfutil.ring_resolve import resolve_glycan_piercings as _resolve
        state: StateArtifacts = self.get_current_artifact('state')
        xsc = state.xsc.name if getattr(state, 'xsc', None) else None
        self.next_basename('glycan-piercing-check')
        logger.debug('Checking grafted glycans for ring piercings')
        fixed_pdb, unresolved = _resolve(state.psf.name, state.pdb.name, xsc, self.basename,
                                         segtypes=['protein', 'glycan'])
        if fixed_pdb is not None:
            shutil.copy(fixed_pdb, f'{self.basename}.pdb')
            self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf,
                               xsc=getattr(state, 'xsc', None)),
                          key='state', artifact_type=StateArtifacts)
            logger.info(f'Resolved glycan ring-piercing(s) at graft time -> {self.basename}.pdb')
        # The scan covers every protein and glycan ring, so it also sees piercings no glycan is
        # part of.  Those are not this pass's to report as glycan failures: in the 3.29.8 sweep all
        # 51 such lines (examples 8, 11, 14) were protein-protein, and in example 14 every one
        # involved a residue model-built in a loop that `ligate` had not yet closed -- temporary
        # geometry with its own check after closure.  Reported under the glycan header with a
        # prediction that terminate would refuse, they were wrong 8 times in 9, while the one
        # piercing that did stop a build came from loop closure.
        def _glycan(p):
            return 'glycan' in (p['piercer'].get('segtype'), p['piercee'].get('segtype'))
        glycan_unresolved = [p for p in unresolved if _glycan(p)]
        other = [p for p in unresolved if not _glycan(p)]
        if glycan_unresolved:
            logger.warning(f'{len(glycan_unresolved)} glycan ring-piercing(s) could not be cleared '
                           f'by glycan rotation at graft time.  terminate refuses to package a '
                           f'structure that still carries one, so if the minimizations and any '
                           f'later ring_check (it can also rotate aromatic side chains) do not '
                           f'clear it, the build stops there.  Rebuilding with a different --seed '
                           f'draws different glycan poses:')
            for p in glycan_unresolved:
                logger.warning(f'  {self._describe_piercing(p)}')
        if other:
            kinds = sorted({f'{p["piercee"].get("segtype", "?")}-{p["piercer"].get("segtype", "?")}'
                            for p in other})
            logger.info(f'{len(other)} ring piercing(s) at graft time involve no glycan '
                        f'({", ".join(kinds)}); glycan rotation does not address them.  A '
                        f'piercing by a model-built loop is checked again once ligate closes the '
                        f'loop, and terminate checks the final structure.')
            for p in other:
                logger.debug(f'  {self._describe_piercing(p)}')

    @staticmethod
    def _describe_piercing(p):
        ee, er = p['piercee'], p['piercer']
        return (f'ring of {ee.get("resname","?")} {ee["segname"]}-{ee["resid"]} ({ee.get("segtype","?")}) '
                f'pierced by a bond in {er.get("resname","?")} {er["segname"]}-{er["resid"]} '
                f'({er.get("segtype","?")})')

    def resi_topologies(self):
        """
        Collect the topology files that are needed for the residues in the base molecule.
        """
        resis = set([x.resname for x in self.base_molecule.asymmetric_unit.residues.data])
        logger.debug(f'Residue names in base molecule: {resis}')
        CC = self.resource_manager.charmmff_content
        new_topfiles = set()
        for resname in resis:
            topfile = CC.get_topfile_of_resname(resname)
            if topfile:
                new_topfiles.add(topfile)
            else:
                raise PestiferBuildError(f'No topology file found for residue name {resname}')
        return list(new_topfiles)

    def mutation_topologies(self):
        """
        Collect the topology files needed for the residues a ``mutations`` mod introduces.

        A mutation is emitted as a psfgen ``mutate`` command inside the segment stanza; it never
        changes the molecule's own residue list.  So :meth:`resi_topologies`, which walks that
        list, sees the residue that is being mutated AWAY and never the one being mutated TO --
        and psfgen stops with ``unknown residue type`` for any target whose defining topology is
        not loaded for some other reason.

        That is how the modified amino acids CHARMM defines in non-default streams became
        unreachable by mutation while being perfectly reachable when they arrived in the input:
        a deposited ``SEP`` is in the residue list and pulls its own topology in, an introduced
        one is not.  ``SEP``, ``TPO`` and ``PTR`` all live in
        ``toppar_all36_prot_na_combined.str``, so all three phosphorylations were affected.

        A target the force field does not define at all is left alone here, not raised on:
        psfgen reports it by name, and mutating to a nonexistent residue is the user's error to
        see rather than a topology-resolution failure to guess at.
        """
        objmanager = self.base_molecule.objmanager
        seqmods = objmanager.get('seq', {})
        CC = self.resource_manager.charmmff_content
        new_topfiles = set()
        for mutation in seqmods.get('mutations', []):
            topfile = CC.get_topfile_of_resname(mutation.newresname)
            if topfile:
                new_topfiles.add(topfile)
            else:
                logger.debug(f'no topology file defines {mutation.newresname!r}; leaving it to psfgen')
        return list(new_topfiles)

    def patch_topologies(self):
        """
        Collect the topology files that are needed for the patches and links in the base molecule.
        This method retrieves the CHARMMFF topology files associated with the patches and links defined 
        in the base molecule's object manager.
        """
        objmanager = self.base_molecule.objmanager
        seqmods = objmanager.get('seq', {})
        patches = seqmods.get('patches', [])
        CC = self.resource_manager.charmmff_content
        new_topfiles = set()
        # logger.debug(f'New topologies: {new_topfiles}')
        for patch in patches:
            topfile = CC.get_topfile_of_resname(patch.patchname)
            if topfile:
                new_topfiles.add(topfile)
        # logger.debug(f'New topologies: {new_topfiles}')
        topomods = objmanager.get('topol', {})
        links = topomods.get('links', [])
        for link in links:
            topfile = CC.get_topfile_of_resname(link.patchname)
            if topfile:
                new_topfiles.add(topfile)
        # logger.debug(f'New topologies: {new_topfiles}')
        return list(new_topfiles)

    def psfgen(self):
        """
        Run the psfgen process to generate a PSF and PDB fileset from the base molecule.
        """
        self.next_basename('build')
        pg: PsfgenScripter = self.scripters['psfgen']
        required_topology_files = list(set(self.patch_topologies() + self.resi_topologies()
                                           + self.mutation_topologies()))
        pg.newscript(self.basename, additional_topologies=required_topology_files)
        pg.set_molecule(self.base_molecule, altcoords=self.specs.get('source', {}).get('altcoords', None))
        pg.describe_molecule(self.base_molecule)
        pg.writescript(self.basename)
        result = pg.runscript(keep_tempfiles=True)
        if result != 0:
            return result
        # register PSF, PDB, log, and all charmmff files in the pipeline context
        self.register(self.basename, key='tcl', artifact_type=PsfgenInputScriptArtifact)
        self.register(self.basename, key='log', artifact_type=PsfgenLogFileArtifact) 
        self.register(dict(
            pdb=PDBFileArtifact(self.basename, pytestable=True), 
            psf=PSFFileArtifact(self.basename, pytestable=True)), key='state', artifact_type=StateArtifacts)
        self.register([CharmmffTopFileArtifact(x) for x in pg.topologies if x.endswith('.rtf')], key='charmmff_topfiles', artifact_type=CharmmffTopFileArtifacts)
        self.register([CharmmffStreamFileArtifact(x) for x in pg.topologies if x.endswith('.str')], key='charmmff_streamfiles', artifact_type=CharmmffStreamFileArtifacts)
        self.register([PDBFileArtifact(x) for x in pg.F if x.endswith('.pdb')], key='psfgen_temp_pdbs', artifact_type=PDBFileArtifactList)
        self.pipeline.show_artifacts(header='Artifacts after psfgen')
        self.strip_remarks()
        self._assert_coordinates_set()
        return 0

    # common monatomic ions whose PDB residue name differs from (and, as with calcium, can collide
    # with) the CHARMM residue name.  A bare (monatomic) residue with one of these PDB names is
    # unambiguously the ion, but psfgen would build the same-named CHARMM/CGenFF residue instead --
    # so pestifer stops early and tells the user the alias to add.  Mapping: PDB resname ->
    # (CHARMM resname, element).  For a monatomic ion the atom name equals the residue name on both
    # sides, so the atom alias is "<CHARMM> <PDB> <CHARMM>".
    _ION_PDB_TO_CHARMM = {
        'CA':  ('CAL', 'calcium'),
        'NA':  ('SOD', 'sodium'),
        'K':   ('POT', 'potassium'),
        'CL':  ('CLA', 'chloride'),
        'ZN':  ('ZN2', 'zinc'),
        'CS':  ('CES', 'cesium'),
        'RB':  ('RUB', 'rubidium'),
        'LI':  ('LIT', 'lithium'),
        'CD':  ('CD2', 'cadmium'),
    }

    def _check_ion_aliases(self):
        """Hard-error *before* running psfgen if the input contains a monatomic ion whose PDB
        residue name must be aliased to a differently-named CHARMM residue (e.g. calcium ``CA`` ->
        ``CAL``) and no such residue alias is configured.

        Left un-aliased, psfgen builds the same-named CHARMM/CGenFF residue (a multi-atom organic
        molecule, for ``CA``) and cannot place its extra atoms -- which the origin-coordinate guard
        would later catch, but only after a wasted build.  This stops early with the exact aliases
        to add, and never silently reinterprets the user's input.
        """
        pg: PsfgenScripter = self.scripters['psfgen']
        residue_aliases = (getattr(pg, 'psfgen_config', {}) or {}).get('aliases', {}).get('residue', []) or []
        already_aliased = {entry.split()[0] for entry in residue_aliases if entry.split()}
        problems = {}  # pdb_resname -> [residue labels]
        for res in self.base_molecule.asymmetric_unit.residues.data:
            rn = res.resname
            if rn in self._ION_PDB_TO_CHARMM and rn not in already_aliased and len(res.atoms) == 1:
                problems.setdefault(rn, []).append(f'{res.chainID}{res.resid.resid}')
        if not problems:
            return
        described = '; '.join(
            f'{rn} ({self._ION_PDB_TO_CHARMM[rn][1]}) at {", ".join(labels)}'
            for rn, labels in sorted(problems.items()))
        res_aliases = ', '.join(f'"{rn} {self._ION_PDB_TO_CHARMM[rn][0]}"' for rn in sorted(problems))
        atom_aliases = ', '.join(f'"{self._ION_PDB_TO_CHARMM[rn][0]} {rn} {self._ION_PDB_TO_CHARMM[rn][0]}"'
                                 for rn in sorted(problems))
        raise PestiferBuildError(
            f'The input contains monatomic ion residue(s) whose PDB name must be aliased to the '
            f'CHARMM ion residue before psfgen (otherwise psfgen builds the wrong, same-named '
            f'residue and cannot place its atoms): {described}.\n'
            f'Add to your config:\n'
            f'    psfgen:\n'
            f'      aliases:\n'
            f'        residue: [{res_aliases}]\n'
            f'        atom: [{atom_aliases}]')

    @staticmethod
    def _residues_label(residues) -> str:
        """``B:109-111``, with the author's numbering appended when the input carries a different
        one (an mmCIF file is read by its label numbering: 8FAD's B 109-111 is the author's C
        141-143)."""
        def span(chain, ids):
            ids = [str(i) for i in ids]
            return f'{chain}:{ids[0]}' if len(ids) == 1 else f'{chain}:{ids[0]}-{ids[-1]}'
        label = span(residues[0].chainID, [r.resid.resid for r in residues])
        auth = [getattr(r, 'auth_seq_id', None) for r in residues]
        chain = getattr(residues[0], 'auth_asym_id', None)
        if None not in auth and chain:
            alt = span(chain, auth)
            if alt != label:
                label += f' (author {alt})'
        return label

    def _widen_unclosable_gaps(self):
        """Before psfgen, widen each interior gap that cannot close against its deposited anchors
        (:meth:`Molecule.widen_unclosable_gaps`), and say what was released.

        Built as deposited, such a gap comes out with a cis bond or a D residue at a junction:
        8FAD's three gp120 V1 gaps gave three D-Ser112 in example 9.  Releasing the flanking residue
        on each side let all of it close trans and L, with the rebuilt anchors within 0.9 A of
        their deposited positions.  On by default (``loops.widen_unclosable``); widening needs a
        later ``ligate`` task to close the loop, so without one the gap is only reported.
        """
        loops = self.specs['source'].get('sequence', {}).get('loops', {})
        widen = loops.get('widen_unclosable', True)
        has_ligate = self.followed_by('ligate')
        found = self.base_molecule.widen_unclosable_gaps(release=widen and has_ligate)
        for f in found:
            gap = self._residues_label(f['gap'])
            if not f['closes']:
                logger.warning(
                    f'{gap}: cannot close against its resolved anchors, even with up to '
                    f'{self.base_molecule.WIDEN_MAX_PER_SIDE} residues released on each side (a '
                    f'disulfide, link or chain break stops it); built as deposited, expect a cis bond '
                    f'or a D residue at a junction.')
                continue
            released = ', '.join(self._residues_label([r]) for r in f['released'])
            if widen and has_ligate:
                logger.warning(
                    f'{gap}: cannot close against its resolved anchors as deposited; released '
                    f'{released} into the loop, which ligate rebuilds and closes through them '
                    f'(source.sequence.loops.widen_unclosable: false to keep them).')
            else:
                why = ('widen_unclosable is false' if not widen
                       else 'no ligate task follows to close a widened loop')
                logger.warning(
                    f'{gap}: cannot close against its resolved anchors as deposited, and would '
                    f'close with {released} released into the loop; not released because {why}.  '
                    f'Built as deposited, expect a cis bond or a D residue at a junction.')

    def _assert_coordinates_set(self):
        """Hard-error if the psfgen output PDB contains atoms left at the origin (0,0,0).

        psfgen writes any atom whose coordinates it could neither read from the input nor guess at
        exactly ``0.000 0.000 0.000``.  This happens when a PDB residue *name* reaches a CHARMM
        residue whose atom names the input does not use -- classically a monatomic metal ion (e.g.
        calcium named ``CA``, which matches a CGenFF organic residue), but also any residue defined
        twice, since psfgen keeps the first definition (CGenFF's pre-2015 NAD hid the nucleotide
        stream's PDB-named NAD until pestifer renamed it).  The ion alias is suggested only for a
        one- or two-letter name, where it is the likely cause.  Left
        unchecked these origin atoms make the following minimization blow up, and pestifer would
        otherwise treat the psfgen output as a successful build.
        """
        state: StateArtifacts = self.get_current_artifact('state')
        pdb = state.pdb.name
        if not pdb or not os.path.exists(pdb):
            return
        residues = {}
        with open(pdb) as f:
            for line in f:
                if line[:6] in ('ATOM  ', 'HETATM') and line[30:54] == '   0.000   0.000   0.000':
                    resname, chain, resid = line[17:21].strip(), line[21].strip(), line[22:26].strip()
                    residues[(resname, chain, resid)] = residues.get((resname, chain, resid), 0) + 1
        if not residues:
            return
        n_atoms = sum(residues.values())
        reslist = ', '.join(f'{rn} {ch}{rid} ({n} atom{"s" if n != 1 else ""})'
                            for (rn, ch, rid), n in sorted(residues.items()))
        message = (f'psfgen left {n_atoms} atom(s) at the origin (0,0,0) in {pdb}: their coordinates '
                   f'could not be read from the input or guessed. Affected residue(s): {reslist}.\n'
                   f'The input\'s atom names did not match the CHARMM residue psfgen used for that name '
                   f'(psfgen\'s log says "failed to set coordinate" for each), and its internal '
                   f'coordinates could not place the rest. Check which topology file defines the '
                   f'residue: psfgen keeps the first definition of a name it reads.')
        # a one- or two-letter name is most likely a metal ion caught by a same-named organic residue
        if any(len(rn) <= 2 and rn.isalpha() for rn, _, _ in residues):
            message += ('\nA monatomic ion named like an element (e.g. calcium named CA, which matches a '
                        'CGenFF organic residue) is the usual case. Alias it to the CHARMM ion residue; '
                        'for calcium that is:\n'
                        '    psfgen:\n'
                        '      aliases:\n'
                        '        residue: ["CA CAL"]\n'
                        '        atom: ["CAL CA CAL"]')
        raise PestiferBuildError(message)

    def strip_remarks(self):
        """
        Strip REMARK lines from the PDB file generated by psfgen.
        This method removes any REMARK lines from the PDB file to ensure that it contains only the relevant atomic coordinates and structure information.
        """
        state: StateArtifacts = self.get_current_artifact('state')
        pdb = state.pdb.name
        if not pdb:
            logger.warning('No PDB file found to strip remarks from.')
            return
        if not os.path.exists(pdb):
            logger.warning(f'PDB file {pdb} does not exist, cannot strip remarks.')
            return
        logger.debug(f'Stripping REMARK lines from {pdb}.')
        with open(pdb, 'r') as infile:
            lines = infile.readlines()
        with open(pdb, 'w') as outfile:
            for line in lines:
                if not line.startswith('REMARK'):
                    outfile.write(line)
        self.register(dict(
            pdb=PDBFileArtifact(self.basename, pytestable=True), 
            psf=state.psf), key='state', artifact_type=StateArtifacts)

    def declash_segtype(self, specs: dict, segtype='protein'):
        """
        Dispatch declashing of a segment type (protein gap loops, nucleic-acid loops, or glycans)
        to the corresponding pure-numpy declasher.
        """
        specs_to_declashers = specs#['source']['sequence']['declash']
        if segtype == 'protein':
            self.declash_protein_loops(specs_to_declashers)
        elif segtype == 'nucleicacid':
            self.declash_na_loops(specs_to_declashers)
        elif segtype == 'glycan':
            self.declash_glycans(specs_to_declashers)
        else:
            raise PestiferBuildError(f'Unknown segment type {segtype} for declashing')

    def declash_protein_loops(self, specs: dict):
        """
        Declash model-built protein gap loops in pure numpy (no VMD): greedily wiggle each loop's
        backbone phi angles to pull the loop out of steric overlap with the surrounding structure.
        """
        cycles = specs['maxcycles']
        if not cycles:
            return
        self.next_basename('declash-loops')
        state: StateArtifacts = self.get_current_artifact('state')
        # When the free-tail modeler is on it owns every terminal tail (N- and C-terminal), so the
        # phi-wiggle handles interior loops only and does not also wiggle a C-terminal tail.
        include_c = specs['include_C_termini'] and not specs.get('model_tails', True)
        loops = self._enumerate_protein_loops(include_c_termini=include_c)
        logger.debug(f'Declashing {len(loops)} protein loops (image copies); maxcycles {cycles}')
        self._run_loop_declash(state, loops, cycles)
        self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf),
                      key='state', artifact_type=StateArtifacts)

    def _enumerate_protein_loops(self, include_c_termini=False):
        """Return ``[(segname, [resids]), ...]`` for each model-built MISSING protein loop, once per
        biological-assembly image (segname is the image's chain label)."""
        mol = self.base_molecule
        ba = mol.active_biological_assembly
        au = mol.asymmetric_unit
        min_length = self.min_loop_length
        out = []
        for S in (s for s in au.segments.data if s.segtype == 'protein'):
            n_subsegs = len(S.subsegments)
            for b in S.subsegments.data:
                is_c_terminus = (S.subsegments.index(b) == (n_subsegs - 1))
                is_processible = b.builds_as_loop(min_length)
                if is_processible and (not include_c_termini) and is_c_terminus:
                    is_processible = False
                if not is_processible:
                    continue
                # Carry the whole ResID, insertion code and all.  Unpacking it to an int
                # here is the same field-dropping the two residue lookups used to do, one
                # layer up: a loop over insertion-coded residues would address the wrong
                # ones (or none).
                resids = [r.resid for r in S.residues.data[b.bounds[0]:b.bounds[1] + 1]]
                for transform in ba.transforms:
                    out.append((transform.chainIDmap.get(S.segname, S.segname), resids))
        return out

    def _run_loop_declash(self, state, loops, cycles):
        """Load the current psf/pdb and run the numpy phi-wiggle loop declasher over each
        ``(segname, resids)`` loop against its static (non-loop) environment; write ``{basename}.pdb``."""
        from ..molecule.coordmanip import CoordManipulator, CoordManipulateError
        from ..psfutil.declash import declash_loop
        cm = CoordManipulator(state.psf.name, state.pdb.name)
        coords = cm.coords
        heavy = cm._mass > 1.1
        ridx = cm._residue_index()
        names = cm._names
        seg = np.array([a.segname for a in cm.atoms.data])
        rng = np.random.default_rng(self.declash_seed())
        not_nhn = ~np.isin(names, ['N', 'HN'])
        # obstacles ride along as extra rows: environment only, never moved
        n_sys = len(coords)
        obs = self.with_obstacles()
        if obs is not None:
            coords = np.vstack([coords, obs])
        obs_rows = np.arange(n_sys, len(coords))
        for segname, resids in loops:
            seg_mask = seg == segname
            # Match on the full resid ('100A', not 100) so the mask tracks the ResIDs above.
            loop_keys = {str(r) for r in resids}
            loop_mask = seg_mask & np.array([str(a.resid) in loop_keys for a in cm.atoms.data])
            env_heavy = np.concatenate([np.nonzero(heavy & ~loop_mask)[0], obs_rows])
            try:
                r_end = cm.residue_of_segname(segname, resids[-1])
            except CoordManipulateError:
                continue
            residues = []
            for ri in resids:
                r0 = cm.residue_of_segname(segname, ri)
                n_i = np.nonzero(seg_mask & (ridx == r0) & (names == 'N'))[0]
                ca_i = np.nonzero(seg_mask & (ridx == r0) & (names == 'CA'))[0]
                if not n_i.size or not ca_i.size:
                    continue
                movers = np.nonzero(seg_mask & (((ridx == r0) & not_nhn) | ((ridx > r0) & (ridx <= r_end))))[0]
                frag_heavy = np.nonzero(seg_mask & heavy & (ridx >= r0) & (ridx <= r_end))[0]
                residues.append({'pivot': int(n_i[0]), 'axis_to': int(ca_i[0]),
                                 'movers': movers, 'frag_heavy': frag_heavy})
            declash_loop(coords, residues, env_heavy, cycles, 2.0, rng)
        cm.coords = coords[:n_sys]
        cm.write_pdb(f'{self.basename}.pdb')

    def declash_na_loops(self, specs):
        """
        Declash nucleic-acid loops in pure numpy (no VMD): rotate each model-built NA loop's
        rotatable bonds (base groups) out of steric overlap with the rest of the structure.
        """
        cycles = specs['maxcycles']
        clashdist = specs['clashdist']
        self.next_basename('declash-na-loops')
        state: StateArtifacts = self.get_current_artifact('state')
        loops = self._enumerate_na_declash(state.psf.name)
        logger.debug(f'Declashing {len(loops)} nucleic acid loops; clashdist {clashdist}; maxcycles {cycles}')
        self._run_pendant_declash(state, loops, cycles, clashdist)
        self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf),
                      key='state', artifact_type=StateArtifacts)

    def _enumerate_na_declash(self, psf, **options):
        """Return ``[(indices, bonds, movers), ...]`` for each model-built nucleic-acid gap loop."""
        au = self.base_molecule.asymmetric_unit
        struct = PSFContents(psf, parse_topology=['bonds'])
        na_atoms: PSFAtomList = struct.atoms.get(lambda x: x.segtype == 'nucleicacid')
        if not na_atoms:
            return []
        min_length = self.min_loop_length
        include_c_termini = options.get('include_c_termini', False)
        out = []
        for S in (s for s in au.segments.data if s.segtype == 'nucleicacid'):
            n_subsegs = len(S.subsegments)
            for b in S.subsegments.data:
                lr_resid = S.residues[b.bounds[0]].resid
                rr_resid = S.residues[b.bounds[1]].resid
                is_c_terminus = (S.subsegments.index(b) == (n_subsegs - 1))
                is_processible = b.builds_as_loop(min_length)
                if is_processible and (not include_c_termini) and is_c_terminus:
                    is_processible = False
                if not is_processible:
                    continue
                loop_atoms = PSFAtomList([x for x in na_atoms.data if x.segname == S.segname
                                          and lr_resid <= x.resid <= rr_resid])
                G = [loop_atoms.graph().subgraph(c).copy()
                     for c in nx.connected_components(loop_atoms.graph())]
                assert len(G) == 1, 'NA loop has more than one connected component'
                g = G[0]
                serials = {x.serial for x in g}
                for at in g:                          # roots = atoms bonded outside the loop (both ends)
                    if any(ls not in serials for ls in (x.serial for x in at.ligands)):
                        at.is_root = True
                out.append((np.array([x.serial - 1 for x in g], dtype=int),) + self._rotatable_bonds(g))
        return out

    def declash_glycans(self, specs):
        """
        Declash glycans in the base molecule in pure numpy (no VMD): rotate each glycan's rotatable
        bonds to pull the sugar chains out of steric overlap with the rest of the structure before
        minimization.  Greedy MC scored by a heavy-atom contact count, seeded for reproducibility.
        """
        mol: Molecule = self.base_molecule
        cycles: int = specs['maxcycles']
        clashdist: float = specs['clashdist']
        if not mol.nglycans() or not cycles:
            logger.debug(f'Glycan declashing is intentionally not done.')
            return
        self.next_basename('declash-glycans')
        state: StateArtifacts = self.get_current_artifact('state')
        glycans = self._enumerate_glycan_declash(state.psf.name)
        logger.debug(f'Declashing {len(glycans)} glycans; clashdist {clashdist}; maxcycles {cycles}')
        self._run_pendant_declash(state, glycans, cycles, clashdist)
        self.register(dict(pdb=PDBFileArtifact(self.basename), psf=state.psf),
                      key='state', artifact_type=StateArtifacts)

    def _enumerate_glycan_declash(self, psf):
        """Return ``[(indices, bonds, movers), ...]`` for each glycan (0-based atom row indices):
        the pendant atoms, its rotatable bridging bonds, and the mover atoms per bond -- the
        declash inputs formerly emitted as Tcl."""
        struct = PSFContents(psf, parse_topology=['bonds'])
        glycanatoms = struct.atoms.get(lambda x: x.segtype == 'glycan')
        glycangraph = glycanatoms.graph()
        G = [glycangraph.subgraph(c).copy() for c in nx.connected_components(glycangraph)]
        out = []
        for g in G:
            serials = {x.serial for x in g}
            rooted = False
            for at in g:                              # root = the atom bonded outside the glycan
                for k, ls in enumerate(x.serial for x in at.ligands):
                    if ls not in serials:
                        at.is_root = True
                        rooted = True
                        break
                if rooted:
                    break
            assert rooted, 'Could not find a root atom for a glycan -- this is a bug'
            out.append((np.array([x.serial - 1 for x in g], dtype=int),) + self._rotatable_bonds(g))
        return out

    @staticmethod
    def _rotatable_bonds(g):
        """From a rooted pendant graph (one or more atoms flagged ``is_root`` where the group is
        anchored to the rest of the structure), return ``(bonds, movers)``: each bridging bond that
        is not a bond-to-H and not a peptide bond, cut into (bond endpoints, unrooted-side mover
        atoms).  A bond whose *both* sides carry a root (e.g. an internal backbone bond of a loop
        anchored at both ends) is not rotatable and is skipped."""
        bonds, movers = [], []
        explicit_h = any(a.isH() for a in g)   # coordination means nothing without hydrogens
        for ai, aj in list(nx.bridges(g)):
            if (ai.isH() or aj.isH()) or ai.is_pep(aj):
                continue
            # never turn a double bond: it would flip its isomer (util/bondrules.py).  Degree is
            # read from `ligands`, the atom's full PSF bonding, since `g` is cut at the roots.
            if explicit_h and is_multiple_bond(element_of_mass(ai.atomicwt), len(ai.ligands),
                                element_of_mass(aj.atomicwt), len(aj.ligands)):
                continue
            g.remove_edge(ai, aj)
            S = [g.subgraph(c).copy() for c in nx.connected_components(g)]
            assert len(S) == 2, f'Bond {ai.serial-1}-{aj.serial-1} is not a bridge'
            rooted = [any(getattr(x, 'is_root', False) for x in sg) for sg in S]
            if False in rooted:                       # exactly one unrooted side -> rotatable
                unrooted = S[rooted.index(False)]
                unrooted.remove_nodes_from([n for n in (ai, aj) if n in unrooted])
                nodes = list(unrooted.nodes)
                if len(nodes) > 1 or (len(nodes) == 1 and not nodes[0].isH()):
                    bonds.append((ai.serial - 1, aj.serial - 1))
                    movers.append(np.array([x.serial - 1 for x in nodes], dtype=int))
            g.add_edge(ai, aj)
        return bonds, movers

    def _run_pendant_declash(self, state, pendants, cycles, clashdist):
        """Load the current psf/pdb, run the numpy pendant declasher over each ``(indices, bonds,
        movers)`` entry (sharing one seeded RNG), and write ``{basename}.pdb``.

        The clash environment is the *static* set of heavy atoms outside every pendant in the batch
        (e.g. the protein, for glycans).  Excluding the other movable pendants keeps the sequential
        greedy from chasing them into each other; the destabilizing overlaps that matter for the
        downstream minimization are pendant-vs-structure, and inter-pendant contacts relax out.
        """
        from ..molecule.coordmanip import CoordManipulator
        from ..psfutil.declash import declash_pendant
        cm = CoordManipulator(state.psf.name, state.pdb.name)
        coords = cm.coords
        heavy = cm._mass > 1.1                        # PSF masses: hydrogens ~1.008
        batch = np.zeros(len(coords), dtype=bool)
        for indices, _bonds, _movers in pendants:
            batch[indices] = True
        env_heavy = np.nonzero(heavy & ~batch)[0]
        rng = np.random.default_rng(self.declash_seed())
        for indices, bonds, movers in pendants:
            pend = np.zeros(len(coords), dtype=bool)
            pend[indices] = True
            pendant_heavy = np.nonzero(heavy & pend)[0]
            declash_pendant(coords, pendant_heavy, env_heavy, bonds, movers, cycles, clashdist, rng)
        cm.coords = coords
        cm.write_pdb(f'{self.basename}.pdb')

    #: declash/tail-model seed of a build run without ``--seed`` (VMD's rand() was unseeded)
    _DECLASH_SEED = 90125

    def declash_seed(self) -> int:
        """RNG seed for tail modeling and the loop and pendant declashers.

        Offset from the build seed so that ``--seed`` reaches these steps, as it does lipid
        placement and loop closure (``BaseTask.derived_seed``): until 3.29.7 it did not, and
        every replica got the same modeled tails, loop declash and glycan poses -- the parts of
        the structure the deposit does not determine.  The offset keeps a build run without
        ``--seed`` (``namd.seed`` at its default, ``_LEGACY_SEED``) on 90125, so default builds
        are unchanged.  Modulo 2**32 because ``namd.seed: 0`` would otherwise go negative.
        """
        seed = (self._DECLASH_SEED + self.derived_seed() - self._LEGACY_SEED) % 2**32
        self.record_outcome(declash_seed=seed)
        return seed

    def ingest_molecules(self):
        """
        Ingests the base molecule from the specifications provided in the task.
        This molecule is initialized from either base coordinates fetched in a prior fetch task,
        or a state defined by a previous continuation task.
        It also handles any graft sources specified in the sequence modifications and
        activates the biological assembly of the base molecule.
        """
        specs = self.specs
        self.source_specs = specs['source']
        assert not 'id' in self.source_specs, f'Version 2.0+ of Pestifer does not support "id" in source specs.  Please begin your task list with either a `fetch` or `continuation` task.'
        this_source = {}
        base_coordinates: Path = self.get_current_artifact_path('base_coordinates')
        if not base_coordinates:
            state: StateArtifacts = self.get_current_artifact('state')
            if not (state.pdb and state.psf):
                raise PestiferBuildError(f'No base_coordinates artifact found, and no prebuilt PDB/PSF/XSC files found in the pipeline context. Cannot ingest base molecule.')
            this_source['prebuilt'] = {
                'pdb': state.pdb.name,
                'psf': state.psf.name,
                'xsc': state.xsc.name if state.xsc else None
            }
            this_source['file_format'] = 'PDB'
        else:
            basename, ext = os.path.splitext(base_coordinates)
            this_source['source_id'] = basename
            this_source['source_db'] = 'local'
            if ext.lower() == '.pdb':
                this_source['file_format'] = 'PDB'
            elif ext.lower() == '.cif':
                this_source['file_format'] = 'mmCIF'
            else:
                raise PestiferBuildError(f'Unknown file format {ext} for base_coordinates artifact {base_coordinates.name}')
        self.source_specs.update(this_source)
        logger.debug(f'User-input modspecs:')
        my_logger(self.specs["mods"], logger.debug, depth=1)
        self.objmanager = ObjManager(self.specs['mods'])
        seqmods = self.objmanager.get('seq', {})
        logger.debug(f'Ingesting seqmods:')
        my_logger(seqmods, logger.debug, depth=1)
        if 'grafts' in seqmods:
            # logger.debug(f'looking for graft sources to ingest')
            Grafts: GraftList = seqmods['grafts']
            graft_artifacts = []
            for g in Grafts.data:
                if not g.source_pdbid in self.molecules:
                    logger.debug(f'Ingesting graft source {g.source_pdbid}')
                    this_source = {
                        'source_db': 'rcsb',
                        'source_id': g.source_pdbid,
                        'file_format': 'PDB',
                        'sequence': {'skip_glycan_renaming': True}
                    }
                    # the Molecule call below will fetch coordinates for graft pdbs
                    self.molecules[g.source_pdbid] = Molecule(source=this_source)
                    graft_artifacts.append(PDBFileArtifact(g.source_pdbid))
                g.activate(deepcopy(self.molecules[g.source_pdbid]))
            if len(graft_artifacts) > 0:
                self.register(graft_artifacts, key='graft_sources', artifact_type=PDBFileArtifactList)
        if 'Cfusions' in seqmods:
            # A Cfusion's donor coordinates are loaded directly in VMD by the psfgen scripter
            # (`mol new <sourcefile>`), so we only need the raw PDB present -- not a parsed
            # Molecule (parsing it would also raise spurious inter-residue link warnings for a
            # structure we only mine coordinates from).  If the sourcefile isn't already local,
            # treat its basename as an RCSB PDB ID and fetch the file (parity with grafts, which
            # name a source PDB ID), so a Cfusion can name a PDB ID and pestifer provisions it.
            Cfusions: CfusionList = seqmods['Cfusions']
            cfusion_artifacts = []
            for c in Cfusions.data:
                pdbid = os.path.splitext(os.path.basename(c.sourcefile))[0]
                target = f'{pdbid}.pdb'
                if not os.path.exists(c.sourcefile):
                    if not os.path.exists(target):
                        logger.debug(f'Fetching Cfusion donor {pdbid}')
                        PDBParser(source_db='rcsb', source_id=pdbid).fetch()
                        cfusion_artifacts.append(PDBFileArtifact(pdbid))
                    c.sourcefile = target
            if len(cfusion_artifacts) > 0:
                self.register(cfusion_artifacts, key='cfusion_sources', artifact_type=PDBFileArtifactList)
        self.chainIDmanager = ChainIDManager(
            format = self.source_specs['file_format'],
            transform_reserves = self.source_specs.get('transform_reserves', {}),
            remap = self.source_specs.get('remap_chainIDs', {}))
        self.base_molecule = Molecule(source = self.source_specs,
                                      objmanager = self.objmanager,
                                      chainIDmanager = self.chainIDmanager).activate_biological_assembly(self.source_specs['biological_assembly'])
        # register self.base_molecule in the pipeline context
        self.register(self.base_molecule, key='base_molecule')
        for molid, molecule in self.molecules.items():
            logger.debug(f'Molecule "{molid}": {molecule.num_atoms()} atoms in {molecule.num_residues()} residues; {molecule.num_segments()} segments.')
        if 'cif' in self.source_specs.get('file_format', '').lower():
            if self.source_specs.get('cif_residue_map_file', ''):
                write_residue_map(self.base_molecule.asymmetric_unit.residues.cif_residue_map(), self.source_specs['cif_residue_map_file'])
                self.register(Path(self.source_specs['cif_residue_map_file']), key='cif_residue_map', artifact_type=CSVDataFileArtifact)
        logger.debug(f'Base molecule has {self.base_molecule.num_atoms()} atoms in {self.base_molecule.num_residues()} residues; {self.base_molecule.num_segments()} segments.')

    def update_molecule(self):
        """
        Updates all segments of the base molecule based on the 
        current coordinate file.  All ssbonds and links are 
        carried forward. No biological assembly beyond the apparent
        asymmetric unit is assumed. This should permit generation
        of a new psfgen script based on this new molecule to 
        recreate it or modify it.
        """
        # get the key of the base_molecule
        logger.debug(f'{self.taskname} has {len(self.molecules)} entries in its molecules dict')
        base_key = 'base'
        for k, v in self.molecules.items():
            if v == self.base_molecule:
                base_key = k
        # assert base_key!='UNSET',f'Cannot update a non-existent base molecule'
        # get the psf, pdb, xsc from the pipeline context
        state: StateArtifacts = self.get_current_artifact('state')
        pdb: Path = state.pdb
        psf: Path = state.psf
        xsc: Path | None = state.xsc
        if not (pdb and psf):
            raise PestiferBuildError(f'No base_coordinates artifact found, and no prebuilt PDB/PSF/XSC files found in the pipeline context. Cannot ingest base molecule.')
        source = {}
        source['prebuilt'] = {
            'pdb': pdb.name,
            'psf': psf.name,
            'xsc': xsc.name if xsc else None
        }
        if hasattr(self, 'chainIDmanager') and hasattr(self, 'objmanager'):
            updated_molecule = Molecule(source=source, chainIDmanager=self.chainIDmanager, objmanager=self.objmanager).activate_biological_assembly(0)
        else:
            updated_molecule = Molecule(source=source).activate_biological_assembly(0)

        self.molecules[base_key] = updated_molecule
        self.base_molecule = updated_molecule
        self.register(self.base_molecule, key='base_molecule')
