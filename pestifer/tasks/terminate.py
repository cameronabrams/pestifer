# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""
Definition of the :class:`TerminateTask` class for terminating a pestifer build.
This task is a descendant of the :class:`MDTask <pestifer.tasks.mdtask.MDTask>` class and is used to prepare the system for termination.
It handles the copying of state files, writing chain maps, and packaging the system for NAMD runs.
The task also manages the state of the simulation, including the base molecule and various file extensions such as PSF, PDB, COOR, XSC, and VEL.
The task is designed to be used in a workflow where the simulation needs to be gracefully terminated and packaged for further analysis or continuation.
It ensures that all necessary files are collected and organized, making it easy to resume or analyze the simulation later.
"""
import logging
import shutil
import yaml
import os
import numpy as np

from .mdtask import MDTask
from ..charmmff.charmmffprm import CharmmParamFile
from ..core.errors import PestiferBuildError
from ..core.artifacts import *
from ..molecule.molecule import Molecule
from ..psfutil.psfcontents import PSFContents
from ..util.colors import PestiferColors
from ..util.stringthings import my_logger
from ..util.util import cell_from_xsc

logger = logging.getLogger(__name__)


def canonical_param_order(standard_files, artifact_files):
    """Order parameter files for merging the way a NAMD run orders them.

    ``CharmmParamFile.merge`` is last-wins, matching CHARMM's ``READ PARAM APPEND``: a term
    defined in two loaded files resolves to whichever was read last.  That is upstream's own
    statement of the rule, not an inference -- ``toppar/toppar_all.history``, entry ``2026_1_24``:

        "In all cases the final version of a parameter is the one used for the calculations."

    Merge order is therefore part of the force field, not a detail -- and this task and
    ``NAMDScripter`` must agree on it, or the parameter file shipped in the package is not the
    one the system was simulated with.

    ``NAMDScripter.newscript`` loads ``standard['prm'] + standard['str']``, then ``custom``, then
    any additional files -- which is what ``fetch_standard_charmm_parameters`` returns, in that
    order.  This task used to merge its *registered artifacts* first and append the standard set
    afterwards, so whenever the standard files had not already been staged -- a build with no MD
    step, the case documented in ``generate_minimal_params`` -- every ``.prm`` landed after the
    streams and precedence inverted.

    Measured against the shipped feb26 default set, that inverts four records.  Three are
    cosmetic (identical constants, differing only in stored field order).  The fourth is not::

        NG2O1-CG2R61-CG2R61-NG2S3, n=2
          streams last (a NAMD run):  Kchi=3.1   toppar_all36_carb_imlab.str
          .prm last (the old order):  Kchi=1.25  par_all36_cgenff.prm

    2.48x on the same quartet at the same multiplicity.  It needs a nitro and a primary amine on
    one aromatic ring, so it reaches CGenFF ligands only -- but the file naming the wrong constant
    is the one a user runs from the tarball.

    Parameters
    ----------
    standard_files : list of str
        The standard (and custom) set, in ``fetch_standard_charmm_parameters`` order.
    artifact_files : list of str
        Files registered by this build -- ligand parameters generated along the way, and any
        stream registered as an artifact.  These go last, as the most specific, which is also
        where ``newscript`` puts its ``addl_paramfiles``.

    Returns
    -------
    list of str
        The merge order, de-duplicated, first occurrence winning its position.
    """
    ordered = []
    for group in (standard_files, artifact_files):
        for f in group:
            if f not in ordered:
                ordered.append(f)
    return ordered

class TerminateTask(MDTask):
    """
    TerminateTask class for terminating a pestifer build.
    This class inherits from the :class:`MDTask <pestifer.tasks.mdtask.MDTask>` class and is used to prepare the system for termination.
    It handles the copying of state files, writing chain maps, and packaging the system for NAMD runs.
    """
    _yaml_header = 'terminate'
    """
    YAML header for the TerminateTask, used to identify the task in configuration files as part of a ``tasks`` list.
    This header is used to declare TerminateTask objects in YAML task lists.
    It is typically used at the end of a build workflow to finalize the state of the simulation and prepare for termination.
    """

    @classmethod
    def pipeline_contract(cls, specs):
        from .pipeline_contract import TaskContract, STATE
        # packages the final system and closes the build -- nothing may follow it
        return TaskContract(requires=(STATE,), provides=(), terminal=True)

    def _refuse_to_ship_a_piercing(self):
        """Refuse to package a structure containing a pierced ring.

        A threaded ring is a topologically wrong molecule.  Once a bond sits on the wrong side
        of a ring, no minimization and no further dynamics puts it back -- it propagates through
        however many microseconds of production follow, and every number computed from that run
        is computed on the wrong chemistry.  **It is a failure whether or not the integrator
        ever complains**, which is why this gate is not conditional on anything having crashed.

        Everything upstream resolves piercings; this one only looks.  By the time a build
        reaches ``terminate`` there is no later stage to repair anything in, so the honest
        action is to refuse the package and say where the piercing is.

        Measured 2026-10-16: every replica of an example-17 arm carried 2-6 protein-lipid ring
        piercings at its post-embed hand-off -- CHL1 rings threaded by MPER side chains, PHE
        rings threaded by acyl tails -- and all of them were invisible, because every shipped
        example ran ``ring_check`` with ``segtypes: [lipid, glycan]`` and nothing checked the
        final structure at all.  Three of those builds completed and were packaged.

        Never raises for a reason it cannot substantiate: if the structure cannot be read, that
        is logged and the package proceeds.  This gate exists to stop wrong chemistry shipping,
        not to become a new way for a finished build to be thrown away.
        """
        from ..psfutil.psfring import ring_check, PIERCING_MARKER
        # Resolved up front, and defensively: a partially-constructed task has no `taskname`
        # either, so reaching for one INSIDE the handler makes the handler raise the same class
        # of error it was written to absorb.  That is what happened on the first attempt -- the
        # try caught the AttributeError from `get_current_artifact` and the warning that
        # reported it raised a second one.
        who = getattr(self, 'taskname', 'terminate')
        try:
            # inside the try: `get_current_artifact` reaches through `self.pipeline`, which a
            # partially-constructed task does not have, and this gate must never be the thing
            # that takes a finished build down.  Found by the clean-export gate -- two existing
            # terminate tests build exactly such a task and my first version raised
            # AttributeError in both.
            state: StateArtifacts = self.get_current_artifact('state')
            if state is None or state.psf is None or state.pdb is None:
                return
            piercings = ring_check(str(state.psf.path), str(state.pdb.path),
                                   xsc=str(state.xsc.path) if state.xsc else None,
                                   segtypes=['lipid', 'glycan', 'protein'],
                                   cutoff=4.0, max_ring_size=7)
        except Exception as e:
            logger.warning(f'{who}: could not check the final structure for pierced '
                           f'rings ({type(e).__name__}: {e}); packaging anyway')
            return
        if not piercings:
            logger.info(f'{who}: final structure carries no pierced rings '
                        f'(lipid, glycan and protein all checked)')
            return
        lines = []
        for p in piercings:
            pe, pr = p['piercee'], p['piercer']
            lines.append(f"  {pe.get('segname')} {pe.get('resname')} {pe.get('resid')} ring "
                         f"<- {pr.get('segname')} {pr.get('resname')} {pr.get('resid')} bond")
        raise PestiferBuildError(
            f'{who}: {PIERCING_MARKER} refusing to package a structure with '
            f'{len(piercings)} pierced ring(s):\n' + '\n'.join(lines) +
            '\nA threaded ring is a topologically wrong molecule that no further dynamics can '
            'undo, so this system would carry the defect through the whole production run. '
            'Add or widen a `ring_check` (segtypes: [lipid, glycan, protein]) earlier in the '
            'pipeline so the piercing is resolved while there is still a stage that can fix it.')

    def do(self) -> int:
        self.next_basename()
        if 'chainmapfile' in self.specs:
            # A chain map is a convenience, and it is the only thing in this task that re-reads the
            # whole system as a Molecule -- so it is the one step here that can fail on a system
            # pestifer has otherwise built successfully (a 1.58M-atom build lost its package, its
            # parameters and its run record this way, after 59 hours of MD, because the PDB reader
            # cannot read the '*****' overflow serials VMD writes past 1,048,575 atoms).  Nothing
            # below depends on it, so it may not take the rest of the task down with it.
            try:
                self.write_chainmaps()
            except Exception as e:
                logger.warning(f'could not write the chain map ({type(e).__name__}: {e}); '
                               'continuing -- the state files, parameters, package and run record '
                               'are unaffected')
        self._refuse_to_ship_a_piercing()
        self.track_stereochemistry(final=True)
        self.result = self.test_standard()
        if self.specs.get('basename'):
            self.copy_state_to_basename()
        minimal_prm = self.generate_minimal_params()
        if minimal_prm:
            state: StateArtifacts = self.get_current_artifact('state')
            state.minimal_prm = CharmmffParFileArtifact(data=minimal_prm, keep=True)
            state.data['minimal_prm'] = state.minimal_prm
        self.print_system_report()
        # Capture the final system's facts here, before packaging and cleanup move the files
        # this reads.  The record itself is assembled and written by the caller, which is what
        # holds the config.
        self.capture_system_facts()
        self.result += self.make_package()
        self.result += self.cleanup()
        return self.result


    def capture_system_facts(self):
        """Record the final system's topology and box facts for ``run-record.json``.

        Called while the state artifacts are still in the run directory: ``make_package`` and
        ``cleanup`` archive them moments later, and a caller assembling the record afterward
        would find them gone.  Failure is logged and ignored -- a completed build is not failed
        over its own summary.
        """
        from ..core.run_record import system_facts
        try:
            self.system_facts = system_facts(self.get_current_artifact('state'))
        except Exception as e:
            logger.warning(f'could not capture system facts for the run record: {e}')
            self.system_facts = {}


    def write_chainmaps(self):
        """
        Write the chain maps to a YAML file.
        This method retrieves the base molecule from the state variables, gets the chain maps, and writes them to a specified YAML file.
        The chain maps are used to map chains in the molecular structure, which is useful for understanding the topology of the system.
        """
        # build the molecule on demand if an upstream continuation/merge only provided files
        bm: Molecule = self.ensure_base_molecule()
        if bm:
            maps = bm.get_chainmaps()
            with open(self.specs['chainmapfile'], 'w') as f:
                yaml.dump(maps, f)
            self.register(self.specs['chainmapfile'].replace('.yaml', ''), key='chainmapfile', artifact_type=YAMLFileArtifact)

    def copy_state_to_basename(self):
        """Copy current state files (psf, pdb, coor, xsc, vel, minimal_prm) to the user-specified basename and re-register state."""
        basename = self.specs.get('basename')
        state: StateArtifacts = self.get_current_artifact('state')
        if not state:
            return
        new_state = {}
        for ext in ['psf', 'pdb', 'coor', 'xsc', 'vel']:
            fa: FileArtifact = getattr(state, ext, None)
            if fa and fa.exists():
                dest = f'{basename}.{ext}'
                if fa.name != dest:
                    shutil.copy(fa.name, dest)
                new_fa = fa.copy(data=dest)
                new_fa.keep = True
                new_state[ext] = new_fa
        fa: FileArtifact = getattr(state, 'minimal_prm', None)
        if fa and fa.exists():
            dest = f'{basename}_minimal.prm'
            if fa.name != dest:
                shutil.copy(fa.name, dest)
            new_fa = fa.copy(data=dest)
            new_fa.keep = True
            new_state['minimal_prm'] = new_fa
        if new_state:
            self.register(new_state, key='state', artifact_type=StateArtifacts)

    def make_package(self):
        """
        Create a package for a production NAMD run starting from the end of the build.
        State files are included in the tarball under their existing names (the
        terminate basename); only the tarball itself and the NAMD config script use
        the package basename.
        """
        package_specs = self.specs.get('package', {})
        if not package_specs or not package_specs.get('basename'):
            logger.debug('No package basename provided; packaging will not be performed.')
            return 0
        md_specs = package_specs.get('namd', {})
        pkg_basename = package_specs.get('basename')
        TarballContents = FileArtifactList()
        state: StateArtifacts = self.get_current_artifact('state')
        for ext in ['psf', 'pdb', 'coor', 'xsc', 'vel']:
            fa: FileArtifact = getattr(state, ext, None)
            if fa and fa.exists():
                TarballContents.append(fa)
        # Minimal parameter file was already stored in state by do(); retrieve it here.
        # Replace pipeline par/stream file artifacts with just the minimal prm so that
        # namdrun() writes only one "parameters" line in the NAMD config.
        min_artifact = state.minimal_prm if state else None
        if min_artifact:
            self.register([min_artifact], key='charmmff_parfiles', artifact_type=CharmmffParFileArtifacts)
            self.register([], key='charmmff_streamfiles', artifact_type=CharmmffStreamFileArtifacts)
        result = 0
        if md_specs:
            logger.debug(f'Packaging for namd using basename {pkg_basename}')
            save_specs = self.specs
            self.specs = md_specs
            self.specs['basename'] = pkg_basename
            result = self.namdrun(script_only=True, skip_standard_params=(min_artifact is not None))
            self.specs = save_specs
            TarballContents.append(self.get_current_artifact('namd'))
            # namdrun wrote the constraints PDB the config names (consref/conskfile) and
            # registered it; ship that file.  The constraints live under package.namd -- reading
            # them from the terminate specs, as this once did, never found any, so a constrained
            # package named a PDB its tarball did not contain.
            if md_specs.get('constraints'):
                TarballContents.append(self.get_current_artifact('consref'))
        else:
            logger.debug(f'No NAMD configuration is included in the package.')
        if min_artifact:
            TarballContents.append(min_artifact)
        TarballContents.make_tarball(pkg_basename, arcname_prefix=pkg_basename, unique=True, remove=True)
        return result

    def print_system_report(self):
        """Log a summary of the final built system: file sizes, topology counts, and box dimensions."""
        state: StateArtifacts = self.get_current_artifact('state')
        if not state:
            return

        W = 60
        sep = '=' * W
        logger.info(sep)
        logger.info('System Report')
        logger.info(sep)

        # File sizes
        logger.info('Output files:')
        for ext in ['psf', 'pdb', 'coor', 'xsc', 'vel']:
            fa: FileArtifact = getattr(state, ext, None)
            if fa and fa.exists():
                size_kb = os.path.getsize(fa.name) / 1024
                logger.info(f'  {fa.name:<40s} {size_kb:>10.1f} kB')

        # Topology from PSF
        if state.psf and state.psf.exists():
            psf = PSFContents(state.psf.name)
            logger.info('Topology (from PSF):')
            sections = [
                ('ATOM',   'Atoms'),
                ('BOND',   'Bonds'),
                ('THETA',  'Angles'),
                ('PHI',    'Dihedrals'),
                ('IMPHI',  'Impropers'),
                ('CRTERM', 'Cross-terms'),
            ]
            for key, label in sections:
                count = psf.token_count.get(key)
                if count is not None:
                    logger.info(f'  {label:<16s} {count:>10,}')
            total_charge = sum(a.charge for a in psf.atoms)
            logger.info(f'  {"Total charge":<16s} {total_charge:>10.4f} e')

        # Box dimensions from XSC
        if state.xsc and state.xsc.exists():
            box, _ = cell_from_xsc(state.xsc.name)
            if box is not None:
                logger.info('Periodic box (from XSC):')
                labels = ['a', 'b', 'c']
                for i, label in enumerate(labels):
                    length = float(np.linalg.norm(box[i]))
                    vec = box[i]
                    logger.info(f'  {label} = ({vec[0]:8.3f}, {vec[1]:8.3f}, {vec[2]:8.3f}) Å   |{label}| = {length:.3f} Å')

        logger.info(sep)

    def generate_minimal_params(self) -> str | None:
        """Generate a minimal consolidated CHARMM parameter file for the current PSF.

        Collects all parameter files (.prm and .str) registered in the pipeline,
        merges them, and extracts only the records needed for the atom types
        present in the current PSF.  Writes a single ``.prm`` file and returns
        its name.  Returns ``None`` if no parameter files are available.
        """
        state: StateArtifacts = self.get_current_artifact('state')
        if not state or not state.psf or not state.psf.exists():
            logger.debug('generate_minimal_params: no PSF available, skipping')
            return None

        charmmff_parfiles: CharmmffParFileArtifacts = self.get_current_artifact('charmmff_parfiles')
        charmmff_streamfiles: CharmmffStreamFileArtifacts = self.get_current_artifact('charmmff_streamfiles')

        artifact_files = []
        if charmmff_parfiles:
            artifact_files.extend(fa.name for fa in charmmff_parfiles if os.path.exists(fa.name))
        if charmmff_streamfiles:
            artifact_files.extend(fa.name for fa in charmmff_streamfiles if os.path.exists(fa.name))

        # The standard CHARMM parameter (.prm) files are staged by NAMD/MD tasks; a build
        # that runs no MD step (e.g. continuation -> psfgen -> terminate) never fetches them,
        # so the registered artifacts above can be stream-files-only.  Consolidating from
        # those alone yields a minimal .prm with an empty NONBONDED section (nonbonded=0),
        # which makes NAMD fail with "DIDN'T FIND vdW PARAMETER FOR ATOM TYPE ...".  Always
        # stage and include the standard parameter set so the consolidated file carries the
        # vdW and bonded parameters for the standard atom types.
        standard_files = []
        try:
            namd_scripter = self.get_scripter('namd')
            standard_files = [p for p in namd_scripter.fetch_standard_charmm_parameters()
                              if os.path.exists(p)]
        except Exception as exc:
            logger.warning(f'generate_minimal_params: could not stage standard parameters: {exc}')

        param_files = canonical_param_order(standard_files, artifact_files)

        if not param_files:
            logger.debug('generate_minimal_params: no parameter files available, skipping')
            return None

        psf = PSFContents(state.psf.name)
        atomtypes = set(a.atomtype for a in psf.atoms)
        logger.debug(f'generate_minimal_params: {len(atomtypes)} unique atom types in PSF')

        combined = CharmmParamFile()
        for fname in param_files:
            try:
                combined.merge(CharmmParamFile.from_file(fname))
                logger.debug(f'generate_minimal_params: parsed {fname}')
            except Exception as exc:
                logger.warning(f'generate_minimal_params: failed to parse {fname}: {exc}')

        minimal = combined.extract_for_atomtypes(atomtypes)
        logger.debug(f'generate_minimal_params: {minimal.summary()}')
        if atomtypes and not minimal.nonbonded:
            logger.warning(
                f'generate_minimal_params: consolidated parameter file for {self.basename} '
                f'has NO nonbonded (vdW) parameters for {len(atomtypes)} atom types; NAMD will '
                f'fail with "DIDN\'T FIND vdW PARAMETER". Parsed files: {param_files}')

        outname = f'{self.basename}_minimal.prm'
        minimal.write(outname, title=f'Minimal CHARMM parameter file for {self.basename}',
                       stamp=self.build_stamp())
        logger.debug(f'Wrote minimal parameter file: {outname}')
        return outname

    def _archive_name(self):
        """
        The stem for the build-intermediate artifacts tarball.  If the user set ``artifacts``
        explicitly, use it; otherwise default to ``'{basename}-artifacts'`` (or plain
        ``'artifacts'`` when no basename is set) so successive builds in one directory produce
        uniquely-named tarballs instead of all clobbering a shared ``artifacts.tar.gz``.
        """
        archive_name = self.specs.get('artifacts')
        if not archive_name:
            system_basename = self.specs.get('basename')
            archive_name = f'{system_basename}-artifacts' if system_basename else 'artifacts'
        return archive_name

    def cleanup(self):

        if not self.specs.get('cleanup', True):
            logger.debug('Cleanup disabled; skipping cleanup step.')
            return 0
        if self.run_resumed_from:
            # The sweep archives what THIS process registered, and a resumed run's skipped tasks
            # register nothing -- so it would archive a handful of files, leave the build's real
            # output (trajectories included) loose, and delete the restored state files the user is
            # pointing at.  A resumed run therefore leaves the directory alone.
            logger.warning(
                f'--restart resumed at task {self.run_resumed_from:02d}, so this process knows only '
                'the files it produced itself; skipping the intermediate-file sweep rather than '
                'archiving an arbitrary subset and removing the restored state files. The build '
                'directory keeps every intermediate file; archive it yourself if you want one.')
            return 0
        archive_name = self._archive_name()

        all_file_artifacts: FileArtifactList = self.pipeline.get_all_file_artifacts()
        file_artifacts = FileArtifactList([fa for fa in all_file_artifacts if not fa.keep])
        file_artifacts.sort(key=lambda x: x.name)
        logger.debug(f'{len(file_artifacts)} file artifacts to be included in archive:')
        my_logger([fa.name for fa in file_artifacts.data], logger.debug, depth=1)
        file_artifact_names = [fa.name for fa in file_artifacts.data]
        non_artifact_files = []
        cwd_files = os.listdir('.')
        for f in cwd_files:
            if f not in file_artifact_names:
                non_artifact_files.append(f)
        if len(non_artifact_files) > 0:
            logger.debug(f'Non-artifact files in current working directory:')
            my_logger(non_artifact_files, logger.debug, depth=1)

        file_artifacts.make_tarball(archive_name, remove=True, arcname_prefix=archive_name, unique=True)
        return 0
    
    def test_standard(self):
        standard_specs = self.specs.get('test_standards', {})
        if not standard_specs:
            logger.debug('No test_standards specifications provided; skipping test_standards step.')
            return 0
        artifact_file_collection = self.pipeline.get_all_file_artifacts()
        testable_file_artifacts = FileArtifactList(list(filter(lambda a: a.pytestable, artifact_file_collection)))
        if len(testable_file_artifacts) == 0:
            logger.debug('No pytestable artifacts found; skipping test_standard step.')
            return 0
        standard_path = standard_specs.get('standard_path', None)
        if standard_path is None:
            logger.debug('No standard_path provided; skipping test_standard step.')
            return 0
        standard_path = Path(standard_path).resolve()
        if not standard_path.exists():
            # create it
            standard_path.mkdir(parents=True, exist_ok=True)
        elif not standard_path.is_dir():
            logger.debug(f'standard_path {standard_path} is not a directory; skipping test_standard step.')
            return 0
        # standards path cannot be CWD
        if standard_path.absolute() == Path.cwd().absolute():
            logger.debug('standard_path cannot be the current working directory; skipping test_standard step.')
            return 0
        logger.debug(f'Using standard_path: {standard_path.name}')

        all_files = [x for x in standard_path.iterdir() if x.is_file()]
        if len(all_files) == 0 and standard_path.is_dir():
            logger.debug(f'standard_path {standard_path} is empty; populating it with current testable artifacts.')
            for f in testable_file_artifacts:
                logger.debug(f'  Populating standard with {f.name}')
                shutil.copy(f.name, standard_path / f.name)
            return 0
        elif not standard_path.is_dir():
            logger.debug(f'standard_path {standard_path} does not exist; creating it and populating with current testable artifacts.')
            standard_path.mkdir(parents=True, exist_ok=True)
            for f in testable_file_artifacts.data:
                logger.debug(f'  Populating standard with {f.name}')
                shutil.copy(f.name, standard_path / f.name)
            return 0
        else:
            logger.debug('Testable artifacts:')
            results = {}
            for f in testable_file_artifacts.data:
                logger.debug(f'  {f.name}')
                results[f.name] = "pass" if f.compare(standard_path / f.name) else "fail"
            self.register(results, key='test_results')
            logger.debug(f'Registered all test results at "test_results"')
            my_logger('Standard Test Results:', logger.info)
            maxnamelen = max([len(n) for n in results.keys()]) if len(results) > 0 else 0
            name_format = f'- {{:>{maxnamelen}s}}'
            num_items = len(results)
            colors = dict(_pass=PestiferColors['emerald'], _fail=PestiferColors['alizarin'])
            for item, (name, result) in enumerate(results.items()):
                color = colors.get(f'_{result}', PestiferColors['alizarin'])
                logger.info(f'  {name_format.format(name)}: {color}{result}{color.OFF} ({item+1}/{num_items})')
            logger.info('*'*70)
        return 0