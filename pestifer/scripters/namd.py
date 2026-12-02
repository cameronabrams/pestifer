# Author: Cameron F. Abrams, <cfa22@drexel.edu>

import hashlib
import logging
import os
import shutil
import tempfile

from .tcl import TcLScripter
from ..charmmff.charmmffprm import CharmmParamFile
from ..charmmff.psf_param_check import check_psf_parameters, format_missing, subtract
from ..core.command import Command
from ..core.errors import PestiferBuildError
from ..util.provenance import stamp as provenance_stamp
from ..logparsers import NAMDLogParser, NAMDxstParser
from ..psfutil.psfcontents import PSFContents
from ..util.progress import NAMDProgress

from ..charmmff import fileset

logger = logging.getLogger(__name__)

_NAMD_TRUE = {'on', 'yes', 'true', '1'}


def _is_on(value) -> bool:
    """NAMD's reading of a boolean directive's value."""
    if isinstance(value, bool):
        return value
    return str(value).strip().lower() in _NAMD_TRUE


def profile_safe_electrostatics(params: dict) -> dict:
    """Return ``params`` with ``fullElectFrequency`` forced to 1 if a pressure profile is on.

    Under multiple time stepping (``fullElectFrequency`` > 1) NAMD's ordinary pressure profile
    already carries part of the PME reciprocal-space term, so adding the reciprocal profile from a
    ``pressureProfileEwald`` replay counts that part twice.  Measured on a 200-lipid DMPC patch
    (2026-11-05): at ``fullElectFrequency 1`` the profile plus the replayed reciprocal term matches
    NAMD's own pressure tensor to about 1 bar per component; at 2 it misses by 70-95 bar per
    component, an anisotropic error worth +14.5 mN/m of total tension.  No rescaling of the
    reciprocal term repairs it exactly, so a run that writes a profile must not use MTS.

    The input dict is not modified.  Keys are matched case-insensitively, as NAMD does.
    """
    profile_on = any(k.lower() in ('pressureprofile', 'pressureprofileewald') and _is_on(v)
                     for k, v in params.items())
    if not profile_on:
        return params
    out = dict(params)
    for k, v in params.items():
        if k.lower() != 'fullelectfrequency':
            continue
        try:
            freq = int(v)
        except (TypeError, ValueError):
            continue
        if freq > 1:
            out[k] = 1
            logger.warning(
                f'fullElectFrequency {freq} -> 1 because this run writes a pressure profile: under '
                'multiple time stepping the profile already holds part of the PME reciprocal term, '
                'and adding the pressure-profile-ewald replay would count it twice')
    return out


class NAMDScripter(TcLScripter):
    """
    This class extends the TcLScripter class to provide functionality for creating and managing NAMD scripts (which NAMD refers to as "configurations" -- this is not to be confused with Pestifer's Config class).

    Parameters
    ----------
    config : Config
        The configuration object containing settings for the script.
    """
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        self.charmmff = kwargs.get('charmmff')
        assert self.charmmff is not None, 'charmmff must be provided to NAMDScripter'
        self.charmmff_config = kwargs.get('charmmff_config')
        self.charmrun = kwargs.get('charmrun')
        self.gpu_devices = kwargs.get('gpu_devices')
        self.local_ncpus = kwargs.get('local_ncpus')
        self.namd = kwargs.get('namd')
        self.namdgpu = kwargs.get('namd3gpu', self.namd)
        self.namd_config = kwargs.get('namd_config')
        self.namd_type = kwargs.get('namd_type')
        self.namd_version = int(self.namd_config['namd-version'])
        logger.debug(f'Using NAMD v {self.namd_version}')
        self.ncpus = kwargs.get('ncpus')
        self.ngpus = kwargs.get('ngpus')
        self.slurmvars = kwargs.get('slurmvars')
        if self.namd_version == 2:
            self.namd_deprecates = {}
        else:
            self.namd_deprecates = kwargs.get('namd_deprecates')
        logger.debug(f'{self.ncpus} cpus are available for namd')
        self.default_ext = '.namd'

    @property
    def in_slurm_job(self) -> bool:
        """Whether this process runs inside a SLURM job allocation.

        ``slurmvars`` holds every environment variable whose name contains ``SLURM``, and a login
        node can carry some (``SLURM_CONF``, for one) without being inside any job.  Only
        ``SLURM_JOB_ID`` marks an allocation -- the same test ``Config`` uses to report one.
        """
        return 'SLURM_JOB_ID' in (self.slurmvars or {})

    def fetch_standard_charmm_parameters(self):
        """
        Fetch the standard CHARMM parameters from the configuration and copy them to the local directory.
        This method retrieves the parameters defined in the CHARMM force field configuration and copies them to
        the local directory for use in the NAMD script.
        
        Returns
        -------
        list
            A list of parameter files that have been copied to the local directory.
        """
        # logger.debug('Fetching standard CHARMMFF parameters')
        # charmmff.files is one ordered list; `parameters` takes its .prm and .str in
        # list order, because CharmmParamFile.merge is last-wins.  Grouping by extension
        # instead changes one record out of 46,527 -- it reverts the deliberate override
        # in toppar_pestifer_conflict_resolutions.prm.  See pestifer/charmmff/fileset.py.
        parameters_local = []
        for t in fileset.parameters(fileset.resolve(self.charmmff_config)):
            if not t in parameters_local:
                self.charmmff.copy_charmmfile_local(t)
                parameters_local.append(t)
        # logger.debug(f'local parameters: {parameters_local}')
        return parameters_local

    def newscript(self, basename=None, addl_paramfiles=[], skip_standard_params=False):
        """
        Initialize a new NAMD script with a specified basename and additional parameter files.
        If no basename is provided, a default script name is used.

        Parameters
        ----------
        basename : str, optional
            The base name for the script file. If not provided, a default name is used.
        addl_paramfiles : list, optional
            A list of additional parameter files to be included in the script. These files should not contain
            a path, but they should be recognizable .prm or .str files within the CHARMM force field or
            the custom CHARMM-format directories.
        skip_standard_params : bool, optional
            If True, skip fetching the standard CHARMM parameter files and treat ``addl_paramfiles``
            as the complete parameter file list.  Use this when generating a self-contained package
            that includes a pre-consolidated minimal ``.prm`` file.
        """
        super().newscript(basename)
        self.banner('NAMD script')
        if skip_standard_params:
            self.parameters = []
        else:
            self.parameters = self.fetch_standard_charmm_parameters()
        for at in sorted(addl_paramfiles):
            if not at in self.parameters:
                if not skip_standard_params:
                    self.charmmff.copy_charmmfile_local(at)
                self.parameters.append(at)
        for p in self.parameters:
            assert os.sep not in p
            self.addline(f'parameters {p}')

    def writescript(self, params, cpu_override=False):
        """
        Write the NAMD script based on the provided parameters.
        This method constructs the NAMD script by adding lines based on the parameters provided.
        If the NAMD type is 'gpu' and `cpu_override` is False, it will also add GPU-specific configurations.
        
        Parameters
        ----------
        params : dict
            A dictionary of parameters to include in the NAMD script.
        cpu_override : bool, optional
            If True, the script will be written with CPU-specific configurations, even if the NAMD type is 'gpu'.
        """
        # logger.debug(f'params: {params}')
        params = profile_safe_electrostatics(params)
        tailers = ['minimize', 'run', 'numsteps']
        gpu_resident_active = self.namd_type == 'gpu' and not cpu_override
        gpu_override_keys = {k.lower() for k in self.namd_config['gpu-resident']} if gpu_resident_active else set()
        for k, v in params.items():
            if k in tailers or k.lower() in gpu_override_keys:
                continue
            if type(v) == list:
                for val in v:
                    if k == 'tcl':
                        self.addline(val)
                    else:
                        self.addline(f'{self.namd_deprecates.get(k, k)} {val}')
            else:
                if k == 'tcl':
                    self.addline(v)
                else:
                    self.addline(f'{self.namd_deprecates.get(k, k)} {v}')
        if gpu_resident_active:
            for k, v in self.namd_config['gpu-resident'].items():
                self.addline(f'{k} {v}')
        for t in tailers:
            if t in params:
                self.addline(f'{self.namd_deprecates.get(t, t)} {params[t]}')
        super().writescript()

    def _point_script_at(self, outname: str):
        """Rewrite the script so that a single ``parameters`` line names *outname*."""
        with open(self.scriptname, 'r') as fh:
            lines = fh.readlines()
        param_lines_replaced = False
        new_lines = []
        for line in lines:
            if line.startswith('parameters '):
                if not param_lines_replaced:
                    new_lines.append(f'parameters {outname}\n')
                    param_lines_replaced = True
                # drop all subsequent 'parameters' lines
            else:
                new_lines.append(line)
        with open(self.scriptname, 'w') as fh:
            fh.writelines(new_lines)

    def consolidate_params(self, psf_path: str) -> str | None:
        """Replace the full parameter file set with a single minimal .prm for this PSF.

        Reads atom types from *psf_path*, merges all files in ``self.parameters``,
        extracts only the records needed for those atom types, writes
        ``{basename}_minimal.prm``, and rewrites the NAMD script so that its
        ``parameters`` lines reference only that one file.

        When the parameter set is *already* a single consolidated minimal file, that
        file is kept under its own name rather than rewritten under the basename in
        force.  Packaging relies on this: ``TerminateTask.make_package`` writes the
        package's NAMD config under the package basename while shipping the minimal
        .prm generated under the terminate basename, so re-deriving the name here
        would leave the config pointing at a file the tarball does not contain.

        Returns the path to the minimal .prm on success, or None if consolidation
        was skipped (e.g. no parameter files, PSF unreadable, or parse failures on
        all files).
        """
        if not self.parameters or not os.path.exists(psf_path):
            return None

        if len(self.parameters) == 1 and self.parameters[0].endswith('_minimal.prm') \
                and os.path.exists(self.parameters[0]):
            outname = self.parameters[0]
            logger.debug(f'consolidate_params: {outname} is already consolidated; keeping its name')
            self._point_script_at(outname)
            return outname

        psf = PSFContents(psf_path)
        atomtypes = set(a.atomtype for a in psf.atoms)
        logger.debug(f'consolidate_params: {len(atomtypes)} unique atom types in {psf_path}')

        combined = CharmmParamFile()
        n_parsed = 0
        for fname in self.parameters:
            try:
                combined.merge(CharmmParamFile.from_file(fname))
                n_parsed += 1
            except Exception as exc:
                logger.warning(f'consolidate_params: could not parse {fname}: {exc}')
        if n_parsed == 0:
            return None

        minimal = combined.extract_for_atomtypes(atomtypes)
        outname = f'{self.basename}_minimal.prm'
        # Two sub-builds that restart task numbering both name this file the same, and the last
        # writer wins.  A narrower file then feeds a wider system and NAMD dies far away on a
        # missing vdW parameter -- or, where the surviving file is a superset drawn from a
        # DIFFERENT merged source set, does not die at all and quietly uses other values
        # (`merge` is last-wins, and the source list is per-task).  Warn at the moment of the
        # overwrite, where both names are still in hand.
        if os.path.exists(outname):
            try:
                previous = len(CharmmParamFile.from_file(outname).nonbonded)
            except Exception:
                previous = None
            if previous is not None and previous != len(minimal.nonbonded):
                logger.warning(
                    f'consolidate_params: overwriting {outname}, which held {previous} nonbonded '
                    f'entries, with {len(minimal.nonbonded)} for {psf_path}. Two sub-builds are '
                    f'sharing one artifact name; whichever runs last wins. If a run then fails '
                    f'with "DIDN\'T FIND vdW PARAMETER", this is why.')
        minimal.write(outname, title=f'Minimal CHARMM parameters for {self.basename}',
                      stamp=provenance_stamp(getattr(self, 'build_seed', None)))
        logger.debug(f'consolidate_params: wrote {outname} ({minimal.summary()})')

        self._verify_params_cover_psf(psf, psf_path, minimal, combined, outname)

        # Rewrite script: replace all 'parameters X' lines with the single minimal file
        self._point_script_at(outname)

        self.parameters = [outname]
        return outname

    def _verify_params_cover_psf(self, psf, psf_path, minimal, combined, outname):
        """Raise unless *minimal* resolves every bonded term and atom type in *psf*.

        A parameter that the PSF needs and the run does not have is fatal to NAMD either way.
        Checking here makes it fatal at the moment the parameter file is written, where the
        offending residue and term can still be named, instead of hundreds of lines into a NAMD
        log as ``DIDN'T FIND vdW PARAMETER FOR ATOM TYPE`` or a bonded-parameter abort that
        names only atom indices.

        The two causes are separated because their remedies are opposite:

        - missing from the **merged** set too -- none of the files in ``self.parameters`` define
          it, so the build needs another stream listed under ``charmmff.standard.str``.  The
          motivating case is ``GLYM`` (myristoylated glycine), whose ``C CTL2 CTL2`` angle lives
          in ``toppar_all36_lipid_sphingo.str``, a file unrelated to the one that defines the
          residue.
        - present in the merged set but **not** in the consolidated file -- ``extract_for_atomtypes``
          dropped a record it should have kept.  That is a pestifer bug, and saying so here is
          what keeps it from being debugged as a user configuration problem.

        The PSF is the one already parsed for its atom types, so this costs no extra I/O: about
        a second of scanning on a half-million-atom system.
        """
        missing = check_psf_parameters(psf, minimal)
        if not missing.any():
            logger.debug(f'consolidate_params: {outname} resolves every atom type and bonded '
                         f'term in {psf_path}')
            return

        absent = check_psf_parameters(psf, combined)     # in none of the source files
        dropped = subtract(missing, absent)              # loaded, but lost in consolidation

        parts = []
        if absent.any():
            parts.append(format_missing(
                absent, '',
                header=f'{psf_path} needs force-field terms that none of this run\'s '
                       f'{len(self.parameters)} parameter file(s) define:',
                advice='Add the stream file that carries them to charmmff.standard.str (or '
                       'charmmff.custom.str) in your config. A residue\'s parameters are not '
                       'always in the file that defines the residue: GLYM is defined in '
                       'toppar_all36_lipid_prot.str but takes an angle from '
                       'toppar_all36_lipid_sphingo.str.'))
        if dropped.any():
            parts.append(format_missing(
                dropped, '',
                header=f'THIS IS A PESTIFER BUG. The following terms were present in the merged '
                       f'parameter set but are absent from the consolidated {outname}, so '
                       f'extract_for_atomtypes dropped records it should have kept:',
                advice='Please report this, with the .psf and the config, at '
                       'https://github.com/cameronabrams/pestifer/issues.'))
        raise PestiferBuildError('\n'.join(parts))

    def _stage_params_to_local_scratch(self):
        """Copy parameter files to node-local scratch and rewrite the script to use absolute local paths.

        Shared-filesystem reads (Lustre/NFS) during Charm++ multi-thread startup can be very slow
        under load.  Staging to $TMPDIR ensures NAMD reads from local storage regardless of
        shared-FS congestion.  Has no effect if $TMPDIR is not set or parameters list is empty.
        """
        tmpdir = os.environ.get('TMPDIR', '')
        if not tmpdir or not self.parameters:
            return
        scratch = os.path.join(tmpdir, f'namd_params_{os.getpid()}')
        os.makedirs(scratch, exist_ok=True)
        replacements = {}
        for p in self.parameters:
            src = os.path.abspath(p)
            # Stage under the SOURCE directory's fingerprint, and copy every time.  The scratch
            # directory is keyed by pid, which every nested build in this process shares, and a
            # nested build restarts task numbering -- so each one writes
            # `00-01-000_md-minimize_minimal.prm`.  Staging by basename alone, and skipping the
            # copy when that name already existed, meant the SECOND conformer build in a job read
            # the FIRST one's parameters: a POPC build ran on sphingomyelin's file and died on the
            # ester oxygen OSL, which that file has no reason to contain (diagnosed from the
            # reporter's logs 2026-09-22 -- NAMD's own BONDS/ANGLES/DIHEDRAL/IMPROPER/VDW counts
            # were PSM's exactly, against POPC-init.psf).
            keyed = os.path.join(scratch, hashlib.sha1(os.path.dirname(src).encode()).hexdigest()[:8])
            os.makedirs(keyed, exist_ok=True)
            dst = os.path.join(keyed, os.path.basename(p))
            shutil.copy2(src, dst)
            replacements[p] = dst
        # Rewrite 'parameters <basename>' lines in the already-written script file
        with open(self.scriptname, 'r') as fh:
            script = fh.read()
        for basename, localpath in replacements.items():
            script = script.replace(f'parameters {basename}', f'parameters {localpath}')
        with open(self.scriptname, 'w') as fh:
            fh.write(script)
        logger.debug(f'Parameter files staged to local scratch: {scratch}')

    def _build_launch_command(self, **kwargs):
        """
        Construct the :class:`~pestifer.core.command.Command` used to launch NAMD.

        The form of the command depends on whether NAMD is running in CPU or GPU mode,
        whether the process is running under SLURM, and -- for CPU mode under SLURM -- the
        ``cpu-parallel-launcher`` configuration option (``auto``, ``numactl``, ``srun``, or
        ``charmrun``). See :meth:`runscript` for the recognized keyword arguments.

        Returns
        -------
        Command
            The command object that will be run to launch NAMD.
        """
        assert hasattr(self, 'scriptname'), f'No scriptname set.'
        clamped_from = None
        if kwargs.get('single_cpu_only', False):
            use_cpu_count = 1
        elif kwargs.get('local_execution_only', False):
            # A non-periodic stage (a vacuum minimization) is small and short, so a multi-node
            # launch costs more in communication than it gains in cores -- but on a multi-node
            # allocation the clamp leaves the other nodes idle, and it silently contradicts an
            # explicit --ncpus.  Keep the clamp, say so, and let a config turn it off: 2 of the
            # 215 launches of one membrane build ran at 48 of 192 PEs, and the only trace was a
            # debug line, which cost an audit of the whole log to explain.
            if self.namd_config.get('vacuum-runs-single-node', True):
                use_cpu_count = min(self.local_ncpus, self.ncpus)
                # reported below, once the launcher is known: srun takes its rank count from the
                # allocation and ignores this number entirely, so announcing a clamp there would
                # describe something that did not happen
                clamped_from = self.ncpus if use_cpu_count < self.ncpus else None
            else:
                use_cpu_count = self.ncpus
                logger.debug('non-periodic system, but vacuum-runs-single-node is false: using '
                             f'all {use_cpu_count} PEs')
        else:
            use_cpu_count = self.ncpus
        if kwargs.get('single_gpu_only', False):
            use_gpu_count = 1
            use_gpu_devices = '0'
        else:
            use_gpu_count = self.ngpus
            use_gpu_devices = self.gpu_devices
        logger.debug(f'NAMD using {use_cpu_count} PE(s)')
        # Set by the launcher branches below: srun spawns one rank per allocated SLURM task and
        # never sees use_cpu_count, so it cannot be clamped.
        honors_pe_count = True
        # Whether NAMD will run entirely on a single node. Node-local parameter staging
        # ($TMPDIR scratch) is only valid in that case; a multi-node launch must read the
        # parameter files from the shared filesystem visible to every node.
        self._single_node_launch = True
        if self.namd_type == 'cpu' or kwargs.get('cpu_override', False):
            # A 1-PE run needs no launcher, and must not get a multi-node one.  The conformer and
            # solvent-box builds pestifer spawns for an uncached PDB-repository entry are
            # single-molecule vacuum runs marked 'single-core', but the launcher was still chosen
            # from the SLURM environment: inside a batch job that resolved to srun, which ignores
            # the PE count entirely and direct-launches one rank per allocated task.  On a cluster
            # whose MPI lacks SLURM PMI support that aborts in MPI_Init, so no build needing an
            # uncached entry could start from a batch job at all (reported 2026-09-21, pestifer
            # 3.22.3, Picotte).  Launch it the way a login node would.
            if self.in_slurm_job and kwargs.get('single_cpu_only', False):
                logger.info('single-molecule run: launching NAMD directly on 1 PE rather than '
                            'through the SLURM launcher, which a one-rank job does not need')
            if self.in_slurm_job and not kwargs.get('single_cpu_only', False):
                launcher = self.namd_config.get('cpu-parallel-launcher', 'auto')
                if launcher == 'auto':
                    # A single-node multicore launch cannot span nodes, so use srun (an MPI
                    # build) whenever the allocation has more than one node.
                    nnodes = int(self.slurmvars.get('SLURM_NNODES', 1))
                    launcher = 'srun' if nnodes > 1 else 'numactl'
                    logger.debug(f'cpu-parallel-launcher auto -> {launcher} (SLURM_NNODES={nnodes})')
                if launcher == 'srun':
                    # MPI build of NAMD: let SLURM spawn one rank per allocated task
                    # (SLURM_NNODES x SLURM_NTASKS_PER_NODE). Do NOT pass +p -- the rank
                    # count comes from the SLURM allocation; passing +p here would conflict.
                    # Some MPI runtimes (notably Intel MPI) need an explicit PMI plugin or
                    # every rank inits as an independent 1-PE job; set 'srun-mpi-type' to
                    # e.g. pmi2 or pmix to emit 'srun --mpi=<type>'.
                    mpi_type = self.namd_config.get('srun-mpi-type', '')
                    mpi_flag = f'--mpi={mpi_type} ' if mpi_type else ''
                    c = Command(f'srun {mpi_flag}{self.namd} {self.scriptname}')
                    self._single_node_launch = False
                    honors_pe_count = False
                elif launcher == 'mpirun':
                    # MPI build launched by the MPI runtime's own process manager (e.g. Intel
                    # MPI Hydra), which reads the SLURM allocation to place ranks across nodes.
                    # Use this when plain srun fails to wire ranks into one MPI_COMM_WORLD.
                    c = Command(f'mpirun -np {use_cpu_count} {self.namd} {self.scriptname}')
                    self._single_node_launch = False
                elif launcher == 'charmrun':
                    # net (charmrun) build of NAMD: use charmrun's MPI launcher (++mpiexec)
                    # so Charm++ spawns PEs across the allocated nodes via SLURM.
                    c = Command(f'{self.charmrun} +p {use_cpu_count} ++mpiexec {self.namd} {self.scriptname}')
                    self._single_node_launch = False
                else:
                    # single-node multicore/SMP build: one process, N worker threads, node-local.
                    c = Command(f'numactl --interleave=all {self.namd} +p {use_cpu_count} {self.scriptname}')
            else:
                c = Command(f'{self.charmrun} +p {use_cpu_count} {self.namd} {self.scriptname}')
        elif self.namd_type == 'gpu':
            if self.in_slurm_job:
                use_cpu_count = 8 if use_gpu_count == 1 else (use_gpu_count - 1) * 8 + 8 - (use_gpu_count - 1)
            else:
                use_cpu_count = self.local_ncpus
            if use_gpu_count > 1:
                pmepes = use_cpu_count - (use_gpu_count - 1) * 8
                pmepes_flag = f'+pmepes {pmepes} '
            else:
                pmepes_flag = ''
            c = Command(f'{self.namdgpu} +p{use_cpu_count} {pmepes_flag}+setcpuaffinity +devices {use_gpu_devices} {self.scriptname}')
        if clamped_from and honors_pe_count:
            logger.info(f'non-periodic system: single-node launch on {use_cpu_count} of '
                        f'{clamped_from} PEs (set namd: vacuum-runs-single-node: false to use the '
                        f'whole allocation)')
        return c

    def runscript(self, **kwargs):
        """
        Run the NAMD script using the NAMD command line interface.
        This method constructs a command to execute NAMD with the specified script and options.

        Parameters
        ----------
        kwargs : dict
            A dictionary of options to be passed to the NAMD command. This can include:
            - ``local_execution_only``: If True, use the local CPU count instead of the configured CPU count.
            - ``single_gpu_only``: If True, use only one GPU device.
            - ``cpu_override``: If True, force the use of CPU settings even if the NAMD type is ``gpu``.
        """
        assert hasattr(self, 'scriptname'), f'No scriptname set.'
        c = self._build_launch_command(**kwargs)
        logger.debug(f'NAMD launch command: {c.c}')
        if self.in_slurm_job and self._single_node_launch:
            # Node-local scratch is private to each node; only stage when the whole run is
            # on one node. A multi-node launch reads parameters from the shared filesystem.
            self._stage_params_to_local_scratch()
        self.logname = f'{self.basename}.log'
        self.logparser = NAMDLogParser(basename=self.basename)
        self.logparser.auxparser = NAMDxstParser(basename=f'{self.basename}')
        progress_struct = None
        if self.progress:
            progress_struct = NAMDProgress()
            self.logparser.enable_progress_bar(progress_struct)
        return c.run(logfile=self.logname, logparser=self.logparser)

