# Author: Cameron F. Abrams, <cfa22@drexel.edu>
""" 
A class for parsing the config file and creating the :class:`Config` object 
Pestifer's user-configuration input uses ycleptic, an enhanced, YAML-based
configuration file manager.  The :class:`Config` object is a descendent of the
:class:`Yclept` class.  It also houses the :class:`pestifer.core.resourcemanager.ResourceManager` object, which manages
access to the contents of Pestifer's :mod:`pestifer.resources` subpackage.
"""

import os
import re
import sys
import copy
import logging
import shutil
import subprocess
from importlib.metadata import version
from importlib.resources import files as pkg_files
from ycleptic import Yclept

from .errors import PestiferError
from .resourcemanager import ResourceManager
from ..tasks.taskcollections import TaskList
from ..util.stringthings import my_logger, __pestifer_version__
from ..scripters import PsfgenScripter, NAMDColvarInputScripter, VMDScripter, GenericScripter
from ..scripters.namd import NAMDScripter

from ..charmmff import fileset

logger = logging.getLogger(__name__)

MIN_CATDCD_VERSION = (5, 2)
"""Oldest ``catdcd`` whose DCD round-trip preserves residue insertion codes.

Not a compatibility floor: earlier versions read and write frames *successfully* while dropping
the insertion codes that distinguish residues sharing a sequence number, so they corrupt any
antibody-like structure silently.  See :meth:`Config._verify_catdcd_version`."""


def _version_tuple(text: str):
    """``(major, minor)`` parsed from a leading dotted version, or None if there isn't one."""
    m = re.match(r'\s*(\d+)(?:\.(\d+))?', text or '')
    return (int(m.group(1)), int(m.group(2) or 0)) if m else None



def detect_local_gpu_ids() -> list:
    """Return the indices of local NVIDIA GPUs by querying ``nvidia-smi``.

    Returns an empty list if ``nvidia-smi`` is not on PATH, fails, or reports no
    GPUs.  This replaces the former GPUtil dependency, which was an unmaintained
    wrapper around the same ``nvidia-smi`` query and pulled in ``distutils`` (and
    hence ``setuptools``) on Python 3.12+.
    """
    exe = shutil.which('nvidia-smi')
    if not exe:
        return []
    try:
        out = subprocess.run([exe, '--query-gpu=index', '--format=csv,noheader'],
                             capture_output=True, text=True, timeout=10)
    except (OSError, subprocess.SubprocessError):
        return []
    if out.returncode != 0:
        return []
    return [int(tok) for tok in out.stdout.split() if tok.strip().isdigit()]


def visible_gpu_ordinals():
    """The device ordinals a CUDA process will see, from ``CUDA_VISIBLE_DEVICES``.

    CUDA renumbers the devices that variable names from 0, so a process given ``2`` or
    ``GPU-<uuid>`` sees one device, ordinal 0, and that is what NAMD's ``+devices`` takes.
    Returns None when the variable is unset (every device is visible, under its own index),
    and an empty list when it hides every device (empty, or starting with ``-1``).
    """
    cvd = os.environ.get('CUDA_VISIBLE_DEVICES')
    if cvd is None:
        return None
    tokens = [t.strip() for t in cvd.split(',') if t.strip()]
    if not tokens or tokens[0].startswith('-1'):
        return []
    return list(range(len(tokens)))


class Config(Yclept):
    """ 
    A class for managing the configuration of Pestifer.
    This class extends the :class:`ycleptic.yclept.Yclept` class to provide additional functionality
    specific to Pestifer's configuration needs.

    Parameters
    ----------
    userfile : str, optional
        Path to the user-specific configuration file. If not provided, the default configuration is used.
    userdict : dict, optional
        A dictionary of user-specific configuration options. If not provided, the default configuration is used.
    quiet : bool, optional
        If True, suppresses output to the console. Default is False.
    RM : ResourceManager
        An instance of the ResourceManager class, which manages access to the contents of Pestifer's resources.
    basefile : str
        Optional name of the Ycleptic-format base file
    processor_type_override : str
        Optional 'cpu'/'gpu' override for ``namd.processor-type``, expressing a CLI flag
        (``run --gpu``) as the config key it is defined to be equivalent to.  Applied to
        the user config itself, so it reaches the scripters, ``--complete-config`` output,
        and any subconfiguration derived via :meth:`taskless_subconfig`.
    seed_override : int
        Optional override for ``namd.seed``, expressing ``run --seed`` the same way.  This is
        how independent replicas of one system are generated: same config, different seed.
    """

    #: Commands the last real build in this process resolved, for a nested build to adopt when its
    #: own ``paths`` are still at their defaults.  See :meth:`_set_shell_commands`.
    _resolved_toolchain: dict = {}

    def __init__(self, userfile='', userdict={}, quiet=False, RM: ResourceManager = None, basefile: str = '', ncpus_override: int = 0,
                 processor_type_override: str = '', seed_override: int = None):
        self.userfile = userfile
        self.userdict = userdict
        self.quiet = quiet
        self.basefile = basefile
        self.RM = RM
        self.ncpus_override = ncpus_override
        self.processor_type_override = processor_type_override
        self.seed_override = seed_override
        self.my_processor_info = ''
        self.kwargs_to_scripters = {}

    def configure_new(self):
        if not self.quiet:
            vrep = f'pestifer v. {__pestifer_version__}\n  ycleptic v. {version("ycleptic")}\n  pidibble v. {version("pidibble")}'
            my_logger(vrep, logger.info, just='<', frame='*', fill='', no_indent=True)
        return self.configure()

    def configure(self):
        if not self.basefile:
            self.basefile = str(pkg_files('pestifer.schema').joinpath('base.yaml'))
        assert os.path.exists(self.basefile), f'Base config file {self.basefile} does not exist.'
        # ycleptic's init:
        super().__init__(self.basefile, userfile=self.userfile, userdict=self.userdict)

        # A CLI processor-type flag is *defined* to be equivalent to the config key, so write
        # it into the user config rather than patching the resolved state afterward.  Doing it
        # here -- before shell commands are resolved and the scripters are built -- is what
        # makes --gpu reach the scripters and the --check preflight alike.
        if self.processor_type_override:
            self['user']['namd']['processor-type'] = self.processor_type_override
        if self.seed_override is not None:
            self['user']['namd']['seed'] = int(self.seed_override)

        fileset.fold_legacy_groups(self['user'].get('charmmff'))

        self.my_processor_info = self._set_processor_info()
        if not self.quiet:
            my_logger(self.my_processor_info, logger.info, just='<', frame='*', fill='')
        if self.RM is None:
            self.RM = ResourceManager(charmmff_config=self['user']['charmmff'])
        self._set_internal_shortcuts()
        self._set_shell_commands(verify_access=(self.userfile != ''))
        self._set_kwargs_to_scripters()
        self.scripters = {
            'psfgen': PsfgenScripter(**self.kwargs_to_scripters),
            'namd': NAMDScripter(**self.kwargs_to_scripters),
            'tcl': VMDScripter(**self.kwargs_to_scripters),
            'data': GenericScripter(**self.kwargs_to_scripters),
            'vmd': VMDScripter(**self.kwargs_to_scripters),
            'namd_colvar': NAMDColvarInputScripter(**self.kwargs_to_scripters)
        }
        return self

    def taskless_subconfig(self) -> 'Config':
        """ Create a taskless subconfiguration from the progenitor configuration.

        The subconfiguration inherits the progenitor's user settings (NAMD launcher,
        paths, force field, psfgen options, ...) so that tasks executed by a
        subcontroller -- e.g. the relaxation MD inside ``make_membrane_system`` -- run
        in the same execution environment as the top-level run.  Only the task list is
        reset to empty; without this inheritance the subcontroller would fall back to
        schema defaults (e.g. ``cpu-parallel-launcher: auto``) and ignore user overrides.

        ``--ncpus`` has to be passed explicitly.  ``--gpu`` and ``--seed`` reach a subconfig
        through the user dict copied above, because :meth:`configure` writes them there, but
        the PE count is not a user key -- it is computed in :meth:`_set_processor_info`.  A
        subconfig built without it recomputed the count from the node it happened to be on,
        so on a 4-node allocation a membrane build launched every one of its 215 NAMD runs
        with one node's worth of ranks while reporting the full count (found 2026-09-16).
        """
        user_overrides = {k: copy.deepcopy(v) for k, v in self['user'].items() if k != 'tasks'}
        subconfig = self.__class__(userdict=user_overrides, quiet=True, RM=self.RM,
                                   ncpus_override=self.ncpus_override).configure()
        subconfig['user']['tasks'] = TaskList([])
        return subconfig

    def get_scripter(self, scripter_name: str):
        """ 
        Get a scripter instance by name.

        Parameters
        ----------
        scripter_name : str
            The name of the scripter to retrieve: 'psfgen', 'namd', 'namd_colvar', 'tcl', 'data' or 'vmd'.

        Returns
        -------
        Scripter
            An instance of the requested scripter.
        """
        if scripter_name in self.scripters:
            return self.scripters[scripter_name]
        else:
            raise ValueError(f'Scripter {scripter_name} not found.')

    def _set_kwargs_to_scripters(self):
        """
        Defines a collection of resources sent to all scripters
        """
        assert self.RM.charmmff_content is not None, 'ResourceManager must have charmmff_content set.'
        self.kwargs_to_scripters = dict(
            charmmff = self.RM.charmmff_content,
            charmmff_content = self.RM.charmmff_content,
            charmmff_config = self['user']['charmmff'],
            charmrun = self.shell_commands['charmrun'],
            gpu_devices = self.gpu_devices,
            local_ncpus = self.local_ncpus,
            namd = self.shell_commands['namd3'],
            namd3gpu = self.shell_commands['namd3gpu'],
            namd_config = self['user']['namd'],
            namd_deprecates = self['user']['namd'].get('deprecated3', {}),
            namd_type = self.namd_type,
            namd_version = self['user']['namd'].get('version', '3.0'),
            ncpus = self.ncpus,
            ngpus = self.ngpus,
            psfgen_config = self['user']['psfgen'],
            progress = self.use_terminal_progress,
            slurmvars = self.slurmvars,
            tcl_root = self.tcl_root,
            tcl_pkg_path = self.tcl_pkg_path,
            tcl_script_path = self.tcl_script_path,
            vmd = self.shell_commands['vmd'],
            vmd_startup_script = self.vmd_startup_script,
        )

    def _usable_ncpus(self) -> int:
        """
        Cores this process may actually *use* on this node.

        ``os.cpu_count()`` reports the machine's cores and is wrong under any cpu restriction
        -- a SLURM cgroup, a container, a cpuset, ``taskset``.  Inside a 24-core allocation on
        a 48-core node it says 48, and NAMD is then launched with more PEs than Charm++ is
        allowed to bind, which it refuses.

        Sources, most trustworthy first:

        - ``SLURM_CPUS_PER_TASK`` / ``SLURM_CPUS_ON_NODE`` -- what the scheduler granted.  Some
          sites do not enforce that with cgroup affinity, in which case affinity over-reports.
        - ``os.sched_getaffinity(0)`` -- what the kernel will actually schedule us on.  Correct
          under cgroups, containers and ``taskset`` alike, and needs no scheduler-specific
          knowledge.  Absent on non-Linux.
        - ``os.cpu_count()`` -- last resort.

        Where two disagree the smaller is right: each is an upper bound on what we may use.

        This is deliberately a *per-node* count.  It feeds NAMD's ``+p``, which for the
        multicore build wants cores on this node; the multi-node launcher decision is made
        separately from ``SLURM_NNODES`` in :mod:`pestifer.scripters.namd`.
        """
        candidates = []
        for var in ('SLURM_CPUS_PER_TASK', 'SLURM_CPUS_ON_NODE'):
            raw = self.slurmvars.get(var)
            if raw:
                try:
                    n = int(raw)
                except ValueError:
                    logger.debug(f'{var}={raw!r} is not an integer; ignoring')
                    continue
                if n > 0:
                    candidates.append(n)
        try:
            candidates.append(len(os.sched_getaffinity(0)))
        except AttributeError:
            pass  # not Linux
        if not candidates:
            candidates.append(os.cpu_count() or 1)
        return min(candidates)

    def _allocation_ncpus(self, nnodes: int) -> int:
        """Cores across the WHOLE SLURM allocation, not just this node.

        ``_usable_ncpus`` is deliberately per-node: it feeds NAMD's ``+p`` for a single-node
        multicore launch.  The auto-detected PE count is a different quantity -- how many ranks a
        multi-node launcher should start -- and taking the per-node number for it silently ran a
        4-node job on one node's worth of cores.  That is what happened between 3.22.2 and 3.22.9:
        an 8-node allocation that reported 384 PEs under 3.21.0 reported 48, and a 25-hour
        equilibration ran on 48 of 192 cores (reported 2026-09-22).

        ``SLURM_JOB_CPUS_PER_NODE`` is the scheduler's own per-node breakdown of the allocation
        (``48(x4)``, or ``72,48(x2)`` for a heterogeneous one), so it is read first and summed;
        failing that, this node's count times the node count.
        """
        raw = self.slurmvars.get('SLURM_JOB_CPUS_PER_NODE', '')
        total = 0
        for group in raw.split(','):
            group = group.strip()
            if not group:
                continue
            count, _, mult = group.partition('(x')
            try:
                n = int(count)
                reps = int(mult.rstrip(')')) if mult else 1
            except ValueError:
                logger.debug(f'SLURM_JOB_CPUS_PER_NODE={raw!r} is not parseable; ignoring')
                total = 0
                break
            total += n * reps
        if total > 0:
            return total
        per_node = self.slurmvars.get('SLURM_CPUS_ON_NODE')
        try:
            per_node = int(per_node)
        except (TypeError, ValueError):
            per_node = self.local_ncpus
        return max(1, per_node) * max(1, nnodes)

    def _set_processor_info(self):
        """ 
        Determine the number of CPUs and GPUs available for this process.
        This method checks if the process is running under SLURM (a job scheduler)
        and retrieves the number of nodes and tasks per node. If SLURM variables are not set,
        it defaults to the local CPU count. It also checks for available GPUs via nvidia-smi.
        If running under SLURM, the return value includes the number of nodes and tasks per node.
        If running locally, it includes the local CPU count and the number of GPUs detected.
        If no GPUs are detected, it will not mention GPUs in the output.
        If GPUs are detected, it will include the number of GPUs and their IDs.

        Returns
        -------
        str
            A string summarizing the number of CPUs and GPUs available.
        """
        self.slurmvars = {k: os.environ[k] for k in os.environ if 'SLURM' in k}
        self.local_ncpus = self._usable_ncpus()
        self.ngpus = 0
        self.gpu_devices = ''
        retstr = ''
        in_slurm = bool(self.slurmvars) and 'SLURM_JOB_ID' in self.slurmvars
        if in_slurm:
            nnodes = int(self.slurmvars.get('SLURM_NNODES', 1))
            ncpus = self._allocation_ncpus(nnodes)
            retstr += f'SLURM: {nnodes} node{"s" if nnodes > 1 else ""}; {self.local_ncpus} cpus'
            if nnodes > 1:
                # name both numbers: the per-node one alone read as the whole allocation, and
                # nothing downstream said otherwise
                retstr += f'/node, {ncpus} total'
            visible = visible_gpu_ordinals()
            if visible is not None:
                # SLURM sets CUDA_VISIBLE_DEVICES for a GPU allocation, and CUDA renumbers what
                # it names from 0.  SLURM_JOB_GPUS holds the node's GLOBAL indices, so passing it
                # to +devices killed any job not given physical device 0 ("unable to bind to
                # CUDA device 2 ... only 1 devices are present").
                self.gpu_devices = ','.join(str(i) for i in visible)
                self.ngpus = len(visible)
            elif 'SLURM_JOB_GPUS' in self.slurmvars:
                self.gpu_devices = self.slurmvars['SLURM_JOB_GPUS']
                self.ngpus = len([g for g in self.gpu_devices.split(',') if g])
            if self.ngpus:
                ess = 's' if self.ngpus > 1 else ''
                retstr += f'; {self.ngpus} gpu{ess}'
        else:
            retstr += f'Local: {self.local_ncpus} cpus'
            ncpus = self.local_ncpus
            gpu_ids = detect_local_gpu_ids()
            visible = visible_gpu_ordinals()
            if gpu_ids and visible is not None:
                # nvidia-smi lists physical indices whatever CUDA_VISIBLE_DEVICES says; NAMD
                # sees only the visible set, numbered from 0
                gpu_ids = visible
            if gpu_ids:
                self.ngpus = len(gpu_ids)
                self.gpu_devices = ','.join(str(i) for i in gpu_ids)
                ess = 's' if self.ngpus > 1 else ''
                retstr += f'; {self.ngpus} gpu{ess}'

        if self.ncpus_override > 0:
            ncpus = self.ncpus_override
            retstr += f'; will use {ncpus} PEs (--ncpus override)'
        else:
            user_ncpus = self['user']['namd'].get('ncpus', 0)
            if user_ncpus > 0:
                ncpus = user_ncpus
                retstr += f'; will use {ncpus} PEs (config-specified)'
            else:
                retstr += f'; will use {ncpus} PEs (auto-detected)'
        self.ncpus = ncpus
        return retstr

    def _set_shell_commands(self, verify_access=True):
        """ Defines all shell commands used by Pestifer.

        When ``verify_access`` is True -- a build run, i.e. a user config file was
        supplied -- every command in ``required_commands`` must resolve on PATH and
        be executable, or a :class:`PestiferError` is raised.  When False -- a
        standalone post-processing subcommand such as ``desolvate`` or ``mdplot``,
        which uses only a subset (typically ``vmd``/``catdcd``) -- a missing command
        is recorded and warned about rather than treated as fatal, so those
        subcommands are not gated on the full NAMD toolchain being loaded.
        The task that actually needs a given command fails loudly itself if the
        command is missing when used (see e.g. ``DesolvateTask``).
        """
        required_commands = ['charmrun', 'namd3', 'vmd', 'catdcd']
        # A build that generates a missing PDB-repository entry runs a whole nested pipeline in
        # this same process, and that pipeline builds its Config from defaults -- so it resolved
        # `namd3` and `charmrun` off PATH while the parent used the absolute paths the user
        # configured.  On a node whose PATH led somewhere else that ran a DIFFERENT NAMD: a
        # multicore-CUDA build served a CPU-only job and died with "no CUDA-capable device is
        # detected" (reported 2026-09-22).  A command still at its schema default (the bare name)
        # therefore adopts what this process already resolved; a command the user named explicitly
        # is never overridden.
        inherited = Config._resolved_toolchain
        # Resolved and made available, but never required: a command only some subcommand needs.
        # Requiring `obabel` would break every build for the majority who never run
        # `make-ligand-mol2`, and that subcommand already fails loudly and by name when it is
        # missing.  Recording it here is what makes `paths.obabel` relocatable at all.
        optional_commands = ['obabel']
        command_alternates = {'namd3': 'namd2'}
        self.shell_commands = {}

        def _missing(msg):
            if verify_access:
                raise PestiferError(msg)
            logger.warning(f'{msg} Continuing; the task that uses it will fail if it is actually needed.')

        for rq in required_commands:
            self.shell_commands[rq] = self['user']['paths'][rq]
            if self.shell_commands[rq] == rq and inherited.get(rq):
                logger.debug(f'{rq}: inheriting {inherited[rq]} from this process\'s build')
                self.shell_commands[rq] = inherited[rq]
            rq_resolved = shutil.which(self.shell_commands[rq])
            if not rq_resolved and rq in command_alternates:
                rqalt = command_alternates[rq]
                self.shell_commands[rq] = self['user']['paths'][rqalt]
                rq_resolved = shutil.which(self.shell_commands[rq])
                if rq_resolved:
                    logger.info(f'Using alternate command {self.shell_commands[rq]} for {rq}.')
            if not rq_resolved:
                if rq in command_alternates:
                    _missing(f'Cannot find or execute required command '
                             f'{self["user"]["paths"][rq]!r} or alternate '
                             f'{self["user"]["paths"][command_alternates[rq]]!r}.')
                else:
                    _missing(f'Cannot find or execute required command {self.shell_commands[rq]!r}.')
            if rq_resolved is not None and verify_access:
                assert os.access(rq_resolved, os.X_OK), f'You do not have permission to execute {rq_resolved}'
        # Invoked by literal name rather than through `paths`, so there is no key to resolve --
        # only something to probe.  Kept separate from optional_commands for exactly that reason.
        probe_only_commands = ['pdb2pqr']
        for opt in optional_commands:
            self.shell_commands[opt] = self['user']['paths'][opt]
        if verify_access:
            # Probe, never fail: an optional command is used by a minority of builds and
            # requiring it would break the majority who never touch it.  The *timing* is the
            # point -- a sweep that dies fifteen builds in because example 6 wants `pdb2pqr`
            # spent an hour to report something knowable at second one.  The task itself still
            # raises by name when it is actually reached.
            for opt in list(optional_commands) + probe_only_commands:
                exe = self.shell_commands.get(opt, opt)
                if not shutil.which(exe):
                    logger.warning(f'Optional command {exe!r} was not found on PATH. Builds that '
                                   f'do not use it are unaffected; one that does will fail by '
                                   f'name when it reaches that task.')

        if verify_access:
            self._verify_catdcd_version()

        # Decide CPU vs GPU from the CONFIGURED names, not from what they resolved to.  The test
        # for "the user named no separate GPU binary" is `paths.namd3gpu == paths.namd3`, and both
        # default to 'namd3'; comparing a resolved or inherited absolute namd3 against the default
        # made them differ, so `auto` found a "GPU binary" on PATH and emitted +devices to a CPU
        # build.  The integration gate caught that before it shipped.
        namd3_path = self['user']['paths']['namd3']
        namd3gpu_path = self['user']['paths']['namd3gpu']
        processor_type = self['user']['namd'].get('processor-type', 'auto')
        if processor_type not in ('auto', 'cpu', 'gpu'):
            logger.warning(f'namd.processor-type {processor_type!r} not recognized; using \'auto\'.')
            processor_type = 'auto'
        self.namd_type, chosen_gpu_cmd = \
            self._resolve_namd_type(processor_type, namd3_path, namd3gpu_path)
        # ...but launch what we resolved: when the choice is namd3 itself, that is the resolved or
        # inherited path, not the bare name the decision was made on.
        self.shell_commands['namd3gpu'] = (self.shell_commands['namd3']
                                           if chosen_gpu_cmd == namd3_path else chosen_gpu_cmd)
        if self.namd_type == 'gpu' and verify_access:
            namd3gpu_resolved = shutil.which(self.shell_commands['namd3gpu'])
            if namd3gpu_resolved:
                assert os.access(namd3gpu_resolved, os.X_OK), f'You do not have permission to execute {namd3gpu_resolved}'
        self._report_gpu_mode()
        self.namd_deprecates = self['user']['namd']['deprecated3']

        # Launch by the path that was resolved, not by the name.  The startup banner already
        # prints the absolute path it found, which reads as a guarantee about what will run -- and
        # it was not one: a launcher that re-resolves a bare name on a compute node (mpirun does)
        # can find a different binary earlier on that node's PATH.  A multicore-CUDA NAMD pinned in
        # a user's ~/.bashrc ran a CPU-only job that way and died with "no CUDA-capable device is
        # detected" (reported 2026-09-22).  Done after the namd3/namd3gpu comparison above, which
        # compares the names as configured.
        # Only the commands a *remote* launcher re-resolves: NAMD and charmrun are started on a
        # compute node by mpirun/srun/charmrun, which look the name up in that node's PATH.  vmd,
        # catdcd and obabel run here, in this process's own environment, and stay as configured --
        # `paths.obabel` naming a bare command is a documented contract.
        for name in ('namd3', 'namd3gpu', 'charmrun'):
            cmd = self.shell_commands.get(name)
            resolved = shutil.which(cmd) if cmd else None
            if resolved and resolved != cmd:
                logger.debug(f'{name}: will launch as {resolved}')
                self.shell_commands[name] = resolved
        if verify_access:
            # this is a real build's toolchain; a nested build in the same process adopts it
            Config._resolved_toolchain = dict(self.shell_commands)

    def _verify_catdcd_version(self):
        """Refuse a ``catdcd`` older than :data:`MIN_CATDCD_VERSION`.

        Every other external program is checked for presence alone, because a wrong version of one
        announces itself -- NAMD rejects a config it does not understand, VMD fails on a script.
        ``catdcd`` is the exception: before 5.2 it reads and writes DCD frames without complaint
        while dropping residue insertion codes, so a build that uses one silently corrupts the
        coordinates of any structure whose residues share sequence numbers (antibodies, and
        anything else with non-standard numbering).  Nothing downstream notices, which is why the
        version is worth a check that presence is not.

        Only a version that parses *and* is definitely too old is fatal.  A probe that fails, times
        out, or reports something unrecognized warns and continues: an advisory probe must never be
        able to block a build through its own malfunction.
        """
        from ..util.provenance import catdcd_version
        cmd = self.shell_commands.get('catdcd')
        if not cmd or not shutil.which(cmd):
            return          # presence is the required-command loop's business, not ours
        reported = catdcd_version(cmd)
        parsed = _version_tuple(reported)
        want = '.'.join(str(v) for v in MIN_CATDCD_VERSION)
        if parsed is None:
            logger.warning(f'Could not determine the version of {cmd!r} (reported {reported!r}); '
                           f'pestifer requires {want} or later, since earlier versions silently '
                           f'drop residue insertion codes.  Continuing.')
            return
        if parsed < MIN_CATDCD_VERSION:
            raise PestiferError(
                f'{cmd!r} reports version {reported}, but pestifer requires {want} or later: '
                f'earlier versions silently drop residue insertion codes when reading and writing '
                f'DCD files, corrupting the coordinates of any structure whose residues share '
                f'sequence numbers.  Install catdcd {want}+ (it ships with VMD 1.9.4 and later).')
        logger.debug(f'catdcd {reported} at {cmd!r} satisfies the {want}+ requirement')

    def _resolve_namd_type(self, processor_type: str, namd3_path: str, namd3gpu_path: str):
        """
        Decide CPU vs GPU mode and the effective ``namd3gpu`` command from the explicit
        ``namd.processor-type`` control and the resolved binaries.

        - ``'cpu'`` -- force CPU; ignore any GPU binary.
        - ``'gpu'`` -- force GPU; use the separate ``namd3gpu`` binary named by
          ``paths.namd3gpu`` if one resolves on PATH.  When that path has been left at its
          default (equal to ``paths.namd3``), fall back to a conventionally-named
          ``namd3gpu`` on PATH before using ``namd3`` itself -- the latter is correct only
          for the single-binary build that ``'auto'`` can never elect on its own, and is
          wrong on a workstation where the CUDA build is a separate executable.
        - ``'auto'`` -- elect GPU only when ``paths.namd3gpu`` names a *separate* binary
          that resolves; otherwise CPU. This is the historical path-inequality behavior.

        Returns ``(namd_type, namd3gpu_command)``.  Logs at most one warning; performs no
        assertions and mutates no state.
        """
        if processor_type == 'cpu':
            return 'cpu', namd3_path
        if processor_type == 'gpu':
            if namd3gpu_path != namd3_path:
                if shutil.which(namd3gpu_path):
                    return 'gpu', namd3gpu_path
                logger.warning(f'namd3gpu {namd3gpu_path!r} not found; running GPU mode with {namd3_path!r}.')
                return 'gpu', namd3_path
            # paths.namd3gpu is still at its default, so the user has named no GPU binary.
            # Look for the conventional name before falling back to namd3: on a workstation
            # where the CUDA build is a separate executable, using namd3 here would emit
            # GPU-resident directives to the CPU build, which NAMD rejects outright with
            # "Can't modify CUDASOAintegrate when that mode was never enabled".
            conventional = shutil.which('namd3gpu')
            if conventional and conventional != shutil.which(namd3_path):
                logger.info(f'namd.processor-type is \'gpu\' and paths.namd3gpu is unset; '
                            f'using {conventional!r} found on PATH')
                return 'gpu', 'namd3gpu'
            # Single-binary build: namd3 itself is the CUDA build.
            return 'gpu', namd3_path
        # auto
        if namd3gpu_path != namd3_path:
            if shutil.which(namd3gpu_path):
                return 'gpu', namd3gpu_path
            logger.warning(f'namd3gpu {namd3gpu_path!r} not found; falling back to CPU mode')
            return 'cpu', namd3_path
        return 'cpu', namd3_path

    def _report_gpu_mode(self):
        """
        State that GPU mode is off, when the host has a GPU and MD will nonetheless run on
        the CPU.

        This is a status line, not a diagnostic: it pairs with the hardware-detection line
        above it, which reports what the host *has*, by reporting what pestifer will *use*.
        Whether GPU mode was declined deliberately (``namd.processor-type: cpu``) or simply
        never elected (``paths.namd3gpu`` left at the default) does not change the fact being
        reported, so this does not distinguish them and offers no advice.

        Silent when the host has no GPU (nothing to report) and when GPU mode is on (the run
        already shows it).
        """
        if self.quiet or self.ngpus < 1 or self.namd_type != 'cpu':
            return
        logger.info('GPU mode is OFF.')

    def _set_internal_shortcuts(self):
        # Progress bars are a terminal animation (carriage-return redraws) rendered by
        # progressbar2 on stderr -- the same stream pestifer logs to. When stderr is not a
        # TTY (redirected to a log file, e.g. 'pestifer run x.yaml &> run.log'), each redraw
        # becomes a separate line and floods the log, so only enable them for an interactive
        # terminal session (and never under a batch scheduler).
        self.use_terminal_progress = len(self.slurmvars) == 0 and sys.stderr.isatty()
        RM = self.RM
        self.tcl_root = RM.get_tcldir()
        assert os.path.exists(self.tcl_root)
        self.tcl_pkg_path = RM.get_tcl_pkgdir()
        assert os.path.exists(self.tcl_pkg_path)
        self.tcl_script_path = RM.get_tcl_scriptsdir()
        assert os.path.exists(self.tcl_script_path)
        self.vmd_startup_script = os.path.join(self.tcl_root, 'vmdrc.tcl')
        assert os.path.exists(self.vmd_startup_script)
        self.namd_config_defaults = self['user']['namd']

        self.segtypes = RM.labels.segtypes
        if self['user']['psfgen']['segtypes']:
            RM.labels.update_segtypes(self['user']['psfgen']['segtypes'])
        # logger.debug(f'segtypes: {self.segtypes}')
        for atom_alias in RM.labels.aliases['atom']:
            if atom_alias not in self['user']['psfgen']['aliases']['atom']:
                # add the atom alias to the user config
                self['user']['psfgen']['aliases']['atom'].append(atom_alias)
        for residue_alias in RM.labels.aliases['residue']:
            if residue_alias not in self['user']['psfgen']['aliases']['residue']:
                # add the residue alias to the user config
                self['user']['psfgen']['aliases']['residue'].append(residue_alias)
        RM.labels.update_aliases(residue_aliases=self['user']['psfgen']['aliases']['residue'],
                                 atom_aliases=self['user']['psfgen']['aliases']['atom'])
        # logger.debug(f'psfgen aliases: {self["user"]["psfgen"]["aliases"]}')
