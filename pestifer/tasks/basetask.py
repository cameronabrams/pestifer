# Author: Cameron F. Abrams, <cfa22@drexel.edu>
""" 
This module defines the :class:`BaseTask` class, which serves as a base class for all task types in the pestifer framework.
The :class:`BaseTask` class provides a common interface and some basic functionality for tasks, including task initialization,
logging, state management, and file handling. It is intended to be subclassed by specific task types that implement their own
specific behavior and functionality.
The :class:`BaseTask` class includes methods for task execution, artifact registration and retrieval, file collection, and task name management.
Tasks hand off results to one another through the pipeline's artifact context (see :class:`~pestifer.core.pipeline.PipelineContext`); a task reads the current ``state`` and other artifacts registered by prior tasks and registers its own.
(VMD-based helpers such as coordinate-file conversion and constraint-PDB generation live on the :class:`VMDTask` subclass, not :class:`BaseTask`.)
The :class:`BaseTask` class is designed to be flexible and extensible, allowing for the creation of various task types that can perform different operations on molecular structures.

Available tasks that inherit from :class:`BaseTask` include all those in the :mod:`pestifer.tasks` subpackage.

"""
from __future__ import annotations

import logging
import os
import re

from abc import ABC, abstractmethod
from time import perf_counter
from typing import TYPE_CHECKING

import numpy as np

from ..core.artifacts import *
from ..core.command import Command
from ..core.errors import PestiferBuildError
from ..core.resourcemanager import ResourceManager
from ..core.pipeline import PipelineContext

from ..scripters import GenericScripter, VMDScripter
from ..scripters.tcl import tcl_quote
from ..util.coord import standardize_pdb_columns
from ..util.util import hmsf
from ..util.provenance import stamp as provenance_stamp

if TYPE_CHECKING:
    from ..core.controller import Controller

logger = logging.getLogger(__name__)
logging.getLogger("matplotlib").setLevel(logging.WARNING)

_BASENAME_INDEX_RE = re.compile(r'^(\d+)-(\d+)-(\d+)_')


def parse_basename_task_index(name) -> int | None:
    """The task index encoded in a ``NN-NN-NN_taskname`` basename/filename, or ``None``.

    Build output files are named ``{controller:02d}-{index:02d}-{subtask:03d}_{taskname}`` (see
    :meth:`BaseTask.next_basename`).  This recovers the middle field -- the task index -- from such a
    name (e.g. ``00-02-00_md.coor`` -> ``2``), so a *branch* pipeline that opens with a
    ``continuation`` from another run's intermediate state can adopt that task's number and keep the
    lineage numbering continuous (the continuation takes the state's index; the next task is +1).
    Returns ``None`` for names that are not index-encoded (the ordinary from-scratch case).
    """
    m = _BASENAME_INDEX_RE.match(os.path.basename(str(name or '')))
    return int(m.group(2)) if m else None


def topology_files_from_psf(psf_filename: str) -> list[str]:
    """The topology files a PSF records, as basenames, in order and without repeats.

    psfgen writes one ``REMARKS topology <path>`` line per topology/stream file it read; this reads
    them from the header (stopping at ``!NATOM``).  Callers that want only stream files filter on
    ``.str``.  The one parser of these remarks for the tasks that resume from a PSF -- continuation,
    merge and psfgen's readpsf-preserve mode used to carry a copy each.
    """
    names = []
    with open(psf_filename, 'r') as f:
        for line in f:
            line = line.strip()
            if '!NATOM' in line:
                break
            if line.startswith('REMARKS topology'):
                name = os.path.basename(line.split()[-1])
                if name not in names:
                    names.append(name)
    return names


def restore_chain_ids_from_reference(target_pdb: str, reference_pdb: str) -> None:
    """
    Overwrite the chainID column of ``target_pdb`` in place with the chain each atom held
    in ``reference_pdb``, matched by ``(segid, resid)``.

    A PSF has no chain column, so ``catdcd`` (and VMD generally) re-derives chainID from
    segid on every PSF->PDB regeneration, silently collapsing any chain that differs from
    its segid -- e.g. merged copies deliberately given distinct chains. Restoring from a
    reference PDB that still carries the intended chains keeps arbitrary chain IDs alive
    across the round trip. Atoms with no ``(segid, resid)`` match in the reference keep
    whatever chain catdcd assigned.
    """
    ref: dict[tuple[str, str], str] = {}
    with open(reference_pdb) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                ref[(line[72:76].strip(), line[22:26].strip())] = line[21]
    if not ref:
        return
    out = []
    with open(target_pdb) as f:
        for line in f:
            if line.startswith(('ATOM', 'HETATM')):
                chain = ref.get((line[72:76].strip(), line[22:26].strip()))
                if chain is not None:
                    line = line[:21] + chain + line[22:]
            out.append(line)
    with open(target_pdb, 'w') as f:
        f.writelines(out)


class BaseTask(ABC):
    """ 
    A base class for Tasks. This class is intended to be subclassed by specific task types.
    It provides a common interface and some basic functionality for tasks.  All tasks are
    assigned to a PipelineContext owned by a Controller.

    Parameters
    ----------
    config_specs : dict, optional
        A dictionary of configuration specifications. This can include task-specific settings.
    controller_specs : dict, optional
        A dictionary of specifications provided by the controller that created this task.
        It can include attributes like `prior`, `index`, `scripters`, `taskname`, and `controller_index`.

    """

    _yaml_header = 'task'  # used to identify the task in YAML files

    _init_msg_options: tuple[str] = ('INITIATED', 'STARTED', 'BEGUN', 'SET IN MOTION', 'KICKED OFF', 'LIT', \
                                     'SPANKED ON THE BOTTOM', 'LAUNCHED', 'KICKED OUT OF THE NEST', 'COMMENCED', \
                                     'ACTIVATED', 'UNLEASHED', 'ENGAGED', 'SPAWNED', 'BIRTHED', 'BORN', \
                                     'KICKED INTO GEAR', 'KICKED INTO ACTION', 'KICKED INTO HIGH GEAR', \
                                     'KICKED INTO OVERDRIVE', 'KICKED INTO HYPERDRIVE', 'KICKED INTO LIGHTSPEED')
    """
    A list of message options that are used to log the initiation of the task.
    """

    def __init__(self, specs: dict = None, **kwargs):
        """
        Constructor for the BaseTask class.
        """
        self.specs: dict = specs if specs else {}
        self.taskname: str = kwargs.get('taskname', f'{self._yaml_header}')
        self.index: int = kwargs.get('index', None)
        #: Where this task sits in its controller's task list (0-based).  Equal to ``index`` except in
        #: a branch pipeline, whose indices are offset to continue the parent's numbering (see
        #: ``taskcollections._branch_index_offset``); the provisioned ``tasknames``/``taskspecs``
        #: lists are positional, so they must be sliced by this, never by ``index``.
        self.position: int | None = kwargs.get('position', None)
        self.provisions: dict = None
        self.subcontroller: 'Controller' = None
        self.prior: BaseTask = None

        self.basename: str = ''
        self.subtaskcount: int = 0
        #: What this task actually did, for the run record.  Empty for tasks that run no
        #: simulation.  Populated by :meth:`record_outcome` as the task finishes -- deliberately
        #: reported by the task rather than derived from its specs, because an adaptive task
        #: (``density_equilibrate``, ``membrane_equilibrate``) decides at run time how far to run
        #: and its config says nothing about what actually happened.
        self.outcome: dict = {}
        #: Outcomes of the stages this task ran through its own subcontroller, in the order they
        #: ran, each a dict with at least ``task``.  A subcontroller's tasks are not in the
        #: top-level task list, so without this they would be missing from the run record.
        self.substage_outcomes: list[dict] = []
        #: Task index this run resumed at (0 when it ran from scratch).  Set by the controller
        #: before any task executes; a task that sweeps or summarizes the run needs it, because
        #: skipped tasks register nothing in this process's pipeline.
        self.run_resumed_from: int = 0
        self.result: int = 0
        self.duration: float = 0.0
        self.extra_message: str = ''

        self.pytest_skip_after_to_terminate = self.specs.get('pytest_skip_after_to_terminate', False)

    def provision(self, packet: dict = None):
        """
        Provision the task with necessary resources.
        This method is called to set up the task with the required resources and context.
        It can be overridden by subclasses to provide additional provisioning logic.

        Parameters
        ----------
        packet : dict, optional
            A dictionary of provisions to be used for the task. If not provided, the existing provisions will be used.
        """
        if packet:
            if self.provisions is None:
                self.provisions = {}
            self.provisions.update(packet)
        
        # set some shortcuts for commonly used provisions
        self.resource_manager: ResourceManager = self.provisions.get('resource_manager', None)
        self.scripters: dict[GenericScripter] = self.provisions.get('scripters', {})
        self.controller_index: int = self.provisions.get('controller_index', 0)
        self.pipeline: PipelineContext = self.provisions.get('pipeline', None)

    def list_position(self) -> int:
        """This task's position in its controller's task list: ``position`` when the task list
        recorded it, else ``index`` (the two agree for every pipeline but a branch)."""
        position = getattr(self, 'position', None)
        return position if position is not None else self.index

    def followed_by(self, taskname: str) -> bool:
        """Whether a ``taskname`` task runs later in this task's controller."""
        names = (getattr(self, 'provisions', None) or {}).get('tasknames', [])
        return bool(names) and taskname in names[self.list_position() + 1:]

    def next_specs(self, taskname: str) -> dict | None:
        """The specs of the next ``taskname`` task after this one in its controller, or None."""
        names = (getattr(self, 'provisions', None) or {}).get('tasknames', [])
        specs = (getattr(self, 'provisions', None) or {}).get('taskspecs', [])
        if not names:
            return None
        for i in range(self.list_position() + 1, min(len(names), len(specs))):
            if names[i] == taskname:
                return specs[i]
        return None

    #: The seed a derived RNG falls back to when neither the step nor the build names one.
    #: Equal to ``namd.seed``'s schema default, so a build run without ``--seed`` is unchanged.
    _LEGACY_SEED = 27021972

    def derived_seed(self, explicit=None) -> int:
        """RNG seed for a build step that is not NAMD -- lipid placement, loop closure.

        ``explicit`` (the step's own ``seed`` key) wins when it is set.  Otherwise the step takes
        the build-wide ``namd.seed``, which is what ``--seed`` sets -- so replicas run with
        different ``--seed`` values start from different structures, not just different
        velocities.

        Until 3.29.6 these steps had fixed seeds that ``--seed`` never reached.  Every replica of
        a membrane example started from the same lipid placement: on example 17 that meant the
        same 31 threadings in the lower-leaflet calibration patch, and the same doubly threaded
        cholesterol stopping all three replicas.  Replicas that share a starting structure are
        correlated, so their spread understates the real uncertainty, and a placement defect
        repeats in every one of them instead of showing up at its real rate.  The seed is still
        fixed per replica, so any one of them reproduces exactly.
        """
        if explicit is not None:
            return int(explicit)
        ngc = (getattr(self, 'provisions', None) or {}).get('namd_global_config') or {}
        seed = ngc.get('seed')
        return int(seed) if seed is not None else self._LEGACY_SEED

    def build_stamp(self) -> str:
        """The provenance mark this task writes into the files and figures it authors.

        Version plus the build-wide NAMD seed, so an artifact that leaves its build directory can
        still say what produced it and which replica it belongs to.
        """
        # getattr, not attribute access: the standalone re-plot paths build a task without ever
        # provisioning it, and a provenance mark must never be able to break the artifact it marks
        ngc = (getattr(self, 'provisions', None) or {}).get('namd_global_config') or {}
        return provenance_stamp(ngc.get('seed'))

    @property
    def is_provisioned(self) -> bool:
        """
        Check if the task has been provisioned with necessary resources.
        
        Returns
        -------
        bool
            True if the task has been provisioned, False otherwise.
        """
        return bool(self.provisions)

    def __repr__(self) -> str:
        return f"<{self.__class__.__name__} index={self.index} controller_index={self.controller_index} taskname={self.taskname}>"

    def get_scripter(self, name: str):
        """
        Get a scripter by name from the pipeline's scripters.
        
        Parameters
        ----------
        name : str
            The name of the scripter to retrieve.

        Returns
        -------
        Scripter
            The scripter instance associated with the given name.
        """
        query_result = self.scripters.get(name, None)
        if query_result is None:
            logger.debug(f'Scripter {name} not found')
            if not self.is_provisioned:
                logger.warning(f'This task has not been provisioned.')
        return query_result

    @abstractmethod
    def do(self) -> int:
        """
        This a stub method that should be overridden by subclasses.
        It is intended to be the main method that performs the task's operations.
        Subclasses should implement this method to define the specific behavior of the task.
        This method is called when the task is executed.
        """
        return -1

    @classmethod
    def pipeline_contract(cls, specs):
        """Declare this task's pipeline input/output contract for pre-execution validation
        (see :mod:`pestifer.tasks.pipeline_contract`).  The default is a *transform*: it
        requires an existing ``state`` and provides one.  Origin tasks (which build a system)
        and tasks with special needs override this."""
        from .pipeline_contract import TaskContract
        return TaskContract()

    def execute(self) -> int:
        """
        Execute the task.
        This method calls the `do` method, which should be implemented by subclasses to perform the task's operations.
        It also logs the initiation and completion of the task.
        """
        if not self.is_provisioned:
            logger.warning(f'Task {self.taskname} is not provisioned.')
            return -1
        self.duration = 0.0
        msg = 'initiated'
        if self.extra_message:
            msg += f' ({self.extra_message})'
        self.log_message(msg)
        t1 = perf_counter()
        self.result = self.do()
        t2 = perf_counter()
        if self.result == 0:
            msg = 'completed'
        else:
            msg = 'failed'
        if self.extra_message:
            msg += f' ({self.extra_message})'
        self.duration = t2 - t1
        msg += f' in {hmsf(self.duration)}'
        self.log_message(msg)
        return self.result
        
    def get_current_artifact_data(self, key):
        """ 
        Get the current artifact data with the specified key from the context.
        This method retrieves the artifact from the context that matches the specified key.
        
        Parameters
        ----------
        key : str
            The key of the artifact to retrieve from the context.

        Returns
        -------
        Artifact
            The artifact associated with the specified key, or None if not found.
        """
        artifact: Artifact | FileArtifact = self.pipeline.get_current_artifact(key)
        if artifact:
            return artifact.data
        else:
            logger.debug(f'Artifact {key} not found')
        return None

    def get_current_artifact_path(self, key, default=None):
        """
        Get the current artifact path with the specified key from the context.
        This method retrieves the artifact from the context that matches the specified key.
        
        Parameters
        ----------
        key : str
            The key of the artifact to retrieve from the context.

        Returns
        -------
        Artifact
            The artifact associated with the specified key, or None if not found.
        """
        artifact: Artifact | FileArtifact = self.pipeline.get_current_artifact(key)
        if artifact:
            return artifact.path if hasattr(artifact,'path') else artifact.data
        else:
            logger.debug(f'Artifact {key} not found')
        return default
    
    def get_current_artifact(self, key, **kwargs):
        """
        Get the current artifact with the specified key from the context.
        This method retrieves the artifact from the context that matches the specified key.

        Parameters
        ----------
        key : str
            The key of the artifact to retrieve from the context.

        Returns
        -------
        Artifact
            The artifact associated with the specified key, or None if not found.
        """
        return self.pipeline.get_current_artifact(key, **kwargs)

    def ensure_base_molecule(self):
        """
        Return the pipeline's in-memory ``base_molecule``, building it lazily on first request.

        Tasks that begin from a ready-made fileset rather than a fresh build -- ``continuation``
        (and ``merge``) -- register only the STATE fileset (psf/pdb/coor/xsc/vel) and deliberately
        defer the potentially expensive full :class:`~pestifer.molecule.molecule.Molecule` ingest,
        since MD-family tasks never need the in-memory molecule.  A consumer that genuinely does
        (e.g. ``terminate``'s optional chain-map output) calls this: if no task has produced a
        molecule, it is parsed from the current prebuilt STATE and registered so later consumers
        reuse it.

        Returns
        -------
        Molecule or None
            The base molecule, or ``None`` if neither a registered molecule nor a prebuilt
            psf/pdb STATE is available.
        """
        bm = self.get_current_artifact_data('base_molecule')
        if bm is not None:
            return bm
        state = self.get_current_artifact('state')
        psf = getattr(state, 'psf', None) if state else None
        pdb = getattr(state, 'pdb', None) if state else None
        if not (psf and pdb):
            return None
        from ..molecule.molecule import Molecule
        xsc = getattr(state, 'xsc', None)
        source = {'prebuilt': {'psf': psf.name, 'pdb': pdb.name,
                               'xsc': xsc.name if xsc else None}}
        logger.debug(f'Lazily ingesting base_molecule from prebuilt state {source["prebuilt"]}')
        bm = Molecule(source=source).activate_biological_assembly(0)
        self.register(bm, key='base_molecule')
        return bm

    def get_my_artifactfile_collection(self) -> FileArtifactList:
        """
        Get a collection of artifact files produced by the current task.
        This method retrieves all artifact files that have been registered in the context
        and are associated with the current task.

        Returns
        -------
        list
            A list of artifact files associated with the current task.
        """
        logger.debug(f'Getting artifact file collection for task {repr(self)}')
        all_my_artifact_files = FileArtifactList(self.pipeline.get_all_file_artifacts(produced_by=self))
        logger.debug(f'Found {len(list(all_my_artifact_files))} artifacts for task {repr(self)}.')
        return all_my_artifact_files

    def register(self, data: object, key: str, artifact_type = DataArtifact, **kwargs):
        """
        Register data as an artifact in the pipeline context.

        Parameters
        ----------
        data : object
            The data to be registered as an artifact.
        key : str
            The key under which the artifact will be registered.
        **kwargs : dict
            Additional keyword arguments that may include metadata or other information
        """
        return self.pipeline.register(data, key, self, artifact_type=artifact_type, **kwargs)

    def override_taskname(self, taskname):
        """
        Override the task name with a new name.  Certain situations may require a Controller to override the task name.
        This method is used to change the task name after the task has been created.

        Parameters
        ----------
        taskname : str
            The new task name to set.
        """
        self.taskname = taskname

    def __str__(self):
        return repr(self)

    def log_message(self, message, **kwargs):
        """ 
        Logs a message with the task's index and name.

        Parameters
        ----------
        message : str
            The message to log.
        **kwargs : dict
            Additional keyword arguments that can be used to add extra information to the log message.
            These are typically used to provide additional context or details about the task's execution.
        """
        if self.index is None:
            logger.info(f'Task is unindexed: {message}')
            return
        extra = ''
        for k, v in kwargs.items():
            if v:
                extra += f' ({k}: {v})'
        mtoks = [x.strip() for x in [x.upper() for x in message.split()]]
        if not any([x in self._init_msg_options for x in mtoks]):
            extra += f' (result: {self.result})'
        logger.info(f'Controller {self.controller_index:02d} Task {self.index:02d} \'{self.taskname}\' {message} {extra}')


    def record_outcome(self, **facts):
        """Record what this task actually did, for ``run-record.json``.

        Values that are ``None`` are dropped, so a caller can pass optional facts unconditionally.
        """
        self.outcome.update({k: v for k, v in facts.items() if v is not None})

    def record_substage_outcomes(self, tasks):
        """Keep the outcomes of ``tasks`` -- stages this task just ran through its subcontroller --
        for the run record.  Call it right after ``do_tasks``: a subcontroller's task list is
        replaced each time it is reconfigured, so the stages are gone by the time the build ends.
        """
        for task in tasks or []:
            outcome = getattr(task, 'outcome', None)
            if outcome:
                self.substage_outcomes.append({'task': task.taskname, **outcome})

    def next_basename(self, extra_label: str = ''):
        """
        Generates a new basename for the task based on the controller index, task index, subtask count, and task name.
        If the ``specs`` dictionary contains a 'basename' key, it overrides the default basename.
        The basename is constructed in the format: ``(controller_index)-(task_index)-(subtask_count)_(taskname)[-(label)]``.
        If ``extra_label`` is provided, it is used as the label.  For example, next_basename('mylabel') would result in a basename like ``01-02-03_taskname-mylabel``.
        """

        label = ''
        if extra_label:
            label = f'-{extra_label}'
        # The subtask counter is 3-wide: a chunked equilibration (membrane_equilibrate) can run
        # well past 100 chunks, and a 2-wide field would render chunk 100 as `100`, which sorts
        # lexically *before* `99` -- corrupting the glob/restart ordering that keys off these names.
        default_basename = f'{self.controller_index:02d}-{self.index:02d}-{self.subtaskcount:03d}_{self.taskname}{label}'
        overwrite_basename = self.specs.get('basename', None)  # user put a basename in the task specs in the YAML input
        basename = overwrite_basename if overwrite_basename else default_basename
        self.basename = basename
        self.subtaskcount += 1

    def import_artifacts(self, pipeline: PipelineContext):
        """
        Imports artifacts from the pipeline context into the task.
        """
        self.pipeline.import_artifacts(pipeline)

    def track_stereochemistry(self, baseline: bool = False, final: bool = False):
        """Report protein stereochemistry defects at the stage that introduced them.

        ``baseline`` (psfgen) records what the structure carries as psfgen built it, before
        declash and loop closure: inherited from the source or placed by psfgen's build, and
        reported at INFO, since a crystal structure can
        hold a genuine non-proline cis bond.  Every later call reports only what is new since the
        record, at WARNING, naming this task -- that is the information nobody had when D-Trp666
        and D-Lys683 turned up in an outside group's Env systems, built here.  ``final``
        (terminate) summarizes the finished structure.  Without a baseline (no psfgen in this
        controller) only the final call looks, so a membrane patch's many MD stages cost nothing.

        A knotted backbone (:mod:`~pestifer.psfutil.knots`) is tracked the same way, but always
        warned about, at the baseline and in the final summary too: proteins are almost never
        natively knotted, the baseline already holds the loops psfgen placed, and a knot is the
        one modeling error no later stage can undo.

        Never raises: this is a report, and it must not become a way to lose a build.
        """
        from ..psfutil.stereo import StereoChecker
        who = getattr(self, 'taskname', type(self).__name__)
        # the stage's own name (00-04-000_md-minimize), so a build with five md tasks says which
        stage = getattr(self, 'basename', None) or who
        if stage != who:
            who = f'{who} ({stage})'
        try:
            record = self.get_current_artifact_data('stereo_record')
            if record is None and not (baseline or final):
                return
            state = self.get_current_artifact('state')
            if state is None or state.psf is None or state.pdb is None:
                return
            psf = str(state.psf.path)
            cache = getattr(self.pipeline, '_stereo_checker', None)
            if cache is None or cache[0] != psf:
                cache = (psf, StereoChecker(psf))
                self.pipeline._stereo_checker = cache
            if not (cache[1].centers or cache[1].peptides):
                # no protein in this system (a membrane patch in a sub-controller): nothing to
                # say, and it must not read as every recorded defect having gone away
                return
            xyz = cache[1].load_coords(str(state.pdb.path))
            found = {d.key: d for d in cache[1].check_coords(xyz)}
            found.update({k.key: k for k in cache[1].knots(xyz)})
        except Exception as e:
            # the final summary is the line a reader looks for; its absence must not be what a
            # skipped check and a clean structure have in common
            (logger.info if final else logger.debug)(
                f'{who}: stereochemistry check skipped ({type(e).__name__}: {e})')
            return
        if baseline or record is None:
            record = {k: 'psfgen' if baseline else None for k in found}
            if found:
                origin = ('present as psfgen built the structure, before loop closure and '
                          'declash (from the source, or placed by the build)' if baseline
                          else 'present in the final structure')
                logger.info(f'{who}: {len(found)} protein stereochemistry or knot defect(s) {origin}:')
                for d in found.values():
                    (logger.warning if d.kind == 'knot' else logger.info)(f'  {d.describe()}')
            elif final:
                # a build assembled by continuation/merge has no psfgen baseline; said out loud,
                # since otherwise a clean structure and an unchecked one both print nothing
                logger.info(f'{who}: the final structure carries no protein stereochemistry or '
                            f'knot defect (no psfgen stage in this build to compare against)')
            self.register(record, key='stereo_record')
            return
        # an inherited defect (psfgen's baseline) that went away and came back -- a bond whose
        # deposited omega sits near the cutoff, wobbling across it in MD (4ZMJ G Thr139, -24.5 deg)
        # -- is not this stage's doing, and must not be blamed on it
        back = [d for k, d in found.items() if record.get(k) == 'psfgen gone']
        for d in back:
            logger.info(f'{who}: {d.segname}:{d.resid} again carries the {d.kind} defect it '
                        f'inherited (present as psfgen built it)')
            record[d.key] = 'psfgen'
        new = [d for k, d in found.items() if k not in record or record[k] is None]
        if new:
            logger.warning(f'{who}: introduced {len(new)} protein stereochemistry or knot defect(s) that '
                           f'no build step asked for:')
            for d in new:
                logger.warning(f'  {d.describe()}')
                record[d.key] = stage
        for k, stage in list(record.items()):
            if k not in found and stage not in (None, 'psfgen gone'):
                logger.info(f'{who}: {k[1]}:{k[2]} no longer carries the {k[0]} defect '
                            f'first seen at {stage}')
                record[k] = 'psfgen gone' if stage == 'psfgen' else None
        self.register(record, key='stereo_record')
        if final:
            introduced = {k: s for k, s in record.items() if s not in (None, 'psfgen', 'psfgen gone')}
            if introduced:
                logger.warning(f'{who}: the final structure carries {len(introduced)} protein '
                               f'stereochemistry or knot defect(s) introduced during the build:')
                for k, s in introduced.items():
                    logger.warning(f'  {found[k].describe()} (first seen at {s})')
            else:
                logger.info(f'{who}: no protein stereochemistry or knot defect was introduced during the '
                            f'build ({sum(1 for s in record.values() if s == "psfgen")} carried '
                            f'from psfgen)')
            for k, d in found.items():
                if d.kind == 'knot' and k not in introduced:
                    logger.warning(f'{who}: the final structure is still knotted as psfgen built it, '
                                   f'loops included: {d.describe()}; unless this protein is natively '
                                   f'knotted, one of its modeled loops is threaded')

    def write_rotation_report(self, entries, kind='loop closure'):
        """
        Write a provenance record of the internal backbone-bond rotations that carried each
        model-built loop/tail from its raw ``guesscoord`` conformation to the handoff
        conformation, and log a one-line summary per item.

        ``entries`` is ``[(tag, segname, rows), ...]`` where ``rows`` is a
        :func:`~pestifer.psfutil.loop_ccd.loop_rotation_report`. The written file
        (``<basename>-rotations.dat``, ``crotations``-style) doubles as a deterministic replay
        recipe -- applying the listed PHI/PSI rotations N->C to the guesscoord loop reproduces the
        handoff conformation -- i.e. the automated equivalent of the hand-coded ``crotations`` once
        used to pre-position loops for steered ligation. No-op if nothing was rotated.
        """
        from ..psfutil.loop_ccd import format_rotation_lines
        entries = [(tag, seg, rows) for (tag, seg, rows) in entries if rows]
        if not entries:
            return
        fn = f'{self.basename}-rotations.dat'
        with open(fn, 'w') as f:
            f.write(f'# internal backbone bond rotations: guesscoord -> handoff ({kind})\n')
            f.write('# Applying these PHI/PSI rotations N->C to the guesscoord loop reproduces the\n')
            f.write('# handoff conformation -- the automated equivalent of hand-coded crotations.\n')
            for tag, segname, rows in entries:
                f.write(f'# {tag}\n')
                for line in format_rotation_lines(segname, rows):
                    f.write(line + '\n')
                maxphi = max((abs(r['dphi']) for r in rows if r['dphi'] is not None), default=0.0)
                maxpsi = max((abs(r['dpsi']) for r in rows if r['dpsi'] is not None), default=0.0)
                logger.info(f'{kind}: {tag} -- {len(rows)} residue(s) rotated '
                            f'(max |Dphi|={maxphi:.0f}, max |Dpsi|={maxpsi:.0f} deg); sequence in {fn}')
        self.register(f'{self.basename}-rotations', key='rotation_report', artifact_type=DataFileArtifact)

class VMDTask(BaseTask, ABC):
    """
    A base class for tasks that require VMD scripting.
    This class extends the BaseTask class and provides additional functionality for tasks that involve VMD scripting.
    It includes methods for converting coordinate files to PDB files, converting PDB files to coordinate files, and creating constraint PDB files. The VMDTask class is intended to be subclassed.
    """

    def coor_to_pdb(self, coorfilename: str, psffilename: str, reference_pdb: str = None,
                    out: str = None) -> str:
        """
        Converts a namdbin coordinate file to a PDB file using catdcd, written to ``out``
        (default ``{basename}.pdb``); returns the name written.  A caller converting more than one
        file under the same basename must pass a distinct ``out`` for each.

        A PSF carries no chain column, so catdcd re-derives every atom's chainID from its
        segid (leading character) on each regeneration -- collapsing any chain assignment
        that differs from the segid, e.g. merged copies given distinct chains. When
        ``reference_pdb`` is supplied (typically the pre-regeneration state PDB), the
        chainID column of the output is restored from it, matched by (segid, resid), so
        arbitrary chain IDs survive the PSF->PDB round trip.
        """
        if not Path(coorfilename).exists():
            raise PestiferBuildError(f'Coordinate file {coorfilename} not found')
        out = out or f'{self.basename}.pdb'
        c = Command(f'catdcd -o {out} -otype pdb -s {psffilename} -stype psf -namdbin {coorfilename}')
        c.run()
        with open(out, 'r') as f:
            pdb_lines = f.readlines()
        with open(out, 'w') as f:
            for line in pdb_lines:
                if not line.startswith('REMARK') and not line.startswith('CRYST'):
                    f.write(line)
        # catdcd writes an atom name of five or more characters in full (CHARMM's LPS and
        # glycolipid streams carry ~50 such residues, e.g. UNDPP's H10A1), pushing every later
        # column on that line right; a fixed-column reader then takes the wrong text as x/y/z.
        # Same failure psfgen's six-character resnames had -- same remedy.  Coordinates only:
        # the name/resname/resid columns of such a line stay shifted.
        standardize_pdb_columns(out)
        if reference_pdb and Path(reference_pdb).exists():
            restore_chain_ids_from_reference(out, reference_pdb)
        return out

    def pdb_to_coor(self, pdbfilename: str) -> str:
        """
        Converts a PDB file to a namdbin coordinate file using catdcd.
        """
        c = Command(f'catdcd -o {self.basename}.coor -otype namdbin -stype psf -pdb {pdbfilename}')
        c.run()
        return f'{self.basename}.coor'

    def make_ssrestraints_file(self, specs: dict, statekey: str = 'extrabonds') -> str:
        """
        Run the VMD ``ssrestraints`` plugin against the current state's PSF/PDB
        and produce a NAMD ``extraBonds`` file. Registers the resulting file
        (and the Tcl driver script + VMD log) as artifacts.

        Parameters
        ----------
        specs : dict
            The ``ssrestraints`` sub-dict from the md task spec; see the
            schema entry for the full set of keys.
        statekey : str, optional
            Artifact key under which the generated extraBonds file is
            registered. Default is ``extrabonds``.

        Returns
        -------
        str
            Filename of the generated extraBonds file (``<basename>.extrabonds``).
        """
        vm: VMDScripter = self.get_scripter('vmd')
        state: StateArtifacts = self.get_current_artifact('state')
        psf: Path = state.psf
        pdb: Path = state.pdb
        eb_file = f'{self.basename}.extrabonds'

        args = [
            f'-psf {psf.name}',
            f'-pdb {pdb.name}',
            f'-o {eb_file}',
            f'-sel "{specs.get("sel", "helix or extended_beta or nucleic")}"',
            f'-k_prot {specs.get("k_prot", 200)}',
            f'-k_na_dih {specs.get("k_na_dih", 200)}',
            f'-k_na_bond {specs.get("k_na_bond", 200)}',
            f'-na {specs.get("na", 3)}',
        ]
        if specs.get('ideal', False):
            args.append('-ideal')
        if specs.get('hbonds', False):
            args.extend([
                '-hbonds',
                f'-hbdonorsel "{specs.get("hbdonorsel", "name N and backbone and (helix or extended_beta)")}"',
                f'-hbaccsel "{specs.get("hbaccsel", "name O and backbone and (helix or extended_beta)")}"',
                f'-hbbondk {specs.get("hbbondk", 20.0)}',
                f'-hbanglek {specs.get("hbanglek", 20.0)}',
                f'-hbdcut {specs.get("hbdcut", 3.5)}',
                f'-hbacut {specs.get("hbacut", 35.0)}',
            ])

        # Bypass VMDScripter's packages= mechanism: the ssrestraints plugin
        # provides 'ssrestraints' as a global proc, but its namespace is
        # ::SSRestraints:: (mixed case), so the auto-generated
        # `namespace import ssrestraints::*` would fail.
        vm.newscript(f'{self.basename}-make-ssrestraints')
        vm.addline('package require ssrestraints')
        vm.addline(f'ssrestraints {" ".join(args)}')
        vm.writescript()
        self.register(f'{self.basename}-make-ssrestraints', key='tcl', artifact_type=TclScriptArtifact)
        vm.runscript()
        self.register(f'{self.basename}-make-ssrestraints', key='log', artifact_type=VMDLogFileArtifact)

        if not Path(eb_file).exists():
            raise PestiferBuildError(f'ssrestraints failed to produce {eb_file}')
        self.register(self.basename, key=statekey, artifact_type=NAMDExtraBondsFileArtifact)
        return eb_file

    def make_stereo_restraints_file(self, state, k: float, prior: str | None = None,
                                    why: str = '') -> str | None:
        """
        Write a NAMD ``extraBonds`` file holding every currently L alpha carbon L and every trans
        peptide bond trans (:meth:`~pestifer.psfutil.stereo.StereoChecker.restraint_terms`), appended
        to ``prior`` (an ``ssrestraints`` file for the same stage) when there is one, since NAMD takes
        a single ``extraBondsFile``.  Returns its name, or None when the system has no protein.

        The terms are kept on the task (``_stereo_terms``, with the checker) so that
        :meth:`report_stereo_strain` can say afterwards which of them the stage pushed against.
        ``why`` is appended to the log line: a default-on hold says why it is on and how to turn it off.
        """
        from ..psfutil.stereo import StereoChecker
        checker = StereoChecker(state.psf.name)
        terms = checker.restraint_terms(checker.load_coords(state.pdb.name))
        if not terms:
            logger.info(f'{self.taskname}: stereo_restraints enabled, but there is no protein to hold')
            return None
        stem = f'{self.basename}-stereo'
        with open(f'{stem}.extrabonds', 'w') as f:
            if prior:
                f.write(Path(prior).read_text().rstrip('\n') + '\n')
            f.write('\n'.join(f'dihedral {" ".join(str(i) for i in rows)} {k} {ref}'
                              for rows, ref, *_ in terms) + '\n')
        ncenters = sum(1 for t in terms if t[2] == 'D-CA')
        logger.info(f'{self.taskname} ({self.basename}): holding {ncenters} L alpha carbons and '
                    f'{len(terms) - ncenters} trans peptide bonds (k {k:g}) in {stem}.extrabonds'
                    + (f' -- {why}' if why else ''))
        self.register(stem, key='stereo_extrabonds', artifact_type=NAMDExtraBondsFileArtifact)
        self._stereo_terms = (checker, terms)
        return f'{stem}.extrabonds'

    def _double_bond_checker(self, state):
        """The :class:`~pestifer.psfutil.isomers.DoubleBondChecker` for ``state``'s PSF, cached on
        the pipeline (a membrane patch runs many md stages on one topology), with its CHARMM
        reference read from whatever residues the force-field content already has provisioned."""
        from ..psfutil.isomers import DoubleBondChecker, isomer_reference
        psf = str(state.psf.path)
        cache = getattr(self.pipeline, '_double_bond_checker', None)
        if cache is None or cache[0] != psf:
            cc = getattr(self.resource_manager, 'charmmff_content', None)
            cache = (psf, DoubleBondChecker(psf, reference=lambda rn: isomer_reference(cc, rn)))
            self.pipeline._double_bond_checker = cache
        return cache[1]

    def make_double_bond_restraints_file(self, state, k: float, prior: str | None = None,
                                         why: str = '') -> str | None:
        """
        Write a NAMD ``extraBonds`` file holding every non-ring C=C at its CHARMM isomer
        (:meth:`~pestifer.psfutil.isomers.DoubleBondChecker.restraint_terms`), appended to ``prior``
        when this stage already has one (NAMD takes a single ``extraBondsFile``).  Returns its name,
        or None when the system has no double bond to hold.  The terms are kept on the task for
        :meth:`check_double_bonds`.
        """
        checker = self._double_bond_checker(state)
        terms = checker.restraint_terms(checker.load_coords(state.pdb.name))
        if not terms:
            return None
        stem = f'{self.basename}-isomers'
        with open(f'{stem}.extrabonds', 'w') as f:
            if prior:
                f.write(Path(prior).read_text().rstrip('\n') + '\n')
            f.write('\n'.join(f'dihedral {" ".join(str(i) for i in rows)} {k} {held}'
                              for rows, held, *_ in terms) + '\n')
        logger.info(f'{self.taskname} ({self.basename}): holding {len(terms)} C=C double bonds at their '
                    f'isomers (k {k:g}) in {stem}.extrabonds' + (f' -- {why}' if why else ''))
        self.register(stem, key='isomer_extrabonds', artifact_type=NAMDExtraBondsFileArtifact)
        self._double_bond_terms = (checker, terms)
        return f'{stem}.extrabonds'

    def check_double_bonds(self, stop: bool = True):
        """After an md stage: every C=C whose isomer is not CHARMM's stops the build (``stop``) or is
        warned about.  A held stage also says how hard it had to hold.  A check that cannot run does
        not stop anything -- a missing state is not a wrong isomer -- but says so at WARNING when
        there was a state it could not read, and at INFO when there was none."""
        who = f'{self.taskname} ({self.basename})'
        state = None
        try:
            state = self.get_current_artifact('state')
            checker = self._double_bond_checker(state)
            if not checker.terms:
                return
            xyz = checker.load_coords(state.pdb.name)
            wrong = checker.check_coords(xyz)
        except Exception as e:
            # no state: nothing to check, INFO.  A state that could not be read is a check that
            # silently did not run on a real structure -- say so where it will be seen.
            log = logger.warning if state is not None else logger.info
            log(f'{who}: double-bond isomer check skipped ({type(e).__name__}: {e})')
            return
        held = getattr(self, '_double_bond_terms', None)
        if held:
            dev = np.abs(held[0].term_strain(xyz, held[1]))
            strained = int(np.sum(dev > self.STEREO_STRAIN_REPORT))
            (logger.warning if strained else logger.info)(
                f'{who}: {strained} of {len(held[1])} held C=C bonds ended more than '
                f'{self.STEREO_STRAIN_REPORT:.0f} deg from their held isomer (largest {dev.max():.0f} deg)'
                + ('; the placement around them is crowded' if strained else ''))
        unref = len(checker.terms) - checker.nreferenced
        if not wrong:
            logger.info(f'{who}: all {checker.nreferenced} C=C double bonds with a CHARMM reference have '
                        f'their CHARMM isomer' + (f' ({unref} more have no reference and were not '
                                                   f'checked)' if unref else ''))
            return
        lines = [f'  {d.describe()}' for d in wrong[:20]]
        if len(wrong) > 20:
            lines.append(f'  ... and {len(wrong) - 20} more')
        msg = (f'{who}: {len(wrong)} of {checker.nreferenced} C=C double bonds are not the isomer CHARMM '
               f'defines; trans is a minimum of X CEL1 CEL1 X too, so no later MD restores them:\n'
               + '\n'.join(lines))
        if stop:
            raise PestiferBuildError(msg + '\n(double_bonds: {check: warn} on this md task reports '
                                           'instead of stopping)')
        logger.warning(msg)

    #: a held term ending further than this from its held angle (deg) is reported by name
    STEREO_STRAIN_REPORT = 30.0

    def report_stereo_strain(self):
        """After a stage that held stereochemistry, say where it had to.

        A held improper or omega that ended far from its held value is a residue the stage pushed
        toward a D center or a cis bond -- one the restraints stopped.  It is L and trans now, but the
        structure around it is strained, and the cause is usually upstream: in example 9 it was a
        modeled loop placed through resolved protein.  Named at WARNING, worst first; when nothing
        strained, one INFO line with the largest deviation, so the hold is visibly not idle.
        Never raises.
        """
        held = getattr(self, '_stereo_terms', None)
        if not held:
            return
        checker, terms = held
        try:
            state = self.get_current_artifact('state')
            dev = checker.term_strain(checker.load_coords(state.pdb.name), terms)
        except Exception as e:
            logger.debug(f'{self.taskname}: stereo strain report skipped ({type(e).__name__}: {e})')
            return
        who = f'{self.taskname} ({self.basename})'
        order = sorted(range(len(terms)), key=lambda i: -abs(dev[i]))
        strained = [i for i in order if abs(dev[i]) > self.STEREO_STRAIN_REPORT]
        if not strained:
            logger.info(f'{who}: every held alpha carbon and peptide bond ended within '
                        f'{abs(dev[order[0]]):.0f} deg of its held value')
            return
        logger.warning(f'{who}: {len(strained)} of {len(terms)} held alpha carbons and peptide bonds '
                       f'were pushed more than {self.STEREO_STRAIN_REPORT:.0f} deg from where they '
                       f'were held -- toward a D residue or a cis bond, which the restraints stopped:')
        for i in strained[:10]:
            rows, ref, kind, seg, resid, resname = terms[i]
            what = 'alpha carbon (N-C-CB-CA improper' if kind == 'D-CA' else 'peptide bond (omega'
            logger.warning(f'  {seg}:{resname}{resid} {what} {ref + dev[i]:.0f} deg, held at {ref:.0f})')
        if len(strained) > 10:
            logger.warning(f'  ... and {len(strained) - 10} more')
        logger.warning(f'{who}: these are L and trans now, but strained; the cause is usually '
                       f'upstream -- a modeled loop placed through resolved protein, or a crowded '
                       f'placement -- and the structure around them deserves a look.')

    def make_constraint_pdb(self, specs: dict, statekey: str = 'consref'):
        """
        Creates a PDB file with constraints based on the specifications provided.
        This method generates a VMD script that selects atoms based on the specifications and writes a PDB file with the specified constraints.
        The resulting PDB file is named based on the task's basename and the state key.
        This allows the task to keep track of the constraints PDB file in its state.
        The method uses the VMD script writer to create and run the script that generates the constraints PDB file.
        The script selects all atoms, sets their occupancy to 0.0, selects the constrained atoms based on the specifications, and sets their occupancy to the specified force constant.
        Finally, it writes the PDB file with the specified name.
        If the 'consref' key is not provided in the specifications, it defaults to ``f'{self.basename}-constraints.pdb'``.
        The resulting PDB file is then stored in the task's state variables under the specified statekey.
        If the specified atoms are not found in the PDB, an error will be raised.

        Parameters
        ----------
        specs : dict
            A dictionary containing the specifications for the constraints. It should include:

                - ``k``: The force constant for the constraints (default is taken from the config).
                - ``atoms``: A string defining the atoms to be constrained (default is ``all``).
                - ``consref``: The name of the output PDB file for constraints (default is ``f'{self.basename}-constraints.pdb'``).

        statekey : str, optional
            The key under which the resulting PDB file will be stored in the state variables. Default is ``consref``.
        """
        vm: VMDScripter = self.get_scripter('vmd')
        state: StateArtifacts = self.get_current_artifact('state')
        pdb: Path = state.pdb
        force_constant = specs.get('k', self.namd_global_config['harmonic']['spring_constant'])
        constrained_atoms_def = specs.get('atoms', 'all')
        logger.debug(f'constraint spec: {constrained_atoms_def}')
        c_pdb = specs.get('consref', '')
        if not c_pdb:
            c_pdb = f'{self.basename}-constraints.pdb'
        vm.newscript(f'{self.basename}-make-constraint-pdb')
        vm.addline(f'mol new {pdb.name}')
        vm.addline(f'set a [atomselect top all]')
        vm.addline(f'$a set occupancy 0.0')
        vm.addline(f'set c [atomselect top {tcl_quote(constrained_atoms_def)}]')
        vm.addline(f'$c set occupancy {force_constant}')
        vm.addline(f'$a writepdb {c_pdb}')
        vm.writescript()
        self.register(f'{self.basename}-make-constraint-pdb', key='tcl', artifact_type=TclScriptArtifact)
        vm.runscript()
        self.register(f'{self.basename}-make-constraint-pdb', key='log', artifact_type=VMDLogFileArtifact)
        self.register(c_pdb, key=statekey, artifact_type=PDBFileArtifact)

