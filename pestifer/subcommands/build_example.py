# Author: Cameron F. Abrams <cfa22@drexel.edu>
"""
The build-example subcommand.  Runs the system preparation for a specific example by its ID.
"""
import copy
import logging
import time

from dataclasses import dataclass, field

from argparse import Namespace

from .build import RunSubcommand
from .fetch_example import FetchExampleSubcommand

from ..core.resourcemanager import ResourceManager
from ..util.util import hmsf, remove_argument

logger = logging.getLogger(__name__)

@dataclass
class RunExampleSubcommand(RunSubcommand):
    name: str = 'build-example'
    group: str = 'Build a system'
    aliases: list = field(default_factory=lambda: ['run-example'])
    short_help: str = "build a specific example system"
    long_help: str = ("Run the system preparation for a specific example, named either by its id "
                      "(24) or by its shortname (subtilisin-acetone); 'pestifer show-resources "
                      "examples' to see the list.")
    func_returns_type: type = RunSubcommand.func_returns_type

    def add_subparser(self, subparsers):
        super().add_subparser(subparsers)
        remove_argument(self.parser, 'config')  # Remove the config argument since we will fetch it
        self.parser.add_argument('example_id', type=str, metavar='EXAMPLE',
                                 help='the example to run, by id (24) or shortname '
                                      '(subtilisin-acetone)')
        return self.parser

    @staticmethod
    def _log_total(example, begin_time, n_aux, main_ran=True):
        """One elapsed time for the whole example.  Each sub-build logs its own
        ``pestifer ends. Elapsed time`` line, covering that config only; with helpers there are
        several, and the last of them -- the one a reader or a parser naturally takes -- times
        only the main config.  Worded to match neither ``pestifer ends`` nor ``Elapsed time``, so a
        parser summing the per-build lines does not also count this one."""
        if n_aux:
            what = f'{n_aux} auxiliary + main' if main_ran else f'{n_aux} auxiliary, main not run'
            logger.info(f'build-example {example.example_id} ({example.shortname}) ends. '
                        f'Total elapsed time {hmsf(time.time() - begin_time)} over '
                        f'{n_aux + int(main_ran)} builds ({what}); the per-build lines above each '
                        f'time one build only.')

    @staticmethod
    def func(args: Namespace, **kwargs):
        begin_time = time.time()
        config = FetchExampleSubcommand.func(args, **kwargs)
        # Multi-step examples ship helper configs under inputs/aux/; checkout_example
        # flattens them into the CWD alongside the main script.  Run them first, in
        # sorted order (which is their dependency order, e.g. helper-01-base ->
        # helper-02-fabdonor -> helper-03-position-fab{1,2,3}), so their outputs
        # (base.psf, fab_p*.psf, ...) exist before the main script consumes them.
        em = ResourceManager().example_manager
        example = em.examples.resolve(args.example_id)
        aux_dir = em.auxpath(example)
        aux_scripts = sorted(p.name for p in aux_dir.glob('*.yaml')) if aux_dir.is_dir() else []
        for n, aux in enumerate(aux_scripts, start=1):
            logger.info(f'Example {example.example_id} ({example.shortname}): running auxiliary helper script {aux}')
            aux_args = copy.copy(args)
            aux_args.config = aux
            # Each helper is a separate build in the SAME directory.  Without a distinct
            # controller index every one of them names its artifacts `00-...`, and the last
            # writer of `00-NN-000_<task>_minimal.prm` wins -- a system with more atom types
            # then reads a narrower file and NAMD fails on a missing vdW parameter.
            aux_args.controller_index = n
            aux_controller = RunSubcommand.func(aux_args, **kwargs)
            # A helper builds an input the main script consumes, so carrying on after one fails
            # only produces a second, more confusing failure -- or worse, a build resting on a
            # stale artifact from a previous run.
            aux_rc = getattr(aux_controller, 'exit_code', 0)
            if aux_rc:
                logger.error(f'Example {example.example_id} ({example.shortname}): auxiliary script {aux} failed; '
                             f'not running the main script')
                RunExampleSubcommand._log_total(example, begin_time, n, main_ran=False)
                return aux_rc
        args.config = config
        controller = RunSubcommand.func(args, **kwargs)
        RunExampleSubcommand._log_total(example, begin_time, len(aux_scripts))
        return controller
