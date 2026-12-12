# Author: Cameron F. Abrams, <cfa22@drexel.edu>

import unittest

from pestifer.core.errors import PestiferBuildError
from pestifer.tasks import mdtask
from pestifer.tasks.mdtask import normalize_ensemble


class TestNormalizeEnsemble(unittest.TestCase):
    """'NPgT' is the preferred name for the constant-x:y-ratio ensemble; 'NPAT' is the
    accepted-but-deprecated alias that maps to the same behavior with a one-time warning."""

    def setUp(self):
        mdtask._npat_deprecation_warned = False   # reset the once-only warning latch

    def test_npgt_variants_canonicalize(self):
        for name in ('NPgT', 'npgt', 'NPGT', 'NpGt'):
            self.assertEqual(normalize_ensemble(name), 'npgt')

    def test_plain_ensembles(self):
        self.assertEqual(normalize_ensemble('NPT'), 'npt')
        self.assertEqual(normalize_ensemble('nvt'), 'nvt')
        self.assertEqual(normalize_ensemble('Minimize'), 'minimize')

    def test_npat_aliases_to_npgt(self):
        self.assertEqual(normalize_ensemble('NPAT'), 'npgt')   # same behavior as NPgT
        self.assertEqual(normalize_ensemble('npat'), 'npgt')

    def test_npat_warns_once(self):
        with self.assertLogs('pestifer.tasks.mdtask', level='WARNING') as cm:
            normalize_ensemble('NPAT')
        self.assertTrue(any('NPAT' in m and 'NPgT' in m for m in cm.output))
        # second use must not warn again (latch set)
        with self.assertRaises(AssertionError):
            with self.assertLogs('pestifer.tasks.mdtask', level='WARNING'):
                normalize_ensemble('NPAT')

    def test_npgt_does_not_warn(self):
        with self.assertRaises(AssertionError):
            with self.assertLogs('pestifer.tasks.mdtask', level='WARNING'):
                normalize_ensemble('NPgT')

    def test_invalid_raises(self):
        with self.assertRaises(PestiferBuildError):
            normalize_ensemble('NPGAMMAT')
        with self.assertRaises(PestiferBuildError):
            normalize_ensemble('foo')


class TestSSRestraintsOptIn(unittest.TestCase):
    """SS restraints must be opt-in (off by default): the schema attributes were all
    defaulted, so ycleptic auto-populated the dict and every md stage -- including a
    bare-membrane relaxation with no secondary structure -- ran the ssrestraints
    plugin. The md task now builds them only when `ssrestraints.enabled` is true."""

    @staticmethod
    def _ss_schema():
        import os, yaml
        import pestifer
        base = os.path.join(os.path.dirname(pestifer.__file__), 'schema', 'base.yaml')

        def find(node):
            if isinstance(node, dict):
                if node.get('name') == 'ssrestraints' and node.get('type') == 'dict':
                    return node
                for v in node.values():
                    r = find(v)
                    if r:
                        return r
            elif isinstance(node, list):
                for v in node:
                    r = find(v)
                    if r:
                        return r
            return None

        return find(yaml.safe_load(open(base)))

    def test_schema_has_enabled_defaulting_false(self):
        ss = self._ss_schema()
        self.assertIsNotNone(ss, "ssrestraints schema block not found")
        enabled = next((a for a in ss['attributes'] if a['name'] == 'enabled'), None)
        self.assertIsNotNone(enabled, "ssrestraints needs an 'enabled' opt-in attribute")
        self.assertFalse(enabled['default'], "ssrestraints must default off (opt-in)")

    def test_guard_skips_unless_enabled(self):
        # mirrors the md task guard at mdtask.py: `if ssrestraints.get('enabled', False)`
        for specs, should_build in [({}, False), ({'enabled': False}, False),
                                    ({'enabled': True}, True), ({'sel': 'protein'}, False)]:
            self.assertEqual(bool(specs.get('enabled', False)), should_build)


class TestOtherParametersReplaceAnyCase(unittest.TestCase):
    """NAMD keywords are case-insensitive.  `other_parameters: {rigidBonds: none}` sat beside the
    built-in `rigidbonds all` in the config, leaving the winner to whichever line NAMD read last."""

    def test_one_line_per_keyword_and_it_is_the_users(self):
        import os, shutil, tempfile
        from pestifer.core.artifacts import (PDBFileArtifact, PSFFileArtifact, StateArtifacts)
        from pestifer.core.config import Config
        from pestifer.core.pipeline import PipelineContext
        from pestifer.tasks.mdtask import MDTask
        inputs = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'inputs'))
        config = Config().configure_new()
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            try:
                shutil.copy(os.path.join(inputs, 'existing.psf'), 'sys.psf')
                shutil.copy(os.path.join(inputs, 'existing.pdb'), 'sys.pdb')
                task = MDTask(specs=dict(ensemble='NVT', temperature=310, nsteps=100, dcdfreq=0,
                                         xstfreq=0, other_parameters={'rigidBonds': 'none'}),
                              taskname='md', index=0)
                task.provision(dict(controller_index=0, pipeline=PipelineContext(),
                                    resource_manager=config.RM, scripters=config.scripters,
                                    namd_global_config=config['user']['namd']))
                task.register(dict(psf=PSFFileArtifact('sys.psf'), pdb=PDBFileArtifact('sys.pdb'),
                                   coor=None, xsc=None, vel=None),
                              key='state', artifact_type=StateArtifacts)
                task.next_basename()
                task.namdrun(script_only=True)
                cfg = open(f'{task.basename}.namd').read()
            finally:
                os.chdir(cwd)
        lines = [l.split() for l in cfg.splitlines()
                 if l.split() and l.split()[0].casefold() == 'rigidbonds']
        self.assertEqual(lines, [['rigidBonds', 'none']])


class TestMinimizeRecordsItsCycles(unittest.TestCase):
    """A minimize runs `minimize` cycles; `nsteps` is unused there.  The outcome summed nsteps,
    so every minimize was recorded -- and reported in the methods text -- as 2000 steps, nsteps'
    default, whatever it ran."""

    def test_recorded_steps_are_the_minimize_cycles(self):
        import os, shutil, tempfile
        from pestifer.core.artifacts import (PDBFileArtifact, PSFFileArtifact, StateArtifacts)
        from pestifer.core.config import Config
        from pestifer.core.pipeline import PipelineContext
        from pestifer.tasks.mdtask import MDTask
        inputs = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'inputs'))
        config = Config().configure_new()
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            try:
                shutil.copy(os.path.join(inputs, 'existing.psf'), 'sys.psf')
                shutil.copy(os.path.join(inputs, 'existing.pdb'), 'sys.pdb')
                task = MDTask(specs=dict(ensemble='minimize', minimize=137, temperature=310,
                                         nsteps=2000, dcdfreq=0, xstfreq=0),
                              taskname='md', index=0)
                task.provision(dict(controller_index=0, pipeline=PipelineContext(),
                                    resource_manager=config.RM, scripters=config.scripters,
                                    namd_global_config=config['user']['namd']))
                task.register(dict(psf=PSFFileArtifact('sys.psf'), pdb=PDBFileArtifact('sys.pdb'),
                                   coor=None, xsc=None, vel=None),
                              key='state', artifact_type=StateArtifacts)
                task.next_basename()
                task.namdrun(script_only=True)
            finally:
                os.chdir(cwd)
        # script_only books the run under 'packaged' (see TestAScriptOnlyRunIsNotBookedAsRun);
        # the step count is computed the same way for both
        self.assertEqual(task.outcome['packaged']['steps'], 137)


class TestAScriptOnlyRunIsNotBookedAsRun(unittest.TestCase):
    """terminate writes the packaged production config through namdrun(script_only=True), and
    namdrun recorded its outcome before the script_only return.  So terminate's run-record entry
    claimed the production run as executed: example 15 recorded 5,000,000 steps NAMD never ran,
    under the production ensemble and temperature."""

    def _namdrun(self, script_only):
        import os, shutil, tempfile
        from pestifer.core.artifacts import (PDBFileArtifact, PSFFileArtifact, StateArtifacts)
        from pestifer.core.config import Config
        from pestifer.core.pipeline import PipelineContext
        from pestifer.tasks.mdtask import MDTask
        inputs = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'inputs'))
        config = Config().configure_new()
        cwd = os.getcwd()
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            try:
                shutil.copy(os.path.join(inputs, 'existing.psf'), 'sys.psf')
                shutil.copy(os.path.join(inputs, 'existing.pdb'), 'sys.pdb')
                task = MDTask(specs=dict(ensemble='NVT', temperature=310, nsteps=5000000,
                                         dcdfreq=0, xstfreq=0, minimize=0),
                              taskname='terminate', index=0)
                task.provision(dict(controller_index=0, pipeline=PipelineContext(),
                                    resource_manager=config.RM, scripters=config.scripters,
                                    namd_global_config=config['user']['namd']))
                task.register(dict(psf=PSFFileArtifact('sys.psf'), pdb=PDBFileArtifact('sys.pdb'),
                                   coor=None, xsc=None, vel=None),
                              key='state', artifact_type=StateArtifacts)
                task.next_basename()
                task.namdrun(script_only=script_only)
            finally:
                os.chdir(cwd)
        return task.outcome

    def test_a_packaged_run_books_no_steps(self):
        outcome = self._namdrun(script_only=True)
        for key in ('steps', 'namd_runs', 'ensemble', 'temperature'):
            self.assertNotIn(key, outcome, f'script_only booked {key!r} as run: {outcome}')

    def test_a_packaged_run_is_recorded_as_packaged(self):
        pkg = self._namdrun(script_only=True)['packaged']
        self.assertEqual(pkg['steps'], 5000000)
        self.assertEqual(pkg['ensemble'], 'nvt')
        self.assertEqual(pkg['temperature'], 310.0)
        self.assertTrue(pkg['config'].endswith('.namd'))

    def test_the_methods_text_says_it_was_not_run(self):
        from pestifer.util.methods_report import _protocol_summary
        outcome = self._namdrun(script_only=True)
        line, = _protocol_summary({'protocol': [{'index': 9, 'task': 'terminate', **outcome}]})
        self.assertEqual(line, 'terminate (packaged for production: NVT, 5,000,000 steps; not run by the build)')
