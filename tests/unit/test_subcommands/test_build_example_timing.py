"""`build-example` on an example with helper configs runs several builds into one log.

Each build logs its own ``pestifer ends. Elapsed time`` line, covering that config only.  Example
25 runs five helpers and then its main config, so its log carries six such lines, and the last --
the one a reader or a parser takes as "the" elapsed time -- times only the main config.  A sweep's
timing parser did exactly that and understated example 25's build time.  ``build-example`` now
logs one total across all of them.
"""
import logging
import unittest
from types import SimpleNamespace
from unittest import mock

from pestifer.subcommands import build_example as be


class _FakeExamples:
    def __init__(self, aux_dir):
        self._aux = aux_dir
        self.examples = SimpleNamespace(resolve=lambda token: SimpleNamespace(
            example_id=25, shortname='hiv-env-cd4-17b-liganded'))

    def auxpath(self, example):
        return self._aux


class TestBuildExampleLogsATotal(unittest.TestCase):

    def _run(self, tmp, n_aux, rcs=None):
        import pathlib
        aux = pathlib.Path(tmp) / 'aux'
        aux.mkdir()
        for i in range(n_aux):
            (aux / f'helper-{i:02d}.yaml').write_text('tasks: []\n')
        rcs = list(rcs or [])
        calls = []

        def fake_run(args, **kwargs):
            calls.append(args.config)
            return SimpleNamespace(exit_code=rcs.pop(0) if rcs else 0)

        clock = iter(range(0, 10000, 100))   # each time.time() call advances 100 s
        args = SimpleNamespace(example_id='25', config=None)
        with mock.patch.object(be.FetchExampleSubcommand, 'func', return_value='main.yaml'), \
             mock.patch.object(be, 'ResourceManager',
                               return_value=SimpleNamespace(example_manager=_FakeExamples(aux))), \
             mock.patch.object(be.RunSubcommand, 'func', side_effect=fake_run), \
             mock.patch.object(be, 'time', SimpleNamespace(time=lambda: next(clock))), \
             self.assertLogs(be.logger, level=logging.INFO) as cm:
            be.RunExampleSubcommand.func(args)
        return calls, [r.getMessage() for r in cm.records]

    def test_a_multi_build_example_logs_one_total(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            calls, msgs = self._run(tmp, 5)
        self.assertEqual(len(calls), 6)
        totals = [m for m in msgs if 'Total elapsed time' in m]
        self.assertEqual(len(totals), 1, msgs)
        self.assertIn('over 6 builds (5 auxiliary + main)', totals[0])
        self.assertIn('00:01:40.000', totals[0])     # first and last time.time() calls, 100 s apart
        # a parser that sums "pestifer ends" lines must not count the total as a seventh build
        self.assertNotIn('pestifer ends', totals[0])
        self.assertNotIn('Elapsed time', totals[0])

    def test_a_failed_helper_still_logs_what_ran(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            calls, msgs = self._run(tmp, 5, rcs=[0, 0, 3])
        self.assertEqual(len(calls), 3)
        totals = [m for m in msgs if 'Total elapsed time' in m]
        self.assertEqual(len(totals), 1, msgs)
        self.assertIn('over 3 builds (3 auxiliary, main not run)', totals[0])

    def test_a_single_build_example_adds_no_line(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            import pathlib
            aux_missing = pathlib.Path(tmp) / 'none'
            args = SimpleNamespace(example_id='1', config=None)
            with mock.patch.object(be.FetchExampleSubcommand, 'func', return_value='main.yaml'), \
                 mock.patch.object(be, 'ResourceManager',
                                   return_value=SimpleNamespace(example_manager=_FakeExamples(aux_missing))), \
                 mock.patch.object(be.RunSubcommand, 'func', return_value=SimpleNamespace(exit_code=0)), \
                 self.assertNoLogs(be.logger, level=logging.INFO):
                be.RunExampleSubcommand.func(args)


if __name__ == '__main__':
    unittest.main()
