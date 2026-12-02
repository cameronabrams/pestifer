from argparse import Namespace
from pestifer.subcommands.build import RunSubcommand


class TestBuildDefaultLogFile:
    """The build/run subcommand derives its diagnostics-log name from the input config
    so successive builds in one directory get unique logs instead of clobbering a shared
    ``pestifer_diagnostics.log``."""

    def test_derives_log_from_config_basename(self):
        sc = RunSubcommand()
        assert sc.default_log_file(Namespace(config='foo.yaml')) == 'foo-diagnostics.log'

    def test_strips_directory_component(self):
        sc = RunSubcommand()
        assert sc.default_log_file(Namespace(config='some/dir/helper-01-base.yaml')) == 'helper-01-base-diagnostics.log'

    def test_extensionless_config(self):
        sc = RunSubcommand()
        assert sc.default_log_file(Namespace(config='bar')) == 'bar-diagnostics.log'

    def test_falls_back_to_static_default_without_config(self):
        sc = RunSubcommand()
        assert sc.default_log_file(Namespace(config=None)) == sc.log_file
        assert sc.default_log_file(Namespace()) == sc.log_file


class TestAFailedBuildKeepsItsSeeds:
    """A build that stops writes ``run-record-failed.json``.  The 3.29.8 sweep lost example 14
    replica 1's seeds to a terminate refusal, because the record was written only on success.

    Driven through ``RunSubcommand.func`` itself, with the Controller replaced, because the
    helper that builds the record is not what failed: the call site never asked for it.
    """

    def _run(self, tmp_path, monkeypatch, *, raise_in_do_tasks=False, exit_code=0):
        import json
        from types import SimpleNamespace
        from unittest import mock
        from pestifer.core.errors import PestiferBuildError
        import pestifer.subcommands.build as B

        monkeypatch.chdir(tmp_path)
        (tmp_path / 'x.yaml').write_text('title: x\n')
        config = mock.MagicMock()
        config.__getitem__ = lambda _s, k: {'namd': {'seed': 27021972}} if k == 'user' else {}
        config.userfile = 'x.yaml'
        config.namd_type = 'cpu'
        config.configure_new.return_value = config
        ligate = SimpleNamespace(index=3, taskname='ligate', outcome={'ccd_seed': 1234},
                                 duration=1.0)
        terminate = SimpleNamespace(index=12, taskname='terminate', outcome={}, duration=1.0)

        class FakeController:
            def configure(self, *_a, **_k):
                self.tasks = [ligate, terminate]
                self.exit_code = 0
                self.current_task = None
                return self

            def do_tasks(self):
                self.current_task = terminate
                if raise_in_do_tasks:
                    raise PestiferBuildError('terminate: RING_PIERCING_FOUND refusing ...')
                self.exit_code = exit_code
                return {}

        monkeypatch.setattr(B, 'Config', lambda **_k: config)
        monkeypatch.setattr(B, 'Controller', FakeController)
        monkeypatch.setattr(B, 'log_environment', lambda _c: {})
        monkeypatch.setattr(B, 'log_citations', lambda _c: [])
        args = Namespace(config='x.yaml', output_dir='./', ncpus=1, gpu=False, seed=None,
                         check=False, restart=False, fresh=False, from_task=None,
                         complete_config=False, controller_index=0)
        if raise_in_do_tasks:
            import pytest
            with pytest.raises(PestiferBuildError):
                RunSubcommand.func(args)
        else:
            RunSubcommand.func(args)
        failed = tmp_path / 'run-record-failed.json'
        done = tmp_path / 'run-record.json'
        return (json.loads(failed.read_text()) if failed.exists() else None,
                json.loads(done.read_text()) if done.exists() else None)

    def test_a_raised_refusal_writes_the_failed_record(self, tmp_path, monkeypatch):
        failed, done = self._run(tmp_path, monkeypatch, raise_in_do_tasks=True)
        assert done is None
        assert failed['status'] == 'failed'
        assert failed['exit_code'] != 0
        assert failed['failed_task'] == {'index': 12, 'task': 'terminate'}
        assert 'RING_PIERCING_FOUND' in failed['error']
        assert failed['seed'] == 27021972
        assert {'index': 3, 'task': 'ligate', 'ccd_seed': 1234} in failed['protocol']
        assert failed['system'] == {}

    def test_a_nonzero_result_writes_the_failed_record(self, tmp_path, monkeypatch):
        failed, done = self._run(tmp_path, monkeypatch, exit_code=1)
        assert done is None
        assert failed['status'] == 'failed'
        assert failed['failed_task']['task'] == 'terminate'

    def test_a_finished_build_writes_only_the_ordinary_record(self, tmp_path, monkeypatch):
        (tmp_path / 'run-record-failed.json').write_text('{}')   # from an earlier attempt
        failed, done = self._run(tmp_path, monkeypatch)
        assert failed is None
        assert done['status'] == 'completed'


class _StubbedBuild:
    """Drive ``RunSubcommand.func`` with Config and Controller replaced, recording what the
    config was opened as and from which directory."""

    def __init__(self, monkeypatch):
        import os
        from unittest import mock
        import pestifer.subcommands.build as B
        self.seen = {}
        config = mock.MagicMock()
        config.__getitem__ = lambda _s, k: {'namd': {'seed': 1}} if k == 'user' else {}
        config.namd_type = 'cpu'
        config.configure_new.return_value = config

        def fake_config(**kw):
            self.seen['userfile'] = kw['userfile']
            self.seen['cwd'] = os.getcwd()
            self.seen['readable'] = os.path.exists(kw['userfile'])
            return config

        class FakeController:
            def configure(self, *_a, **_k):
                self.tasks = []
                self.exit_code = 0
                self.current_task = None
                return self

            def do_tasks(self):
                return {}

        monkeypatch.setattr(B, 'Config', fake_config)
        monkeypatch.setattr(B, 'Controller', FakeController)
        monkeypatch.setattr(B, 'log_environment', lambda _c: {})
        monkeypatch.setattr(B, 'log_citations', lambda _c: [])
        monkeypatch.setattr(B, 'write_run_record', lambda *_a, **_k: None)
        monkeypatch.setattr(B, 'build_run_record', lambda *_a, **_k: {})

    @staticmethod
    def args(config, output_dir='./'):
        return Namespace(config=config, output_dir=output_dir, ncpus=1, gpu=False, seed=None,
                         check=False, restart=False, fresh=False, from_task=None,
                         complete_config=False, controller_index=0)


class TestElapsedTimeDoesNotWrapAtADay:
    """The closing log line formatted ``timedelta.seconds`` with ``%H``: ``.seconds`` drops whole
    days and ``%H`` wraps at 24, so a 25-hour build reported 01:00:00."""

    def test_a_25_hour_build_reports_25_hours(self, tmp_path, monkeypatch, caplog):
        import logging
        import time as _time
        from types import SimpleNamespace
        import pestifer.subcommands.build as B
        monkeypatch.chdir(tmp_path)
        (tmp_path / 'x.yaml').write_text('title: x\n')
        _StubbedBuild(monkeypatch)
        clock = iter([1000.0, 1000.0 + 25 * 3600])
        monkeypatch.setattr(B, 'time', SimpleNamespace(time=lambda: next(clock),
                                                       strftime=_time.strftime,
                                                       localtime=_time.localtime,
                                                       gmtime=_time.gmtime))
        with caplog.at_level(logging.INFO, logger=B.__name__):
            RunSubcommand.func(_StubbedBuild.args('x.yaml'))
        ends = [r.getMessage() for r in caplog.records if 'Elapsed time' in r.getMessage()]
        assert len(ends) == 1
        assert '25:00:00' in ends[0], ends[0]


class TestOutputDirWithAConfigInAnotherDirectory:
    """``--output-dir`` copied the config and chdir'd into the output directory *before* the
    config name was resolved, then opened the config by its original relative path -- which,
    for a config named with a directory part, no longer points at anything."""

    def test_config_with_a_directory_part(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        (tmp_path / 'sub').mkdir()
        (tmp_path / 'sub' / 'x.yaml').write_text('title: x\n')
        stub = _StubbedBuild(monkeypatch)
        RunSubcommand.func(_StubbedBuild.args('sub/x.yaml', output_dir='out'))
        assert stub.seen['cwd'] == str(tmp_path / 'out')
        assert stub.seen['userfile'] == 'x.yaml'
        assert stub.seen['readable']

    def test_extensionless_config_with_a_directory_part(self, tmp_path, monkeypatch):
        monkeypatch.chdir(tmp_path)
        (tmp_path / 'sub').mkdir()
        (tmp_path / 'sub' / 'x.yaml').write_text('title: x\n')
        stub = _StubbedBuild(monkeypatch)
        RunSubcommand.func(_StubbedBuild.args('sub/x', output_dir='out'))
        assert stub.seen['userfile'] == 'x.yaml'
        assert stub.seen['readable']
        assert (tmp_path / 'out' / 'x.yaml').exists()
