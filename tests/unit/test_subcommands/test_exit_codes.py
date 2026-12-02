# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""A subcommand that fails must say so to the shell.

A failed task sets ``Controller.exit_code`` and does not raise, so a subcommand has to hand the
Controller (or an int) back to ``cli()`` for ``subcommand_exit_code`` to see the failure.
``desolvate`` returned ``do_tasks()``'s report dict and ``mdplot`` its artifact list -- neither
carries an exit code, so both exited 0 on failure.  ``report-methods`` returned ``False`` on
its error paths, which ``subcommand_exit_code`` maps to 0 (``bool`` is success).
``new-system --interactive`` logged "Build complete." after a failed build.
"""
import argparse as ap
import logging
from types import SimpleNamespace

import pytest

from pestifer.cli.pestifer import subcommand_exit_code


def _fake_controller(exit_code, seen=None):
    class _Artifacts(list):
        def filter_by_key(self, key):
            return _Artifacts()

    class FakeController:
        def configure(self, config, userspecs=None, **_k):
            if seen is not None:
                seen['userspecs'] = userspecs
            self.tasks = [SimpleNamespace(taskname='')]
            self.exit_code = 0
            self.pipeline = SimpleNamespace(get_all_file_artifacts=lambda: _Artifacts())
            return self

        def do_tasks(self):
            self.exit_code = exit_code
            return {}

    return FakeController


class _FakeConfig:
    def __init__(self, **_k):
        pass

    def configure_new(self):
        return self


@pytest.mark.parametrize('exit_code', [0, 1])
def test_desolvate_reports_a_failed_task(monkeypatch, exit_code):
    import pestifer.subcommands.desolvate as D
    monkeypatch.setattr(D, 'Controller', _fake_controller(exit_code))
    monkeypatch.setattr(D, 'Config', _FakeConfig)
    args = ap.Namespace(keepatselstr='protein', psf='a.psf', pdb='a.pdb', dcd_infiles=[],
                        dcd_outfile='dry.dcd', psf_outfile='dry.psf', idx_outfile='dry.idx',
                        dcd_stride=1)
    assert subcommand_exit_code(D.DesolvateSubcommand.func(args)) == exit_code


def _mdplot_args(**over):
    a = dict(logs=[], basename='mdplot', figsize=[9, 6], timeseries=['density'],
             timecoseries=[], profiles=[], profiles_per_block=1, colormap='viridis',
             colormap_direction=1)
    a.update(over)
    return ap.Namespace(**a)


@pytest.mark.parametrize('exit_code', [0, 1])
def test_mdplot_reports_a_failed_task(monkeypatch, exit_code):
    import pestifer.subcommands.mdplot as M
    monkeypatch.setattr(M, 'Controller', _fake_controller(exit_code))
    monkeypatch.setattr(M, 'Config', _FakeConfig)
    assert subcommand_exit_code(M.MDPlotSubcommand.func(_mdplot_args())) == exit_code


def test_mdplot_overlay_is_repeatable(monkeypatch):
    """``--overlay`` was documented as repeatable but used argparse's default store action,
    so a second ``--overlay`` replaced the first."""
    import pestifer.subcommands.mdplot as M
    parser = ap.ArgumentParser()
    sub = parser.add_subparsers(dest='command')
    M.MDPlotSubcommand().add_subparser(sub)
    args = parser.parse_args(['mdplot', '--overlay', 'a=x.log', '--overlay', 'b=y.log', 'c=z.log'])
    seen = {}
    monkeypatch.setattr(M, 'Controller', _fake_controller(0, seen))
    monkeypatch.setattr(M, 'Config', _FakeConfig)
    M.MDPlotSubcommand.func(args)
    overlay = seen['userspecs']['tasks'][0]['mdplot']['overlay']
    assert [o['label'] for o in overlay] == ['a', 'b', 'c']


def test_report_methods_error_paths_exit_nonzero(tmp_path):
    from pestifer.subcommands.report_methods import ReportMethodsSubcommand
    args = ap.Namespace(runs=[str(tmp_path / 'nothing-here')], formats=None,
                        output_dir=str(tmp_path))
    assert subcommand_exit_code(ReportMethodsSubcommand.func(args)) != 0
    args = ap.Namespace(runs=[], formats=None, output_dir=str(tmp_path))
    assert subcommand_exit_code(ReportMethodsSubcommand.func(args)) != 0


class TestNewSystemLaunchedBuild:
    def _patch(self, monkeypatch, exit_code):
        import pestifer.core.config as config_mod
        import pestifer.core.controller as controller_mod
        monkeypatch.setattr(controller_mod, 'Controller', _fake_controller(exit_code))
        monkeypatch.setattr(config_mod, 'Config', _FakeConfig)

    def test_failed_build_is_not_reported_complete(self, monkeypatch, caplog):
        from pestifer.subcommands.new_system import _launch_build
        self._patch(monkeypatch, 3)
        with caplog.at_level(logging.INFO, logger='pestifer.subcommands.new_system'):
            rc = _launch_build('x.yaml')
        assert rc == 3
        assert not any('Build complete' in r.getMessage() for r in caplog.records)

    def test_successful_build(self, monkeypatch, caplog):
        from pestifer.subcommands.new_system import _launch_build
        self._patch(monkeypatch, 0)
        with caplog.at_level(logging.INFO, logger='pestifer.subcommands.new_system'):
            rc = _launch_build('x.yaml')
        assert rc == 0
        assert any('Build complete' in r.getMessage() for r in caplog.records)

    def test_func_returns_the_failure(self, monkeypatch, tmp_path):
        import pestifer.subcommands.new_system as NS
        import pestifer.core.system_inspector as SI
        self._patch(monkeypatch, 2)
        monkeypatch.chdir(tmp_path)
        monkeypatch.setattr(NS, '_inspect', lambda _id: None)
        monkeypatch.setattr(SI, 'interactive_pipeline', lambda db_id=None: None)
        monkeypatch.setattr(SI, 'make_prompter', lambda: (lambda *_a: True))
        monkeypatch.setattr(NS, 'ResourceManager', lambda: SimpleNamespace(
            example_manager=SimpleNamespace(new_example_yaml=lambda **_k: None)))
        args = ap.Namespace(id='6pti', full=False, output=None, title=None, inspect=False,
                            interactive=True)
        assert subcommand_exit_code(NS.NewSystemSubcommand.func(args)) == 2
