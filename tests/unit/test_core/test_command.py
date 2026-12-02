# Author: Cameron F. Abrams, <cfa22@drexel.edu>

import os
import signal
import subprocess
import time
import unittest

from pestifer.core.command import Command
from pestifer.core import command as command_mod


class TestCommand(unittest.TestCase):
    def test_echo(self):
        expected_stdout='123\n'
        c=Command('echo 123')
        c.run()
        self.assertEqual(expected_stdout,c.stdout)

    def test_run_unregisters_child_when_done(self):
        # a completed command must leave nothing behind in the active-child registry
        before = set(command_mod._active_children)
        Command('echo hi').run(quiet=True)
        self.assertEqual(set(command_mod._active_children), before)


class TestChildShutdown(unittest.TestCase):
    """The teardown machinery that turns Ctrl-C / kill into a clean shutdown of the
    whole external-process tree (charmrun -> namd3 -> PEs)."""

    @staticmethod
    def _pgroup_members(pgid):
        out = subprocess.run(['pgrep', '-g', str(pgid)], capture_output=True, text=True).stdout
        return [int(x) for x in out.split()]

    def test_terminate_children_kills_whole_group(self):
        # a shell that backgrounds a sleep and waits -> a 2-process group (sh + sleep)
        p = subprocess.Popen('sleep 60 & wait', shell=True, start_new_session=True)
        pgid = os.getpgid(p.pid)
        self.addCleanup(lambda: self._pgroup_members(pgid) and os.killpg(pgid, signal.SIGKILL))
        time.sleep(0.4)
        self.assertGreaterEqual(len(self._pgroup_members(pgid)), 2)   # sh + sleep both alive

        command_mod._register_child(p.pid)
        n = command_mod._terminate_children(signal.SIGKILL)
        command_mod._unregister_child(p.pid)
        self.assertEqual(n, 1)                                        # one group signaled
        try:
            p.wait(timeout=3)
        except subprocess.TimeoutExpired:
            pass
        time.sleep(0.3)
        self.assertEqual(self._pgroup_members(pgid), [],              # whole group gone
                         'process group survived the teardown')

    def test_register_unregister(self):
        command_mod._register_child(999999)
        self.assertIn(999999, command_mod._active_children)
        command_mod._unregister_child(999999)
        self.assertNotIn(999999, command_mod._active_children)
        # terminate on a dead/absent pid must not raise
        command_mod._register_child(999999)
        command_mod._terminate_children(signal.SIGTERM)
        command_mod._unregister_child(999999)

    def test_non_session_child_signaled_by_pid_not_group(self):
        # a child left in pestifer's own session (new_session=False, e.g. VMD) must be
        # signaled by pid, never by killpg -- killpg would target pestifer's own group
        from unittest import mock
        command_mod._register_child(424242, new_session=False)
        try:
            with mock.patch.object(command_mod.os, 'kill') as m_kill, \
                 mock.patch.object(command_mod.os, 'killpg') as m_killpg:
                command_mod._terminate_children(signal.SIGTERM)
            m_kill.assert_called_once_with(424242, signal.SIGTERM)
            m_killpg.assert_not_called()
        finally:
            command_mod._unregister_child(424242)

    def test_install_signal_handlers_is_noop_under_pytest(self):
        # under pytest, install must leave the test runner's own SIGINT handling intact
        before = signal.getsignal(signal.SIGINT)
        command_mod.install_signal_handlers()
        self.assertIs(signal.getsignal(signal.SIGINT), before)
        self.assertIsNot(signal.getsignal(signal.SIGINT), command_mod._signal_handler)


class TestCommandStderrNotPiped(unittest.TestCase):
    """
    With ``log_stderr=True`` stderr is redirected into stdout, so ``communicate()`` returns
    ``None`` for it rather than ``''``.  Every consumer sits on the *error* path, so a
    ``len(None)`` there replaces the real failure message with a traceback from the code meant
    to report it.  The pdb2pqr task is the only caller that passes ``log_stderr=True``.
    """

    def test_nonzero_exit_with_merged_stderr_reports_instead_of_raising(self):
        c = Command('sh -c "echo out; echo err 1>&2; exit 3"')
        rc = c.run(log_stderr=True)       # stderr -> STDOUT, so self.stderr becomes None
        self.assertEqual(rc, 3)
        self.assertIsNone(c.stderr)

    def test_override_needle_search_survives_merged_stderr(self):
        # the override path greps both buffers; it must not blow up on the None one
        c = Command('sh -c "echo NEEDLE; exit 4"')
        rc = c.run(log_stderr=True, override=('NEEDLE', 'a friendlier message'))
        self.assertEqual(rc, 4)
        self.assertIsNone(c.stderr)


class TestCommandLine(unittest.TestCase):
    """Positional args and ``-key value`` options were joined separately, so the last arg
    was glued to the first option."""

    def test_args_and_options_are_separated(self):
        c = Command('echo', 'a', 'b', x=1, y='z')
        self.assertEqual(c.c, 'echo a b -x 1 -y z')

    def test_options_only(self):
        self.assertEqual(Command('echo', x=1).c, 'echo -x 1')

    def test_bare_command(self):
        self.assertEqual(Command('echo hi').c, 'echo hi')


class TestOverrideNeedle(unittest.TestCase):
    """The docstring promised that a matched override needle halts; ``run`` logged it and
    returned 0, so a caller checking the return code saw success."""

    def test_a_matched_needle_is_a_failure_even_at_exit_zero(self):
        c = Command('sh -c "echo FATAL THING; exit 0"')
        rc = c.run(override=('FATAL', 'the run failed'))
        self.assertEqual(rc, 1)

    def test_an_unmatched_needle_leaves_success_alone(self):
        c = Command('sh -c "echo fine; exit 0"')
        self.assertEqual(c.run(override=('FATAL', 'the run failed')), 0)


class TestLogRotation(unittest.TestCase):
    """An existing log is rotated to ``%x.log-N%``.  The count globbed ``%x.log`` -- no
    wildcard, a name never created -- so N was always 1 and each rerun overwrote the last
    backup."""

    def test_each_rerun_keeps_its_own_backup(self):
        import tempfile
        with tempfile.TemporaryDirectory() as d:
            cwd = os.getcwd()
            os.chdir(d)
            try:
                for i in range(3):
                    Command(f'echo run{i}').run(logfile='x.log')
                self.assertTrue(os.path.exists('%x.log-1%'))
                self.assertTrue(os.path.exists('%x.log-2%'))
                with open('%x.log-1%') as f:
                    self.assertEqual(f.read(), 'run0\n')
                with open('%x.log-2%') as f:
                    self.assertEqual(f.read(), 'run1\n')
                with open('x.log') as f:
                    self.assertEqual(f.read(), 'run2\n')
            finally:
                os.chdir(cwd)


class TestLogClosedOnError(unittest.TestCase):
    """The log was closed only on the normal path; an exception in the read loop (here from
    the log parser) left the file open."""

    def test_log_is_closed_when_the_read_loop_raises(self):
        import builtins
        import tempfile
        from unittest import mock
        opened = []
        real_open = builtins.open

        def spy_open(*a, **k):
            f = real_open(*a, **k)
            opened.append(f)
            return f

        class Boom:
            def update(self, _line):
                raise RuntimeError('parser failed')

        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'x.log')
            with mock.patch.object(command_mod, 'open', spy_open, create=True):
                with self.assertRaises(RuntimeError):
                    Command('echo hi').run(logfile=path, logparser=Boom())
            self.assertEqual(len(opened), 1)
            self.assertTrue(opened[0].closed)
