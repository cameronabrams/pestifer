"""``vmdrc.tcl`` parses ``--verbose`` as a flag, not as an option that takes a value.

Its ``--verbose`` branch did ``incr a``, which swallowed the NEXT token: ``--verbose --tcl-root
DIR`` lost the ``--tcl-root``, so the Tcl root pestifer passed was ignored and the script fell
back to asking ``pestifer wheretcl``.
"""
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import pytest

from pestifer import resources

_TCL_ROOT = str(Path(resources.__file__).parent / 'tcl')
_VMD_STARTUP = str(Path(resources.__file__).parent / 'tcl' / 'vmdrc.tcl')


@pytest.mark.needs_tools
class TestVmdrcArgs(unittest.TestCase):

    def test_verbose_does_not_swallow_the_next_option(self):
        d = tempfile.mkdtemp()
        try:
            script = os.path.join(d, 'probe.tcl')
            open(script, 'w').write('puts "PROBE-ROOT: $PESTIFER_TCLROOT"\nexit\n')
            p = subprocess.run(['vmd', '-dispdev', 'text', '-startup', _VMD_STARTUP, '-e', script,
                                '-args', '--verbose', '--tcl-root', _TCL_ROOT],
                               env=dict(os.environ, VMDNORLWRAP='1'), stdin=subprocess.DEVNULL,
                               capture_output=True, text=True, timeout=120, cwd=d)
        finally:
            shutil.rmtree(d, ignore_errors=True)
        self.assertIn('PROBE-ROOT:', p.stdout, p.stdout + p.stderr)
        self.assertFalse('No PESTIFER_TCLROOT passed in' in p.stdout,
                         '--tcl-root was swallowed by --verbose')
        root = next(l.split(':', 1)[1].strip() for l in p.stdout.splitlines()
                    if l.startswith('PROBE-ROOT:'))
        self.assertEqual(root, _TCL_ROOT)


if __name__ == '__main__':
    unittest.main()
