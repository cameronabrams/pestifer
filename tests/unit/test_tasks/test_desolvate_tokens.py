"""desolvate deletes the residues it selected, whatever their segname and resid look like.

The generated Tcl marked each residue as the string ``"$segname-$resid"`` and later split it on
``-``, so a negative resid (``W 1 -3`` -> ``W``, ``""``) or a hyphenated segname came apart into
the wrong fields and ``delatom`` was handed the wrong residue.  No VMD needed: the script's two
loops run in Python's own Tcl interpreter against a stub selection and a stub ``delatom``.
"""
import types
import unittest

from pestifer.tasks.desolvate import DesolvateTask


class _Lines:
    def __init__(self):
        self.lines = []

    def addline(self, line):
        self.lines.append(line)

    def __getattr__(self, name):
        return lambda *a, **k: 0


def _the_two_loops(lines):
    """The script from ``set delsegres`` through the end of the delatom loop."""
    start = lines.index('set delsegres [list]')
    end = max(i for i, ln in enumerate(lines) if ln.strip().startswith('delatom'))
    return '\n'.join(lines[start:end + 2])


class TestDeletionTokens(unittest.TestCase):

    def test_negative_resids_and_hyphenated_segnames_survive(self):
        try:
            import tkinter
            tcl = tkinter.Tcl()
        except Exception as e:      # a Python built without Tcl
            self.skipTest(f'no Tcl interpreter: {e}')
        t = DesolvateTask.__new__(DesolvateTask)
        t.specs = {'psf': 'in.psf', 'pdb': '', 'keepatselstr': 'protein',
                   'idx_outfile': 'keep.idx', 'psf_outfile': 'dry.psf'}
        t.next_basename = lambda *a: setattr(t, 'basename', 'ds')
        vt = _Lines()
        t.get_scripter = lambda name: vt
        t.do_idx_psf_gen()
        segnames = ['WT1', 'WT1', 'ION-A', 'WT1']
        resids = ['-3', '-3', '7', '12']
        tcl.eval('set deleted [list]')
        tcl.eval('proc delatom {seg res} { global deleted; lappend deleted [list $seg $res] }')
        tcl.eval('proc vmdcon {args} {}')
        tcl.eval('proc fakesel {what attr} { global segs resids; '
                 'if {$attr eq "segname"} {return $segs} else {return $resids} }')
        tcl.eval(f'set segs [list {" ".join(segnames)}]')
        tcl.eval(f'set resids [list {" ".join(resids)}]')
        tcl.eval('set dumpsel fakesel')
        tcl.eval(_the_two_loops(vt.lines))
        deleted = [tuple(tcl.splitlist(x)) for x in tcl.splitlist(tcl.eval('set deleted'))]
        self.assertEqual(deleted, [('WT1', '-3'), ('ION-A', '7'), ('WT1', '12')],
                         'delatom was handed the wrong segname/resid')


if __name__ == '__main__':
    unittest.main()
