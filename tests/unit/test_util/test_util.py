from pestifer.util.util import *
import unittest
from pestifer.tasks.psfgen import *
import os
from pathlib import Path
from pestifer.objs.mutation import Mutation
from pestifer.objs.patch import Patch
from pestifer import objs, resources
from pestifer.core.command import Command
from pestifer.util.util import protect_str_arg
import pytest

_TCL_ROOT = str(Path(resources.__file__).parent / 'tcl')
_VMD_STARTUP = str(Path(resources.__file__).parent / 'tcl' / 'vmdrc.tcl')

pytestmark = pytest.mark.needs_tools

import logging
logger = logging.getLogger(__name__)

class TestUtil(unittest.TestCase):
    def test_str_arg(self):
        with open('test_str_arg.tcl','w') as f:
            f.write("""
proc abc { arg } {
    puts "arg: $arg"
}
catch {set a "hello world"}
for { set i 0 } { $i < [llength $argv] } { incr i } {
   if { [lindex $argv $i] == "-a"} {
      incr i
      set a [lindex $argv $i]
   }
}
set a_arg [deprotect_str_arg $a]
vmdcon -info $a_arg
exit
"""
                    )
        arg='abc 123'
        c=Command(f"vmd -dispdev text -startup {_VMD_STARTUP} -e test_str_arg.tcl -args --tcl-root {_TCL_ROOT} -a {arg}")
        c.run()
        self.assertFalse('abc 123' in c.stdout)
        c=Command(f"vmd -dispdev text -startup {_VMD_STARTUP} -e test_str_arg.tcl -args --tcl-root {_TCL_ROOT} -a {protect_str_arg(arg)}")
        c.run()
        logger.debug(f'Output: {c.stdout}')
        self.assertTrue('abc 123' in c.stdout)
        # an underscore and a percent sign survive the round trip: spaces used to travel as
        # underscores, and the Tcl side turned EVERY underscore back into a space
        arg = 'resname SB3_10 and name C%1'
        c=Command(f"vmd -dispdev text -startup {_VMD_STARTUP} -e test_str_arg.tcl -args --tcl-root {_TCL_ROOT} -a {protect_str_arg(arg)}")
        c.run()
        self.assertIn('resname SB3_10 and name C%1', c.stdout)
        os.remove('test_str_arg.tcl')
       
    def test_reduce_intlist(self):
        l=[1,2,3,4,5,7,8,9,10,12]
        L=reduce_intlist(l)
        self.assertEqual(L,'1 to 5 7 to 10 12')
        l=list(range(100))
        l.remove(23)
        l.remove(73)
        l.remove(74)
        l.remove(75)
        L=reduce_intlist(l)
        self.assertEqual(L,'0 to 22 24 to 72 76 to 99')

    def test_reduce_intlist_round_trips(self):
        # the output is a VMD `serial` selection: expanding it must give back exactly the input
        import random
        def expand(s):
            t, out, k = s.split(), [], 0
            while k < len(t):
                if k + 2 < len(t) and t[k + 1] == 'to':
                    out += range(int(t[k]), int(t[k + 2]) + 1); k += 3
                else:
                    out.append(int(t[k])); k += 1
            return out
        for case in ([5, 6, 8], [1, 3, 4], [1, 2, 3, 10, 20], [7], [7, 8], [1, 3], [2, 3, 5, 6]):
            self.assertEqual(expand(reduce_intlist(case)), case, case)
        rng = random.Random(27021972)
        for _ in range(500):
            case = sorted(rng.sample(range(60), rng.randint(1, 40)))
            self.assertEqual(expand(reduce_intlist(case)), case, case)
        l=[1,2]
        L=reduce_intlist(l)
        self.assertEqual(L,'1 2')

    def test_replace(self):
        starting_dict={
            'SomeIntegers':[1,2,'$(VARIABLE3)'],
            'SomeWords':{'subdata':['$(VARIABLE2)','hello']},
            'YetMoreData':[0.1,'$(VARIABLE4)'],
            'NestyMcNestface':{'level1':{'level2':{'ALIST':'$(VAR6)'}},'level1-str':'$(VAR5)'},
            'SearchReplace': '$(VAR7)!!!'
        }

        expected_dict={
            'SomeIntegers':[1,2,3],
            'SomeWords':{'subdata':['word','hello']},
            'YetMoreData':[0.1,0.99],
            'NestyMcNestface':{'level1':{'level2':{'ALIST':['this','is','a','list']}},'level1-str':'A string'},
            'SearchReplace':'replaced!!!'
        }

        replacements={
            'VARIABLE1':'SomeIntegers',
            'VARIABLE3':3,
            'VARIABLE2':'word',
            'VARIABLE4':0.99,
            'VAR5':'A string',
            'VAR6': ['this','is','a','list'],
            'VAR7': 'replaced'
        }
        for s,r in replacements.items():
            replace(starting_dict,s,r)
        self.assertEqual(starting_dict,expected_dict)
    
    def test_is_periodic(self):
        self.assertFalse(is_periodic('no.xsc'))
        self.assertTrue(is_periodic('yes.xsc'))

    def test_cell_from_xsc(self):
        box,orig=cell_from_xsc('test.xsc')
        self.assertTrue(box.shape==(3,3))
        self.assertTrue(orig.shape==(3,))
        self.assertEqual(box[0][0],191.901209569)
        self.assertEqual(box[0][1],0)
        self.assertEqual(box[0][2],0)
        self.assertEqual(box[1][1],191.901209569)
        self.assertEqual(box[1][0],0)
        self.assertEqual(box[1][2],0)
        self.assertEqual(box[2][2],206.131438627)
        self.assertEqual(box[2][0],0)
        self.assertEqual(box[2][1],0)
        self.assertEqual(orig[0],0)
        self.assertEqual(orig[1],0)
        self.assertEqual(orig[2],0)


class TestCharmmffVersionIgnoresNonMonthDirs(unittest.TestCase):
    """A directory named like a release key but not a month ('xyz12') made the date sort raise,
    and the banner fell back to 'unknown'."""

    def test_a_stray_directory_does_not_hide_the_release(self):
        import tempfile
        from unittest import mock
        import pestifer.resources as res
        from pestifer.util.stringthings import _discover_charmmff_version
        with tempfile.TemporaryDirectory() as d:
            for name in ('feb26', 'xyz12', 'custom'):
                os.makedirs(os.path.join(d, 'charmmff', name))
            with mock.patch.object(res, '__file__', os.path.join(d, '__init__.py')):
                self.assertEqual(_discover_charmmff_version(), 'February 2026')
