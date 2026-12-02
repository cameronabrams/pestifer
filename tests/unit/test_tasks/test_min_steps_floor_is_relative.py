"""An equilibration's ``min_steps`` floor counts the steps THIS run takes.

The convergence monitors compare their floor to the absolute NAMD step (the xst column).  The
stage-2 handoff of membrane_equilibrate already offset it (``total_steps + min``); the initial
setup did not, so any run starting past step ``min_steps`` -- a density_equilibrate after a
minimize and NVT, a second calibration patch on the same step counter, the top-level membrane
stages of examples 16 and 17 -- began with its floor already met.
"""
import os
import types
import unittest
from importlib.resources import files as pkg_files

import yaml
from ycleptic.walkers import dwalk

from pestifer.tasks.density_equilibrate import DensityEquilibrateTask
from pestifer.tasks.membrane_equilibrate import MembraneEquilibrateTask

INPUTS = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', 'inputs'))
STATE = types.SimpleNamespace(psf=types.SimpleNamespace(path=os.path.join(INPUTS, 'existing.psf')),
                              pdb=types.SimpleNamespace(path=os.path.join(INPUTS, 'existing.pdb')))


def _specs(taskname):
    spec = yaml.safe_load(open(str(pkg_files('pestifer.schema').joinpath('base.yaml'))))
    cfg = {'tasks': [{taskname: {}}]}
    dwalk(spec, cfg)
    return cfg['tasks'][0][taskname]


class TestFloorIsRelativeToTheStart(unittest.TestCase):
    START = 50_000

    def _task(self, cls, taskname):
        t = cls.__new__(cls)
        t.specs = _specs(taskname)
        t.taskname = taskname
        t._start_step = self.START
        return t

    def test_density_equilibrate(self):
        t = self._task(DensityEquilibrateTask, 'density_equilibrate')
        t._setup(STATE, 2000)
        self.assertEqual(t._monitor.params.min_steps, self.START + 2000)

    def test_membrane_equilibrate_density_and_area(self):
        t = self._task(MembraneEquilibrateTask, 'membrane_equilibrate')
        t.specs['area_min_steps'] = 9000
        t._setup(STATE, 2000)
        self.assertEqual(t._mon_d.params.min_steps, self.START + 2000)
        self.assertEqual(t._mon_a.params.min_steps, self.START + 9000)
        # the relative floors the stage-2 handoff adds to its own start stay relative
        self.assertEqual((t._min_steps, t._area_min), (2000, 9000))


if __name__ == '__main__':
    unittest.main()
