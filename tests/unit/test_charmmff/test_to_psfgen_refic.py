"""``--refic-idx`` chooses which internal coordinate seeds a single-molecule build.

``CharmmResi.to_psfgen`` read it from ``kwargs['refic-idx']`` while every caller passes
``refic_idx=``, so the option was accepted and ignored: every build used IC 0.
"""
import tarfile
import unittest
from importlib import resources

from pestifer.charmmff.charmmfftop import CharmmResi


def _resi(resname, member='toppar/top_all36_lipid.rtf'):
    tgz = resources.files('pestifer') / 'resources' / 'charmmff' / 'feb26' / 'toppar_c36_feb26.tgz'
    with tarfile.open(str(tgz)) as tf:
        text = tf.extractfile(member).read().decode()
    lines, keep = [], False
    for line in text.splitlines():
        tok = line.split()
        if tok[:1] and tok[0].upper() in ('RESI', 'PRES', 'END'):
            if keep:
                break
            keep = tok[0].upper() == 'RESI' and len(tok) > 1 and tok[1] == resname
        if keep:
            lines.append(line)
    return CharmmResi.from_blockstring('\n'.join(lines))


class _W:
    def __init__(self):
        self.lines = []

    def addline(self, line):
        self.lines.append(line)


class TestReficIdx(unittest.TestCase):
    def _seed(self, **kw):
        w = _W()
        self.assertEqual(_resi('POPC').to_psfgen(w, **kw), 0)
        return [l for l in w.lines if l.startswith('psfset coord')]

    def test_a_different_index_seeds_from_a_different_ic(self):
        self.assertNotEqual(self._seed(refic_idx=0), self._seed(refic_idx=5))

    def test_default_is_index_zero(self):
        self.assertEqual(self._seed(), self._seed(refic_idx=0))

    def test_out_of_range_is_refused_not_raised(self):
        with self.assertLogs('pestifer.charmmff.charmmfftop', level='WARNING'):
            self.assertEqual(_resi('POPC').to_psfgen(_W(), refic_idx=10**6), -1)


if __name__ == '__main__':
    unittest.main()
