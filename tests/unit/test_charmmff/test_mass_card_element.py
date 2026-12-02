"""A MASS card without an element column gets its element from its mass.

The fallback used to be the first letter of the atom type, which named SOD sulfur, CLA carbon,
POT phosphorus, CAL carbon, FE fluorine, MG "M" -- 40 distinct ion and halogen types across
the shipped release were wrong.  Checked here against every element-less MASS card the release
ships, so a new one cannot slip back to a letter guess.
"""
import tarfile
import unittest
from importlib import resources

from pestifer.charmmff.charmmfftop import CharmmMass, _ELEMENT_MASSES


class TestElementFromMass(unittest.TestCase):
    def test_common_ions(self):
        for card, want in (('MASS  -1  SOD  22.98977 ! sodium', 'NA'),
                           ('MASS  -1  CLA  35.45000 ! chloride', 'CL'),
                           ('MASS  -1  POT  39.09830', 'K'),
                           ('MASS  -1  CAL  40.08000', 'CA'),
                           ('MASS  -1  MG   24.30500', 'MG'),
                           ('MASS  -1  ZN   65.37000', 'ZN'),
                           ('MASS  -1  CT3  12.01100', 'C'),
                           ('MASS  -1  DUM   0.00000', '?')):
            self.assertEqual(CharmmMass.from_card(card).atom_element, want, card)

    def test_an_explicit_element_column_wins(self):
        self.assertEqual(CharmmMass.from_card('MASS -1 SOD 22.98977 NA').atom_element, 'NA')

    def test_every_elementless_card_in_the_release_is_named_or_massless(self):
        tgz = resources.files('pestifer') / 'resources' / 'charmmff' / 'feb26' / 'toppar_c36_feb26.tgz'
        unnamed, wrong = set(), set()
        n = 0
        with tarfile.open(str(tgz)) as tf:
            for m in tf.getnames():
                if not m.endswith(('.rtf', '.str', '.prm')):
                    continue
                for line in tf.extractfile(m).read().decode(errors='replace').splitlines():
                    data = line.split('!')[0].split()
                    if not line.upper().startswith('MASS') or len(data) != 4:
                        continue
                    n += 1
                    e = CharmmMass.from_card(line).atom_element
                    mass = float(data[3])
                    if e == '?':
                        if mass > 0.5:
                            unnamed.add((data[2], data[3]))
                    elif abs(_ELEMENT_MASSES[e] - mass) > 0.6:
                        wrong.add((data[2], data[3], e))
        self.assertGreater(n, 1000, 'the release scan must actually find the element-less cards')
        self.assertEqual(unnamed, set())
        self.assertEqual(wrong, set(), 'an element whose weight is not the card mass')


if __name__ == '__main__':
    unittest.main()
