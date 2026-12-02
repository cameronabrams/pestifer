"""Card parsing in CharmmResi.from_blockstring that the shipped release exercises.

- CHARMM reads only the first four characters of a keyword, so ``DELE ATOM HN`` is a delete card
  exactly as ``DELETE ATOM HN`` is.  The release spells it ``DELE`` 1438 times and ``DELETE`` 851;
  only the long form was recognized.
- A patch's ICs routinely name atoms of the residue it patches (NTER's ``IC HT1 N CA C`` names
  ``C``, which NTER does not define).  Those ICs were dropped and the patch flagged ``-5``, though
  the comment above the check said patches skip it.
"""
import unittest

from pestifer.charmmff.charmmfftop import CharmmDelete, CharmmResi

_NTER = '''PRES NTER         1.00 ! standard N-terminus
GROUP
ATOM N    NH3    -0.30
ATOM HT1  HC      0.33
ATOM HT2  HC      0.33
ATOM HT3  HC      0.33
ATOM CA   CT1     0.21
ATOM HA   HB1     0.10
{delete} ATOM HN
BOND HT1 N HT2 N HT3 N
DONOR HT1 N
IC HT1  N    CA   C     0.0000  0.0000  180.0000  0.0000  0.0000
IC HT2  CA   *N   HT1   0.0000  0.0000  120.0000  0.0000  0.0000
'''


class TestShortDeleteKeyword(unittest.TestCase):

    def test_dele_card_is_a_delete_card(self):
        D = CharmmDelete.from_card('DELE ATOM HN')
        self.assertEqual(D.error_code, 0)
        self.assertEqual(D.atomname, 'HN')

    def test_both_spellings_parse_to_one_delete(self):
        for kw in ('DELE', 'DELETE'):
            with self.subTest(keyword=kw):
                p = CharmmResi.from_blockstring(_NTER.format(delete=kw))
                self.assertEqual([d.atomname for d in p.Delete], ['HN'])


class TestPatchICsMayNameBaseResidueAtoms(unittest.TestCase):

    def test_nter_keeps_its_ics(self):
        p = CharmmResi.from_blockstring(_NTER.format(delete='DELETE'))
        self.assertEqual(len(p.ICs), 2)
        self.assertEqual(p.error_code, 0)

    def test_a_resi_ic_naming_a_foreign_atom_is_still_flagged(self):
        resi = _NTER.replace('PRES NTER', 'RESI XXXX').format(delete='DELETE')
        r = CharmmResi.from_blockstring(resi)
        self.assertEqual(r.error_code, -5)


class TestResidueMetadataIsNotShared(unittest.TestCase):

    def test_residues_built_from_one_metadata_dict_do_not_alias_it(self):
        # find_resis_and_patches hands one dict to every block of a file
        md = {'streamID': 'prot'}
        r1 = CharmmResi.from_blockstring(_NTER.format(delete='DELETE'), metadata=md)
        r2 = CharmmResi.from_blockstring(_NTER.format(delete='DELETE'), metadata=md)
        r1.metadata['streamID'] = 'changed'
        self.assertEqual(r2.metadata['streamID'], 'prot')
        self.assertEqual(md['streamID'], 'prot')


if __name__ == '__main__':
    unittest.main()
