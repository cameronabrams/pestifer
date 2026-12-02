# Author: Cameron F. Abrams, <cfa22@drexel.edu>
import logging
import os
import unittest

from pestifer.charmmff.charmmffprm import (
    CharmmParamFile,
)

logging.basicConfig(level=logging.DEBUG)
logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Synthetic test data
# ---------------------------------------------------------------------------

_PRM_TEXT = """\
* Test CHARMM parameter file
*

BONDS
!
CT1  CT2   222.500     1.5380 ! alkane
CT1  NH1   320.000     1.4300 ! peptide
NH1  H     405.000     1.0200 ! NH-H
C    O     620.000     1.2300 ! carbonyl
C    NH1   370.000     1.3450 ! peptide bond

ANGLES
!
CT2  CT1  NH1   67.700   110.000 ! simple angle
H    NH1  C     35.000   120.000 ! amide
O    C    NH1   80.000   122.520 ! carbonyl-amide
CT1  C    O     70.000   121.400 ! backbone
NH1  CT1  CT2   70.000   110.000  22.530   2.179 ! UB angle

DIHEDRALS
!
C    NH1  CT1  CT2      0.2000  1     0.00
C    NH1  CT1  CT2      0.3000  3     0.00
X    C    NH1  X        2.5000  2   180.00 ! wildcard

IMPROPER
!
O    C    NH1  CT1   10.5000  0     0.00

NONBONDED nbxmod  5 atom cdiel fshift vatom vdistance vfswitch -
cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5
!
CT1    0.000000  -0.020000     2.275000   0.000000  -0.010000     1.900000 ! with 1-4
CT2    0.000000  -0.055000     2.175000 ! no 1-4
NH1    0.000000  -0.200000     1.850000
C      0.000000  -0.110000     2.000000
O      0.000000  -0.120000     1.700000
H      0.000000  -0.046000     0.224500

NBFIX
NH1    O       -0.154919   3.637000 ! test nbfix

END
"""

_STR_TEXT = """\
* Test CHARMM stream file
*

! Topology section (should be ignored by parameter parser)
read rtf card append
* Test topology
*
31 1

MASS  -1  OT   15.999 O
MASS  -1  HT    1.008 H

RESI TIP3  0.000
GROUP
ATOM OH2  OT  -0.834
ATOM H1   HT   0.417
BOND OH2 H1
END

! Parameter section
read para card flex append
*

BONDS
OT  HT   450.000     0.9572 ! water O-H
HT  HT     0.000     1.5139 ! water H-H SHAKE

ANGLES
HT  OT  HT   55.000   104.520 ! water angle

DIHEDRALS
X   OT  HT  X   0.0     1   0.0

NONBONDED nbxmod  5 atom cdiel fshift vatom vdistance vfswitch -
cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5
!
OT     0.000000  -0.152100     1.768200 ! TIP3P oxygen
HT     0.000000  -0.046000     0.224500 ! TIP3P hydrogen

NBFIX
OT  CT1  -0.120000   3.500000 ! test nbfix from stream

END
"""


class TestCharmmParamFilePrm(unittest.TestCase):
    """Tests for parsing a standalone .prm file (from string)."""

    @classmethod
    def setUpClass(cls):
        cls.p = CharmmParamFile.from_text(_PRM_TEXT)

    def test_bond_count(self):
        self.assertEqual(len(self.p.bonds), 5)

    def test_bond_types(self):
        bt = {(b.type1, b.type2) for b in self.p.bonds}
        self.assertIn(('CT1', 'CT2'), bt)
        self.assertIn(('C', 'O'), bt)

    def test_bond_values(self):
        b = next(b for b in self.p.bonds if b.type1 == 'CT1' and b.type2 == 'CT2')
        self.assertAlmostEqual(b.Kb, 222.5, places=1)
        self.assertAlmostEqual(b.b0, 1.538, places=3)

    def test_angle_count(self):
        self.assertEqual(len(self.p.angles), 5)

    def test_angle_urey_bradley(self):
        ub = next(a for a in self.p.angles if a.Kub is not None)
        self.assertAlmostEqual(ub.Kub, 22.53, places=2)
        self.assertAlmostEqual(ub.S0, 2.179, places=3)

    def test_angle_no_ub(self):
        no_ub = next(a for a in self.p.angles if a.Kub is None)
        self.assertIsNone(no_ub.Kub)
        self.assertIsNone(no_ub.S0)

    def test_dihedral_count(self):
        self.assertEqual(len(self.p.dihedrals), 3)

    def test_dihedral_wildcard(self):
        wc = next(d for d in self.p.dihedrals if d.type1 == 'X')
        self.assertEqual(wc.type4, 'X')
        self.assertAlmostEqual(wc.Kchi, 2.5, places=1)
        self.assertEqual(wc.n, 2)

    def test_improper_count(self):
        self.assertEqual(len(self.p.impropers), 1)

    def test_improper_values(self):
        imp = self.p.impropers[0]
        self.assertEqual(imp.type1, 'O')
        self.assertAlmostEqual(imp.Kpsi, 10.5, places=1)

    def test_nonbonded_count(self):
        self.assertEqual(len(self.p.nonbonded), 6)

    def test_nonbonded_with_14(self):
        nb = self.p.nonbonded['CT1']
        self.assertIsNotNone(nb.ignored14)
        self.assertAlmostEqual(nb.epsilon, -0.020, places=3)
        self.assertAlmostEqual(nb.Rmin_half, 2.275, places=3)
        self.assertAlmostEqual(nb.epsilon14, -0.010, places=3)

    def test_nonbonded_without_14(self):
        nb = self.p.nonbonded['CT2']
        self.assertIsNone(nb.ignored14)

    def test_nbfix_count(self):
        self.assertEqual(len(self.p.nbfix), 1)

    def test_nbfix_values(self):
        n = self.p.nbfix[0]
        self.assertEqual(n.type1, 'NH1')
        self.assertAlmostEqual(n.Emin, -0.154919, places=5)

    def test_no_cmap(self):
        self.assertEqual(len(self.p.cmaps), 0)


class TestCharmmParamFileStr(unittest.TestCase):
    """Tests for parsing parameter sections from a .str file."""

    @classmethod
    def setUpClass(cls):
        cls.s = CharmmParamFile.from_text(_STR_TEXT)

    def test_bond_count(self):
        self.assertEqual(len(self.s.bonds), 2)

    def test_angle_count(self):
        self.assertEqual(len(self.s.angles), 1)

    def test_dihedral_count(self):
        self.assertEqual(len(self.s.dihedrals), 1)

    def test_nonbonded_count(self):
        self.assertEqual(len(self.s.nonbonded), 2)
        self.assertIn('OT', self.s.nonbonded)
        self.assertIn('HT', self.s.nonbonded)

    def test_nbfix_count(self):
        self.assertEqual(len(self.s.nbfix), 1)

    def test_improper_count(self):
        self.assertEqual(len(self.s.impropers), 0)

    def test_no_topology_bleedover(self):
        """Atom types from the topology section (MASS lines, RESI blocks)
        must NOT pollute the parameter records."""
        # OT/HT bonds only come from the BONDS section inside 'read para...END'
        bond_types = {(b.type1, b.type2) for b in self.s.bonds}
        self.assertIn(('OT', 'HT'), bond_types)
        # The topology RESI records must not create spurious parameter entries
        self.assertNotIn('OH2', self.s.nonbonded)


class TestCharmmParamFileMerge(unittest.TestCase):
    """Tests for merging two CharmmParamFile instances."""

    @classmethod
    def setUpClass(cls):
        cls.combined = CharmmParamFile()
        cls.combined.merge(CharmmParamFile.from_text(_PRM_TEXT))
        cls.combined.merge(CharmmParamFile.from_text(_STR_TEXT))

    def test_bond_count(self):
        self.assertEqual(len(self.combined.bonds), 7)  # 5 + 2

    def test_nonbonded_merged(self):
        # PRM has 6 types, STR adds OT and HT
        self.assertIn('OT', self.combined.nonbonded)
        self.assertIn('HT', self.combined.nonbonded)
        self.assertIn('H', self.combined.nonbonded)  # from PRM

    def test_nbfix_count(self):
        self.assertEqual(len(self.combined.nbfix), 2)  # 1 + 1


class TestCharmmParamFileExtract(unittest.TestCase):
    """Tests for extract_for_atomtypes."""

    @classmethod
    def setUpClass(cls):
        combined = CharmmParamFile()
        combined.merge(CharmmParamFile.from_text(_PRM_TEXT))
        combined.merge(CharmmParamFile.from_text(_STR_TEXT))
        cls.atomtypes = {'CT1', 'CT2', 'NH1', 'C', 'O', 'H'}
        cls.minimal = combined.extract_for_atomtypes(cls.atomtypes)

    def test_bonds_filtered(self):
        for b in self.minimal.bonds:
            self.assertIn(b.type1, self.atomtypes)
            self.assertIn(b.type2, self.atomtypes)
        # OT-HT bond must be excluded
        bond_types = {(b.type1, b.type2) for b in self.minimal.bonds}
        self.assertNotIn(('OT', 'HT'), bond_types)

    def test_wildcard_dihedrals_included(self):
        # The X C NH1 X dihedral should survive (X matches anything)
        wc = [d for d in self.minimal.dihedrals if d.type1 == 'X']
        self.assertTrue(len(wc) > 0)

    def test_nonbonded_filtered(self):
        for t in self.minimal.nonbonded:
            self.assertIn(t, self.atomtypes)
        self.assertNotIn('OT', self.minimal.nonbonded)
        self.assertNotIn('HT', self.minimal.nonbonded)

    def test_nbfix_filtered(self):
        # NH1-O nbfix should survive; OT-CT1 should be excluded (OT not in set)
        for n in self.minimal.nbfix:
            self.assertTrue(n.type1 in self.atomtypes or n.type1 == 'X')
            self.assertTrue(n.type2 in self.atomtypes or n.type2 == 'X')
        nbfix_pairs = {(n.type1, n.type2) for n in self.minimal.nbfix}
        self.assertNotIn(('OT', 'CT1'), nbfix_pairs)


class TestCharmmParamFileMergeDeduplicate(unittest.TestCase):
    """Deduplication behaviour in merge().

    Key invariants
    --------------
    * True duplicates (same key) are collapsed to one entry (last wins).
    * Multi-term dihedrals — same quartet, different ``n`` — are preserved
      as distinct entries because CHARMM sums them.
    * Merging the same file twice must not double any count.
    """

    # File A: three dihedral terms for C-NH1-CT1-CT2 (n=1,2,3) plus a bond
    _FILE_A = """\
* File A
*

BONDS
CT1  CT2   222.500     1.5380

DIHEDRALS
C    NH1  CT1  CT2      0.2000  1     0.00
C    NH1  CT1  CT2      0.1000  2     0.00
C    NH1  CT1  CT2      0.3000  3     0.00

NONBONDED nbxmod  5 atom cdiel fshift vatom vdistance vfswitch -
cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5
CT1    0.000000  -0.020000     2.275000
CT2    0.000000  -0.055000     2.175000

END
"""

    # File B: overrides the n=1 term, adds a new n=5 term, updates CT2 nonbonded
    _FILE_B = """\
* File B
*

BONDS
CT1  CT2   250.000     1.5200

DIHEDRALS
C    NH1  CT1  CT2      0.9000  1     0.00 ! overrides A's n=1
C    NH1  CT1  CT2      0.5000  5     0.00 ! new term

NONBONDED nbxmod  5 atom cdiel fshift vatom vdistance vfswitch -
cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5
CT2    0.000000  -0.999000     2.175000 ! overrides A's CT2

END
"""

    def setUp(self):
        self.a = CharmmParamFile.from_text(self._FILE_A)
        self.b = CharmmParamFile.from_text(self._FILE_B)

    def _quartet_terms(self, prm, t1, t2, t3, t4):
        """Return all dihedral entries for a given atom-type quartet (either orientation)."""
        fwd = (t1, t2, t3, t4)
        rev = (t4, t3, t2, t1)
        return [d for d in prm.dihedrals if (d.type1, d.type2, d.type3, d.type4) in (fwd, rev)]

    # -- Double-merge idempotency -----------------------------------------

    def test_double_merge_bond_count(self):
        """Merging the same file twice must not double the bond count."""
        once = CharmmParamFile()
        once.merge(self.a)
        twice = CharmmParamFile()
        twice.merge(self.a)
        twice.merge(self.a)
        self.assertEqual(len(once.bonds), len(twice.bonds))

    def test_double_merge_dihedral_count(self):
        """Merging the same file twice must not double the dihedral count."""
        once = CharmmParamFile()
        once.merge(self.a)
        twice = CharmmParamFile()
        twice.merge(self.a)
        twice.merge(self.a)
        self.assertEqual(len(once.dihedrals), len(twice.dihedrals))

    # -- Multi-term summation preservation --------------------------------

    def test_multiterm_dihedrals_preserved(self):
        """All three n-values for the C-NH1-CT1-CT2 quartet must survive merge."""
        combined = CharmmParamFile()
        combined.merge(self.a)
        terms = self._quartet_terms(combined, 'C', 'NH1', 'CT1', 'CT2')
        ns = {d.n for d in terms}
        self.assertEqual(ns, {1, 2, 3})

    # -- True-duplicate deduplication (last wins) --------------------------

    def test_bond_last_wins(self):
        """When the same bond appears in two files, the second value wins."""
        combined = CharmmParamFile()
        combined.merge(self.a)
        combined.merge(self.b)
        ct1ct2 = next(b for b in combined.bonds
                      if set([b.type1, b.type2]) == {'CT1', 'CT2'})
        self.assertAlmostEqual(ct1ct2.Kb, 250.0, places=1)
        self.assertEqual(len(combined.bonds), 1)

    def test_dihedral_same_n_last_wins(self):
        """Same quartet + same n from two files: only one entry, second Kchi wins."""
        combined = CharmmParamFile()
        combined.merge(self.a)
        combined.merge(self.b)
        terms = self._quartet_terms(combined, 'C', 'NH1', 'CT1', 'CT2')
        n1_terms = [d for d in terms if d.n == 1]
        self.assertEqual(len(n1_terms), 1)
        self.assertAlmostEqual(n1_terms[0].Kchi, 0.9, places=4)

    def test_dihedral_new_n_added(self):
        """A new n value from file B is added alongside existing terms."""
        combined = CharmmParamFile()
        combined.merge(self.a)
        combined.merge(self.b)
        terms = self._quartet_terms(combined, 'C', 'NH1', 'CT1', 'CT2')
        ns = {d.n for d in terms}
        self.assertEqual(ns, {1, 2, 3, 5})

    def test_dihedral_total_count_after_merge(self):
        """After merging A (3 terms) and B (2 terms, 1 overlap): 4 unique terms."""
        combined = CharmmParamFile()
        combined.merge(self.a)
        combined.merge(self.b)
        terms = self._quartet_terms(combined, 'C', 'NH1', 'CT1', 'CT2')
        self.assertEqual(len(terms), 4)

    def test_nonbonded_last_wins(self):
        """Nonbonded entry overridden by file B: CT2 epsilon should be -0.999."""
        combined = CharmmParamFile()
        combined.merge(self.a)
        combined.merge(self.b)
        self.assertAlmostEqual(combined.nonbonded['CT2'].epsilon, -0.999, places=3)


class TestCharmmParamFileRoundTrip(unittest.TestCase):
    """Tests for write() / from_file() round-trip."""

    def _round_trip(self, text: str, outfile: str):
        original = CharmmParamFile.from_text(text)
        original.write(outfile)
        reread = CharmmParamFile.from_file(outfile)
        return original, reread

    def test_prm_roundtrip_counts(self):
        original, reread = self._round_trip(_PRM_TEXT, 'test_rt.prm')
        self.assertEqual(len(original.bonds), len(reread.bonds))
        self.assertEqual(len(original.angles), len(reread.angles))
        self.assertEqual(len(original.dihedrals), len(reread.dihedrals))
        self.assertEqual(len(original.impropers), len(reread.impropers))
        self.assertEqual(len(original.nonbonded), len(reread.nonbonded))
        self.assertEqual(len(original.nbfix), len(reread.nbfix))

    def test_prm_roundtrip_bond_values(self):
        original, reread = self._round_trip(_PRM_TEXT, 'test_rt2.prm')
        for b1, b2 in zip(
            sorted(original.bonds, key=lambda b: (b.type1, b.type2)),
            sorted(reread.bonds, key=lambda b: (b.type1, b.type2)),
        ):
            self.assertEqual(b1.type1, b2.type1)
            self.assertEqual(b1.type2, b2.type2)
            self.assertAlmostEqual(b1.Kb, b2.Kb, places=2)
            self.assertAlmostEqual(b1.b0, b2.b0, places=3)

    def test_prm_roundtrip_nonbonded_values(self):
        original, reread = self._round_trip(_PRM_TEXT, 'test_rt3.prm')
        for t in original.nonbonded:
            self.assertIn(t, reread.nonbonded)
            self.assertAlmostEqual(
                original.nonbonded[t].epsilon, reread.nonbonded[t].epsilon, places=5
            )
            self.assertAlmostEqual(
                original.nonbonded[t].Rmin_half, reread.nonbonded[t].Rmin_half, places=5
            )

    def test_str_roundtrip_counts(self):
        """Ensure round-trip from .str source produces a valid .prm."""
        original, reread = self._round_trip(_STR_TEXT, 'test_str_rt.prm')
        self.assertEqual(len(original.bonds), len(reread.bonds))
        self.assertEqual(len(original.nonbonded), len(reread.nonbonded))


CASE_PRM = """* case test
*

BONDS
CA   ON2b   250.0   1.40

ANGLES
CA   ON2b P     90.0   120.0  20.  2.30
ON3  P    ON2b  98.9   103.0
CA   CA   CA   100.0   120.0

DIHEDRALS
x    CA   ON2b x      1.0  2  180.0

NONBONDED
ON2b  0.0  -0.1521  1.77
CA    0.0  -0.0700  1.99

END
"""


class TestAtomTypeMatchingIsCaseInsensitive(unittest.TestCase):
    """
    CHARMM atom types are case-insensitive and the shipped release relies on it: the phenol-
    phosphate angles are written ``ON2b`` while the ``MASS`` record -- and so the PSF psfgen
    writes -- says ``ON2B``.  Matching case-sensitively silently dropped those records from the
    consolidated parameter file, whose counts stay self-consistent, and NAMD then failed far
    away with ``UNABLE TO FIND ANGLE PARAMETERS``.  Phosphotyrosine was unusable because of it.
    """

    def setUp(self):
        import tempfile
        self.tmp = tempfile.mkdtemp()
        self.path = os.path.join(self.tmp, 'case.prm')
        with open(self.path, 'w') as f:
            f.write(CASE_PRM)
        self.p = CharmmParamFile.from_file(self.path)

    def test_a_psf_uppercase_type_matches_a_lowercase_parameter_record(self):
        # the PSF carries ON2B; the file writes ON2b
        out = self.p.extract_for_atomtypes({'CA', 'ON2B', 'P', 'ON3'})
        self.assertEqual(len(out.angles), 3, 'the ON2b angles were dropped')
        self.assertEqual(len(out.bonds), 1)

    def test_the_nonbonded_entry_is_kept_too(self):
        out = self.p.extract_for_atomtypes({'CA', 'ON2B', 'P', 'ON3'})
        self.assertEqual(len(out.nonbonded), 2)

    def test_a_lowercase_wildcard_is_still_a_wildcard(self):
        # `x` appears lowercase in the shipped force field; a `t == 'X'` test reads it as a
        # real atom type that nothing can ever match, dropping the record
        out = self.p.extract_for_atomtypes({'CA', 'ON2B'})
        self.assertEqual(len(out.dihedrals), 1, 'the lowercase-wildcard dihedral was dropped')

    def test_an_absent_type_still_filters_its_records_out(self):
        # the fix must not turn the filter into a pass-through
        out = self.p.extract_for_atomtypes({'CA'})
        self.assertEqual(len(out.angles), 1)          # only CA CA CA survives
        self.assertEqual(len(out.bonds), 0)
        self.assertEqual(len(out.nonbonded), 1)

    def test_nonbonded_records_differing_only_in_case_are_one_type(self):
        # every other section's merge key is upper-cased; the nonbonded dict was keyed by the
        # file's spelling, so ON2b and ON2B survived a merge as two records for one type
        other = CharmmParamFile.from_text(
            'NONBONDED nbxmod  5 atom cdiel fshift vatom vdistance vfswitch -\n'
            'cutnb 14.0 ctofnb 12.0 ctonnb 10.0 eps 1.0 e14fac 1.0 wmin 1.5\n'
            'ON2B  0.0  -0.2000  1.80\n\nEND\n')
        combined = CharmmParamFile()
        combined.merge(self.p)
        combined.merge(other)
        on2 = [nb for nb in combined.nonbonded.values() if nb.atomtype.upper() == 'ON2B']
        self.assertEqual(len(on2), 1)
        self.assertAlmostEqual(on2[0].epsilon, -0.2, places=4)   # last wins
        self.assertIn('ON2B', combined.nonbonded)

    def test_nonbonded_is_looked_up_by_the_upper_cased_type(self):
        self.assertIn('ON2B', self.p.nonbonded)
        self.assertEqual(self.p.nonbonded['ON2B'].atomtype, 'ON2b')   # written as spelled


class TestShippedFilesRoundTripExactly(unittest.TestCase):
    """Writing a parameter set and reading it back must not change one value.

    The consolidated `_minimal.prm` every NAMD run reads is written by `CharmmParamFile.write`,
    which used fixed decimals: CMAP at 2 (1,852 Pro/Gly entries in par_all36m_prot.prm changed),
    dihedral Kchi at 4 (CGenFF has 5).  Checked against the real release files, every field.
    """

    FILES = ('toppar/par_all36m_prot.prm', 'toppar/par_all36_cgenff.prm', 'toppar/par_all36_lipid.prm')

    @staticmethod
    def _records(p):
        from dataclasses import astuple
        return {sec: [astuple(r)[:-1] if hasattr(r, 'comment') else astuple(r) for r in recs]
                for sec, recs in (('bonds', p.bonds), ('angles', p.angles),
                                  ('dihedrals', p.dihedrals), ('impropers', p.impropers),
                                  ('nbfix', p.nbfix), ('cmaps', p.cmaps),
                                  ('nonbonded', list(p.nonbonded.values())))}

    def test_release_files_round_trip(self):
        import tarfile, tempfile
        from importlib import resources
        tgz = resources.files('pestifer') / 'resources' / 'charmmff' / 'feb26' / 'toppar_c36_feb26.tgz'
        with tarfile.open(str(tgz)) as tf, tempfile.TemporaryDirectory() as d:
            for member in self.FILES:
                text = tf.extractfile(member).read().decode(errors='replace')
                original = CharmmParamFile.from_text(text)
                out = os.path.join(d, 'rt.prm')
                original.write(out)
                reread = CharmmParamFile.from_file(out)
                a, b = self._records(original), self._records(reread)
                for sec in a:
                    self.assertEqual(len(a[sec]), len(b[sec]), f'{member} {sec}')
                    bad = [(x, y) for x, y in zip(a[sec], b[sec]) if x != y]
                    self.assertEqual(bad[:3], [], f'{member} {sec}: {len(bad)} records changed')
                self.assertGreater(len(original.cmaps) + len(original.dihedrals), 0)
