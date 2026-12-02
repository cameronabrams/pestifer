# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""Unit tests for the ``ring_check`` task's decision logic.

``test_ringcheck.py`` covers the detector -- whether a bond actually threads a ring -- against real
coordinates.  This file covers what the *task* does once it has a list of piercings: which ones it
tries to rotate free, which it deletes, which it refuses to proceed past, and in what order it
tries the rotation strategies.

Those decisions are consequential and none of them is visible in the output when they go wrong.
Deleting the wrong residue silently changes the system's composition; classifying a fixable
piercing as fatal aborts a build that had a way forward; and classifying a fatal one as fixable
hands the next stage a threaded structure that RATTLE-fails minutes later with an unrelated-looking
error.

No VMD or NAMD: the detector and the rotation trials are stubbed, and what is asserted is the
routing and the delete set.
"""

import os
import tempfile
import unittest
from unittest import mock

import numpy as np

from pestifer.core.errors import PestiferBuildError
from pestifer.tasks.ringcheck import RingCheckTask


def _side(segtype, segname='A', resid=42, resname=None, **extra):
    d = {'segtype': segtype, 'segname': segname, 'resid': resid}
    if resname is not None:
        d['resname'] = resname
    d.update(extra)
    return d


def _piercing(piercee, piercer):
    return {'piercee': piercee, 'piercer': piercer}


def _task(**specs):
    t = RingCheckTask.__new__(RingCheckTask)
    t.taskname = 'ring_check'
    t.basename = 'test'
    t.specs = dict(specs)
    # __new__ skips BaseTask.__init__, so anything do() touches on `self` has to be set here.
    # `outcome` is one of them: do() records piercings_initial/rotations/piercings_remaining so
    # a caller can tell whether the pass MOVED anything without parsing INFO logs.
    t.outcome = {}
    return t


# --- reporting -------------------------------------------------------------------------------------

class TestFormatting(unittest.TestCase):
    """Every piercing message names both partners; a report that says only "a ring was pierced"
    is not actionable."""

    def test_a_side_is_named_by_residue_and_position(self):
        self.assertEqual(RingCheckTask._fmt(_side('protein', 'A', 42, 'TYR')), 'TYR A-42')

    def test_a_missing_resname_does_not_break_the_message(self):
        self.assertEqual(RingCheckTask._fmt(_side('lipid', 'M', 7)), '? M-7')

    def test_the_report_names_both_partners_and_the_piercer_segtype(self):
        t = _task()
        lines = []
        t._report([_piercing(_side('protein', 'A', 42, 'TYR'),
                             _side('glycan', 'G1', 3, 'BGLC'))], lines.append)
        self.assertEqual(len(lines), 1)
        self.assertIn('TYR A-42', lines[0])
        self.assertIn('BGLC G1-3', lines[0])
        self.assertIn('glycan', lines[0])

    def test_every_piercing_is_reported(self):
        t = _task()
        lines = []
        t._report([_piercing(_side('lipid'), _side('lipid'))] * 3, lines.append)
        self.assertEqual(len(lines), 3)


# --- what can be rotated free ------------------------------------------------------------------------

class TestRotatable(unittest.TestCase):
    """Which piercings have a rotation worth trying.

    Getting this wrong in either direction is costly: a false negative aborts a build that could
    have been fixed, and a false positive spends the rotation search on something that cannot move
    and then reports failure anyway.
    """

    def test_an_aromatic_side_chain_ring_can_be_rotated(self):
        for resname in ('PHE', 'TYR', 'TRP', 'HIS', 'HSD', 'HSE', 'HSP'):
            with self.subTest(resname=resname):
                p = _piercing(_side('protein', resname=resname), _side('lipid'))
                self.assertTrue(RingCheckTask._rotatable(p))

    def test_a_non_aromatic_protein_ring_speared_by_a_lipid_is_not_rotatable(self):
        """Proline's ring is rigid and a lipid bond carries no glycan pendant to swing."""
        p = _piercing(_side('protein', resname='PRO'), _side('lipid'))
        self.assertFalse(RingCheckTask._rotatable(p))

    def test_a_rigid_ring_speared_by_a_glycan_bond_can_be_rotated(self):
        """The ring cannot move, but the glycan pendant carrying the offending bond can."""
        p = _piercing(_side('protein', resname='PRO'),
                      _side('glycan', bond_serials=[10, 11]))
        self.assertTrue(RingCheckTask._rotatable(p))

    def test_a_glycan_piercer_without_a_bond_offers_nothing_to_rotate(self):
        p = _piercing(_side('protein', resname='PRO'), _side('glycan'))
        self.assertFalse(RingCheckTask._rotatable(p))

    def test_a_glycan_ring_speared_by_a_protein_side_chain_is_rotatable_either_way(self):
        p = _piercing(_side('glycan', ring_serials=[1, 2, 3]), _side('protein'))
        self.assertTrue(RingCheckTask._rotatable(p))
        p = _piercing(_side('glycan'), _side('protein', bond_serials=[4, 5]))
        self.assertTrue(RingCheckTask._rotatable(p))

    def test_a_lipid_ring_is_not_rotated(self):
        """A sterol ring speared by a tail is resolved by deletion, not rotation."""
        p = _piercing(_side('lipid', resname='CHL1'), _side('lipid'))
        self.assertFalse(RingCheckTask._rotatable(p))


# --- the task's decision tree --------------------------------------------------------------------------

class _DoCase(unittest.TestCase):
    """Drives ``do()`` with the detector and the rotation search stubbed."""

    def _run(self, piercings, *, after_rotation=None, rotation_fails=None, script_result=0, **specs):
        specs.setdefault('segtypes', ['lipid', 'glycan', 'protein'])
        t = _task(**specs)
        state = mock.Mock()
        state.psf.name, state.pdb.name = 'in.psf', 'in.pdb'
        state.xsc = None
        t.get_current_artifact = lambda k: state
        t.next_basename = mock.Mock()
        t.register = mock.Mock()
        t._cleanup_declash_scratch = mock.Mock()
        self.scripter = mock.Mock()
        self.scripter.runscript.return_value = script_result
        t.get_scripter = mock.Mock(return_value=self.scripter)

        # `_resolve_by_rotation` returns (fixed_pdb_or_None, UNRESOLVED_LIST).  It used to
        # return the first failure alone and discard every rotation already applied; it now
        # keeps partial progress, so the second element is a list.
        if rotation_fails is not None:
            fails = rotation_fails if isinstance(rotation_fails, list) else [rotation_fails]
            t._resolve_by_rotation = mock.Mock(return_value=(None, fails))
        else:
            t._resolve_by_rotation = mock.Mock(return_value=('fixed.pdb', []))

        # first call returns the initial list; a second (post-rotation) call returns whatever
        # the rotation left behind
        rounds = [list(piercings)]
        if after_rotation is not None:
            rounds.append(list(after_rotation))
        self.checks = []

        def fake_ring_check(psf, pdb, xsc, **kw):
            self.checks.append(kw)
            return rounds.pop(0) if rounds else []

        # assigned before do() so a test that expects an abort can still inspect the task
        self.task = t
        with mock.patch('pestifer.tasks.ringcheck.ring_check', side_effect=fake_ring_check), \
             mock.patch('pestifer.tasks.ringcheck.shutil.copy'):
            self.result = t.do()
        return t

    def _delatom_lines(self):
        return [c.args[0] for c in self.scripter.addline.call_args_list
                if c.args and c.args[0].startswith('delatom')]


class TestNothingToDo(_DoCase):

    def test_a_clean_structure_passes(self):
        self._run([])
        self.assertEqual(self.result, 0)
        self.task.register.assert_not_called()

    def test_an_empty_segtypes_list_is_a_hard_error(self):
        """It used to warn and return 0 -- a `ring_check` that checked nothing and reported
        success, which is the silent-no-op shape this repository keeps a list of.

        A threaded ring is a topologically wrong molecule that no later dynamics can undo, so a
        check configured to look at nothing is a configuration error.  `segtypes` now defaults to
        all three, so an empty list is only reachable by writing `segtypes: []` deliberately."""
        from pestifer.core.errors import PestiferBuildError
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([_piercing(_side('lipid'), _side('lipid'))], segtypes=[])
        self.assertIn('check nothing', str(cm.exception))
        self.assertEqual(self.checks, [], 'the detector should not have run at all')


class TestRotationPath(_DoCase):

    AROMATIC = _piercing(_side('protein', 'A', 42, 'TYR'), _side('lipid', 'M', 7))

    def test_a_rotatable_piercing_is_sent_to_the_rotation_search(self):
        t = self._run([self.AROMATIC], after_rotation=[])
        t._resolve_by_rotation.assert_called_once()
        self.assertEqual(self.result, 0)

    def test_a_successful_rotation_keeps_the_psf_and_registers_a_new_pdb(self):
        """A rotation moves coordinates only; re-running psfgen would be both wasteful and a
        chance to change the topology."""
        t = self._run([self.AROMATIC], after_rotation=[])
        t.register.assert_called_once()
        registered = t.register.call_args.args[0]
        self.assertIs(registered['psf'], t.get_current_artifact('state').psf)

    def test_the_structure_is_re_checked_after_rotating(self):
        """The rotation is only believed if the detector agrees afterwards."""
        self._run([self.AROMATIC], after_rotation=[])
        self.assertEqual(len(self.checks), 2)

    def test_scratch_from_the_rotation_search_is_cleaned_up_on_success(self):
        t = self._run([self.AROMATIC], after_rotation=[])
        t._cleanup_declash_scratch.assert_called_once()

    def test_an_unresolvable_rotation_aborts_with_both_partners_named(self):
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([self.AROMATIC], rotation_fails=self.AROMATIC)
        msg = str(cm.exception)
        self.assertIn('TYR A-42', msg)
        self.assertIn('? M-7', msg)
        # the remedy is no longer a manual rotation: such a piercing means the embed clash
        # test did not delete what it should have, so the message names that instead
        self.assertIn('bilayer_embed', msg, 'the error should name the cause')

    def test_scratch_is_kept_when_the_rotation_fails(self):
        """The trial PDBs are the evidence for debugging why nothing cleared it."""
        with self.assertRaises(PestiferBuildError):
            self._run([self.AROMATIC], rotation_fails=self.AROMATIC)
        self.task._cleanup_declash_scratch.assert_not_called()


class TestFatalPiercings(_DoCase):
    """A protein or glycan ring that no rotation cleared cannot be resolved by deletion -- you
    cannot drop a residue out of a chain -- so the build stops."""

    def test_an_unrotatable_protein_ring_is_fatal(self):
        p = _piercing(_side('protein', resname='PRO'), _side('lipid'))
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([p])
        self.assertIn('protein/glycan', str(cm.exception))

    def test_an_unrotatable_glycan_ring_is_fatal(self):
        p = _piercing(_side('glycan'), _side('lipid'))
        with self.assertRaises(PestiferBuildError):
            self._run([p])

    def test_a_piercing_that_survives_rotation_is_fatal(self):
        rot = _piercing(_side('protein', resname='TYR'), _side('lipid'))
        still = _piercing(_side('protein', resname='PRO'), _side('lipid'))
        with self.assertRaises(PestiferBuildError):
            self._run([rot], after_rotation=[still])

    def test_the_error_suggests_a_rebuild(self):
        p = _piercing(_side('glycan'), _side('lipid'))
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([p])
        msg = str(cm.exception)
        # the remedy changed: such a piercing cannot survive a working embed clash test, so
        # the message names that test rather than suggesting a rebuild or a manual rotation
        self.assertIn('bilayer_embed', msg)
        self.assertIn('glycans', msg)


class TestLipidDeletion(_DoCase):
    """A lipid ring speared by a tail is resolved by deleting a lipid, which changes the system's
    composition -- so which residues go is worth pinning exactly."""

    PIERCING = _piercing(_side('lipid', 'MEMB', 10, 'CHL1'),
                         _side('lipid', 'MEMB', 20, 'POPC'))

    def test_piercee_deletes_the_pierced_lipid(self):
        self._run([self.PIERCING], delete='piercee')
        self.assertEqual(self._delatom_lines(), ['delatom MEMB 10'])

    def test_without_a_delete_setting_nothing_is_deleted(self):
        """The schema default is `none`, and the code's own fallback must agree: it used to be
        `piercee`, a default no real build could see and the old version of the test above
        asserted as if one could."""
        with self.assertRaises(PestiferBuildError):
            self._run([self.PIERCING])
        self.assertEqual(self._delatom_lines(), [])

    def test_the_piercer_can_be_deleted_instead(self):
        self._run([self.PIERCING], delete='piercer')
        self.assertEqual(self._delatom_lines(), ['delatom MEMB 20'])

    def test_both_removes_the_pair(self):
        """A tail threaded through a sterol ring contorts *both* lipids, so removing only one can
        leave the other in a pose that RATTLE-fails at the first dynamics step."""
        self._run([self.PIERCING], delete='both')
        self.assertEqual(sorted(self._delatom_lines()),
                         ['delatom MEMB 10', 'delatom MEMB 20'])

    def test_a_lipid_ring_pierced_by_protein_is_fatal_not_deleted(self):
        """It used to delete the lipid (and never the protein bond, which cannot be dropped).
        A lipid ring threaded by a protein bond can only have been made at the embed, and
        cannot survive a working clash test -- the threading puts a bond atom ~1.6 A from a
        ring atom against a 2.89 A deletion threshold.  So it is a report about the clash test,
        and deleting the lipid would hide it."""
        p = _piercing(_side('lipid', 'MEMB', 10), _side('protein', 'A', 5))
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([p], delete='both')
        self.assertIn('bilayer_embed', str(cm.exception))
        self.assertEqual(self._delatom_lines(), [], 'a lipid was deleted instead of reporting')

    def test_delete_none_refuses_to_proceed(self):
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([self.PIERCING], delete='none')
        msg = str(cm.exception)
        self.assertIn('delete is none', msg)
        # the setting it names must be one the user can reach, including from the checks
        # make_membrane_system splices in, which no `delete:` key reaches
        self.assertIn('bilayer.ring_check_delete', msg)

    def test_a_failed_deletion_script_stops_the_build(self):
        """Its result was unchecked, so a failed delatom script re-registered a state whose
        files were never written and the task reported success."""
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([self.PIERCING], delete='piercee', script_result=1)
        self.assertIn('failed', str(cm.exception))
        self.task.register.assert_not_called()

    def test_a_residue_named_twice_is_deleted_once(self):
        two = [self.PIERCING, self.PIERCING]
        self._run(two, delete='piercee')
        self.assertEqual(self._delatom_lines(), ['delatom MEMB 10'])

    def test_the_deletion_is_a_warning_and_is_recorded(self):
        """A deletion changes the composition asked for.  At INFO an earlier build lost about
        30 cholesterols without anything above INFO saying so."""
        with self.assertLogs('pestifer.tasks.ringcheck', level='WARNING') as cm:
            t = self._run([self.PIERCING], delete='piercee')
        self.assertIn('Deleting', ''.join(cm.output))
        self.assertEqual(t.outcome.get('deleted'), 1)
        self.assertEqual(t.outcome.get('deleted_residues'), ['MEMB:10'])

    def test_deleting_rewrites_the_topology(self):
        """Unlike a rotation, a deletion changes the PSF, so both files are re-registered."""
        t = self._run([self.PIERCING], delete='piercee')
        registered = t.register.call_args_list[0].args[0]
        self.assertIn('psf', registered)
        self.assertIn('pdb', registered)
        self.scripter.runscript.assert_called_once()


class TestDetectorArguments(_DoCase):

    def test_the_configured_cutoff_and_ring_size_reach_the_detector(self):
        self._run([], cutoff=4.0, max_ring_size=6)
        self.assertEqual(self.checks[0]['cutoff'], 4.0)
        self.assertEqual(self.checks[0]['max_ring_size'], 6)

    def test_the_defaults_are_the_documented_ones(self):
        """The code's fallbacks are the schema's defaults (cutoff fell back to 3.5 against a
        documented 4.0 until 2026-12-02)."""
        import yaml
        from importlib.resources import files as pkg_files
        base = yaml.safe_load(open(str(pkg_files('pestifer.schema').joinpath('base.yaml'))))
        tasks = next(a for a in base['attributes'] if a['name'] == 'tasks')
        ring_check = next(a for a in tasks['attributes'] if a['name'] == 'ring_check')
        defaults = {a['name']: a.get('default') for a in ring_check['attributes']}
        self._run([])
        self.assertEqual(self.checks[0]['cutoff'], defaults['cutoff'])
        self.assertEqual(self.checks[0]['max_ring_size'], defaults['max_ring_size'])

    def test_the_requested_segtypes_reach_the_detector(self):
        self._run([], segtypes=['lipid'])
        self.assertEqual(self.checks[0]['segtypes'], ['lipid'])


# --- side-chain rotation scoring -----------------------------------------------------------------------

class TestTrySidechain(unittest.TestCase):
    """Choosing among side-chain rotations that clear the ring.

    Any rotation that un-threads the ring is a candidate, but they are not equivalent: swinging a
    tyrosine free of one ring can bury it in something else.  So candidates are scored by the new
    heavy-atom clashes they introduce and the cheapest wins, with a clash-free one ending the
    search immediately -- the trials are the expensive part.
    """

    def setUp(self):
        self._cwd = os.getcwd()
        self._tmp = tempfile.TemporaryDirectory()
        os.chdir(self._tmp.name)
        self.addCleanup(self._tmp.cleanup)
        self.addCleanup(os.chdir, self._cwd)

    def _try(self, *, clears=(), clashes=None, written=None, overlaps=None):
        """``clears`` names the candidate files that un-thread the ring; ``clashes`` maps a
        candidate to its new-clash count at the RANKING cutoff (2.0 A); ``overlaps`` maps a
        candidate to its count at the HARD cutoff (1.2 A), which is an eligibility filter --
        anything with a hard contact is rejected outright rather than ranked."""
        clashes = clashes or {}
        overlaps = overlaps or {}
        t = _task()
        self.written = []

        def fake_write(psf, pdb, seg, resid, chi, degrees, prefix):
            self.written.append(chi)
            for deg in degrees:
                name = f'{prefix}_{deg}.pdb'
                if written is None or name in written:
                    open(name, 'w').close()

        t._write_sidechain_candidates = fake_write

        checker = mock.Mock()
        self.loaded = []

        def load_coords(path):
            self.loaded.append(path)
            return np.zeros((3, 3))

        checker.load_coords.side_effect = load_coords
        # check_coords returns truthy while still pierced
        checker.check_coords.side_effect = lambda coords, box, targets: (
            [] if self.loaded[-1] in clears else ['still pierced'])
        # CUTOFF-AWARE.  The resolver asks twice: once at the hard overlap threshold, as an
        # eligibility filter, and once at the softer ranking cutoff.  A stub that answers both
        # the same makes every candidate ineligible and the ranking tests fail for the wrong
        # reason -- which is exactly what happened when the filter was added.
        from pestifer.psfutil.ring_resolve import HARD_OVERLAP

        def _clash(coords, moved, cutoff=2.0, **kw):
            name = self.loaded[-1]
            return overlaps.get(name, 0) if cutoff == HARD_OVERLAP else clashes.get(name, 0)

        checker.clash_count.side_effect = _clash

        return t._try_sidechain(checker, 'in.psf', 'in.pdb', np.ones((3, 3)), None, None,
                                'A', 42, 'TYR', ('A', 42), 'pfx')

    def test_no_rotation_clearing_the_ring_yields_nothing(self):
        self.assertIsNone(self._try(clears=()))

    def test_chi2_is_tried_before_chi1(self):
        """chi2 swings the ring itself; chi1 moves the whole side chain and disturbs more."""
        self._try(clears=())
        self.assertEqual(self.written, [2, 1])

    def test_a_clearing_rotation_is_returned(self):
        got = self._try(clears={'pfx-chi2_180.pdb'})
        self.assertEqual(got, 'pfx-chi2_180.pdb')

    def test_a_clash_free_candidate_ends_the_search(self):
        self._try(clears={'pfx-chi2_180.pdb'}, clashes={'pfx-chi2_180.pdb': 0})
        self.assertEqual(self.written, [2], 'chi1 should not have been attempted')
        self.assertEqual(len(self.loaded), 1, 'no further candidates should be loaded')

    def test_the_candidate_with_the_fewest_new_clashes_wins(self):
        got = self._try(clears={'pfx-chi2_180.pdb', 'pfx-chi2_120.pdb', 'pfx-chi2_240.pdb'},
                        clashes={'pfx-chi2_180.pdb': 5, 'pfx-chi2_120.pdb': 2,
                                 'pfx-chi2_240.pdb': 9})
        self.assertEqual(got, 'pfx-chi2_120.pdb')


    def test_a_pose_that_creates_a_steric_overlap_is_rejected_not_ranked(self):
        """"Fewest clashes wins" is not "few clashes": with no eligibility filter the resolver
        kept the least bad pose and handed it on.  Measured on an example-17 patchB, accepted
        rotations scored 3, 3, 3, 4, 0, 2, 21 and 7 new contacts and left two heavy atoms
        0.334 A apart -- which the pre-flight steric gate then refused, after the chance to try
        another hinge was gone."""
        got = self._try(clears={'pfx-chi2_120.pdb', 'pfx-chi2_180.pdb'},
                        clashes={'pfx-chi2_120.pdb': 2, 'pfx-chi2_180.pdb': 9},
                        overlaps={'pfx-chi2_120.pdb': 1})
        self.assertEqual(got, 'pfx-chi2_180.pdb',
                         'the lower-ranked but overlap-free pose should win')

    def test_all_poses_overlapping_means_no_resolution(self):
        """Better to report that rotation could not clear it than to pass on a structure the
        steric gate will refuse anyway."""
        got = self._try(clears={'pfx-chi2_120.pdb'},
                        clashes={'pfx-chi2_120.pdb': 0},
                        overlaps={'pfx-chi2_120.pdb': 3})
        self.assertIsNone(got)

    def test_the_search_continues_into_chi1_when_chi2_only_offers_clashy_poses(self):
        got = self._try(clears={'pfx-chi2_180.pdb', 'pfx-chi1_120.pdb'},
                        clashes={'pfx-chi2_180.pdb': 4, 'pfx-chi1_120.pdb': 0})
        self.assertEqual(self.written, [2, 1])
        self.assertEqual(got, 'pfx-chi1_120.pdb')

    def test_a_candidate_that_was_not_written_is_skipped(self):
        """A rotation the writer could not produce is absent, not empty."""
        got = self._try(clears={'pfx-chi2_120.pdb'}, written={'pfx-chi2_120.pdb'})
        self.assertEqual(got, 'pfx-chi2_120.pdb')
        self.assertEqual(self.loaded, ['pfx-chi2_120.pdb'])

    def test_the_accepted_rotation_is_announced(self):
        with self.assertLogs('pestifer.tasks.ringcheck', level='INFO') as cm:
            self._try(clears={'pfx-chi2_180.pdb'}, clashes={'pfx-chi2_180.pdb': 0})
        out = ''.join(cm.output)
        self.assertIn('TYR A-42', out)
        self.assertIn('chi2', out)


class TestSidechainSerials(unittest.TestCase):
    """Which atoms move when a side chain is rotated: everything that is not backbone."""

    @staticmethod
    def _atom(segname, resid, atomname):
        a = mock.Mock()
        a.segname, a.atomname = segname, atomname
        a.serial = hash((segname, resid, atomname)) % 10000
        a.resid = mock.Mock(resid=resid)
        return a

    def _serials(self, atoms, segname='A', resid=42):
        checker = mock.Mock()
        checker._atoms = atoms
        return RingCheckTask._sidechain_serials(checker, segname, resid)

    def test_backbone_atoms_are_excluded(self):
        atoms = [self._atom('A', 42, n) for n in ('N', 'CA', 'C', 'O', 'CB', 'CG')]
        got = self._serials(atoms)
        self.assertEqual(len(got), 2, 'only CB and CG are side chain')

    def test_other_residues_are_excluded(self):
        atoms = [self._atom('A', 42, 'CB'), self._atom('A', 43, 'CB')]
        self.assertEqual(len(self._serials(atoms)), 1)

    def test_other_segments_are_excluded(self):
        atoms = [self._atom('A', 42, 'CB'), self._atom('B', 42, 'CB')]
        self.assertEqual(len(self._serials(atoms)), 1)

    def test_the_resid_comparison_survives_a_type_mismatch(self):
        """Resids arrive as ints from one source and strings from another; comparing them
        directly would quietly select nothing."""
        atoms = [self._atom('A', '42', 'CB')]
        self.assertEqual(len(self._serials(atoms, resid=42)), 1)


class TestGlycanPendantDelegation(unittest.TestCase):
    """The common case -- a rigid ring speared by a glycan bond -- hands the branch carrying that
    bond straight to the shared engine, the same one used at glycan graft time."""

    def test_the_piercing_bond_branch_is_handed_to_the_engine(self):
        t = _task()
        piercer = _side('glycan', bond_serials=[10, 11])
        with mock.patch('pestifer.tasks.ringcheck.try_glycan_pendant',
                        return_value='cand.pdb') as engine:
            got = t._try_glycan_pendant(mock.Mock(), 'in.pdb', None, None, piercer,
                                        ('A', 42), 'PRO A-42', 'pfx')
        self.assertEqual(got, 'cand.pdb')
        self.assertIs(engine.call_args.args[4], piercer)
        self.assertIn('pfx-glycan.pdb', engine.call_args.args)


class TestCleanupScratchIsBestEffort(unittest.TestCase):
    """The accepted pose is already registered, so a file that cannot be removed is untidy rather
    than a problem -- it must not take the build down after the piercing was successfully fixed."""

    def test_an_unremovable_file_does_not_raise(self):
        t = _task()
        t.taskname = 'ring_check'
        with mock.patch('pestifer.tasks.ringcheck.glob.glob',
                        return_value=['ring_check-declash-A-42-chi1_120.pdb']), \
             mock.patch('pestifer.tasks.ringcheck.os.remove',
                        side_effect=OSError('permission denied')):
            t._cleanup_declash_scratch()          # must not raise


class TestPiercedGlycanAndPiercerSidechain(unittest.TestCase):
    """The two rotations that move something other than the obvious partner.

    Both delegate to the shared glycan-pendant engine, which moves whichever graph branch the
    serials it is handed belong to.  What each of these decides is *which* serials to hand it.
    """

    def _pierced_glycan(self, piercee):
        t = _task()
        with mock.patch('pestifer.tasks.ringcheck.try_glycan_pendant',
                        return_value='cand.pdb') as engine:
            got = t._try_pierced_glycan(mock.Mock(), 'in.pdb', None, None, piercee,
                                        ('G1', 3), 'pfx')
        return got, engine

    def test_a_ring_needs_two_atoms_to_identify_its_branch(self):
        got, engine = self._pierced_glycan(_side('glycan', ring_serials=[7]))
        self.assertIsNone(got)
        engine.assert_not_called()

    def test_no_ring_serials_means_nothing_to_swing(self):
        got, engine = self._pierced_glycan(_side('glycan'))
        self.assertIsNone(got)
        engine.assert_not_called()

    def test_two_ring_atoms_stand_in_for_a_bonded_pair(self):
        """A ring is 2-connected, so no bridge separates its atoms: any two of them identify the
        branch carrying the ring exactly as a bonded pair does."""
        got, engine = self._pierced_glycan(_side('glycan', ring_serials=[7, 8, 9, 10, 11, 12]))
        self.assertEqual(got, 'cand.pdb')
        self.assertEqual(engine.call_args.args[4]['bond_serials'], [7, 8])

    def test_the_mover_kind_is_reported_to_the_engine(self):
        _got, engine = self._pierced_glycan(_side('glycan', ring_serials=[1, 2]))
        self.assertEqual(engine.call_args.kwargs['mover_kind'], 'pierced glycan')

    def _piercer_sidechain(self, piercer, movers=(101, 102)):
        t = _task()
        t._sidechain_serials = mock.Mock(return_value=list(movers))
        with mock.patch('pestifer.tasks.ringcheck.try_glycan_pendant',
                        return_value='cand.pdb') as engine:
            got = t._try_piercer_sidechain(mock.Mock(), 'in.pdb', None, None, piercer,
                                           ('G1', 3), 'label', 'pfx')
        return got, engine

    def test_a_piercer_with_no_bond_offers_no_hinge(self):
        got, engine = self._piercer_sidechain(_side('protein'))
        self.assertIsNone(got)
        engine.assert_not_called()

    def test_a_residue_with_no_side_chain_cannot_be_rotated(self):
        """Glycine: nothing but backbone, so there is no branch to swing."""
        got, engine = self._piercer_sidechain(_side('protein', bond_serials=[1, 2]), movers=())
        self.assertIsNone(got)
        engine.assert_not_called()

    def test_the_movers_are_restricted_to_the_side_chain(self):
        """Restricting the eligible hinges to bonds whose moving branch stays inside the side
        chain leaves exactly that residue's chi bonds -- no per-residue chi table needed."""
        _got, engine = self._piercer_sidechain(_side('protein', bond_serials=[1, 2]))
        self.assertEqual(engine.call_args.kwargs['mover_serials'], [101, 102])
        self.assertEqual(engine.call_args.kwargs['mover_kind'], 'side chain')


class TestWriteSidechainCandidates(unittest.TestCase):
    """One PDB per candidate rotation, each measured from the *input* pose."""

    def _write(self, degrees=(120, 240, 180)):
        t = _task()
        cm = mock.Mock()
        cm.coords = np.zeros((3, 3))
        cm.residue_of_segname.return_value = 'RES'
        applied, written, coords_at_apply = [], [], []

        def apply_scrot(chi, rn, deg):
            applied.append((chi, rn, deg))
            coords_at_apply.append(cm.coords.copy())
            cm.coords = cm.coords + deg          # a visible, cumulative-if-wrong change

        cm.apply_scrot.side_effect = apply_scrot
        cm.write_pdb.side_effect = written.append
        with mock.patch('pestifer.molecule.coordmanip.CoordManipulator', return_value=cm):
            t._write_sidechain_candidates('in.psf', 'in.pdb', 'A', 42, 2, list(degrees), 'pfx')
        return applied, written, coords_at_apply

    def test_a_chi_that_cannot_turn_gives_no_candidates_and_no_crash(self):
        """A proline chi1 is a ring bond; turning it used to tear the ring silently, and now
        ``apply_scrot`` refuses.  The search must take that as "no rotamer here", not die."""
        from pestifer.molecule.coordmanip import CoordManipulateError
        t = _task()
        cm = mock.Mock()
        cm.coords = np.zeros((3, 3))
        cm.apply_scrot.side_effect = CoordManipulateError('the bond is in a ring')
        with mock.patch('pestifer.molecule.coordmanip.CoordManipulator', return_value=cm):
            t._write_sidechain_candidates('in.psf', 'in.pdb', 'A', 8, 1, [120, 240], 'pfx')
        cm.write_pdb.assert_not_called()

    def test_one_file_per_requested_rotation(self):
        _a, written, _c = self._write(degrees=(120, 240, 180))
        self.assertEqual(written, ['pfx_120.pdb', 'pfx_240.pdb', 'pfx_180.pdb'])

    def test_every_rotation_is_applied_about_the_requested_chi(self):
        applied, _w, _c = self._write(degrees=(120, 240))
        self.assertEqual([(chi, deg) for chi, _rn, deg in applied], [(2, 120), (2, 240)])

    def test_each_rotation_starts_from_the_original_pose(self):
        """If the coordinates were not reset between candidates the rotations would compound,
        so 'rotate by 240' would silently mean 'rotate by 360'."""
        _a, _w, coords_at_apply = self._write(degrees=(120, 240, 180))
        for c in coords_at_apply:
            self.assertTrue((c == 0).all(), 'a candidate was built on top of the previous one')


# --- rotation strategy order ---------------------------------------------------------------------------

class TestResolveByRotationStrategy(unittest.TestCase):
    """Which rotation is tried, and in which order.

    The ordering is a deliberate choice worth pinning: for a glycan ring speared by a protein side
    chain, the *glycan* is moved first because it is the model-built partner, where the protein
    side chain generally is not.  Reversing that would disturb experimentally-determined
    coordinates in preference to modeled ones.
    """

    def _resolve(self, piercing, wins=None):
        t = _task()
        state = mock.Mock()
        state.psf.name, state.pdb.name = 'in.psf', 'in.pdb'
        state.xsc = None
        tried = []

        def strategy(name):
            def f(*a, **kw):
                tried.append(name)
                return 'cand.pdb' if wins == name else None
            return f

        for name in ('_try_sidechain', '_try_glycan_pendant', '_try_pierced_glycan',
                     '_try_piercer_sidechain'):
            setattr(t, name, strategy(name))

        with mock.patch('pestifer.tasks.ringcheck.RingChecker'):
            fixed, failed = t._resolve_by_rotation(state, [piercing], 3.5, ['protein'], 7)
        return tried, fixed, failed

    def test_an_aromatic_ring_rotates_its_own_side_chain(self):
        p = _piercing(_side('protein', resname='TYR'), _side('lipid'))
        tried, fixed, failed = self._resolve(p, wins='_try_sidechain')
        self.assertEqual(tried, ['_try_sidechain'])
        self.assertEqual(fixed, 'cand.pdb')
        self.assertEqual(failed, [], 'nothing should be left unresolved')

    def test_a_rigid_ring_speared_by_a_glycan_rotates_the_pendant(self):
        p = _piercing(_side('protein', resname='PRO'), _side('glycan', bond_serials=[1, 2]))
        tried, _f, _x = self._resolve(p, wins='_try_glycan_pendant')
        self.assertEqual(tried, ['_try_glycan_pendant'])

    def test_an_aromatic_ring_falls_back_to_the_glycan_pendant(self):
        p = _piercing(_side('protein', resname='TYR'), _side('glycan', bond_serials=[1, 2]))
        tried, _f, _x = self._resolve(p, wins='_try_glycan_pendant')
        self.assertEqual(tried, ['_try_sidechain', '_try_glycan_pendant'])

    def test_a_pierced_glycan_moves_the_glycan_before_the_protein(self):
        p = _piercing(_side('glycan'), _side('protein'))
        tried, _f, _x = self._resolve(p, wins='_try_piercer_sidechain')
        self.assertEqual(tried, ['_try_pierced_glycan', '_try_piercer_sidechain'],
                         'the model-built glycan should be disturbed before the protein')

    def test_the_protein_is_left_alone_when_the_glycan_clears_it(self):
        p = _piercing(_side('glycan'), _side('protein'))
        tried, _f, _x = self._resolve(p, wins='_try_pierced_glycan')
        self.assertEqual(tried, ['_try_pierced_glycan'])

    def test_a_piercing_that_cannot_be_cleared_is_reported_not_discarded(self):
        """It used to return the first failure alone and throw away every rotation already
        applied; it now keeps partial progress and hands back the list of what resisted."""
        p = _piercing(_side('protein', resname='TYR'), _side('lipid'))
        _tried, fixed, failed = self._resolve(p, wins=None)
        self.assertIsNone(fixed, 'nothing was written, so there is no pose to copy')
        self.assertEqual(len(failed), 1)
        # the same piercing, plus what was attempted on it so the report can say so
        self.assertEqual({k: v for k, v in failed[0].items() if k != 'tried'}, p)
        self.assertEqual(failed[0]['tried'], ('side-chain rotation',))


if __name__ == '__main__':
    unittest.main()


class TestAnUnresolvableLipidFallsThroughInsteadOfCrashing(_DoCase):
    """`_resolve_by_rotation` returns `(None, failed)` on the first piercing it cannot clear,
    discarding the partial progress, and the lipid branch deliberately continues from there to
    let the `delete` setting decide.  The code then copied that `None`:

        TypeError: stat: path should be string, bytes, os.PathLike or integer, not NoneType

    Latent since the lipid fallthrough was written, and unreachable until a rotation could
    actually fail.  Before the overlap-eligibility filter the search accepted whatever pose
    cleared the ring however badly it clashed, so it effectively never failed; tightening the
    filter made this path live and it killed the first real build that reached it -- patchB of
    an example-17 run, `CHL1 L1-9` pierced by `SOPE L1-98`, seven of eight others resolved.
    """

    def _lipid(self):
        return _piercing(_side('lipid', resname='CHL1', resid='9'),
                         _side('lipid', resname='SOPE', resid='98'))

    def test_delete_none_reports_and_stops_rather_than_crashing(self):
        from pestifer.core.errors import PestiferBuildError
        p = self._lipid()
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([p], rotation_fails=p, delete='none')
        msg = str(cm.exception)
        self.assertIn('delete is none', msg)
        self.assertNotIn('NoneType', msg, 'crashed instead of reporting')

    def test_delete_piercee_reaches_the_deletion_path(self):
        """The fallthrough the log message promises: with a delete setting, the lipid goes."""
        self._run([self._lipid()], rotation_fails=self._lipid(), delete='piercee')
        lines = [c.args[0] for c in self.scripter.addline.call_args_list]
        self.assertTrue(any('delatom' in ln for ln in lines),
                        f'no deletion was issued: {lines}')

    def test_a_protein_piercing_that_no_rotation_clears_is_still_fatal(self):
        """NEGATIVE CONTROL: the guard must not turn the protein/glycan raise into a
        fallthrough -- those have no deletion remedy."""
        from pestifer.core.errors import PestiferBuildError
        p = _piercing(_side('protein', resname='PHE', resid='699'), _side('lipid'))
        with self.assertRaises(PestiferBuildError):
            self._run([p], rotation_fails=p, delete='piercee')


class TestOnUnresolved(_DoCase):
    """`on_unresolved: continue` hands a lipid piercing no move clears to the next stage.

    make_membrane_system sets it on the check before the FIRST minimize of a grid-placed
    structure, because that minimize untangles most of what placement threads.  On example 17's
    patchB, with the corrected detector: 31 threadings as placed, 20 after that check, 3 after the
    minimize, which turned CHL1 L1-199's double threading -- beyond every rigid move -- into a
    single one that the next check cleared by rotation.
    Making it fatal stopped every ex17 replica on 3.29.5 over a piercing the minimize clears.
    """

    LIPID = _piercing(_side('lipid', 'MEMB', 10, 'CHL1'), _side('lipid', 'MEMB', 20, 'SOPE'))

    def test_continue_passes_an_unresolved_lipid_piercing_on(self):
        self._run([self.LIPID], delete='none', on_unresolved='continue')
        self.assertEqual(self.result, 0)
        self.assertEqual(self.task.outcome.get('deferred'), 1)
        self.assertEqual(self._delatom_lines(), [], 'deferring must not delete anything')

    def test_stop_is_the_default_and_still_stops(self):
        """The negative control for the test above."""
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([self.LIPID], delete='none')
        self.assertIn('RING_PIERCING_FOUND', str(cm.exception))

    def test_a_protein_piercing_stays_fatal_under_continue(self):
        """The deferral is for grid-placed lipids only.  A remaining piercing involving protein or
        glycan is a report about the stage that made it, and stays fatal."""
        p = _piercing(_side('lipid', 'MEMB', 10, 'CHL1'), _side('protein', 'A', 702, 'LEU'))
        with self.assertRaises(PestiferBuildError):
            self._run([p], delete='none', on_unresolved='continue')

    def test_continue_with_resolve_false_is_refused(self):
        """A detect-only pass that does not stop would check nothing."""
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([self.LIPID], delete='none', on_unresolved='continue', resolve=False)
        self.assertIn('resolve: false', str(cm.exception))

    def test_continue_below_the_limit_defers_even_with_a_delete_setting(self):
        """Under `defer_limit`, the minimize gets the piercing; `delete` is for past it."""
        self._run([self.LIPID], delete='piercee', on_unresolved='continue')
        self.assertEqual(self.task.outcome.get('deferred'), 1)
        self.assertEqual(self._delatom_lines(), [])


class TestTheDeferralHasACeiling(_DoCase):
    """An asymmetric PIP2 build on 3.29.7: a 1,460-lipid, 41-47% cholesterol quilt deferred 254
    threadings to its first minimize, which gave up on 6,892 atoms and died in rattle2 an hour
    later.  A minimize absorbs a few (builds that went through deferred at most 2), not hundreds.
    Past `defer_limit` the check stops there, or deletes if told it may."""

    @staticmethod
    def _many(n):
        return [_piercing(_side('lipid', 'MEMB', 1000 + i, 'CHL1'),
                          _side('lipid', 'MEMB', 2000 + i, 'POPC')) for i in range(n)]

    def test_the_default_limit_is_ten(self):
        self._run(self._many(10), delete='none', on_unresolved='continue')
        self.assertEqual(self.task.outcome.get('deferred'), 10)
        with self.assertRaises(PestiferBuildError):
            self._run(self._many(11), delete='none', on_unresolved='continue')

    def test_past_the_limit_with_no_delete_stops_and_names_the_remedies(self):
        with self.assertRaises(PestiferBuildError) as cm:
            self._run(self._many(4), delete='none', on_unresolved='continue', defer_limit=3)
        msg = str(cm.exception)
        self.assertIn('RING_PIERCING_FOUND', msg)
        for remedy in ('quilt_grid_slack', '--seed', 'bilayer.ring_check_delete', 'defer_limit: 3'):
            self.assertIn(remedy, msg)
        self.assertEqual(self._delatom_lines(), [])

    def test_past_the_limit_with_delete_deletes(self):
        self._run(self._many(4), delete='piercee', on_unresolved='continue', defer_limit=3)
        self.assertEqual(len(self._delatom_lines()), 4)
        self.assertIsNone(self.task.outcome.get('deferred'))

    def test_the_limit_does_not_touch_a_stopping_check(self):
        """NEGATIVE CONTROL: on_unresolved: stop stops on one piercing, limit or no limit."""
        with self.assertRaises(PestiferBuildError):
            self._run(self._many(1), delete='none', defer_limit=3)


class TestTheFailureLineNamesWhatWasTried(_DoCase):
    """It used to read "no rotation cleared the piercing" whatever had run, and failed spins and
    slides logged only at DEBUG -- so on 3.29.5 a reader concluded the slide had never been tried on
    CHL1 L1-199, when it had been tried four times."""

    def test_the_moves_are_named(self):
        p = _piercing(_side('lipid', 'MEMB', 199, 'CHL1', ring_serials=[1, 2, 3, 4, 5, 6]),
                      _side('lipid', 'MEMB', 109, 'SOPE', bond_serials=[10, 11]))
        failed = dict(p, tried=('tail rotation', 'spin', 'slide'))
        with self.assertLogs('pestifer.tasks.ringcheck', level='INFO') as cm:
            with self.assertRaises(PestiferBuildError):
                self._run([p], rotation_fails=failed, delete='none')
        line = next(l for l in cm.output if 'nothing cleared' in l)
        self.assertIn('tried: tail rotation, spin, slide', line)
        self.assertNotIn('no rotation cleared', '\n'.join(cm.output))


class TestTheFatalMessageNamesItsRealSource(_DoCase):
    """A protein/glycan piercing with no lipid on either side was blamed on `bilayer_embed` --
    on glycoproteins that have no membrane.  It comes from model building, whose remedy is a
    different --seed."""

    def test_a_glycan_through_a_protein_ring_is_not_blamed_on_the_embed(self):
        p = _piercing(_side('protein', resname='PRO'), _side('glycan'))
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([p])
        msg = str(cm.exception)
        self.assertNotIn('bilayer_embed', msg)
        self.assertIn('--seed', msg)

    def test_a_lipid_partner_still_points_at_the_embed(self):
        p = _piercing(_side('glycan'), _side('lipid'))
        with self.assertRaises(PestiferBuildError) as cm:
            self._run([p])
        self.assertIn('bilayer_embed', str(cm.exception))


class TestAWorsePassIsNotKept(unittest.TestCase):
    """A rotation pass can leave more piercings than it found.  On a 1,460-lipid,
    41-47% cholesterol quilt (3.29.7), one pass took 108 threadings to 254; the loop stopped for
    lack of progress but kept the 254, and the next minimize died in rattle2.  The structure with
    the fewest piercings is what goes on."""

    def _run(self, rounds):
        t = _task(segtypes=['lipid', 'glycan', 'protein'], on_unresolved='continue')
        first = mock.Mock()
        first.psf.name, first.pdb.name, first.xsc = 'in.psf', 'in.pdb', None
        current = {'state': first}
        names = iter(f'pass{i}' for i in range(1, 20))

        def next_basename(label=''):
            t.basename = next(names)
        t.next_basename = next_basename

        def register(d, key=None, artifact_type=None):
            st = mock.Mock()
            st.psf, st.xsc = d['psf'], d['xsc']
            st.pdb.name = d['pdb'].name
            current['state'] = st
        t.register = mock.Mock(side_effect=register)
        t.get_current_artifact = lambda k: current['state']
        t._cleanup_declash_scratch = mock.Mock()
        t._rotatable = staticmethod(lambda p: True)
        t._resolve_by_rotation = mock.Mock(return_value=('fixed.pdb', []))
        rounds = [list(r) for r in rounds]
        with mock.patch('pestifer.tasks.ringcheck.ring_check',
                        side_effect=lambda *a, **k: rounds.pop(0)), \
             mock.patch('pestifer.tasks.ringcheck.shutil.copy') as copy, \
             mock.patch.object(RingCheckTask, '_rotatable', return_value=True):
            t.do()
        return t, current['state'], copy

    def _lipids(self, n):
        return [_piercing(_side('lipid', 'L', i, 'CHL1'), _side('lipid', 'L', 1000 + i))
                for i in range(n)]

    def test_the_best_structure_goes_on_after_a_pass_that_made_things_worse(self):
        # 10 found; first pass leaves 4; second pass makes it 9 and the loop stops
        t, final, copy = self._run([self._lipids(10), self._lipids(4), self._lipids(9)])
        self.assertEqual(copy.call_args.args[0], 'pass1.pdb',
                         'the structure with 4 piercings must be restored, not the one with 9')
        self.assertEqual(final.pdb.name, copy.call_args.args[1])
        self.assertEqual(t.outcome['piercings_remaining'], 4)
        self.assertTrue(t.outcome['reverted_to_best'])

    def test_a_first_pass_that_makes_things_worse_restores_the_input(self):
        t, final, copy = self._run([self._lipids(3), self._lipids(8)])
        self.assertEqual(copy.call_args.args[0], 'in.pdb')
        self.assertEqual(t.outcome['piercings_remaining'], 3)

    def test_steady_progress_is_not_reverted(self):
        """Negative control: the last pass is the best one, so nothing is restored."""
        t, final, copy = self._run([self._lipids(10), self._lipids(4), self._lipids(2),
                                    self._lipids(2)])
        self.assertNotIn('reverted_to_best', t.outcome)
        self.assertEqual(t.outcome['piercings_remaining'], 2)
