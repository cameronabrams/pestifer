# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""Unit tests for the decisions ``make_membrane_system`` makes around the toolchain calls.

A companion to ``test_make_membrane_system.py``, which covers the physics helpers
(``_leaflet_stress_summary``, the area-convergence checks, ``_npatch``, ``_grid_half_mid_zgap``,
``_orientation_align``, the phase warnings) and runs the real end-to-end builds behind
``--runslow``.  This file takes the routing and setup logic between those two: what the task
decides *before* it places a lipid and *after* the relaxation returns.

That is where a mistake is silent.  A grid-placement failure announces itself; misreading the
schema's default ``embed`` block just builds the wrong kind of system, and a wrong stress-free
count ratio builds in exactly the differential stress the calibration exists to remove.

Nothing here needs VMD or NAMD: ``Bilayer`` and every method that shells out are stubbed, and what
is asserted is the arguments they were handed.
"""

import os
import tempfile
import unittest
from types import SimpleNamespace
from unittest import mock

import numpy as np

from pestifer.core.errors import PestiferBuildError
from pestifer.tasks.make_membrane_system import (
    MakeMembraneSystemTask, _DEFAULT_AREA_MODULUS,
)

import pestifer.tasks.make_membrane_system as MMS

LOGGER = 'pestifer.tasks.make_membrane_system'


def _task(**attrs):
    t = MakeMembraneSystemTask.__new__(MakeMembraneSystemTask)
    t.taskname = 'make_membrane_system'
    # `__new__` bypasses BaseTask.__init__, so anything it sets up is absent here unless named.
    # `outcome`/`substage_outcomes` are two of those: the task records the numbers that size the
    # membrane into them, and a stand-in without them raises AttributeError inside record_outcome.
    t.outcome = {}
    t.substage_outcomes = []
    t.specs = {}
    t.bilayer_specs = {}
    t.embed_specs = {}
    for k, v in attrs.items():
        setattr(t, k, v)
    return t


class TestEmbedRequested(unittest.TestCase):
    """The trap this guards is documented in the method and is worth a test of its own: ycleptic
    materializes an ``embed`` block with default scalars even when no embedding was asked for, so
    ``bool(specs.get('embed'))`` is *always* true on the real schema-expanded pipeline.  Getting
    this wrong does not fail loudly -- it declares a protein requirement for a bare-membrane build.
    """

    @staticmethod
    def _schema_default_embed():
        # what ycleptic materializes for a config that requested no embedding
        return {'xydist': 10.0, 'zdist': 10.0, 'margin': 2.0, 'orient': {}, 'z_ref_group': {}}

    def test_the_schema_default_block_is_not_an_embed_request(self):
        self.assertFalse(MakeMembraneSystemTask._embed_requested(
            {'embed': self._schema_default_embed()}))

    def test_no_embed_block_at_all(self):
        self.assertFalse(MakeMembraneSystemTask._embed_requested({}))

    def test_a_non_mapping_embed_is_not_a_request(self):
        self.assertFalse(MakeMembraneSystemTask._embed_requested({'embed': 'yes please'}))

    def test_a_z_axis_selection_is_a_request(self):
        for key in ('z_head_group', 'z_tail_group'):
            with self.subTest(key=key):
                specs = {'embed': {**self._schema_default_embed(), key: 'protein and resid 1'}}
                self.assertTrue(MakeMembraneSystemTask._embed_requested(specs))

    def test_an_explicit_no_orient_opt_in_is_a_request(self):
        specs = {'embed': {**self._schema_default_embed(), 'no_orient': True}}
        self.assertTrue(MakeMembraneSystemTask._embed_requested(specs))

    def test_an_explicit_orient_vector_pair_is_a_request(self):
        for key in ('source', 'target'):
            with self.subTest(key=key):
                specs = {'embed': {**self._schema_default_embed(), 'orient': {key: [0, 0, 1]}}}
                self.assertTrue(MakeMembraneSystemTask._embed_requested(specs))

    def test_a_z_ref_group_anchor_is_a_request_only_when_it_selects_something(self):
        base = self._schema_default_embed()
        self.assertTrue(MakeMembraneSystemTask._embed_requested(
            {'embed': {**base, 'z_ref_group': {'text': 'resid 42'}}}))
        self.assertFalse(MakeMembraneSystemTask._embed_requested(
            {'embed': {**base, 'z_ref_group': {'text': ''}}}))


class TestPipelineContract(unittest.TestCase):
    """What the task promises the pipeline checker."""

    def test_a_bare_membrane_build_requires_nothing(self):
        contract = MakeMembraneSystemTask.pipeline_contract({})
        self.assertFalse(contract.requires)

    def test_an_embedding_build_requires_a_protein_state(self):
        from pestifer.tasks.pipeline_contract import STATE
        contract = MakeMembraneSystemTask.pipeline_contract(
            {'embed': {'z_head_group': 'protein and resid 1'}})
        self.assertIn(STATE, contract.requires)

    def test_the_task_provides_a_solvated_state(self):
        from pestifer.tasks.pipeline_contract import SOLVATED, STATE
        contract = MakeMembraneSystemTask.pipeline_contract({})
        self.assertIn(STATE, contract.provides)
        self.assertIn(SOLVATED, contract.provides)

    def test_an_incoming_protein_is_never_discarded(self):
        """At runtime the task embeds whatever state is present and only builds from scratch when
        none is, so declaring discards_state would warn about a system it does not throw away."""
        self.assertFalse(MakeMembraneSystemTask.pipeline_contract({}).discards_state)

    def test_a_prior_solvation_is_flagged_as_suspect(self):
        from pestifer.tasks.pipeline_contract import SOLVATED
        self.assertIn(SOLVATED, MakeMembraneSystemTask.pipeline_contract({}).warn_if_present)


class TestGuardPiercings(unittest.TestCase):
    """A piercing is made by an unphysical displacement -- initial placement, or a direct
    manipulation like an embed or a dihedral rotation -- not by dynamics, which cannot push an
    atom through a ring against tens of kcal/mol at a kT of 0.6.

    A minimizer sits in between.  It is strictly downhill, so it cannot thread a ring in
    isolation; but relieving a large overlap can complete a NEAR-threading on the way down,
    because the barrier is paid for out of the clash being relieved.  Measured on an
    example-17 patchB, comparing the piercing SETS rather than the counts:

        pre-minimize  9      the minimize CLEARED 3 and CREATED 2
        post-minimize 8

    So a check belongs on BOTH sides of every minimize: before, to clear what placement made
    while it is still clearable, and after, because the pass before could not see which
    near-threadings the relaxation would complete.  Dynamics stages get none -- they cannot
    make one.

    **And the check after is itself a displacement.**  It resolves by rotating a branch, and
    it picks the pose with the FEWEST new heavy-atom clashes, which is not the same as few:
    the same example-17 patchB accepted poses leaving 5, 2 and 3 of them on 2026-10-19 (24 in
    an earlier pass), went straight into NVT 410 K and died with six RATTLE failures, every
    failing atom in or beside a rotated branch.  So the splice is a loop::

        ring_check                 # clear what placement made
        <minimize>
        ring_check                 # did that minimize complete a near-threading?
        md: minimize               # relax whatever THAT check rotated
        ring_check(resolve=False)  # verify -- and never rotate here

    The last pass must not resolve, or it would be the unminimized rotation the loop exists
    to prevent.  `resolve: false` detects and reports only; what survives two rounds of
    rotate-and-relax is a doubly-threaded molecule or a badly chosen SAPL, not something a
    third round fixes.
    """

    MINIMIZE = {'md': {'ensemble': 'minimize', 'minimize': 1000}}
    NPT = {'md': {'ensemble': 'NPT', 'nsteps': 1000}}
    NVT = {'md': {'ensemble': 'NVT', 'nsteps': 500}}
    MEMEQ = {'membrane_equilibrate': {'temperature': 310}}

    def _rc(self, stages):
        return [i for i, s in enumerate(stages) if 'ring_check' in s]

    def _shape(self, stages):
        out = []
        for st in stages:
            key = next(iter(st))
            if key == 'ring_check':
                out.append('verify' if st[key].get('resolve') is False else 'check')
            else:
                out.append(str(st[key].get('ensemble', key)).casefold())
        return out

    def test_every_minimize_is_bracketed(self):
        got = _task()._guard_piercings([self.MINIMIZE, self.NPT, self.MINIMIZE, self.NVT])
        for i, s in enumerate(got):
            if s == self.MINIMIZE:
                self.assertIn('ring_check', got[i - 1], f'nothing checks before index {i}')
                self.assertIn('ring_check', got[i + 1], f'nothing checks after index {i}')
        self.assertEqual(len(self._rc(got)), 6)

    def test_the_spliced_shape_is_the_loop(self):
        self.assertEqual(self._shape(_task()._guard_piercings([self.MINIMIZE, self.NVT])),
                         ['check', 'minimize', 'check', 'minimize', 'verify', 'nvt'])

    def test_no_dynamics_stage_follows_a_resolving_check_unminimized(self):
        """The invariant, independent of the exact splice: between the last pass that may MOVE
        atoms and any dynamics stage there must be a minimize.  A future rewrite that gets the
        order right by accident still has to satisfy this."""
        shape = self._shape(_task()._guard_piercings(
            [self.MINIMIZE, self.NPT, self.MINIMIZE, self.NVT, self.MEMEQ]))
        for i, what in enumerate(shape):
            if what in ('check', 'verify', 'minimize'):
                continue
            before = shape[:i]
            last_mover = max((j for j, w in enumerate(before) if w == 'check'), default=None)
            last_min = max((j for j, w in enumerate(before) if w == 'minimize'), default=-1)
            self.assertIsNotNone(last_mover, f'{what} at {i} has no check before it: {shape}')
            self.assertGreater(last_min, last_mover,
                               f'{what} at {i} follows a resolving ring_check with no minimize '
                               f'in between: {shape}')

    def test_the_verify_pass_may_not_resolve(self):
        got = _task()._guard_piercings([self.MINIMIZE, self.NVT])
        verify = [st['ring_check'] for st in got
                  if 'ring_check' in st and st['ring_check'].get('resolve') is False]
        self.assertEqual(len(verify), 1, 'there is no detect-only pass before dynamics')
        self.assertIs(verify[0]['resolve'], False)

    def test_only_the_check_before_the_FIRST_minimize_defers(self):
        """That minimize starts from a raw grid placement and untangles most of what placement
        threads (example 17's patchB: 20 threadings in, 3 out), so the check before it passes on
        what it cannot clear.  Every later check acts on a relaxed structure and stays fatal --
        including the final detect-only pass, which is what keeps threaded structures out of
        dynamics."""
        got = _task()._guard_piercings([self.MINIMIZE, self.NPT, self.MINIMIZE, self.NVT])
        checks = [st['ring_check'] for st in got if 'ring_check' in st]
        self.assertEqual(checks[0].get('on_unresolved'), 'continue')
        self.assertTrue(all(c.get('on_unresolved') == 'stop' for c in checks[1:]),
                        [c.get('on_unresolved') for c in checks])
        self.assertTrue(any(c.get('resolve') is False for c in checks),
                        'there must still be a fatal detect-only pass')

    def test_dynamics_stages_get_no_check_of_their_own(self):
        """They cannot create a piercing, so a scan before each one is pure cost."""
        got = _task()._guard_piercings([self.MINIMIZE, self.NPT, self.NVT, self.MEMEQ])
        self.assertEqual(len(self._rc(got)), 3, 'a dynamics stage is being given a check')
        self.assertEqual(self._rc(got), [0, 2, 4], 'the checks are not around the minimize')

    def test_a_protocol_with_no_minimize_gets_no_check(self):
        protocol = [self.NPT, self.NVT]
        self.assertEqual(_task()._guard_piercings(protocol), protocol)

    def test_the_inserted_minimize_is_itself_checked(self):
        """The guard DOES insert a minimize -- to relax a just-rotated branch -- and the
        objection to that (an earlier version of this test: "it then ran unverified
        immediately before dynamics") is answered by the detect-only pass after it, not by
        leaving the rotation unrelaxed."""
        got = _task()._guard_piercings([self.MINIMIZE, self.NPT])
        self.assertEqual(self._shape(got),
                         ['check', 'minimize', 'check', 'minimize', 'verify', 'npt'])

    def test_the_inserted_minimize_takes_the_protocols_step_count(self):
        got = _task()._guard_piercings([{'md': {'ensemble': 'minimize', 'nsteps': 7777}}])
        relax = [st['md'] for st in got if 'md' in st and st['md'].get('nsteps') == 7777]
        self.assertEqual(len(relax), 2, 'the spliced relax did not take the step count')

    def test_the_check_looks_at_all_three_segtypes(self):
        spec = _task()._guard_piercings([self.MINIMIZE])[0]['ring_check']
        self.assertEqual(spec['segtypes'], ['lipid', 'glycan', 'protein'])

    def test_an_unresolvable_piercing_stops_the_build_rather_than_losing_a_lipid(self):
        spec = _task()._guard_piercings([self.MINIMIZE])[0]['ring_check']
        self.assertEqual(spec['delete'], 'none')

    def test_ring_check_delete_reaches_the_checks_that_can_use_it(self):
        """Until 3.29.8 every spliced check hardcoded delete='none', and the error told the user
        to "change the delete setting" -- one no YAML key reached.  `bilayer.ring_check_delete`
        now reaches every resolving check, including the deferring first one, where ring_check
        applies it only past `defer_limit` (3.29.10: deferring 254 crashed the minimize).  The
        verify-only checks keep `none`; they never change the structure."""
        t = _task(bilayer_specs={'ring_check_delete': 'piercee'})
        got = t._guard_piercings([self.MINIMIZE, self.NPT, self.MINIMIZE, self.NVT])
        checks = [s['ring_check'] for s in got if 'ring_check' in s]
        by_kind = [('defer' if c['on_unresolved'] == 'continue' else
                    'verify' if c['resolve'] is False else 'stop', c['delete']) for c in checks]
        self.assertEqual(by_kind, [('defer', 'piercee'), ('stop', 'piercee'), ('verify', 'none'),
                                   ('stop', 'piercee'), ('stop', 'piercee'), ('verify', 'none')])

    def test_the_original_stages_are_all_preserved_in_order(self):
        protocol = [self.MINIMIZE, self.NPT, self.NVT]
        got = _task()._guard_piercings(protocol)
        it = iter(got)
        self.assertTrue(all(stage in it for stage in protocol),
                        f'original stages not preserved in order: {got}')
        self.assertEqual(len(got), len(protocol) + 4)   # 3 checks + 1 relax minimize

    def test_a_non_list_protocol_passes_through(self):
        for protocol in ({}, None, 'quilt'):
            with self.subTest(protocol=protocol):
                self.assertEqual(_task()._guard_piercings(protocol), protocol)


class _InitializeCase(unittest.TestCase):
    """Shared machinery for the two initialize suites.

    Named without a ``Test`` prefix so pytest does not collect it, and so the asymmetric suite
    below can reuse the helpers without re-running the symmetric tests under a second name.
    """

    def _run(self, bilayer_specs, asymmetric=False):
        t = _task(bilayer_specs=bilayer_specs)
        t.charmmff_content = mock.Mock()
        t.register = mock.Mock()
        made = []

        def fake_bilayer(composition_dict=None, *a, **kw):
            b = mock.Mock()
            b.register_species_pdbs = []
            b.asymmetric = asymmetric
            # the caller mutates the dict in place between constructions, so snapshot it
            import copy as _copy
            made.append(_copy.deepcopy(composition_dict if composition_dict is not None
                                       else kw.get('composition_dict')))
            return b

        with mock.patch('pestifer.tasks.make_membrane_system.Bilayer', side_effect=fake_bilayer):
            t.initialize()
        return t, made

    @staticmethod
    def _explicit(upper, lower, **extra):
        return {'composition': {'upper_leaflet': upper, 'lower_leaflet': lower, **extra}}


class TestInitialize(_InitializeCase):
    """What ``initialize`` decides before any lipid is placed.

    ``Bilayer`` is stubbed out: constructing a real one needs the force field and can trigger
    conformer generation.  What is under test is the composition dictionary handed to it -- how the
    leaflets are specified, where the solvent chambers come from, which phase each species is
    tagged with.
    """

    def test_an_explicit_composition_is_used_as_given(self):
        _t, made = self._run(self._explicit([{'name': 'POPC', 'frac': 1.0}],
                                            [{'name': 'POPE', 'frac': 1.0}]))
        self.assertEqual([d['name'] for d in made[0]['upper_leaflet']], ['POPC'])
        self.assertEqual([d['name'] for d in made[0]['lower_leaflet']], ['POPE'])

    def test_solvent_chambers_are_filled_in_when_the_composition_names_only_leaflets(self):
        """An explicit ``composition:`` block specifies leaflets only, but the asymmetric branch
        reads and swaps the chambers, so they have to exist by then."""
        _t, made = self._run(self._explicit([{'name': 'POPC', 'frac': 1.0}],
                                            [{'name': 'POPC', 'frac': 1.0}]))
        self.assertIn('upper_chamber', made[0])
        self.assertIn('lower_chamber', made[0])

    def test_an_empty_composition_falls_back_to_the_memgen_specstrings(self):
        _t, made = self._run({'composition': {'upper_leaflet': [], 'lower_leaflet': []},
                              'lipids': 'POPC//POPC', 'mole_fractions': '1.0//1.0'})
        self.assertTrue(made[0]['upper_leaflet'])
        self.assertEqual(made[0]['upper_leaflet'][0]['name'], 'POPC')

    def test_each_species_is_tagged_with_its_leaflet_phase(self):
        """The packer draws a phase-specific conformer ensemble, so the tag has to ride along on
        every species rather than being consulted once."""
        _t, made = self._run(self._explicit(
            [{'name': 'PSM', 'frac': 0.6}, {'name': 'CHL1', 'frac': 0.4}],
            [{'name': 'POPC', 'frac': 1.0}],
            upper_leaflet_phase='Lo', lower_leaflet_phase='Ld'))
        self.assertEqual({d['phase'] for d in made[0]['upper_leaflet']}, {'Lo'})
        self.assertEqual({d['phase'] for d in made[0]['lower_leaflet']}, {'Ld'})

    def test_the_default_phase_is_the_fluid_one(self):
        _t, made = self._run(self._explicit([{'name': 'POPC', 'frac': 1.0}],
                                            [{'name': 'POPC', 'frac': 1.0}]))
        self.assertEqual({d['phase'] for d in made[0]['upper_leaflet']}, {'Ld'})

    def test_an_explicit_species_phase_is_not_overwritten(self):
        _t, made = self._run(self._explicit(
            [{'name': 'POPC', 'frac': 1.0, 'phase': 'Lo'}], [{'name': 'POPC', 'frac': 1.0}],
            upper_leaflet_phase='Ld'))
        self.assertEqual(made[0]['upper_leaflet'][0]['phase'], 'Lo')

    def test_a_mismatched_phase_is_warned_about_during_setup(self):
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            self._run(self._explicit([{'name': 'CHL1', 'frac': 0.5},
                                      {'name': 'POPC', 'frac': 0.5}],
                                     [{'name': 'POPC', 'frac': 1.0}],
                                     upper_leaflet_phase='Ld'))
        self.assertIn('upper_leaflet', ''.join(cm.output))

    def test_a_symmetric_build_makes_exactly_one_bilayer(self):
        t, made = self._run(self._explicit([{'name': 'POPC', 'frac': 1.0}],
                                           [{'name': 'POPC', 'frac': 1.0}]))
        self.assertEqual(len(made), 1)
        self.assertIsNotNone(t.patch)


class TestAsymmetricSymmetrization(_InitializeCase):
    """An asymmetric request is built as two *symmetric* patches -- one mirroring each leaflet --
    which are later combined.  The swapping is done by mutating one dict in place, so the risk is
    that the second patch inherits state from the first.
    """

    UPPER = [{'name': 'PSM', 'frac': 1.0}]
    LOWER = [{'name': 'POPC', 'frac': 1.0}]

    def _asym(self):
        return self._run(self._explicit(list(self.UPPER), list(self.LOWER),
                                        upper_leaflet_phase='Lo', lower_leaflet_phase='Ld'),
                         asymmetric=True)

    def test_two_further_patches_are_built(self):
        t, made = self._asym()
        self.assertEqual(len(made), 3, 'the probe patch plus one per leaflet')
        self.assertIsNone(t.patch, 'the asymmetric patch itself is not used directly')
        self.assertIsNotNone(t.patchA)
        self.assertIsNotNone(t.patchB)

    def test_the_first_patch_mirrors_the_upper_leaflet(self):
        _t, made = self._asym()
        a = made[1]
        self.assertEqual([d['name'] for d in a['upper_leaflet']], ['PSM'])
        self.assertEqual([d['name'] for d in a['lower_leaflet']], ['PSM'])

    def test_the_second_patch_mirrors_the_lower_leaflet(self):
        _t, made = self._asym()
        b = made[2]
        self.assertEqual([d['name'] for d in b['upper_leaflet']], ['POPC'])
        self.assertEqual([d['name'] for d in b['lower_leaflet']], ['POPC'])

    def test_each_patch_carries_its_own_leaflet_phase(self):
        """patchA is the upper leaflet's world and patchB the lower's, so the ordered/fluid
        distinction has to travel with them or both get packed from the same ensemble."""
        _t, made = self._asym()
        self.assertEqual({d['phase'] for d in made[1]['upper_leaflet']}, {'Lo'})
        self.assertEqual({d['phase'] for d in made[2]['upper_leaflet']}, {'Ld'})

    def test_the_stashed_grid_kwargs_are_not_disturbed_by_the_swaps(self):
        """The grid packer rebuilds a Bilayer from these at full box size; the swaps mutate the
        shared composition in place, which is why it is deep-copied when stashed."""
        t, _made = self._asym()
        stashed = t._bilayer_kwargs['composition_dict']
        self.assertEqual([d['name'] for d in stashed['upper_leaflet']], ['PSM'])
        self.assertEqual([d['name'] for d in stashed['lower_leaflet']], ['POPC'])


class TestProteinBoxDims(unittest.TestCase):
    """The gridded membrane must span the oriented protein plus a margin on each side."""

    PDB = ('ATOM      1  N   ALA A   1      -5.000  -3.000   0.000  1.00  0.00\n'
           'ATOM      2  CA  ALA A   1       5.000   3.000  10.000  1.00  0.00\n'
           'HETATM    3  O   HOH A   2       0.000   0.000   5.000  1.00  0.00\n'
           'TER\nEND\n')

    def _dims(self, margin=10.0, pdb=None):
        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, 'p.pdb')
            with open(path, 'w') as f:
                f.write(pdb if pdb is not None else self.PDB)
            state = mock.Mock()
            state.pdb.name = path
            t = _task(embed_specs={'xydist': margin})
            t.get_current_artifact = lambda k: state
            return t, t._protein_box_dims()

    def test_the_box_is_the_extent_plus_a_margin_on_each_side(self):
        _t, (Lx, Ly) = self._dims(margin=10.0)
        self.assertAlmostEqual(Lx, 10.0 + 20.0)      # x extent -5..5
        self.assertAlmostEqual(Ly, 6.0 + 20.0)       # y extent -3..3

    def test_the_bare_footprint_is_remembered_for_the_later_span_check(self):
        """embed_protein verifies the condensed box still spans the protein; without this it
        cannot tell an over-condensed quilt from a correctly sized one."""
        t, _dims = self._dims()
        self.assertEqual(t._protein_xy, (10.0, 6.0))

    def test_hetatm_records_are_included(self):
        # a bound ligand or a structural water still occupies space in the membrane
        pdb = self.PDB + 'HETATM    4  O   HOH A   3      50.000   0.000   0.000  1.00  0.00\n'
        _t, (Lx, _Ly) = self._dims(margin=0.0, pdb=pdb)
        self.assertAlmostEqual(Lx, 55.0)

    def test_coordinates_are_read_by_column_not_by_split(self):
        """PDB is a fixed-column format: adjacent coordinates can run together with no space,
        and a whitespace split would silently mis-parse them."""
        pdb = 'ATOM      1  N   ALA A   1    -100.000-100.000   0.000  1.00  0.00\n'
        _t, (Lx, Ly) = self._dims(margin=0.0, pdb=pdb + self.PDB)
        self.assertAlmostEqual(Lx, 105.0)
        self.assertAlmostEqual(Ly, 103.0)


class TestDo(unittest.TestCase):
    """Which branch runs, and in what order.

    Every method it dispatches to needs VMD or NAMD, so they are all stubbed; what is under test
    is the routing, which is decided by three independent facts -- whether a protein state
    arrived, whether the requested bilayer was symmetric, and ``bilayer.quilt_method``.
    """

    STEPS = ('orient_protein', 'build_grid_membrane', 'build_patch',
             'build_grid_membrane_asymmetric', 'build_tiled_membrane', 'embed_protein')

    def _run(self, state=True, patch=True, prebuilt=False, method=None):
        specs = {} if method is None else {'quilt_method': method}
        t = _task(using_prebuilt_bilayer=prebuilt, patch=(mock.Mock() if patch else None),
                  bilayer_specs=specs)
        called = []
        for name in self.STEPS:
            setattr(t, name, (lambda n=name: called.append(n)))
        artifact = None
        if state:
            artifact = mock.Mock()
            artifact.psf = mock.Mock()
            artifact.pdb = mock.Mock()
        t.get_current_artifact = lambda k: artifact
        t.pipeline = mock.Mock()
        rc = t.do()
        return t, called, rc

    # the default, `quilt_method: auto`: grid a symmetric bilayer, tile an asymmetric one

    def test_a_bare_symmetric_build_grids_directly_by_default(self):
        """As every build before 3.30 did: no patch, gridded at SAPL."""
        t, called, rc = self._run(state=False)
        self.assertEqual(called, ['build_grid_membrane'])
        self.assertEqual(rc, 0)
        self.assertFalse(t.embedding)

    def test_an_asymmetric_build_tiles_by_default(self):
        _t, called, _rc = self._run(state=False, patch=False)
        self.assertEqual(called, ['build_patch', 'build_tiled_membrane'])

    def test_auto_written_out_is_the_default(self):
        """The schema fills in `auto`; it must route exactly as the key left unset does."""
        for patch in (True, False):
            with self.subTest(symmetric=patch):
                self.assertEqual(self._run(state=False, patch=patch, method='auto')[1],
                                 self._run(state=False, patch=patch)[1])

    def test_tile_can_be_chosen_for_a_symmetric_build(self):
        _t, called, _rc = self._run(state=False, method='tile')
        self.assertEqual(called, ['build_patch', 'build_tiled_membrane'])

    def test_a_symmetric_embedding_build_grids_between_orienting_and_embedding(self):
        _t, called, _rc = self._run(state=True)
        self.assertEqual(called, ['orient_protein', 'build_grid_membrane', 'embed_protein'])

    def test_a_bare_build_promotes_the_membrane_to_the_pipeline_state(self):
        """Nothing else will: with no protein to embed, the quilt *is* the system."""
        for method in (None, 'grid'):
            with self.subTest(method=method):
                t, _called, _rc = self._run(state=False, method=method)
                t.pipeline.rekey.assert_called_once_with('quilt_state', 'state')

    def test_an_asymmetric_embedding_build_orients_first_and_embeds_last(self):
        _t, called, _rc = self._run(state=True, patch=False)
        self.assertEqual(called, ['orient_protein', 'build_patch', 'build_tiled_membrane',
                                  'embed_protein'])

    def test_an_embedding_build_does_not_rekey_the_membrane(self):
        for method in (None, 'grid'):
            with self.subTest(method=method):
                t, _called, _rc = self._run(state=True, method=method)
                t.pipeline.rekey.assert_not_called()

    # `quilt_method: grid` chosen outright, which is the only way to grid an asymmetric bilayer

    def test_grid_a_bare_symmetric_build_grids_directly(self):
        _t, called, _rc = self._run(state=False, method='grid')
        self.assertEqual(called, ['build_grid_membrane'])

    def test_grid_an_embedding_build_orients_first_and_embeds_last(self):
        _t, called, _rc = self._run(state=True, method='grid')
        self.assertEqual(called, ['orient_protein', 'build_grid_membrane', 'embed_protein'])

    def test_grid_an_asymmetric_request_calibrates_patches_before_gridding(self):
        """``initialize`` leaves ``patch`` as None for an asymmetric build; the two symmetric
        patches are measured first so the grid can be laid at stress-free counts."""
        _t, called, _rc = self._run(state=False, patch=False, method='grid')
        self.assertEqual(called, ['build_patch', 'build_grid_membrane_asymmetric'])

    def test_a_prebuilt_bilayer_skips_construction_entirely(self):
        for method in (None, 'grid'):
            with self.subTest(method=method):
                _t, called, _rc = self._run(state=False, prebuilt=True, method=method)
                self.assertEqual(called, [])

    def test_a_partial_state_is_not_treated_as_a_protein(self):
        """A state carrying only coordinates cannot be embedded -- both a psf and a pdb are
        needed -- so it must fall through to a bare-membrane build rather than half-embedding."""
        for missing in ('psf', 'pdb'):
            with self.subTest(missing=missing):
                t = _task(using_prebuilt_bilayer=False, patch=mock.Mock())
                for name in self.STEPS:
                    setattr(t, name, mock.Mock())
                artifact = mock.Mock()
                setattr(artifact, missing, None)
                t.get_current_artifact = lambda k: artifact
                t.pipeline = mock.Mock()
                t.do()
                self.assertFalse(t.embedding)


class TestLeafletAplIsRefusedOnTheTiledRoute(unittest.TestCase):
    """``leaflet_apl`` sizes a gridded membrane; a tiled one has nothing for it to replace, and a
    key accepted and then ignored is the worse failure.  It must stop the build before any patch
    is relaxed, and only on the route that ignores it."""

    def _run(self, specs, prebuilt=False, symmetric=True):
        t = _task(using_prebuilt_bilayer=prebuilt, patch=(mock.Mock() if symmetric else None),
                  bilayer_specs=specs)
        called = []
        for name in TestDo.STEPS:
            setattr(t, name, (lambda n=name: called.append(n)))
        t.get_current_artifact = lambda k: None
        t.pipeline = mock.Mock()
        t.do()
        return called

    def test_set_with_tiling_stops_before_any_patch(self):
        """Both ways onto the tiled route: an asymmetric bilayer by default, and `tile` chosen."""
        for symmetric, specs in ((False, {}), (True, {'quilt_method': 'tile'})):
            with self.subTest(symmetric=symmetric, specs=specs):
                called = []
                with self.assertRaises(PestiferBuildError) as cm:
                    t = _task(using_prebuilt_bilayer=False,
                              patch=(mock.Mock() if symmetric else None),
                              bilayer_specs={**specs, 'leaflet_apl': {'upper': 41.6}})
                    for name in TestDo.STEPS:
                        setattr(t, name, (lambda n=name: called.append(n)))
                    t.get_current_artifact = lambda k: None
                    t.pipeline = mock.Mock()
                    t.do()
                self.assertEqual(called, [])
                self.assertIn('quilt_method: grid', str(cm.exception))

    def test_set_on_a_symmetric_build_by_default_is_honored(self):
        """Negative control: by default a symmetric bilayer is gridded, so the key is in use."""
        self.assertEqual(self._run({'leaflet_apl': {'upper': 60.0}}), ['build_grid_membrane'])

    def test_set_with_the_grid_route_is_still_honored(self):
        """Negative control: the same key on the grid route must not raise."""
        called = self._run({'quilt_method': 'grid', 'leaflet_apl': {'upper': 41.6}})
        self.assertEqual(called, ['build_grid_membrane'])

    def test_an_empty_or_null_setting_is_not_a_setting(self):
        """The schema can materialize the dict with nulls; that is not the user setting it."""
        for spec in ({}, {'upper': None, 'lower': None}):
            with self.subTest(spec=spec):
                self.assertEqual(self._run({'leaflet_apl': spec}, symmetric=False),
                                 ['build_patch', 'build_tiled_membrane'])


class TestBuildGridMembraneSizing(unittest.TestCase):
    """How many lipids per leaflet the grid is laid with, and at what aspect ratio."""

    def _sizes(self, embedding, bilayer_specs, protein_xy=(100.0, 50.0)):
        t = _task(bilayer_specs=bilayer_specs, embedding=embedding)
        t._protein_box_dims = lambda: protein_xy
        captured = {}
        t._grid_membrane = lambda counts, sapl, aspect: captured.update(
            counts=counts, sapl=sapl, aspect=aspect)
        t.build_grid_membrane()
        return captured

    def test_a_bare_build_is_sized_from_the_patch_tiling(self):
        got = self._sizes(False, {'patch_nlipids': {'upper': 100, 'lower': 100},
                                  'npatch': [2, 3], 'SAPL': 70.0})
        self.assertEqual(got['counts'], {'upper': 600, 'lower': 600})
        self.assertEqual(got['sapl'], 70.0)

    def test_a_bare_build_uses_the_configured_aspect_ratio(self):
        got = self._sizes(False, {'xy_aspect_ratio': 1.5})
        self.assertEqual(got['aspect'], 1.5)

    def test_an_embedding_build_is_sized_from_the_protein_footprint(self):
        # 100 x 50 box at 75 A^2 per lipid -> 5000/75 = 66.7 -> 67 lipids per leaflet
        got = self._sizes(True, {'SAPL': 75.0}, protein_xy=(100.0, 50.0))
        self.assertEqual(got['counts'], {'upper': 67, 'lower': 67})

    def test_an_embedding_build_matches_the_protein_box_aspect(self):
        """A square membrane around an elongated protein would waste lipids and box."""
        got = self._sizes(True, {'SAPL': 75.0}, protein_xy=(100.0, 50.0))
        self.assertAlmostEqual(got['aspect'], 0.5)

    def test_the_grid_is_symmetric_in_both_leaflets(self):
        got = self._sizes(True, {'SAPL': 60.0})
        self.assertEqual(got['counts']['upper'], got['counts']['lower'])


class TestAsymmetricStressFreeCounts(unittest.TestCase):
    """The calibration that makes an asymmetric membrane stress-free.

    Each symmetric calibration patch is tensionless by symmetry, so its relaxed area divided by
    its lipid count is that leaflet's preferred area-per-lipid.  At a common box area both
    leaflets are tensionless when each sits at its own preferred APL, which fixes the count ratio
    ``n_upper/n_lower = apl_lower/apl_upper``.  Getting this ratio wrong builds in exactly the
    differential stress the procedure exists to remove, and nothing downstream would catch it.
    """

    def _build(self, apl_upper=60.0, apl_lower=75.0, n_cal=100, embedding=False,
               protein_xy=(120.0, 60.0), drift=None, diag=None, **bilayer_specs):
        specs = {'patch_nlipids': {'upper': n_cal, 'lower': n_cal}, 'npatch': [1, 1]}
        specs.update(bilayer_specs)
        t = _task(bilayer_specs=specs, embedding=embedding,
                  specs={'diagnose_differential_stress': diag or {}})
        # n_leaflet is the count MEASURED after relaxation, which equilibrate_bilayer records and
        # the APL calibration divides by.  A relaxed patch always has one, so the stand-ins carry it
        # too; without it the calibration (correctly) warns that it is falling back to the requested
        # count, and these tests assert on warnings.
        t.patchA = mock.Mock(area=apl_upper * n_cal, area_drift=drift, n_leaflet=float(n_cal))
        t.patchB = mock.Mock(area=apl_lower * n_cal, area_drift=drift, n_leaflet=float(n_cal))
        t._protein_box_dims = lambda: protein_xy
        t.quilt = mock.Mock()
        t.diagnose_differential_stress = mock.Mock()
        captured = {}
        t._grid_membrane = lambda counts, sapl, aspect: captured.update(
            counts=counts, sapl=sapl, aspect=aspect)
        t.build_grid_membrane_asymmetric()
        return t, captured

    def test_the_leaflet_with_the_smaller_apl_gets_more_lipids(self):
        _t, got = self._build(apl_upper=60.0, apl_lower=75.0)
        self.assertGreater(got['counts']['upper'], got['counts']['lower'])

    def test_the_count_ratio_is_the_inverse_apl_ratio(self):
        _t, got = self._build(apl_upper=60.0, apl_lower=75.0, n_cal=100)
        # requested upper count is n_cal x npatch = 100; n_lower = 100 * 60/75 = 80
        self.assertEqual(got['counts'], {'upper': 100, 'lower': 80})

    def test_equal_preferred_areas_give_equal_counts(self):
        """A composition that happens to be balanced must not acquire an asymmetry."""
        _t, got = self._build(apl_upper=65.0, apl_lower=65.0)
        self.assertEqual(got['counts']['upper'], got['counts']['lower'])

    def test_the_requested_upper_count_honours_the_patch_tiling(self):
        _t, got = self._build(apl_upper=60.0, apl_lower=60.0, n_cal=100, npatch=[2, 2])
        self.assertEqual(got['counts']['upper'], 400)

    def test_an_embedding_build_sizes_both_leaflets_to_the_protein_box(self):
        # 120 x 60 = 7200 A^2; upper 7200/60 = 120, lower 7200/75 = 96
        _t, got = self._build(apl_upper=60.0, apl_lower=75.0, embedding=True,
                              protein_xy=(120.0, 60.0))
        self.assertEqual(got['counts'], {'upper': 120, 'lower': 96})
        self.assertAlmostEqual(got['aspect'], 0.5)

    def test_the_grid_is_laid_at_the_calibrated_area_not_loose(self):
        """Gridding ~15% loose left the quilt at ~0.64 g/cc and let water seep into the lateral
        gaps during the long condensation; the default is now a token clearance."""
        _t, got = self._build(apl_upper=60.0, apl_lower=75.0, n_cal=100)
        # target area = n_upper * apl_upper = 6000; box_SAPL = 1.05 * 6000 / max(100, 80)
        self.assertAlmostEqual(got['sapl'], 1.05 * 6000.0 / 100)

    def test_the_placement_clearance_is_configurable(self):
        _t, got = self._build(apl_upper=60.0, apl_lower=60.0, quilt_grid_slack=1.20)
        self.assertAlmostEqual(got['sapl'], 1.20 * 6000.0 / 100)

    def test_an_unequilibrated_calibration_cell_STOPS_the_build(self):
        """Changed 2026-10-13 from a warning to a hard stop.

        The classic symptom is two leaflets of different composition reporting near-equal APLs
        because one under-condensed -- which looks fine and is not. Warning about it and then
        sizing the grid from it anyway meant the failure surfaced far from its cause: an ex17
        calibration patch at area drift -2.50% sized the grid and the build died 2,100 steps
        into the quilt melt as a RATTLE failure on an arbitrary headgroup carbon.

        Full reasoning and the sibling cases in
        tests/unit/test_tasks/test_calibration_must_converge.py.
        """
        from pestifer.core.errors import PestiferBuildError
        with self.assertRaises(PestiferBuildError) as cm:
            self._build(drift=0.25)
        self.assertIn('did not converge', str(cm.exception))
        self.assertIn('upper', str(cm.exception))

    def test_a_settled_calibration_cell_is_silent(self):
        with self.assertNoLogs(LOGGER, level='WARNING'):
            self._build(drift=0.0)

    def test_an_unmeasured_drift_is_reported_but_NOT_fatal(self):
        """"Could not be measured" is a different condition from "measured and bad".

        It was silent before. It is now said out loud -- a build sized from an APL nobody could
        check should say so -- but it does not stop the build, because that would fail every
        configuration that never produced the measurement.
        """
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            self._build(drift=None)
        self.assertIn('no area-drift measurement', ''.join(cm.output))

    def test_the_stress_diagnostic_runs_only_when_asked(self):
        t, _got = self._build()
        t.diagnose_differential_stress.assert_not_called()
        t, _got = self._build(diag={'enabled': True})
        t.diagnose_differential_stress.assert_called_once()


#: a pass whose area had stopped moving: example 17 rep-01's relaxed pass, (rate, se, tcrit)
_RELAXED_AREA = (-0.054, 0.048, 2.306)
#: and one still relaxing: rep-01 straight after its quilt (the first 2 ns of its 20 ns run)
_RELAXING_AREA = (-1.95, 0.13, 2.306)


def _frames(lower, upper, nframes=24, check='closed', frame_ps=50.0, area_rate=_RELAXED_AREA):
    """What ``_leaflet_stress_frames`` returns: per-frame leaflet tensions (mN/m) and the check.

    ``lower``/``upper`` are scalars (constant over frames) or per-frame sequences.  The default
    ``frame_ps`` makes each 100-ps error-bar block two frames, so 24 frames give 6 blocks.  The
    default ``area_rate`` is a relaxed pass, so the drift gate stays out of tests about other
    things.
    """
    lo = np.asarray(lower, dtype=float) * np.ones(nframes) if np.ndim(lower) == 0 \
        else np.asarray(lower, dtype=float)
    up = np.asarray(upper, dtype=float) * np.ones(nframes) if np.ndim(upper) == 0 \
        else np.asarray(upper, dtype=float)
    if check == 'closed':
        check = {'deviation': np.array([0.5, -0.4, 0.3]), 'sem': np.zeros(3), 'nframes': nframes,
                 'real_only_deviation': np.array([190.0, 190.0, 150.0])}
    elif check == 'open':
        check = {'deviation': np.array([-86.0, -94.0, -71.0]), 'sem': np.zeros(3),
                 'nframes': nframes, 'real_only_deviation': np.zeros(3)}
    return dict(lower=lo, upper=up, check=check, nslabs=40, trough_offset=0.25,
                frame_ps=frame_ps, area_rate=area_rate)


class TestDifferentialStressDiagnostic(unittest.TestCase):
    """Diagnostic only: the membrane is never rebuilt, so what matters is that the advice it
    prints is arithmetically right, and that it prints none from a profile it cannot trust."""

    def _run(self, frames, n_upper=100, n_lower=100, processor='cpu', **diag):
        t = _task(provisions={'processor-type': processor})
        t.equilibrate_bilayer = mock.Mock()
        t.subcontroller = mock.Mock(tasks=[])
        t._leaflet_stress_frames = mock.Mock(return_value=frames)
        membrane = mock.Mock()
        membrane.box = [[0, 0, 0], [0, 0, 0], [0, 0, 100.0]]
        t.diagnose_differential_stress(membrane, n_upper, n_lower, diag)
        return t, membrane

    def test_the_diagnostic_is_skipped_on_a_gpu_build(self):
        """CUDA NAMD does not support pressureProfile; running it anyway would waste the pass."""
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            t, _m = self._run(_frames(0, 0), processor='gpu')
        self.assertIn('pressureProfile', ''.join(cm.output))
        t.equilibrate_bilayer.assert_not_called()

    def test_the_pass_writes_what_the_analysis_reads(self):
        """Aimed at the call site: the replay needs a DCD with the cell, the closure check needs
        PRESSAVG on the profile's cadence, and both need them in the pass the md task runs."""
        t, _m = self._run(_frames(0, 0), freq=250)
        npt = t.equilibrate_bilayer.call_args.kwargs['relaxation_protocol'][-1]['md']
        self.assertEqual(npt['dcdfreq'], 250)
        other = npt['other_parameters']
        self.assertEqual(other['pressureProfileFreq'], 250)
        self.assertEqual(other['outputPressure'], 250)
        self.assertEqual(other['DCDUnitCell'], 'yes')

    def test_a_missing_profile_is_reported_rather_than_silently_skipped(self):
        t = _task(provisions={'processor-type': 'cpu'})
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            self.assertIsNone(t._leaflet_stress_frames(None, True))
        self.assertIn('no usable pressure profile', ''.join(cm.output))

    def test_a_profile_that_does_not_close_gets_no_advice(self):
        """The fullElectFrequency-2 shape: -86 / -94 / -71 bar off NAMD's own tensor.  Its Dgamma
        is meaningless, so no lipid-count advice may be printed from it."""
        with self.assertLogs(LOGGER, level='INFO') as cm:
            _t, membrane = self._run(_frames(0, 200, check='open'))
        out = ''.join(cm.output)
        self.assertIn('does not reproduce', out)
        self.assertNotIn('Dgamma (upper-lower)', out)
        self.assertNotIsInstance(membrane.dgamma, float)

    def test_an_unchecked_profile_gets_no_advice(self):
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            _t, membrane = self._run(_frames(0, 200, check=None))
        self.assertIn('could not be checked', ''.join(cm.output))
        self.assertNotIsInstance(membrane.dgamma, float)

    def test_the_total_is_a_zero_check_once_the_profile_is_complete(self):
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(-1.0, 1.0))
        out = ''.join(cm.output)
        self.assertIn('gamma_total          = +0.000', out)
        self.assertIn('target ~0', out)
        self.assertIn('methyl trough', out)

    def test_without_the_reciprocal_term_nothing_is_advised(self):
        with self.assertLogs(LOGGER, level='INFO') as cm:
            _t, membrane = self._run(_frames(0, 200, check=None), reciprocal=False)
        out = ''.join(cm.output)
        self.assertIn('real-space only', out)
        self.assertIn('No leaflet-count change', out)
        self.assertNotIn('move ~', out)

    def test_a_pass_whose_area_is_still_relaxing_gets_no_advice(self):
        """Example 17's quilt certifies ~0.1 ns into a ~3 ns area relaxation, and Dgammas read
        there ran 20-45 mN/m more positive than relaxed ones.  The tensions are still reported;
        the move, the suggested ratio and the 'balanced' verdict are not."""
        with self.assertLogs(LOGGER, level='INFO') as cm:
            t, membrane = self._run(_frames(0, 200, area_rate=_RELAXING_AREA))
        out = ''.join(cm.output)
        self.assertIn('Dgamma (upper-lower)', out)
        self.assertIn('still relaxing', out)
        self.assertNotIn('move ~', out)
        self.assertNotIn('suggested_leaflet_ratio', t.outcome)
        self.assertAlmostEqual(t.outcome['dgamma_pass_area_rate_bound'], 1.95 + 2.306 * 0.13)
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(0, 0.01, area_rate=_RELAXING_AREA))
        self.assertNotIn('within the 95% interval of zero', ''.join(cm.output))

    def test_the_same_stress_on_a_relaxed_pass_is_advised(self):
        """The negative control for the test above: only the area drift differs."""
        with self.assertLogs(LOGGER, level='INFO') as cm:
            t, _m = self._run(_frames(0, 200, area_rate=_RELAXED_AREA))
        self.assertIn('move ~', ''.join(cm.output))
        self.assertIn('suggested_leaflet_ratio', t.outcome)

    def test_the_drift_gate_can_be_switched_off(self):
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(0, 200, area_rate=_RELAXING_AREA), area_rate_tol=0.0)
        self.assertIn('move ~', ''.join(cm.output))

    def test_an_unmeasurable_drift_gets_no_advice(self):
        """Positive evidence the membrane stopped moving, not the absence of evidence it did not."""
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(0, 200, area_rate=None))
        out = ''.join(cm.output)
        self.assertIn('could not be measured', out)
        self.assertNotIn('move ~', out)

    def test_the_measured_difference_is_recorded_on_the_membrane(self):
        _t, membrane = self._run(_frames(0, 20))
        self.assertAlmostEqual(membrane.dgamma, 20.0)

    def test_balanced_leaflets_are_reported_as_balanced(self):
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(5, 5))
        self.assertIn('look balanced', ''.join(cm.output))

    def test_an_imbalance_names_a_direction_and_a_count(self):
        """Direction is easy to get backwards, so it is worth stating the reasoning.

        gamma_leaflet ~ K_A*(A/A0 - 1), so the leaflet under *more* tension is the stretched one
        -- it has too few lipids for the area it is being held at.  Relieving it means moving
        lipids *into* it.  Here the upper leaflet carries the excess tension, so the advice is to
        move lipids from the lower to the upper.
        """
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(0, 200), n_upper=100, n_lower=100)
        out = ''.join(cm.output)
        self.assertIn('gamma_upper          = +200.000', out)
        self.assertIn('move ~', out)
        self.assertIn('from the lower to the upper', out)

    def test_a_dgamma_inside_its_noise_gets_no_advice(self):
        """The 3.30.0 ex17 replicas gave Dgamma +24.4, +17.3 and +1.6 mN/m, each printed with a
        lipid-count fix and no uncertainty.  A difference that the frames themselves cannot tell
        from zero must not turn into a rebuild recommendation."""
        # the sampled (second) half: a +20 mN/m mean buried in block-to-block scatter of 1000
        up = np.zeros(40)
        up[20:] = [20.0 + (1000.0 if (k // 4) % 2 else -1000.0) for k in range(20)]
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(0, up, nframes=40))
        out = ''.join(cm.output)
        self.assertIn('SE from 10 blocks of 100 ps', out)
        self.assertIn('within the 95% interval', out)
        self.assertNotIn('move ~', out)
        self.assertNotIn('look balanced', out)

    def test_too_few_frames_for_an_uncertainty_gets_no_advice(self):
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            self._run(_frames(0, 200, nframes=8))
        self.assertIn('Too short to act on', ''.join(cm.output))

    def test_a_short_pass_gets_no_advice_however_many_frames_it_has(self):
        """Measured on a 2 ns symmetric DMPC patch (2026-11-06): Dgamma's 100-ps window means
        scatter by ~21 mN/m, and blocks cut from inside one such window understate that by about
        half, so the old rule advised moving lipids in 30% of windows of an unstressed bilayer.
        Here 200 frames at 1 ps -- 100 ps analyzed, with a clean +200 that the old five-block
        rule would have acted on -- must get no advice, and must say how long a pass is needed."""
        with self.assertLogs(LOGGER, level='INFO') as cm:
            _t, membrane = self._run(_frames(0, 200, nframes=200, frame_ps=1.0), nsteps=100000)
        out = ''.join(cm.output)
        self.assertIn('Too short to act on', out)
        self.assertIn('nsteps to at least 500000 (1000 ps)', out)
        self.assertNotIn('move ~', out)
        self.assertAlmostEqual(membrane.dgamma, 200.0)    # still measured and recorded

    def test_the_threshold_is_students_t_not_two(self):
        """Five blocks give 4 degrees of freedom: 95% is 2.78 standard errors, not 2.  A Dgamma
        at 2.24 SE is inside it."""
        blocks = 1.0 + np.array([1.0, -1.0, 1.0, -1.0, 0.0])
        ratio = blocks.mean() / (blocks.std(ddof=1) / np.sqrt(5))
        self.assertTrue(2.0 < ratio < 2.776, ratio)
        up = np.r_[np.zeros(5), blocks]                     # 100-ps frames: one per block
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(0, up, nframes=10, frame_ps=100.0))
        out = ''.join(cm.output)
        self.assertIn('2.78 standard errors for 5 blocks', out)
        self.assertNotIn('move ~', out)

    def test_a_significant_dgamma_still_gets_advice(self):
        """Negative control for the two above: the gate must not swallow a real imbalance."""
        up = np.array([200.0 + (1.0 if k % 2 else -1.0) for k in range(40)])
        with self.assertLogs(LOGGER, level='INFO') as cm:
            self._run(_frames(0, up, nframes=40))
        self.assertIn('move ~', ''.join(cm.output))

    def test_the_suggested_count_follows_the_area_modulus(self):
        """dm = -Dgamma / [K_A * (1/n_up + 1/n_low)] -- a softer membrane needs more lipids
        moved for the same tension difference."""
        def suggested(K_A):
            with self.assertLogs(LOGGER, level='INFO') as cm:
                self._run(_frames(0, 200), area_modulus=K_A)
            line = next(l for l in cm.output if 'move ~' in l)
            return float(line.split('move ~')[1].split(' ')[0])
        stiff = suggested(_DEFAULT_AREA_MODULUS * 2)
        soft = suggested(_DEFAULT_AREA_MODULUS / 2)
        self.assertGreater(soft, stiff)
        self.assertAlmostEqual(soft / stiff, 4.0, places=1)


if __name__ == '__main__':
    unittest.main()


class TestLongLipidNamesReachPsfgen(unittest.TestCase):
    """A CHARMM lipid name longer than the PDB's four residue-name columns must reach psfgen
    whole.  Cut to four, ``SAPI24`` (PIP2) arrived as ``SAPI`` and psfgen built
    phosphatidylinositol -- 143 atoms and charge -1 instead of 150 and -4, with no error."""

    @staticmethod
    def _bilayer(upper, lower):
        from pestifer.molecule.bilayer import Bilayer
        b = Bilayer.__new__(Bilayer)
        b.slices = {'upper_leaflet': {'composition': [{'name': n} for n in upper]},
                    'lower_leaflet': {'composition': [{'name': n} for n in lower]}}
        return b

    def test_only_long_names_get_placeholders_and_they_are_stable(self):
        b = self._bilayer(['POPC', 'SAPI24', 'CHL1'], ['POPE', 'SAPI24', 'CER160'])
        self.assertEqual(b.pdb_resname_aliases(), {'CER160': 'Q001', 'SAPI24': 'Q002'})

    def test_do_psfgen_declares_each_alias_before_the_patch_script(self):
        t = _task()
        t.next_basename = lambda *a, **k: None
        t.basename = 'pg'
        lines, calls = [], {}
        pg = mock.Mock()
        pg.topologies = []
        pg.addline.side_effect = lambda ln: lines.append(ln)
        pg.usescript.side_effect = lambda name: lines.append(f'<usescript {name}>')
        pg.runscript.side_effect = lambda **kw: calls.update(kw) or 0
        t.get_scripter = lambda name: pg
        t.register_tops_streams_from_psfgen = lambda *a: None
        t.register = mock.Mock()
        t.register_tmpfiles_from_tcl = lambda *a: None
        state = SimpleNamespace(pdb=SimpleNamespace(path=SimpleNamespace(name='g.pdb')))
        t.get_current_artifact = lambda k: state
        patch = self._bilayer(['POPC', 'SAPI24'], ['POPC', 'SAPI24'])
        patch.addl_streamfiles = []
        patch.box, patch.origin = [[10, 0, 0], [0, 10, 0], [0, 0, 10]], [5, 5, 5]
        with tempfile.TemporaryDirectory() as d, mock.patch.object(MMS, 'cell_to_xsc'):
            os.chdir(d)
            t.do_psfgen(patch, 'patch')
        self.assertLess(lines.index('pdbalias residue Q001 SAPI24'),
                        lines.index('<usescript bilayer_patch>'))
        self.assertEqual(calls.get('lipid_placeholders'), 'Q001',
                         'the Tcl split must be told the placeholder is a lipid')

    def test_do_psfgen_stops_when_psfgen_fails(self):
        """The script's result was assigned and never tested, so a failed patch build registered
        a PSF/PDB that were never written and the failure surfaced stages later."""
        from pestifer.core.errors import PestiferBuildError
        t = _task()
        t.next_basename = lambda *a, **k: None
        t.basename = 'pg'
        pg = mock.Mock()
        pg.topologies = []
        pg.runscript.return_value = 1
        t.get_scripter = lambda name: pg
        t.register_tops_streams_from_psfgen = lambda *a: None
        t.register = mock.Mock()
        t.register_tmpfiles_from_tcl = lambda *a: None
        state = SimpleNamespace(pdb=SimpleNamespace(path=SimpleNamespace(name='g.pdb')))
        t.get_current_artifact = lambda k: state
        patch = self._bilayer(['POPC'], ['POPC'])
        patch.addl_streamfiles = []
        patch.box, patch.origin = [[10, 0, 0], [0, 10, 0], [0, 0, 10]], [5, 5, 5]
        cwd = os.getcwd()
        self.addCleanup(os.chdir, cwd)
        with tempfile.TemporaryDirectory() as d, mock.patch.object(MMS, 'cell_to_xsc'):
            os.chdir(d)
            with self.assertRaises(PestiferBuildError):
                t.do_psfgen(patch, 'patch')
            os.chdir(cwd)
        t.register.assert_not_called()


if __name__ == '__main__':
    unittest.main()


class TestMembraneSpansProteinGuard(unittest.TestCase):
    """The fit guard must read the *membrane's* box, and must fail legibly when there isn't one.

    Two defects, both live from v3.15.0 (``ca6c0b11``) until this test was written:

    1. It read ``get_current_artifact('state')``.  At that point in ``do()`` that key still holds
       the *protein's* state -- the membrane's is ``quilt_state`` -- so the guard compared the
       protein box against the protein footprint, which is ``2 * xydist`` by construction and
       passes however far the membrane condensed.  In practice it mostly did not even get that
       far: the orient step registers only psf and pdb, so there was no xsc and the check silently
       did nothing.  A guard that cannot fail is not a guard.
    2. ``cell_from_xsc`` returns ``(None, None)`` for an xsc with no cell -- a vacuum minimize
       writes an origin-only ``step o_x o_y o_z`` -- and the box was indexed unchecked, so a
       config that did leave such an xsc on the state got ``TypeError: 'NoneType' object is not
       subscriptable`` tens of lines from the cause, after (in the reported case) a 3h52m
       equilibration.
    """

    _PERIODIC = ('# NAMD extended system configuration output file\n'
                 '#$LABELS step a_x a_y a_z b_x b_y b_z c_x c_y c_z o_x o_y o_z\n'
                 '1000 {lx} 0 0 0 {ly} 0 0 0 100 0 0 0\n')
    # what a run with no periodic cell writes: the origin and nothing else
    _VACUUM = ('# NAMD extended system configuration output file\n'
               '#$LABELS step o_x o_y o_z\n'
               '1000 0 0 0\n')

    def _xsc(self, text):
        # a plain namespace, not a Mock: `name` is reserved in the Mock constructor
        fh = tempfile.NamedTemporaryFile('w', suffix='.xsc', delete=False)
        fh.write(text)
        fh.close()
        self.addCleanup(os.unlink, fh.name)
        return SimpleNamespace(name=fh.name, exists=lambda: True)

    def _task_with(self, artifacts, protein_xy=(100.0, 100.0), xydist=40.0):
        t = _task(_protein_xy=protein_xy, embed_specs={'xydist': xydist})
        t.get_current_artifact = lambda key: artifacts.get(key)
        return t

    def test_it_reads_the_membrane_state_not_the_protein_state(self):
        # the protein's state carries a box exactly 2*xydist larger than the protein -- the box the
        # quilt was sized from.  Reading it would pass vacuously; the membrane has condensed to a
        # box smaller than the protein and must be caught.
        protein = SimpleNamespace(xsc=self._xsc(self._PERIODIC.format(lx=180.0, ly=180.0)))
        membrane = SimpleNamespace(xsc=self._xsc(self._PERIODIC.format(lx=90.0, ly=90.0)))
        t = self._task_with({'state': protein, 'quilt_state': membrane})
        with self.assertRaises(PestiferBuildError) as cm:
            t._verify_membrane_spans_protein()
        self.assertIn('90.0', str(cm.exception))       # the membrane box, not the protein's

    def test_a_membrane_that_spans_the_protein_passes(self):
        membrane = SimpleNamespace(xsc=self._xsc(self._PERIODIC.format(lx=180.0, ly=180.0)))
        t = self._task_with({'quilt_state': membrane})
        t._verify_membrane_spans_protein()             # no raise

    def test_a_thin_but_positive_buffer_warns_and_proceeds(self):
        # 4 A clearance per side against a 40 A request: not a clash, but worth saying out loud
        membrane = SimpleNamespace(xsc=self._xsc(self._PERIODIC.format(lx=108.0, ly=108.0)))
        t = self._task_with({'quilt_state': membrane})
        with self.assertLogs(LOGGER, level='WARNING') as log:
            t._verify_membrane_spans_protein()
        self.assertIn('clearance', '\n'.join(log.output))

    def test_a_cell_less_xsc_fails_with_a_message_naming_the_file(self):
        membrane = SimpleNamespace(xsc=self._xsc(self._VACUUM))
        t = self._task_with({'quilt_state': membrane})
        with self.assertRaises(PestiferBuildError) as cm:
            t._verify_membrane_spans_protein()
        msg = str(cm.exception)
        self.assertIn('.xsc', msg)                     # names the file
        self.assertIn('no periodic cell', msg)         # says what was wrong

    def test_no_membrane_xsc_warns_rather_than_passing_silently(self):
        t = self._task_with({})
        with self.assertLogs(LOGGER, level='WARNING') as log:
            t._verify_membrane_spans_protein()
        self.assertIn('cannot verify', '\n'.join(log.output))

    def test_no_protein_footprint_means_no_embedding_to_check(self):
        t = self._task_with({}, protein_xy=None)
        t._verify_membrane_spans_protein()             # no raise, no warning needed


class TestProtocolMinimizeStepCount(unittest.TestCase):
    """`nsteps` on a protocol `minimize` stage must actually set the minimization length.

    The protocol schema has no `minimize` key and says `nsteps` means "minimization steps if
    ensemble is minimize"; the md task that runs the stage has both, and defaults `minimize` to
    1000.  So the count could not be set from a protocol at all: a 536k-atom quilt got the same
    1000 steps as a 49k-atom calibration patch and failed RATTLE on the NVT after it.
    """

    def _expanded(self, protocol):
        t = _task(provisions={'processor-type': 'cpu'}, substage_outcomes=[], basename='mms')
        t.next_basename = mock.Mock()
        t.get_current_artifact = lambda key: mock.Mock()
        t._guard_piercings = lambda p: p
        t.import_artifacts = mock.Mock()
        t._relaxed_area_drift = mock.Mock(return_value=None)
        sent = {}
        sub = mock.Mock(config={'user': {}})

        def reconfigure(tasklist):
            sent['tasklist'] = tasklist
            sub.tasks = [mock.Mock(taskname=next(iter(d)), outcome={}) for d in tasklist]
            for task in sub.tasks:
                task.get_current_artifact = lambda key: mock.Mock()

        sub.reconfigure_tasks.side_effect = reconfigure
        sub.do_tasks.side_effect = lambda: None
        t.subcontroller = sub
        with mock.patch.object(MMS, '_cell_or_raise',
                               return_value=([[10, 0, 0], [0, 10, 0], [0, 0, 10]], [0, 0, 0])):
            t.equilibrate_bilayer(mock.Mock(area=100.0, addl_streamfiles=[]), 'quilt', protocol)
        return [d['md'] for d in sent['tasklist'] if 'md' in d]

    def test_nsteps_sets_the_minimization_length(self):
        stages = self._expanded([{'md': {'ensemble': 'minimize', 'nsteps': 20000}}])
        self.assertEqual(stages[0].get('minimize'), 20000)
        self.assertNotIn('nsteps', stages[0], 'nsteps would be run as MD steps as well')

    def test_an_explicit_minimize_is_left_alone(self):
        stages = self._expanded([{'md': {'ensemble': 'minimize', 'minimize': 7, 'nsteps': 20000}}])
        self.assertEqual(stages[0].get('minimize'), 7)

    def test_a_dynamics_stage_keeps_its_nsteps(self):
        stages = self._expanded([{'md': {'ensemble': 'NVT', 'nsteps': 1000}}])
        self.assertEqual(stages[0].get('nsteps'), 1000)
        self.assertNotIn('minimize', stages[0])


class TestRelaxationStagesReachTheRunRecord(unittest.TestCase):
    """A membrane build's relaxation MD runs through a subcontroller whose task list is replaced on
    every ``equilibrate_bilayer`` call.  The stages' outcomes -- including an adaptive stage that
    hit its ceiling -- must be kept on the parent task, or ``run-record.json`` and the Methods
    draft built from it silently omit most of the build's MD."""

    class _Stage:
        def __init__(self, name):
            self.taskname, self.outcome = name, {}

        def override_taskname(self, name):
            self.taskname = name

        def get_current_artifact(self, key):
            return mock.Mock()

    def _run(self, t, bilayer_name, outcome):
        sub = t.subcontroller

        def reconfigure(tasklist):
            sub.tasks = [self._Stage(next(iter(d))) for d in tasklist]

        def run():
            # what the stages report as they finish: only the relaxation stage ran anything
            sub.tasks[2].outcome.update(outcome)

        sub.reconfigure_tasks.side_effect = reconfigure
        sub.do_tasks.side_effect = run
        bilayer = mock.Mock(area=100.0, addl_streamfiles=[])
        with mock.patch.object(MMS, '_cell_or_raise',
                               return_value=([[10, 0, 0], [0, 10, 0], [0, 0, 10]], [0, 0, 0])):
            t.equilibrate_bilayer(bilayer, bilayer_name,
                                  [{'membrane_equilibrate': {'nsteps': 100}}])

    def test_every_call_keeps_its_stages(self):
        t = _task(provisions={'processor-type': 'cpu'}, substage_outcomes=[], basename='mms')
        t.next_basename = mock.Mock()
        t.get_current_artifact = lambda key: mock.Mock()
        t._guard_piercings = lambda protocol: protocol
        t.import_artifacts = mock.Mock()
        t._relaxed_area_drift = mock.Mock(return_value=None)
        t.subcontroller = mock.Mock(config={'user': {}})
        self._run(t, 'patchA', {'adaptive': True, 'converged': True, 'steps': 4000})
        self._run(t, 'quilt', {'adaptive': True, 'converged': False, 'steps': 800000,
                               'stopped_because': 'CEILING'})
        from pestifer.core.run_record import protocol_from_tasks
        t.index = 7
        protocol = protocol_from_tasks([t])
        self.assertEqual([p['task'] for p in protocol],
                         ['make_membrane_system-membrane_equilibrate-patchA',
                          'make_membrane_system-membrane_equilibrate-quilt'])
        self.assertEqual([p['converged'] for p in protocol], [True, False])
        self.assertEqual({p['within'] for p in protocol}, {'make_membrane_system'})



class TestRingCheckDeleteIsSchemaChecked(unittest.TestCase):
    """`bilayer.ring_check_delete` must be walked, not merely declared: a mistyped value has to
    fail at config load, or it reaches `ring_check`, which would treat it as a deletion mode."""

    def _walk(self, value):
        import pathlib
        import yaml
        import pestifer
        from ycleptic.walkers import dwalk
        base = yaml.safe_load((pathlib.Path(pestifer.__file__).parent / 'schema' / 'base.yaml').read_text())
        cfg = {'tasks': [{'make_membrane_system': {'bilayer': {'ring_check_delete': value}}}]}
        dwalk(base, cfg)
        return cfg['tasks'][0]['make_membrane_system']['bilayer']['ring_check_delete']

    def test_a_valid_value_walks_clean(self):
        self.assertEqual(self._walk('piercee'), 'piercee')

    def test_a_mistyped_value_is_rejected_at_config_load(self):
        with self.assertRaises(Exception) as cm:
            self._walk('pierce')
        self.assertIn('pierce', str(cm.exception))


class TestEmbedZdistReachesTheScript(unittest.TestCase):
    """`embed.zdist` was declared (default 20) and never passed to `bilayer_embed.tcl`, which used
    its own 10.0 -- so the key did nothing and the documented default was not the one built."""

    class _Stop(Exception):
        pass

    def _runscript_kwargs(self, embed_specs):
        from unittest import mock
        t = _task(embed_specs=embed_specs)
        t._verify_membrane_spans_protein = lambda: None
        t.basename = 'b'
        t.next_basename = mock.Mock()
        t.register = mock.Mock()
        t.quilt = mock.Mock(addl_streamfiles=[])
        state = mock.Mock()
        t.get_current_artifact = lambda k: None if k == 'base_coordinates_dum' else state
        seen = {}

        def runscript(**kw):
            seen.update(kw)
            raise self._Stop()
        pg = mock.Mock()
        pg.runscript.side_effect = runscript
        t.scripters = {'psfgen': pg}
        with self.assertRaises(self._Stop):
            t.embed_protein()
        return seen

    def test_the_configured_zdist_is_passed(self):
        self.assertEqual(self._runscript_kwargs({'zdist': 17.5,
                                                 'z_ref_group': {'text': 'protein'}})['zdist'], 17.5)

    def test_the_script_reads_the_argument_it_is_passed(self):
        from importlib.resources import files as pkg_files
        tcl = (pkg_files('pestifer.resources') / 'tcl' / 'scripts' / 'bilayer_embed.tcl').read_text()
        self.assertIn('"-zdist"', tcl)


class TestLeafletRatio(unittest.TestCase):
    """``bilayer.leaflet_ratio`` on every route, aimed at the call sites.

    The diagnostic used to end its advice "rebuild with n_upper lowered and n_lower raised", and
    a tiled membrane -- every asymmetric build by default -- had no setting for either count.
    Example 17's converged build measured Dgamma -26.5 mN/m with nothing to turn.  A key that one
    route ignored would repeat that, so each route is tested where it consumes the value.

    It is an absolute ratio.  Its predecessor (``leaflet_ratio_scale``, never released)
    multiplied the patches' ratio, and three ex17 seeds then built 0.98, 1.03 and 1.06 from one
    value of it, with advice that disagreed from replica to replica.
    """

    def test_unset_is_none(self):
        self.assertIsNone(_task()._leaflet_ratio())
        self.assertEqual(_task(bilayer_specs={'leaflet_ratio': 1.056})._leaflet_ratio(), 1.056)

    def test_a_value_that_is_not_a_count_ratio_is_refused(self):
        """10 (a percentage) or 0.1 (a fraction of the wrong thing) is a typo, not a ratio."""
        for v in (10.0, 0.1, 0.0, -0.9):
            with self.subTest(v=v):
                with self.assertRaises(PestiferBuildError):
                    _task(bilayer_specs={'leaflet_ratio': v})._leaflet_ratio()

    def test_a_prebuilt_bilayer_refuses_it_before_doing_anything(self):
        t = _task(using_prebuilt_bilayer=True, patch=None,
                  bilayer_specs={'leaflet_ratio': 1.056})
        called = []
        for name in TestDo.STEPS:
            setattr(t, name, (lambda n=name: called.append(n)))
        t.get_current_artifact = lambda k: None
        t.pipeline = mock.Mock()
        with self.assertRaises(PestiferBuildError) as cm:
            t.do()
        self.assertIn('prebuilt', str(cm.exception))
        self.assertEqual(called, [])

    def test_the_tiled_route_hands_it_to_the_tiler(self):
        """The call site, not the tiler: quilt.py's own tests pin what the tiler does with it."""
        class _Stop(Exception):
            pass
        seen = {}

        def fake_build_quilt(*args, **kwargs):
            seen.update(kwargs)
            raise _Stop

        patch_obj = mock.Mock(midplane_ambiguous=[], cell=[60.0, 60.0, 90.0])
        reader = mock.Mock(return_value=mock.Mock(register=mock.Mock(return_value=patch_obj)))
        for specs, want in (({}, None), ({'leaflet_ratio': 1.056}, 1.056)):
            with self.subTest(specs=specs):
                seen.clear()
                t = _task(bilayer_specs=specs, patch=None, embedding=True,
                          patchA=mock.Mock(area_drift=0.0), patchB=mock.Mock(area_drift=0.0))
                t._protein_box_dims = lambda: (100.0, 100.0)
                t.get_current_artifact = lambda k: mock.Mock()
                with mock.patch.object(MMS, 'read_patch', reader), \
                        mock.patch.object(MMS, 'build_quilt', fake_build_quilt):
                    with self.assertRaises(_Stop):
                        t.build_tiled_membrane()
                self.assertIn('ratio', seen)
                self.assertEqual(seen['ratio'], want)

    def test_the_asymmetric_grid_sizes_from_it(self):
        """60/75 A^2 and 100 upper: the stress-free lower count is 80; at a requested 1.125 it
        is 100/1.125 = 89, whatever the APLs imply."""
        t, got = TestAsymmetricStressFreeCounts._build(self, apl_upper=60.0, apl_lower=75.0,
                                                       leaflet_ratio=1.125)
        self.assertEqual(got['counts'], {'upper': 100, 'lower': 89})
        self.assertEqual(t.outcome['leaflet_ratio'], 1.125)
        # the recorded APLs stay the preferred ones; only the sizing is shifted
        self.assertAlmostEqual(t.outcome['apl_upper'], 60.0)

    def test_the_asymmetric_grid_ratio_does_not_depend_on_the_apls(self):
        """The property the relative setting lacked: two calibrations that disagree build the
        same ratio when one is requested."""
        for apl_lower in (70.0, 75.0, 80.0):
            with self.subTest(apl_lower=apl_lower):
                _t, got = TestAsymmetricStressFreeCounts._build(
                    self, apl_upper=60.0, apl_lower=apl_lower, leaflet_ratio=1.125)
                self.assertEqual(got['counts'], {'upper': 100, 'lower': 89})

    def test_the_asymmetric_embedding_grid_sizes_from_it(self):
        t, got = TestAsymmetricStressFreeCounts._build(self, apl_upper=60.0, apl_lower=75.0,
                                                       embedding=True, protein_xy=(120.0, 60.0),
                                                       leaflet_ratio=1.125)
        ratio = got['counts']['upper'] / got['counts']['lower']
        self.assertAlmostEqual(ratio, 1.125, delta=0.02)

    def test_the_symmetric_grid_sizes_from_it(self):
        t = _task(bilayer_specs={'SAPL': 75.0, 'patch_nlipids': {'upper': 100, 'lower': 100},
                                 'npatch': [2, 3], 'leaflet_ratio': 0.81},
                  embedding=False)
        got = {}
        t._grid_membrane = lambda counts, sapl, aspect: got.update(counts=counts)
        t.build_grid_membrane()
        self.assertEqual(got['counts'], {'upper': 540, 'lower': 667})

    def test_a_ratio_far_from_the_calibration_is_warned_about(self):
        """60/75 implies 1.25; 2.0 is 1.6x that, 1.3 only 1.04x."""
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            TestAsymmetricStressFreeCounts._build(self, apl_upper=60.0, apl_lower=75.0,
                                                  leaflet_ratio=2.0)
        self.assertTrue(any('away from its calibrated packing' in l for l in cm.output))
        # the fixture's patches carry no drift, which warns on its own; only ours must be absent
        with self.assertLogs(LOGGER, level='WARNING') as cm:
            TestAsymmetricStressFreeCounts._build(self, apl_upper=60.0, apl_lower=75.0,
                                                  leaflet_ratio=1.3)
        self.assertFalse(any('away from its calibrated packing' in l for l in cm.output))

    def _advice(self, lower, upper, n_upper, n_lower, ratio=None):
        bs = {} if ratio is None else {'leaflet_ratio': ratio}
        t = _task(provisions={'processor-type': 'cpu'}, bilayer_specs=bs)
        t.equilibrate_bilayer = mock.Mock()
        t.subcontroller = mock.Mock(tasks=[])
        t._leaflet_stress_frames = mock.Mock(return_value=_frames(lower, upper))
        membrane = mock.Mock()
        membrane.box = [[0, 0, 0], [0, 0, 0], [0, 0, 100.0]]
        with self.assertLogs(LOGGER, level='INFO') as cm:
            t.diagnose_differential_stress(membrane, n_upper, n_lower, {})
        line = next(l for l in cm.output if 'move ~' in l)
        return t, line

    @staticmethod
    def _suggested(line):
        return float(line.split('leaflet_ratio: ')[1].split(' ')[0])

    def test_the_advice_names_an_absolute_ratio(self):
        """rep-02: 319 / 283 lipids, Dgamma -26.5 mN/m -> ~8 lipids upper to lower at the default
        K_A of 500, so the suggestion is the ratio after that move, (319 - dm) / (283 + dm)."""
        t, line = self._advice(13.25, -13.25, 319, 283)
        self.assertIn('from the upper to the lower', line)
        self.assertIn('this build: 319/283 = 1.127', line)
        dm = float(line.split('move ~')[1].split(' ')[0])
        self.assertAlmostEqual(self._suggested(line), (319 - dm) / (283 + dm), delta=0.002)
        self.assertLess(self._suggested(line), 319 / 283)
        self.assertEqual(t.outcome['suggested_leaflet_ratio'], round(self._suggested(line), 3))
        self.assertNotIn('n_upper lowered', line)
        self.assertNotIn('ratio_scale', line)

    def test_the_advice_does_not_depend_on_the_setting_the_build_used(self):
        """An absolute ratio does not compound: the same counts and stress give the same
        suggestion whatever the config said.  The relative setting had to multiply, and got
        it wrong whenever the patches it multiplied had moved."""
        _a, plain = self._advice(13.25, -13.25, 319, 283)
        _b, set_ = self._advice(13.25, -13.25, 319, 283, ratio=1.056)
        self.assertEqual(self._suggested(plain), self._suggested(set_))

    def test_the_advice_in_the_other_direction_raises_the_ratio(self):
        _t, line = self._advice(0, 26.5, 300, 300)
        self.assertIn('from the lower to the upper', line)
        self.assertGreater(self._suggested(line), 1.0)


class TestLeafletRatioReachesTheTask(unittest.TestCase):
    """Walk the real schema: example 17's config must arrive with its 1.056, and a config that
    names nothing with no ratio at all -- the task reads `bilayer_specs`, so a key the walk dropped
    or retyped would leave every build at the patches' ratio without a word."""

    @staticmethod
    def _walk(cfg):
        import yaml
        from importlib.resources import files as pkg_files
        from ycleptic.walkers import dwalk
        spec = yaml.safe_load(open(str(pkg_files('pestifer.schema').joinpath('base.yaml'))))
        dwalk(spec, cfg)
        mms = next(t['make_membrane_system'] for t in cfg['tasks'] if 'make_membrane_system' in t)
        return mms['bilayer']

    def test_example_17_arrives_with_its_ratio(self):
        import yaml
        from importlib.resources import files as pkg_files
        path = pkg_files('pestifer.resources').joinpath(
            'examples/17/inputs/hiv-mpertm3-membrane2.yaml')
        cfg = yaml.safe_load(open(str(path)))
        self.assertEqual(self._walk(cfg)['leaflet_ratio'], 1.056)

    def test_a_config_that_names_none_keeps_the_patches_ratio(self):
        cfg = {'tasks': [{'make_membrane_system': {'bilayer': {}}}]}
        bs = self._walk(cfg)
        self.assertIsNone(bs.get('leaflet_ratio'))
        self.assertIsNone(_task(bilayer_specs=bs)._leaflet_ratio())


class TestAreaModulusReachesTheDiagnostic(unittest.TestCase):
    """The diagnostic reads `diagnose_differential_stress.area_modulus` from the walked specs, so
    the schema default is what a build that names nothing actually gets -- the code constant is
    only the fallback for an unwalked dict.  The two must agree."""

    @staticmethod
    def _walk(cfg):
        import yaml
        from importlib.resources import files as pkg_files
        from ycleptic.walkers import dwalk
        spec = yaml.safe_load(open(str(pkg_files('pestifer.schema').joinpath('base.yaml'))))
        dwalk(spec, cfg)
        mms = next(t['make_membrane_system'] for t in cfg['tasks'] if 'make_membrane_system' in t)
        return mms['diagnose_differential_stress']

    def test_a_config_that_names_none_gets_the_default_and_it_matches_the_code(self):
        got = self._walk({'tasks': [{'make_membrane_system': {'bilayer': {}}}]})['area_modulus']
        self.assertEqual(got, _DEFAULT_AREA_MODULUS)
        self.assertEqual(got, 500.0)


class TestPassAreaRate(unittest.TestCase):
    """The drift the differential-stress gate reads, from an xst like NAMD's."""

    def _xst(self, areas, steps_per_frame=500, tilt=0.0):
        import tempfile
        fd, path = tempfile.mkstemp(suffix='.xst')
        os.close(fd)
        self.addCleanup(os.remove, path)
        with open(path, 'w') as f:
            f.write('# NAMD extended system trajectory file\n#$LABELS step a_x a_y a_z b_x b_y b_z\n')
            for i, a in enumerate(areas):
                L = float(np.sqrt(a))
                f.write(f'{i * steps_per_frame} {L} 0 0 {tilt} {L} 0 0 0 80 0 0 0\n')
        return path

    def test_a_shrinking_area_reads_its_rate_in_percent_per_ns(self):
        """2000 frames of 500 steps at 2 fs is 2 ns; 1% of 13000 A^2 lost over it is -0.5 %/ns."""
        from pestifer.tasks.make_membrane_system import _pass_area_rate
        n = 2000
        areas = 13000.0 * (1.0 - 0.01 * np.arange(n) / (n - 1))
        rate, se, tcrit = _pass_area_rate(self._xst(areas), 2.0)
        self.assertAlmostEqual(rate, -0.5, delta=0.01)
        self.assertLess(se, 0.01)
        self.assertAlmostEqual(tcrit, 2.306, places=3)

    def test_the_area_is_the_cross_product_not_a_x_times_b_y(self):
        """b_x does not change the area of a parallelogram with a along x."""
        from pestifer.tasks.make_membrane_system import _pass_area_rate
        areas = np.full(100, 13000.0)
        flat = _pass_area_rate(self._xst(areas), 2.0)
        tilted = _pass_area_rate(self._xst(areas, tilt=30.0), 2.0)
        self.assertAlmostEqual(flat[0], 0.0, places=6)
        self.assertAlmostEqual(tilted[0], 0.0, places=6)

    def test_too_few_frames_or_no_file_is_none(self):
        from pestifer.tasks.make_membrane_system import _pass_area_rate
        self.assertIsNone(_pass_area_rate(self._xst([13000.0] * 5), 2.0))
        self.assertIsNone(_pass_area_rate('/nonexistent.xst', 2.0))
