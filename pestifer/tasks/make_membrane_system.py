# Author: Cameron F. Abrams, <cfa2@drexel.edu>
"""
Definition of the :class:`MakeMembraneSystemTask` class for building lipid bilayer systems, optionally embedding a protein into the bilayer.

Usage is described in the :ref:`subs_buildtasks_make_membrane_system` documentation.
"""

import copy
import logging
import os
import numpy as np
from pathlib import Path
from scipy.stats import t as student_t

from .basetask import BaseTask
# from .terminate import TerminateTask

from ..charmmff.charmmffcontent import CHARMMFFContent

from ..core.artifacts import *
from ..core.errors import PestiferBuildError

from ..molecule.bilayer import Bilayer, BilayerSpecString, specstrings_builddict
from ..molecule.quilt import build_quilt, read_patch, write_quilt_pdb

from ..psfutil.psfcontents import get_toppar_from_psf

from ..scripters import PsfgenScripter, VMDScripter

from ..util import leafletstress, ppewald
from ..util.dcd import read_header
from ..util.density_convergence import membrane_leaflet_geometry, psf_contains_water
from ..util.util import cell_to_xsc,cell_from_xsc, protect_str_arg
from ..util.units import _UNITS_

sA2_ = _UNITS_['SQUARE-ANGSTROMS']

# Fractional lateral-area drift over the final half of a bilayer relaxation above which
# the cell is flagged as not yet equilibrated.  An unconverged calibration cell yields an
# untrustworthy preferred area-per-lipid, which in turn corrupts the stress-free leaflet
# counts of an asymmetric build (the failure mode where an under-relaxed cholesterol
# leaflet fails to condense and its APL comes out spuriously close to a pure-PC leaflet).
_AREA_CONVERGENCE_TOL = 0.005


def _as_float(v):
    """``float(v)`` for a real number, else ``None`` -- `record_outcome` drops None, so an
    unmeasured quantity is simply absent from the run record rather than recorded as a null.

    The type is checked rather than the truthiness, because a stand-in object answers `getattr`
    with something that is neither None nor a number and `float()` on it raises mid-build."""
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        return None
    return float(v)

# Assumed per-leaflet area-compressibility modulus K_A (mN/m), used only to translate a
# measured residual differential stress into a suggested leaflet-count adjustment.  In the
# advice's own formula K_A is the slope -dDgamma/d ln(n_upper/n_lower), so a measurement at two
# ratios gives it directly.  No one value fits every composition: a fluid monolayer sits near
# 120-250, and cholesterol-rich ones run several times stiffer.  The errors are not symmetric.
# Too soft a K_A suggests too large a move, and the next build comes back from the far side --
# 370 sent ex17 from 1.056 to 0.986, which read +60 mN/m relaxed against CHARMM-GUI's -20.
# Too stiff a K_A suggests too small a move, and repeated measurements close in from one side.
# So the default errs stiff.  The suggestion is a guide, not a fit; a composition that has been
# measured should set `diagnose_differential_stress.area_modulus` itself.
_DEFAULT_AREA_MODULUS = 500.0
#: Shortest block (ps) the differential-stress diagnostic averages Dgamma over to estimate its
#: standard error, and the fewest such blocks it will estimate one from.  Dgamma wanders slowly:
#: on a 2 ns symmetric DMPC patch (2026-11-06) its 100-ps window means scattered by 21 mN/m while
#: five 20-ps blocks of each window gave a median SE of 9, so the old rule (five blocks of
#: whatever was sampled, |Dgamma| > 2 SE) advised moving lipids in 30% of windows of a bilayer
#: with no differential stress.  Blocks of >= 100 ps with a Student-t threshold did so in 3%.
_DGAMMA_BLOCK_PS = 100.0
_DGAMMA_MIN_BLOCKS = 5
#: Default for ``diagnose_differential_stress.area_rate_tol``, in percent of lateral area per ns:
#: the 95% bound on the pass's area slope above which its Dgamma is not acted on.  Measured on
#: example 17 (2026-11-19, 2 ns windows, ten block means): straight after the quilt the area was
#: still falling 0.65-1.95 %/ns (bounds 1.08-2.25) in three replicas, and 20 ns later the same
#: three bounded at 0.16-0.60.  The unrelaxed windows read Dgamma 20-45 mN/m too positive.
_DEFAULT_PASS_AREA_RATE_TOL = 0.75
#: Blocks the pass's area series is cut into for that slope and its standard error.
_PASS_AREA_RATE_BLOCKS = 10

# Schema defaults for the two relaxation-stage task types, mirrored here so a protocol stage that
# names no temperature can still be told what it ran at.  THEY DIFFER, and that is the point:
# `md` is 300 K and `membrane_equilibrate` is 310 K, so "the default" is not a single number and
# assuming it is produced a build equilibrated at 310 K and diagnosed at 300 K with nothing in
# the config to show for it.  `_relaxation_temperature` is the only consumer; a test reads the
# schema and fails if either value moves there without moving here.
_MD_DEFAULT_TEMPERATURE = 300.0
_MEMBRANE_EQUILIBRATE_DEFAULT_TEMPERATURE = 310.0


def default_relaxation_protocol() -> list[dict]:
    """The protocol :meth:`MakeMembraneSystemTask.equilibrate_bilayer` runs when given none.

    Returned fresh on every call, never as a shared constant: the stage loop writes into each
    stage's dict (``addl_paramfiles``, ``other_parameters``, the ``minimize``/``nsteps``
    translation), so a module-level list would accumulate one bilayer's settings and hand them
    to the next.

    It is a function rather than an inline literal because two places need to know what an
    unconfigured relaxation does: the one that RUNS it, and
    :meth:`MakeMembraneSystemTask._relaxation_temperature`, which has to report the state point
    it ended at.  Note every stage here is an ``md`` stage naming no temperature, so an
    unconfigured quilt relaxes at the ``md`` default of 300 K -- not at ``membrane_equilibrate``'s
    310 K.  Keeping the two readers on one definition is what stops that from being guessed.
    """
    return [
        {'md': dict(ensemble='minimize', minimize=1000)},
        {'md': dict(ensemble='NVT', nsteps=1000)},
        {'md': dict(ensemble='NPT', nsteps=200)},
        {'md': dict(ensemble='NPT', nsteps=400)},
        {'md': dict(ensemble='NPT', nsteps=800)},
        {'md': dict(ensemble='NPAT', nsteps=1600)},
        {'md': dict(ensemble='NPAT', nsteps=3200)},
        {'md': dict(ensemble='NPAT', nsteps=6400)},
        {'md': dict(ensemble='NPAT', nsteps=12800)},
        {'md': dict(ensemble='NPAT', nsteps=25600)}]

# Minimum half-midplane gap (A) for deterministic grid placement.  The grid packer puts
# opposing-leaflet tail atoms at ``midplane_z +/- half_mid_zgap``; too small a gap makes
# them coincide, and the relaxation minimize then diverges (NaN forces -> segfault).
_MIN_GRID_HALF_MID_ZGAP = 1.0

logger = logging.getLogger(__name__)

def _cell_or_raise(xsc, what: str):
    """Read a periodic cell from an xsc, or fail with a message that names the file.

    :func:`~pestifer.util.util.cell_from_xsc` returns ``(None, None)`` for any xsc that carries no
    cell -- most commonly one written by a run with no periodic boundaries (a vacuum minimize
    writes an origin-only ``step o_x o_y o_z``, 4 columns), and also for a truncated file.  The
    callers here go straight on to index the box, so an unchecked ``None`` surfaces as a bare
    ``TypeError: 'NoneType' object is not subscriptable`` far from its cause -- after hours of
    equilibration, in the reported case.  Name the file and the reason instead.
    """
    box, origin = cell_from_xsc(xsc)
    if box is None:
        raise PestiferBuildError(
            f'{what}: {xsc} carries no periodic cell. An xsc written by a run with no periodic '
            f'boundaries (a vacuum minimize, say) holds only an origin -- "step o_x o_y o_z", 4 '
            f'columns -- and a truncated file reads the same way; a cell needs at least 13. Check '
            f'that this state came from a periodic run.')
    return box, origin



def _leaflet_stress_summary(lower, upper, frame_ps):
    """Second-half means of per-frame leaflet tensions, and the block standard error of Dgamma.

    ``lower`` and ``upper`` are per-frame leaflet tensions in mN/m, in time order (see
    :func:`pestifer.util.leafletstress.leaflet_tensions`), sampled every ``frame_ps`` ps.  The first
    half is discarded as equilibration.  Returns ``dict(total, lower, upper, dgamma, dgamma_se,
    nblocks, block_ps, tcrit, analyzed_ps, nframes)``, or ``None`` with no frames.

    The standard error comes from contiguous blocks at least ``_DGAMMA_BLOCK_PS`` long, and only
    when there are at least ``_DGAMMA_MIN_BLOCKS`` of them; otherwise ``dgamma_se`` is ``None``.
    Short blocks are correlated and understate it (see ``_DGAMMA_BLOCK_PS``).  ``tcrit`` is the
    two-sided 95% Student-t quantile for that many blocks, the threshold a Dgamma must exceed, in
    standard errors, to be told from zero.
    """
    lower, upper = np.asarray(lower, dtype=float), np.asarray(upper, dtype=float)
    n = len(lower)
    if n == 0:
        return None
    lo, up = lower[n // 2:], upper[n // 2:]
    dg = up - lo
    blen = max(1, int(np.ceil(_DGAMMA_BLOCK_PS / frame_ps - 1e-9)))
    nblocks = len(dg) // blen
    dgamma_se = tcrit = None
    if nblocks >= _DGAMMA_MIN_BLOCKS:
        tail = dg[len(dg) - nblocks * blen:]            # drop the earliest remainder
        blocks = tail.reshape(nblocks, blen).mean(axis=1)
        dgamma_se = float(np.std(blocks, ddof=1) / np.sqrt(nblocks))
        tcrit = float(student_t.ppf(0.975, nblocks - 1))
    return dict(total=float((lo + up).mean()), lower=float(lo.mean()), upper=float(up.mean()),
                dgamma=float(dg.mean()), dgamma_se=dgamma_se, nblocks=int(nblocks),
                block_ps=float(blen * frame_ps), tcrit=tcrit,
                analyzed_ps=float(len(dg) * frame_ps), nframes=int(len(dg)))


def _pass_area_rate(xst: str, timestep_fs: float, nblocks: int = _PASS_AREA_RATE_BLOCKS):
    """``(rate, se, tcrit)`` of a pass's lateral area, or ``None`` when it cannot be measured.

    ``rate`` is the slope of the lateral cell area, ``|a x b|_z``, in percent of the mean area per
    ns, regressed over ``nblocks`` contiguous block means of the WHOLE pass so that correlated xst
    frames do not shrink ``se``.  ``tcrit`` is the two-sided 95% Student-t quantile for that
    regression.  A membrane still relaxing when the pass starts reads a Dgamma that belongs to
    neither the built state nor the relaxed one, and this is how the diagnostic tells.
    """
    try:
        rows = [ln.split() for ln in open(xst) if ln.strip() and not ln.startswith('#')]
        if len(rows) < 2 * nblocks:
            return None
        v = np.array([[float(x) for x in r[:7]] for r in rows])
        steps = v[:, 0]
        area = np.abs(v[:, 1] * v[:, 5] - v[:, 2] * v[:, 4])
        groups = np.array_split(np.arange(len(steps)), nblocks)
        bt = np.array([steps[g].mean() for g in groups]) * float(timestep_fs) * 1.0e-6   # ns
        ba = np.array([area[g].mean() for g in groups])
        if float(np.ptp(bt)) <= 0.0 or not float(ba.mean()):
            return None
        coef, cov = np.polyfit(bt, ba, 1, cov=True)
        scale = 100.0 / float(ba.mean())
        return (float(coef[0] * scale), float(np.sqrt(cov[0, 0]) * scale),
                float(student_t.ppf(0.975, nblocks - 2)))
    except (OSError, ValueError, IndexError, np.linalg.LinAlgError):
        return None


def _profile_pass_files(tasks):
    """The NAMD config, log, DCD, xst and PSF of the last md stage in ``tasks`` that wrote a
    pressure profile, or ``None``.  Every md stage writes ``{basename}.namd/.log/.dcd/.xst`` in
    the working directory."""
    for t in reversed(list(tasks)):
        base = getattr(t, 'basename', None)
        if not isinstance(base, str) or not os.path.exists(f'{base}.namd'):
            continue
        with open(f'{base}.namd') as f:
            if not any(ln.split()[:1] and ln.split()[0].lower() == 'pressureprofile' for ln in f):
                continue
        state = t.get_current_artifact('state') if hasattr(t, 'get_current_artifact') else None
        psf = getattr(getattr(state, 'psf', None), 'name', None)
        files = dict(namd=f'{base}.namd', log=f'{base}.log', dcd=f'{base}.dcd', xst=f'{base}.xst',
                     psf=psf)
        if psf and all(os.path.exists(v) for v in files.values()):
            return files
        return None
    return None


#: Step count for the minimize spliced in to relax a just-rotated structure, used only when
#: the protocol's own minimize stage names none.  A rotation strains a few atoms locally, so
#: this does not need the step count a fresh grid does.
_RELAX_AFTER_ROTATION_STEPS = 1000

def _is_minimize_stage(stage):
    """True for a protocol stage that MINIMIZES.

    These are the stages a ring piercing can be created in -- a minimizer has no kinetic energy
    to respect a barrier with, and from a high-force start takes steps large enough to push an
    atom through a ring.  Dynamics cannot: the barrier is tens of kcal/mol against a kT of
    about 0.6 at membrane temperatures.
    """
    return str((stage.get('md') or {}).get('ensemble', '') or '').casefold() == 'minimize'

class MakeMembraneSystemTask(BaseTask):
    """
    A class for building a lipid bilayer system (with the grid packer),
    optionally embedding a protein into the assembled bilayer.
    """
    _yaml_header = 'make_membrane_system'
    """
    YAML header for the MakeMembraneSystemTask, used to identify the task in configuration files as part of a ``tasks`` list.
    """

    @staticmethod
    def _embed_requested(specs) -> bool:
        """True only if the specs describe an actual protein embedding.

        Mere presence of an ``embed`` block cannot signal intent: the ycleptic schema always
        materializes ``embed`` with default scalars (``xydist``, ``zdist`` ...) even
        when the user requests no embedding, so ``bool(specs.get('embed'))`` is always true on the
        real (schema-expanded) pipeline and would wrongly reject a legitimate bare-membrane build.
        A genuine embed instead carries a protein-*positioning* directive -- a head/tail z-axis
        selection, an explicit orient vector pair, a ``z_ref_group`` anchor, or an explicit
        ``no_orient`` opt-in -- none of which the schema fills by default.
        """
        embed = specs.get('embed') or {}
        if not isinstance(embed, dict):
            return False
        if embed.get('z_head_group') or embed.get('z_tail_group') or embed.get('no_orient'):
            return True
        orient = embed.get('orient') or {}
        if isinstance(orient, dict) and (orient.get('source') or orient.get('target')):
            return True
        zref = embed.get('z_ref_group') or {}
        return bool(isinstance(zref, dict) and zref.get('text'))

    @classmethod
    def pipeline_contract(cls, specs):
        from .pipeline_contract import TaskContract, STATE, SOLVATED
        # A genuine embed requires a protein state to insert; a bare membrane build is an origin
        # (embed detection ignores the schema's default `embed` scaffolding -- see _embed_requested).
        # This task never *discards* an incoming protein: at runtime it embeds whatever state is
        # present and only builds from scratch when none is, so discards_state stays False.  The
        # builder solvates the assembled system itself, so a prior solvation is suspect.
        return TaskContract(requires=(STATE,) if cls._embed_requested(specs) else (),
                            provides=(STATE, SOLVATED),
                            discards_state=False,
                            warn_if_present=(SOLVATED,))

    def provision(self, packet: dict):
        logger.debug(f'Provisioning MakeMembraneSystemTask with packet:')
        my_logger(packet, logger.debug)
        super().provision(packet)
        self.patchA: Bilayer = None
        self.patchB: Bilayer = None
        self.patch: Bilayer = None
        self.bilayer_specs: dict = self.specs.get('bilayer', {})
        self.embed_specs: dict = self.specs.get('embed', {})
        self.using_prebuilt_bilayer: bool = False
        self.progress = self.provisions.get('progress-flag', True)
        self.charmmff_content: CHARMMFFContent = self.resource_manager.charmmff_content
    
        if 'prebuilt' in self.bilayer_specs and 'pdb' in self.bilayer_specs['prebuilt']:
            logger.debug('Using prebuilt bilayer')
            self.using_prebuilt_bilayer = True
            self.quilt: Bilayer = Bilayer()
            # `register` RETURNS the artifact it made; the dict passed in is only the request.
            # Dereferencing the dict instead -- `quilt_state.xsc.path` on a dict -- is an
            # AttributeError on the first prebuilt build anyone runs (reported 2026-09-29 from
            # Picotte, against a restart config that supplies its own equilibrated bilayer).
            # Copy the supplied files into the run directory and register the COPIES.  A
            # registered artifact's path is what `make_tarball(remove=True)` deletes, and
            # `terminate` sweeps build intermediates that way -- so registering the user's own
            # paths made an ordinary build delete their prebuilt bilayer from the folder it
            # lives in.  Reported 2026-10-12 against a bilayer carrying 28 ns of GPU
            # calibration; the files survived only inside this run's tarball, and the siblings
            # not named here (.coor/.vel) stayed behind, so the source folder still looked
            # populated.  `continuation` has always done this for its five inputs; this is the
            # same idea's second consumer, written without it.
            quilt_state: StateArtifacts = self.register(
                dict(pdb=ensure_in_cwd(self.bilayer_specs['prebuilt']['pdb']),
                     psf=ensure_in_cwd(self.bilayer_specs['prebuilt']['psf']),
                     xsc=ensure_in_cwd(self.bilayer_specs['prebuilt']['xsc'])),
                key='quilt_state', artifact_type=StateArtifacts)
            self.quilt.box, self.quilt.origin = _cell_or_raise(
                quilt_state.xsc.path, 'prebuilt bilayer')
            self.quilt.area = self.quilt.box[0][0] * self.quilt.box[1][1]
            # Keep only the stream files that actually resolve.  A PSF built outside pestifer
            # can name one pestifer does not ship -- VMD's `toppar_water_ions_namd.str` is the
            # recurring case -- and passing it on puts a `topology <missing>` line in the embed
            # psfgen script, which dies with "Unable to open topology file" (reported
            # 2026-09-30 from an Env membrane restart).  `continuation` and `merge` already did
            # this; this branch did not.
            additional_topologies, _dropped = self.charmmff_content.stage_streamfiles_locally(
                get_toppar_from_psf(quilt_state.psf.name),
                context='make_membrane_system (prebuilt bilayer)')
            # these will be registered as artifacts when psfgen executes
            self.quilt.addl_streamfiles = additional_topologies
            # A prebuilt bilayer is taken as given -- it is supplied precisely because it has
            # already been equilibrated -- so neither relaxation protocol runs: both are read
            # inside build_patch/_grid_membrane, which this branch skips.  That is intended, but
            # it was silent, and a config carrying a `quilt:` protocol reasonably looks like it
            # will be used (reported 2026-09-29, alongside the AttributeError above).
            ignored = [n for n in ('patch', 'quilt')
                       if self.bilayer_specs.get('relaxation_protocols', {}).get(n)]
            if ignored:
                logger.warning(
                    f'bilayer.prebuilt is set, so the bilayer is used as supplied and '
                    f'bilayer.relaxation_protocols.{{{",".join(ignored)}}} will NOT run. '
                    f'Relax the bilayer before supplying it, or drop `prebuilt` to have pestifer '
                    f'build and relax one.')
        else:
            self.initialize()

    def initialize(self):
        """
        Initialize the MakeMembraneSystemTask by building the bilayer patch and quilt.
        This method sets up the bilayer patch based on the specifications provided in the configuration.
        If the bilayer is asymmetric, it builds two symmetric patches.
        It also sets up the quilt from the bilayer patch, which will be used for embedding proteins. 
        If a prebuilt bilayer is specified, it uses that instead of building a new one.
        """
        lipid_specstring = self.bilayer_specs.get('lipids', '')
        ratio_specstring = self.bilayer_specs.get('mole_fractions', '')
        conformers_specstring = self.bilayer_specs.get('lipid_conformers', '')
        solvent_specstring = self.bilayer_specs.get('solvents', 'TIP3')
        solvent_ratio_specstring = self.bilayer_specs.get('solvent_mole_fractions', '1.0')
        solvent_to_lipid_ratio = self.bilayer_specs.get('solvent_to_lipid_ratio', 32.0)
        patch_nlipids = self.bilayer_specs.get('patch_nlipids', dict(upper=100, lower=100))
        cation_name = self.bilayer_specs.get('cation', 'POT')
        anion_name = self.bilayer_specs.get('anion', 'CLA')
        neutralizing_salt = [cation_name, anion_name]
        salt_con = self.bilayer_specs.get('salt_con', 0.0)  # Molar concentration
        composition_dict = self.bilayer_specs.get('composition', {})

        if not composition_dict['upper_leaflet'] or not composition_dict['lower_leaflet']:
            logger.debug('No upper or lower leaflet specified in composition; building from memgen-format specstrings')
            composition_dict = specstrings_builddict(lipid_specstring,
                                                     ratio_specstring,
                                                     conformers_specstring,
                                                     solvent_specstring,
                                                     solvent_ratio_specstring)
        # Ensure the solvent chambers are present: an explicit `composition:` block specifies
        # only the leaflets, and the asymmetric branch below reads/swaps `upper_chamber`/
        # `lower_chamber` in place.  (Bilayer's constructor fills these in too, but now on its
        # own copy, so it no longer back-populates this shared dict.)
        if 'upper_chamber' not in composition_dict or 'lower_chamber' not in composition_dict:
            C = BilayerSpecString(specstring=solvent_specstring, fracstring=solvent_ratio_specstring)
            composition_dict.setdefault('upper_chamber', C.left)
            composition_dict.setdefault('lower_chamber', C.right)
        # Attach the per-leaflet target phase (Ld|Lo) to every leaflet species so the packer draws
        # the phase-specific conformer ensemble.  The phase rides along the composition list through
        # the asymmetric symmetrization swaps below (patchA gets the upper phase, patchB the lower).
        comp_spec = self.bilayer_specs.get('composition', {})
        for lyr, key in (('upper_leaflet', 'upper_leaflet_phase'),
                         ('lower_leaflet', 'lower_leaflet_phase')):
            phase = comp_spec.get(key, 'Ld')
            for d in composition_dict.get(lyr, []):
                d.setdefault('phase', phase)
            self._warn_phase_composition_mismatch(lyr, phase, composition_dict.get(lyr, []))
        logger.debug(f'Naive main composition dict:')
        my_logger(composition_dict, logger.debug)
        self.patch = Bilayer(composition_dict,
                             neutralizing_salt = neutralizing_salt,
                             salt_concentration = salt_con,
                             solvent_specstring = solvent_specstring,
                             solvent_ratio_specstring = solvent_ratio_specstring,
                             solvent_to_key_lipid_ratio = solvent_to_lipid_ratio,
                             leaflet_nlipids = patch_nlipids,
                             charmmffcontent = self.charmmff_content)
        # stash the construction kwargs so the grid packer can rebuild a Bilayer at the
        # full target-box size (direct grid, no patch->quilt tiling). deepcopy the
        # composition because the asymmetric branch below mutates it in place.
        self._bilayer_kwargs = dict(
            composition_dict=copy.deepcopy(composition_dict),
            neutralizing_salt=neutralizing_salt,
            salt_concentration=salt_con,
            solvent_specstring=solvent_specstring,
            solvent_ratio_specstring=solvent_ratio_specstring,
            solvent_to_key_lipid_ratio=solvent_to_lipid_ratio,
        )
        for spdb in self.patch.register_species_pdbs:
            self.register(spdb, key='species_pdb_for_packmol', artifact_type=PDBFileArtifact)
        logger.debug(f'Mature main composition dict:')
        my_logger(composition_dict, logger.debug)
        if self.patch.asymmetric:
            logger.debug(f'Requested patch is asymmetric; generating two symmetric patches')
            logger.debug(f'Symmetrizing bilayer to upper leaflet')
            composition_dict['lower_leaflet_saved'] = composition_dict['lower_leaflet']
            composition_dict['lower_chamber_saved'] = composition_dict['lower_chamber']
            composition_dict['lower_leaflet'] = composition_dict['upper_leaflet']
            composition_dict['lower_chamber'] = composition_dict['upper_chamber']
            self.patchA = Bilayer(composition_dict,
                                  neutralizing_salt = neutralizing_salt,
                                  salt_concentration = salt_con,
                                  solvent_specstring = solvent_specstring,
                                  solvent_ratio_specstring = solvent_ratio_specstring,
                                  solvent_to_key_lipid_ratio = solvent_to_lipid_ratio,
                                  leaflet_nlipids = patch_nlipids,
                                  charmmffcontent = self.charmmff_content)
            logger.debug(f'Symmetrizing bilayer to lower leaflet')
            composition_dict['upper_leaflet_saved'] = composition_dict['upper_leaflet']
            composition_dict['upper_chamber_saved'] = composition_dict['upper_chamber']
            composition_dict['lower_leaflet'] = composition_dict['lower_leaflet_saved']
            composition_dict['lower_chamber'] = composition_dict['lower_chamber_saved']
            composition_dict['upper_leaflet'] = composition_dict['lower_leaflet']
            composition_dict['upper_chamber'] = composition_dict['lower_chamber']
            self.patchB = Bilayer(composition_dict,
                                  neutralizing_salt = neutralizing_salt,
                                  solvent_specstring = solvent_specstring,
                                  solvent_ratio_specstring = solvent_ratio_specstring,
                                  solvent_to_key_lipid_ratio = solvent_to_lipid_ratio,
                                  leaflet_nlipids = patch_nlipids,
                                  charmmffcontent = self.charmmff_content)
            composition_dict['upper_leaflet'] = composition_dict['upper_leaflet_saved']
            composition_dict['upper_chamber'] = composition_dict['upper_chamber_saved']
            self.patch = None

    def do(self) -> int:
        """
        Execute the MakeMembraneSystemTask.
        """
        # as part of a list of tasks, this task expects to be fed a protein system to embed
        protein_state: StateArtifacts = self.get_current_artifact('state')
        if protein_state is None or protein_state.psf is None or protein_state.pdb is None:
            self.embedding = False
        else:
            self.embedding = True
            logger.debug(f'Using psf {protein_state.psf.name} and pdb {protein_state.pdb.name} as inputs')

        ratio = self._leaflet_ratio()     # validates it before anything expensive runs
        if self.using_prebuilt_bilayer and ratio is not None:
            raise PestiferBuildError(
                f'bilayer.leaflet_ratio is {ratio:g}, but this build uses a prebuilt '
                f'bilayer, whose leaflet counts are already fixed.  Remove it, or build the '
                f'bilayer here.')
        if not self.using_prebuilt_bilayer:
            self._refuse_settings_the_route_ignores()
        if self.embedding:
            self.orient_protein()
        if not self.using_prebuilt_bilayer:
            if self._quilt_method() == 'tile':
                # every leaflet is tiled from a relaxed patch: one patch for a symmetric
                # bilayer, patchA (upper) and patchB (lower) for an asymmetric one
                self.build_patch()
                self.build_tiled_membrane()
            # `quilt_method: grid` places the whole membrane on a lattice: a symmetric bilayer
            # is gridded directly, while an asymmetric one first calibrates two symmetric
            # patches to measure per-leaflet preferred areas, then grids at stress-free counts.
            # Either way the box is sized to the protein footprint when embedding.
            elif self.patch is not None:
                self.build_grid_membrane()
            else:
                self.build_patch()
                self.build_grid_membrane_asymmetric()
        if self.embedding:
            self.embed_protein()
        else:
            self.pipeline.rekey('quilt_state', 'state')
        return 0

    def _is_symmetric_by_construction(self, bilayer_name: str) -> bool:
        """Whether ``bilayer_name`` is meant to carry equal leaflets: every patch is, and so is
        the full membrane of a symmetric build."""
        return bilayer_name.startswith('patch') or getattr(self, 'patch', None) is not None

    def _quilt_method(self) -> str:
        """``tile`` or ``grid``, with ``auto`` (the default) resolved by symmetry; see
        ``bilayer.quilt_method``.

        A symmetric bilayer is gridded directly at its SAPL, as every build before 3.30 was: a fluid
        leaflet reaches its area per lipid quickly, and a tiled one inherits its patch's packing,
        which on example 16 (DMPC) settled near 52 A^2 and finished at 55.2 against 59.0 gridded
        (2026-10-29).  An asymmetric bilayer is tiled, because gridding one needs a per-leaflet
        area per lipid that an ordered or sterol-rich leaflet does not reach in a build's time
        (``docs/design/patch-quilting.md``).  ``initialize`` has already decided symmetry:
        ``patch`` is set only for a symmetric bilayer.
        """
        method = str((self.bilayer_specs or {}).get('quilt_method', 'auto'))
        if method == 'auto':
            return 'grid' if getattr(self, 'patch', None) is not None else 'tile'
        return method

    #: Outside this range a leaflet_ratio is not a lipid count ratio but a mistake (a percentage
    #: typed as a number, or lower/upper where upper/lower was meant); example 17 uses 1.056.
    _RATIO_RANGE = (0.5, 2.0)

    #: A requested ratio this far (as a factor) from the patches' own stress-free ratio is logged,
    #: since it means one leaflet is built well away from its calibrated packing.
    _RATIO_FAR = 1.25

    def _leaflet_ratio(self) -> float | None:
        """``bilayer.leaflet_ratio``: the leaflet count ratio n_upper/n_lower to build, in place of
        the stress-free ratio the calibration patches imply.  ``None`` (unset) keeps theirs.

        It exists because the stress-free ratio is taken from symmetric patches, and a leaflet does
        not pack in an asymmetric bilayer as it did in its own patch: example 17's rep-02, whose
        calibration had converged, measured Dgamma = -26.5 mN/m.  It is absolute, not a multiple
        of the patches' ratio, because that ratio is not reproducible for a slow-ordering leaflet:
        a relative setting (``leaflet_ratio_scale``, never released) built 0.98, 1.03 and 1.06 on
        three ex17 seeds.  The differential-stress diagnostic prints the value to set.  Every
        route honors it -- the tiler trims to it, the grids size from it -- so it is never
        accepted and then ignored.
        """
        v = (self.bilayer_specs or {}).get('leaflet_ratio')
        if v is None:
            return None
        v = float(v)
        lo, hi = self._RATIO_RANGE
        if not lo <= v <= hi:
            raise PestiferBuildError(
                f'bilayer.leaflet_ratio is {v:g}; it is n_upper/n_lower, the ratio of the two '
                f'leaflets\' lipid counts (example 17 uses 1.056), and anything outside '
                f'{lo:g}-{hi:g} is almost certainly a typo.')
        return v

    def _warn_if_ratio_far(self, ratio, stress_free_ratio, route):
        if ratio is None or not stress_free_ratio:
            return
        f = ratio / stress_free_ratio
        if max(f, 1.0 / f) > self._RATIO_FAR:
            logger.warning(f'bilayer.leaflet_ratio {ratio:g} is {f:.2f}x the stress-free ratio '
                           f'{stress_free_ratio:.3f} the {route} implies: one leaflet is built well '
                           f'away from its calibrated packing.  Check it against a measured '
                           f'differential stress.')

    @staticmethod
    def _scaled_apls(apl_upper, apl_lower, scale):
        """The two APLs a grid is sized from so that n_upper/n_lower comes out ``scale`` times
        apl_lower/apl_upper.  The shift is split evenly (sqrt each way), so the membrane's area
        stays about where the calibrated APLs put it."""
        r = float(np.sqrt(scale))
        return apl_upper / r, apl_lower * r

    def _refuse_settings_the_route_ignores(self):
        """Stop before any patch is built if the config sets something the chosen route ignores.

        ``bilayer.leaflet_apl`` supplies an area per lipid for the grid to be sized from.  A tiled
        membrane is sized from nothing of the kind -- its leaflets carry their patches' own packing
        -- so the setting would be accepted and do nothing, which is worse than refusing it (see
        the dead-schema-key notes in CLAUDE.md).  Checked here, not after the patches, so the
        mistake costs seconds rather than the hours a calibration patch takes.
        """
        if self._quilt_method() != 'tile':
            return
        apl = (self.bilayer_specs or {}).get('leaflet_apl') or {}
        given = {k: v for k, v in apl.items() if v is not None}
        if given:
            raise PestiferBuildError(
                f'bilayer.leaflet_apl is set ({given}), but a tiled membrane (quilt_method: tile, which '
                f'auto chooses for an asymmetric bilayer) is not sized from an area per lipid: each '
                f'leaflet is tiled from its relaxed '
                f'patch and keeps that patch\'s packing, so there is nothing for the value to replace. '
                f'Remove leaflet_apl, or set bilayer.quilt_method: grid to size a gridded membrane '
                f'from it.')

    def _orientation_align(self):
        """Build the :class:`~pestifer.objs.rottrans.RotTrans` ``ALIGN`` operation that orients the
        protein for embedding, or ``None`` if no orientation was requested.

        A general ``orient`` spec (``source``/``target`` vectors) takes precedence; otherwise the
        ``z_head_group``/``z_tail_group`` shorthand is mapped to an ALIGN that carries the
        tail->head axis onto the membrane normal ``[0, 0, 1]`` -- the same rotation the former
        ``Orient::orient``-based ``bilayer_orient`` script computed.
        """
        from ..objs.rottrans import RotTrans
        orient = self.embed_specs.get('orient', None)
        # A truthy (non-empty) source/target means an explicit orient spec was given; the
        # schema materializes an empty `orient: {source: [], target: []}` default even when
        # only z_head_group/z_tail_group was specified, so an emptiness check (not
        # `is not None`) is required to let the shorthand below take effect.
        if orient and orient.get('source') and orient.get('target'):
            return RotTrans(movetype='ALIGN', source=orient['source'], target=orient['target'])
        z_head_group = self.embed_specs.get('z_head_group', None)
        z_tail_group = self.embed_specs.get('z_tail_group', None)
        if z_head_group is not None and z_tail_group is not None:
            return RotTrans(movetype='ALIGN',
                            source=[z_tail_group, z_head_group],
                            target=[0.0, 0.0, 1.0])
        return None

    def orient_protein(self):
        """
        Orient the protein so that a chosen axis is aligned with the z-axis (membrane normal).
        The orientation is expressed as the ``ALIGN`` operation of the ``transrot`` mod (rotate a
        source vector onto a target vector, minimal roll-free rotation about the protein's center
        of mass) and emitted through the shared VMD scripter.
        The oriented protein structure is then saved as a new PDB file and registered as an artifact.
        """
        if self.embed_specs.get('no_orient', True):
            logger.debug('Skipping orientation of protein as per embed specs')
            return

        align = self._orientation_align()
        if align is None:
            logger.debug('No orient spec (or z_head_group/z_tail_group) specified; skipping orientation of protein')
            return

        self.next_basename('orient')
        logger.debug(f'Orienting protein')
        protein_state: StateArtifacts = self.get_current_artifact('state')
        protein_psf: str = protein_state.psf.name
        protein_pdb: str = protein_state.pdb.name
        vm: VMDScripter = self.scripters['vmd']
        vm.newscript(self.basename)
        vm.load_psf_pdb(protein_psf, protein_pdb, new_molid_varname='mOR')
        vm.write_rottrans(align, molid='mOR')
        vm.write_pdb(self.basename, 'mOR')
        vm.writescript(self.basename)
        self.register(self.basename, key='tcl', artifact_type=VMDScriptArtifact)
        result = vm.runscript()
        if result != 0:
            raise PestiferBuildError(f'vmd failed with result {result} for {self.basename}')
        self.register(self.basename, key='log', artifact_type=VMDLogFileArtifact)
        self.register(dict(
            psf=protein_psf,
            pdb=PDBFileArtifact(self.basename, pytestable=True)),
            key='state', artifact_type=StateArtifacts)

    def build_patch(self):
        """
        Build the symmetric calibration patch(es) used to measure per-leaflet preferred areas
        for an asymmetric grid membrane.  Each patch is placed on the grid, its PSF generated,
        and a short equilibration MD run so its relaxed area can be read back.
        """
        logger.debug(f'Bilayer specs:')
        my_logger(self.bilayer_specs, logger.debug)
        solution_gcc: float = self.bilayer_specs.get('solution_gcc',1.0)
        rotation_pm: float = self.bilayer_specs.get('rotation_pm',10.)
        half_mid_zgap: float = self.bilayer_specs.get('half_mid_zgap',1.0)
        SAPL: float = self.bilayer_specs.get('SAPL',75.0)
        xy_aspect_ratio: float = self.bilayer_specs.get('xy_aspect_ratio',1.0)
        relaxation_protocols: dict = self.bilayer_specs.get('relaxation_protocols',{})
        relaxation_protocol: dict = relaxation_protocols.get('patch',{})
        logger.debug('Relaxation protocols:')
        my_logger(relaxation_protocols, logger.debug)
        half_mid_zgap = self._grid_half_mid_zgap(half_mid_zgap)
        patch_protocol = relaxation_protocol or []
        # we now build the patch, or if asymmetric, two patches
        for patch, specbyte in zip([self.patch, self.patchA, self.patchB], ['', 'A', 'B']):
            if patch is None:
                continue
            patch.spec_out(SAPL=SAPL, xy_aspect_ratio=xy_aspect_ratio,
                            rotation_pm=rotation_pm, solution_gcc=solution_gcc,
                            half_mid_zgap=half_mid_zgap)
            self.grid_patch(patch, patch_name=f'patch{specbyte}', half_mid_zgap=half_mid_zgap)
            self.do_psfgen(patch, bilayer_name=f'patch{specbyte}')
            # deepcopy per patch: equilibrate_bilayer/the MD task mutate the stage dicts in place
            # (e.g. inject ensemble=NPgT during a membrane_equilibrate stage's do()), so a shared
            # protocol would leak patchA's mutations into patchB and fail patchB's schema re-validation.
            self.equilibrate_bilayer(patch, bilayer_name=f'patch{specbyte}',
                                     relaxation_protocol=copy.deepcopy(patch_protocol))

    def _guard_piercings(self, protocol):
        """Insert a ``ring_check`` after every MINIMIZATION in a gridded membrane's relaxation.

        **After minimizations, and only after minimizations.**  Threading a bond through a ring
        means pushing an atom through it against tens of kcal/mol of van der Waals repulsion.
        At 310-410 K, kT is about 0.6, so NVT/NPT/NPgT dynamics cannot do it: a piercing either
        comes out of the initial build or is driven in by a minimizer, which has no kinetic
        energy to respect a barrier with and from a high-force start takes steps large enough to
        pass straight through one.  Dynamics can only carry forward a piercing that already
        exists; it cannot create one.

        So checking before every dynamics stage -- which this did until now -- buys nothing for
        the stages themselves and costs a whole-system scan each time.  Checking after each
        minimize covers every point at which a piercing can appear, with no trailing check
        needed: if the protocol ends in dynamics, that dynamics cannot have introduced anything.

        **A check that rotated owes a minimize, and that minimize owes a check.**  An earlier
        version of this reasoned that "a rotation is a small rigid move chosen for fewest new
        clashes; the dynamics that follows relaxes it".  That is wrong, and example 17 measured
        how wrong on 2026-10-19.  A rotation is chosen for *fewest* new clashes, not *few*: the
        poses accepted in that build left 5, 2 and 3 new heavy-atom clashes, and one earlier pass
        accepted 24.  Those are unrelaxed overlaps, and dynamics does not get a chance to relax
        them gently -- the first NVT step sees them at full force.  patchB died with six RATTLE
        failures whose atoms are, every one, in or beside a branch the preceding check had
        rotated: atom 448 is literally one end of the rotation bond ``445-448`` (C27-C28 of
        SOPS L1-4), 470 is C216 of that same lipid, 19143 is C218 of SOPS L1-179 (rotated twice),
        and 350/7489/8475 are the SOPE and CHL1 neighbors they were pushed into.

        So the splice is a loop, not a sandwich::

            ring_check                 # clear what placement made, while it is clearable
            <the protocol's minimize>
            ring_check                 # did that minimize complete a near-threading?
            md: minimize               # relax whatever THAT check just rotated
            ring_check(resolve=False)  # verify -- and never rotate here

        The last pass must not resolve.  A rotation in it would be the very thing the loop
        exists to prevent: coordinates last changed by a rigid move that nothing minimized,
        handed straight to dynamics.  So it reports and stops instead, which is the right answer
        for what survives two rounds -- a doubly-threaded molecule (one hinge cannot undo two
        threadings) or a leaflet built far from its true SAPL.

        The extra round is cheap where it runs: a patch minimize is about 50 s and a quilt
        minimize about a minute, against multi-hour builds.
        """
        if not isinstance(protocol, list):
            return protocol
        guarded = []
        first_minimize = True
        for stage in protocol:
            if _is_minimize_stage(stage):
                # BEFORE: clear what placement made, while it is still clearable.  A minimizer
                # relieving a large overlap can complete a near-threading on the way down --
                # measured on an example-17 patchB, the opening minimize cleared 3 piercings
                # and created 2 from a structure that already had 9.  Those 2 were primed by
                # the grid placement; clearing the 9 first is what stops them.
                #
                # Before the FIRST minimize, though, whatever no move can clear is passed on
                # rather than fatal.  That minimize starts from a raw grid placement so far from
                # physical that its early steps pull bonds back OUT of rings as readily as they
                # push them in.  Measured on the same patchB with the corrected detector: 31
                # threadings as placed, 20 left after this check, 3 after the minimize -- one of
                # the 17 it removed was the last threading of CHL1 L1-199, which had been beyond every rigid move
                # up to 5 A.  Making that fatal stopped every replica of example 17 on 3.29.5
                # over a piercing the minimize and the check after it do clear.  Later minimizes act on
                # relaxed structures, so their checks stay fatal.
                guarded.append(self._ring_check_stage(
                    on_unresolved='continue' if first_minimize else 'stop'))
                first_minimize = False
            guarded.append(stage)
            if _is_minimize_stage(stage):
                # AFTER: and this is not a formality.  The same measurement says a minimize can
                # still complete a near-threading the pass before did not see, so the check
                # after it genuinely finds new ones -- it is the second half of a loop, not an
                # assertion.  If it fires, something nascent survived the pass before it.
                # cutoff 4.0 A: the piercing test accepts a bond only within ~3.5 A of the ring
                # center, so a slightly larger link-cell radius finds every piercing without the
                # ~10x cost of the schema default (10.0).
                guarded.append(self._ring_check_stage())
                # RELAX: that check may have rotated, and a rotation leaves new heavy-atom
                # clashes nothing has relieved.  Take the step count from the protocol's own
                # minimize so a build that needs a long minimization gets one here too.
                guarded.append({'md': dict(ensemble='minimize',
                                           nsteps=int((stage.get('md') or {}).get('nsteps', 0))
                                                  or _RELAX_AFTER_ROTATION_STEPS)})
                # VERIFY: strictly detect-only.  See the loop note in this method's docstring.
                guarded.append(self._ring_check_stage(resolve=False))
        return guarded

    def _ring_check_stage(self, resolve: bool = True, on_unresolved: str = 'stop') -> dict:
        """One spliced ``ring_check`` stage.

        Written once rather than at each splice point: three call sites carrying the same four
        keyword arguments is how the next one gets written with a different ``cutoff`` and
        nobody notices.

        ``delete`` comes from ``bilayer.ring_check_delete`` (default ``none``).  These stages are
        built here, not read from YAML, so until 3.29.8 they hardcoded ``delete='none'`` and the
        error telling the user to "change the delete setting" named a setting nothing could
        reach (reported against 3.29.1 from an asymmetric PIP2 build).  It applies to every
        resolving check.  On the deferring check before the first minimize it applies only past
        that check's ``defer_limit``: below it, what no move clears goes to the minimize, and above
        it, deleting is the alternative to stopping (that same PIP2 build deferred 254 threadings
        on 3.29.8, and its quilt minimize died in rattle2).  A verify-only check never changes the
        structure.
        """
        delete = 'none'
        if resolve:
            delete = str((getattr(self, 'bilayer_specs', None) or {}).get('ring_check_delete', 'none'))
        return {'ring_check': dict(segtypes=['lipid', 'glycan', 'protein'],
                                   delete=delete, cutoff=4.0, resolve=resolve,
                                   on_unresolved=on_unresolved)}

    def _grid_membrane(self, leaflet_nlipids, box_SAPL, aspect=None):
        """Grid, build, and relax a full-size membrane with the given per-leaflet counts.

        ``box_SAPL`` sizes the box: :meth:`Bilayer.spec_out` sets the lateral area to
        ``box_SAPL * leaflet_nlipids['upper']``.  Pass the upper leaflet's preferred APL as
        ``box_SAPL`` so that area is the stress-free box area for the requested upper count;
        the lower leaflet's (separately chosen) count then sits at its own preferred APL.
        ``aspect`` (Ly/Lx) defaults to the configured ``xy_aspect_ratio``; pass an explicit
        value to match a non-square target box (e.g. a protein footprint).  The result is
        registered as ``quilt_state`` and relaxed with the quilt protocol.

        Records what it was asked to build.  This is the one point BOTH sizing paths pass
        through -- :meth:`build_grid_membrane` (symmetric) and
        :meth:`build_grid_membrane_asymmetric` -- so recording here means neither can be
        extended later and quietly leave no trace, which is how this task came to write no run
        record at all.  The asymmetric path adds the APL provenance on top; `record_outcome`
        merges.
        """
        self.record_outcome(n_upper=int(leaflet_nlipids['upper']),
                            n_lower=int(leaflet_nlipids['lower']),
                            box_SAPL=float(box_SAPL),
                            aspect=_as_float(aspect),
                            embedding=bool(self.embedding))
        bs = self.bilayer_specs
        if aspect is None:
            aspect = bs.get('xy_aspect_ratio', 1.0)
        half_mid_zgap = self._grid_half_mid_zgap(bs.get('half_mid_zgap', 1.0))
        membrane = Bilayer(leaflet_nlipids=leaflet_nlipids,
                           charmmffcontent=self.charmmff_content, **self._bilayer_kwargs)
        membrane.spec_out(SAPL=box_SAPL, xy_aspect_ratio=aspect,
                          rotation_pm=bs.get('rotation_pm', 10.0),
                          solution_gcc=bs.get('solution_gcc', 1.0),
                          half_mid_zgap=half_mid_zgap)
        self.quilt = membrane
        for spdb in membrane.register_species_pdbs:
            self.register(spdb, key='species_pdb_for_packmol', artifact_type=PDBFileArtifact)
        self.grid_patch(membrane, patch_name='quilt', half_mid_zgap=half_mid_zgap)
        self.do_psfgen(membrane, bilayer_name='quilt')
        # the gridded membrane starts loose and condenses; stage the relaxation so the cell
        # never shrinks past NAMD's startup patch grid in a single run
        quilt_protocol = bs.get('relaxation_protocols', {}).get('quilt', {})
        self.equilibrate_bilayer(membrane, bilayer_name='quilt', relaxation_protocol=quilt_protocol)

    def build_tiled_membrane(self):
        """Build the full membrane by tiling relaxed patches; see ``docs/design/patch-quilting.md``.

        The upper leaflet is tiled from patchA's upper leaflet (or the one patch's, for a
        symmetric bilayer) and the lower from patchB's lower, each on its own patch's cell, and
        cropped to the target box.  :func:`~pestifer.molecule.quilt.build_quilt` removes every
        lipid that threads a ring or overlaps another across a crop seam or, for an asymmetric
        build, across the midplane where the two patches meet, and trims the fuller leaflet so
        both carry the same fraction of their stress-free counts.  The result is a lipids-only PDB
        registered as ``quilt_state`` -- the same hand-off the grid path makes -- so psfgen,
        solvation and the quilt relaxation are unchanged.

        **An unconverged patch is reported, not fatal.**  On the grid route the membrane is sized
        from each patch's area per lipid, so an unsettled one mis-sizes everything and the build
        stops.  Here the patch's structure is used, and an unsettled patch is still the best-packed
        thing available; the risk left is a leaflet ratio taken from patches that had not settled,
        which ``diagnose_differential_stress`` measures.  The drift is logged by
        :meth:`equilibrate_bilayer` and recorded here.
        """
        bs = self.bilayer_specs
        sources = {'upper': (self.patchA, 'patchA') if self.patch is None else (self.patch, 'patch'),
                   'lower': (self.patchB, 'patchB') if self.patch is None else (self.patch, 'patch')}
        read = {}
        for leaflet, (bilayer, name) in sources.items():
            if name not in read:
                st: StateArtifacts = self.get_current_artifact(f'{name}_state')
                read[name] = read_patch(st.psf.name, st.coor.name, st.xsc.name).register()
                amb = read[name].midplane_ambiguous
                if amb:
                    logger.warning(
                        f'{name}: {len(amb)} lipid(s) within 2 A of the midplane, assigned to a '
                        f'leaflet by which side they sit on: '
                        + ', '.join(f'{rn} (z {z:+.1f})' for _i, rn, z in amb[:10]))
            drift = getattr(bilayer, 'area_drift', None)
            if isinstance(drift, (int, float)) and abs(drift) > _AREA_CONVERGENCE_TOL:
                logger.warning(
                    f'{leaflet} leaflet: its patch ({name}) was still drifting {100 * drift:+.2f}% '
                    f'(tolerance {100 * _AREA_CONVERGENCE_TOL:.2f}%). Tiling it anyway: its '
                    f'structure is the best-packed one available. The leaflet ratio comes from the '
                    f'patches\' states, so an unsettled patch can leave differential stress; enable '
                    f'diagnose_differential_stress to measure it.')
        P_up, P_lo = read[sources['upper'][1]], read[sources['lower'][1]]
        if self.embedding:
            Lx, Ly = self._protein_box_dims()
        else:
            npatch = self._npatch()
            Lx, Ly = npatch[0] * P_up.cell[0], npatch[1] * P_up.cell[1]
        gap = float(bs.get('quilt_seam_gap', 2.0))
        # seam removals and the gap leave lateral room the relaxation closes, so the box is
        # enlarged once to compensate: the membrane relaxes to about the size asked for -- the box
        # that clears the protein, or npatch tiles (a one-patch box filled to 86% without this)
        ratio = self._leaflet_ratio()
        q = build_quilt(P_up, P_lo, Lx, Ly, gap, expand=True, ratio=ratio)
        self._warn_if_ratio_far(ratio, q.stress_free['upper'] / q.stress_free['lower'], 'patches')
        why = {}
        for leaflet, resname, reason, _detail in q.removed:
            why[reason] = why.get(reason, 0) + 1
        logger.info(
            f'Tiled membrane: box {q.Lx:.1f} x {q.Ly:.1f} A (seams in x: {q.seams[0]}, y: '
            f'{q.seams[1]}; gap {gap} A); upper {q.n_upper} lipids from {sources["upper"][1]}, '
            f'lower {q.n_lower} from {sources["lower"][1]}; ' + (
                f'each leaflet at {100 * q.fill:.1f}% of its stress-free count' if ratio is None else
                f'upper at {100 * q.n_upper / q.stress_free["upper"]:.1f}% and lower at '
                f'{100 * q.n_lower / q.stress_free["lower"]:.1f}% of their stress-free counts '
                f'(bilayer.leaflet_ratio {ratio:g}; the patches imply '
                f'{q.stress_free["upper"] / q.stress_free["lower"]:.3f})'))
        if q.removed:
            logger.info(
                f'Tiled membrane: removed {len(q.removed)} lipid(s) -- '
                + ', '.join(f'{n} {r}' for r, n in sorted(why.items()))
                + ' (pierce: threaded a ring across a seam; clash: atoms under 0.3 A across a seam; '
                  'ratio: trimmed at a box edge to equalize the leaflets)')
            for leaflet, resname, reason, detail in q.removed:
                if reason != 'ratio':
                    logger.debug(f'  removed {leaflet} {resname}: {reason} {detail}')
        self.record_outcome(
            quilt_method='tile', n_upper=int(q.n_upper), n_lower=int(q.n_lower),
            embedding=bool(self.embedding), quilt_box=[float(q.Lx), float(q.Ly), float(q.Lz)],
            quilt_seams=[bool(q.seams[0]), bool(q.seams[1])], quilt_seam_gap=gap,
            quilt_fill=float(q.fill), quilt_removed=why, leaflet_ratio=ratio,
            apl_upper=float(1.0 / P_up.density()), apl_lower=float(1.0 / P_lo.density()),
            apl_upper_source=sources['upper'][1], apl_lower_source=sources['lower'][1],
            apl_upper_drift=_as_float(getattr(sources['upper'][0], 'area_drift', None)),
            apl_lower_drift=_as_float(getattr(sources['lower'][0], 'area_drift', None)),
            apl_upper_area_rate=_as_float(getattr(sources['upper'][0], 'area_rate', None)),
            apl_lower_area_rate=_as_float(getattr(sources['lower'][0], 'area_rate', None)),
            area_convergence_tol=_AREA_CONVERGENCE_TOL)
        membrane = Bilayer(leaflet_nlipids=dict(upper=q.n_upper, lower=q.n_lower),
                           charmmffcontent=self.charmmff_content, **self._bilayer_kwargs)
        membrane.box, membrane.origin = q.box, q.origin
        self.next_basename('tile-quilt')
        write_quilt_pdb(q, f'{self.basename}.pdb', aliases=membrane.pdb_resname_aliases())
        self.register(dict(pdb=PDBFileArtifact(self.basename, pytestable=True)),
                      key='quilt_state', artifact_type=StateArtifacts)
        self.quilt = membrane
        self.do_psfgen(membrane, bilayer_name='quilt')
        quilt_protocol = bs.get('relaxation_protocols', {}).get('quilt', {})
        self.equilibrate_bilayer(membrane, bilayer_name='quilt', relaxation_protocol=quilt_protocol)
        diag_specs = self.specs.get('diagnose_differential_stress', {})
        if self.patch is None and diag_specs.get('enabled', False):
            self.diagnose_differential_stress(self.quilt, q.n_upper, q.n_lower, diag_specs)

    @staticmethod
    def _warn_phase_composition_mismatch(leaflet, phase, species):
        """Warn if the requested phase is physically at odds with the leaflet's sterol content.

        A cholesterol-rich leaflet declared Ld will order (drift toward Lo) during equilibration; a
        sterol-poor leaflet declared Lo will not hold order.  Warning only -- the declared phase is
        honored (the user may have reasons; the build proceeds).
        """
        STEROLS = {'CHL1', 'CHM1', 'ERG', 'CHOL'}
        sterol_frac = sum(float(d.get('frac', 0.0)) for d in species if d.get('name') in STEROLS)
        if phase == 'Ld' and sterol_frac >= 0.30:
            logger.warning(f'{leaflet}: phase Ld requested but sterol fraction is {sterol_frac:.0%} '
                           f'(cholesterol-rich) -- expect the leaflet to order (drift toward Lo) '
                           f'during equilibration; consider phase: Lo')
        elif phase == 'Lo' and sterol_frac < 0.15:
            logger.warning(f'{leaflet}: phase Lo requested but sterol fraction is only '
                           f'{sterol_frac:.0%} -- a sterol-poor leaflet may not hold the ordered '
                           f'(Lo) state; consider phase: Ld')

    def _protein_box_dims(self):
        """Lateral (Lx, Ly) the gridded membrane must span to embed the oriented protein:
        the protein's xy extent plus ``embed.xydist`` margin on each side (the same sizing
        the quilt uses, but applied directly so no patch tiling is needed)."""
        margin = self.embed_specs.get('xydist', 10.0)
        state: StateArtifacts = self.get_current_artifact('state')
        xs, ys = [], []
        with open(state.pdb.name) as fh:
            for ln in fh:
                if ln.startswith(('ATOM', 'HETATM')):
                    xs.append(float(ln[30:38]))
                    ys.append(float(ln[38:46]))
        pro_Lx, pro_Ly = max(xs) - min(xs), max(ys) - min(ys)
        Lx, Ly = pro_Lx + 2 * margin, pro_Ly + 2 * margin
        # remember the protein's bare footprint so embed_protein can verify the equilibrated
        # (condensed) box still spans it -- guards against a leaflet APL being overestimated,
        # which would over-condense the quilt tighter than the protein.
        self._protein_xy = (pro_Lx, pro_Ly)
        logger.info(f'Sizing gridded membrane to protein {pro_Lx:.1f} x {pro_Ly:.1f} A '
                    f'+ {margin} A margin -> box {Lx:.1f} x {Ly:.1f} A')
        return Lx, Ly

    def _npatch(self):
        """Return the ``[nx, ny]`` patch tiling used to size a non-embedding build,
        defaulting to ``[1, 1]`` when ``npatch`` is unset, empty (the schema default
        for a list type), or malformed."""
        npatch = self.bilayer_specs.get('npatch') or [1, 1]
        if len(npatch) != 2:
            npatch = [1, 1]
        return npatch

    def build_grid_membrane(self):
        """Build a symmetric full-size membrane directly by grid placement, bypassing the
        patch -> quilt tiling.  When embedding a protein the box is sized to the protein
        footprint + margin; otherwise it is sized from ``npatch`` x the patch size.  The
        corresponding number of lipids per leaflet is gridded directly."""
        bs = self.bilayer_specs
        SAPL = bs.get('SAPL', 75.0)
        if self.embedding:
            Lx, Ly = self._protein_box_dims()
            n_target = int(round(Lx * Ly / SAPL))
            aspect = Ly / Lx
        else:
            patch_nlipids = bs.get('patch_nlipids', dict(upper=100, lower=100))
            npatch = self._npatch()
            n_target = int(round(patch_nlipids['upper'] * npatch[0] * npatch[1]))
            aspect = bs.get('xy_aspect_ratio', 1.0)
        # a symmetric bilayer has one composition, so its stress-free ratio is 1; a
        # leaflet_ratio replaces it, split evenly so the geometric mean stays n_target
        ratio = self._leaflet_ratio()
        self._warn_if_ratio_far(ratio, 1.0, 'symmetric composition')
        r = float(np.sqrt(1.0 if ratio is None else ratio))
        counts = dict(upper=int(round(n_target * r)), lower=int(round(n_target / r)))
        logger.debug(f'build_grid_membrane: {counts} lipids per leaflet (aspect {aspect:.2f}, '
                     f'leaflet_ratio {ratio})')
        self.record_outcome(leaflet_ratio=ratio)   # the counts: _grid_membrane
        self._grid_membrane(counts, SAPL, aspect)

    @staticmethod
    def _apply_leaflet_apl_override(bs, apl_upper, apl_lower):
        """Replace either calibrated APL with one the user supplied under ``bilayer.leaflet_apl``.

        Both values already flow through the stress-free count logic below, so this is an
        injection point on two existing variables, not new machinery.  It exists because a small
        calibration patch systematically mis-states the APL of some mixtures: measured for a PIP2
        mix, 45.63 on the patch against 43.47 on a 700-lipid bilayer, a 10% error that left one
        leaflet ~5% under-filled.  Someone who has already equilibrated a large bilayer of the
        same composition holds a better number than this task can derive.

        **The calibration is not skipped, and neither is its convergence gate.**  They run first
        and this replaces only the resulting number, so an override can never suppress the report
        that the calibration it displaces had not settled.

        **Why this exists at all, which changed between being written and being landed.**  It was
        built, then reverted on the argument that it routed around a defect the plateau gate would
        fix.  That argument was wrong on the facts: the gate WAS enabled in the run that motivated
        it, and the patch still over-stated the APL by ~4.7%.  Worse, the calibration can be
        confidently wrong while reporting itself converged, because the convergence metric is a
        difference of adjacent-window means and so shrinks the earlier you stop (see
        :meth:`MembraneEquilibrateTask.area_rate`).  Example 17's patchA, 100 lipids per leaflet,
        against its own six gate-off 2.5M-step references (APL 41.0-42.4, rate 0.008-0.175
        %/100k, i.e. actually settled):

            gated CONVERGED at    certified APL      error
                 51,540              44.44           +6%
                 83,590              43.36           +3%
                140,190              48.00          +15%
                165,520              46.28          +11%
                191,870              46.54          +12%

        Always high, by 3-15%, and not monotone in the stopping point.  A short calibration patch
        cannot currently be trusted to produce the APL of the mixture it models, and someone who
        has equilibrated a large bilayer of the same composition holds a better number than this
        task can derive.

        An earlier version of this docstring cited "a patch converged at 88,210 steps certifying
        50.53 A^2 against a truth near 43".  That is wrong and is corrected here: 88,210 is a step
        number from a gate-off run, where nothing converged and the area was not even measured;
        50.53 is **patchB's** APL (the lower leaflet, a different composition) while 43 is
        patchA's reference, so the two were never comparable.  Measured like for like, patchB
        converges at 301,510 steps certifying 50.83 against 5M-step references of 51.9-52.5 --
        about 2% LOW.  The high-side bias is demonstrated for patchA, not for both.

        **What pestifer still cannot do is check the number you give it.**  So the supplied value
        and the one it displaced are both logged with the percentage between them, and the source
        is carried per leaflet into the log line and the run record -- a built system should never
        leave a reader guessing whether its APL was earned or asserted.  A supplied APL far from
        the calibrated one is either the patch being wrong, which is the case this is for, or the
        supplied value being wrong; the reader needs both numbers to tell which.
        """
        source = {'upper': 'calibrated', 'lower': 'calibrated'}
        spec = (bs or {}).get('leaflet_apl') or {}
        if not spec:
            return apl_upper, apl_lower, source
        out = {'upper': apl_upper, 'lower': apl_lower}
        for which in ('upper', 'lower'):
            given = spec.get(which)
            if given is None:
                continue
            given = float(given)
            if given <= 0.0:
                raise ValueError(f'bilayer.leaflet_apl.{which} must be positive, got {given}')
            calibrated = out[which]
            pct = 100.0 * (given - calibrated) / calibrated
            logger.warning(
                f'OVERRIDE: {which} leaflet APL supplied as {given:.2f} {sA2_}, replacing the '
                f'{calibrated:.2f} {sA2_} calibrated from the relaxed patch ({pct:+.1f}%). '
                f'pestifer cannot verify that the supplied value came from a converged run; the '
                f'patch calibration above still ran and its convergence is reported there.')
            out[which] = given
            source[which] = 'supplied'
        return out['upper'], out['lower'], source

    def build_grid_membrane_asymmetric(self):
        """Build a stress-free asymmetric membrane directly by grid placement.

        ``build_patch`` has already relaxed two symmetric calibration patches -- ``patchA``
        (upper composition) and ``patchB`` (lower composition) -- and recorded their
        equilibrium areas.  Each symmetric patch is tensionless by symmetry, so its
        equilibrium area / lipid count gives the leaflet's preferred area-per-lipid (APL).
        At a common box area both leaflets are tensionless when each is at its own preferred
        APL, i.e. ``n_leaflet = box_area / APL_leaflet``; placing ``n_upper`` and ``n_lower``
        in that ratio gives zero differential stress by construction (to first order; a
        pressure-profile diagnostic can follow).

        When embedding a protein the common box area is sized to the protein footprint +
        margin (so the relaxed membrane is just large enough to embed into); otherwise it is
        sized from the requested upper count (``patch_nlipids`` x ``npatch``).
        """
        bs = self.bilayer_specs
        patch_nlipids = bs.get('patch_nlipids', dict(upper=100, lower=100))
        npatch = self._npatch()
        # Divide each patch's area by the lipids IT actually ended with, not by the requested
        # count: ring_check deletes piercing lipids during the patch protocol.  Two separate errors
        # lived in the old `n_cal = patch_nlipids['upper']` -- it ignored those deletions, and it
        # divided patchB by the UPPER request, so a config with different upper/lower requests
        # mis-scaled the lower leaflet as well.  Falling back per leaflet keeps the second fixed
        # even when a count could not be measured.
        def _divisor(patch, which):
            # Only a real number counts.  `getattr` on a stand-in object hands back something
            # truthy that is not a count, and `float()` on it raises inside the calibration --
            # so the type is checked rather than the truthiness.
            n = getattr(patch, 'n_leaflet', None)
            if isinstance(n, (int, float)) and not isinstance(n, bool) and n > 0:
                return float(n)
            logger.warning(f'{which} patch lipid count unmeasured; falling back to the requested '
                           f'patch_nlipids ({patch_nlipids[which]}), which ring_check deletions '
                           f'make too large -- the calibrated APL will read low')
            return float(patch_nlipids[which])

        n_cal_upper = _divisor(self.patchA, 'upper')
        n_cal_lower = _divisor(self.patchB, 'lower')
        apl_upper = self.patchA.area / n_cal_upper
        apl_lower = self.patchB.area / n_cal_lower
        # An unconverged calibration STOPS the build.  The whole grid is sized from these two
        # numbers, so a calibration cell that never equilibrated does not produce a slightly
        # worse membrane -- it produces one built to the wrong size, and the failure surfaces
        # far from its cause.  Observed 2026-10-12: a patchA that hit its step ceiling at area
        # drift -2.50% (five times this tolerance, precision UNMET) sized the grid anyway, and
        # the build died 2,100 steps into the quilt melt as a RATTLE failure on an arbitrary
        # headgroup carbon, with nothing at the crash site pointing back at the calibration.
        #
        # This is the same judgment already made for `_verify_params_cover_psf`, and for the
        # same reason: the condition is fatal to the build regardless, so the only question is
        # whether it fails somewhere it can be diagnosed.  Every failing leaflet is reported,
        # not just the first, because NAMD dying on one term and hiding the rest is exactly
        # what that check exists to avoid.
        #
        # `drift is None` means the metric could not be measured, which is a different
        # condition from "measured and bad" and is not made fatal here.
        unconverged = []
        for patch, lname, apl in ((self.patchA, 'upper', apl_upper),
                                  (self.patchB, 'lower', apl_lower)):
            drift = getattr(patch, 'area_drift', None)
            if drift is None:
                logger.warning(f'Calibration cell for the {lname} leaflet reported no area-drift '
                               f'measurement; its APL ({apl:.2f} {sA2_}) cannot be checked.')
            elif abs(drift) > _AREA_CONVERGENCE_TOL:
                unconverged.append(
                    f'  {lname} leaflet: area drift {100 * drift:+.2f}% exceeds '
                    f'{100 * _AREA_CONVERGENCE_TOL:.2f}%; its preferred APL would have been '
                    f'{apl:.2f} {sA2_}')
        if unconverged:
            raise PestiferBuildError(
                'Calibration did not converge, so the membrane cannot be sized:\n'
                + '\n'.join(unconverged)
                + '\nThe whole grid is sized from these APLs, so building on them produces a '
                  'mis-sized membrane that typically fails later and elsewhere (a RATTLE '
                  'failure in the quilt melt, far from this cause).\nRemedy: lengthen '
                  'bilayer.relaxation_protocols.patch -- raise its max_steps, and keep '
                  'area_plateau_tol at 0.005 and area_rate_tol at 1.0 so the stage stops on the '
                  'plateau rather than on a local slope.')
        # Replace either calibrated APL with one the user supplied.  This runs AFTER the
        # convergence gate above, deliberately: an override must not be able to suppress the
        # report that the calibration it is replacing had not settled.
        apl_upper, apl_lower, apl_source = self._apply_leaflet_apl_override(bs, apl_upper, apl_lower)
        # The APLs that SIZE the grid.  They differ from the preferred APLs above only under a
        # bilayer.leaflet_ratio, and only the preferred ones are logged and recorded as APLs.
        # The stress-free ratio is apl_lower/apl_upper; the scale takes it to the requested one.
        ratio = self._leaflet_ratio()
        self._warn_if_ratio_far(ratio, apl_lower / apl_upper, 'calibrated APLs')
        scale = 1.0 if ratio is None else ratio * apl_upper / apl_lower
        size_upper, size_lower = self._scaled_apls(apl_upper, apl_lower, scale)
        if self.embedding:
            # size the common box to the protein footprint and place each leaflet at its own
            # preferred APL there; this keeps the stress-free ratio n_upper/n_lower = apl_lo/apl_up
            Lx, Ly = self._protein_box_dims()
            target_area = Lx * Ly
            aspect = Ly / Lx
            n_upper = int(round(target_area / size_upper))
            n_lower = int(round(target_area / size_lower))
        else:
            aspect = bs.get('xy_aspect_ratio', 1.0)
            # the REQUESTED count, deliberately not the measured one: this sizes the system
            # the user asked for (patch_nlipids x npatch).  Only the APL divisor above cares
            # what ring_check deleted.
            n_upper = int(round(patch_nlipids['upper'] * npatch[0] * npatch[1]))
            n_lower = int(round(n_upper * size_upper / size_lower)) # stress-free count ratio
            target_area = n_upper * size_upper                      # target equilibrium box area
        # Grid the quilt AT the calibrated stress-free box area (target_area) -- where both leaflets
        # sit at their own preferred APL -- with only a token clearance, NOT ~15% loose.  The old 15%
        # slack existed so the SQUARE lattice's tight diagonal/jitter contacts did not clash at
        # placement; the orthohexagonal lattice spreads lipids uniformly and the resid-based psfgen
        # split no longer strands atoms, so that slack is no longer needed -- and it was harmful: 15%
        # linear ~= 32% area loose left the quilt badly under-dense (~0.64 g/cc), a slow condensation
        # that also let water seep into the lateral gaps.  Gridding at target_area starts density near
        # 1.0 with almost nothing to condense, and matches how the calibration patches are gridded
        # (dense, at their requested SAPL).  spec_out sizes the box as box_SAPL * max(n_upper,n_lower),
        # so target_area/max(...) reproduces the stress-free area for the (larger) requested leaflet.
        grid_slack = float(bs.get('quilt_grid_slack', 1.05))   # small placement clearance (~5% area)
        box_SAPL = grid_slack * target_area / max(n_upper, n_lower)
        # Say where each number CAME FROM, not just what it is.  This line used to read
        # "Calibrated preferred APL: ... (from relaxed symmetric patches)" unconditionally, which
        # was true only because nothing can currently supply an APL.  A per-leaflet override was
        # built and reverted (ea2fb6d1 / 705a56d3) and would sit upstream of this line, so the
        # summary a reader greps for would have called a hand-supplied number calibrated --
        # worse than silent.  The provenance is carried per leaflet so that if an override does
        # return, the label follows it instead of having to be remembered.
        _src = (f"upper {apl_upper:.2f} ({apl_source['upper']}), "
                f"lower {apl_lower:.2f} ({apl_source['lower']})")
        logger.info(f'Preferred APL: {_src} {sA2_}')
        _scaled = '' if ratio is None else f'; bilayer.leaflet_ratio {ratio:g}'
        logger.info(f'Stress-free leaflet counts: upper {n_upper}, lower {n_lower} '
                    f'(target equilibrium box area {target_area:.0f} A^2{_scaled}); gridding at '
                    f'SAPL {box_SAPL:.1f}')
        # The numbers that size the whole membrane are decided here at run time and appear
        # nowhere in the config, so without this they survive only in the log -- which is one
        # `tail` away from gone.  `record_outcome` appeared ZERO times in this task before
        # 2026-10-13, which is why an APL could be wrong and leave no durable trace of what it
        # was or where it came from.
        self.record_outcome(
            apl_upper=float(apl_upper), apl_lower=float(apl_lower),
            apl_upper_source=apl_source['upper'], apl_lower_source=apl_source['lower'],
            apl_upper_drift=_as_float(getattr(self.patchA, 'area_drift', None)),
            apl_lower_drift=_as_float(getattr(self.patchB, 'area_drift', None)),
            # the independent rate, so a run record carries the number that actually says whether
            # the area had stopped moving -- the drift above cannot, and nothing recorded it before
            apl_upper_area_rate=_as_float(getattr(self.patchA, 'area_rate', None)),
            apl_lower_area_rate=_as_float(getattr(self.patchB, 'area_rate', None)),
            area_convergence_tol=_AREA_CONVERGENCE_TOL,
            target_area=float(target_area), leaflet_ratio=ratio,
            # The two numbers that decide how big the membrane actually is.  They were printed
            # above and recorded nowhere, which is the same gap the APLs had until 2026-10-13:
            # `n_lower` in particular is DERIVED (stress-free ratio, or the protein footprint
            # when embedding) and is not any key the user wrote, so without this there is no
            # durable record of how many lipids the build decided to make or why.
            n_upper=int(n_upper), n_lower=int(n_lower))
        self._grid_membrane(dict(upper=n_upper, lower=n_lower), box_SAPL, aspect)
        diag_specs = self.specs.get('diagnose_differential_stress', {})
        if diag_specs.get('enabled', False):
            self.diagnose_differential_stress(self.quilt, n_upper, n_lower, diag_specs)

    @staticmethod
    def _relaxation_temperature(protocol: list[dict]) -> float | None:
        """The temperature the membrane's LAST dynamics stage actually ran at, or ``None``.

        Walks the protocol backwards to the last stage that moves atoms at a temperature
        (``minimize`` does not) and reports what that stage used.  When the stage names no
        temperature it ran at its own task's schema default, and **those differ by task**:
        ``md`` defaults to 300 K while ``membrane_equilibrate`` defaults to 310 K.  That
        difference is the whole reason this helper exists rather than a single constant --
        reading one default and applying it to the other task is how a build can equilibrate
        at 310 K and be diagnosed at 300 K with nothing in the config to show for it.

        Kept in sync with ``schema/base.yaml`` by
        ``tests/unit/test_tasks/test_diffstress_temperature.py``, which reads the schema and
        fails if either default moves.
        """
        for stage in reversed(protocol or []):
            key = next((k for k in ('md', 'membrane_equilibrate') if k in stage), None)
            if key is None:
                continue
            specs = stage[key] or {}
            if key == 'md' and str(specs.get('ensemble', '') or '').casefold() == 'minimize':
                continue    # a minimization has no thermostat; it says nothing about the state point
            if specs.get('temperature') is not None:
                return float(specs['temperature'])
            return (_MEMBRANE_EQUILIBRATE_DEFAULT_TEMPERATURE if key == 'membrane_equilibrate'
                    else _MD_DEFAULT_TEMPERATURE)
        return None

    def diagnose_differential_stress(self, membrane: Bilayer, n_upper: int, n_lower: int, diag_specs: dict):
        """Measure and report the residual differential stress of an assembled asymmetric
        membrane.  Diagnostic only -- the membrane is *not* rebuilt.

        Runs a short tensionless (NPgammaT) pressure-profile pass continuing from the
        relaxed membrane, splits the per-slab lateral pressure at the midplane into
        per-leaflet surface tensions (gamma_upper, gamma_lower), and reports their
        difference Dgamma along with the number of lipids that would have to move between
        leaflets to null it (estimated from an assumed area-compressibility modulus).
        Requires a CPU NAMD build (pressureProfile is unsupported on CUDA NAMD)."""
        if self.provisions['processor-type'] == 'gpu':
            logger.warning('diagnose_differential_stress is enabled but processor-type is '
                           '"gpu"; CUDA-enabled NAMD does not support pressureProfile. '
                           'Skipping the differential-stress diagnostic.')
            return
        nsteps = int(diag_specs.get('nsteps', 100000))
        slabs = int(diag_specs.get('slabs', 40))
        freq = int(diag_specs.get('freq', 500))
        K_A = float(diag_specs.get('area_modulus', _DEFAULT_AREA_MODULUS))
        # The pass must sample at the state point the membrane was equilibrated at.  It used to
        # take the `md` task's 300 K default while the quilt had been relaxed by
        # `membrane_equilibrate`, whose default is 310 K -- so a build that set no temperature
        # anywhere still equilibrated at 310 and was diagnosed at 300, and one that set 310 on
        # every stage (as example 17 does) was diagnosed at 300 anyway, because this protocol
        # never read it.  Some of a temperature mismatch cancels in a DIFFERENCE of leaflet
        # tensions, but only insofar as the two leaflets share a thermal expansivity, which is
        # exactly what a compositionally asymmetric bilayer does not do -- so it injected an
        # artefact into the one observable this pass exists to report.  (Reported against 3.25.1,
        # 2026-10-07.)
        # An absent quilt protocol is not an unknown: `equilibrate_bilayer` then runs
        # `default_relaxation_protocol()`, so that is what the membrane actually experienced.
        quilt_protocol = (self.bilayer_specs.get('relaxation_protocols', {}).get('quilt')
                          or default_relaxation_protocol())
        temperature = diag_specs.get('temperature')
        if temperature is None:
            temperature = self._relaxation_temperature(quilt_protocol)
        if temperature is None:
            # Only reachable if a protocol has stages but none that move atoms at a temperature.
            temperature = _MD_DEFAULT_TEMPERATURE
            logger.warning(
                f'Differential-stress diagnostic: the quilt relaxation protocol has no dynamics '
                f'stage, so the temperature it equilibrated at cannot be read; sampling at '
                f'{temperature:.0f} K. Set diagnose_differential_stress.temperature to be '
                f'explicit.')
        logger.info(f'Differential-stress diagnostic: tensionless pressure-profile pass '
                    f'({nsteps} steps, {slabs} slabs, {temperature:.1f} K)')
        # The diagnostic continues from the relaxed membrane's PDB (3-decimal precision)
        # with fresh velocities, so a short minimize first reconditions the coordinates;
        # going straight to NPT dynamics off the PDB triggers RATTLE blow-ups.  Pin xstfreq
        # to the profile frequency so the cell-vector and pressure-profile samples share
        # timesteps (mdplot merges them by matching TS).
        # The pass writes a DCD with the cell, and the pressure tensor, on the profile's own
        # cadence: the DCD is what the reciprocal term is replayed from and the midplane measured
        # in, and PRESSAVG averaged over the same window as each profile record is what the
        # complete profile is checked against.  fullElectFrequency is forced to 1 by the NAMD
        # scripter for any stage that writes a profile.
        pp_protocol = [
            {'md': dict(ensemble='minimize', nsteps=500)},
            {'md': dict(ensemble='NPT', nsteps=nsteps, temperature=temperature,
                        xstfreq=freq, dcdfreq=freq,
                        other_parameters=dict(pressureProfile=True,
                                              pressureProfileSlabs=slabs,
                                              pressureProfileFreq=freq,
                                              outputPressure=freq,
                                              DCDUnitCell='yes',
                                              surfaceTensionTarget=0.0))}]
        # the pressure-profile pass is a fixed-length sampling run on the already-equilibrated membrane
        # (which no longer condenses appreciably), so it runs as written -- no restart staging.
        # `preserve_state`: this measures the membrane, it does not advance it.  Without it the
        # pass's final frame was rekeyed over `quilt_state` and embedded -- so the structure that
        # went forward was the last frame of a FIXED-LENGTH, ungated run (and, with
        # surfaceTensionTarget=0, one whose cell had moved off the calibrated stress-free area),
        # in place of the convergence-gated membrane. Both this method's docstring and the schema
        # said "the membrane is not rebuilt", which was true of rebuilding and silent about the
        # state that actually reaches the embed step.
        self.equilibrate_bilayer(membrane, bilayer_name='quilt', relaxation_protocol=pp_protocol,
                                 preserve_state=True)
        reciprocal = bool(diag_specs.get('reciprocal', True))
        frames = self._leaflet_stress_frames(_profile_pass_files(self.subcontroller.tasks),
                                             reciprocal)
        if frames is None:
            return
        res = _leaflet_stress_summary(frames['lower'], frames['upper'], frames['frame_ps'])
        if res is None:
            logger.warning('Differential-stress diagnostic: no usable pressure profile was '
                           'produced; cannot report per-leaflet tensions.')
            return
        check = frames['check']
        if reciprocal:
            if check is None:
                logger.warning('Differential-stress diagnostic: the pass wrote no pressure tensor, '
                               'so the complete profile could not be checked.  No per-leaflet '
                               'tensions or lipid-count advice are reported.')
                return
            dev = ' / '.join(f'{v:+.1f}' for v in check['deviation'])
            logger.info(f'Differential-stress diagnostic: complete profile vs NAMD\'s own pressure '
                        f'tensor, xx / yy / zz: {dev} bar')
            reasons = ppewald.closure_warnings(check)
            if reasons:
                for reason in reasons:
                    logger.warning(f'Differential-stress diagnostic: {reason}')
                logger.warning('Differential-stress diagnostic: no per-leaflet tensions or '
                               'lipid-count advice are reported from a profile that does not '
                               'close.')
                return
        membrane.dgamma = res['dgamma']
        logger.info(f'Differential stress (averaged over {res["nframes"]} frames, '
                    f'{frames["nslabs"]} slabs; split at the lipid methyl trough, '
                    f'{frames["trough_offset"]:+.2f} A from the lipid center of mass):')
        logger.info(f'  gamma_upper          = {res["upper"]:+.3f} mN/m')
        logger.info(f'  gamma_lower          = {res["lower"]:+.3f} mN/m')
        se = res['dgamma_se']
        se_text = (f' +/- {se:.3f} (SE from {res["nblocks"]} blocks of {res["block_ps"]:.0f} ps)'
                   if se is not None else '')
        if reciprocal:
            logger.info(f'  gamma_total          = {res["total"]:+.3f} mN/m (target ~0: the pass '
                        f'runs at zero applied surface tension)')
            logger.info(f'  Dgamma (upper-lower) = {res["dgamma"]:+.3f}{se_text} mN/m '
                        f'(target ~0 for a stress-free membrane)')
        else:
            # Measured on ex17 (2026-11-05): the reciprocal term alone contributes -2.8 to -13.2
            # mN/m to Dgamma across replicas, so a real-space-only Dgamma is not a measurement of
            # the leaflet imbalance and must not drive a rebuild.
            logger.info(f'  gamma_total          = {res["total"]:+.3f} mN/m (real-space only)')
            logger.info(f'  Dgamma (upper-lower) = {res["dgamma"]:+.3f}{se_text} mN/m '
                        f'(real-space only)')
            logger.warning('  diagnose_differential_stress.reciprocal is off, so the PME '
                           'reciprocal term is missing; it differs between the leaflets by up to '
                           '~13 mN/m on example 17.  No leaflet-count change is suggested.')
            return
        if se is None:
            # Dgamma wanders on a ~100 ps scale with frame-to-frame swings of ~60 mN/m, so a short
            # pass gives a number with no honest error bar; see _DGAMMA_BLOCK_PS.
            need_ps = 2.0 * _DGAMMA_MIN_BLOCKS * _DGAMMA_BLOCK_PS
            need_steps = int(np.ceil(nsteps * need_ps / (2.0 * res['analyzed_ps'])))
            logger.warning(f'  The pass analyzed {res["analyzed_ps"]:.0f} ps (its second half); an '
                           f'error bar on Dgamma needs at least {_DGAMMA_MIN_BLOCKS} blocks of '
                           f'{_DGAMMA_BLOCK_PS:.0f} ps.  Too short to act on: on a symmetric '
                           f'bilayer, Dgamma from 100 ps windows scatters by ~20 mN/m.  No '
                           f'leaflet-count change is suggested; set '
                           f'diagnose_differential_stress.nsteps to at least {need_steps} '
                           f'({need_ps:.0f} ps) for one.')
            return
        # A Dgamma read while the membrane is still relaxing is not the relaxed membrane's, and
        # on example 17 it was not even close: three builds read +6.2, -15.0 and +34.2 mN/m
        # straight after the quilt, and -29.7, -36.4 and -10.3 after a further 20 ns
        # (2026-11-18).  The quilt's tensionless stage certifies in ~0.1 ns while that area
        # relaxes with tau ~3 ns, so the pass inherits the relaxation.  Gate the advice -- and the
        # "balanced" verdict, which is advice too -- on the pass's own area having stopped moving.
        rate_tol = float(diag_specs.get('area_rate_tol', _DEFAULT_PASS_AREA_RATE_TOL) or 0.0)
        ar = frames.get('area_rate')
        if ar is not None:
            bound = abs(ar[0]) + ar[2] * ar[1]
            self.record_outcome(dgamma_pass_area_rate=float(ar[0]),
                                dgamma_pass_area_rate_bound=float(bound))
            logger.info(f'  lateral area drift   = {ar[0]:+.2f} +/- {ar[1]:.2f} %/ns over the '
                        f'pass (95% bound {bound:.2f})')
        if rate_tol > 0.0:
            if ar is None:
                logger.warning('  The pass\'s lateral area drift could not be measured, so '
                               'whether the membrane had stopped relaxing is unknown.  No '
                               'leaflet-count change is suggested.')
                return
            if bound >= rate_tol:
                logger.warning(f'  The membrane was still relaxing during the pass: its lateral '
                               f'area drifted {ar[0]:+.2f} +/- {ar[1]:.2f} %/ns (95% bound '
                               f'{bound:.2f}, need < {rate_tol:.2f}; '
                               f'diagnose_differential_stress.area_rate_tol).  This Dgamma is '
                               f'not the relaxed membrane\'s -- on example 17 such readings ran '
                               f'20-45 mN/m more positive than after a further 20 ns -- so no '
                               f'leaflet-count change is suggested.  Relax the quilt longer '
                               f'(its membrane_equilibrate area_rate_tol; see example 17) and '
                               f'measure again.')
                return
        if abs(res['dgamma']) < res['tcrit'] * se:
            logger.info(f'  Dgamma is within the 95% interval of zero ({res["tcrit"]:.2f} standard '
                        f'errors for {res["nblocks"]} blocks): not distinguishable from a '
                        f'stress-free membrane at this sampling length, so no leaflet-count change '
                        f'is suggested.  A longer pass (diagnose_differential_stress.nsteps) '
                        f'narrows it.')
            return
        # gamma_leaflet ~ K_A*(A/A0 - 1); moving dm lipids from upper to lower changes
        # Dgamma by K_A*dm*(1/n_upper + 1/n_lower), so dm = -Dgamma / [K_A*(...)]
        denom = K_A * (1.0 / n_upper + 1.0 / n_lower)
        dm = -res['dgamma'] / denom if denom else 0.0
        if abs(dm) < 0.5:
            logger.info(f'  Leaflet counts look balanced (suggested move < 1 lipid, '
                        f'assuming K_A = {K_A:.0f} mN/m).')
        else:
            src, dst = ('upper', 'lower') if dm > 0 else ('lower', 'upper')
            # The advice used to end "rebuild with n_upper lowered and n_lower raised", and no
            # route had a setting for either count: a tiled membrane takes its counts from the
            # patches.  So say what to set.  The ratio is absolute -- the counts after the move --
            # so it does not compound and does not depend on what this build's patches certified.
            if n_upper - dm > 0 and n_lower + dm > 0:
                new = (n_upper - dm) / (n_lower + dm)
                how = (f'rebuild with bilayer.leaflet_ratio: {new:.3f} (this build: '
                       f'{n_upper}/{n_lower} = {n_upper / n_lower:.3f}).')
                self.record_outcome(suggested_leaflet_ratio=float(round(new, 3)))
            else:
                how = 'the move exceeds a leaflet, so no leaflet ratio is suggested.'
            logger.info(f'  To reduce Dgamma, move ~{abs(dm):.1f} lipid(s) from the {src} '
                        f'to the {dst} leaflet (assuming K_A = {K_A:.0f} mN/m): {how}')

    def _leaflet_stress_frames(self, files, reciprocal: bool):
        """Per-frame leaflet tensions from the diagnostic pass, split at the measured midplane.

        Returns ``dict(lower, upper, check, nslabs, trough_offset, frame_ps)`` or ``None`` (after saying
        why).  With ``reciprocal`` the production profile is completed by replaying the PME
        reciprocal term over the pass's DCD (:func:`pestifer.util.ppewald.replay`), and ``check``
        compares the result with the pass's own PRESSAVG tensor, per component.
        """
        if files is None:
            logger.warning('Differential-stress diagnostic: no usable pressure profile was '
                           'produced (no md stage left a profile, a DCD and an xst); cannot '
                           'report per-leaflet tensions.')
            return None
        header = read_header(files['dcd'])
        steps = header.steps()
        timestep = ppewald.config_value(ppewald.read_config_lines(files['namd']), 'timestep')
        frame_ps = header.nsavc * (float(timestep) if timestep is not None else 1.0) / 1000.0
        check = None
        if reciprocal:
            na = self.get_scripter('namd')
            nprocs = int(getattr(na, 'local_ncpus', None) or getattr(na, 'ncpus', None) or 1)
            result = ppewald.replay(files['namd'], files['dcd'], files['log'],
                                    workdir=f'{self.basename}-reciprocal', namd=na.namd,
                                    nprocs=nprocs)
            profiles, steps = result.total, result.steps
            check = ppewald.check_against_tensor(result)
        else:
            real, _ = ppewald.align_production(files['log'], steps)
            profiles = real.profiles
        cell = leafletstress.read_xst(files['xst'])
        missing = [int(s) for s in steps if int(s) not in cell]
        if missing:
            logger.warning(f'Differential-stress diagnostic: {len(missing)} profile frames have no '
                           f'cell record in {files["xst"]} (first: {missing[:3]}); cannot place the '
                           'slabs.')
            return None
        c_z = np.array([cell[int(s)][0] for s in steps])
        o_z = np.array([cell[int(s)][1] for s in steps])
        idx, masses = leafletstress.lipid_atoms(files['psf'])
        # every DCD frame is a profile frame here (the replay runs at stride 1)
        midplane, _com, offset = leafletstress.bilayer_midplanes(files['dcd'], idx, masses)
        gamma = leafletstress.slab_tensions(profiles, c_z)
        lower, upper = leafletstress.leaflet_tensions(gamma, midplane, o_z, c_z)
        area_rate = _pass_area_rate(files['xst'],
                                    float(timestep) if timestep is not None else 1.0)
        return dict(lower=lower, upper=upper, check=check, nslabs=int(profiles.shape[1]),
                    trough_offset=offset, frame_ps=frame_ps, area_rate=area_rate)

    def register_tops_streams_from_psfgen(self, filelist):
        self.register([CharmmffTopFileArtifact(x) for x in filelist if x.endswith('rtf')], key='charmmff_topfiles', artifact_type=CharmmffTopFileArtifacts)
        self.register([CharmmffStreamFileArtifact(x) for x in filelist if x.endswith('str')], key='charmmff_streamfiles', artifact_type=CharmmffStreamFileArtifacts)

    def register_tmpfiles_from_tcl(self, logname: str):
        tmp_files = {}
        with open(logname, 'r') as f:
            lines = f.readlines()
            for line in lines:
                if 'register_as_artifact' in line:
                    artifactname = line.split()[-1]
                    ext = os.path.splitext(artifactname)[1].replace('.','')
                    if not ext in tmp_files:
                        tmp_files[ext] = []
                    tmp_files[ext].append(artifactname)
        logger.debug(f'tmp_files: {tmp_files}')
        if 'pdb' in tmp_files:
            self.register([PDBFileArtifact(x) for x in tmp_files['pdb']], key='tmp_patch_pdbs', artifact_type=PDBFileArtifactList)
        if 'psf' in tmp_files:
            self.register([PSFFileArtifact(x) for x in tmp_files['psf']], key='tmp_patch_psfs', artifact_type=PSFFileArtifactList)
        if 'coor' in tmp_files:
            self.register([NAMDCoorFileArtifact(x) for x in tmp_files['coor']], key='tmp_patch_coors', artifact_type=NAMDCoorFileArtifactList)
        if 'log' in tmp_files:
            self.register([NAMDLogFileArtifact(x) for x in tmp_files['log']], key='tmp_patch_logs', artifact_type=NAMDLogFileArtifactList)

    def do_psfgen(self, patch: Bilayer, bilayer_name: str):
        """
        Perform the psfgen operation to generate the PSF and PDB files for the gridded bilayer patch.
        """
        self.next_basename(f'psfgen-{bilayer_name}')
        pg: PsfgenScripter = self.get_scripter('psfgen')
        pg.newscript(self.basename, additional_topologies=patch.addl_streamfiles)
        self.register_tops_streams_from_psfgen(pg.topologies)
        # the coordinate PDB carries a placeholder for each residue name too long for its four
        # columns; map it back before any segment is read (see Bilayer.pdb_resname_aliases)
        aliases = patch.pdb_resname_aliases()
        for name, placeholder in aliases.items():
            pg.addline(f'pdbalias residue {placeholder} {name}')
        pg.usescript('bilayer_patch')
        pg.writescript(self.basename, guesscoord=False, regenerate=True, force_exit=True)
        state: StateArtifacts = self.get_current_artifact(f'{bilayer_name}_state')
        pdb: Path = state.pdb.path
        result = pg.runscript(pdb=pdb.name, o=self.basename,
                              lipid_placeholders=','.join(aliases.values()))
        if result != 0:
            raise PestiferBuildError(f'{bilayer_name}: psfgen failed building the patch topology '
                                     f'(code {result}); see {self.basename}.log')
        cell_to_xsc(patch.box, patch.origin, f'{self.basename}.xsc')
        patch.area = patch.box[0][0] * patch.box[1][1]
        self.register(dict(
                        psf=PSFFileArtifact(self.basename, pytestable=True), 
                        pdb=PDBFileArtifact(self.basename, pytestable=True), 
                        xsc=NAMDXscFileArtifact(self.basename)), 
                        key=f'{bilayer_name}_state', artifact_type=StateArtifacts)
        self.register(self.basename, key='tcl', artifact_type=PsfgenInputScriptArtifact)
        self.register(self.basename, key='log', artifact_type=PsfgenLogFileArtifact)
        self.register_tmpfiles_from_tcl(f'{self.basename}.log')

    def _grid_half_mid_zgap(self, configured):
        """Clamp ``half_mid_zgap`` to a minimum safe for deterministic grid placement.

        With too small a gap, opposing-leaflet tail atoms coincide and the relaxation
        minimize diverges (a ``half_mid_zgap: 0`` config segfaults the build).  Warns and
        uses :data:`_MIN_GRID_HALF_MID_ZGAP` when below it."""
        if configured < _MIN_GRID_HALF_MID_ZGAP:
            logger.warning(
                f'half_mid_zgap={configured} A is too small for grid placement '
                f'(opposing-leaflet tails would overlap); using {_MIN_GRID_HALF_MID_ZGAP} A. '
                f'Set bilayer.half_mid_zgap >= {_MIN_GRID_HALF_MID_ZGAP} to silence this.')
            return _MIN_GRID_HALF_MID_ZGAP
        return configured

    def grid_patch(self, patch: Bilayer, patch_name: str = None, half_mid_zgap=1.0):
        """Build a bilayer patch by deterministic grid placement.

        Places lipids on a per-leaflet 2D lattice (oriented, tails toward the midplane) and
        solvent on a 3D lattice, writes the coordinate PDB, and registers it as the patch
        state for the downstream psfgen patch build.  Initial overlaps are left for the
        relaxation MD to resolve.
        """
        self.next_basename(f'grid-{patch_name}')
        output_pdb = f'{self.basename}.pdb'
        # The seed is decided HERE, not passed in: every placement goes through this function, so
        # no caller can hand it a stale constant.  `bilayer.seed` if set, else the build's
        # namd.seed -- see BaseTask.derived_seed for why replicas must not share a placement.
        seed = self.derived_seed(self.bilayer_specs.get('seed'))
        self.record_outcome(**{f'placement_seed_{patch_name}': seed})
        # place lipids only; the chambers are filled by a VMD solvate step in equilibrate_bilayer
        # (true-liquid water packing, no lattice voids to distort the bilayer during relaxation)
        patch.write_grid_pdb(output_pdb, half_mid_zgap=half_mid_zgap, seed=seed, place_solvent=False)
        # write_grid_pdb checks out the whole conformer ensemble (via _load_conformer) into the run
        # dir; register every one so the terminate cleanup sweeps them into the artifacts tarball
        # instead of leaving conformers 01..09 loose.  Same-key registrations pile into pipeline
        # history (get_all_file_artifacts collects history+head), and the cleanup dedupes paths
        # (make_tarball unique=True), so re-registering a shared filename across patches is harmless.
        for spdb in patch.register_species_pdbs:
            self.register(spdb, key='species_pdb_for_packmol', artifact_type=PDBFileArtifact)
        self.register(dict(pdb=PDBFileArtifact(self.basename, pytestable=True)),
                      key=f'{patch_name}_state', artifact_type=StateArtifacts)
        logger.debug(f'grid_patch: built {output_pdb} for {patch_name}')
        return 0

    def _area_convergence(self, mdplot_task, name: str):
        """Estimate whether a just-relaxed bilayer's lateral area has plateaued.

        Reads the cell-vector trajectory (``a_x``, ``b_y`` over all relaxation stages)
        that the trailing mdplot task has already parsed and concatenated, and compares
        the mean area over the final quarter of the run to the mean over the preceding
        quarter.  A large systematic change means the area -- and any preferred APL
        calibrated from it -- has not yet converged.  Returns the signed fractional drift
        (second-half minus first-half of the trajectory tail, divided by the mean), or
        ``None`` if the trajectory is unavailable or too short to judge."""
        xst = getattr(mdplot_task, 'dataframes', {}).get('xst')
        if xst is None or not {'a_x', 'b_y'}.issubset(xst.columns):
            logger.debug(f'{name}: no cell-vector trajectory; skipping area-convergence check')
            return None
        area = xst['a_x'].to_numpy() * xst['b_y'].to_numpy()
        # restrict to the final half: skips the initial condensation transient and the
        # short early stages, leaving the long equilibrium-sampling tail
        tail = area[len(area) // 2:]
        if tail.size < 8:
            logger.debug(f'{name}: only {tail.size} cell-vector frames in tail; '
                         'skipping area-convergence check')
            return None
        h = tail.size // 2
        m1, m2 = tail[:h].mean(), tail[h:].mean()
        return float((m2 - m1) / m1)

    def _relaxed_area_drift(self, tasks, last_task, bilayer_name: str):
        """Reliability drift for a just-relaxed bilayer's lateral area (used to flag whether a
        calibrated preferred APL is trustworthy).

        A plateau-gated ``membrane_equilibrate`` is the authoritative "the area has flattened" check --
        it self-terminates on the same trailing quarter-drift metric ``_area_convergence`` uses -- so
        when the relaxation ends in one that CONVERGED, return its own plateau drift.  Only otherwise
        (an ``md``-terminated ladder, or a ``membrane_equilibrate`` that hit its step ceiling) fall back
        to :meth:`_area_convergence`'s whole-trajectory measure, which over-reports (and would warn
        spuriously) when the tensionless stage is short because it still spans the earlier annealing /
        density-settling descent."""
        plateaued = next((t for t in reversed(tasks)
                          if getattr(t, '_area_plateau_tol', 0.0) > 0.0 and getattr(t, 'converged', False)),
                         None)
        if plateaued is not None:
            # RECOMPUTE from the recorded series; do NOT read the stage's stored
            # `_last_plateau_drift`.  Reading it made this a tautology: the gate declares
            # convergence only when that number is below `area_plateau_tol`, stores it, and this
            # handed the same number back to a check that asks whether it EXCEEDS the tolerance.
            # For any converged plateau-gated patch the check could not fire -- so the fatal
            # calibration gate was blind to premature convergence, which is the dangerous case
            # (a confident, specific, wrong APL) and silent only on CEILING, which was already
            # loud.
            #
            # Recomputing does NOT make this audit independent, and nothing here should be read as
            # if it did.  `_area_plateau_drift` is a pure function of the stage's recorded series,
            # which do not change after the converging chunk, so it returns the very number the
            # gate passed: |drift| < area_plateau_tol.  The callers test |drift| >
            # _AREA_CONVERGENCE_TOL (0.005), so for a converged plateau-gated stage the check can
            # fire only when area_plateau_tol > 0.005 -- with the recommended 0.005 it is a no-op,
            # and it guards only the CEILING / md-terminated branch below.  The independent check
            # on a converged stage is the stage's own rate gate (membrane_equilibrate
            # area_rate_tol, via _area_rate_bound), which runs upstream, before convergence is
            # declared.
            fresh = getattr(plateaued, '_area_plateau_drift', None)
            return fresh() if callable(fresh) else None
        return self._area_convergence(last_task, bilayer_name)

    def equilibrate_bilayer(self, bilayer: Bilayer, bilayer_name: str, relaxation_protocol: list[dict] = None,
                            preserve_state: bool = False):
        """
        Equilibrates the bilayer patch using the specified relaxation protocol.

        Parameters
        ----------
        bilayer : Bilayer
            The bilayer object to be equilibrated.
        bilayer_name : str
            A string identifier of this bilayer used for keeping track of artifacts.
        relaxation_protocol : list, optional
            A list of dictionaries specifying the stages of the relaxation protocol.
            If not provided, a hard-coded relaxation protocol will be used.
        preserve_state : bool, optional
            Run the protocol but leave ``{bilayer_name}_state`` and the ``bilayer`` object
            exactly as they were.  For a READ-ONLY pass -- one that measures the membrane
            rather than advancing it.  See :meth:`diagnose_differential_stress`, which is the
            only caller that sets it: this method normally ends by rekeying the subcontroller's
            final state over ``{bilayer_name}_state`` and overwriting ``bilayer.box``/``area``/
            ``n_leaflet``/``area_drift``, and a diagnostic that did that would hand the embed
            step its own sampling frame in place of the convergence-gated membrane.
        """
        self.next_basename(f'equilibration-{bilayer_name}')
        # user_dict=deepcopy(self.config['user'])
        state: StateArtifacts = self.get_current_artifact(f'{bilayer_name}_state')
        logger.debug(f'Bilayer area before equilibration: {bilayer.area:.3f} {sA2_}')
        if not relaxation_protocol:
            logger.debug(f'Using hard-coded relaxation protocol for {self.basename}!!')
            relaxation_protocol = default_relaxation_protocol()
        else:
            logger.debug(f'Using user-specified relaxation protocol:')
            my_logger(relaxation_protocol, logger.debug)
        pp_specs = self.specs.get('compute_pressure_profile', {})
        # pressure profiling is requested either globally (compute_pressure_profile) or
        # for an individual stage (e.g. the differential-stress diagnostic pass, which sets
        # pressureProfile directly in that stage's other_parameters)
        pp_in_protocol = any(stage.get('md', {}).get('other_parameters', {}).get('pressureProfile')
                             for stage in relaxation_protocol)
        pp_requested = bool(pp_specs.get('enabled', False)) or pp_in_protocol
        is_gpu = self.provisions['processor-type'] == 'gpu'
        if pp_requested and is_gpu:
            raise PestiferBuildError(
                'compute_pressure_profile.enabled is true, but processor-type is "gpu"; '
                'CUDA-enabled NAMD does not support pressureProfile. '
                'Either disable compute_pressure_profile or use a CPU NAMD build.')
        # a grid-packed membrane may get a ring_check (+ minimize) spliced in before its
        # first dynamics stage; build that list now so the inserted minimize is configured
        # (parameter files, flexible cell) alongside the user's own stages
        guarded_protocol = self._guard_piercings(relaxation_protocol)
        for stage in guarded_protocol:
            # a relaxation stage is an `md` stage or a self-terminating `membrane_equilibrate` stage
            # (the latter converges density + lateral area under NPgT, replacing a fixed NPT/NPgT tail);
            # anything else (e.g. the spliced-in ring_check) is left untouched
            key = next((k for k in ('md', 'membrane_equilibrate') if k in stage), None)
            if key is None:
                continue
            specs = stage[key]
            # A relaxation-protocol stage is written against the protocol's own `md` schema, which
            # has no `minimize` key and documents `nsteps` as the minimization step count.  The
            # stage is then run by a real `md` task, whose schema has both and defaults `minimize`
            # to 1000 -- so `{ensemble: minimize, nsteps: 20000}` silently ran 1000 steps, and the
            # step count could not be set at all from a protocol.  A 536k-atom quilt got the same
            # 1000 steps as a 49k-atom patch and came out un-minimized enough to fail RATTLE on the
            # NVT after it (reported 2026-09-22).  Translate here, where the stage is still the
            # user's own dict and an absent `minimize` still means absent.
            if key == 'md' and str(specs.get('ensemble', '')).casefold() == 'minimize' \
                    and 'minimize' not in specs and specs.get('nsteps'):
                specs['minimize'] = specs.pop('nsteps')
            specs['addl_paramfiles'] = bilayer.addl_streamfiles
            other = specs.setdefault('other_parameters', {})
            if is_gpu and other.get('pressureProfile'):
                raise PestiferBuildError(
                    f'Stage {key}/{specs.get("ensemble", "?")} has pressureProfile set in '
                    f'other_parameters, but processor-type is "gpu"; CUDA-enabled NAMD does not '
                    f'support pressureProfile.')
            # membrane_equilibrate is intrinsically NPgT; md NPT/NPAT/NPgT stages get the flexible cell
            barostatted = key == 'membrane_equilibrate' or \
                str(specs.get('ensemble', '') or '').casefold() in ('npt', 'npat', 'npgt')
            if barostatted:
                other.setdefault('useflexiblecell', True)
                other.setdefault('useconstantratio', True)
                if pp_requested:
                    other.setdefault('pressureProfile', True)
                    other.setdefault('pressureProfileSlabs', pp_specs.get('slabs', 30))
                    other.setdefault('pressureProfileFreq', pp_specs.get('freq', 100))
        timeseries = ['density', ['a_x', 'b_y', 'c_z']]
        profiles = []
        if pp_requested:
            profiles.append('pressure')
            timeseries.append('pressure')  # To do: change this to pressureProfile plotting
        tasklist_user = [{'continuation': dict(psf=state.psf.name, pdb=state.pdb.name, xsc=state.xsc.name, verify_parameters=False)}]
        # Fill the (grid-packer-left-empty) chambers with a tiled, pre-equilibrated water box + salt/
        # neutralization via VMD solvate/autoionize -- true liquid density with no lattice voids, so
        # equilibration relaxes the lipids instead of closing water gaps (which distorts the bilayer).
        # SolvateTask sees the lipid system's xsc and fills exactly that box (no padding); solvate drops
        # water clashing with the dense lipid slab, leaving water only in the chambers.
        bs = self.bilayer_specs
        # ...but only if it still needs it.  This runs on a freshly gridded patch, whose chambers
        # the packer leaves empty, AND on an already-solvated quilt when the differential-stress
        # diagnostic re-enters here for its pressure-profile pass.  Solvating the second kind puts
        # a second water segment on top of the first and psfgen stops with `duplicate segment key
        # WT1`, which cost a reported run 19 h of CPU before the diagnostic produced anything
        # (3.24.1, job 26186243, 2026-10-03).  Decided from the STRUCTURE rather than from which
        # caller this is, so any future path handing over a solvated state is covered too.
        if psf_contains_water(state.psf.name):
            logger.info(f'{bilayer_name}: already solvated; skipping solvate/autoionize '
                        f'(re-solvating would collide with the existing water segment)')
        else:
            # dry_membrane_core: solvate keeps water farther than ~2.4 A from a lipid, so a seam,
            # the hole a removed lipid leaves, or a loose grid would otherwise fill with water
            # inside the hydrophobic core
            tasklist_user.append({'solvate': dict(
                salt_con=bs.get('salt_con', 0.0), cation=bs.get('cation', 'POT'),
                anion=bs.get('anion', 'CLA'), solvent=bs.get('solvents', 'TIP3'),
                dry_membrane_core=True)})
        tasklist_user.extend(guarded_protocol)
        tasklist_user.extend([
            {'mdplot': dict(timeseries=timeseries, profiles=profiles, legend=True, grid=True, basename=self.basename)},
            # {'terminate': dict(basename=self.basename, cleanup=False, chainmapfile=f'{self.basename}-chainmap.yaml', statefile=f'{self.basename}-state.yaml')}
        ])
        subcontroller = self.subcontroller
        subcontroller.config['user']['title'] = f'Bilayer equilibration from {self.basename}'
        subcontroller.reconfigure_tasks(tasklist_user)
        for task in subcontroller.tasks:
            save_task_name = task.taskname
            task_name = f'{self.taskname}-{task.taskname}-{bilayer_name}'
            task.override_taskname(task_name)
            # logger.debug(f'Subcontroller overrides task name {save_task_name} with {task.taskname}')
        subcontroller.do_tasks()
        self.record_substage_outcomes(subcontroller.tasks)
        last_task = subcontroller.tasks[-1]
        bilayer_state: StateArtifacts = last_task.get_current_artifact('state')
        assert bilayer_state is not None
        assert bilayer_state.psf.exists()
        assert bilayer_state.pdb.exists()
        assert bilayer_state.vel.exists()
        assert bilayer_state.xsc.exists()
        assert bilayer_state.coor.exists()
        if preserve_state:
            # A read-only pass: the membrane this ran ON is the membrane that goes forward.
            # Everything below replaces the state and the calibrated geometry, so a diagnostic
            # must stop here -- see the `preserve_state` note in this method's docstring.
            logger.info(f'{bilayer_name}: read-only pass complete; the equilibrated state and '
                        f'calibrated geometry are unchanged by it')
            return
        self.subcontroller.pipeline.rekey('state', f'{bilayer_name}_state')
        self.import_artifacts(subcontroller.pipeline)
        bilayer.box, bilayer.origin = _cell_or_raise(
            bilayer_state.xsc.name, f'{bilayer_name} after equilibration')
        bilayer.area = bilayer.box[0][0] * bilayer.box[1][1]
        logger.debug(f'{self.basename} area after equilibration: {bilayer.area:.3f} {sA2_}')
        # Measured lipids per leaflet, for calibrating a preferred APL off this patch.  `ring_check`
        # in the patch protocol deletes piercing lipids, so a relaxed patch holds FEWER than the
        # requested `patch_nlipids`; dividing its area by the request gives an APL up to ~7% low and
        # over-fills the leaflet it calibrates (reported 2026-10-03 against 3.24.1: 744/691 lipids
        # placed where the measured counts give 737/660, leaving the two leaflets mismatched by
        # ~3.7% -- a built-in differential stress, which is the very thing this calibration exists
        # to remove).  The mean of the two leaflets is the right divisor for a SYMMETRIC calibration
        # patch: both leaflets carry the same composition and sample one preferred APL, and
        # ring_check need not delete the same number from each.
        bilayer.n_leaflet = None
        try:
            g = membrane_leaflet_geometry(bilayer_state.psf.name, bilayer_state.pdb.name)
            bilayer.n_leaflet = 0.5 * (g.n_lower + g.n_upper)
            # a statement about SYMMETRIC patches; an asymmetric quilt is unequal by design
            if g.n_lower != g.n_upper and self._is_symmetric_by_construction(bilayer_name):
                logger.warning(
                    f'{bilayer_name}: leaflets ended with unequal lipid counts '
                    f'({g.n_lower} lower / {g.n_upper} upper) -- a symmetric patch is then not '
                    f'tensionless per leaflet, and its box area is a compromise between the two')
            logger.info(f'{bilayer_name}: {bilayer.n_leaflet:.1f} lipids/leaflet after relaxation '
                        f'(APL {bilayer.area / bilayer.n_leaflet:.2f} {sA2_})')
        except Exception as e:
            logger.warning(f'{bilayer_name}: could not measure lipids per leaflet ({e}); '
                           f'a preferred APL calibrated from this patch will fall back to the '
                           f'requested patch_nlipids, which ring_check deletions make too large')
        # flag (and record on the bilayer) whether its area actually equilibrated, so an
        # asymmetric build can tell whether the preferred APLs it calibrates are trustworthy.
        # A plateau-gated membrane_equilibrate is the authoritative "the lateral area has flattened"
        # check (it self-terminates on the same quarter-drift metric _AREA_CONVERGENCE_TOL uses).  When
        # the relaxation ends in one that CONVERGED, trust its plateau verdict rather than re-deriving
        # reliability from _area_convergence's whole-trajectory quarter-drift -- that whole-run window
        # over-reports when the tensionless stage is short (it still spans the earlier annealing /
        # density-settling descent) and would warn spuriously on a genuinely-plateaued patch.
        bilayer.area_drift = self._relaxed_area_drift(subcontroller.tasks, last_task, bilayer_name)
        # The independent signal, reported but NOT gated on -- see MembraneEquilibrateTask.area_rate
        # for why the gate's own statistic cannot answer "has the area stopped moving".
        rate_task = next((t for t in reversed(subcontroller.tasks)
                          if callable(getattr(t, 'area_rate', None))), None)
        bilayer.area_rate = rate_task.area_rate() if rate_task is not None else None
        rate_tol = getattr(rate_task, '_area_rate_tol', 0.0)
        rate_gated = isinstance(rate_tol, (int, float)) and rate_tol > 0.0
        # Only a real number counts -- the same lesson `_divisor` above already carries: a
        # stand-in object answers `getattr` with something that is not None and not a number,
        # and formatting it raises from inside the build.
        if isinstance(bilayer.area_rate, (int, float)) and not isinstance(bilayer.area_rate, bool):
            how = (f'gated: area_rate_tol {rate_tol:.2f}' if rate_gated else
                   'reported, not gated: the convergence verdict uses a window-difference metric '
                   'that scales with run length; set area_rate_tol to gate on this')
            logger.info(f'{bilayer_name} lateral area is changing {bilayer.area_rate:+.2f}% per '
                        f'100k steps over the late half of the tensionless stage ({how})')
        if bilayer.area_drift is not None:
            pct = 100.0 * bilayer.area_drift
            if abs(bilayer.area_drift) > _AREA_CONVERGENCE_TOL:
                logger.warning(
                    f'{bilayer_name} lateral area still drifting {pct:+.2f}% over the final '
                    f'half of relaxation (tolerance {100 * _AREA_CONVERGENCE_TOL:.1f}%); its '
                    f'equilibrium area may be unconverged. Consider lengthening the '
                    f'relaxation protocol.')
            else:
                logger.debug(f'{bilayer_name} area converged (final-half drift {pct:+.2f}%)')

    def _verify_membrane_spans_protein(self):
        """Verify the equilibrated membrane box still spans the protein before embedding.

        The quilt was sized to the protein footprint + ``embed.xydist`` margin and then relaxed to
        its stress-free area.  If a calibrated leaflet APL was overestimated, the quilt's true
        tensionless area is smaller than that box, so it over-condenses -- possibly tighter than the
        protein, which would clash the protein with its own periodic image.  Catching that here
        turns a silent squeeze into a loud, diagnosable failure.

        Reads ``quilt_state``, which is the membrane's own state in every path -- built (both the
        symmetric and the asymmetric grid routes rekey it there after ``equilibrate_bilayer``) and
        prebuilt alike.  It must not read ``state``: at this point in :meth:`do` that key still
        holds the *protein's* state, whose box, when it has one at all, is the protein box the
        quilt was sized from -- so the comparison would be ``2 * xydist`` by construction and would
        pass no matter how far the membrane had condensed.  As it happened the protein's state
        usually carries no xsc (the orient step registers only psf and pdb), so the check simply
        never ran; when a config did leave an xsc there -- a continuation, or a vacuum minimize --
        it read a cell-less file and died on ``None``.
        """
        if getattr(self, '_protein_xy', None) is None:
            return
        st: StateArtifacts = self.get_current_artifact('quilt_state')
        if not (st and getattr(st, 'xsc', None) and st.xsc.exists()):
            logger.warning(
                'embed_protein: no equilibrated membrane xsc available; cannot verify that the '
                'membrane box still spans the protein. Embedding proceeds unchecked.')
            return
        box, _origin = _cell_or_raise(st.xsc.name, 'equilibrated membrane')
        Lx, Ly = float(box[0][0]), float(box[1][1])
        pro_Lx, pro_Ly = self._protein_xy
        clear_x, clear_y = (Lx - pro_Lx) / 2.0, (Ly - pro_Ly) / 2.0
        margin = self.embed_specs.get('xydist', 10.0)
        # log what was actually compared: the original failure was undiagnosable partly because the
        # check was silent unless it tripped, so there was no way to tell which box it had read
        logger.info(f'embed_protein: membrane box {Lx:.1f} x {Ly:.1f} A (from {st.xsc.name}) vs '
                    f'protein footprint {pro_Lx:.1f} x {pro_Ly:.1f} A -- clearance '
                    f'{clear_x:.1f}/{clear_y:.1f} A per side (requested {margin:.1f} A)')
        if clear_x < 0.0 or clear_y < 0.0:
            raise PestiferBuildError(
                f'the equilibrated membrane box ({Lx:.1f} x {Ly:.1f} A) is smaller than the '
                f'oriented protein footprint ({pro_Lx:.1f} x {pro_Ly:.1f} A): the protein would '
                f'clash with its own periodic image. A calibrated leaflet APL was likely '
                f'overestimated, so the quilt over-condensed below the protein box. Increase '
                f'make_membrane_system.embed.xydist, or re-check the calibrated per-leaflet APLs.')
        if min(clear_x, clear_y) < 0.5 * margin:
            logger.warning(
                f'embed_protein: the equilibrated membrane condensed to only '
                f'{clear_x:.1f}/{clear_y:.1f} A clearance around the protein (requested '
                f'{margin:.1f} A) -- a leaflet APL may be overestimated. Embedding proceeds, '
                f'but the periodic-image buffer is thin.')

    def embed_protein(self):
        """
        Embed the protein into the bilayer patch or quilt.
        This method uses the psfgen scripter to create a script that embeds the protein
        into the bilayer based on the provided specifications.
        It retrieves the embedding specifications, such as head and tail groups, reference groups,
        and orientation settings, and runs the script to perform the embedding.
        The resulting state variables are updated with the new PSF, PDB, and coordinate files.
        """
        if not self.embed_specs:
            logger.debug('No embed specs.')
            return
        # fit guard: an over-condensed quilt would clash the protein with its own periodic image
        self._verify_membrane_spans_protein()
        zvals = np.zeros(2)
        dum_pdb: PDBFileArtifact = self.get_current_artifact('base_coordinates_dum')
        if dum_pdb and dum_pdb.exists():
            logger.debug(f'Using DUM pdb {dum_pdb.name} for embedding coordinates')
            z_ref_group = ""
            dum_struct = PDBParser(filepath=dum_pdb.path).parse().parsed
            zvals = np.array(list(set(a.z for a in dum_struct['HETATM'])))
            logger.debug(f'DUM z-values: {zvals}')
            assert len(zvals) == 2, "DUM pdb must have exactly two distinct z-values for head and tail groups"
            zvals = np.sort(zvals)
            # the script takes the DUM planes' midpoint as the protein's embedding depth
            # (z_lo_dum/z_hi_dum); that midpoint belongs at the bilayer midplane, so no further
            # offset.  Passing the mean here as well counted it twice.
            z_value = 0.0
        else:
            z_ref_group = self.embed_specs.get('z_ref_group', {}).get('text', None)
            z_value = self.embed_specs.get('z_ref_group', {}).get('z_value', 0.0)
        self.next_basename('embed')
        pg: PsfgenScripter = self.scripters['psfgen']
        pg.newscript(self.basename, additional_topologies=self.quilt.addl_streamfiles)
        pg.usescript('bilayer_embed')
        # regenerate=False: the bilayer_embed script does its own regenerate+writepsf for
        # every structure it writes (prefill, filled, and the autoionized final psf). A
        # trailing 'regenerate angles dihedrals' appended here would run after the final
        # files are already written, with no consumer -- pure wasted work on a ~2M-atom
        # psfgen context.
        pg.writescript(self.basename, guesscoord=False, regenerate=False, force_exit=True, writepsf=False, writepdb=False)
        self.register(self.basename, key='tcl', artifact_type=PsfgenInputScriptArtifact)
        quilt_state: StateArtifacts = self.get_current_artifact('quilt_state')
        bilayer_psf: str = quilt_state.psf.name
        bilayer_pdb: str = quilt_state.pdb.name
        bilayer_xsc: str = quilt_state.xsc.name
        protein_state: StateArtifacts = self.get_current_artifact('state')
        protein_psf: str = protein_state.psf.name
        protein_pdb: str = protein_state.pdb.name
        logger.debug(f'Embedding {protein_pdb} with z_ref_group {z_ref_group} at z={z_value:.3f} into bilayer {bilayer_pdb}')
        result = pg.runscript(psf=protein_psf,
                              pdb=protein_pdb,
                              bilayer_psf=bilayer_psf,
                              bilayer_pdb=bilayer_pdb,
                              bilayer_xsc=bilayer_xsc,
                              z_ref_group=protect_str_arg(z_ref_group),
                              z_lo_dum=zvals[0],
                              z_hi_dum=zvals[1],
                              z_value=z_value,
                              # `embed.zdist` was declared (default 20) and never passed, so every
                              # build got the script's own 10.0; the schema default is now 10
                              zdist=float(self.embed_specs.get('zdist', 10.0)),
                              o=self.basename)
        if result != 0:
            raise PestiferBuildError(f'psfgen failed with result {result} for {self.basename}')
        self.register(self.basename, key='log', artifact_type=PsfgenLogFileArtifact)
        self.register(dict(
            psf=PSFFileArtifact(self.basename, pytestable=True), 
            pdb=PDBFileArtifact(self.basename, pytestable=True), 
            xsc=NAMDXscFileArtifact(self.basename)), key='state', artifact_type=StateArtifacts)
        self.register_tmpfiles_from_tcl(f'{self.basename}.log')
        logger.debug(f'Embedding completed with result {result}')
        return result

    
