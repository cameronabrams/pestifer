# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""
This module implements the ``make-pdb-collection`` subcommand.  It generates a PDB collection from the CHARMM force field residue database.  The purpose is to generate 3D structures for all standalone (small-molecule) residues defined in the CHARMM force field, which can be used for molecular dynamics simulations and system preparation.
"""
from copy import deepcopy
import glob
import logging
import os
import shutil
import re
import yaml
import numpy as np
from   itertools            import product

from   pidibble.pdbparse    import PDBParser

from pestifer.objs import resid
from pestifer.scripters.namd import NAMDScripter
from pestifer.scripters.psfgen import PsfgenScripter

from  .charmmffcontent      import CHARMMFFContent
from ..core.config          import Config
from ..core.controller      import Controller
from ..core.resourcemanager import ResourceManager
from ..util.coord import PDBSerialDecoder
from ..util.stringthings    import my_logger
from ..psfutil.psfcontents  import PSFContents

from . import fileset
from .fileset import add as _add_charmmfile

logger = logging.getLogger(__name__)

# Fluid area per acyl chain (A^2).  A single-molecule athermal-MC confinement cylinder is sized as
# n_chains * this value (times the geometric inflation factor).  Calibrated from DMPC: a 2-chain lipid
# gets cylinder_apl = 60 (2 x 30), which lands the melted ensemble near the fluid DMPC APL ~67.  This
# is what lets a 4-chain cardiolipin be confined at ~120 rather than crushed into a 2-chain cylinder.
_PER_CHAIN_APL = 30.0

# Strength of the penalty holding acyl tails below the head reference plane, per Angstrom-atom of
# excursion above it.  Without it the confinement cylinder leaves the membrane normal open and the
# trans-ordering field cannot object -- its per-C-H term goes as cos^2(theta), so a chain folded
# 180 degrees scores exactly as well as an extended one, and 90% of drawn PE/PS conformers folded.
# A penalty rather than a hard ceiling: a wall partitions the space and traps a conformer that
# starts folded (measured 2026-10-02 -- SOPE went 8/10 folded to 10/10 under a hard ceiling, and
# DMPC, which never folds, lost 2 A of extension to the blocked pivots).  0.0 restores the old
# unconstrained sampler exactly.
_AXIAL_BIAS = 1.0

# Target chain order parameter (the -mean 1/2(3cos^2 theta - 1) over tail C-H vs the membrane normal
# computed by athermal_mc.ensemble_chain_order) for each bilayer phase.  Ld = None: the pure athermal
# MC (trans bias 0) already IS the fluid ensemble -- its order is the disordered floor, so there is
# nothing to tune (you cannot go more disordered).  Lo tunes the run_mc trans bias UP to an ordered
# target, extending the chains toward the liquid-ordered (cholesterol-rich raft) state.  The Lo value
# is PROVISIONAL -- calibrate against reference bilayers / the ex17 acceptance test; see
# docs/design/lipid-conformer-generation.md (Phase section).
_PHASE_ORDER_TARGET = {'Ld': None, 'Lo': 0.30}

_LO_COLLAPSE_FRACTION = 0.5
"""An ordered ensemble shorter than this fraction of its own unbiased one is folded, not ordered.

Calibrated against the shipped collections rather than picked: over 174 base/``__Lo`` pairs in
three successive releases, ordinary sampling noise puts Lo within a few percent of Ld (worst
benign case 0.94), while the two real collapses sit at 0.17 (``POPC__Lo``, v3.25.1) and 0.24
(``DMPG__Lo``, the release before).  0.5 separates them with a wide margin on both sides and
flags nothing else."""

_MAX_ORDER_RESEEDS = 3
"""Reseeds before giving up on an ordered ensemble that keeps collapsing.

Measured 2026-10-05 on ``POPC__Lo``: of five seeds only seed 0 collapsed, and it is the one that
shipped.  The other four needed a trans bias of 2.5-5.0 to reach the same chain order that seed 0
chased to 20.0 by folding, so one reseed is usually enough and three is cheap insurance."""


_TRANS_CC_RISE = 1.27
"""Axial rise per C-C bond in an all-trans acyl chain (A).  Normalizes a chain's descent by what
that chain could achieve if fully extended, so one threshold serves every chain length."""

_MIN_CHAIN_EXTENSION = 0.25
"""A chain must descend at least this fraction of its own all-trans contour below its attachment.

Set from geometry, not tuned.  Classifying the worst conformer of every suspect entry in the
3.26.0 collection by its tip's axial drop AND its radial displacement separates cleanly: at
r <= 0.21 every case is a fold (tip back up near its attachment: DEPA 0.07, SOPG 0.02,
POPI24 0.11, DXPC 0.21) or a splay (tip flung sideways: DYPS 0.07), while at r >= 0.26 every
case descends, merely tilted (POPE 0.27, DCPC 0.27, DMPI2A 0.26, SAPI24 0.42).  The shipped
POPC__Lo defect scored 0.07 and its replacement 0.76.

Unsaturation does NOT need a correction here, which was checked rather than assumed: median r by
(chain length, sp2 count) runs 0.81/0.75/0.73/0.75/0.72/0.60 from fully saturated to twelve sp2
carbons, so the chemistry costs ~0.15 of median against a cut sitting 0.4 below it."""

_MAX_FOLD_REDRAWS = 4
"""Extra draws allowed while topping up an ensemble whose conformers keep coming back folded.

The median entry has no failing conformer at all (median per-conformer minimum r is 0.68 over
1720 shipped conformers), so this costs nothing on ~95% of entries; the worst -- DXPC at 8/10
failing -- needs several.  Bounded so a pathological entry fails loudly instead of looping."""


_MAX_CHAINS_WITHOUT_STRETCH = 2
"""A molecule with more than this many acyl chains is crowded enough that the MC sampler
cannot open a closed chain on its own.

Crowding alone is not the trigger -- see :func:`stretch_before_sampling`.  Twelve TWO-chain
entries are built just as coiled as the cardiolipins and the sampler opens every one of them
(worst arm, medians 0.48-0.83), so stretching them would be churn on working entries."""

_MIN_IC_END_TO_END = 1.0 / 3.0
"""A chain whose IC-built ends sit closer than this fraction of its contour is coiled, not bent.

End-to-end over contour rather than an axial drop, because this is measured BEFORE the orient
step and so must not depend on which way the molecule points.

The cut separates the two groups cleanly rather than being fitted to one: every CL2-type
cardiolipin sits at 0.28 and every one of them is fixed by stretching, while PMCL2 at 0.36 and
the CL1 entries at 0.44 are not -- stretching those made them WORSE, PMCL2 so much so that it
stopped generating at all."""


_MAX_FALLBACK_BIAS_ITERS = 5
"""Bisection steps for the largest non-collapsing trans bias, used only when the order target is
out of reach and the bias bound folds the chains.  Five halvings of (0, 40) resolve 1.25."""

_MIN_UNSATURATIONS_TO_STRETCH = 4
"""A two-chain lipid with a chain carrying at least this many C=C bonds is stretched before MC.

An all-cis polyene's IC-built chain is curled, and the curl is held by contacts across its cis
bonds that no torsion can relieve, so from that start most pivots of the chain overlap something.
Measured 2026-11-20 on the regeneration with double bonds held rigid: PDOPC's DHA chain moved
0.03 A (tip-to-attachment SD over 40 draws) and failed the fold guard in all 40; SDPC 0/40;
the arachidonoyl DAPC/DAPE/DAPG fell short of ten in five draws.  Stretched first, all four kept
their double bonds cis and gave 36-40 of 40 passing draws with chains spreading 6.5-9.1 A, as
POPC's do (6.5-7.1).  Linoleoyl (2) and linolenoyl (3) entries generated and moved unaided, so
the cut sits at 4: arachidonoyl and above.

The comment that kept these entries unstretched -- "the sampler opens every one of them unaided"
-- was true only because the sampler was turning their double bonds trans to do it."""


def init_companion_streams(charmm_topfile: str) -> list[str]:
    """Streams the single-molecule ``init`` build of a residue from ``charmm_topfile`` also needs.

    A residue defined in one stream can take topology or parameters from another.  The
    inositol entry once tested for ``'initosol.str'``, a typo that matched nothing, so inositol
    lipids were built without the glycolipid stream.
    """
    if charmm_topfile.endswith('detergent.str'):
        return ['toppar_all36_lipid_sphingo.str']
    if charmm_topfile.endswith('inositol.str'):
        return ['toppar_all36_carb_glycolipid.str']
    return []


def stretch_before_sampling(sampler: str, n_chains: int, min_end_to_end: float,
                            max_unsaturations: int = 0) -> bool:
    """Should the colvar-driven stretch run before this molecule is sampled?

    Always for the vacuum-MD sampler, whose ensemble comes out of the stretched state.

    For the athermal-MC sampler only when BOTH hold: the molecule is crowded (more than
    :data:`_MAX_CHAINS_WITHOUT_STRETCH` chains) AND its IC-built structure leaves some chain
    coiled (end-to-end under :data:`_MIN_IC_END_TO_END` of its contour).  Stretching pushes
    tails into a rod, which is what this sampler exists to avoid, so it has to be earned.

    Neither condition suffices alone, and both single-condition rules were tried and measured:

    * Crowding alone stretches every cardiolipin.  That fixes the CL2 family but regresses the
      CL1 entries, which were already healthy, and stops PMCL1/PMCL2 generating entirely --
      12 improved against 8 worse or failing.
    * A coiled start alone also catches twelve two-chain entries (DDOPC, SDPC, PDOPE and
      friends).  That rule was rejected because the sampler appeared to open them unaided -- but
      it did so by rotating their double bonds to trans, which it no longer may.

    Separately, a lipid with at most two chains is stretched when any chain carries
    :data:`_MIN_UNSATURATIONS_TO_STRETCH` or more C=C bonds (``max_unsaturations``); that is
    what those polyunsaturated entries need now.  The crowded-and-coiled rule is unchanged.
    """
    if sampler != 'mc':
        return True
    if n_chains > _MAX_CHAINS_WITHOUT_STRETCH:
        return min_end_to_end < _MIN_IC_END_TO_END
    return max_unsaturations >= _MIN_UNSATURATIONS_TO_STRETCH


def _read_pdb_names_coords(path):
    """Atom names and coordinates from a PDB, in file order.

    A local reader rather than the project parser: this runs inside the collection builder on a
    single-molecule file it has just written itself, and the decision it feeds must not depend
    on anything heavier being importable.
    """
    names, xyz = [], []
    with open(path) as fh:
        for line in fh:
            if line.startswith(('ATOM', 'HETATM')):
                names.append(line[12:16].strip())
                xyz.append([float(line[30 + 8 * i:38 + 8 * i]) for i in range(3)])
    return names, np.array(xyz)


def min_end_to_end_over_contour(coords, chain_rows) -> float:
    """Smallest chain end-to-end distance as a fraction of its all-trans contour.

    Rotation-invariant on purpose: this is read off the structure built from internal
    coordinates, before anything has oriented the molecule along the membrane normal, so an
    axial measure would be reading an arbitrary direction.
    """
    if not chain_rows:
        return float('inf')
    return min(float(np.linalg.norm(coords[a] - coords[t])) / ((n - 1) * _TRANS_CC_RISE)
               for a, t, n in chain_rows)


def acyl_chain_rows(names: list[str], min_length: int = 8) -> list[tuple[int, int, int]]:
    """``[(attachment_row, tip_row, n_carbons)]`` for each real acyl chain.

    Chains are read off CHARMM's own naming -- ``C2n`` is sn-2, ``C3n`` is sn-1, ``CAn``/``CBn``
    and friends are a cardiolipin's arms -- taking the lowest-numbered carbon as the attachment
    and the highest as the tip.  ``min_length`` keeps a glycerol backbone from being read as a
    chain: ``C11``-``C13`` is three carbons and parses as a "chain 1" whose tip sits up by the
    headgroup, which is how an earlier fold audit reported PMCL1 as folded when it was not.
    """
    groups: dict[str, list[tuple[int, int]]] = {}
    for row, nm in enumerate(names):
        m = re.fullmatch(r'C([0-9A-Z])([0-9]+)', nm or '')
        if m:
            groups.setdefault(m.group(1), []).append((int(m.group(2)), row))
    out = []
    for members in groups.values():
        if len(members) >= min_length:
            members.sort()
            out.append((members[0][1], members[-1][1], len(members)))
    return out


def chain_extensions(coords: np.ndarray, chain_rows: list[tuple[int, int, int]],
                     axis_dir: np.ndarray) -> list[float]:
    """Per chain, its tip's descent below its own attachment as a fraction of its contour.

    Measured against each chain's OWN attachment rather than a shared head plane, because the
    failure being caught is one chain folding while its partner extends normally -- a molecule-
    wide head-to-tail number averages those two and reports neither.
    """
    out = []
    for a, t, n in chain_rows:
        drop = float(np.dot(coords[a] - coords[t], axis_dir))
        out.append(drop / ((n - 1) * _TRANS_CC_RISE))
    return out


def conformer_is_folded(coords: np.ndarray, chain_rows: list[tuple[int, int, int]],
                        axis_dir: np.ndarray, threshold: float = _MIN_CHAIN_EXTENSION) -> bool:
    """True when ANY chain fails to descend.  The minimum over chains, never the mean."""
    r = chain_extensions(coords, chain_rows, axis_dir)
    return bool(r) and min(r) < threshold


def ensemble_collapsed(ordered_extent: float, unbiased_extent: float,
                       fraction: float = _LO_COLLAPSE_FRACTION) -> bool:
    """Did a trans-ordered ensemble buy its chain order by FOLDING rather than extending?

    ``ordered_extent`` and ``unbiased_extent`` are mean head-to-tail z-extents of the same
    residue's tuned and bias-free ensembles.  Ordering straightens chains, so the ordered
    ensemble cannot be dramatically shorter than the fluid one it came from; when it is, the
    chains have satisfied the ``cos^2(theta)`` order objective by inverting, which scores
    identically (see :attr:`~pestifer.charmmff.athermal_mc.MoleculeMC.axial_limit`).

    An unmeasurable or zero control answers ``False``: with no baseline there is no evidence of
    collapse, and refusing to write a conformer set on a missing measurement would turn a silent
    wrong answer into a loud wrong failure.
    """
    if not (unbiased_extent > 0.0) or ordered_extent != ordered_extent:
        return False
    return ordered_extent < fraction * unbiased_extent

# How far below the Lo order target a tuned ensemble may land and still count as ordered.  A lipid
# whose tuned order clamps more than this below the target could not be ordered (cis-unsaturated
# chains) and is recorded phase_effective='Ld'.
_LO_REACHED_MARGIN = 0.05


def phase_order_target(phase):
    """Chain-order target for a bilayer ``phase`` (``'Ld'`` | ``'Lo'``), or ``None`` for no tuning.

    ``None`` -- returned for no phase and for ``'Ld'`` (the athermal fluid ensemble needs no ordering
    bias) -- means "do not tune": the generator samples once at trans bias 0.
    """
    if phase is None:
        return None
    try:
        return _PHASE_ORDER_TARGET[phase]
    except KeyError:
        raise ValueError(f'unknown bilayer phase {phase!r}; expected one of '
                         f'{sorted(_PHASE_ORDER_TARGET)}')


def all_chains_saturated(chain_info) -> bool:
    """Whether every annotated acyl chain has zero C=C unsaturations.

    ``chain_info`` comes from :meth:`lipid_annotate`.  NOTE this is *not* the same as "can be ordered
    into Lo": the ``unsaturations`` count does not distinguish cis from trans, so a sphingomyelin
    (whose sphingosine base carries a *trans* double bond that does NOT kink) reads as unsaturated
    here yet still orders under the trans bias.  So this is a cheap *candidate pre-filter* only --
    the authoritative Lo/Ld verdict is the tuned order (phase_effective).  Empty chain_info (e.g. a
    detergent or sterol) -> False.
    """
    if not chain_info:
        return False
    return all(int(c.get('unsaturations', 0)) == 0 for c in chain_info)


def largest_uncollapsed_bias(extent_at, unbiased_extent: float, collapsed_bias: float,
                             iters: int = _MAX_FALLBACK_BIAS_ITERS) -> float:
    """Largest trans bias in ``[0, collapsed_bias)`` whose ensemble does not collapse.

    ``extent_at(bias)`` returns that ensemble's mean head-to-tail z-extent.  Bias 0 is the
    unbiased control and never collapses against itself, so the answer is at worst 0.  Assumes
    collapse sets in above some bias, which is what the probes show; bisection returns the last
    bias seen extended.
    """
    lo, hi = 0.0, float(collapsed_bias)
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        if ensemble_collapsed(extent_at(mid), unbiased_extent):
            hi = mid
        else:
            lo = mid
    return lo


def _bisect_to_order(order_of, target, bounds, tol=0.02, max_iters=6):
    """Bisect a scalar knob to hit a chain-order ``target`` for a monotonic ``order_of(knob)``.

    The monotonic direction (order rising or falling with the knob) is inferred from the endpoints,
    so this serves either parametrization -- e.g. a trans-bias strength (order rises with it) or a
    cylinder looseness (order falls).  Returns ``(best_knob, best_order, bracketed)``; ``bracketed``
    is False when ``target`` lies outside the order range spanned by ``bounds`` (then the closest
    bound is returned and the caller should warn).
    """
    a, b = bounds
    oa, ob = order_of(a), order_of(b)
    best = min(((abs(oa - target), a, oa), (abs(ob - target), b, ob)), key=lambda t: t[0])
    if target < min(oa, ob) - 1e-9 or target > max(oa, ob) + 1e-9:
        return best[1], best[2], False
    increasing = ob >= oa                      # order rises from a to b
    for _ in range(max_iters):
        if best[0] <= tol:
            break
        m = 0.5 * (a + b)
        om = order_of(m)
        if abs(om - target) < best[0]:
            best = (abs(om - target), m, om)
        if (om < target) == increasing:        # target lies on the b side of m
            a = m
        else:                                  # target lies on the a side of m
            b = m
    return best[1], best[2], True


def auto_cylinder_apl(chain_info, *, substream: str = '', per_chain: float = _PER_CHAIN_APL) -> float:
    """On-the-fly confinement-cylinder APL from the lipid's acyl-chain count.

    ``chain_info`` is the per-chain list produced by the head/tail network analysis
    (:meth:`~pestifer.charmmff.charmmfftop.CharmmResiTopology.generic_lipid_annotate`), so
    ``len(chain_info)`` is the number of acyl chains: 2 for a di-acyl PL, 4 for a cardiolipin, 1 for a
    lyso lipid.  The cylinder is sized ``n_chains * per_chain`` (A^2) so its cross-section tracks the
    lipid's real footprint rather than a global default.  Detergents annotate with an empty
    ``chain_info`` but do carry one chain, so 0 chains falls back to 1 (never 0)."""
    n = len(chain_info) if chain_info else 0
    if n == 0:
        n = 1   # detergents (and any lipid the labeler left un-split) have at least one chain
    return float(n) * per_chain


def _sample_and_write_mc_conformers(resid: str, psf_file: str, pdb_file: str,
                                    heads: list, tails: list, par_basenames: list,
                                    DB: CHARMMFFContent, *, nsamples: int, digits: int,
                                    cylinder_apl: float, cylinder_inflation: float,
                                    n_equil: int, n_decorr: int, seed: int,
                                    max_angle: float, radius_scale: float,
                                    target_order: float = None, order_tol: float = 0.02,
                                    max_tune_iters: int = 6,
                                    bias_bounds=(0.0, 40.0)) -> dict:
    """Athermal-MC sampler: melt the tails of a built lipid into a fluid-like conformer set.

    Given the built, minimized single-molecule ``psf_file`` + ``pdb_file`` (the same artifacts
    the vacuum-MD sampler would relax), identify the acyl-tail torsions, run cylinder-confined
    athermal MC (:mod:`pestifer.charmmff.athermal_mc`), and write ``{resid}-NN.pdb`` conformers
    that the shared ``info.yaml`` block below then measures.  This is the drop-in replacement for
    the vacuum ``NVT`` sampling that produced over-thin rod conformers.

    Parameters
    ----------
    psf_file, pdb_file : str
        The built topology and (minimized/oriented) coordinates.
    heads, tails : list[str]
        Head reference atom name(s) and terminal tail-carbon name(s), as computed for the lipid.
    par_basenames : list[str]
        CHARMM parameter/stream file basenames whose NONBONDED records supply per-atom ``Rmin/2``.
    DB : CHARMMFFContent
        Used to resolve ``par_basenames`` to absolute paths.
    nsamples, digits, cylinder_apl, n_equil, n_decorr, seed
        MC controls; ``digits`` zero-pads the conformer filenames to match ``do_psfgen``.

    Returns
    -------
    int
        Number of conformer PDBs written.
    """
    from .charmmffprm import CharmmParamFile
    from .athermal_mc import (build_lipid_mc, run_mc, cylinder_radius_for_apl,
                              ensemble_chain_order)

    psf = PSFContents(psf_file, parse_topology=['bonds'])
    name_of = {a.serial: a.atomname for a in psf.atoms.data}
    type_of = {a.serial: a.atomtype for a in psf.atoms.data}
    mass_of = {a.serial: a.atomicwt for a in psf.atoms.data}

    # read the template PDB in file order; MC coordinate rows are indexed the same way
    template, coords, serials = [], [], []
    serial_of = PDBSerialDecoder()
    with open(pdb_file) as fh:
        for ln in fh:
            if ln.startswith(('ATOM', 'HETATM')):
                serials.append(serial_of(ln))
                coords.append((float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
                template.append(ln)
    coords = np.array(coords)
    row_of = {s: i for i, s in enumerate(serials)}

    masses = [mass_of[s] for s in serials]
    atomtypes = [type_of[s] for s in serials]
    bonds = [(row_of[b.serial1], row_of[b.serial2]) for b in psf.bonds]
    head_idx = [i for i, s in enumerate(serials) if name_of[s] in heads]
    tail_idx = [i for i, s in enumerate(serials) if name_of[s] in tails]

    params = CharmmParamFile()
    for base in set(par_basenames):
        try:
            local = DB.copy_charmmfile_local(base)   # materialize into cwd, return basename
            params.merge(CharmmParamFile.from_file(local))
        except Exception as exc:
            logger.debug(f'MC: skipping parameter file {base}: {exc}')
    missing = sorted(t for t in set(atomtypes) if t.upper() not in params.nonbonded)
    if missing:
        raise RuntimeError(f'MC conformer generation for {resid}: missing vdW (Rmin/2) '
                           f'parameters for atom types {missing}')
    rmin_half = [params.nonbonded[t.upper()].Rmin_half for t in atomtypes]

    # The cylinder (fixed at cylinder_inflation) is the *packing* knob -- it sets the footprint/APL,
    # not the chain order (an athermal MC stays fluid however tight the cylinder, because nothing
    # drives the chains trans).  Ordering is a separate knob: the run_mc trans bias.  So build the
    # molecule ONCE and vary only the bias per probe.
    R = cylinder_radius_for_apl(cylinder_apl, cylinder_inflation)
    mol = build_lipid_mc(coords, None, masses, bonds, head_idx, tail_idx, rmin_half,
                         cylinder_radius=R, radius_scale=radius_scale)
    if not mol.rotatable:
        logger.warning(f'MC {resid}: no rotatable tail torsions found; conformers will be copies')

    def _mean_z_extent(samples_):
        """Mean of the same head-to-tail z-extent the ``info.yaml`` block records per conformer.

        Deliberately the identical statistic -- min over (head, tail) pairs of ``|dz|`` -- rather
        than something merely similar, so the guard below and the shipped metric cannot disagree.
        It is a MINIMUM over pairs, which is what makes it sensitive: a two-chain lipid with one
        chain folded and one extended reports the folded one.
        """
        out = []
        for s in samples_:
            hz, tz = s[head_idx][:, 2], s[tail_idx][:, 2]
            out.append(float(np.abs(hz[:, None] - tz[None, :]).min()))
        return float(np.mean(out)) if out else float('nan')

    used_seed = seed
    for attempt in range(_MAX_ORDER_RESEEDS + 1):
        probed = {}   # bias -> (samples, chain_order)

        def order_of(bias, _seed=used_seed):
            samples = run_mc(mol, nsamples=nsamples, n_equil=n_equil, n_decorr=n_decorr,
                             axial_bias=_AXIAL_BIAS,
                             max_angle=max_angle, seed=_seed, torsion_bias=bias)
            order = ensemble_chain_order(samples, None, masses, bonds)
            probed[bias] = (samples, order)
            logger.info(f'MC {resid}: probe trans bias {bias:.2f} -> chain order {order:.3f}')
            return order

        if target_order is None:
            used_bias = 0.0
            order_of(used_bias)
            samples, order = probed[used_bias]
            logger.info(f'MC {resid}: {len(mol.rotatable)} tail torsions, '
                        f'{int(mol.confined.sum())} confined atoms, cylinder radius {R:.2f} A '
                        f'(APL {cylinder_apl:.0f} x inflation {cylinder_inflation:.2f}); '
                        f'chain order {order:.3f} (no bias)')
            break

        used_bias, tuned_order, bracketed = _bisect_to_order(
            order_of, target_order, bounds=bias_bounds, tol=order_tol, max_iters=max_tune_iters)
        samples, order = probed[used_bias]
        if not bracketed:
            logger.warning(f'MC {resid}: chain-order target {target_order:.3f} not reachable within '
                           f'trans-bias {bias_bounds}; using the closest bound '
                           f'(bias {used_bias:.2f}, order {order:.3f})')
        logger.info(f'MC {resid}: tuned trans bias to {used_bias:.2f} at fixed cylinder '
                    f'(radius {R:.2f} A, APL {cylinder_apl:.0f} x inflation {cylinder_inflation:.2f}); '
                    f'chain order {order:.3f} vs target {target_order:.3f} '
                    f'({len(mol.rotatable)} tail torsions)')

        # ORDER MUST NOT BE BOUGHT BY FOLDING.  `_bisect_to_order` always evaluates the lower
        # bound (bias 0) first, so the unbiased ensemble of this very residue is in hand, for
        # free, as the control: an ordered ensemble is the fluid one with its chains straightened,
        # so it cannot be dramatically SHORTER.  When it is, the trans bias has been satisfied by
        # inversion instead of extension -- the `cos^2(theta)` degeneracy makes a hairpin score
        # exactly as well as an extended chain (see MoleculeMC.axial_limit), and the axial ceiling
        # cannot object to one that comes back to just under the head plane.
        ordered_extent, unbiased_extent = _mean_z_extent(samples), _mean_z_extent(probed[0.0][0])
        if not ensemble_collapsed(ordered_extent, unbiased_extent):
            break
        if not bracketed:
            # The target is out of reach AND the strongest field folds the chains.  Reseeding
            # cannot help -- the target was unreachable at this seed and will be at the next --
            # so take the most ordered ensemble that is still extended: bisect the bias between
            # 0 (the unbiased control, extended by definition) and the bound that collapsed.
            # Found 2026-11-20 on CER220__Lo, which reached 0.311 only while the sampler could
            # rotate its sphingosine C4=C5; with that bond rigid it folds at bias 40, every seed.
            def _extent_at(bias):
                if bias not in probed:
                    order_of(bias)
                return _mean_z_extent(probed[bias][0])
            used_bias = largest_uncollapsed_bias(_extent_at, unbiased_extent, used_bias)
            samples, order = probed[used_bias]
            # "Out of reach" here means not bracketed by the two bounds, and a bound that folds
            # can read LOW (DSPS: bias 40 folded below target while bias 5 reached 0.312), so
            # the fallback may well meet the target.  Say which.
            verdict = ('meets the target' if order >= target_order - order_tol
                       else 'is LESS ordered than the phase asks for')
            logger.warning(
                f'MC {resid}: the strongest trans bias folds the chains without bracketing the '
                f'chain-order target {target_order:.3f}; using the largest bias that does not fold '
                f'them (bias {used_bias:.2f}, order {order:.3f}), which {verdict}.')
            break
        logger.warning(
            f'MC {resid}: the tuned ensemble COLLAPSED -- mean head-to-tail z-extent '
            f'{ordered_extent:.2f} A against {unbiased_extent:.2f} A unbiased (bias '
            f'{used_bias:.2f}, order {order:.3f}). The chains satisfied the order target by '
            f'folding, not by extending. Reseeding {used_seed} -> {used_seed + 1}.')
        used_seed += 1
    else:
        # Loud rather than shipped.  v3.25.1 shipped POPC__Lo with all ten conformers hairpinned
        # (sn-2 tip 7.7 A below its own phosphate instead of 23.5) because nothing checked this;
        # it cost ~4.7 A of built bilayer thickness and was invisible to a fold audit keyed on
        # "tip above the phosphate", since the fold stopped just under the head plane.  Measured
        # 2026-10-05: of five seeds only seed 0 -- the one that shipped -- collapsed.
        raise RuntimeError(
            f'MC conformer generation for {resid}: the ordered ensemble (target order '
            f'{target_order:.3f}) collapsed at every '
            f'seed tried ({seed}..{used_seed}); its mean head-to-tail z-extent stayed below '
            f'{_LO_COLLAPSE_FRACTION:.0%} of the unbiased ensemble\'s. Refusing to write a folded '
            f'conformer set.')

    # DISCARD CONFORMERS WHOSE CHAINS DO NOT DESCEND, AND DRAW REPLACEMENTS.
    #
    # The collapse guard above compares an ORDERED ensemble against its own unbiased one, so it
    # cannot see anything here: a base-phase entry IS the unbiased ensemble and has no control to
    # be measured against.  That is where the remaining damage sits -- 85 of 1720 conformers in
    # 35 entries of the 3.26.0 collection, with fully SATURATED chains descending as little as
    # 0.01 of their contour, which no kink can excuse.
    #
    # A tail-rejection, deliberately not a ranking: keeping the most-extended N would bias the
    # ensemble toward order and could thicken every bilayer built from it.  Rejecting a ~5% tail
    # leaves the surviving distribution where the sampler put it.
    chain_rows = acyl_chain_rows([name_of[s] for s in serials])
    if not chain_rows:
        logger.debug(f'MC {resid}: no acyl chains resolved; fold filtering skipped')
    else:
        def _ok(sample):
            return not conformer_is_folded(sample, chain_rows, mol.axis_dir)

        kept = [s for s in samples if _ok(s)]
        rejected = len(samples) - len(kept)
        redraw_seed, redraws = used_seed, 0
        while len(kept) < nsamples and redraws < _MAX_FOLD_REDRAWS:
            redraws += 1
            redraw_seed += 1
            logger.info(f'MC {resid}: {rejected} conformer(s) rejected as folded (a chain '
                        f'descending < {_MIN_CHAIN_EXTENSION:.0%} of its contour); redraw '
                        f'{redraws} at seed {redraw_seed}')
            # Redraw at the SAME tuned bias: a different bias would move the chain order the
            # tuner just resolved, so the ensemble would no longer be the phase it claims.
            more = run_mc(mol, nsamples=nsamples, n_equil=n_equil, n_decorr=n_decorr,
                          axial_bias=_AXIAL_BIAS, max_angle=max_angle, seed=redraw_seed,
                          torsion_bias=used_bias)
            rejected += sum(1 for s in more if not _ok(s))
            kept.extend(s for s in more if _ok(s))
        if len(kept) < nsamples:
            raise RuntimeError(
                f'MC conformer generation for {resid}: only {len(kept)} of {nsamples} conformers '
                f'have every chain descending at least {_MIN_CHAIN_EXTENSION:.0%} of its contour, '
                f'after {redraws} redraw(s). Refusing to write an ensemble of folded chains.')
        if rejected:
            logger.info(f'MC {resid}: kept {nsamples} conformers, rejected {rejected} folded')
        samples = kept[:nsamples]

    for f, s in enumerate(samples):
        with open(f'{resid}-{f:0{digits}d}.pdb', 'w') as out:
            for row, ln in enumerate(template):
                x, y, z = s[row]
                out.write(f'{ln[:30]}{x:8.3f}{y:8.3f}{z:8.3f}{ln[54:]}')
            out.write('END\n')
    return {'nconf': len(samples), 'torsion_bias': float(used_bias),
            'chain_order': (float(order) if order == order else None),
            'mc_seed': int(used_seed)}


def do_psfgen(resid: str, DB: CHARMMFFContent, RM: ResourceManager = None,
              lenfac: float = 1.2, minimize_steps: int = 500,
              sample_steps: int = 5000, nsamples: int = 10,
              sample_temperature: float = 300,
              refic_idx: int = 0, force_constant: float = 1.0,
              borrow_ic_from: str = None, sampler: str = 'md',
              cylinder_apl: float = None, cylinder_inflation: float = 1.9,
              mc_n_equil: int = 20000, mc_n_decorr: int = 3000, mc_seed: int = 0,
              mc_max_angle: float = np.pi / 6, mc_radius_scale: float = 0.8,
              phase: str = None):
    """ 
    Generate a PDB file for a residue defined by the CHARMM force field using psfgen, and sample it using NAMD.  Also generate the ``info.yaml`` file for this residue.

    This function uses the :class:`pdibble.pdbparse.PDBParser` to read in generated PDB files and :class:`~pestifer.psfutil.psfcontents.PSFContents` to read in generated PSF files to make measurements needed for the ``info.yaml`` files.

    Parameters
    ----------
    resid : str
        The residue ID for which to generate the PDB file.
    DB : :class:`~pestifer.charmmff.charmmffcontent.CHARMMFFContent`
        The database containing CHARMM residue information.
    lenfac : float, optional
        The lengthening factor to apply to the residue (default is 1.2).
    minimize_steps : int, optional
        The number of minimization steps to perform (default is 500).
    sample_steps : int, optional
        The total number of sampling steps to perform (default is 5000).
    nsamples : int, optional
        The number of samples to generate (default is 10).
    sample_temperature : float, optional
        The temperature to use for sampling (default is 300 K).
    refic_idx : int, optional
        The index of the reference IC to use (default is 0).
    force_constant : float, optional
        The force constant to use for sampling (default is 1.0).
    borrow_ic_from : str, optional
        The residue ID from which to borrow internal coordinates (default is None).

    """
    if nsamples > sample_steps:
        raise ValueError(f'nsamples ({nsamples}) must be less than or equal to sample_steps ({sample_steps})')
    digits = len(str(nsamples))
    topo = DB.get_resi(resid)
    synonym = topo.synonym
    meta = topo.metadata
    charmm_topfile = meta.get('charmmtopfile', None)
    logger.debug(f'do_psfgen for {resid} with metadata {meta}')
    if borrow_ic_from:
        logger.debug(f'borrowing ICs from {borrow_ic_from}')
        take_my_ics = DB.get_resi(borrow_ic_from)
        topo.copy_ICs_from(take_my_ics)
    charmm_topfile, stream, substream = meta['charmmfftopfile'], meta['streamID'], meta['substreamID']
    charmm_topfile = os.path.basename(charmm_topfile)
    logger.debug(f'charmm_topfile: {charmm_topfile}, stream: {stream}, substream: {substream}')

    # Sterols (cholesterol substream) are dominated by a rigid fused-ring system; the grid packer
    # only ever needs a single representative conformer for them.  Force single-conformer generation
    # -- skip both the MD and the athermal-MC tail sampling and emit one minimized structure --
    # regardless of the requested sampler.
    is_sterol = (substream == 'cholesterol')
    if is_sterol and sampler != 'single':
        logger.info(f'{resid} is a sterol ({substream}); generating a single rigid conformer '
                    f"(skipping '{sampler}' sampling)")
        sampler = 'single'
    if sampler == 'single':
        nsamples, digits = 1, 1
    # substream_overrides = DB.overrides.get('substreams', {})
    # ss_override = substream_overrides.get(resid, None)
    # if ss_override is not None:
    #     substream = ss_override
    #     logger.debug(f'Overriding substream for {resid} from {meta["substreamID"]} to {substream}')
    #     meta['substreamID'] = substream
    if charmm_topfile is None:
        return -2
    if topo.error_code != 0:
        topo.show_error(logger.warning)
        # my_logger(f'Parsing error for {resid}',logger.warning,just='^',frame='!',fill='!') 
        with open(f'{resid}-topo.rtf','w') as f:
            topo.to_file(f)
        # return -1

    # for b in topo.bonds:
    #     logger.debug(f'{b.name1}-{b.name2}')
    my_logger(f'{os.path.basename(charmm_topfile)}', logger.info, just='^', frame='*', fill='*')

    tasklist = [
        {'continuation': {'psf': f'{resid}-init.psf', 'pdb': f'{resid}-init.pdb', 'verify_parameters': False}},
         {'md': {'ensemble': 'minimize', 'nsteps': 0, 'minimize': minimize_steps, 'dcdfreq': 0, 'xstfreq': 0, 'temperature': 100}},
    ]
    heads = []
    chain_info = []
    pending_stretch = None
    if stream == 'lipid':
        topo.lipid_annotate()
        ano = topo.annotation
        heads, tails, shortest_paths, chain_info = ano.get('heads', []), ano.get('tails', []), ano.get('shortest_paths', {}), ano.get('chain_info', [])
        if substream == 'cholesterol' or substream == 'model':
            pass
        elif substream == 'detergent':
            logger.debug('detergent')
            logger.debug(f'heads: {heads}. tails: {tails}, shortest_paths: {shortest_paths}, chain_info: {chain_info}')
            pass
        else:
            logger.debug(f'heads: {heads}. tails: {tails}, shortest_paths: {shortest_paths}, chain_info: {chain_info}')
            groups = {}
            distances = {}
            dvalue = {}
            harmonics = {}
            colvars = []
            distance = []
            for chain in chain_info:
                logger.debug(f'chain: {chain}')
                head = chain.get('head', None)
                heads.append(head)
                tail = chain.get('tail', None)
                tails.append(tail)
                groups[f'head_{head}'] = {'atomnames': [head]}
                groups[f'tail_{tail}'] = {'atomnames': [tail]}
                distances[f'head_{head}_tail_{tail}'] = {'groups': [f'head_{head}', f'tail_{tail}']}
                dvalue[f'head_{head}_tail_{tail}'] = chain.get('tail_distance',-1) * lenfac
                colvars.append(f'head_{head}_tail_{tail}')
                distance.append(dvalue[f'head_{head}_tail_{tail}'])
                harmonics[f'head_{head}_tail_{tail}_stretch'] = {
                    'colvars': [f'head_{head}_tail_{tail}'],
                    'forceConstant': force_constant,
                    'distance':[dvalue[f'head_{head}_tail_{tail}']]}
            for i_chain in chain_info:
                for j_chain in chain_info:
                    if i_chain == j_chain or j_chain['chain_id'] < i_chain['chain_id']:
                        continue
                    i_tail = i_chain.get('tail', None)
                    j_tail = j_chain.get('tail', None)
                    distances[f'tail_{i_tail}_tail_{j_tail}'] = {'groups': [f'tail_{i_tail}', f'tail_{j_tail}']}
                    harmonics[f'tail_{i_tail}_tail_{j_tail}_attract'] = {
                        'colvars': [f'tail_{i_tail}_tail_{j_tail}'],
                        'forceConstant': force_constant,
                        'distance':[4.0]}
            # run a non-equilibrium MD simulation to bring the tails together to make a 'standard' conformation
            base_md = {'ensemble': 'NVT', 'nsteps': 15000, 'dcdfreq': 100, 'xstfreq': 100, 'temperature': 100}
            colvar_specs = {'groups': groups, 'distances': distances, 'harmonics': harmonics}
            base_md['colvar_specs'] = deepcopy(colvar_specs)
            assert 'minimize' not in base_md
            logger.debug(f'base_md {base_md}')
            # The colvar-driven stretch pushes tails apart into a 'standard' (rod-like) shape --
            # exactly what the athermal-MC sampler exists to avoid, so it is skipped for
            # sampler='mc' ... EXCEPT on a multi-arm lipid, where skipping it is worse.
            #
            # That exception was measured, not assumed.  A cardiolipin's four chains are built
            # from internal coordinates into a crowded coil around one backbone, and the MC
            # sampler -- torsional, with overlap rejection -- opens three of them and leaves the
            # fourth closed.  Across the SIX CL2-type cardiolipins the same arm sits in a band of
            # about 0.24-0.28 of its all-trans contour while its three siblings span 0.4-0.9: a
            # band roughly ten times narrower, straddling the 0.25 fold threshold, so which side
            # an entry falls on is near-arbitrary.  LNACL2 falls below it and cannot be generated
            # at all; TLCL2 clears it by a hundredth.
            #
            # Run the stretch first and the same arm reaches 0.77 (LNACL2: A 0.82, B 0.77, C 0.67,
            # D 0.62), so nothing about the molecule prevents it -- only where the sampler starts.
            # Melting a rod back to a fluid ensemble is the one thing this sampler is known to do
            # well, which is why stretching first is the cheaper trade here than leaving an arm
            # that never opens.
            #
            # Two-chain lipids are deliberately untouched: they are not crowded, their worst arm
            # sits at a median of 0.71, and re-rodding them would risk the ordering the sampler
            # was built to avoid for no gain.
            #
            # But the decision cannot be made HERE.  It turns on how coiled the IC-built
            # structure is, and psfgen has not written it yet -- this tasklist is built BEFORE
            # the Controller that runs psfgen exists.  So hold the stage and splice it in once
            # there is a structure to measure.
            if sampler == 'mc':
                pending_stretch = {'md': base_md}
            else:
                tasklist.append({'md': base_md})
    else:
        my_logger(f'{resid} is from stream {stream}', logger.debug, just='^', frame='!', fill='!')
        with open(f'{resid}-topo.rtf', 'w') as f:
            topo.to_file(f)
    logger.debug(f'heads: {heads}')
    if len(heads) > 0:
        # reorient molecule so head is at highest z position if molecule is rotated about its COM
        tasklist.append({'manipulate': {'mods': {'orient': [f'z,{heads[0]}']}}})
    # The vacuum sampling MD (below) generates the conformer ensemble for sampler='md'.  For
    # sampler='mc' the ensemble comes from athermal MC on the minimized+oriented structure
    # instead (run after do_tasks); for sampler='single' (sterols) the minimized+oriented
    # structure IS the sole conformer.  Neither schedules a sampling MD.
    if sampler not in ('mc', 'single'):
        # do a conformer-generation MD simulation with the external forces dialed down a bit
        base_md = {'ensemble': 'NVT', 'nsteps': sample_steps, 'dcdfreq': sample_steps // nsamples, 'xstfreq': 100, 'temperature': sample_temperature}
        if substream not in ['cholesterol', 'detergent']:
            for cv, spec in colvar_specs['harmonics'].items():
                if 'forceConstant' in spec:
                    spec['forceConstant'] *= 0.1
            base_md['colvar_specs'] = deepcopy(colvar_specs)
        tasklist.append({'md': base_md})
        logger.debug(f'base_md (2): {base_md}')
    # All NAMD runs for PDB collection are single-molecule vacuum runs; restrict to 1 core.
    # `pending_stretch` is not in `tasklist` yet -- it is spliced in after psfgen -- so it has
    # to be included by hand here or it would be the one stage that runs multi-core.
    for task_dict in tasklist + ([pending_stretch] if pending_stretch is not None else []):
        if 'md' in task_dict:
            task_dict['md']['single-core'] = True
    userspecs = {'title': f'Build PDBCollection entry for {resid}', 'tasks': tasklist}
    config = Config(quiet=True, RM=RM).configure_new()
    C = Controller().configure(config=config, userspecs=userspecs, terminate=False)
    # First we de-novo generate a pdb/psf file using seeded internal coordinates
    W: PsfgenScripter = C.tasks[0].scripters['psfgen']
    logger.debug(f'charmm_topfile from resiDB entry {topo.resname}: {charmm_topfile}')
    extension = os.path.splitext(charmm_topfile)[1][1:]
    if extension not in ['rtf', 'str']:
        raise ValueError(f'Invalid CHARMM topology file extension: {extension}. Expected .rtf or .str.')
    _add_charmmfile(W.charmmff_config, charmm_topfile, extension)
    for companion in init_companion_streams(charmm_topfile):
        _add_charmmfile(W.charmmff_config, companion, 'str')

    W.newscript('init')
    if topo.to_psfgen(W, refic_idx=refic_idx) == -1:
        my_logger(f'No valid IC\'s for {resid}', logger.warning, just='^', frame='!', fill='!')
        with open(f'{resid}-topo.rtf', 'w') as f:
            topo.to_file(f)
        return -1
    W.writescript(f'{resid}-init')
    W.runscript()
    with open('init.log', 'r') as f:
        loglines = f.read().split('\n')
    for l in loglines:
        if 'Warning: failed to guess coordinates' in l:
            my_logger(f'psfgen failed for {resid}', logger.warning, just='^', frame='!', fill='!')
            with open(f'{resid}-topo.rtf', 'w') as f:
                topo.to_file(f)
            return -3

    # psfgen has now written {resid}-init.pdb, so the coiled-ness of the IC build can finally be
    # measured -- and it must be measured HERE rather than guessed at tasklist-construction time,
    # where an earlier version of this read a file that did not exist yet.
    if pending_stretch is not None:
        ic_names, ic_coords = _read_pdb_names_coords(f'{resid}-init.pdb')
        ic_min_ee = min_end_to_end_over_contour(ic_coords, acyl_chain_rows(ic_names))
        max_uns = max((int(c.get('unsaturations', 0)) for c in chain_info), default=0)
        if stretch_before_sampling(sampler, len(chain_info), ic_min_ee, max_uns):
            logger.info(f'{resid}: stretching before MC -- {len(chain_info)} chains, a chain '
                        f'built at {ic_min_ee:.2f} of its contour end to end, and up to '
                        f'{max_uns} C=C in one chain')
            spliced = list(userspecs['tasks'])
            at = next((i for i, t in enumerate(spliced) if 'manipulate' in t), len(spliced))
            spliced.insert(at, pending_stretch)
            C.reconfigure_tasks(spliced)
        else:
            logger.debug(f'{resid}: no stretch -- {len(chain_info)} chains, min end-to-end '
                         f'{ic_min_ee:.2f}')

    # now run the tasks to minimize, stretch, orient along z, equilibrate, and sample
    tasks = C.tasks
    par = []
    for task in tasks:
        if task.taskname == 'md':
            needed = []
            na: NAMDScripter = C.tasks[0].scripters['namd']
            if extension == 'str':
                # this is a stream file (combined topology/parameter file); charmm_topfile is ABSOLUTE, so we need to add its RELATIVE path to the list of parameter files
                _add_charmmfile(na.charmmff_config, charmm_topfile, extension)
            if charmm_topfile.endswith('sphingo.str'):
                needed = ['toppar_all36_carb_imlab.str',
                        'toppar_all36_lipid_lps.str']
            if charmm_topfile.endswith('detergent.str'):
                needed = ['toppar_all36_lipid_sphingo.str',
                        'toppar_all36_lipid_cholesterol.str',
                        'toppar_all36_carb_glycolipid.str']
            if charmm_topfile.endswith('inositol.str'):
                needed = ['toppar_all36_carb_glycolipid.str']
            if charmm_topfile.endswith('cardiolipin.str'):
                needed = ['toppar_all36_lipid_bacterial.str']
            if charmm_topfile.endswith('lps.str'):
                needed = ['toppar_all36_carb_imlab.str',
                        'toppar_all36_lipid_bacterial.str']

            for n in needed:
                _add_charmmfile(na.charmmff_config, n, 'str')

            par = fileset.parameters(fileset.resolve(na.charmmff_config))

    result = C.do_tasks()
    for k, v in result.items():
        logger.debug(f'{k}: {v}')
        if v['result'] != 0:
            with open(f'{resid}-topo.rtf', 'w') as f:
                topo.to_file(f)
            return -1
        
    # now sample: write the {resid}-NN.pdb conformer set, either from the vacuum-MD trajectory
    # (sampler='md'), from cylinder-confined athermal MC on the minimized structure
    # (sampler='mc'), or -- for sterols (sampler='single') -- the single minimized+oriented
    # structure itself; the shared info.yaml block below measures whichever set was produced.
    if sampler == 'single':
        state = C.tasks[-1].get_current_artifact('state')
        src = state.pdb.name if state and state.pdb else None
        if not src or not os.path.exists(src):
            logger.warning(f'single-conformer {resid}: no minimized structure produced')
            return -1
        shutil.copyfile(src, f'{resid}-{0:0{digits}d}.pdb')
    elif sampler == 'mc':
        state = C.tasks[-1].get_current_artifact('state')
        mc_psf = state.psf.name if state and state.psf else f'{resid}-init.psf'
        mc_pdb = state.pdb.name if state and state.pdb else None
        if not mc_pdb or not os.path.exists(mc_pdb):
            logger.warning(f'MC {resid}: no minimized structure to sample from')
            return -1
        # size the confinement cylinder to the lipid's real footprint: auto from the chain count
        # (n_chains x per-chain area) unless an explicit cylinder_apl was requested
        if cylinder_apl is None:
            cylinder_apl = auto_cylinder_apl(chain_info, substream=substream)
            logger.info(f'MC {resid}: {len(chain_info)} acyl chain(s) -> auto cylinder_apl '
                        f'{cylinder_apl:.0f} A^2 (inflation {cylinder_inflation:.2f})')
        phase_effective = phase
        target = phase_order_target(phase)
        try:
            mc_result = _sample_and_write_mc_conformers(
                resid, mc_psf, mc_pdb, heads, tails, par, DB,
                nsamples=nsamples, digits=digits, cylinder_apl=cylinder_apl,
                cylinder_inflation=cylinder_inflation, n_equil=mc_n_equil,
                n_decorr=mc_n_decorr, seed=mc_seed,
                max_angle=mc_max_angle, radius_scale=mc_radius_scale,
                target_order=target)
            # the tuner resolves a trans-bias strength (0 for Ld) to hit the phase's order target
            torsion_bias = mc_result['torsion_bias']
            chain_order = mc_result['chain_order']
            # The sampler reseeds when an ordered ensemble comes back folded, so the seed it
            # actually used is not always the one requested.  Record what was used, not what was
            # asked for: the provenance block exists to make an entry reproducible, and the
            # requested seed would not reproduce it.
            mc_seed = mc_result.get('mc_seed', mc_seed)
            # Whether the lipid actually ordered is MEASURED, not assumed from structure: a
            # cis-unsaturated chain clamps near the fluid floor (its Lo ensemble == its Ld one), while
            # a fully-saturated lipid -- INCLUDING a sphingomyelin, whose sphingosine trans double bond
            # does not kink -- reaches the target.  A tuned order that fell well short of the Lo target
            # is really Ld (record it, so downstream can skip shipping a redundant __Lo entry).
            if target is not None and chain_order is not None and chain_order < target - _LO_REACHED_MARGIN:
                phase_effective = 'Ld'
                logger.info(f'MC {resid}: phase {phase} requested but the tuned order '
                            f'{chain_order:.3f} clamped below target {target:.3f}; effectively Ld '
                            f'(the chains cannot be ordered by the trans bias)')
        except Exception as exc:
            logger.warning(f'MC conformer generation for {resid} failed: {exc}')
            return -1
    else:
        dcd = None
        # prefer 00-04-00_md-NVT.dcd, but if it doesn't exist, use 00-03-00_md-NVT.dcd, but
        # only for sterols
        possible_dcds = glob.glob('*.dcd')
        possible_dcds.sort(key=os.path.getmtime, reverse=True)
        for d in possible_dcds:
            if os.path.exists(d):
                dcd = d
                break
        if dcd is None:
            return -1
        if dcd == possible_dcds[-1] and substream != 'cholesterol':
            # we don't do any steered md for sterols, so the final
            # dcd file is 00-03-00_md-NVT.dcd; otherwise, if there is no
            # 00-04-00_md-NVT.dcd, we bail
            return -1
        W = C.tasks[0].scripters['vmd']
        W.newscript('sample')
        W.addline(f'mol new {resid}-init.psf')
        W.addline(f'mol addfile {dcd} waitfor all')
        W.addline(f'set a [atomselect top all]')
        W.addline(f'set ref [atomselect top all]')
        W.addline(f'$ref frame 0')
        W.addline(f'$ref move [vecscale -1 [measure center $ref]]')
        W.addline(r'for { set f 0 } { $f < [molinfo top get numframes] } { incr f } {')
        W.addline( '    $a frame $f')
        W.addline( '    $a move [measure fit $a $ref]')
        W.addline(f'    $a writepdb {resid}-[format %0{digits}d $f].pdb')
        W.addline(r'}')
        W.writescript()
        W.runscript()

    # and now we write the ancillary info file in YAML format
    psf = PSFContents(f'{resid}-init.psf')
    q = psf.get_charge()
    if np.abs(q) < 1.e-3:
        qstr = 0.0
    else:
        qstr = float(f'{q:.3f}')
    psfatoms = psf.atoms
    info = {
        'defined-in': charmm_topfile,
        'parameters': list(set(par)),
        'reference-atoms': {
            'heads': [dict(serial=p.serial, name=p.atomname) for p in psfatoms.data if p.atomname in heads],
            'tails': [dict(serial=p.serial, name=p.atomname) for p in psfatoms.data if p.atomname in tails],
        },
        'charge': qstr,
        'sampler': sampler,   # effective sampler ('md'|'mc'|'single'); sterols are forced to 'single'
        'conformers': []
        }

    q = '?' * digits
    # sorted: a conformer's position in info['conformers'] is its conf ID (see
    # pdbrepository._order_conformers); glob order is the filesystem's, not the file numbers'
    pdbs = sorted(os.path.basename(x) for x in glob.glob(f'{resid}-{q}.pdb'))
    logger.debug(f'found {len(pdbs)} pdbs: {pdbs}')
    for pdb in pdbs:
        entry = {}
        p = PDBParser(filepath=pdb).parse()
        pdbatoms = p.parsed['ATOM']
        entry['pdb'] = pdb
        head_z = np.array([x.z for x in pdbatoms if x.name in heads])
        tail_z = np.array([x.z for x in pdbatoms if x.name in tails])
        logger.debug(f'head_z: {head_z}, tail_z: {tail_z}')
        length = np.array([np.abs(x-y) for x,y in product(head_z, tail_z)]).min()
        entry['head-tail-length'] = float(f'{length:.3f}')
        max_internal_length = 0.0
        for i,j in product(pdbatoms,pdbatoms):
            internal_length = np.sqrt((i.z-j.z)**2+(i.y-j.y)**2+(i.x-j.x)**2)
            if internal_length > max_internal_length:
                max_internal_length = internal_length
        entry['max-internal-length'] = float(f'{max_internal_length:.3f}')
        info['conformers'].append(entry)

    # provenance: how this conformer set was generated, with *resolved* values (e.g. the auto-sized
    # cylinder_apl), so a later run can reproduce or audit it.  Written here so both the CLI
    # (make-pdb-collection) and the on-the-fly autocache paths record it identically.
    if sampler == 'mc':
        info['generation'] = {'sampler': 'mc', 'phase': phase,
                              'phase_effective': phase_effective, 'n_chains': len(chain_info),
                              'cylinder_apl': float(cylinder_apl),
                              'cylinder_inflation': float(cylinder_inflation),
                              'torsion_bias': float(torsion_bias), 'chain_order': chain_order,
                              'mc_n_equil': int(mc_n_equil), 'mc_n_decorr': int(mc_n_decorr),
                              'mc_seed': int(mc_seed), 'mc_max_angle': float(mc_max_angle),
                              'mc_radius_scale': float(mc_radius_scale),
                              # Recorded so a collection can say which sampler made it: 0.0 is
                              # the pre-2026-10-02 sampler, whose cylinder left the membrane
                              # normal open and whose conformers fold (90% of PE/PS did).
                              'axial_bias': float(_AXIAL_BIAS)}
    elif sampler == 'single':
        info['generation'] = {'sampler': 'single'}
    else:
        info['generation'] = {'sampler': 'md', 'sample_steps': int(sample_steps),
                              'sample_temperature': float(sample_temperature)}

    info['synonym'] = synonym
    with open('info.yaml','w') as f:
        f.write(yaml.dump(info))
    return 0

def do_cleanup(resname, dirname):
    """ 
    Remove all files in the directory except for the ``init.tcl``, ``info.yaml``, and ``*.psf`` files.
    """
    cwd = os.getcwd()
    os.chdir(dirname)
    files = os.listdir('.')
    files.remove('init.tcl')
    files.remove('info.yaml')
    files.remove(f'{resname}-init.psf')
    for f in glob.glob(f'{resname}-*.pdb'):
        files.remove(f)
    for f in files:
        os.remove(f)
    os.chdir(cwd)

COMPLETION_MARKER = '.pestifer-complete'
"""Written last inside a committed cache entry.  Its presence is what makes the entry a hit;
existence of the directory alone is not enough (see :func:`_cache_entry_is_complete`)."""


def _cache_entry_is_complete(entry_dir: str) -> bool:
    """True when *entry_dir* is a cache entry whose commit finished.

    An entry without the marker is either partial (an interrupted cross-filesystem move) or was
    written by a pestifer predating the marker.  In the second case the directory is intact, so
    fall back to a substantive check -- a PSF and at least one conformer PDB -- rather than
    forcing every existing cache to regenerate.
    """
    if not os.path.isdir(entry_dir):
        return False
    if os.path.exists(os.path.join(entry_dir, COMPLETION_MARKER)):
        return True
    names = os.listdir(entry_dir)
    return any(n.endswith('.psf') for n in names) and any(n.endswith('.pdb') for n in names)


def _mark_cache_entry_complete(entry_dir: str) -> None:
    """Write the completion marker, last, into a committed cache entry."""
    try:
        with open(os.path.join(entry_dir, COMPLETION_MARKER), 'w') as fh:
            fh.write('pestifer conformer cache entry committed\n')
    except OSError as exc:
        logger.warning(f'could not mark {entry_dir} complete: {exc}')


def do_resi(resi: str, DB: CHARMMFFContent, RM: ResourceManager = None,
            outdir: str = 'data', faildir: str = 'fails', force: bool = False,
            lenfac: float = 1.2, cleanup: bool = True, minimize_steps: int = 500,
            sample_steps: int = 5000, nsamples: int = 10,
            sample_temperature: float = 300, refic_idx: int = 0,
            force_constant: float = 1.0, borrow_ic_from: str = None,
            sampler: str = 'md', cylinder_apl: float = None, cylinder_inflation: float = 1.9,
            mc_n_equil: int = 20000, mc_n_decorr: int = 3000, mc_seed: int = 0,
            mc_max_angle: float = np.pi / 6, mc_radius_scale: float = 0.8,
            phase: str = None):
    """
    Manager function for :func:`do_psfgen`.  Makes sure it operates in the correct subdirectories and handles success/failure cases.

    Parameters
    ----------
    resi : str
        The residue ID for which to generate the PDB file.
    DB : :class:`~pestifer.charmmff.charmmffcontent.CHARMMFFContent`
        The database containing CHARMM residue information.
    lenfac : float, optional
        The lengthening factor to apply to the residue (default is 1.2).
    minimize_steps : int, optional
        The number of minimization steps to perform (default is 500).
    sample_steps : int, optional
        The total number of sampling steps to perform (default is 5000).
    nsamples : int, optional
        The number of samples to generate (default is 10).
    sample_temperature : float, optional
        The temperature to use for sampling (default is 300 K).
    refic_idx : int, optional
        The index of the reference IC to use (default is 0).
    force_constant : float, optional
        The force constant to use for sampling (default is 1.0).
    borrow_ic_from : str, optional
        The residue ID from which to borrow internal coordinates (default is None).

    """
    cwd = os.getcwd()
    successdir = os.path.join(outdir, resi)
    failuredir = os.path.join(faildir, resi)
    # Existence alone is not completeness.  `shutil.move` below is atomic only when tmp/ and
    # outdir are on ONE filesystem; across filesystems it degrades to copy-then-delete, and an
    # interrupted copy (a killed sweep, a walltime kill) leaves a partial directory that this
    # guard would read as a hit and silently supply as a conformer set.  The marker is written
    # last, inside the committed directory, so its presence means the move finished.
    if (not _cache_entry_is_complete(successdir)) or force:
        if os.path.exists(successdir):
            shutil.rmtree(successdir)
        if os.path.exists('tmp'): shutil.rmtree('tmp')
        os.mkdir('tmp')
        os.chdir('tmp')
        result = do_psfgen(resi, DB, RM=RM, lenfac=lenfac, minimize_steps=minimize_steps,
                            sample_steps=sample_steps, nsamples=nsamples,
                            sample_temperature=sample_temperature,
                            refic_idx=refic_idx, force_constant=force_constant,
                            borrow_ic_from=borrow_ic_from, sampler=sampler,
                            cylinder_apl=cylinder_apl, cylinder_inflation=cylinder_inflation,
                            mc_n_equil=mc_n_equil, mc_n_decorr=mc_n_decorr, mc_seed=mc_seed,
                            mc_max_angle=mc_max_angle, mc_radius_scale=mc_radius_scale,
                            phase=phase)
        os.chdir(cwd)
        if result == 0:
            if cleanup: 
                do_cleanup(resi, 'tmp')
            dest = os.path.join(outdir, resi)
            shutil.move('tmp', dest)
            _mark_cache_entry_complete(dest)
        elif result == -2:
            my_logger(f'RESI {resi} is not found', logger.warning, just='^', frame='*', fill='*')
        else:
            if os.path.exists(failuredir):
                shutil.rmtree(failuredir)
            shutil.move('tmp', failuredir)
    else:
        logger.info(f'RESI {resi} built previously; use \'--force\' to recalculate')

def make_pdb_collection(args):
    """
    Make a PDBCollection from the CHARMMFFContent.
    This function will create a PDBCollection from the CHARMMFFContent, either
    for a specific RESI or for all RESIs in a specified stream.
    If a specific RESI is provided, it will create a collection member for that RESI
    and save it in the specified output directory.
    If a stream ID is provided, it will create a collection for all RESIs in that stream.
    If no stream ID is provided, it will create a collection for all RESIs in the CHARMMFFContent.
    The output directory will be created if it does not exist, and if the ``--fail-dir`` argument is provided,
    it will create a directory for failed RESIs in that directory.
    If the ``--force`` argument is set, it will force the recalculation of the RESI, even if it has been built previously.
    If the ``--cleanup`` argument is set, it will remove all files in the RESI directory except for the init.tcl, info.yaml, and psf files.
    The ``--lenfac``, ``--minimize-steps``, ``--sample-steps``, ``--nsamples``, ``--sample-temperature``, ``--refic-idx``, and ``--force-constant`` arguments
    will be passed to the :func:`do_resi` function to control the sampling and equilibration of the RESI.
    """
    streamID = args.streamID # if provided, we will make a collection from RESIs in this stream
    substreamID = args.substreamID
    resname = args.resname # if provided, we will only make a collection member for this RESI
    topfile = args.topfile
    charmmff_config = {'release': args.charmmff_release} if getattr(args, 'charmmff_release', '') else {}
    RM = ResourceManager(charmmff_config=charmmff_config)
    CC = RM.charmmff_content
    CC.provision()
    
    if topfile is not None:
        if not os.path.exists(topfile):
            raise FileNotFoundError(f'Topology file {topfile} does not exist')
        CC.add_topology(topfile)

    if not resname == '' and not resname in CC:
        logger.warning(f'RESI {resname} not found in CHARMMFFContent; will not build PDB collection for it')
        exit(-1)

    outdir = args.output_dir
    if outdir is None or outdir == '':
        if streamID is not None:
            outdir = f'{streamID}'
        else:
            outdir = 'data'
    faildir = args.fail_dir
    if not os.path.exists(outdir):
        os.mkdir(outdir)
    if not os.path.exists(faildir):
        os.mkdir(faildir)
    if os.path.exists('tmp'):
        shutil.rmtree('tmp')
    
    # sampler selection (default 'md' legacy); for 'mc', cylinder_apl=None means auto-size from the
    # per-lipid acyl-chain count (an explicit --cylinder-apl overrides).  Sterols are always forced to
    # 'single' inside do_psfgen regardless of this choice.
    sampler_kwargs = dict(
        sampler=getattr(args, 'sampler', 'md'),
        cylinder_apl=getattr(args, 'cylinder_apl', None),
        cylinder_inflation=getattr(args, 'cylinder_inflation', 1.9),
    )

    if resname is not None and resname != '':
        my_logger(f'RESI {resname}', logger.info, just='^', frame='*', fill='*')
        do_resi(resname, CC, RM=RM, outdir=outdir, faildir=faildir, force=args.force,
                 cleanup=args.cleanup, lenfac=args.lenfac,
                 minimize_steps=args.minimize_steps, sample_steps=args.sample_steps,
                 nsamples=args.nsamples, sample_temperature=args.sample_temperature,
                 refic_idx=args.refic_idx, force_constant=args.force_constant,
                 borrow_ic_from=args.take_ic_from, **sampler_kwargs)
    else:
        active_resnames = CC.get_resnames_of_streamID(streamID, substreamID=substreamID)
        logger.debug(f'stream {streamID} substream {substreamID} active_resnames: {active_resnames}')
        nresi = len(active_resnames)
        for i, r in enumerate(active_resnames):
            my_logger(f'RESI {r} ({i+1}/{nresi})', logger.info, just='^', frame='*', fill='*')
            do_resi(r, CC, RM=RM, outdir=outdir, faildir=faildir, force=args.force,
                    cleanup=args.cleanup, lenfac=args.lenfac,
                    minimize_steps=args.minimize_steps, sample_steps=args.sample_steps,
                    nsamples=args.nsamples, sample_temperature=args.sample_temperature,
                    refic_idx=args.refic_idx, force_constant=args.force_constant,
                    **sampler_kwargs)

    # if the faildir is empty, remove it
    if len(os.listdir(faildir)) == 0:
        os.rmdir(faildir)
    else:
        logger.warning(f'Failures in {faildir}; see the files there for details')

