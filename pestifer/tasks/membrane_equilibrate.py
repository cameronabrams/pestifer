# Author: Cameron F. Abrams, <cfa22@drexel.edu>
"""
Definition of :class:`MembraneEquilibrateTask` -- a self-terminating NPgT equilibration for membrane
systems, the anisotropic sibling of :class:`~pestifer.tasks.density_equilibrate.DensityEquilibrateTask`.

It runs NPgT (``useFlexibleCell``, tensionless) in the same stability-bounded chunks and stops when
**both** the box density **and** the membrane lateral area (``A = a_x·b_y``) have converged.  Density +
area fully pin the anisotropic cell (``V = A·c_z``), so the box thickness follows.  The chunk loop,
crash-and-retry, and sizing are inherited from
:class:`~pestifer.tasks.equilibrate_base.ChunkedEquilibrateTask`; this class supplies the membrane
hooks and tracks the observables with :class:`JointConvergence`.  See
``docs/design/membrane-equilibrate.md``.

**Two-stage protocol (default, `two_stage: true`).**  A freshly gridded bilayer is built at the correct
lateral area (~SAPL) but is under-dense in *z* (the leaflet z-reservation over-sizes the box height).
A single tensionless piston asked to fix that density *and* find the equilibrium area at once takes the
excess volume out of the lateral dimensions too, co-compacting the area down to a metastable gel-like
APL.  So we decouple the two: **stage 1** settles the density at *constant lateral area*
(``useConstantArea``) -- excess volume leaves from z only, the area stays at build; **stage 2** then
relaxes the area under tensionless NPgT (``useConstantRatio``) from the already-correct density, a small
move that no longer collapses.  Stage 1 gates on density alone (area is pinned); stage 2 gates on both.
Set ``two_stage: false`` for the legacy single-stage behavior (e.g. a post-embed stage already near
density equilibrium).

Area tolerances currently reuse the density convergence specs (area is a soft mode that may want its own
values once its autocorrelation is measured -- see the design doc); optional `area_*` specs override
per-observable.  Area-per-lipid (APL) is reported when `lipids_per_leaflet` is supplied.
"""
import logging
import os

from .equilibrate_base import ChunkedEquilibrateTask, _fmt
from ..core.artifacts import DataFileArtifact, PNGImageFileArtifact
from ..util.provenance import stamp_figure
from ..util.density_convergence import (
    ConvergenceParams,
    DensityConvergenceMonitor,
    JointConvergence,
    membrane_leaflet_geometry,
    membrane_pp_thickness,
    total_atoms,
    total_mass_amu,
    volume_to_density,
    xst_cell_areas,
    xst_cell_volumes,
)

logger = logging.getLogger(__name__)


class MembraneEquilibrateTask(ChunkedEquilibrateTask):
    """Convergence-driven NPgT membrane equilibration on box density + lateral area."""

    _yaml_header = 'membrane_equilibrate'
    _ensemble = 'NPgT'
    _provision_message = 'ensemble: NPgT (density+area convergence)'

    @classmethod
    def pipeline_contract(cls, specs):
        from .pipeline_contract import TaskContract, STATE, MD_OUTPUT
        return TaskContract(requires=(STATE,), provides=(STATE, MD_OUTPUT))

    def _params_for(self, prefix, min_steps):
        """Build ConvergenceParams from the shared convergence specs, letting ``<prefix>_<key>`` specs
        (e.g. ``area_drift_tol``) override per-observable.  Area defaults to the density values."""
        specs = self.specs

        def g(key, cast):
            v = specs.get(f'{prefix}_{key}')
            return cast(v) if v is not None else cast(specs[key])
        return ConvergenceParams(
            drift_tol=g('drift_tol', float),
            precision_p=g('precision_p', float),
            drift_conf=g('drift_conf', float),
            burn_in=g('burn_in', int),
            window_frac=g('window_frac', float),
            min_steps=min_steps,
            n_consecutive=int(specs['n_consecutive']),
            autocorr_reliability=g('autocorr_reliability', float),
        )

    # --- barostat mode per stage -------------------------------------------------------------------
    def _set_barostat_mode(self, phase):
        """Point ``other_parameters`` at the barostat mode for a stage, overriding the ``membrane``
        NAMD block (``useFlexibleCell`` stays on; we only flip the lateral constraint):

        * **phase 1 -- constant area** (``useConstantArea yes``, ``useConstantRatio no``): x,y are
          frozen and only z relaxes, so the under-dense box removes its excess volume *from z alone*
          and the lateral area (already correct at build, ~SAPL) is not dragged down while density settles.
        * **phase 2 -- tensionless** (``useConstantArea no``, ``useConstantRatio yes``): the current
          NPgT area relaxation; density is already at target, so only the small lateral move remains.

        A user-supplied ``other_parameters`` is preserved and merged under these keys (lowercase, to
        override the ``membrane`` block's ``useconstantratio``)."""
        mode = ({'useconstantarea': 'yes', 'useconstantratio': 'no'} if phase == 1
                else {'useconstantarea': 'no',
                      'useconstantratio': 'yes' if getattr(self, '_constant_ratio', True) else 'no'})
        self.specs['other_parameters'] = {**self._user_other, **mode}

    # --- ChunkedEquilibrateTask hooks --------------------------------------------------------------
    def _setup(self, state, min_steps):
        specs = self.specs
        self._mass_amu = total_mass_amu(state.psf.path)
        n_atoms = total_atoms(state.psf.path)
        # Measure per-leaflet lipid counts + protein cross-sections from the embedded frame so APL is
        # reported protein-corrected and per-leaflet (see membrane_leaflet_geometry).  A supplied
        # `lipids_per_leaflet` spec, if any, is only a fallback for when the geometry can't be measured.
        self._geom = None
        coor = getattr(state, 'pdb', None) or getattr(state, 'coor', None)
        try:
            if coor is None:
                raise ValueError('no coordinate file in state')
            self._geom = membrane_leaflet_geometry(state.psf.path, coor.path)
            logger.info(f'{self.taskname}: leaflet geometry -- lipids/leaflet '
                        f'{self._geom.n_lower}(lower)/{self._geom.n_upper}(upper); protein footprint '
                        f'{self._geom.a_prot_lower:.0f}/{self._geom.a_prot_upper:.0f} A^2 '
                        f'(APL reported protein-corrected, per leaflet)')
        except Exception as e:
            logger.warning(f'{self.taskname}: could not measure leaflet geometry ({e}); '
                           f'APL will use the lipids_per_leaflet spec if given')
        self._lipids_per_leaflet = int(specs.get('lipids_per_leaflet') or 0)
        # the monitors count absolute steps; the floors are relative to this run's start
        self._mon_d = DensityConvergenceMonitor(self._params_for('density', self._start_step + min_steps))
        # Area is a soft, slow mode; a larger floor (area_min_steps) prevents premature convergence on
        # a momentary flat spot during the initial area relaxation (see the area_* schema defaults).
        self._min_steps = min_steps
        self._area_min = max(min_steps, int(specs.get('area_min_steps') or 0) or min_steps)
        self._mon_a = DensityConvergenceMonitor(self._params_for('area', self._start_step + self._area_min))
        # P-P thickness: MEASURED and reported, deliberately NOT gated (2026-10-02).
        #
        # The gate watches density and area only, and area is the wrong observable to certify a
        # bilayer on by itself: on release it OVERSHOOTS (ex17 patchB 50.00 -> 54.53 -> 47.71), so
        # at the turn its drift passes through zero while the structure is still ordering, and a
        # statistically correct drift test on area still certifies there.  Thickness does not turn
        # (2 direction reversals against area's 5) and tracks chain order almost exactly
        # (corr 0.955 on patchB), so it is the signal that would have caught it.
        #
        # It is measured first and gated later on purpose: switching it on sets the runtime of
        # every membrane build, including ex16's quilt, whose gate is already correct -- and the
        # tolerance would have to be guessed from two systems.  This run writes the traces that
        # tolerance can be chosen from.  `self._mon_pp` is a full monitor so that flipping it to
        # gating is adding it to JointConvergence, not writing new statistics.
        self._psf_path = str(state.psf.path)
        self._mon_pp = DensityConvergenceMonitor(self._params_for('area', self._area_min))
        self._all_pp = []          # (step, thickness) for the report and plot
        self._last_pp = None
        self._n_consecutive = int(specs['n_consecutive'])
        self._all_t, self._all_d, self._all_a = [], [], []   # series for the two-panel plot
        self._phase2_start_step = None                       # set at the stage-1 -> stage-2 handoff
        # Opt-in *plateau* gate (area_plateau_tol > 0): in addition to the local windowed-slope area
        # gate, refuse to converge until the area has genuinely flattened -- the cumulative
        # quarter-over-quarter drift of the (stage-2) area series must fall below this tolerance. This is
        # the exact metric make_membrane_system._area_convergence uses for its calibration-reliability
        # check, so a slowly-creeping cholesterol leaflet no longer stops on a small *local* slope while
        # a systematic descent continues (which the local gate calls converged but the reliability check
        # rejects). Used for calibration patches, which size the whole grid; unset elsewhere.
        self._area_plateau_tol = float(specs.get('area_plateau_tol') or 0.0)
        self._last_plateau_drift = None
        # Opt-in *rate* gate (area_rate_tol > 0, percent of area per 100k steps): hold convergence
        # until the late-half area slope is bounded below this at 95% confidence.  Unlike the
        # quarter-drift above, a rate does not shrink when the run is stopped early -- see
        # area_rate().  Example 17's raft patch passed the quarter-drift test at 55k-65k tensionless
        # steps while still shrinking 2-2.6%/100k, certifying APLs of 46.7-47.6 against a plateau of
        # 43.3, and the upper-leaflet count then varied 292-319 across replicas (2026-11-06).
        self._area_rate_tol = float(specs.get('area_rate_tol') or 0.0)
        self._last_rate_bound = None

        # Two-stage protocol (default on): stage 1 settles density at *constant lateral area* so the
        # under-dense box loses its excess volume from z only; stage 2 then relaxes the lateral area at
        # constant (already-correct) density under tensionless NPgT.  A single tensionless piston asked
        # to do both at once co-compacts the area down with the shrinking box (metastable gel-like APL);
        # decoupling the two removes that failure mode.  See docs/design/membrane-equilibrate.md.
        self._user_other = dict(specs.get('other_parameters', {}))
        self._two_stage = bool(specs.get('two_stage', True))
        # `constant_ratio` (default True) locks Lx:Ly during the tensionless area stage -- correct for
        # an embedded membrane whose aspect must stay stable.  A *calibration patch* has no protein and
        # no preferred aspect, so on a non-square (e.g. orthohexagonal) box locking a skewed ratio makes
        # the tensionless relaxation over-condense along the short axis instead of settling.  Set
        # `constant_ratio: false` there to let the fully flexible cell relax x and y independently.
        self._constant_ratio = bool(specs.get('constant_ratio', True))
        self._phase = 1 if self._two_stage else 2
        self._set_barostat_mode(self._phase)
        if self._two_stage:
            # stage-1 gates on DENSITY alone (area is pinned, so it is not a meaningful observable yet)
            self._conv = JointConvergence({'density': self._mon_d}, n_consecutive=self._n_consecutive)
            logger.info(f'{self.taskname}: {n_atoms} atoms; two-stage NPgT -- stage 1 settles density '
                        f'at constant lateral area (gate < {self._mon_d.precision_gate():.2e}), then '
                        f'stage 2 relaxes area tensionless (gate < {self._mon_a.precision_gate():.2e}); '
                        f'autocorrelation-corrected')
        else:
            self._conv = JointConvergence({'density': self._mon_d, 'area': self._mon_a},
                                          n_consecutive=self._n_consecutive)
            logger.info(f'{self.taskname}: {n_atoms} atoms; single-stage NPgT density+area convergence '
                        f'(density gate < {self._mon_d.precision_gate():.2e}, area gate < '
                        f'{self._mon_a.precision_gate():.2e}; autocorrelation-corrected)')

    def _ingest_chunk(self, xst, total_steps, this_chunk, n_chunk):
        ts, vols = xst_cell_volumes(xst)
        _, areas = xst_cell_areas(xst)
        last_area = None
        if ts.size == 0:
            logger.warning(f'{self.taskname}: chunk {n_chunk} .xst had no frames; '
                           f'continuing (raise xstfreq resolution if this persists)')
        else:
            dens = volume_to_density(vols, self._mass_amu)
            last_area = float(areas.mean())
            self._conv.add_samples('density', ts, dens)
            if self._phase == 2:                     # area is only a live observable once it can move
                self._conv.add_samples('area', ts, areas)
            self._all_t.extend(ts.tolist())
            self._all_d.extend(dens.tolist())
            self._all_a.extend(areas.tolist())
        self._measure_thickness(total_steps)
        jr = self._conv.check()
        self._rows.append((n_chunk, total_steps, this_chunk, jr, self._phase))
        rd, ra = jr.reports.get('density'), jr.reports.get('area')
        # in stage 1 the area monitor is absent; report the measured (pinned) area/APL for legibility,
        # with drift shown as n/a since the area is not yet relaxing
        area = ra.mean_density if ra else last_area
        apl = self._apl_mean(area)
        # display the *signed* drift (negative = shrinking, positive = growing) so the direction of
        # the trend is legible; the convergence gate still keys off the magnitude (rd/ra.drift).
        stage = f'[stage {self._phase}] ' if self._two_stage else ''
        logger.info(f'{self.taskname}: {stage}chunk {n_chunk} @ step {total_steps} -- '
                    f'rho={_fmt(rd.mean_density if rd else None)} g/cc '
                    f'(drift {_fmt(rd.signed_drift if rd else None)}), '
                    f'area={_fmt(area)} A^2 (drift {_fmt(ra.signed_drift if ra else None)}'
                    f'{"" if apl is None else f", APL~{_fmt(apl)}"})'
                    f'{self._thickness_note()} -- {jr.reason}')

        # stage 1 -> stage 2 handoff: density has settled at constant area; hand off to tensionless
        # area relaxation.  Reset both monitors so stage-2 convergence is judged on stage-2 samples only,
        # and require area_min more steps of *actual* relaxation before the area may certify.
        if self._phase == 1 and jr.converged:
            self._phase = 2
            self._phase2_start_step = total_steps
            self._set_barostat_mode(2)
            self._mon_d.reset()
            self._mon_a.reset()
            self._mon_d.params.min_steps = total_steps + self._min_steps
            self._mon_a.params.min_steps = total_steps + self._area_min
            self._conv = JointConvergence({'density': self._mon_d, 'area': self._mon_a},
                                          n_consecutive=self._n_consecutive)
            logger.info(f'{self.taskname}: stage 1 complete at step {total_steps} (density settled at '
                        f'constant area, APL~{_fmt(apl)}); switching to tensionless area relaxation')
            return jr.blowup, False

        # plateau gate: even when the local gates certify, hold convergence until the area has actually
        # flattened by the cumulative quarter-drift metric (see _area_plateau_drift / _setup).
        converged = jr.converged
        if converged and self._phase == 2 and self._area_plateau_tol > 0.0:
            pd = self._area_plateau_drift()
            self._last_plateau_drift = pd
            if pd is None or abs(pd) >= self._area_plateau_tol:
                converged = False
                logger.info(f'{self.taskname}: local gates pass but area not yet plateaued '
                            f'(cumulative quarter-drift {_fmt(pd)} >= {self._area_plateau_tol:.4f}); '
                            f'continuing')
        if converged and self._phase == 2 and self._area_rate_tol > 0.0:
            rb = self._area_rate_bound()
            self._last_rate_bound = rb
            if rb is None or abs(rb[0]) + rb[2] * rb[1] >= self._area_rate_tol:
                converged = False
                txt = ('not yet measurable' if rb is None else
                       f'{rb[0]:+.2f} +/- {rb[1]:.2f} %/100k steps, 95% bound '
                       f'{abs(rb[0]) + rb[2] * rb[1]:.2f}')
                logger.info(f'{self.taskname}: local gates pass but the area is still moving '
                            f'({txt} >= {self._area_rate_tol:.2f}); continuing')
        return jr.blowup, converged

    def _measure_thickness(self, total_steps):
        """Measure P-P thickness from this chunk's restart coordinates and feed the (non-gating)
        monitor.

        **Never raises**, and the whole body is inside the guard for that reason -- an advisory
        observable must not be able to end a 2.5M-step equilibration.  An earlier version of this
        method set up two locals before the `try` and an `AttributeError` from one of them escaped
        into the convergence loop, which is precisely the failure the guard exists to prevent.
        """
        try:
            self._last_pp = None
            coor = f'{self.basename}.coor'
            if not os.path.exists(coor):
                raise FileNotFoundError(f'{coor} not written by this chunk')
            r = membrane_pp_thickness(self._psf_path, coor)
            self._last_pp = r
            if r.thickness is not None:
                self._all_pp.append((total_steps, r.thickness))
                self._mon_pp.add_samples([float(total_steps)], [r.thickness])
            elif not self._all_pp:
                # say it once, on the first chunk, rather than every chunk for the whole run
                logger.info(f'{self.taskname}: P-P thickness not measurable ({r.note}); '
                            f'it will not be reported for this system')
        except Exception as e:
            logger.debug(f'{self.taskname}: P-P thickness unavailable this chunk ({e})')

    def _thickness_note(self):
        """The thickness fragment of the per-chunk log line, or '' when there is nothing to say."""
        r = self._last_pp
        if r is None or r.thickness is None:
            return ''
        pr = self._mon_pp.check() if len(self._all_pp) >= 4 else None
        drift = f', drift {_fmt(pr.signed_drift)}' if pr is not None else ''
        extra = ''
        if r.n_unresolved:
            extra = f', {r.n_unresolved} lipid(s) with ambiguous phosphorus excluded'
        return f', P-P={r.thickness:.2f} A ({r.n_lower}/{r.n_upper} P{drift}{extra})'

    def _area_plateau_drift(self):
        """Cumulative area-plateau drift: the fractional change between the mean area over the final
        quarter and the preceding quarter of the *stage-2* area series (where the area actually relaxes;
        the whole series if single-stage).  This is exactly the metric
        :meth:`make_membrane_system._area_convergence` uses, so the two agree -- when this is below
        ``area_plateau_tol`` the downstream calibration-reliability check passes too.  Returns ``None``
        until there are enough samples to judge."""
        import numpy as np
        t = np.asarray(self._all_t, dtype=float)
        a = np.asarray(self._all_a, dtype=float)
        if self._phase2_start_step is not None and t.size:
            a = a[t >= self._phase2_start_step]
        tail = a[a.size // 2:]
        if tail.size < 8:
            return None
        h = tail.size // 2
        m1, m2 = float(tail[:h].mean()), float(tail[h:].mean())
        return (m2 - m1) / m1 if m1 else None

    def area_rate(self):
        """Fractional area change per 100,000 steps over the late half of the stage-2 series,
        as a percentage.  ``None`` until there are enough samples.

        **An independent measure of whether the area has stopped moving**, and the one that
        should be read when asking that question.  :meth:`_area_plateau_drift` -- the statistic
        the convergence gate uses -- is a difference of adjacent-window MEANS, so its value
        scales with the length of the window it is computed over: the same steady descent reads
        flatter the earlier you stop.  Demonstrated on a synthetic linear decline, the quarter
        drift grows from 0.012 to 0.369 over the same per-step rate as the series lengthens.

        The consequence is visible in this repository's own build reports.  Recomputed 2026-10-15
        with this exact statistic over every stage-2 series in 512 build logs under
        ``~/devtests/pestifer`` (107 series; an earlier 28-series sample is superseded).  The
        table is a literal block: written as an indented block quote, docutils reads ``|...|``
        as a substitution reference and errors out of the API page, and the docs build still
        reports "build succeeded"::

            verdict      median abs(%area / 100k steps)   max      min
            CONVERGED (n=72)          1.744             4.274    0.000
            CEILING   (n=35)          0.227             1.144    0.008

        Runs the gate declared CONVERGED are changing area roughly **eight times faster** than
        runs that merely ran out of steps -- the verdict is anti-correlated with the property it
        names, because the converged ones stopped sooner and the metric rewards that.

        **But the long runs do settle, and that is the useful half of this.**  The six gate-off
        example-17 patchA references (2.5M steps) reach 0.008-0.175 %/100k; the three 5M patchB
        references reach 0.33-0.58.  So the patch protocol is not finite-size-limited at 100
        lipids per leaflet -- it is stopped early.  An earlier note here claimed "nothing in that
        corpus is settled by a rate criterion; the quietest run is still moving at 0.76 %/100k",
        drawn from the smaller sample; it is wrong, and it pointed the remedy in the opposite
        direction from where the data points.

        It is gated (through :meth:`_area_rate_bound`, which regresses the same late half) when
        ``area_rate_tol > 0``, as it is by default for calibration patches; otherwise it is only
        reported.  A rate threshold near 0.2 %/100k is reachable, at a calibration cost of roughly
        2.5M steps per patch instead of the 50k-300k at which the plateau gate alone fires.
        """
        import numpy as np
        # NEVER RAISES.  This is an advisory observable -- reported, not gated -- and this module
        # already carries the rule for those: `_measure_thickness` is wrapped for exactly this
        # reason, after an AttributeError from a half-initialized local escaped into the
        # convergence loop.  The series are set up in `_setup`, so a task that has not run a
        # stage simply has no rate; it must not take the report (or the run) down with it.
        t = np.asarray(getattr(self, '_all_t', None) or [], dtype=float)
        a = np.asarray(getattr(self, '_all_a', None) or [], dtype=float)
        if a.size != t.size or a.size < 8:
            return None
        start = getattr(self, '_phase2_start_step', None)
        if start is not None and t.size:
            keep = t >= start
            t, a = t[keep], a[keep]
        if a.size < 8:
            return None
        h = a.size // 2
        tt, aa = t[h:], a[h:]
        if tt.size < 4 or float(np.max(tt) - np.min(tt)) <= 0 or not float(aa.mean()):
            return None
        slope = float(np.polyfit(tt, aa, 1)[0])          # area units per step
        return 100.0 * 1.0e5 * slope / float(aa.mean())  # percent of area per 100k steps

    #: the rate gate's tolerance and its last measurement; class defaults so a task built without
    #: ``_setup`` (as several tests build one) reads the gate as off rather than raising
    _area_rate_tol = 0.0
    _last_rate_bound = None
    #: blocks the late half of the stage-2 area series is cut into for the rate gate's slope and its
    #: standard error; block means, not raw xst frames, so correlated samples do not shrink the error
    _RATE_BLOCKS = 8

    def _area_rate_bound(self):
        """``(rate, se, tcrit)`` for the rate gate, or ``None`` until there are enough samples.

        ``rate`` is the late-half area slope in percent of area per 100k steps, as
        :meth:`area_rate` reports it, but regressed over ``_RATE_BLOCKS`` block means so that its
        standard error ``se`` does not pretend xst frames are independent.  ``tcrit`` is the
        two-sided 95% Student-t quantile for that regression, so the gate passes only when
        ``|rate| + tcrit * se`` is below ``area_rate_tol``: a short, noisy window cannot pass by
        chance.  Never raises.
        """
        try:
            import numpy as np
            from scipy.stats import t as student_t
            t = np.asarray(self._all_t, dtype=float)
            a = np.asarray(self._all_a, dtype=float)
            if self._phase2_start_step is not None and t.size:
                keep = t >= self._phase2_start_step
                t, a = t[keep], a[keep]
            h = a.size // 2
            tt, aa = t[h:], a[h:]
            nb = self._RATE_BLOCKS
            if tt.size < 2 * nb or not float(aa.mean()):
                return None
            groups = np.array_split(np.arange(tt.size), nb)
            bt = np.array([tt[g].mean() for g in groups])
            ba = np.array([aa[g].mean() for g in groups])
            if float(np.ptp(bt)) <= 0.0:
                return None
            coef, cov = np.polyfit(bt, ba, 1, cov=True)
            scale = 100.0 * 1.0e5 / float(aa.mean())
            return (float(coef[0] * scale), float(np.sqrt(cov[0, 0]) * scale),
                    float(student_t.ppf(0.975, nb - 2)))
        except Exception as e:
            logger.debug(f'{self.taskname}: area rate bound unavailable ({e})')
            return None

    def _converged_stop_reason(self, total_steps):
        extra = ('' if self._area_plateau_tol <= 0.0
                 else f' (area plateaued: cumulative quarter-drift {_fmt(self._last_plateau_drift)} < '
                      f'{self._area_plateau_tol:.4f})')
        rb = self._last_rate_bound
        if self._area_rate_tol > 0.0 and rb is not None:
            extra += (f' (area rate {rb[0]:+.2f} +/- {rb[1]:.2f} %/100k steps, 95% bound '
                      f'{abs(rb[0]) + rb[2] * rb[1]:.2f} < {self._area_rate_tol:.2f})')
        return (f'CONVERGED at step {total_steps}: density + lateral area both stationary for '
                f'{self._rows[-1][3].passes} consecutive checks{extra}')

    def _ceiling_stop_reason(self, total_steps, max_steps):
        """Every criterion's state at the LAST check, each with an explicit met/UNMET.

        Written so a CEILING line cannot read as all-passed.  It used to print each monitor's
        drift beside "precision met" -- precision is only one of a monitor's two tests, and the
        other, the drift tolerance, was the one failing -- and the plateau value the gate had
        stored, which is computed only on a chunk where the local gates pass, so it could be ~2M
        steps stale.  Example 17's rep-02 (2026-11-08) printed every criterion as met after
        failing the area drift tolerance on every one of its last 407 chunks.
        """
        def verdict(ok):
            return 'met' if ok else 'UNMET'

        jr = self._rows[-1][3] if self._rows else None
        bits = []
        if jr:
            monitors = {'density': getattr(self, '_mon_d', None), 'area': getattr(self, '_mon_a', None)}
            for name in ('density', 'area'):
                r = jr.reports.get(name)
                if r:
                    m = monitors[name]
                    tol = m.params.drift_tol if m is not None else None
                    hi = r.drift_hi if r.drift_hi is not None else r.drift
                    tol_txt = ('tolerance n/a' if tol is None else
                               f'tolerance {tol:.1e} {verdict(hi is not None and hi < tol)}')
                    bits.append(f'{name} drift {_fmt(r.signed_drift)} ({tol_txt}; precision '
                                f'{verdict(r.precision_met)})')
            bits.append(f'joint gate: {jr.reason}')
        if self._area_plateau_tol > 0.0:
            pd = self._area_plateau_drift() if getattr(self, '_phase', 2) == 2 else None  # fresh
            ok = pd is not None and abs(pd) < self._area_plateau_tol
            bits.append(f'area plateau quarter-drift {_fmt(pd)} (need < '
                        f'{self._area_plateau_tol:.4f}: {verdict(ok)})')
        if self._area_rate_tol > 0.0:
            rb = self._area_rate_bound()          # fresh: the gate only computes it on a local pass
            if rb is None:
                bits.append('area rate n/a (UNMET)')
            else:
                bound = abs(rb[0]) + rb[2] * rb[1]
                bits.append(f'area rate {rb[0]:+.2f} +/- {rb[1]:.2f} %/100k steps (95% bound '
                            f'{bound:.2f}, need < {self._area_rate_tol:.2f}: '
                            f'{verdict(bound < self._area_rate_tol)})')
        return (f'CEILING: reached max_steps ({max_steps}) without joint convergence; '
                f'{"; ".join(bits) or "n/a"} -- system may not have settled')

    def _blowup_stop_reason(self, total_steps):
        return 'ABORTED: box blowup (non-finite density or area)'

    def _blowup_error(self, total_steps):
        return (f'{self.taskname}: box blew up (non-finite density or area) at '
                f'step {total_steps}; see convergence report')

    def _write_outputs(self, stop_reason):
        self._write_report(stop_reason)
        self._write_plot(stop_reason)

    # --- report + plot -----------------------------------------------------------------------------
    def _apl_pair(self, area):
        """Return ``(apl_lower, apl_upper)`` in A^2/lipid -- protein-corrected and per-leaflet when the
        leaflet geometry was measured; otherwise the naive ``area/lipids_per_leaflet`` (spec) for both;
        ``(None, None)`` if neither is available."""
        if area is None:
            return None, None
        if self._geom is not None:
            return self._geom.apl_lower(area), self._geom.apl_upper(area)
        if self._lipids_per_leaflet:
            v = area / self._lipids_per_leaflet
            return v, v
        return None, None

    def _apl_mean(self, area):
        lo, up = self._apl_pair(area)
        if lo is not None and up is not None:
            return 0.5 * (lo + up)
        return lo if lo is not None else up

    def _write_report(self, stop_reason):
        """Write a per-chunk two-observable convergence report (``<basename>-membrane.dat``)."""
        fn = f'{self.basename}-membrane.dat'
        # The thickness series is optional: a report may be written for a task that never measured
        # it (an unmeasurable system, or a caller that drives the writer directly), and a missing
        # advisory observable must not stop the report that carries everything else.
        pp_at = dict(getattr(self, '_all_pp', None) or [])
        with open(fn, 'w') as f:
            f.write(f'# membrane_equilibrate convergence report -- {self.taskname}\n')
            f.write(f'# {self.build_stamp()}\n')
            if self._geom is not None:
                g = self._geom
                f.write(f'# total system mass: {self._mass_amu:.1f} amu; lipids/leaflet: '
                        f'{g.n_lower}(lower)/{g.n_upper}(upper); protein xy footprint: '
                        f'{g.a_prot_lower:.0f}/{g.a_prot_upper:.0f} A^2 (lower/upper)\n')
                f.write('# APL is protein-corrected per leaflet: (area - protein_footprint)/n_lipids\n')
            else:
                f.write(f'# total system mass: {self._mass_amu:.1f} amu; '
                        f'lipids/leaflet: {self._lipids_per_leaflet or "n/a"} (geometry unmeasured; '
                        f'APL = area/lipids_per_leaflet, NOT protein-corrected)\n')
            if self._two_stage:
                s2 = ('n/a (still in stage 1)' if self._phase2_start_step is None
                      else f'step {self._phase2_start_step}')
                f.write(f'# protocol: two-stage (stage 1 = const-area density settle, '
                        f'stage 2 = tensionless area relaxation; stage 2 began at {s2})\n')
            else:
                f.write('# protocol: single-stage tensionless NPgT (density+area jointly)\n')
            f.write(f'# stop: {stop_reason}\n')
            _rate = self.area_rate()
            if _rate is not None and self._area_rate_tol > 0.0:
                f.write(f'# lateral area rate: {_rate:+.3f} % per 100k steps over the late half of\n'
                        f'#   the tensionless stage -- GATED (area_rate_tol {self._area_rate_tol:.2f},\n'
                        f'#   on a 95% bound from block means; see the stop line above).\n')
            elif _rate is not None:
                f.write(f'# lateral area rate: {_rate:+.3f} % per 100k steps over the late half of\n'
                        f'#   the tensionless stage -- REPORTED, NOT GATED.  The convergence verdict\n'
                        f'#   above uses a difference of adjacent-window means, which scales with how\n'
                        f'#   long the stage ran, so stopping earlier makes the same descent look\n'
                        f'#   flatter.  Across 107 stage-2 series from 512 build logs (2026-10-15),\n'
                        f'#   runs declared CONVERGED were moving about EIGHT TIMES FASTER (median\n'
                        f'#   1.744 %/100k, n=72) than runs that hit their step ceiling (0.227,\n'
                        f'#   n=35) -- and the long references DO settle, reaching 0.008-0.175.\n'
                        f'#   Read this number, not the verdict, when asking whether the area had\n'
                        f'#   stopped moving.\n')
            if pp_at:
                f.write('# PP[A] is phosphate-to-phosphate bilayer thickness -- MEASURED, NOT GATED.\n'
                        '# Area overshoots on release, so its drift passes through zero at the turn\n'
                        '# while the bilayer is still ordering; thickness is the signal that sees it.\n')
            f.write('# stage  chunk  step  nsteps  rho[g/cc]  rho_drift  rho_SEM/m  area[A^2]  '
                    'APL_lo[A^2]  APL_up[A^2]  area_drift  area_SEM/m  PP[A]  passes  reason\n')
            for n, step, nsteps, jr, ph in self._rows:
                rd, ra = jr.reports.get('density'), jr.reports.get('area')
                area = ra.mean_density if ra else None
                apl_lo, apl_up = self._apl_pair(area)
                f.write(f'{ph:6d}  {n:6d}  {step:8d}  {nsteps:6d}  '
                        f'{_fmt(rd.mean_density if rd else None):>9}  '
                        f'{_fmt(rd.signed_drift if rd else None):>9}  {_fmt(rd.sem_over_mean if rd else None):>9}  '
                        f'{_fmt(area):>9}  {_fmt(apl_lo):>11}  {_fmt(apl_up):>11}  '
                        f'{_fmt(ra.signed_drift if ra else None):>10}  '
                        f'{_fmt(ra.sem_over_mean if ra else None):>10}  '
                        f'{_fmt(pp_at.get(step)):>7}  '
                        f'{jr.passes:6d}  {jr.reason}\n')
        self.register(f'{self.basename}-membrane', key='membrane_report', artifact_type=DataFileArtifact)
        logger.info(f'{self.taskname}: convergence report -> {fn}')

    def _write_plot(self, stop_reason=''):
        """Write a two-panel density-and-area-vs-time PNG (``<basename>-membrane.png``)."""
        if not self._all_t:
            return
        try:
            import matplotlib
            matplotlib.use('Agg')
            import matplotlib.pyplot as plt
        except Exception as e:  # pragma: no cover - plotting is best-effort
            logger.warning(f'{self.taskname}: could not import matplotlib for membrane plot ({e})')
            return
        import numpy as np
        t = np.asarray(self._all_t, dtype=float)
        d = np.asarray(self._all_d, dtype=float)
        a = np.asarray(self._all_a, dtype=float)
        t0, t1 = float(t.min()), float(t.max())
        burn = float(self.specs.get('burn_in', 0))
        window_frac = float(self.specs.get('window_frac', 0.5))
        conv_step = self._rows[-1][1] if (stop_reason.startswith('CONVERGED') and self._rows) else None

        fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
        panels = [(axes[0], d, 'density (g/cc)', '#3366aa'),
                  (axes[1], a, 'lateral area (A^2)', '#227744')]
        for ax, y, ylabel, color in panels:
            ax.plot(t, y, lw=0.8, color=color)
            if burn > 0 and t0 + burn < t1:
                ax.axvspan(t0, t0 + burn, color='0.85')
            post = t[t > t0 + burn]
            if 0.0 < window_frac < 1.0 and post.size:
                ws = float(post[int(post.size * (1.0 - window_frac))])
                ax.axvspan(ws, t1, color='#ddeecc', alpha=0.6)
            if conv_step is not None:
                ax.axvline(conv_step, ls='-', color='#118811', lw=1.2)
            # mark the stage 1 -> stage 2 (const-area -> tensionless) handoff
            if self._phase2_start_step is not None:
                ax.axvline(self._phase2_start_step, ls='--', color='#aa6633', lw=1.0)
            ax.set_ylabel(ylabel)
            ax.set_xlim(t0, t1)
        # Two lines at a smaller size: a task name like
        # '01-10-060_make_membrane_system-membrane_equilibrate-patchA' plus the description runs
        # wider than the figure on one line and gets clipped at both ends.
        axes[0].set_title(f'{self.taskname}\ndensity + lateral area vs. time'
                          + (f' — converged @ {conv_step:.0f}' if conv_step is not None else ''),
                          fontsize=9)
        # Secondary APL axis: mean protein-corrected APL is affine in area, so a linear twin axis with
        # limits mapped through _apl_mean is exact.  (Falls back to naive area/lipids if geometry is
        # unmeasured but a spec count was given.)
        lo0, lo1 = axes[1].get_ylim()
        apl0, apl1 = self._apl_mean(lo0), self._apl_mean(lo1)
        if apl0 is not None and apl1 is not None:
            ax2 = axes[1].twinx()
            ax2.set_ylim(apl0, apl1)
            ax2.set_ylabel('mean APL (A^2/lipid, protein-corr.)'
                           if self._geom is not None else 'APL (A^2/lipid)')
        axes[1].set_xlabel('timestep')
        fig.tight_layout()
        # keep convergence plots out of the run-dir root, in the mdplots/ subdir the mdplot task
        # already uses (kept, not swept into the artifacts tarball, so they stay easy to eyeball)
        output_dir = self.specs.get('output_dir', 'mdplots')
        os.makedirs(output_dir, exist_ok=True)
        fn = os.path.join(output_dir, f'{self.basename}-membrane.png')
        stamp_figure(fig, self.build_stamp())
        fig.savefig(fn, dpi=120)
        plt.close(fig)
        self.register(fn, key='membrane_plot', artifact_type=PNGImageFileArtifact, keep=True)
        logger.info(f'{self.taskname}: membrane plot -> {fn}')
