# ecc-auto-step (the “e-auto-adjusted step”) — implementation notes

> **性质**: implementation reference — mechanism, design rationale, measured
> behavior and retained limitations of the pericenter step subdivision in the
> current AR code. No open items. It replaces the plan
> `docs/ecc-auto-step-plan.md` (2026-11-05 → 2026-12-15; first spelled
> `peri-guard-subdivision-plan.md`), which was closed and deleted 2026-12-15.
> **最后更新**: 2026-12-17

## 1. What it is

A runtime option of the standalone AR and Hermite drivers (`sample/AR/ar.cxx`,
`sample/Hermite/hermite.cxx` since 2026-12-17), **BTLogH builds only**. When
a leaf binary with eccentricity above a threshold $e_{\rm thr}$ is within
$\Delta E$ (eccentric anomaly) of its periapsis, the integration step is
executed as $n_{\rm sub}$ identical substeps of $\Delta s/n_{\rm sub}$ instead
of one. The global step size and its estimator are untouched. The BTLogH paper
calls it the *e-auto-adjusted step*.

| CLI | manager field | meaning | default |
|---|---|---|---|
| `--ecc-auto-step` | `ecc_auto_step` | $n_{\rm sub}$, the subdivision factor; 0 or 1 = off | off |
| `--ecc-auto-step-e` | `ecc_auto_step_e` | $e_{\rm thr}$ | 0.99 |
| `--ecc-auto-step-de` | `ecc_auto_step_de` | $\Delta E$, half-width of the refined interval (rad) | 0.3 |

Former code name: `peri-guard` (`--peri-guard`, `--peri-guard-e`,
`--peri-guard-de`). Those names were removed on 2026-12-15 and no longer
parse; logs and notes written before that date keep them.

## 2. Why it exists

In the standalone deep tree, the BTLogH energy bursts of the Kozai–Lidov
binary–binary quadruple are injected at the pericenter-crossing steps of the
light binary:

- With the other binary frozen, the same steps integrate the light binary to
  machine precision at any eccentricity (two-body exactness of LogH). The
  error needs the **time-varying** tidal field of the heavy binary (measured:
  error ∝ (rate of the tide)$^{2.1-2.5}$).
- The steps are uniform in eccentric anomaly, so the near-parabolic passage
  ($r<10q$) is covered by a fraction of a step: 0.18 steps at $N_{\rm s}=128$
  and $e=0.999999$. At fixed elements the convergence is three-regime —
  apparent order ≈3.5 while the window holds less than one substep, the
  design order (6) once it holds ≳1.5–3 substeps, then the double-precision
  round-off floor.
- The per-passage offsets accumulate as a zero-mean random walk during an
  excursion and stay at the level reached when it ends. They appear in the
  heavy binary's semi-major axis because that binary carries 99.86 % of the
  binding energy.

Global refinement ($N_{\rm s}$ ×8–16) removes the bursts but costs 8–16×. The
option refines only the steps that contain a pericenter passage.

## 3. Mechanism in the current code (`src/AR/symplectic_integrator.h`)

### 3.1 Compile-time scope

All feature code — the three manager fields, the gate, the subdivision
function and (in `sample/AR/ar.cxx` and `sample/Hermite/hermite.cxx`) the
options — is under
`AR_ECC_AUTO_STEP`, which is defined only when `AR_G_FUNC_BTLOGH` is defined.
LogH and BLogH binaries have neither the fields nor the options ("option … is
not defined"). The fields sit in the manager's `writeBinary` scalar block, so
restart dumps written by BTLogH binaries built before the feature are not
readable by new ones. `AR_ECC_AUTO_STEP_DIAG` (compile time) prints a
gate-firing trace.

### 3.2 Eligibility

Both step loops select the subdivision at the call site; `integrateToTime`
reads

```cpp
if(n_particle==2) integrateTwoOneStep(ds[ds_switch], time_table);
#ifdef AR_ECC_AUTO_STEP
    else if (manager->ecc_auto_step>1 && g_func_on && !time_end_flag && !ds_truncated)
        integrateOneStepEccAutoStep(ds[ds_switch], time_table);
    else
#endif
        integrateOneStep(ds[ds_switch], time_table);
```

and the `ar.cxx` base/orbit loop is the same without the two landing terms.
`integrateOneStep` is the default branch for every method. The subdivision is
entered only when the option is armed, the group runs the BTLogH product g
(`g_func_on`), and the step is neither a time-synchronization landing nor a
boundary-truncated step. In `ar.cxx`, `--ecc-auto-step >1` together with
`--g-func != 1` aborts with an explicit error (no silent disabling).

The Hermite driver sets the same three manager fields
(`ar_manager.ecc_auto_step*`); its AR groups step through `integrateToTime`
(group loop of `HermiteIntegrator`), so the selection above applies unchanged
and the many time-synchronization landings of the Hermite layer are never
refined. `hermite.cxx` aborts on `--ecc-auto-step >1` without `--g-func 1`
like `ar.cxx`.

### 3.3 Gate: `calcEccAutoStepNSub()`

Returns `ecc_auto_step` when any LEAF node of the AR binary tree satisfies all
of: bound orbit, $e_{\rm thr} < e < 1$, and
$\cos E = (1 - r/a)/e > \cos\Delta E$ (the anomaly convention of
`COMM::Binary::calcEccAnomaly`); otherwise 1.

- **Phase gate, e-blind.** The refined interval is $2\Delta E/2\pi$ of each
  orbit (≈10 % at the default), independent of $e$. An earlier radius gate
  $r < Rq$ was abandoned: its width in $E$ is $2\sqrt{2R(1-e)}$, which exceeds
  the whole orbit once $R(1-e)\gtrsim2$ (measured 4.8× wall at $R=10^4$).
- **Canonical elements, read-only.** $(a, e, r)$ come from the static
  `COMM::Binary::particleToSemiEcc` through a scratch object. The node
  updaters (`calcSemiEccPeriod`, `updateBinarySemiEccPeriodIter`) are
  deliberately not used: they write node fields that the slowdown machinery
  reads between synchronizations, and the iterative updater is
  `stab_check_time`-gated (stale). A leaf's two members share one frame, so
  their difference is frame-consistent.
- **Cost.** One scan per outer step, O(number of nodes): ≈5 % of the step
  time for a 4-particle group (measured with an armed gate that never fires);
  the fraction drops for larger groups.

### 3.4 Subdivision with symmetric-span gating: `integrateOneStepEccAutoStep()`

- **Fast path.** The start state is inside the interval → the step runs as
  $n_{\rm sub}$ substeps of $\Delta s/n_{\rm sub}$, each the full composition.
- **Trial and redo.** Otherwise one plain step is taken as a trial. If the end
  state is inside the interval, the trial is rolled back with the controller
  backup (`backupIntData`/`restoreIntData`) and redone subdivided.

The criterion is *inside(start) OR inside(end)*. Since the interval
($2\Delta E\approx0.6$ rad) is much wider than one step's advance in $E$, it
equals “the step's span meets the interval”, and the set of refined steps is
the same in both time directions (the residual asymmetry is confined to the
interval-edge sliver).

Properties: identical self-adjoint compositions compose to a self-adjoint map
(time-reversible; formal order unchanged in the smooth limit); plain steps are
their own trial, so only interval-entry steps pay trial + redo; `step_count`
is not inflated by the substeps (cost must be measured as wall time).

## 4. Design decisions and their measurements

| decision | measurement |
|---|---|
| Phase gate instead of a radius gate | §3.3 |
| $\Delta E$ = 0.3 rad | Fixed-$e$ quadruple, $N_{\rm s}$=128, $n_{\rm sub}$=8: $de_{\max}$ 1.46e-6 at 0.1 rad → 7.6e-8 at 0.2 rad. KL window: 8e-5 at 0.03 rad (≈1 step per orbit), 7e-7 at 0.1 rad (4 steps), (8–9)e-8 for ≥0.3 rad, independent of $\Delta E$. |
| $n_{\rm sub}$ = 8 | KL window, $e_{\rm thr}=0.99$: each doubling up to 8 lowers $de_{\max}$ by 11–13× (1.2e-4 fixed → 9e-8); 16 brings no further gain. |
| Symmetric-span gating (v3) instead of a start-state gate (v1) | v1 made the step-size sequence time-asymmetric: quasi-linear growth in a quiet $e=0.9$ run (2.6 → 11e-8) and an endpoint residual of ≈1.4e-7. v3: quiet run flat at the baseline (≈2e-9); full KL run $de_{\max}$ 4.52e-6 → 1.43e-7, endpoint 1.87e-7 → 5.03e-8. Wall unchanged (52.7 s vs 56.0 s, same session). |
| $e_{\rm thr}$ = 0.99 | Full KL run: 0.99 → 1.4e-7 / 5e-8; 0.95 → 9e-8; 0.90 → 4e-8. Cost follows the gated fraction of the integration time: 21 % → ×1.17, 50 %, 99 % → ≈×2. |
| Canonical element computation | refactor bitwise-neutral (fixed-$e$ quadruple and KL window identical to the hand-coded version) |

The remainder after refinement ($de_{\max}\approx10^{-7}$ at the default) is
the global-$\Delta s$ truncation baseline, generated outside the passages.

## 5. Measured behavior

KL binary–binary quadruple of the paper (Fig. 3 system), $N_{\rm s}$=128,
$n_{\rm sub}$=8, $\Delta E$=0.3 rad (BTLogH paper, section “The e-auto-adjusted
step”):

| run | max $\|\Delta E/E_0\|$ | final | cost |
|---|---|---|---|
| fixed $\Delta s$ (BTLogH-S128) | 2.8e-4 | 2.8e-4 | 1 |
| $e_{\rm thr}=0.99$ | 1.4e-7 | 5e-8 | ×1.17 |
| $e_{\rm thr}=0.95$ | 9e-8 | — | adjustment active for 50 % of the time |
| $e_{\rm thr}=0.90$ | 4e-8 | — | active throughout, ≈×2 |
| H4-S128 (reference) | 4.8e-8 | 4.7e-8 | 49.08M block steps vs 35.30M |

Gate alone (start-state gate, fixed-$e$ quadruple, 10 inner orbits,
$n_{\rm sub}$=8): $e$ = 0.999: 8.6e-7 → 9.4e-9; 0.9999: 5.2e-6 → 6.2e-9;
0.99999: 1.1e-5 → 3.2e-8; 0.999999: 1.8e-5 → 7.8e-8.

Full-run numbers are single realizations (realization-to-realization scatter
of ±2–3×); the window and quiet-run conclusions are mechanism-level.

## 6. Regression recipe

- **Off:** with the option unset, a BTLogH run is bitwise identical to a run
  of a binary without the feature (all data columns).
- **On:** compare against a reference binary on both entry paths — base mode
  (`ar.cxx` loop) and `-m full` (`integrateToTime`). Exclude every wall-clock
  column (names ending in `(s)`); `-m full` places them at different indices
  than base mode.
- **Negative:** `--ecc-auto-step` is rejected by LogH/BLogH binaries, the
  former `--peri-guard*` names are rejected everywhere, and
  `--ecc-auto-step >1` with `--g-func 0` aborts.
- **Builds:** the four `sample/AR` targets, the mpfrc and non-CM variants, the
  four `sample/Hermite` targets (incl. `hermite.mpfrc`, fixed 2026-12-17),
  `sample/test` (incl. `group_switch_test.mpfrc`: BTLogH + MPFR), and PeTar (its
  MT flags define `AR_G_FUNC_BTLOGH`).

## 7. Retained limitations and scope

- Leaves only: internal nodes are not gated. Unbound (hyperbolic) leaves are
  skipped.
- Time-synchronization landing steps and boundary-truncated steps are not
  refined.
- The remainder after refinement is not reduced by $n_{\rm sub}>8$ or by a
  wider $\Delta E$; lowering $e_{\rm thr}$ helps at a cost that follows the
  gated fraction.
- Wired into `sample/Hermite/hermite.cxx` 2026-12-17 (`--ecc-auto-step`,
  `-e`, `-de`; default off as in `ar.cxx`); wired into PeTar 2026-12-29 as
  `--btlogh-ecc-auto-step/-e/-de` (default off). Hermite-driver record
  (2026-12-30): the $\kappa>1$ combination remains unmeasured — at
  $\kappa_{\rm ref}$ = 1e-6 the KL test case is in the strong-tide regime
  ($\kappa$ = 1 for both inner binaries; a genuine $\kappa>1$ test needs a
  weaker tide or a smaller $\kappa_{\rm ref}$, e.g. the ts4g system); with
  root factor 1 the option gives no gain (KL quadruple merged at S128:
  0.164 -> 0.180 at x1.8 AR steps) and it never arms on the cluster
  population (inner e peaks 0.75–0.88 < $e_{\rm thr}$ 0.99; on ≡ off
  bitwise) — the default stays off; record in
  `docs/h4-group-switch-criterion_notes.md` §3.
- Step counts in the logs exclude the substeps.
- BTLogH restart dumps written by binaries built before the feature are
  unreadable (manager layout).

## 8. Records

- BTLogH paper (MNRAS revision r1): subsection “The e-auto-adjusted step”
  (label `sec:peri_guard`) and its two figures.
- `~/write/Astrophysics/BTLogH/r1/REVISION_NOTES.md`: §10.23–10.26 (mechanism,
  implementation), §19.22–19.23 (naming, BTLogH-only scope).
- `~/src/python/SDAR_blogh_method_NOTES.md`: entries 2026-11-10 (n)–(r)
  (symmetric-span gating, threshold response, cost table).
- Data index: `~/localdata/SDAR_BLogH/quad_restart_S128/TOOLS_peri-guard.md`
  (the log stems keep their historical `pg`/`pge`/`pgq` names).
- Lessons: `.github/skills/sdar-fewbody-integration/assets/lessons-learned.md`,
  entry 2026-11-06 (entry-point coverage and firing evidence).
