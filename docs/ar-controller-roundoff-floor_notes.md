<!-- status: reference note (implementation notes) — how the AR step controller's round-off floor works; the incident record and the prevention rules are in .github/skills/sdar-fewbody-integration/assets/lessons-learned.md (2026-12-18) -->

# AR step controller: round-off floor of the per-step energy monitor

**Status**: reference note (implementation notes). Mechanism, design decisions,
measured behaviour and retained limitations of the floor added on 2026-12-18 to
`AR::TimeTransformedSymplecticIntegrator::integrateToTime`
(`src/AR/symplectic_integrator.h`, `calcEnergyRoundoffFloor`). It removes the
`Error! adaptive ds below time resolution` abort produced by this mechanism
(the cluster-regime `hermite.btlogh` runs at the default tolerance); the other
mechanisms behind the same message are listed in §5. PeTar compiles the same
header (BTLogH build); no PeTar run was made, only a compile check.

## 1. The monitor and its blind spot

After every step the controller forms

    err = |E_sd(t) - E_sd(t - dt)| / max(|E_tot,sd,ref|, |E_pot,sd|),   E_sd = E_kin,sd + E_pot,sd - E_tot,sd,ref

and reduces ds when `err` exceeds the tolerance (`energy_error_relative_max`;
Hermite driver default 1e-10). `E_pot,sd` is evaluated from the group-frame
coordinates of the members (origin at the group centre of mass), and the drift
stores and updates positions in that frame. A pair term
`U_ij = G m_i m_j / r_ij` therefore inherits the rounding of both absolute
coordinates: a relative error of at most `eps (|x_i| + |x_j|) / r_ij`, redrawn
at every step and independent of ds.

The monitor is blind once

    eps (|x_i| + |x_j|) / r_ij  ≳  tolerance,   i.e.  (|x_i| + |x_j|) / r_ij ≳ tolerance / eps:

| tolerance | (|x_i|+|x_j|)/r_ij needed |
|---|---|
| 1e-10 | 4.5e5 |
| 1e-8 | 4.5e7 |
| 1e-6 | 4.5e9 |
| 1e-4 | 4.5e11 (not reached) |

The control changes earlier than that: as soon as `floor >= tolerance`, i.e.
`(U_ij/E)(|x_i|+|x_j|)/r_ij >= tolerance/(8 eps)` — 5.7e4 at 1e-10, 5.7e6 at
1e-8 (PeTar's default `--ar-max-error`), 5.7e8 at 1e-6 — where the noise
itself is still below the tolerance; a step is then rejected only above
`floor + tolerance`.

This is reached by a near-parabolic binary at its pericenter inside a group:
a = 3.3e-5, e = 0.999982 (r_p = 6e-10) with its centre of mass 4e-4 ... 1e-3
from the origin gives 1e-10 ... 4e-10 per step. Such pairs form in the compact
hierarchies of the cluster test ICs (the inner eccentricity is pumped from 0.5
to 0.99998 within a few outer orbits).

## 2. The abort it produced

The noise exceeds the tolerance sporadically; every exceedance halves ds, the
error does not follow, and after 20–40 halvings `dt = ds / gt` falls below the
time floor `4 eps max(|t|, |t_end|)`. Measured on the aborting group of cluster
seed 5 (two binaries a = 3.31e-5 e = 0.999982 and a = 4.30e-5 e = 0.843 on
a = 7.69e-4 e = 0.498; all slowdown factors 1, `pert_out` = 0):

| intervention | ds_new | err / tolerance | dt |
|---|---|---|---|
| 1 | 5.4e-13 | 1.01 | 4.7e-11 |
| 12 | 1.4e-14 | 1.33 | 4.0e-15 |
| 21 | 3.8e-15 | 1.23 | 7.6e-16 |
| 31 | 1.0e-15 | 1.68 | 2.0e-16 |
| 41 | 9.2e-18 | 2.23 | 1.7e-18 |

Abort with `dt` = 9.0e-19 against a floor of 9.7e-19; at that moment the pair
has E_kin = 6314, E_pot = −6314 against a group energy of −0.117. A 30-digit
MPFR build shows no intervention at all on the same initial conditions, and the
CM-frame AR driver (relative coordinates, no cancellation) does not abort.

## 3. The floor

    floor = 8 eps max_{i<j} [ (U_ij / max(|E_tot,sd,ref|, |E_pot,sd|)) (|x_i| + |x_j|) / r_ij ]

- kappa-invariant: `U_ij` and the energy scale are both taken in the slowdown
  frame (`epot_sd / epot`), so a slowed root does not change the floor.
- zero for at most one massive particle and in `USE_CM_FRAME` builds.
- evaluated only when the raw error is above the tolerance (no cost on
  accepted steps).
- the criterion is unchanged unless `floor >= tolerance`; then the reduce gate
  uses `max(err - floor, 0)`. A step whose error lies within the floor is
  accepted; the `Large_energy_error` diagnostic line of
  `AR_COLLECT_DS_MODIFY_INFO` builds gains the fields `floor` and `ctrl/max`.
- only the reduce gate is changed. The step-modify factor, the recovery of ds
  after a reduction and the enlargement keep the raw error, so the step size
  is never grown back while the monitor sits at its floor. Measured reason:
  with the recovery decided on the corrected error the controller relaxes to
  the floor (S6_s1, t = 0.05: |dE/E0| 2.3e-5 instead of 9.8e-7).

## 4. Validation (2026-12-18, single-threaded runs)

- Unit test S12 (`sample/test/group_switch_test.cxx`): a near-parabolic triple
  at four companion phases, slowdown off. The unmodified controller aborts
  within the call at the phases pi/2 and 3pi/4; with the floor all four
  complete, the sd-energy error stays below 1e-5, the floor matches an
  independent evaluation of its definition, also with a slowed root
  (kappa_root = 20.8, where the longer steps do not reach the tolerance).
  165 checks pass in the double and in the 30-digit MPFR build (there the
  floor never reaches the tolerance).
- Isolated abort cases, Hermite driver, tolerance 1e-10, t = 0.05: unmodified
  aborts at 6.1e-5 / 0.039 / 0.039 / 0.0234 (S6_s1 / T5 / T2b / T7); with the
  floor all four finish within 1.6 s. Energy against the 30-digit reference:
  S6_s1 9.8e-7 (reference's own 2.3e-7), T2b 3.5e-8 (7.8e-8), T5 4.3e-6
  (2.4e-6); T7 3.1e-8 (no reference).
- Bit-for-bit identical to the unmodified build whenever the floor stays below
  the tolerance: the four isolated cases at 1e-4, T2b / T5 / T7 at 1e-8, and
  cluster seeds (N = 500, 1e-10: seeds 1, 4, 7 to t = 0.5 and seeds 2, 6 to
  t = 0.25; 1e-8: seeds 3, 5 to t = 0.25).
- S6_s1 at 1e-8: the unmodified build aborts at t = 0.0488
  (`gt_drift_inv` 1.9e5, a still deeper pericenter); with the floor it
  completes (the step sequence diverges from the unmodified one at t ≈ 0.01,
  where the floor first exceeds 1e-8).
- Cluster windows at 1e-10 (single-threaded, N = 500, output interval 0.5):
  seed 3 aborts at t = 0.766 in the unmodified build and reaches t = 1 with
  the floor (76 s, |dE/E0| 5.9e-7; the earlier `-e 1e-8` pair had 1.2e-5 at
  t = 1); seed 5 aborts at t = 0.0234 and reaches t = 1 (202 s, 2.1e-7; the
  1e-8 pair had 6.9e-5); seed 4 aborts at t = 7 and reaches t = 7.5 (920 s);
  seed 1 does not abort up to t = 3.5 in the unmodified build at this output
  interval (the campaign, interval 1, lost it after its record at t = 3) and
  reaches t = 3.5 with the floor (285 s). Seed 7 was only run to t = 0.5, as
  a bitwise pair (its campaign abort came after t = 37). Nothing covers the
  production length (t = 60).
- Energy jumps in the fixed runs that are not floor-limited steps: seed 1
  |dE/E0| goes from 6.7e-6 (t = 2.0) to 1.8e-4 (t = 2.28), seed 4 from
  6.0e-6 (t = 4.25) to 1.2e-4 (t = 4.31); the unmodified runs of the same seeds
  stay at 1.2e-5 or below up to their end (diverged realisations after
  t ~ 1.2, where the floor first acts). Instrumented builds that print every
  floor-limited step place them elsewhere: seed 1 (to t = 2.6) 706 steps in
  two episodes (700 at t = 1.16–1.19 in one four-member group with
  a = 2.84e-5, e = 0.99983, raw error 1.0–3.7 times the tolerance against
  floors of 1.0–3.5 times; 6 at t = 1.91–1.94), seed 4 (to t = 4.6) 14 steps
  (t = 1.5–1.56 and 3.63–3.69); none in the output intervals of the jumps,
  and the energy is flat across the 700-step episode. The jumps sit in the
  grouped-particle energy (seed 1: `dE_SD` +3.0e-4 then −4.8e-4 within
  0.03 time units; the Hermite bookkeeping `dE_cum` stays at 1e-14), in
  intervals that carry 1.5e4–6e4 interventions and 5e3–3e4 redone steps kept
  above the tolerance per 0.03 time units, with the largest kept errors of
  the whole run (377 and 245 times the tolerance). What produces the jump
  itself is not identified yet — the kept errors of those intervals add up
  to well below 5e-4. It belongs to the controller item 1a (attribution
  record: `docs/h4-group-switch-criterion_notes.md` §3 — the cluster band
  is an eta-independent bounded wander), which the abort was masking.
- PeTar: compile-only build of the four binaries passes after switching to
  indexed coordinate access (PeTar's `pos` is a `ParticleSimulator::F64vec`).

## 5. Retained limitations

- Below the floor the monitor is blind. At a pericenter with |x|/r = 1e6 the
  uncontrolled part is up to ~1e-9 of |E_pot,sd| per step; for a pair with
  |E_pot| / |E_binding| = 1e5 that is ~1e-4 of its binding energy per step.
  The comparison with 30-digit references above is the only accuracy bound.
- Other round-off channels at still deeper pericenters are not covered: the
  CM-frame AR driver still aborted on S6_s1 (t = 0.016, errors pinned at
  1.00–1.01 times the tolerance). A non-convergence rule (accept when ds has
  been reduced many times without the error following) is the candidate second
  layer; not implemented.
- Unrelated to the floor: the criterion is normalized by |E_pot,sd|, so at a
  deep pericenter the tolerated change of the group's binding energy per step
  is tolerance × |E_pot,sd| / |E_binding|.
- In the plain-TTL and LogH builds the monitor noise is larger than the
  coordinate formula predicts (excess not attributed — see §5): the floor
  under-estimates there and the abort remains.
- How often the floor acted is not visible in the driver output; a scratch
  build that prints each floor-limited step is how the seed-1 episodes above
  were found.
- Not addressed here: controller events that accept errors far above the
  tolerance in the cluster (energy jumps of 1e-4 in `dE_SD`, see §4) — the
  attribution record is `docs/h4-group-switch-criterion_notes.md` §3.
- The same abort message has other mechanisms; this floor does not address
  them: the landing-rescale collapse and the time-floor clamp (lessons
  2026-09-15), the denormal ds estimate (lessons 2026-10-22), and the
  κ-branch mechanism of the paper-cap regime (κ jumps when the third body
  enters or leaves the neighbour list and `gt_drift_inv` changes sign;
  analysed 2026-11-18 in the author's root note
  `BUG_adaptive_ds_negative_gt_drift.md` and the lessons of that date).
  Design check against `information.h` (2026-12-20): the BLogH ds estimate
  uses the real period for the root — κ_root enters only as a candidate for
  the fastest level through κ_root·P_out, never the minimum for
  κ_root ≥ 1 — and the perturbation modulates ds only through
  `calcPertScale`. With a slowed root the step is therefore the same step in
  the slowdown frame as with κ_root = 1 (T5: same ds, 17.6 steps per
  slowdown-frame inner orbit); only the first step after a Hermite-block
  restart carries a larger error (570 against 3.6 times the tolerance), a
  restart effect, not resolution; the restart injection itself is
  energy-clean in the drift attribution (<= 2e-14 per landing,
  `docs/h4-group-switch-criterion_notes.md` §3), the spike's mechanism is
  not pursued further. An
  earlier wording called it under-resolution by κ_root; retracted.
- Scope of the cure, measured 2026-12-20 on the same four isolated cases in
  the standalone AR driver (single call to t = 0.05, unmodified source):
  LogH (no TTL) and plain TTL (no g-function) abort just like the BTLogH
  build — the problem family is not specific to a time transformation.
  With the floor in place those two builds still abort: their per-step
  error sits at 1.0–1.6 times the tolerance while the coordinate-floor
  estimate stays at 0.6–0.9 times it, so the gate still fires. What the
  extra noise is, is not attributed: the plain-TTL drift gauge is an
  incremental accumulator (`gt_drift_inv_ += d_gt_kick`, re-synced only on
  large jumps) and LogH keeps its energy reference through per-step
  bookkeeping, while the BTLogH product form recomputes the gauge from the
  state at every kick; the cascade may also start at a larger separation
  there, where the coordinate floor is still below the tolerance. The
  validated cure is the TTL + BTLogH configuration of the Hermite driver
  (restarts every block) — the flag family PeTar builds. The single-call
  AR driver with TTL + BTLogH completes three of the four cases; S6_s1
  still aborts at its deeper event, whose errors converge only first-order
  in ds (real truncation error, not noise — the floor is not meant to
  accept it).

## 6. The acceptance rule after one reduction (existing behaviour, measured)

Not part of the 2026-12-18 change: after a reduction the redone step is kept
whenever its error is below twice the error that triggered the reduction
(the `check_flag=false` path — the comment calls it "if error does not
reduce much, do not modify step anymore"). Measured in cluster seed 1
(1e-10, to t = 2.38): 6.2e5 redone steps were kept with the error still above
the tolerance (2.6e5 per time unit) — median 2.1 times, 90% 7 times, 99%
21 times, maximum 377 times the tolerance; 3.3e4 of them above 10 times,
26 above 100 times; 83% in four-member groups; the floor stays below 0.3
times the tolerance among them, so this is independent of the floor. The
effective per-step control in the cluster is therefore the nominal tolerance
times 2–20, occasionally hundreds — the baseline any further controller work
should be measured against (attribution record:
`docs/h4-group-switch-criterion_notes.md` §3).

## 7. Related

- Test: `sample/test/group_switch_test.cxx`, section S12.
- Attribution record: `docs/h4-group-switch-criterion_notes.md` §3 (the
  campaign plan's items 1a and 1b closed 2026-12-30).
- Lessons: `.github/skills/sdar-fewbody-integration/assets/lessons-learned.md`,
  2026-12-18 entries.
