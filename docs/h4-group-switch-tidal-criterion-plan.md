# Tidal-strength switching between BTLogH groups and the Hermite domain — plan

Status: plan (open items only) — proposed 2026-12-17, rescoped the same day
to the standalone Hermite driver (SDAR only); the PeTar migration is a
deferred phase (§9). Target code: `src/Hermite/hermite_integrator.h`
(`groupedCriterion`, `checkNewGroup`, `checkBreak`), `sample/Hermite/hermite.cxx`,
`sample/test/`. Evidence: BTLogH paper r1 §4.4 (`sec:boundary`), §4.2.1, §3.6;
`REVISION_NOTES.md` §10.27–10.28, §18.1–18.9, §19; data
`~/localdata/SDAR_BLogH/trisb_scan/`.
Related notes: `legacy_group_criteria_notes.md` (the current unified
criterion), `ecc-auto-step_notes.md` §3.4 (symmetric-span gating), lessons
2026-09-29 … 2026-10-03 (palindrome attribution of group transitions).

## 1. Question and evidence

For each candidate configuration the Hermite layer must decide between two
representations: **one BTLogH AR group** (all members, product-form g) or
**LogH groups + Hermite** (each inner binary its own two-member group, the
outer orbit in Hermite block steps; "H4 without regrouping" in the paper).
Today the decision is geometric (`r_crit`) plus a slowdown-based gate that
does not know which representation is more accurate. The paper measured the
boundary. Conditions of the scans (§4.4, NOTES §18): ten outer orbits,
Yoshida-6, η₄ = 0.1, slowdown off, circular outer orbit in the base scan,
Hermite cap dt_max = largest power of two ≤ P_min/3 (x = P_min/dt_max ∈ [3,6)),
AR tolerance inactive, r_group chosen so that the groups never merge in H4.

| system | N_s | ε_H4/ε_BT = 1 at R | BTLogH gain far above the crossing |
|---|---|---|---|
| S–B triple | 32 / 64 / 128 | 2.7e-7 – 9e-7 at all three resolutions; ratio 0.5–1.7 below | 1e4 (S32) … 1e7 (S128) at R = 2.7e-2 |
| B–B quadruple | 32 | 9e-4 – 2.7e-3 | 10× in the strongly coupled test (§4.2.1) |
| B–B quadruple | 64 | 9e-6 – 2.7e-5 | |
| B–B quadruple | 128 | 2.7e-6 – 9e-6 | 3.3e6 at R₁ = 2.7e-2 |

With R = (M_other/M_comp)(r_apo,in/r_peri,o)³ (Eq. 37; M_comp = inner-binary
total mass) the same boundary in pericenter units, r_peri,o/r_apo,in <
R_c^{-1/3}(M_comp/M_other)^{1/3}: S–B (m₃ = M₁₂) ≈ 100–150; B–B (M₃₄ = M₁₂)
≈ 7–10 (S32), 33–48 (S64), 48–72 (S128). **At the default resolution (N_s = 32,
`--ds-scale 1`) a B–B quadruple gains from merging only when the outer
pericenter is within about ten inner apocenters; an S–B triple gains out to
~150.**

What moves the boundary (paper §4.4, NOTES §10.27–28, §18):

- **Hermite step of the outer orbit.** Where the cap is active, "the error of
  H4 is the error of the cap over the outer period" (dt/P_out = 0.166 R^{1/2});
  a smaller cap moves the crossing to larger R at a cost ∝ 1/dt_max. So the
  second resolution parameter is x = dt_max/P_min. In a cluster run one
  global dt_max serves all binaries (x ≫ 6 for the tight ones, x ~ 3–6 near
  the boundary): the H4 side is then criterion-limited (~P_o/20–100 per
  step), a regime the paper did not scan.
- **Slowdown.** The scans ran with κ = 1. The only slowdown-on comparison
  (§4.4 slowdown test, R₁ ≈ 7.5e-9, far below the crossing) has H4-SD6 ahead
  (2.2e-7 vs 1.3e-3 / 8.1e-5 / 1.3e-5 at S32/64/128), as expected there; it
  does not locate the κ > 1 boundary. Cluster runs need slowdown
  (`--slowdown-ref`, SDAR default 1e-6; PeTar uses 1e-4): the κ = 1 table
  cannot be used as is.
- **Eccentricities at fixed r_peri,o.** An eccentric outer orbit favours H4
  (triple, e_in = 0.9, S32: ratio 4.9 at e_o = 0 → 0.25–0.85 for e_o ≥ 0.3);
  a circular inner or outer orbit favours BTLogH. About one decade in R.
- **Kozai–Lidov B–B (§4.2.2).** The KL quadruple sits at R₁ ≈ 4.4e-5 (above
  the S128 crossing) with e_o = 0.5 and 90° inclinations, and H4 still wins at
  S128 (4.8e-8 vs 2.9e-4): the bursts at the extreme-eccentricity excursions
  dominate. With the e-auto-step BTLogH reaches 1.4e-7 (3× H4) at 1.17× the
  cost. Inclined systems need the e-auto-step or a larger R_c.
- **Perturber mass at fixed R.** H4 degrades towards small m₃ (ratio up to
  2.4e3 at m₃ = 0.1 M₁₂), converges to ~1 for m₃ ≥ 10 M₁₂. Inner mass ratio:
  no dependence (that is why R is normalized by M₁₂, not by μ).
- **e-auto-step** lowers ε_BT by 7–12× for e_i ≥ 0.99 in B–B (wired into the
  Hermite driver 2026-12-17; PeTar later).
- **Stickiness.** Merging only near pericenter (H4 "with regrouping") brings
  no improvement (§4.2.1); pericenter-driven group churn made H4 20–50×
  slower than BTLogH with ~1e-3 errors (§10.27). The distance rule stays
  (author's decision), so the per-orbit transitions of wide eccentric
  hierarchies are addressed by the time-symmetry tiers of §4, not by
  suppressing them.

## 2. Current mechanism and its gaps (code facts)

Predicate used by both sides (`groupedCriterion`, ~L537):

```
grouped = (d ≤ r_crit) && (apo ≤ r_crit || kappa_org ≥ 1e-2)
kappa_org = kappa_ref * calcPertFromMR(d, m1, m2) / calcPertFromForcePot(G, acc_cm, pot_cm)
```

- The κ branch tests the **candidate pair itself**: Π_in = m1 m2/d³ is the
  pair's own coupling at its current separation and Π_out = F²/(ΦG) the
  external tidal measure at its centre of mass, so `kappa_org ≥ 1e-2` means
  Π_in/Π_out ≥ 1e-2/κ_ref (100 in PeTar, 1e4 in the SDAR sample). It asks
  whether the pair is bound enough relative to the external field — not what
  the tide does to an inner binary — and it is coupled to the slowdown
  reference (lessons 2026-10-01, 2026-10-03).
- Nothing in the predicate knows the configuration type (S–B / B–B /
  higher), the AR resolution N_s = 32/ds_scale, the Hermite step relative to
  P_in, or the group's time transformation (`g_func`).
- The gates are **not complementary for groups of ≥ 3 members**: formation
  always applies the κ gate (`checkNewGroup`, `_kappa_enable = true`), the
  break side applies it only to two-member groups and not at the first adjust
  (`checkBreak`: `n_member==2 && !_start_flag`). Wide triples are therefore
  κ-gated on entry and distance-gated on exit only (hysteresis).
- **Inputs at mixed times**: `r_min_sq` comes from the predicted positions at
  `time_`, but the partner state (`particles[j]`, `groups[jg].particles.cm`)
  is taken at its own last step time when it is inactive.
- **Sampling**: the predicate is evaluated at block-step boundaries of active
  particles only, and every transition re-initializes the step sizes
  (`initialIntegration` → `calcDt2nd`).
- Distance rule with r_peri,o < r_crit < r_apo,o: two transitions per outer
  orbit (PeTar's validation T3 measured 110/113 events for one binary, error
  ~1e4× the always-grouped level).
- Search and perturber radius: candidates come from the neighbour list
  (r_neighbor = `--r-neighbor-over-group` × r_group, default 2) and formation
  needs d ≤ r_crit; the same list is the AR perturber set of a group
  (`calcAccPert`), so a merged group wider than r_neighbor has members whose
  surroundings are not in the list.

## 3. Design

### 3.1 Regimes of a candidate pair (A, B), evaluated on one-time state

Let d = separation of the two centres of mass, (a_o, e_o) the osculating outer
orbit (bound: r_peri,o = a_o(1−e_o); hyperbolic: |a_o|(e_o−1)), r_crit the
distance limit. A **bound component** is a side that is a bound group
(a two-member binary, or a multi-level subtree).

The two rules divide the jurisdiction (author's decision 2026-12-21, merging the
criteria): within the gate's scope — ≥ 1 bound component, bound non-degenerate
outer orbit, BTLogH groups, mode 1 — the tidal gate alone decides on top of the
distance limit and the slowdown (κ) rule is not consulted; everywhere else the
legacy rule (distance limit, tight-orbit branch, κ gate) applies unchanged. The
distance limit is shared by both branches (a member beyond r_crit leaves the
neighbour sphere, so the outer tidal perturbation on it is unknown; in PeTar it
leaves the hard domain).

```
grouped = (d ≤ r_crit) && { gate scope:  R_min > R_c(type, N_s)
                           otherwise:    apo_o ≤ r_crit || kappa_org ≥ 1e-2 || kappa-exempt-at-start }
```

| candidate pair (A, B) | condition | tidal gate |
|---|---|---|
| R0 tight | bound outer orbit with a_o(1+e_o) ≤ r_crit | in gate scope the gate decides (a tight outer orbit gives a large R); plain pairs: legacy groups them regardless of perturbation |
| R1 penetrating (orbit crossing) | r_peri,o ≤ r_apo,out of the bound components | evaluated like R2 (2026-12-21, v1.4): a crossing candidate has a large R by construction, so it merges and BTLogH integrates it — the paper's position that BTLogH, with ds adjusted from the tree and the e-auto-adjusted step, handles unstable as well as stable systems; only a genuinely weak tide (a light perturber, R below R_c) stays split |
| R2 hierarchical | bound outer orbit, ≥ 1 bound component, group g_func = BTLogH | R_min > R_c(type, N_s) |
| R3 everything else | plain pairs, unbound (hyperbolic) or degenerate outer orbits, LogH groups, mode 0 | not evaluated (legacy) |

The gate can merge what the κ rule would split (a compact hierarchy under a strong
external perturbation — unit test S8 and the cluster seeds 1, 2, 3, 5, 7 exercise
this corner); it never splits a plain pair or a binary, which are out of its scope.

R_min = min over bound sides k of (M_other/M_k)(r_apo,own,k/r_peri,o)³
— the tide on each side's own (root) orbit, in the paper's normalization (a
plain binary side is the binary itself; a deeper side contributes its outermost
internal orbit — its deeper levels are judged by their own nodes, see below).
K_enc was removed 2026-12-21 (v1.4): penetrating candidates are
evaluated like hierarchical ones — with ds adjusted from the tree and the
e-auto-adjusted step for deep pericenters, BTLogH handles non-hierarchical
systems as well (the paper's "no switch back" position), and a crossing orbit
has a large R by construction, so the gate's own formula decides; the earlier
exemption was a no-op for the common cases and took the encounter regime out
of the criterion's jurisdiction (cluster seed 1: one penetrating candidate now
gated, max |dE/E0| 5.7e-6 -> 1.6e-6, the other six seeds bitwise unchanged).

Type: **S–B** = one bound component that is a plain binary + a single;
**B–B** = two plain binaries; **higher** = any multi-level component.
Descriptors are O(1) reads of the binary-tree nodes (`m1, m2, semi, ecc,
getMemberN, isMemberTree`): each side of a candidate contributes its own (root)
orbit. The break side judges the group's root pair only (2026-12-24: the
per-node evaluation of 2026-12-22 — a bottom-up walk over every internal
node, `tidalGateNode` — was REMOVED, see the root-only-break record in
§3.5), so a failing root breaks the group one tree level per adjust (the
surviving branch stays a group).

### 3.2 Threshold model

**Status 2026-12-18 — calibrated under the paper-cap convention, not validated in
the cluster regime.** The entries below come from isolated runs with the
Hermite cap dt_max = P_min/3 (a merged group lands every third inner orbit) and
`-e 1e-4`. The cluster test (§6.7, executed marker in P3) shows that this is not
the production regime: with dt_max ≈ 1.5–16 P_out the gate's split decisions
cost 5× the wall time of the distance rule and carry 20–1700× its energy error,
and the isolated long-block re-measurements (dt_max = 8 P_out) reverse most of
the accuracy comparisons (lessons 2026-12-18). Mode 0 stays the default; the
recalibration is open item 1.

R_c = R_c(type, 32) · (N_s/32)^(-slope),   slope = 4 (v1.3, 2026-12-21)

- R_c(type, 32): S–B 3e-7 (paper); B–B 3.0e-6 since 2026-12-22 — the
  production-regime scan (open item 1) replaced the paper's 1.6e-3, which
  over-splits under the production stepper (higher-order uses the B–B
  boundary until scanned). The paper's boundary summary defines the
  criterion by R alone.
- slope: one log-log factor carries the whole resolution dependence. The
  paper's tests: the H4 error does not depend on the substep number while
  the BTLogH error is set by it, so the crossing scales as one factor of
  N_s; slope 4 reproduces the paper's B–B crossing 1.6e-3 → 5e-6 from
  N_s = 32 to 128 (ln 320 / ln 4 = 4.2). At the production ds_scale = 1
  the boundary is exactly the base value. Replaces the v1/v1.2
  three-entry tables (the 64/128 entries were measured in the paper-cap
  calibration convention, lessons 2026-12-17/12-20) and the v1.1
  eccentricity multipliers (retracted 2026-12-20).
- Error control is delegated, not encoded in the boundary: a merged group
  that turns out under-resolved is corrected by the AR energy threshold
  (the step controller shrinks ds, which also lowers R_c through the
  factor above), while the split side's error cannot be improved by any
  step size (the paper: H4 does not become more accurate with smaller AR
  steps). Merging is therefore the preferred side near and below the
  boundary. A round-off-limited monitor
  (`docs/ar-controller-roundoff-floor_notes.md`) is a separate mechanism
  and does not enter this boundary or its step scale.
- Cluster validation of v1.3: the 7-seed window (t = 0.5, default -e) is
  bitwise identical to the 2026-12-20 fixed-default runs (max |dE/E0|
  1.0e-6 … 2.2e-4); `--ds-scale 0.5` (N_s = 64) on seed 6: max |dE|
  1.7e-8, 9 gate decisions against 655, 11 s wall against 79 s — the
  boundary moves below the IC hierarchies, they all merge and the
  toggling stops.

No hysteresis band: a dead zone makes the decision history-dependent and the
loop is traversed in one direction only (the reverse integration keeps the
group until the far edge), i.e. it is itself time-asymmetric.

### 3.3 Single-time evaluation and complementarity

- Evaluate the predicate on the snapshot at `time_` in mode 1: own state
  (corrected) and the partner's state at the same time — the corrected one
  when it stepped in this block, otherwise the predicted one (`pred_`, at
  `time_` after `predictAll(time_next)`); never a stale `particles[j]` for
  the orbit — the κ estimate keeps the partner's stored force fields (the
  one-time copies carry no corrected acc/pot).
  Mode 0 keeps the legacy inputs.
- One predicate for formation and break at **all member counts** (author's
  decision 2026-12-17): the break side applies the κ gate to ≥ 3-member
  groups too; the `_start_flag` exempts the κ test at the first adjust only,
  the tidal gate applies from the start.
- **The distance rule stays** (author's decision 2026-12-17): a group is
  broken when d > r_crit, exactly as today. Wide eccentric hierarchies with
  r_peri,o < r_crit < r_apo,o therefore keep two transitions per outer orbit
  in both modes; making these transitions time-symmetric is the purpose of
  the tiers of §4, and the chatter cases are their benchmark (TS6). No
  group-extent radius is needed.
- The κ gate keeps its legacy input (instantaneous m1 m2/d³): with the
  distance rule it is evaluated at d ≈ r_crit on both sides and Π_in only
  grows inwards, so it cannot churn along the orbit at a fixed external
  field. The apocenter-based input is an optional refinement, not in v1.

### 3.4 Options and code changes

- `HermiteIntegrator`: each side of a candidate is a binary-tree node
  directly (`groupedCriterion` takes the two side-orbit pointers, each
  side's total mass, and the pair orbit; a single particle side passes a
  null pointer -- it has no orbit of its own; the tidal gate is an INLINE
  block inside groupedCriterion, one entry point -- the `tidalGate` helper,
  the `GroupSwitchGate` tri-state enum and the `groupSwitchPartnerState`
  adapter were removed 2026-12-24 as single-caller indirections, together
  with the dead private helpers `calcDrDv` and
  `reduceGroupCMStepByHalfAndSortDtIndex`); the break side calls
  it with the group's root pair and its two member subtrees — the former
  per-node machinery (`tidalGateNode`, `subtreeHoldsOnItsOwn`) was removed
  2026-12-24 (§3.5, root-only break). The `GroupSwitchSide`
  struct and its fill helpers
  (`groupSwitchFillSide`, `groupSwitchFillSidesRoot`) were removed 2026-12-22:
  every field they collected is a direct node read (the side mass falls back
  to the node's `m1+m2` when the caller's c.m. mass is not positive).
  The parameters live in `HermiteManager` unconditionally (the `AR_G_FUNC`
  guard was lifted with the 2026-12-23 unification: `groupedCriterion`, compiled
  in every build, needs them; declared like
  the other members and initialized in the constructor list); nothing is
  added to the binary dumps or to the output columns (they appear in the
  startup summary), so the log layout is unchanged. The class carries no
  diagnostic state: the decision trace (`GroupSwitchTrace`), the transition
  audit (flag and pre-transition energy, `countGroupsMemberGe`,
  `getEnergyErrorRelative`), the trace rate-limit memory and the force
  merge/split override (`group_switch_r2_force`) of the earlier versions
  were removed on 2026-12-21 — the integrator has no test- or print-only
  member, and `ADJUST_GROUP_DEBUG` is back to its pre-gate content.

- `hermite.cxx` options (BTLogH build): `--group-switch-tide-sb`,
  `--group-switch-tide-bb`, `--group-switch-tide-slope` (v1.3, 2026-12-21: the
  twelve boundary options of v1/v1.2 are replaced by these three — the paper
  value per type plus one step-scale slope; `--group-switch-kenc` was removed
  with the exemption; renamed 2026-12-25 from `--group-switch-rc-sb/bb/slope` —
  "Rc" reads like the cluster core radius, which the literature also uses Rc
  for), plus the three e-auto-step options of the AR driver
  (`--ecc-auto-step`, `-e`, `-de`), which need `--g-func 1` when armed. The
  `--group-switch <0|1>` mode option was removed with the 2026-12-23
  unification: the criterion is always on. The diagnostic and test options
  (`--group-switch-trace`, `--audit`, `-r2`) are gone. The matched controls
  of the tests use the boundary itself:
  `--group-switch-rc-sb 1e30 --group-switch-rc-bb 1e30` keeps every gated
  candidate apart and the boundary `1e-30` merges every gated candidate;
  since the unification the boundary is shared with the root rule (the gate
  merges above it, the root rule below it), so the controls force the gate
  branch only — an out-of-scope pair follows the opposite branch.
- The legacy rule is no longer reachable at runtime (unified 2026-12-23):
  reproduce it from the git history (4371574) or a preserved binary; the
  pre-unification scan records stay the reference. The bench tool takes the
  legacy binary as `--legacy-binary` / `HERMITE_BTLOGH_LEGACY`.

### 3.5 Unified root rule and criterion unification (2026-12-23; committed)

The kappa rule and the tidal gate measure the same dimensionless family
(external perturbation / internal binding), but in different
normalizations. The gate: `R = (M_other/M_k)(r_apo,k/r_peri,o)^3`, geometry
at the pericenter, unit-free. Kappa: `kappa_org = kappa_ref ·
pert_in/pert_out` with `pert_in = m1 m2/r^3` and `pert_out =
-|a|^2/(pot G) ≈ M_env/d^3` (the collective field at the pair's c.m.), so

    pert_out/pert_in = R_env · (m1+m2)/(m1 m2),    R_env = (M_env/M_pair)(r/d)^3

**the slowdown ratio carries a mass factor.** The legacy threshold
`kappa_org >= 1e-2` therefore means `R_env <= 1e-4 · m1 m2/(m1+m2)`:
1e-7 at N = 500 equal masses, 5e-8 at N = 1000, 5e-5 at unit masses (m = 1)
— the same rule is physically hundreds of times looser at one mass scale
than at another (why `--slowdown-ref` has to be tuned per unit system).

The unified root rule removes that factor by converting the same field
measurement into the gate's normalization (all terms already computed in
`groupedCriterion`; no new neighbour loops):

    R_env = pert_out · r^3/(m1+m2),   compared with R_c(S-B) (N_s-scaled)

- **Wide bound pair (apo > r_crit)**: merged iff `R_env < R_c(S-B)`.
  A quiet environment merges the pair unconditionally; a strong one lets
  the pair wait for the perturber's S-B/B-B approach through the normal
  cascade (it is nearby by definition; one adjust of latency). Tight pairs
  (apo <= r_crit) always merge; the distance rule comes first.
- **Unbound (penetrating) candidates** follow the same rule: `R_env` is the
  tide/binding ratio of the relative orbit, and the relative motion is set
  by the pair's total mass, so no own orbit is needed — one rule for bound
  and unbound pairs (the retired slowdown ratio passed unit-mass flybys
  with `m_pert <= 1.56`: `kappa = 0.0156/m_pert`).
- **Break of a plain binary**: the same predicate (unbound, beyond
  r_crit, or `R_env >= R_c(S-B)`) — form and break stay exact inverses.
- **No mode switch** (the author's decision, 2026-12-23: the legacy rule is
  reproducible from the git history and the preserved binaries, so no
  compatibility branch is kept): the criterion above is the only rule.
  Kappa, its threshold and the slowdown references left `groupedCriterion`
  (an `AR::SlowDown` local, the `AR_SLOWDOWN_MASSRATIO` reference block and
  a mode `if` gone); the strength test applies at all member counts on the
  break side, the internal-node gate check and the one-time partner state
  are unconditional, and plain (non-g-func) builds get the root rule as
  well (the gate stays BTLogH-scoped).

Adopted from the author's proposal (2026-12-23): kappa is an old,
never-accuracy-calibrated rule; the direction asymmetry between the two
rules is not a contradiction — they compare different pairs (environment
on pair vs parent on child).

**History of the root-rule variants** (mode-1 arms against the same-binary
mode-0 baseline, before the unification; the mode-0 arms of the unit tests
were removed with it, 150 checks -> 118):

- *Unconditional version* (bound => merge, 2026-12-23): accuracy unchanged
  (paired median m1/m0 0.285 against 0.269; s6 14x better, s3 2x worse),
  transitions 1079 against 946. Cost: no effect attributable to the rule —
  seed 5 needs 820 s here and **748 s under the committed rule in the
  original scan** (mode 0: 341 s): seed 5 is inherently slow in mode 1 — one
  tight quadruple stays split and its centres of mass set the step cadence
  (*Seed 5 diagnosed* below, item 10). (An earlier version of
  this record attributed a cost wall to the rule — the reference's duration
  had not been checked; lessons-learned 2026-12-23.)
- *Guarded version* (this section, `R_c(S-B)` = 3e-7): unit tests 150/150
  (S8: strong 1.3e-4 and moderate 8e-6 environments wait, weak 3.2e-8
  merges; the legacy ratio would accept up to 5e-5 at these masses); mode 0
  bitwise identical; PeTar compiles. Cluster, all seven seeds: median
  1.15e-7, worst 1.06e-6, transitions 1089, paired median m1/m0 0.297
  against 0.285 (unconditional) and 0.269 (committed) — the three mode-1
  variants are equivalent within the seed noise (seed 5: identical
  decisions, error, transitions and step counts in the guarded and the
  unconditional runs). The root rule does not touch this population
  measurably: the gate's hierarchical decisions dominate, and wide
  single-single pairs are rare here. Its value is conceptual — a unit-free
  pair rule instead of the mass-scale-dependent slowdown ratio.

**Unified build** (2026-12-23, working tree): unit tests 124/124 in both
  variants (the mode-0 arms removed, the unbound branch re-derived: the
  moderate-perturber hyperbolic flyby now waits like the bound pair, the
  weak one merges — the retired ratio would have merged the moderate one;
  added the break-side inverse, the N_s = 128 root-rule boundary and the
  e = 1 discontinuity pin); the gate evaluation moved inside
  groupedCriterion (one entry point; the callers pass the side orbits) and
  the break-side internal-node check became a recursive subtree walk —
  bitwise identical to the pre-refactor build on cluster seeds 1 and 6
  (physical columns, timing fields stripped). PeTar compiles. Cluster, the
  boundary-scan population, 7 seeds, t = 0.05, the unified binary against
  the legacy binary built from 4371574 (both arms of one 14-run batch):
  paired eps median ratio 0.297 (six seeds 2-14x better, s7 5.8x worse —
  the same worst seed and value, 1.06e-6, as every mode-1 variant), worst
  1.06e-6 against 1.65e-6, transitions 1089 against 1115, `prof_tot` lower
  on 4/7 seeds (median ratio 0.34); seed 5 stays the slow one (727 s
  against 287 s, the split quadruple of item 10) with numbers identical to
  the guarded mode-1 run (3.10e-7, 168 transitions, 4.07e8 AR steps) — on
  this population the unified criterion makes exactly the guarded version's
  decisions (at N = 500 equal masses the retired kappa boundary is
  R_env <= 1e-7, within 3x of R_c = 3e-7, so the unbound branch rarely
  differs). (An earlier version of this record quoted seed 5's first output
  row — the run was still in progress; summaries must be built from
  completed runs only, lessons-learned 2026-12-23.)

**Root-only break** (2026-12-24, the author's decision after the
unification): the break-side per-node walk (`subtreeHoldsOnItsOwn`, the
2026-12-22 "evaluated per tree node" design) was removed — `checkBreak`
evaluates the criterion at the group's root pair only; `breakGroups` cuts
at the root as before. Rationale: the binary tree is re-sorted by binding
(m_i m_j/r^3, most-bound innermost) at every adjust, so the least-bound
pair IS the root — a separating pair or a light member migrates outward
until the root criterion or the distance rule dissolves the group. The
walk's behavioral footprint on the boundary-scan population is nil
(removal bitwise identical on all 7 seeds; the only failing checks were
S9's constructed light-perturber cascade, re-derived to "the group
stays"). Retained limitation: a weak-tide inner member below a less-bound
outer member (S9's configuration) stays over-grouped — a representation
cost, not a correctness issue — until its binding demotes it to the root.
Item 11 (cut at the failing node) is mooted with it: no per-node
evaluation, no deep-dissolution question. Validation: unit tests 124/124
(double and MPFR), PeTar compiles, the repo build bitwise identical to the
scratch measurement.

**Seed 5 diagnosed** (2026-12-23; debug build for the decisions, instrumented
scratch builds of the first interval for the cost chain, one intervention run
to t = 0.05; the slow seed of every mode-1 variant, 750-820 s against 341 s
in mode 0): the time is entirely AR integration (`prof_AR` = the total;
Hermite singles 2 s; `prof_adjust`, which contains checkNewGroup, 0.32 s of
651 s). Exactly one system differs between the modes — the binary-binary
hierarchy (474, 381) + (376, 201), gate strength R = 2.56e-7, both inner
binaries a = 2e-6 (P_in = 2.8e-7, the tightest of the five candidates), outer
a = 9.7e-4, q = 5.2e-4, apo = 1.4e-3, e_o = 0.46, P_o = 2.1e-3; isolated
(nearest other star 0.135 away). Mode 0 merges it (the outer pair passes
kappa easily) and churns on the distance rule (8 formations, 7 breaks in the
first interval); the gate vetoes it in mode 1, so the two binaries stay
separate 2-member groups whose outer orbit crosses r_crit. The other four
hierarchies behave identically in both modes (two stable merged groups, two
with the same distance-rule churn). Cost chain:

1. *Why the two binaries step at 5e-7.* For a resolved group the Hermite
   force on its centre of mass is the mass-weighted sum of its members'
   forces (`calcOneGroupMemberAccJerkNB`), each member seeing every other
   group's members individually (`Neighbor::checkGroupResolve`, "always
   resolve" since 2020-04; retired 2026-12-24 by the §3.6 off-switch —
   this section describes the member-sum era, the mechanism whose removal
   §3.5 measured). The c.m. acceleration therefore carries the
   quadrupole terms of the inner orbits — own and companion's — of relative
   amplitude (s/r)^2 ≈ 1e-5 … 4e-5 here, oscillating at P_in, which no c.m.
   step resolves. Measured at the step times of that c.m. (35217 events):
   |a| 8.7e3 (the two-body value), |ȧ| 5.9e7, |ä| 7.2e12, |a⃛| 2.9e19 — the
   last one four orders above a smooth Kepler orbit (2.7e15), with the
   finite-difference signature of an under-resolved component
   |a⃛|·h^3 = 0.33, |ä|·h^2 = 0.36 (amplitude ≈ 0.03). The fourth-order
   criterion returns 6.1e-7 (median; mostly 2.4e-7 … 9.5e-7 on the grid)
   against ~1e-5 for a smooth field; with |ä| ≈ 4A/dt^2 and
   |a⃛| ≈ 8A/dt^3 the fixed point is dt ≈ 8A/(η_4^2 |ȧ|) = 4e-7. No
   artificial limit is involved (`dt_limit` = dt_max), and the same
   signature appears on every other resolved group with a close companion
   (next slot: 0.32 / 0.39).
2. That binary owns 72 % of the step times (13706 of 18944; mode 0: 7098 in
   total, 53 % owned by the single 173) — `H4_step_group` 2.0e5 against
   4.1e4 (4.8x) are these c.m. steps.
3. Every step lands every AR group (`integrateGroupsOneStep`): 18944
   landings per group against 7098.
4. Inside the shorter landing intervals the AR step controller settles at a
   smaller step for the unrelated quadruple (16, 197) + (405, 334) (0.8
   away, κ = 1): real time per AR step in the first 10 / 10-99 / ≥ 100 steps
   of a landing 7.7e-9 / 3.3e-9 / 2.6e-9 (mode 0) against 7.2e-9 / 7.7e-10 /
   3.0e-10 (mode 1) — 2584 steps per landing against 835: same entry step,
   asymptote 8.4x smaller; not attributed (item 10b).
5. That quadruple takes 4.89e7 of the 6.23e7 AR steps of the first interval
   (78.5 %; 5.9e6 in mode 0); the two binaries themselves 4.9e5 each (0.8 %
   each, 26 steps per landing). Total AR steps 1.95x in the interval, wall
   time 2.2x over the run.

*Intervention* (scratch build, production code untouched; the c.m. force
evaluated at the c.m. position — point masses for singles and group centres —
with the members' neighbour lists unchanged), seed 5 to t = 0.05:

| run | c.m. steps | AR steps | time | max abs(dE/E) | transitions |
|---|---|---|---|---|---|
| mode 0, production | 41389 | 1.655e8 | 295 s | 8.93e-7 | 238 |
| mode 0, c.m. force at the c.m. | 5939 | 1.264e8 | 207 s | 1.26e-6 | 238 |
| mode 1, production | 199490 | 4.069e8 | 756 s | 3.10e-7 | 168 |
| mode 1, c.m. force at the c.m. | 14513 | 5.795e7 | 103 s | 9.03e-7 | 185 |

The chain is confirmed: with a smooth c.m. force mode 1 drops below mode 0
in cost (first interval 3499 c.m. steps against 41640, 2.62e7 against
6.23e7 AR steps, 50 s against 115 s). The diagnostic root boundary 0 (no
wide single-single pair ever merges) leaves seed 5 slow (773 s,
`H4_step_group` 1.99e5 unchanged), confirming the root rule is not involved.
Two consequences: (i) the accuracy advantage of mode 1 on this seed (3.1e-7
against 8.9e-7) disappears with the smooth c.m. force (9.0e-7) — it was the
over-resolution of the split hierarchy's outer orbit by the 5e-7 steps, not
the representation; whether the cluster median (m1/m0 0.27) behaves the same
is open (item 10c). (ii) The cost of a split hierarchy is set by the Hermite
c.m. step law, not by checkNewGroup. An earlier version of this record
attributed the cost to the candidate re-evaluation pinning the centres of
mass to the finest blocks — no such limit exists (lessons-learned
2026-12-23). Follow-up: item 10.

### 3.6 Monopole c.m. force, resolve off (2026-12-24; design record, implemented same day)

**Decision**: the Hermite layer's cross-group force is the monopole — a
group's c.m. force and a single's force from a group both use the
point-mass pair kernels on the predicted c.m. — unconditionally:
`Neighbor::need_resolve_flag` is off (groups are point masses from
formation, `addGroups`; the off-switch is `Neighbor::checkGroupResolve`,
argument-less again, idempotent in the current state). Everything the flag
feeds stays in place (the dual `index_group_resolve_`/`index_group_cm_`
lists, `writeBackResolvedGroupAndCreateJParticleList`,
`calcOneGroupMemberAccJerkNB` and the member pair kernels, the KDTree
branches, the sample `ARInteraction::calcAccPert` reference branch) —
dormant, with `checkGroupResolve` as the single reintroduction point if a
regime ever needs the member-sum. The decision went through two drafts
first: a full deletion (git stash, "monopole-deletion variant") — rejected,
the machinery is the group layer's accurate mode and would have to be
rewritten; then a tidal resolve condition (below) — rejected as redundant:
it re-decided what the switching logic had already decided.

Two facts drive the change. (i) *Self-consistency*: by the H4 switching
logic a separated system IS its c.m. — the gate boundary R_c is the
same scale that bounds the c.m. monopole's quadrupole error at a merge
(R_c^{2/3}: 5e-5 at the S–B equal-mass boundary, 2.1e-4 at B–B 3e-6),
and the gate merges when the tide grows past R_c, so a freshly merged
group's outer representation starts at that certified boundary — its H4
force should *be* the monopole; the member-sum instead feeds the
inner-orbit quadrupole into the c.m. acceleration and the fourth-order
criterion cuts the c.m. step to ≈ 8A/(η_4² |ȧ|) (§3.5 *Seed 5
diagnosed*). Scope caveat (review M1): the certificate holds in gate
scope (BTLogH, bound pair, bound side); distance-split pairs
(r_peri,o > r_crit, never gate candidates) and hyperbolic/degenerate
pairs fall to the root rule, where split only implies an environment
condition — their monopole error is the geometric (a_in/r)², not
R_c^{2/3} (measured below, the isolated record). (ii) *Code fact*: the
AR perturbation already treats group perturbers as monopoles —
`calcAccPert` reads a group perturber's `cm` and Taylor-predicts it,
never the members — so the resolved write-back has no consumer outside
the H4 resolved-force paths, and the H4 force layer is the only
inconsistent side.

**The rejected condition** (implemented for one day, then dropped): resolve
the members iff the strongest-force neighbour's tide on the root orbit
exceeds the same boundary family, `R_tide = (m_nb/m_group)(apo_root/r_nb)^3
> R_c(type, N_s)` — the exact inverse of the break-side root rule, so a
group approaching the break boundary would have its members resolved by
then. Dropped because it adds a second, weaker decision on top of the one
the switching logic already made: admission is itself the monopole
certificate (the gate, the distance check, the root rule all read the same
field), the strong-tide side is handled by break, and a flip mechanism
(bookkeeping, hysteresis arguments, brackets) was being designed to serve
an intermediate state that the two-sided switching does not need. The
`m/r²`-strongest-neighbour proxy for `m/r³` and the missing-input defaults
resolved (fresh group, degenerate orbit) were further judgment surface with
no certified consumer. (Admission wording corrected 2026-12-24 after
review: the gate merges when the tide is strong — it hands the strongly
interacting system to the AR; the certified-monopole regime is the
boundary scale itself, not a weak-field admission. Hindsight 2026-12-25:
one premise of the drop was wrong — "the strong-tide side is handled by
break". The break does fire, but the environment-blind tight-pair rule
re-forms the pair at the next check: the cycle evades it (the isolated
record below). The gap the condition would have covered is real; it is
closed at the criterion instead, item 12.)

**Flip bookkeeping** (kept for the dormant machinery): a flip sets
`initial_step_flag`, so the first step after a representation change
re-derives the step size — the same mechanism that absorbs a neighbour-list
change. No hysteresis was added: the 2020 `_kappa > 11` suppression
oscillated because its threshold did not bound the force jump; a future
condition must bound the jump it creates (a certificate at quadrupole size
does).

**Bug found in the first campaign, fixed same day** (2026-12-24): the
off-switch enabled the sample `ARInteraction::calcAccPert` else branch
(never executed since the 2020 always-resolve) — its c.m.-point reference
leaves a net residual inner force, the inner c.m. drifts in the AR's
regularized frame, and the 7-seed grid collapsed (dE 1e-2–13, dt_min
aborts at rc>=3e-7; rc=1e-7 only mildly degraded). A single-difference
bisect (off-switch + forced member-average branch) restored health in one
run (s4 3.8e-7), after four code-reading hypotheses had been eliminated
(pair-kernel asymmetry, stale member slots, KDTree ghosts, corrector
branches — all clean). Fix (final 2026-12-25): the member-average
reference is the only path; the c.m.-point branch is removed. It makes
sum_i m_i (a_i - avg) = 0 identically, keeping the inner c.m. at the AR
frame origin. Decision path: a first version removed the branch
(2026-12-24); the author asked for both branches kept and the unresolved
one fixed in place after PeTar's tidal-tensor closure (PeTar lessons
2026-10-06: both branches carried the same leak, the c.m. subtraction
must cover every branch); that version was implemented and verified
(7-seed default point: 6 identical to 3–4 digits, seed 5 a chaotic
realization 1.33×; full grid /tmp/gs_mono3, 35/35) — and removing the
residual mean makes the unresolved branch algebraically equal to the
member-average, so the author chose the single path ("simplification is
better"): one formula, no dormant flag-branch (with the flag constant,
the other branch would never run — the very pattern of this bug). The
precedent's transferable content is the invariant, not the branch
count. The restored source rebuilds to a byte-identical binary as the
/tmp/gs_mono2 grid binary (s3/s6 trajectories bitwise equal). PeTar's
`src/ar_interaction.hpp` itself runs the member-average branch
unconditionally (its flag check has been commented out since 2019-03) —
the convention mismatch was the bug signal. Lesson recorded 2026-12-24,
revised 2026-12-25 (lessons-learned, dormant-branch invariants).

**Consequences** (semantic, not bitwise — this is the one change in the
criterion-line series that alters the trajectory):

- The c.m. slot's `acc0`/`pot` become smooth external-only values — the
  root rule's `R_env` input no longer carries the inner-orbit quadrupole
  (and the member-sum's quadrupole-order tidal correction in `pot` —
  the resolved kernels skip the own group, so there was no internal
  mutual term); the formation adapter's external-only `pot` convention
  (§3.4) now matches the break-side input exactly, so formation and
  break read a consistent field.
- The AR layer: its perturbation values are monopole both before and after
  (the perturber side always read `cm`); the receiving-side reference is
  the member-average unconditionally (the flag does not enter the AR
  perturbation layer — PeTar's convention, its own flag check commented
  out since 2019-03).
- Unit-test formation/break brackets: none flipped under the change (the
  tests are decision-level and the boundary decisions shifted only at
  the quadrupole level in the cluster population; 124/124 unchanged).

**Validation** (completed 2026-12-24; record corrected after review M3/M4):
unit tests 124/124 double and MPFR (no bracket flipped — no test file
changed); the full 7-seed × 5-rc grid re-run for the monopole
re-calibration on the fixed build (below — the first grid's numbers are
the broken-build record, not a calibration); builds double/MPFR/plain/
PeTar all pass; the A/B against /tmp/gs_uni at the default — item 10c
folded in: mode 1's accuracy advantage did not survive as a cluster
median (below), consistent with over-resolution of the outer orbit
having been part of it. The seed-5 intervention bracket (103 s,
eps 9.0e-7, §3.5) was conservative on accuracy and optimistic on cost.
The transition counts match the member-sum production within ±8 (the
changed `acc0`/`pot` inputs flipped no decision beyond that).
The boundary defaults (rc_bb = 3e-6, rc_sb = 3e-7, the 2026-12-22 scan)
were calibrated under the member-sum force; under the monopole the m1
arm's error budget changes (outer-orbit resolution plus truncation), so
the scan was re-run and the defaults re-derived — item 1's monopole
re-calibration.

**Campaign results** (2026-12-24, fixed build, /tmp/gs_mono2, 35/35
complete, no anomalies, worst error 5.3e-6 at rc=1e-7 s3):

- Grid medians (m1/m0 max-|dE/E0| ratio; m0 = the 2026-12-22 legacy
  binary's member-sum arm — the ratio mixes the criterion and the force
  law, it is a population-level yardstick, not a single-difference
  A/B): 1e-7 1.398, 3e-7 0.697, 1e-6 0.415, **3e-6 0.315**, 1e-5 1.077.
  Against the member-sum-era medians (1e-6 0.31, 3e-6 0.31, 3e-7 0.35,
  1e-7 higher, 1e-5 0.40): no shift, both sides worse (3e-7 0.35→0.70,
  1e-6 0.31→0.42, 1e-5 0.40→1.08) — the monopole truncation term adds
  error on both sides of the valley rather than moving it. The 7-seed
  medians are single-seed values (s5 carries 1e-6 and 3e-6); win count
  and geometric mean favour 1e-6 (0.30, 5/7) while worst-seed error
  favours 3e-6 (1.33e-6 against 1.75e-6): the valley bottom is
  bracketed to 1e-6…3e-6 and the default rc_bb = 3e-6 is kept.
- Default 3e-6 vs the member-sum production (/tmp/gs_uni, the
  single-difference A/B): total prof 231 s against 828 s (3.6×; step
  counts corroborate: H4 group steps 13.8× down, AR steps 4.5× down on
  s5); accuracy per seed (mono/uni error ratio): s1 8.7×, s2 10.8×,
  s3 1.01, s4 1.02, s5 0.91, s6 1.29, s7 0.99 — median 1.02: the
  change buys cost, not accuracy. The two regressions stay ≤ 1.3e-6
  absolute (the monopole signature); transitions match within ±8.
  Seed 5: 201 s wall against 841 s (4.2×) with the error better
  (2.8e-7 against 3.1e-7).
- Per-seed scatter at 3e-6: s7's 5.8× of its m0 error is pre-existing
  (5.84 under the member sum); the new scatter is s1 (0.48→4.2×) and
  s2 (0.30→3.2×) — watch in the PeTar production regime (item 7).
- Isolated reproducer (review M2, the §3.5 t3/q4 hierarchy cases under
  the new force law): the split-side monopole error scales as
  (a_in/r)²|E_out/E_0| — t3/q4 at r_peri,o/r_apo,in = 32/9.5/3.2 give
  24–8768× the member-sum error, worst 5.9e-1 (forced-split t3 at 3.2);
  the merged control is unaffected. This is the expected truncation in
  the uncertified (distance-split) regime, not a coding bug. The regime
  is NOT "weak tide at large distance": r_crit is an absolute grouping
  radius unrelated to a_in, so a distance-split pair can carry a strong
  tide — t3 at ratio 3.2 has Γ ≈ 3%, four orders above R_c (the gate
  would merge if consulted; the distance rule vetoes first). And the
  monopole's quadrupole channel, (a_in/r)² of the relative force
  (r^-2, mass-ratio independent), is a separate error channel from the
  tidal one the boundary certifies ((M_o/M)(a_in/r)³, r^-3, inner-orbit
  stability): a weak tide certifies only the inner-orbit channel, never
  the outer-force one. Facts behind the decision (2026-12-25): the
  break/reform cycle is criterion-level — the unified root rule breaks
  the wide in-bucket binary and the environment-blind tight-pair rule
  re-forms it at the next check (t3 default: member-sum arm brk 5 /
  new 6, monopole arm brk 2 / new 3 over t = 0.0045 — both force laws
  cycle), and the legacy had two protection layers in this corner: the
  formation perturbation gate (`kappa_org >= 1e-2`, strongly perturbed
  candidates rejected outright, no apoapsis consideration — removed by
  the unification for the state-function symmetry) and always-resolve
  (exact forces — removed by §3.6). **Author decision (2026-12-25)**:
  the distance-split monopole truncation is recorded as a retained
  limitation of this change; closing it is item 12. Its first attempt,
  the formation-side perturbation gate, failed validation the same day
  (item 12: refused pairs integrate badly in the Hermite layer and the
  membership toggle chatters); the second attempt, the conditional
  resolve (the option weighed and set aside here), is implemented and
  validated — it closes the corner exactly (the isolated cases become
  bitwise member-sum) at a 32% cluster cost and a valley move to 1e-6;
  adopted 2026-12-25 (item 12; the driver default moves to 1e-6).
- PeTar `make -j6` passes with the shared-layer change.


## 4. Time symmetry: is the current switching strictly time-symmetric?

No. The predicate is a time-even function of its arguments (that was the
2026-10-01 unification), but the switching is not:

1. Mixed-time inputs (§2): the partner's stale state depends on its step
   history, which differs between time directions.
2. The predicate is sampled at adaptive block-step boundaries of the active
   particles, and each transition resets the step sequence. The Hermite grid
   is not palindromic and differs between representations (an isolated merged
   group has a c.m. step of up to dt_max; unmerged, the inner c.m. and the
   outer single step on the outer orbit).
3. Formation and break gates differ for ≥ 3-member groups (§2).
4. The transition map is not an involution ("how", not "when"): ds, κ
   schedule, AR step phase and Hermite steps are re-derived at each event;
   measured O(1e-3)·E_bin net injection per event (lessons 2026-09-30,
   2026-10-03).

**Why the start-OR-end rule works for the e-auto-step.** There the step grid
is fixed in s, identical in both time directions, and the refinement does not
move the grid; only the corridor-entry step pays trial + redo
(`integrateOneStepEccAutoStep`). The set of refined steps is direction-
independent by construction.

**What the same rule gives in the Hermite layer.** Take a common grid and C
the predicate, true once the pair is inside the switching surface:

| scheme | forward: group exists on | reverse: group broken at | mismatch |
|---|---|---|---|
| today (C at the end only) | [t_{n+1}, …) (C first true at t_{n+1}) | t_n (C first false) | 1 step |
| start OR end, no rollback | [t_{n+1}, …) (same) | t_{n−1} (the step ending at t_n is kept because C(t_{n+1}) is true; the step ending at t_{n−1} has C false at both ends) | 2 steps |
| start OR end + rollback at both ends | [t_n, …) (redo the step as a group from t_n) | t_n (trial group step, C false at both ends, roll back and break at t_n) | 0 on a common grid |

So the span rule without rollback shifts the mismatch rather than removing
it; with rollback it mirrors exactly — but only on a common grid. In the
Hermite layer the rollback is well-defined only when both partners share the
step (same previous time); otherwise the partner has stepped in between and
its state at the step start is gone unless every active particle's pre-step
state is kept. And the grid is not common: the singles' steps, the group
c.m. steps and the step-reset at each transition all break it. Strict time
symmetry would additionally need a time-symmetric block-step selection and an
involution transition map — both outside this plan. The measured palindrome
record agrees: after the 2026-10-01 unification the event **times** mirrored,
yet the per-event injection stayed ("criterion symmetric ≠ transition
symmetric").

**Recommended path (tiers, each gated on measurement):**

- **T1 — state-function predicate on one-time inputs** (§3.3; part of P1).
  The distance rule stays, so wide eccentric hierarchies still transition
  twice per orbit (author's decision); T1 makes every transition a
  state-function event evaluated at one time, with formation and break
  complementary at all member counts. Cost: nothing extra.
- **T2 — check cadence of merged groups** (optional): for R2 groups with
  a_o(1+e_o) > r_crit cap `info.dt_limit` at P_o/K (K ~ 30) so the break
  check samples the outer-orbit timescale, mirroring the existing
  wide-binary `dt_limit` logic. Removes the up-to-dt_max delay of the break
  side. Cost: more time-synchronization landings.
- **T3 — span rule with trial-and-rollback** (e-auto-step pattern) for the
  distance-driven transitions (all regimes), and only for partners sharing
  the step. Feasible in principle (AR `backupIntData/restoreIntData`, H4
  `integrateToTimeList`, `reverseVelocities` exist) but needs Hermite-level
  backups of the actives, redo of forces/neighbours, multi-particle
  generality. It addresses "when" only. Decide after P0a/TS6: adopt only if
  the event-time mismatch is shown to dominate the palindrome residual over
  the "how" injection.

## 5. Phases (standalone `hermite.btlogh` only)

**P0 — baselines and calibration** (PeTar Simulation Engineer, debug mode;
scripts tracked under `sample/test/`, runs launched detached with
skip-if-exists and a `commands.log`; scratch output directory). The baseline
runs use mode 0 of the new binary, after the bitwise-identity check of P1.

- P0a Palindrome/event-mirror baseline of the **current** criterion on the
  TS6 ICs (S–B and B–B chatter cases, the flyby cases of
  `sample/test/group_transition_bench.sh`, 8 cases + `--scan`). Metrics:
  |t_form − t_break| of matched events, endpoint residual of the mirrored
  initial state, energy error, events per outer orbit; κ = 1 and
  `--dt-max-power 8` configurations (lessons recipe).
- P0b Calibration of R_c in the H4 configuration (TS2/TS3 grids plus
  TS4 g–h): slowdown on with `--slowdown-ref` 1e-6 and 1e-4 and an explicit
  `--slowdown-timescale-max` (its default is time-end — lessons 2026-10-03);
  cap-free Hermite (x = ∞); N_s = 256 for B–B; (R, e_o) at fixed r_peri,o;
  small (2+1)+1 and (2+2)+1 grids. Deliverable: table
  R_c(type, N_s, x, κ on/off, e_o) with the crossing brackets.
- P0c Legacy cluster baseline: the TS7 ICs in mode 0 with the audit on →
  baseline energy error at the decision times, cost and switching counts;
  census of the hierarchies that reach d ≤ r_crit (type, R) to confirm the
  benchmark exercises both sides of the crossing.

**P1 — criterion v1 and e-auto-step wiring** (conductor): §3.1–3.4 in mode 1
behind the option, mode 0 default; options, trace and audit; the three
e-auto-step options of `sample/AR/ar.cxx` in `hermite.cxx` (author's
decision 2026-12-17; the method is what makes merged BTLogH groups
competitive in KL cycles); TS1 unit tests; regression: mode 0 bitwise
identical to the pre-change binary on the four Hermite targets
(`binary_logh.sh`, `fewbody_hermite.sh`, `triple_*` samples, the bench, the
HANDOFF LogH-inert check).
Executed 2026-12-17 (v1): gate, unified break-side slowdown test, one-time
partner state, options, edge-triggered veto trace, audit, e-auto-step options;
mode 0 bitwise identical to HEAD on 8 cases (rerun after the review
fixes); unit test 128/128 (double and MPFR variants);
`group_transition_bench.sh` 8/8; PeTar compiles; `hermite.mpfrc` builds and runs
again (qualified `std::sqrt`/`std::abs` on `Float` → unqualified, bit-identical
for double). Review (PeTar Reviewer): no
code defect in mode 0 or the gate; its should-fix items are folded into §6.
Trace, audit and force override were removed on 2026-12-21 (§3.4).

**P2 — criterion correctness** (Engineer runs; Reviewer verdict): TS2–TS6
with the P0b table; adjust the table and re-run the affected grids if TS2/TS3
do not reproduce the paper's brackets.
Executed 2026-12-17 together with P0b (isolated campaign, ~1400 runs; the first
campaign with the root slowdown factor t_end/P_out was superseded — lessons
2026-12-17). Table v1 reproduced the paper's brackets at N_s = 32 (S–B
(2.7e-7, 9e-7), B–B (9e-4, 2.7e-3)) and for B–B at N_s = 128 ((2.7e-6, 9e-6),
merged floor 2.4e-9), with the paper's anchor errors within a factor 3 (top
cell split 5.9e-5 against 6e-5); it failed for S–B at N_s = 64 / 128 (crossing
one cell higher) and for eccentric outer orbits (crossing ×50 / ×3 / ×3
higher) → table v1.1 (§3.2; mechanism and values in
`legacy_group_criteria_notes.md`, gate section). Re-run of every auto run whose
decision can change: decision = table in all runs, ε_auto ≤ 2 min(ε_split,
ε_merge) in every standard cell except the noisy B–B row at N_s = 64; secondary
knobs (perturber mass, inner mass ratio, e_in, coupled B–B): auto merges and
is 1.1× … 1e5 better than split; KL quadruple: auto splits (6.4e-10 against
0.14; the e-auto-step does not rescue the merged KL in the driver, 0.16);
slowdown on leaves the crossings unchanged; K_enc sweep 24/24 rows consistent;
unstable triple and quintuple bitwise identical in both modes; chatter: the
gate removes the sub-crossing transitions (ts6a at N_s = 32, ts6b: 10 → 0
formations at the error of the split representation), palindrome event times
mirror as in mode 0 (mirror error ~3e-5, endpoint residuals equal). Mode 0 of
the v1.1 binary bitwise identical to the v1 binary on 10 isolated cases; unit
test 139/139 (double and MPFR). The B–B columns were then measured the same
way (table v1.2): the N_s = 64 crossing sits at (2.7e-5, 9e-5) in a
three-realization replicate grid — one cell above the paper's entry, the
single-realization grid being non-monotonic inside the adjacent cells — and
eccentric outer orbits move the B–B crossing ×10 / ×10 / ×3.1 from e_o = 0.3
(e_o = 0.2 unchanged) → B–B e_o factor and the `--group-switch-eo-g-bb*`
options. Re-run of every auto run whose decision can change (86 runs; 1503
runs in the v1.2 campaign, 38 grids): decision = table in every grid,
ε_auto ≤ 2 min(ε_split, ε_merge) in every standard cell except two
boundary cells of single-realization grids and the cap-free rows (controller,
§3.2); mode 0 of the v1.2 binary bitwise identical to the v1 binary on 4
cases; unit test 146/146 (double and MPFR).

**P3 — cluster benchmark** (Engineer; Reviewer): TS7 main matrix, then the
secondary sets; verdict on accuracy, cost and switching against mode 0.
Executed in part 2026-12-17/18 (IC generator v3, 7 seeds, t_end = 60, quiet v1.2
build; `/tmp/gs_bench_ts7v3`): **fail for table v1.2 — default not flipped.**
Wall time to t = 1 (seed 2): distance rule 140 s, forced merge 166 s, gate 722 s,
forced split 743 s; the split candidates' centres of mass resolve the outer
orbit with Hermite steps (`H4_step_group` 73×, `H4_force_single` 24×,
`AR_step_tsyn` 22×) and restart their AR integration at every landing (1.1e6
controller interventions in 0.3 time units, all within 5 steps after a
restart). Energy error at equal output times: 20–1700× the distance rule in 4
of the 5 comparable seeds (seed 6 t = 1: 6.3e-5 against 3.7e-8; seed 7: 4.2e-4
against 9.3e-7); transitions themselves are clean in both modes (jump ≤ 5e-9).
The distance rule has its own failures in the same runs: `adaptive ds below
time resolution` aborts at the default `-e` in 4 of 7 seeds by t ≤ 7 (recovery
pairs at `-e 1e-8`), percent-level errors in two seeds, and 8.8e4 controller
interventions per 0.3 time units on the merged hierarchical groups — the same
limit cycle that gives 1e-2 … 0.5 in isolated long blocks, diluted in the
cluster by the binding-energy/total-energy ratio. The gate runs were stopped at
t ≤ 8 (partial output kept); the distance-rule baseline continues to t = 60.

**P4 — time-symmetry decision**: T2/T3 go/no-go from P0a and TS6.

**P5 — docs and release** (conductor): reference note for the implemented
mechanism (this plan keeps open items and pointers only), skill assets
(option table, binary-scenario map, HANDOFF), lessons, `release.note`,
`VERSION` — each commit with the author's explicit confirmation.

**Deferred — PeTar migration** (§9): opens only after P2 and P3 pass and the
author signs off (§10, item 7).

## 6. Test design

(Mode-0 bitwise anchors are retired by the 2026-12-23 unification, §3.5: the
legacy side is a pre-unification binary; the TS records below keep their
pre-unification wording.)

Conventions for all tests:

- Driver `hermite.btlogh` with `--g-func 1`. Inputs come from a tracked
  generator, never from `~/localdata`: `sample/test/group_switch_bench.py gen`
  (isolated hierarchies from orbital elements with the Kepler → Cartesian
  mapping of `COMM::Binary::orbitToParticle`; cluster ICs with fixed seeds
  via `... bench.py cluster`).
  Generator self-check: P_in = 1.99e-4 for a = 1e-3, m = 0.9 + 0.1, and
  q = r_apo,in (m₃/(M₁₂ R))^{1/3} (q = 0.424 ↔ R = 9.0e-8, 0.0913 ↔ 9.0e-6,
  6.3e-3 ↔ 2.74e-2).
- Runner and analysis: `sample/test/group_switch_bench.py run` (pattern of
  `group_transition_bench.sh`: case list, skip-if-exists, `commands.log`,
  detached launch) and `sample/test/group_switch_bench.py summarize` on
  `sdar.HermiteData` after the stdout pre-filter (SKILL "Hermite Output:
  Pre-Filtering Required"; physical time = `Time + Time_offset`;
  `--print-width ≥ 28`). The four tool files of the former layout
  (ic / cluster_ic / bench.sh / analyze) were merged into this one tool
  2026-12-22, byte-identical outputs on every subcommand.
- ε = max |ΔE/E₀| over the run, cross-checked against an energy recomputed
  from the printed states with rows at r < 0.5 a excluded (NOTES §18.5).
- Isolated systems: `-t 10 P_o`, about 200 outputs per run, `--slowdown-ref 1e-60`
  (κ = 1), `--dt-max-power` = largest power of two ≤ P_min/3 (2^-14 at the
  base inner binary), `-e 1e-4`, `--r-group` = 1.25 r_apo,o (the legacy rule
  merges the whole system: representation "merge"), `--r-neighbor-over-group 100`
  (one perturber, no cost).
- `--slowdown-timescale-max P_o/2` in every isolated run (2026-12-17): the root
  of an unperturbed multi-member group otherwise gets the slowdown factor
  timescale_max/P_o regardless of `--slowdown-ref` (`SlowDown::calcSlowDownFactor`,
  `pert_out == 0` branch; the driver default timescale maximum is time-end),
  which dilates the whole group — a merged run lived about one outer orbit
  instead of ten and the KL-type cases showed no secular evolution. The AR driver
  keeps the root factor at 1 by itself.
- Representation under test: legacy ("merge"), forced split (`--group-switch 1
  --group-switch-rc-sb 1e30 --group-switch-rc-bb 1e30`, bitwise the former
  `--group-switch-r2 2`) and auto at fixed r_group, r_neighbor and acc₀
  offset (matched control — an r_group sweep changes the Hermite step
  controller too).

### 6.1 TS1 — unit tests of the gate (`sample/test/group_switch_test.cxx`; executed
2026-12-17 with the v1.2 table; 170 checks 2026-12-20 after the
eccentricity-factor default was retracted to 1; 137 checks 2026-12-21 after the
diagnostics were removed — the audit section and the override checks are gone,
S3 shows the gate on crossing candidates through the boundary and a light
perturber; 143 checks 2026-12-22 after the criterion moved onto the tree nodes
(S9 rewritten for the per-level cascade, two checks added; double and MPFR
143/143, and mode 0 and mode 1 bitwise identical to the previous build on the
seed-6 cluster window); 144 checks 2026-12-22 after the rc_bb default moved to
the production scan value 3e-6 (S2 bracket re-centred around it, S10 boundary
values updated; double and MPFR 144/144)

- R_min, r_peri,o and the type against analytic values for the paper's base
  triple and quadruple.
- Complementarity: for 2-, 3- and 4-member trees the formation decision on
  (A, B) equals the break decision on the merged tree over sweeps of d, e_o
  and m₃ (the gate does not depend on d).
- Tidal gate: R_min against the analytic value for the paper's base triple
  binary of each component; penetrating candidates gated like hierarchical
  ones; S–B / B–B / higher typing from tree shapes; mode 1 never merges what
  mode 0 splits.
- Tidal gate end-to-end (driver level): an initial triple with R < R_c is
  split at the first adjust in mode 1 and kept in mode 0; a binary and a
  single within r_crit merge in mode 1 when R > R_c and stay apart when
  R < R_c.
- Time-evenness: same decision after negating all velocities (jerk included).
- κ gate: passes with no external field (pot = 0), acts with one; a pair
  accepted at r_crit passes everywhere inside the sphere at a fixed external
  field (Π_in grows inwards).
- Threshold: the power law in N_s (clamped at N_s = 1); N_s = 32/ds_scale.

### 6.2 TS2 — S–B tidal grid (paper §4.4, first column)

IC: m₁ = 0.9, m₂ = 0.1, a_in = 1e-3, e_in = 0.9; m₃ = 1 on a circular orbit;
q from R on the 1–3–9 grid 9e-10 … 2.7e-2 (16 cells); all orbits at
apocenter. Matrix: × N_s ∈ {32, 64, 128} (`--ds-scale 1, 0.5, 0.25`) ×
× representation ∈ {split, merge, auto}. Checks per cell:
1. reproduction — ε_split and ε_merge within ×3 of the paper's ε_H4 and
   ε_BT, and ε_split/ε_merge crosses 1 inside the paper's bracket
   (2.7e-7–9e-7) at each N_s. A merged group inside the Hermite driver lands
   on every c.m. block step (dt_max = 0.31 P_in here), so ε_merge carries a
   landing overhead the paper's AR-driver runs did not have; if it exceeds
   ×3, first compare ε_merge with the AR driver on the same IC to separate
   the landing error from the representation error;
2. decision — the auto run reproduces bitwise the forced representation it
   decided on, merge above and split below `R_c` (48 cells; decided from the
   trace until 2026-12-21, since from the equality with the forced runs);
3. accuracy — ε_auto ≤ 2·min(ε_split, ε_merge) in every cell.

### 6.3 TS3 — B–B tidal grid

Two identical binaries (0.9 + 0.1, a = 1e-3, e = 0.9) on a circular orbit;
same grid, N_s and checks, with the B–B brackets (S32 9e-4–2.7e-3,
S64 9e-6–2.7e-5, S128 2.7e-6–9e-6).

Executed 2026-12-17 under the paper-cap convention only (tables in
`docs/legacy_group_criteria_notes.md`); the same grids at dt_max = 8 P_out
(`GS_BLOCK_POUT=8`, `-e 1e-10`, N_s = 32, 2026-12-18) give the reversed
comparison recorded in open item 1 (§10) — they are diagnostics of item 1,
not a validation of the v1.2 table.

### 6.4 TS4 — secondary knobs (S32 and S128)

R fixed at 9e-6 (triple) / 9e-5 (quadruple) unless stated; auto vs split vs
merge, reported, with the auto-decision check of TS2. (a) m₃ ∈ {0.1, 1, 10,
100} with q ∝ m₃^{1/3}; (b) inner mass ratio 9:1, 8:2, 5:5; (c) e_o ∈ {0,
0.3, 0.6, 0.9} at fixed q; (d) e_in ∈ {0, 0.9, 0.99}; (e) strongly coupled
B–B of §4.2.1 (r_peri,o = 3.3 r_apo,in, e_o = 0.3): auto must merge and stay
within 2× of ε_merge; (f) KL quadruple of §4.2.2 at S128 (R₁ ≈ 4.4e-5, e_o =
0.5, i = 90°), auto with and without `--ecc-auto-step 8`: without it the
merge is the worse representation (≈ 2.9e-4 vs split 4.8e-8), with it
≈ 1.4e-7 — and evidence that the option fires in the driver (`AR_step`
differs from the run without it; the sample triple never arms it, inner
  e = 0.78 < 0.99); the e-auto-step variant is the forced merge (`merge_eas`):
  the gate splits this case (R_min = 4.4e-6 is the heavy binary's value, R₁ of
  the light binary is 4.4e-5), so an "auto with e-auto-step" run would equal
  the split run; (i) e-auto-step with slowdown on (author's request 2026-12-17):
the slowdown test system of §4.4 (κ_ref = 1e-6, one t_KL) with
`--ecc-auto-step 8` at S32/64 (S128 needs ~12 h per run in the Hermite driver;
no slowdown-off run: ~1e9 AR steps per run) against H4-SD6 and the
BTLogH-SD6 values of the paper — the combination was never measured; (g) slowdown
on (`--slowdown-ref` 1e-6 and 1e-4, explicit timescale max) on the TS2/TS3
grids → the κ > 1 brackets; (h) cap-free Hermite (`--dt-max-power` such that
only the criterion limits) → the x = ∞ row.

### 6.5 TS5 — regime boundary and regression

(a) Pericenter / inner-apocenter sweep, q/r_apo,in = 1 … 6 (case names
`ts5a_kenc_*`): penetrating (q ≤ r_apo,in) and hierarchical candidates are gated
alike since the K_enc withdrawal; R = (r_apo,in/q)³ is far above the boundary in
every row, so auto ≡ legacy in all cells and differs from the forced split
(confirmed on a production-flag build, 2026-12-21). (b) Unstable triple and quintuple of §4.5 (ICs
from the generator): the isolated triple is bitwise identical in both modes
(no external field, the slowdown gate always passes); the quintuple may
differ — with other bodies present, the break-side slowdown gate (now applied
to ≥ 3-member groups) can split a wide group that mode 0 kept on distance
alone — so compare within gates and report the first differing row. (c) `group_transition_bench.sh`: identical in mode 0,
reported in mode 1. (d) Mode 0 against the pre-change binary: bitwise
identical on the smoke scripts and the LogH-inert check.

### 6.6 TS6 — transitions and time symmetry

The distance rule stays, so the tiers of §4 are measured on the chatter
systems:

(a) S–B chatter above the crossing: R = 9e-6 (q = 9.1e-4), e_o = 0.9
(r_apo,o = 1.7e-2), r_crit = 2.4e-3, κ = 1 — both modes merge inside r_crit
and split outside: two transitions per outer orbit; the per-orbit energy
error growth, |t_form − t_break| of matched events and the endpoint residual
are the baseline for T2/T3. (b) Chatter removed by the gate: S–B with
a_in = 2e-6 (r_apo,in = 3.8e-6), q = 1e-3, e_o = 0.9, same r_crit (R = 5.5e-8
< 3e-7), and B–B with r_apo,i = 1.9e-3, q = 9.1e-4, e_o = 0.9 at N_s = 32
(R₁ = 9e-6 < 1.6e-3): mode 0 gives two transitions per orbit, mode 1 none,
with the error of ε_split. (c) Palindrome (`--reverse-at` at an output
boundary, `--dt-max-power 8`) on (a): event-time mirror and endpoint
residual, mode 0 vs mode 1 — pass if mode 1 is not worse. (d) Threshold
crossing: ICs straddling R_c (and the KL quadruple whose r_apo,in changes
over the cycle): the gate flips the decision once and introduces no extra
transition near the threshold.

### 6.7 TS7 — small cluster with primordial binaries (N < 1000)

**IC** (`sample/test/group_switch_bench.py cluster`, seeds tracked):

- Plummer sphere in virial equilibrium, G = 1, M = 1, N-body units
  (E = −1/4, t_cr ≈ 2.8); N = 500, equal masses (author's decision
  2026-12-17: no N variation). Optional set B: power-law mass function
  0.2–10 (r_group is mass-scaled by `setRGroupAndNeighbor`).
- Primordial binaries for 10% of the stars: thermal e truncated at 0.9, a
  log-uniform over a_h/10 … 3 a_h with a_h = 2G⟨m⟩/(3σ²) ≈ 8e-3 at N = 500
  (σ² = 1/6), so the population straddles the hard/soft boundary; r_group
  = 1e-3 keeps the R0 binaries ≥ 10× harder than a_h.
- Primordial hierarchies around a fraction f_hier of the binaries (0.4):
  every third one single–binary (a star joins the binary), the others
  binary–binary; prograde coplanar, e_o ∈ [0, 0.5] ([0.2, 0.5] for
  single–binary, a remnant of the eccentricity factor of the table version). They are
  candidates of the criterion by construction: outer pericenter
  q_o = (0.3 … 0.5) r_group (log-uniform; apocenter inside r_crit, no
  distance-rule churn) and pericenter / inner-apocenter ratio
  f = q_o / r_apo,in log-uniform around the boundary of the type —
  20 … 45 for single–binary (R = 0.5 f⁻³ = 6e-5 … 1e-5, chosen around the
  eccentricity boundary 1.5e-5 of the table version; with the paper boundary
  3e-7 the whole window lies above it, so these candidates all merge unless
  the window is re-centred — open with item 1),
  3.05 … 7 for binary–binary (R = f⁻³ = 3.5e-2 … 3e-3 around 1.6e-3; the
  two inner binaries share the eccentricity and are 0.7 … 1 times as wide
  as each other, so that R_min = f⁻³ ρ³ spans both sides — the tide on the
  tightest binary sets R_min, a much tighter second binary puts every
  candidate below the boundary) — with the inner semi-major axes following
  from f (a_in = q_o/(f(1+e_in)), clamped to 2e-6 … 1e-4). Census over
  7 seeds under the table version: 18 single–binary candidates (13 merge /
  5 split), 45 binary–binary (21 / 24); under the paper boundary all
  single–binary candidates merge. The first design (a_in 3e-5 … 1e-4, f = 2.5 … 60, e_o ∈ [0, 0.5])
  left only candidates with R ≥ 2.7e-4, all above the single–binary boundary
  (lessons 2026-12-17).
- Hermite input: `N`, particle lines (`mass x y z vx vy vz 0`), then the
  group line listing only the binaries with apo ≤ r_group (R0); the
  hierarchies are not pre-merged — the criterion must assemble them.

**Run matrix** (matched control: same IC and options, only `--group-switch`
differs): `--r-group 1e-3`, `--r-neighbor-over-group 40` (r_neighbor = 0.04,
≈ 0.02 stars inside at the N = 500 Plummer centre), `--dt-max-power 7`,
`--slowdown-ref 1e-6`, `--slowdown-timescale-max 4 dt_max`, `-t 60`
(≈ 21 t_cr; 100 in the first campaign, whose tight hierarchy binaries made
the runs 3–4 h).

- main: N = 500, 7 seeds, N_s = 32, mode 0 vs 1; timing runs with a build
  without `AR_COLLECT_DS_MODIFY_INFO` (that debug flag's unbuffered warning
  output took a third of the wall time) and without `ADJUST_GROUP_DEBUG`
  (that macro's `geidCalcEtotTrue` writes the group members back at every
  group change, so such builds follow a different trajectory from the first
  block on — lessons 2026-12-21; the runs of this matrix before that date
  used debug builds); seeds
  whose default-e runs hit the pre-existing `adaptive ds below time
  resolution` abort are repeated as `-e 1e-8` matched pairs;
- secondary: set B; N_s = 128; `--slowdown-ref 1e-4`; `--ecc-auto-step 8`;
  forced controls (boundary `1e-30` / `1e30`, bitwise the former
  `--group-switch-r2 1|2`) on one seed.

**Metrics** (per run, from the log): accuracy — the energy error of the
output-time series (maximum, final value, growth); until 2026-12-21 the
transition audit was available (`GSA:` lines: ε before and after every
transition of a group with ≥ 3 members; median, 90th percentile and maximum
of ε_before, its time series and the per-transition jump ε_after − ε_before
by kind, merge/split × S–B/B–B) and gave the attribution recorded in open
item 1a (break + re-form purity ≤ 4.4e-16 in 3700 events);
`Large_energy_error` lines and `--n-step-max` hits as context; cost —
`prof_tot[s]`, `prof_AR[s]`, `prof_H4_single[s]`, `prof_H4_group[s]`,
`prof_adjust[s]`, `prof_init[s]`, `H4_step_single/group`, `AR_step`,
`AR_step_tsyn` (synchronization share), `H4_force_*`; switching —
`break_group`, `new_group`, `merge_group`, transitions per unit time of
≥ 3-member groups; structure — number and (a, e) distribution of binaries and
hierarchies at the end from the printed snapshots.

**Analysis and pass criteria** (author's decisions 2026-12-17: error is the
core, efficiency must not regress, switching frequency is reported only):

- paired per seed (same IC, only `--group-switch` differs); the runs
  decorrelate after a few crossing times, so the comparison is statistical
  over the 5 seeds, and the first t_cr allows a trajectory-level check.
- accuracy (core): the energy error of mode 1 is not worse than that of
  mode 0 — maximum and final |dE/E0| over the output times (until
  2026-12-21: the error at the decision times, median / 90th percentile /
  maximum of ε_before and the per-transition jump by kind).
- efficiency: median wall time of mode 1 ≤ 1.1× mode 0 (about the same or
  not slower), measured in runs of the same seeds without diagnostics (each
  audited event of the former audit variants cost two O(N²) energy sums);
  `AR_step`, `AR_step_tsyn` and the profile columns reported. Count one-step
  form→break pairs (pairwise chaining: a third object joining a growing
  candidate is gated against its original partner only).
- switching: `break_group`/`new_group` reported, no pass/fail.
- sanity (loose, N = 500 fluctuates): both modes complete without
  step-limit aborts; the IC census (`group_switch_bench.py cluster`) shows
  candidates on both sides of R_c.

## 7. Validation matrix

| test | layer | pass criterion |
|---|---|---|
| TS1 | unit | all cases |
| mode 0 | regression | bitwise identical (smoke scripts, bench, LogH-inert) |
| TS2, TS3 | criterion | reproduction within ×3; crossing inside the bracket; decision = table; ε_auto ≤ 2·min |
| TS4 | criterion | reported; KL and slowdown-on cases set the e-auto-step defaults (§10.3) |
| TS5 | regime boundary | mode 1 ≡ mode 0 outside the gate's scope; unstable cases bitwise identical |
| TS6 | symmetry | gate removes sub-crossing chatter; palindrome not worse than mode 0 |
| TS7 | cluster | error at the decision times not worse; wall time ≤ 1.1×; both complete |

## 8. Risks

- The thresholds come from κ = 1 runs with a P_min/3 cap and one perturber;
  a cluster run has slowdown on, one global dt_max and many perturbers.
  Mis-assignment up to ~1 dex in R until P0b and TS4 g–h are done — hence
  mode 0 default.
- The distance rule stays: wide eccentric hierarchies above the crossing
  still transition twice per outer orbit in both modes; their cost and error
  are unchanged until the tiers of §4 act (TS6 measures them).
- KL-driven eccentricity bursts put inclined B–B systems on the H4 side of
  the tabulated crossing (§4.2.2: R₁ ≈ 4.4e-5, H4 better by 6000× at S128);
  with the e-auto-step wired into the driver the merged run reaches 1.4e-7,
  but its interplay with slowdown is unmeasured (TS4 i).
- R oscillates within an inner orbit by ~(a_in/r_o)² and over a KL cycle by
  (1+e_in)³ ≤ 8: systems sitting on R_c may switch once per KL cycle.
- Unifying the ≥ 3-member break gate changes the behaviour of existing wide
  groups (they can now break by predicate, not only by distance): the bench
  and the sample scripts are the regression set.
- Merging B–B at N_s = 32 below R_c costs up to 1e6 in error (floor 1e-5 vs
  1e-11); the cluster test is where this would show.
- Cluster chaos makes the comparison statistical, and a few very tight
  binaries can dominate the AR cost in both modes: read the profile columns,
  not the total alone.

## 9. Deferred phase: PeTar migration

Opens after P2 and P3 pass and the author signs off. Inputs collected while
scoping (kept here so they are not lost):

- Why the distance rule stays (author, 2026-12-17): a member beyond r_in
  leaves the changeover region, so the split is mandatory there as well.
- Domain: PeTar defaults r_group to 0.8 r_in and asserts
  r_search_group ≤ r_in; hierarchies with r_peri,o > r_in live in the tree +
  tidal-tensor channel, which the paper did not test. A sticky R2 group needs
  a break-side d-limit beyond r_crit and detection beyond r_group at step
  boundaries (persistent groups across hard steps, or a per-group search
  radius r_apo,in(M_other/(M_comp R_c))^{1/3}) — an architecture decision.
- Hermite cap: PeTar has no P_in/3 cap (dt_max = dt_soft): calibrate R_c for
  criterion-limited Hermite, or add a per-group cap via `info.dt_limit`.
- Monopole risk (2026-12-24, review S5): §3.6 activates PeTar's
  changeover-weighted c.m. kernels (`src/hermite_interaction.hpp` ~L308:
  `kp` uses the c.m.'s changeover while `k`/`kdot` use the single's — a
  pot-only asymmetry against the mirror kernel at ~L249;
  `src/ar_interaction.hpp` ~L473 has a dangling commented-out flag check;
  `src/hard.hpp` ~L1780 now counts c.m. distances). Go/no-go: an A/B with
  the momentum monitor and energy (softening on and off) must pass before
  the sync; the isolated-hierarchy truncation (§3.6 M2) and the s1/s2
  cluster signature are the acceptance numbers to watch.
- PeTar re-applies the distance rule at every global step
  (`adjustGroups(true)`); tidal tensor vs merged groups wider than r_group;
  BSE interrupts with longer-lived merged groups; `--ar-group-switch …`
  options; validation by extending T3, the functional smoke and a cluster
  comparison. An energy diagnostic called inside an adjust must skip events
  with pending interrupt credit (`sd_kick_credit_pending`): the energy call
  would drain it before the break accounting drops it unsubtracted (found
  with the former transition audit).

## 10. Open items

The decisions of 2026-12-17 are folded into §3 (distance rule kept, unified
break gate, legacy κ input), §4 (staged tiers), §5 (e-auto-step wiring, P0
after the build), §6 (N = 500 only, error at the decision times as the core
metric, efficiency not slower, loose sanity) and §9 (PeTar deferred).
Remaining:

1. **Recalibration in the production regime** (opens the loop again): the
   paper-cap convention (`dt_max = P_min/3`, `-e 1e-4`) re-starts the AR
   integrator every 0.3 P_in and measures restart noise; with
   `GS_BLOCK_POUT=8` (dt_max = 8 P_out, 80 P_out, `-e 1e-10`, N_s = 32,
   diagnostic `/tmp/gs_bench_iso_lb10`, summary `/tmp/gs_lb10.md`) the
   picture reverses — max |dE/E0| over the run, split / merged: S–B
   (circular) 4.1e-7 … 7.6e-5 / 1.4e-8 … 1.5e-7, merged more accurate by
   30–1000× in every cell except R = 2.7e-6 (equal) and unusable from
   R = 2.7e-3 (time runaway, item 1a); S–B e_o = 0.3 / 0.6 / 0.9:
   3.2e-5 … 4.3e-5 / 1.5e-7 … 8.7e-7, merged better by 40–300×; S–B with
   circular inner orbits (e_in = 0, one case): 6.0e-9 / 9.7e-8, split better
   by 16×; B–B (circular) 3.1e-7 … 1.2e-3 / 1.1e-6 … 8.9e-5, split better
   by 3.6–240× up to R = 2.7e-6, merged better by 5× at 9e-5, merged
   unusable in the other cells; B–B e_o = 0.5: split 1.1e-5 … 2.1e-3, merged
   unusable everywhere. The merged side also depends on the tolerance
   (1e-2 … 0.5 at 1e-4, 2e-5 … 3e-4 at 1e-8, 1e-8 … 1e-7 at 1e-10, at
   2.6e5 … 1.6e6 interventions) while the split side does not (e_in = 0.9
   4e-5 … 7e-3 raw, e_in = 0 3.3e-7, no interventions); the split
   representation is 6–50× faster in isolation and 5× slower in the
   cluster. Needed: an e_in dimension and a cost term in the criterion (the
   split representation pays O(N) force per outer-orbit step in a cluster),
   and item 1a first — the merged branch cannot be calibrated while its
   runs leave the time grid. Any bias near the crossing: towards merging.
   Post-fix confirmation (2026-12-20, ts7v4, after the abort fix `c61cdc9`):
   clean re-run, 7 seeds x m0/m1 at the default `-e`, t = 0.5,
   single-threaded — 14/14 complete, no abort; the reversal stands:
   max |dE/E0| over the window is 2x … 1e4x larger in m1 (m1 1.4e-4 …
   3.4e-4 against m0 1e-8 … 8.2e-5; seeds 1, 5, 6 the worst), m1 1–10x
   slower (30–168 s against 14–108 s). The verdict was not an artifact of
   the aborts; the error levels sit at the controller-event scale (item 1a),
   so the comparison still measures landing-frequency x controller noise,
   not representation quality. Resolved (2026-12-20, later): the m1 excess
   is the split representation's monopole error (attribution in item 1a)
   and its driver was the v1.1 eccentricity multiplier — the default is
   retracted to 1 (the paper's R-only criterion); with it the same window
   gives max |dE/E0| 1.0e-6 … 1.9e-5 in 6/7 seeds (bitwise the runtime
   eo = 1 validation), the transition count drops to the m0 level (655
   against 651 at seed 6, 1082 with the v1.1 default), and seed 2 stays at
   2.2e-4 (a separate eta-dependent Hermite-side mechanism). The
   recalibration of the remaining T entries in the production regime stays
   open.
   Regime split of the mechanism (2026-12-21, production-flag builds, 7 seeds,
   t = 0.5): the m0/m1 gap is dominated at the cluster's R range (B–B around
   1e-3) by the split representation's step-invariant error — the cluster eta
   scan improves m1 only weakly and saturating (seed 3 m1: 1.9e-5 at eta 0.1,
   7.0e-6 at 0.01, 4.7e-6 at 0.0025, while m0 drops 4.2e-7 -> 6.2e-8), like
   the quadruple invariance (eta, slowdown cap, dt_max leave 2.55e-4
   unchanged); the step-dependent part dominates instead at small R (long-block
   bottom cells 4.1e-7 against the paper cap's 1.4e-10). With the B–B boundary
   at 1e-5 instead of the paper's 1.6e-3 the two worst seeds return exactly to
   the m0 numbers (error and transition counts). The recalibration must run
   under the production stepper; the recalibrated boundary is expected to be
   weakly eta-dependent at the B–B range.
   Boundary scan (2026-12-22, production flag build, default eta, t = 0.05,
   7 seeds, B–B window re-centred to R 1e-7 … 5e-5; IC generator
   `sample/test/group_switch_bench.py cluster --f-outer-bb 21 215 --f-hier 0.2`
   (N = 500), driver flags as the seed-6 cluster smoke with `-t 0.05 -o 6`,
   single-threaded): the U-shape minimum sits
   at rc_bb ~ 3e-6 — median m1/m0 error ratio 0.27 (bb1e-6 0.31, bb3e-7 0.35,
   bb1e-5 0.40; the paper value 1.6e-3 over-splits, see the t = 0.5 comparison
   above), worst-seed error 1.0e-6 against m0's 1.65e-6, group transitions 946
   against 1115. Default rc_bb = 3e-6 applied 2026-12-22 (bracketed
   1e-6 … 1e-5; `HermiteManager` constructor and the driver IOParams), pending
   the longer-t confirmation before the mode-default flip; the S–B
   default stays 3e-7 (the scan population's S–B candidates all lie above it;
   the long-block data put the production S–B crossing below the grid). The
   scan used the pre-refactor build; the per-node refactor is bitwise
   decision-identical on this S–B/B–B population, so the values carry over.
   Validation of the 2026-12-22 struct removal (same session): mode 1 with
   the old boundary `--group-switch-rc-bb 1.6e-3` is bitwise identical to the
   pre-removal build on the seed-6 window, mode 0 likewise, and mode 1 at the
   new default is bitwise identical to the scan's bb3e-6 seed-6 run (the
   out.log profile columns `prof_*[s]` are wall-clock fields embedded in every
   data row and must be stripped before any bitwise comparison -- see
   lessons-learned 2026-12-22); the gate call stream (5.5M calls, print-
   instrumented copies) agrees call by call.
   Monopole re-calibration (2026-12-24, §3.6 makes it mandatory): the
   2026-12-22 U-valley was measured with the member-sum c.m. force, and
   neither term of its balance carries over. The grouping benefit is
   unchanged (the inner orbit is AR-integrated either way — that is what
   the 0.27 median ratio measured), but the m1 arm's error budget gains
   the monopole truncation term, certified at R_c^{2/3} at the gate and
   growing with rc (the seed-5 intervention bracket at the default: eps
   9.0e-7 against the production 3.1e-7 — the over-resolved outer orbit
   was buying accuracy), and the H4 c.m. steps settle at the outer-orbit
   requirement instead of the wobble-driven ~5e-7 (seed 5: 727 s →
   103 s at the same default). The criterion inputs changed semantics as
   well (the c.m. slot's acc0/pot are smooth external-only values now,
   matching the formation convention — the effective boundary position
   shifts at the quadrupole level). The m0 arm is unaffected (mode 0 has
   no groups; its numbers carry over bitwise). Re-run the scan
   population under the monopole build — the m1 arm on the rc grid
   (B–B window plus S–B cells), m0 as the baseline — and re-derive the
   defaults rc_bb/rc_sb; the expectation is the valley shifts to
   smaller rc and/or flattens towards ratio ~1 (the truncation term
   grows with rc while the grouping benefit does not). The §3.6 A/B at
   the current default is this scan's first point. The 2026-12-24 first
   grid ran on the broken build (the §3.6 calcAccPert bug) — its numbers
   are void for calibration; re-run on the fixed build.
   Scan executed (2026-12-24, fixed build, /tmp/gs_mono2): the valley
   does NOT shift — the median ratio is minimal at rc_bb = 3e-6 (0.315
   against the member-sum-era 0.31) but both flanks worsened (3e-7
   0.35→0.70, 1e-6 0.31→0.42, 1e-5 0.40→1.08): the truncation term
   adds error on both sides rather than moving the valley. With the
   medians being single-seed values, the valley bottom is bracketed to
   1e-6…3e-6 (win count and geometric mean favour 1e-6, worst-seed
   error favours 3e-6) — the rc_bb default is kept at 3e-6. The m0 arm
   is the legacy binary's member-sum run, so m1/m0 mixes the criterion
   and the force law (population yardstick, not single-difference). The
   recalibration remainder: the rc_sb cells, the production-regime T
   entries (t = 0.5), and the isolated-reproducer decision (§3.6, M2).
   Numbers: §3.6 campaign results.
1a. **AR step controller in long blocks** (prerequisite of item 1 and of the
   PeTar migration): merged BTLogH groups intervene once per inner orbit
   (step grows 2–3× per orbit, halved at pericenter), 92k interventions per 80
   outer orbits in isolation; the cluster aborts were the round-off floor of
   the monitor (item 1b, fixed 2026-12-18). In longer blocks
   still the merged runs leave the time grid — ts3_13 (B–B, R = 2.7e-3,
   `-e 1e-4`) records its end at t = 32 instead of 0.57 after one
   `integrateToTime` call of 2.9e7 steps, ts2_15 (S–B, R = 2.7e-2, `-e 1e-10`)
   passes t = 2.4 of 0.18 in 75 s, ts3_04 (B–B, R = 9e-8) needs 75 s for
   t = 0.036 of 98. The same triple in the AR driver gives 1e-9 over 80
   orbits with no intervention — start from the driver-level difference in
   the initial step (20×, lessons 2026-12-17) and the control parameters, and
   add an end-time check to the run integrity test. The oversized Kepler ds
   estimate of non-hierarchical few-body groups after a (re)start is the
   second controller item. Third: with a slowed root the first step after
   a restart is rejected with a larger error (T5: κ_root = 20.8 gives 570
   against 3.6 times the tolerance at κ_root = 1, same ds, i.e. the same
   step in the slowdown frame — the estimator uses the real period for the
   root and is correct by design, see `calcEffectivePeriod` /
   `calcBLogHDsIter` / `calcPertScale` in `information.h`); a restart
   effect to be measured, not under-resolution (the κ_root ~ 1e13
   paper-cap regime was not re-measured), see
   `docs/ar-controller-roundoff-floor_notes.md`. Attribution of the 1e-4
   energy errors of the cluster runs (2026-12-20, measured): not AR-internal
   (sum over the groups of their real-frame internal energy deviation
   ≤ 3e-7), not injected at transitions (break + re-form purity ≤ 4.4e-16 in
   3700 events), not carried by the redone steps kept above the tolerance
   (signed sum ≤ 2e-6; the first jump of seed 6 occurs with none), not
   Hermite truncation (η/2, η/4 and dt_max 2^-7/2^-9/2^-11 give the same
   magnitudes and early on identical values). It is the split-hierarchy
   representation error: while the outer orbit of a hierarchy is followed by
   the Hermite part under the group's monopole force only, the tidal work on
   the inner group (`etot_ref_ += dt * sum m v.pert`) has no counterpart on
   the perturber side. Isolated quadruple (two binaries a = 6.5e-5, e = 0.5,
   outer a = 4.5e-4, e = 0.3; `--r-group 2e-4`): split max|dE| = 2.55e-4,
   identical for η = 0.1/0.025, slowdown cap 1/600 and dt_max 2^-7/2^-10;
   merged into one n4 group 9.7e-9; pure Hermite 9.7e-6. In the cluster the
   IC defines 15 pair groups: m0 merges them into n3/n4 groups, m1 keeps
   them as κ = 1 binaries whose companions orbit at a_out ~ 5e-4, so m1 is
   exposed from t = 0 (1e-5 within the first dt_max, oscillating by
   1e-5 … 9e-5 on the outer-orbit time scale) and m0 only during temporary
   splits (seed 1 at t ~ 2.25: -5e-4/+2.6e-4 against the reference shift
   -8.2e-4/+2.95e-4 of binary 302/443). Consequence for this plan: the
   total-energy metric of the m0/m1 comparison measures how long hierarchies
   stay split, i.e. the merge threshold itself, not integrator quality. Open:
   (i) superseded 2026-12-24 by §3.6 — the split representation now IS the
   monopole (no member reaction to reconstruct); what remains of the ask is
   the representation-aware metric (orbital elements against a reference)
   for the isolated-hierarchy record; (ii) the restart first-step effect
   above; (iii) the
   acceptance rule after one reduction (6.2e5 redone steps above the
   tolerance in 2.4 time units, median 2.1 ×, 99% 21 ×, max 377 ×; see
   `docs/ar-controller-roundoff-floor_notes.md` §6).
   Attribution status (2026-12-26, three steps against the t = 0.5 window;
   artifacts `/tmp/gs_item1`): the error band is a SMOOTH secular drift —
   linear in time (R² 0.77–0.99), uncorrelated with group transitions
   (top-increment intervals carry average event counts, merge ≡ 0; mono s5
   vs conditional s5 transitions 1310 vs 1295 — the 6× design gap is a
   drift-RATE difference of one mechanism, not event-driven), bookkeeping
   clean (`dE_intr = dE_mod = 0`, |`dE_cum`| ≤ 3.1e-13), and the slowdown
   gauge tracks the total (r ≈ 1.0). Not controller noise: `-e` is a
   rejection threshold, inactive at ≥1e-4 (bitwise-identical ladder), and
   1e-10 → 1e-4 changes dE/dt only 0.8–3.8× while AR steps change
   2.3–8.7×. Not the Hermite block-step ceiling: group c.m. steps sit
   ~3700× below the cap (the tick cadence set by the deepest AR group
   re-lands every group, mean dt_cm ≈ 2.1e-6), ~60% of singles at the cap
   at the final instant, yet the dE/dt exponent vs dt_max ≈ 0 (measured
   −0.08 / +0.02 across p = 6/7/8; Hermite truncation predicts 4, landing
   cadence 1); cost tracks AR_step, not H4 steps. Per-event injection
   rejected (|dE|/transition differs 6× between designs with matched
   transition counts; interval regression R² ≤ 0.19, slopes negative).
   Remaining suspect: an AR/slowdown formulation-level, step-size-
   independent truncation; discriminating experiments queued — a `ds_scale`
   scan and an isolated single-group long integration without transitions
   (pure AR, sd-gauge monitored). Loose-eta acceptance excursions (1e-4:
   1.25e-3 transient at t ≈ 0.258 recovering to 3.5e-5; ≥2.5e-3: permanent
   ~7e-2 plateau) are the separate (iii) channel.
1b. **`adaptive ds below time resolution` abort**: root-caused and fixed
   2026-12-18, commit `c61cdc9` (round-off floor of the step controller
   energy monitor) — mechanism in
   `docs/ar-controller-roundoff-floor_notes.md`,
   regression in unit test S12 of `sample/test/group_switch_test.cxx`. Still
   open under it: the κ_root / ds-estimator mismatch of the paper-cap regime
   (κ_root ~ 1e4 … 1e13, not re-measured; track with item 1a), and the
   1e-3-scale discrete energy jumps of the cluster runs that are independent
   of the AR tolerance (seed 2: the jump at t ≈ 1.24 disappears at
   `--eta-4th 0.01`, others appear later — Hermite side, not attributed).
2. **Higher-order systems**: the higher-order type uses the binary–binary
   boundary until the P0b mini-grids (re-measured in the regime of item 1).
3. **e-auto-step defaults in the Hermite driver** (n_sub, e_thr, ΔE; on or
   off by default when `--group-switch 1`) — after TS4 (f, i).
4. K_enc: withdrawn 2026-12-21 — see §3.1 and lessons-learned 2026-12-21.
5. **Time-symmetry tiers** T2/T3 after P0a and TS6.
6. Default flip: mooted 2026-12-23 — the unification removed the mode switch
   (the criterion is always on); the recalibration confirmation continues
   under item 1 and the cost/accuracy confound under item 10c.
7. **PeTar phase**: separate go/no-go after P3 (§9). The unification makes
   the criterion active in PeTar BY DEFAULT once PeTar syncs SDAR: its build
   defines `AR_G_FUNC_BTLOGH` and the hard layer defaults `--ar-g-func 1`, so
   the gate is in scope there (not just the root rule), and the boundaries
   are fixed defaults — PeTar has no CLI for them. T3 and the functional
   smoke must pass before any sync (also item 10c: the c.m.-step cost
   mechanism applies to PeTar's hard layer unchanged).
9. (executed 2026-12-23 and superseded by the unification, §3.5: the root rule
   is implemented for bound and unbound pairs alike and the mode-0 bitwise
   anchor concept is retired with the mode switch; the cluster comparison of
   the unified build against the legacy binary replaces the same-binary
   m1/m0 comparison; the longer-t confirmation continues under item 1.)
8. **Commit scope** (needs the author's confirmation; updated 2026-12-24
   after the §3.6 implementation): already committed — `block_time_step.h`
   (MPFR sqrt, `69f0e7c`), `src/AR/symplectic_integrator.h` (round-off
   floor, `c61cdc9`), the non-criterion slice `b449057`, the unified
   criterion `f3ab9c4` (VERSION 492e), and the root-only break + flat
   criterion family `ee84dcd` (VERSION 493e; the list in the previous
   revision of this item). The remaining §3.6 commit:
   `src/Hermite/hermite_integrator.h` (the resolve off-switch:
   `checkGroupResolve` calls the flag off, `addGroups` starts groups
   unresolved), `src/Hermite/neighbor.h` (`checkGroupResolve` is the
   off-switch with the flip bookkeeping kept),
   `sample/Hermite/ar_interaction.h` (`calcAccPert`: the member-average
   reference as the only path, the c.m.-point branch removed), this
   plan (§3.6, items
   1/1a/8/10/12 records), the lessons entry 2026-12-24 (dormant-branch
   invariants), and `tools/perturber.py` (docstring); keep the two
   untracked `docs/*.pdf` out; bump `VERSION` in the same commit
   (SDAR has no `release.note`). The M2 decision is recorded (§3.6:
   retained limitation of this change; item 12 is still open — its first
   attempt, the formation-side perturbation gate, failed validation the
   same day).
10. **Centre-of-mass step law of resolved groups** (measured on seed 5, §3.5
    *Seed 5 diagnosed*): the Hermite c.m. force of a resolved group is the
    mass-weighted sum of its members' forces, so it carries the inner-orbit
    quadrupole terms and the fourth-order criterion cuts the c.m. step to
    ≈ 8A/(η_4^2 |ȧ|) — 5e-7 instead of ~1e-5 for the seed-5 pair — and every
    AR group re-lands at each of those steps. Evaluating the c.m. force at the
    c.m. position (scratch build) removes 93 % of the c.m. steps in mode 1
    and makes the split representation cheaper than the merged one (5.8e7
    against 1.26e8 AR steps in mode 0 with the same force law), at a 2.9x
    larger energy error on that seed. Resolved 2026-12-24 for (a) and (c)
    by the monopole c.m. force with resolve off (§3.6): the c.m. force
    drops the quadrupole terms — the gate boundary bounds the monopole
    error at a merge (in gate scope; distance-split pairs carry the
    geometric (a_in/r)^2 scale, §3.6 M2 record), so
    continuity with the members' trajectory buys only an over-resolved
    outer orbit; the AR-frame reference is the member-average
    unconditionally (the flag does not enter the AR layer; the c.m.-point
    branch was found catastrophic and removed, §3.6; the formation
    adapter now matches the break-side pot convention), and the resolve
    machinery stays dormant for a future regime. The m0/m1 accuracy-cost
    confound is
    settled by that change's 7-seed A/B (the cluster median is re-measured
    under the monopole default; PeTar inherits the performance fix through
    the shared Hermite layer). Open remainder, (b): the AR controller's
    asymptotic step for an isolated quadruple depends on the landing cadence
    (3.0e-10 at 0.7 P_in landings against 2.6e-9 at 1.8 P_in, same entry
    step) — attribute before touching, with item 1a (ii)/(iii).
11. (mooted 2026-12-24: the per-node break check was removed, §3.5
    "Root-only break" — no per-node evaluation, no deep-dissolution or
    cut-point question.)
12. **Distance-split wide-binary corner** (§3.6 M2 — open; the limitation
    is recorded, not yet closed).
    *Attempt 1, 2026-12-25 — the formation-side perturbation gate* (the
    author's option 1): a candidate pair is not grouped when a perturber
    that cannot join the cascade lies beyond r_crit and its tide on the
    pair's orbit at apo exceeds R_c(type, N_s), one predicate on both
    sides. Implemented as designed — the legacy's first protection layer
    in modern form; patch archived at
    /tmp/gs_gate/item12_attempt1_gate.patch, working tree back at bfdfd23.
    The rule's own unit checks passed (137/137) and the campaign rejected
    it (/tmp/gs_gate):
    - isolated t3/q4: the refused pairs fall to the Hermite layer and are
      integrated badly there — t3 a_in = 6.5e-6 aborts (dt < dt_min, dE
      6.7e-2); t3 2.2e-5 gives 7.2e-2 against 3.5e-3 without the gate and
      4.0e-7 with the member-sum; t3 6.5e-5 2.6e-3 (1.1e-2 / 2.2e-6); q4
      7.8e-4 / 1.7e-4 / 2.6e-5 (member-sum 3.2e-7 / 4.6e-6 / 3.2e-3);
      form/break chatter 26–49 events per case (baseline 2–9) — the rule
      toggles membership as the perturber's distance crosses the threshold,
      and the two sides evaluate at different times (the break side's
      stale group c.m. against the formation side's fresh singles);
    - cluster default (7 seeds): s1/s3/s6 bitwise identical (no group ever
      reaches the boundary); s2/s4/s5/s7 errors 76–1087× the baseline
      (1.0e-4 … 3.0e-4), s2 transitions 36703 against 230, total wall 2.3×
      (s4 26×); the grid valley at 3e-6 disappears (a plateau ~60× m0 for
      rc ≤ 3e-6);
    - PeTar does not compile: the scan assumed `pos` to be `Float*` and
      ids `int`; PeTar's `PtclHard` has `F64vec`/`S64` (the 2026-12-18
      lesson, repeated — the compile check was not run before the
      campaign).
    Verdict: refusing AR grouping is the wrong instrument for this gap —
    the AR group is the better representation of a perturbed binary, and a
    membership toggle couples a representation change to the phase of the
    tide. The author's concern about this option (Hermite accuracy on the
    refused pairs) was the operative one; the conductor's preference for
    it over option 2 was wrong on the merits.
    *Attempt 2, 2026-12-25 — the conditional resolve (the author's option 2; the
    §3.6 "rejected condition" revisited with the M2 understanding): implemented
    and validated.* The group keeps its AR membership; only the cross-group
    force law switches — `need_resolve_flag` is set while the strongest tide
    the other objects exert on the group's orbit at its apoapsis reaches the
    boundary (the attempt-1 tide scan, `calcFarPertTideRatio`, reused with
    index-based field access for PeTar's `F64vec`/`S64`): a strongly tided
    group recovers the member-sum c.m. force and the member pair kernels, a
    quiet one stays a point mass at its predicted c.m. Evaluated at formation
    (addGroups, stored states) — a first revision that evaluated only in the
    block step left the group unresolved for its first, monopole-large c.m.
    step, during which a strongly perturbed orbit crossed the break boundary
    and churned (the isolated t3 6.5e-5 burst: 185/187 events, error 2.7e-3;
    fixed by the formation-time evaluation) — and re-evaluated each block step
    (predicted states, one instant). The merged-resolved momentum invariant
    holds by construction (PeTar's calcAccPert is flag-free; the pair kernels
    are point pairs both ways).
    Validation (unit tests 144/144 double and MPFR, 20 new checks of the
    condition; PeTar make passes; /tmp/gs_gate3):
    - isolated: bitwise identical to the member-sum arm on all 8 cases
      (t3/q4 scale cases and both merged controls) — errors 2.247e-6,
      4.032e-7, 3.983e-7, 3.199e-3, 4.610e-6, 3.198e-7 against the committed
      1.086e-2, 3.535e-3, 1.533e-5, 1.162e-2, 3.347e-4, 7.741e-6; the M2
      corner is closed exactly; no event bursts;
    - cluster default (rc_bb 3e-6): median error ratio vs the committed
      1.000 (s4 0.49x, s7 0.83x better; s2 1.29x, s3 1.33x, s5 1.81x worse;
      vs the member-sum era median 1.35x worse — the cluster was already at
      the 1e-7..1e-6 level, nothing to recover); cost 339 s wall against the
      committed 257 s (+32%, dominated by s5 272 s vs 201 s — the resolved
      groups' step-cutting) and the member-sum era's 828 s; transitions at
      the baseline level (no churn);
    - grid: the valley moves to rc_bb 1e-6 (median m1/m0 0.287 against the
      committed 0.415 there and its minimum 0.315 at 3e-6; gate3 at 3e-6 is
      0.572); no anomalies (35/35, worst 4.5e-6).
    Standing risks: the mixed resolved/unresolved kernels ran only in the
    isolated cases and the cluster window (they are the pre-2020 paths, now
    exercised again); flag flips at the threshold are absorbed by
    initial_step_flag; the seed-5-type step-cutting returns for resolved
    groups (bounded by the condition). Adopting means moving the default
    rc_bb to 1e-6 (item 1 recalibration). **Author decision (2026-12-25):
    ADOPTED** -- the conditional resolve is the production behavior and the
    driver default moves to rc_bb = 1e-6 (the 2026-12-25 grid's valley;
    the committed design's 3e-6 default gave 0.572 under attempt 2 against
    0.287 at 1e-6; default applied 2026-12-26, 496e).
    *Attempt 3 evaluation, 2026-12-25 — always-resolve + a raised boundary
    (the author's option 3): rejected by the production-window evidence.*
    The premise — merging the strongly interacting B-B pairs removes the
    step-cutting (structurally true: the merged group's c.m. force sees only
    the smooth far field, the internal pair forces cancel in the c.m. sum) —
    was tested with the archived always-resolve build (/tmp/gs_uni/hermite.uni2)
    at rc_bb in {3e-6, 1e-5, 3e-5, 1e-4} (/tmp/gs_opt3):
    - t = 0.05: the 1e-5 cell's cheapness REPLICATES (135.5 s total prof
      against the archived 130.3 s; median 3.27e-7, worst 1.02e-6) — 1.7x
      cheaper than the committed, 2.3x cheaper than attempt 2; 3e-5 and 1e-4
      add no cost benefit and worsen the worst error (1.74e-6, 2.50e-6);
      lowering the boundary fails too (the 2026-12-22 grid: 888 s at 1e-7,
      1388 s at 3e-7 — over-grouping);
    - t = 0.5: seed 5 does NOT complete within 2700 s at ANY of the four
      boundaries (3e-6: 5 rows; 1e-5: 18 rows), while the committed completes
      it in 913 s (6.40e-6) and attempt 2 in 2005 s (3.82e-5). The
      late-forming compact pairs re-trigger the step-cutting in the
      split-resolved state regardless of the boundary: the always-resolve
      cost is structural and emerges with the cluster's evolution — the
      t = 0.05 window understates it.
    Verdict: the boundary is the wrong instrument for a force-law cost
    (raising it fails the long window, lowering it over-groups), and
    always-resolve itself fails the production window. The M2 fix therefore
    stands between attempt 2 (adopt: +32% short-window cost, completes
    everywhere) and the committed design (the M2 corner as a retained
    limitation). All t = 0.5 errors, for every design, sit in the 1e-5 band
    — item 1's recalibration territory, unchanged.
    *Reference point, 2026-12-25 — the original m0 (the legacy criterion +
    always-resolve, /tmp/gs_uni/hermite.legacy): measured for the decision.*
    Its M2 corner is clean (exact forces; the isolated cases at the
    member-sum level, q4 6.5e-5 at 3.2e-3 as in every arm). At t = 0.05 it
    costs 866 s (the 2026-12-22 baselines; seed 5 295 s — the legacy kappa
    gate dodges part of the unified criterion's seed-5 pathology, the other
    seeds cost more). At t = 0.5 seed 5 TIMES OUT (exit 124, 17 rows to
    t = 0.258 in 2700 s — the same stopping point as always-resolve at
    1e-5; the last binary table shows the tight pair, semi 2e-6, grinding).
    So the seed-5 production-window pathology predates this session's
    work: the monopole change (bfdfd23) is what fixed it (913 s). Returning
    to m0 gives up both that fix and 3.4x the short-window cost; attempt 2
    dominates m0 on every axis except the single force law.
    The attempted design, for the record: design constraints:
    - *Cascade protection*: perturbers within r_crit of the pair are
      exempt from the refusal — they enter through the normal cascade
      (the gate merges the strongly interacting system). Without this
      exemption three mutually close singles would all be refused and a
      hard three-body encounter would stay in the Hermite layer — the
      case the AR exists for.
    - *One predicate on both sides* (form ⟺ P, break ⟺ ¬P): the
      condition must be evaluable from the group state too (the group's
      perturber list gives distances and masses), or the palindrome
      property the unification bought — and for which the kappa gate
      was retired — is lost. Evaluate the pair's tide at its apoapsis
      (worst case over the orbit) so formation is phase-independent and
      consistent with the break side's root rule at r ≤ apo: no
      formation/break cycle (the current unified behaviour cycles, §3.6).
    - *Per-perturber scan, R_c family*: the aggregate R_env cannot
      separate near-strong (cascade) from far-strong (refuse); scan the
      members' neighbour lists for the maximum over far perturbers p of
      (M_p/M_pair)(apo_pair/r_p)³ against R_c(type, N_s) — the gate's
      R_k normalisation, no new parameter. The exact tide form and the
      break-side evaluation point are settled at implementation with
      the palindrome test as the acceptance criterion.
    - *The refused pair stays Hermite-integrated* (exact pairwise
      forces) — the legacy behaviour for strongly perturbed candidates
      (`docs/legacy_group_criteria_notes.md`); the r³ scaling of the
      tide in apo self-discriminates genuinely tight pairs, which still
      group under tides (the AR's home turf).
    Validation matrix: (1) the isolated reproducers t3/q4 (§3.6 M2) —
    the split-side error should fall from 1e-2 to the Hermite level,
    cost recorded (the author's concern: Hermite accuracy on the
    refused wide binary); (2) a close-three-body cascade case — the
    triple must still form; (3) unit tests — formation brackets
    re-derived (the "tight pair overrides environment" checks change by
    design); (4) palindrome tests; (5) the 7-seed cluster A/B against
    the monopole baselines (/tmp/gs_mono2) — expect the s1/s2 signature
    to improve and the 3.6× cost to hold; (6) PeTar compile. This is a
    criterion change in the domain commits f3ab9c4/ee84dcd unified — its
    own validation cycle, not folded into the §3.6 commit.

## 11. References

- Paper: `~/write/Astrophysics/BTLogH/r1/paper.tex` §4.4 (`sec:boundary`,
  Eq. `eq:tide`), §4.2.1 (`sec:bb_coupled`), §3.6 (`sec:ds_ecc`), §4.2.3
  (`sec:peri_guard`); `REVISION_NOTES.md` §10.27–10.28, §18.1–18.9, §19.
- Data: `~/localdata/SDAR_BLogH/trisb_scan/` (stems `tide.*`, `tri.v2.*`,
  `bbt.*`; superseded cap sets listed in NOTES §18), `quadgc.*` (§10.27),
  notebook `SDAR_btlogh_vs_h4.ipynb`.
- Code: `src/Hermite/hermite_integrator.h` (`groupedCriterion` ~L537,
  `checkBreak` ~L2168, `checkNewGroup` ~L2258, `adjustGroups` ~L2477,
  `initialIntegration` ~L2588), `src/Hermite/ar_information.h`,
  `src/Hermite/neighbor.h` (`checkGroupResolve`: the §3.6 off-switch —
  `need_resolve_flag` stays false),
  `src/AR/slow_down.h`, `src/AR/information.h` (`r_break_crit`, N_s =
  32/ds_scale), `src/AR/symplectic_integrator.h`
  (`integrateOneStepEccAutoStep`), `sample/Hermite/hermite.cxx` (options:
  `--n-step-max`, `--ds-scale`, `-e`, `--slowdown-ref`,
  `--slowdown-timescale-max`, `--reverse-at`, `--r-group`,
  `--r-neighbor-over-group`, `--dt-max-power`, `--g-func`),
  `sample/Hermite/ar_interaction.h` (`calcAccPert`: the perturber set is the
  group's neighbour list), `sample/test/group_transition_bench.sh`,
  `sample/test/analysis_ustabtri_btlogh.py` (analysis precedent). Deferred
  phase: PeTar `src/hard.hpp`, `test/validation/README.md` T3.
- Notes: `docs/legacy_group_criteria_notes.md`, `docs/ecc-auto-step_notes.md`
  §3.4, `.github/skills/sdar-fewbody-integration/assets/lessons-learned.md`
  entries 2026-09-29 … 2026-10-03.
