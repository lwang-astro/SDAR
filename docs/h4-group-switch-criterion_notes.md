# Tidal-strength group switching — criterion mechanism and measured behavior

Status: reference note (implementation record) — the tidal-strength
group-membership criterion of the Hermite layer: mechanism, design
decisions, measured behavior and retained limitations. Distilled
2026-12-29 from the executed records of the plan
`docs/h4-group-switch-tidal-criterion-plan.md`, whose items all closed
2026-12-30 — the one environment-gated validation check (BSE interrupts
with longer-lived merged groups) is kept as a limitation, §4 (the plan
file is retired; the full campaign history is its
git history through 499e — §1–§8 design/test records and the item
histories; run data under `/tmp/gs_*` and
`~/localdata/SDAR_BLogH/trisb_scan/`).

## 1. What the criterion decides

For each candidate configuration the Hermite layer chooses between two
representations: **one BTLogH AR group** (all members, product-form g),
or **two-member groups + Hermite** (each inner binary its own group, the
outer orbit in Hermite block steps). The decision is one predicate on the
one-time state (`groupedCriterion`, `src/Hermite/hermite_integrator.h`):

```
grouped = (d <= r_crit) && { gate scope:  R_min > R_c(type, N_s)
                              otherwise:  root rule (R_env < R_c(S-B)) }
```

- **Distance rule** (shared by all branches): a member beyond r_crit
  leaves the neighbour sphere — in PeTar it leaves the hard domain, so
  the split is architecturally forced there (r_crit <= changeover r_in).
- **Tidal gate** (scope: at least one bound side, bound pair orbit,
  BTLogH groups): `R_min = min over bound sides k of
  (M_other/M_k)(r_apo,k/r_peri,o)^3`, types S–B / B–B / higher
  (higher uses the B–B boundary; type descriptors are O(1) binary-tree
  node reads). Penetrating (orbit-crossing) candidates are gated like
  hierarchical ones — a crossing orbit has a large R by construction.
- **Root rule** (everything else, including unbound pairs): the same
  field measurement in the gate's normalization, `R_env =
  pert_out·r^3/(m1+m2) < R_c(S-B)` — one rule for bound and unbound
  pairs; formation and break are exact inverses of the same predicate.
- **Boundary family**: `R_c(type, N_s) = R_c(type,32)·(N_s/32)^(-slope)`,
  `N_s = 32/ds_scale`, computed in double (an order-of-magnitude
  quantity). Values: sb 3e-7, bb 1e-6 (driver defaults; the paper value
  1.6e-3 holds under the paper's P_min/3 cap convention), slope 0 (the
  production-regime measurement, §3: doubling N_s improves the merged arm's
  E_sub drift 1.3–4x, not the 16x slope 4 requires). Options:
  `--group-switch-tide-sb/-bb/-slope` (SDAR driver) and the same keys
  in petar's hard layer (commits 4823e37, af47eab; petar defaults
  sb 3e-7, bb 1e-6).
- **Break** evaluates the group's root pair only: the binary tree is
  re-sorted by binding at every adjust, so the least-bound pair IS the
  root; a failing root breaks one tree level per adjust.

## 2. Design decisions (what was chosen and why)

- **Unification (2026-12-23, f3ab9c4)**: the legacy slowdown-ratio
  (kappa) rule was retired. Kappa compares the same dimensionless family
  as the gate but its normalization carries a mass factor
  (`pert_out/pert_in = R_env·(m1+m2)/(m1 m2)`), so the same threshold is
  orders of magnitude looser or tighter across mass scales. The unified
  root rule is unit-free; kappa, its threshold and the runtime mode
  switch are gone (the legacy is reproducible from git 4371574).
- **Monopole c.m. force, resolve machinery dormant (2026-12-24,
  bfdfd23)**: cross-group forces are point-mass pairs on the predicted
  c.m. — the gate boundary R_c is the same scale that bounds the
  monopole quadrupole error at a merge (R_c^{2/3}), so a freshly merged
  group's outer representation starts at a certified boundary. The
  member-sum c.m. force instead feeds the inner-orbit quadrupole into
  the c.m. acceleration and the fourth-order step criterion cuts the
  c.m. step ~30x (the seed-5 cost wall — the split hierarchy's c.m.s
  set the global step cadence). The resolved kernels, the J-particle
  lists and the write-back stay dormant with
  `Neighbor::checkGroupResolve` as the single reintroduction point. The
  AR perturbation reference is the member-average unconditionally
  (sum_i m_i (a_i − avg) = 0 keeps the inner c.m. at the AR frame
  origin; the historical c.m.-point branch left a net inner force and
  corrupted the regularized frame — fixed 2026-12-25, single path).
- **Conditional resolve (2026-12-25, cd7b674; closes the M2 corner)**:
  a group whose strongest tide from the other objects on its orbit at
  apoapsis reaches the boundary (`calcFarPertTideRatio`) recovers the
  member-sum cross-group force and the member pair kernels; a quiet one
  stays a point mass at its predicted c.m. Evaluated at formation
  (stored states) and re-evaluated each block step (predicted states).
  Closes the distance-split wide-hierarchy corner exactly (isolated
  t3/q4 reproducers bitwise member-sum) at a +32% cluster cost;
  adopted, driver default bb -> 1e-6 (d0fa52d).
- **Rejected alternatives** (validation records in the plan's git
  history): the formation-side perturbation gate (refused pairs
  integrate badly in the Hermite layer; membership toggles with the
  tide phase — chatter), and always-resolve with a raised boundary (the
  resolved step-cutting cost is structural; fails the production
  window).

## 3. Measured behavior

- **Boundary scans** (N=500 cluster, 7 seeds): the error valley
  at bb 1e-6…3e-6 at t = 0.05; the conditional resolve moves it to 1e-6
  (median m1/m0 0.287); the paper value 1.6e-3 over-splits under the
  production stepper. **Production window (t = 0.5, 2026-12-30,
  /tmp/gs_recal_t05)**: the valley is confirmed at bb = 1e-6 (median
  max|dE/E0| 2.81e-7 against 6.63e-6 at 3e-6; the boundary-sensitive
  seeds improve, s3 6.63e-6 -> 1.45e-7) — at a cost: the resolved-group
  step-cutting pathology times out s1 and s5 there (s1 ~5 h extrapolated
  against 134 s at 3e-6; s5 ~1.5 h against 2006 s). Subsystem level
  (the hierarchies' internal energy E_sub, floor ~1e-8): the split
  representation's error is a smooth secular drift of the outer orbit
  (a_o 0.3–9%) that freezes at the merge transition — merged beats split
  by 110–185x (s3 P33, R = 2.44e-6) and 1140x (s6 P36); the whole-system
  metric saturates at ~1.5e-7 and cannot resolve these (the author's
  floor caveat; in PeTar the tree floor is ~1e-6). **Slope**: at matched
  effective boundary, doubling N_s improves the merged arm's E_sub drift
  1.3–4x at the effective boundary 1e-6 (ratio median 0.59; up to 8–10x on
  two hierarchies at other boundaries; the inner-orbit amplitude ratio is
  unchanged, median 1.00) — the slope-4 family needs 16x per
  doubling, and its own predicted optimum at ds-scale 0.5 (effective
  boundary 6.25e-8) force-merges s3 P64 to 70–120x worse than split.
  Default slope therefore 4 -> 0 (the boundary does not depend on
  ds-scale; the raw value is the effective boundary at every resolution).
- **Cost** (same population): monopole 257 s, conditional resolve 339 s,
  member-sum era 828 s. Seed 5's split quadruple sets the cadence
  (prof_AR dominated; the c.m.-step law is the mechanism, see §2).
- **Error budget** (item-1 attribution, closed 2026-12-29): the
  AR/BTLogH core is clean (pure-AR controls 1–4 orders below the hybrid
  cells; its own tsync restarts inject ~8e-12/restart); the landing
  state machinery is clean (<= 2e-14 per landing at eta 0.025 in
  isolation); the **isolated-cell drift** is the Hermite 4th-order
  truncation of the outer orbit (scales as eta^4 exactly, dies at
  eta 0.025); the **cluster band** (standalone AND PeTar) is one
  eta-independent channel — a bounded, sign-changing wander (PeTar
  t = 2: s2 max 1.0e-4, window rms saturating ~8e-5; eta-flat; zero
  discrete jumps >= 1e-4) — so the standalone cluster is a valid
  calibration instrument for it. The historical 1e-3 discrete jumps
  (old design, seed 2, t ≈ 1.24) are not reproducible under the current
  design (candidate eliminators: the controller fix c61cdc9, the
  resolve lineage; chaos caveat noted).
- **Production PeTar** (options migrated 2026-12-29): the same cluster
  shows the same max-error class but as bounded wander, not the
  standalone drift — PeTar's hard layer never integrates a long
  continuous outer orbit (hard clusters re-formed per tree step, H4
  dt_max = 0.5·dt_soft), so the standalone drift channel does not exist
  in production. At the default bb = 1e-6 PeTar shows none of the
  standalone cost pathology (s1/s5 37/42 s against 37/41 s at 3e-6,
  2026-12-30) and accuracy-neutral there within the
  wander band (s1 4.7e-5 / s5 8.7e-5 at 1e-6 against 2.3e-5 / 2.4e-5 at
  3e-6 — a factor 2–3.6 on two seeds, with the 3e-6 reference arms from
  an earlier build; all inside the eta-independent band of amplitude
  ~1e-4, so the subsystem-level gains of the tighter boundary sit below
  the single-precision tree / tree-approximation floor ~1e-6).
- **ecc-auto-step** (BTLogH pericenter step subdivision; options
  `--ecc-auto-step*`, petar `--btlogh-ecc-auto-step*`, default off):
  confirmed off. In the production population it never arms — the
  named inner binaries peak at e 0.75–0.88 against the 0.99 threshold, so
  on ≡ off bitwise on s3/s6 (bb 1e-6, t = 0.5) — and where it fires in
  the Hermite driver it does not help (KL quadruple merged at S128, root
  factor 1: 0.164 -> 0.180 at x1.8 AR steps; the kappa > 1 combination is
  unmeasured — the case is strong-tide, kappa = 1); the paper's 1.4e-7 is
  an AR-driver
  number. Recipe note: an isolated merged group with
  `--slowdown-timescale-max` > P_out takes the root-dilation branch
  (kappa_root = timescale-max/P_out) and the KL cycle never develops —
  use P_out/2 for a root factor of 1.
- **PeTar go/no-go** (2026-12-30, /tmp/gs_item1/petar_gonogo): hard-layer
  validation T3 10/10 (clean workdir), functional smoke 10/11 (sevn
  skipped: no SEVN tables in the environment), the monopole
  changeover A/B on an isolated hierarchy 32/32 (momentum drift 3.65e-9
  with softening off and on; energy 1.6e-12 / 2.4e-6). Two pre-existing
  PeTar issues surfaced, outside this criterion: the AR group's inner
  force ignores `eps_sq` (`--soft-eps` >= 1e-4 gives 273 warnings and
  energy 1e-2; 1e-5 gives 1e-4 silently; reproduced on a plain binary
  group without the group-single kernel), and the T3 pipeline appends to
  a stale workdir (break census over-reported 1651 against 113).
- **Validation gap**: BSE interrupts with longer-lived merged groups (the
  extended T3 / functional setups) were not exercised — the environment
  has no SEVN tables and the go/no-go checks ran on the dsm family; the
  functional smoke's bse, bse-galpy and bse-agama cases pass at their
  default setup. Re-check when a BSE-enabled validation setup is
  available.

## 4. Retained limitations

- Distance-split pairs in the uncertified regime (r_peri,o > r_crit)
  carry the geometric (a_in/r)^2 monopole truncation of the relative
  force — a separate channel from the tidal one the boundary certifies
  ((M_o/M)(a_in/r)^3, inner-orbit stability). The conditional resolve
  covers it above the boundary; below it the error is bounded by the
  tide condition itself.
- The root-only break leaves a weak-tide inner member below a
  less-bound outer member over-grouped (a representation cost) until
  binding demotes it to the root.
- The paper-cap calibration domain (dt_max = P_min/3, -e 1e-4) differs
  from the production stepper; the boundary values are
  production-regime scan values (the paper's 1.6e-3 holds in the
  paper-cap convention). The N_s^-4 scaling of the paper does not carry
  to the production regime (slope default 0, §3).
- At the default bb = 1e-6 the resolved-group step-cutting cost pathology
  hits 2 of 7 seeds at t = 0.5 in the standalone driver (s1 ~5 h, s5
  ~1.5 h extrapolated, against 134 s / 2006 s at 3e-6; the step cutting
  sits in the split, resolved state and is triggered by late-forming
  compact pairs — the boundary value controls when to merge, not the
  force law of the already-resolved state) — a harness
  limitation only, production PeTar is unaffected (§3).
- Higher-order (type-2) candidates use the B–B boundary as an accepted
  proxy: they are rare in the scan population and no dedicated mini-grid
  was run (closed 2026-12-30).
- The switching is not strictly time-symmetric (mixed-time inputs, block
  step resets, a transition map that is not an involution); the
  transitions are energy-clean (break + re-form purity <= 4.4e-16 in
  3700 events) and the time-symmetry tiers (check-cadence cap, span rule
  with rollback) were not implemented — no demonstrated production
  payoff against their cost (closed 2026-12-30; the design sketches are
  in the retired plan's git history, §4 through 499e).
- The kappa_root / ds-estimator mismatch of the paper-cap regime is not
  re-measured: the paper-cap convention is a calibration regime, not the
  production stepper (closed 2026-12-30).

## 5. Validation record (pointers)

Unit tests: `sample/test/group_switch_test.cxx` (147 checks, double and
MPFR; S13 covers the resolve condition, S10 pins the boundary formula
with slope 4 explicitly and the slope-0 default). Test tool:
`sample/test/group_switch_bench.py` (gen/run/summarize/cluster). The
full validation matrix (TS1–TS7) and the campaign records are in the
plan's git history through 499e. Cross-references:
`docs/legacy_group_criteria_notes.md` (the pre-unification criterion),
`docs/ar-controller-roundoff-floor_notes.md` (the controller floor),
`docs/ecc-auto-step_notes.md` (the pericenter subdivision),
lessons-learned 2026-09-29 … 2026-12-30.
