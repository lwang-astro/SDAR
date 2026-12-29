# Tidal-strength group switching — criterion mechanism and measured behavior

Status: reference note (implementation record) — the tidal-strength
group-membership criterion of the Hermite layer: mechanism, design
decisions, measured behavior and retained limitations. Distilled
2026-12-29 from the executed records of
`docs/h4-group-switch-tidal-criterion-plan.md` (the full campaign
history stays in that file's git history through 499e — its §1–§8
design/test records and §10 item histories; run data under `/tmp/gs_*`
and `~/localdata/SDAR_BLogH/trisb_scan/`).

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
  1.6e-3 holds under the paper's P_min/3 cap convention), slope 4 (the
  BTLogH error carries the substep-number dependence, the H4 error does
  not — slope 4 reproduces the paper's B–B crossing drift). Options:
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

- **Boundary scans** (N=500 cluster, 7 seeds, t=0.05): the error valley
  at bb 1e-6…3e-6; the conditional resolve moves it to 1e-6 (median
  m1/m0 0.287); the paper value 1.6e-3 over-splits under the production
  stepper.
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
  in production.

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
  production-regime scan values, and the slope power law is calibrated
  only at ds-scale = 1 (the code formula is exact; cross-ds-scale
  validation is open, item 1 of the plan).
- The kappa/ds-estimator mismatch of the paper-cap regime (item 2 of
  the plan, open).

## 5. Validation record (pointers)

Unit tests: `sample/test/group_switch_test.cxx` (144 checks, double and
MPFR; S13 covers the resolve condition). Test tool:
`sample/test/group_switch_bench.py` (gen/run/summarize/cluster). The
full validation matrix (TS1–TS7) and the campaign records are in the
plan's git history through 499e. Cross-references:
`docs/legacy_group_criteria_notes.md` (the pre-unification criterion),
`docs/ar-controller-roundoff-floor_notes.md` (the controller floor),
`docs/ecc-auto-step_notes.md` (the pericenter subdivision),
lessons-learned 2026-09-29 … 2026-12-29.
