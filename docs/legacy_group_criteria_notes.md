# Legacy group form/break criteria (legacy scheme removed 2026-10-01; the live unified
criterion is documented in the last section — reference note)

The Hermite-layer group adjust (`HermiteIntegrator::adjustGroups` / `checkNewGroup`)
used a set of velocity-direction-gated criteria before the unified state-function
criterion (`groupedCriterion`) replaced them. This note preserves the legacy scheme
for reference (e.g. when comparing old runs or revisiting design decisions), and
documents the live unified criterion that replaced them (last section).

## Formation (checkNewGroup)

1. Distance gate: pair separation `d < r_crit`, `r_crit = max(getRGroup())` of the
   two objects (for a single joining a group: the group's `r_break_crit`).
2. **Direction gate**: merge only when incoming — `calcDrDv(pi, pj) < 0`
   (`drdv` is velocity-odd), or on the first adjust (`_start_flag`).
3. Perturbation gate: slowdown estimate `kappa_org = kappa_ref * pert_in/pert_out >= 1e-2`
   (`calcPertFromMR` for pert_in, `calcPertFromForcePot` on the CM acc/pot for pert_out);
   strongly perturbed candidates were rejected outright (no apoapsis consideration).

## Break (adjustGroups group loop)

All four legacy break paths required **outgoing** motion (`ecca > 0` eccentric-anomaly
sign, or `drdv > 0` radial velocity), i.e. velocity-odd gates:

1. *Binary escape*: elliptic root (`semi>0`), `ecca>0`, `r > r_break_crit`.
2. *Predicted escape*: elliptic, `apo > r_crit`, next-step prediction
   `rp = (drdv/r)*dt_cm + r > r_crit` (one-sided linear prediction in the outgoing
   direction); sub-branch: if currently deep inside (`r < 0.2 r_crit`) and the
   half-step prediction stays inside, halve the CM step instead of breaking.
3. *Hyperbolic escape*: `semi<0`, `drdv>0`, `r > r_crit` (with the same prediction
   variant and step-halving sub-branch).
4. *Strong perturbation*: `outgoing_flag` (from 1/3), `n_member==2`,
   `kappa_org < 1e-2`, and `apo > r_crit || semi < 0`.
5. (Compiled out in slowdown builds: inner-subtree `kappa_in_max > 5` break for
   few-body groups without inner AR slowdown.)

## Why replaced

Palindrome (time-reversal) tests showed the legacy scheme is structurally
asymmetric: formation and break used different gate types (incoming-only merge vs
outgoing-only break) plus one-sided next-step predictions, so the event sequence of
a reversed integration did not mirror the forward one (measured 2-13 forward vs 0-3
backward events on identical ICs; see `assets/lessons-learned.md` 2026-09-29/30
entries for the full attribution chain).

The replacement is a single state function used by BOTH sides
(`form <=> P(state)`, `break <=> !P(state)`):

```
grouped(d, apo, r_crit, kappa_org) = (d < r_crit) && (apo <= r_crit || kappa_org >= 1e-2)
```

Behavioural differences vs legacy (by design):
- no direction/prediction gates: events fire on the state alone (more events per
  orbit near the threshold; event times mirror under time reversal);
- tight-bound configurations (`apo <= r_crit`) merge/stay grouped regardless of the
  perturbation estimate (legacy rejected strongly perturbed candidates even when
  tightly bound);
- the step-halving "wait and see" sub-branches are gone (they relied on the
  outgoing direction).

The `kappa_org` input is computed inside `groupedCriterion` (not at the call
sites) so both sides share one recipe in the group-c.m. convention: specific
external acc/pot fed to `calcPertFromForcePot`, `pert_in = calcPertFromMR` on
the live separation, `kappa_ref` scaled by the mass ratio exactly like a newly
formed group. Before this centralisation the two sides silently disagreed in
three ways: formation fed force-unit mass-weighted fields that still contained
the internal mutual term while break used the group-c.m. specific fields (a
factor ~m_cm, plus the mutual term, in `pert_out`); formation scaled `kappa_ref`
by the mass ratio while break reused the stored (unscaled) group value; and the
break-side guard (`r > r_break_crit`) left the kappa branch unreachable, so
break reduced to `d > r_crit` — not the inverse of formation in the wide-apo
regime. Formation now passes the two-particle mass-weighted average of the
external field (mutual terms removed; for a candidate pair containing a group
c.m. the same formula applies since c.m. particles carry external-only fields);
break passes the group c.m. fields directly. The residual, physical difference
is O(d/L): two-point average vs one-point c.m. evaluation. The kappa test is
skipped on the break side for groups with more than two members and during the
first adjust (`_start_flag`): the root pair of an N>2 group is not the pair
formation judged. Validation: in-memory palindrome unchanged or improved
(dpos 2.5e-1 -> 1.7e-2 at the longest reversal; event counts 3/1 -> 4/3);
a targeted flyby IC (wide-apo e=0.9 binary + m=20 perturber) exercises the
now-live binary kappa break (d << r_crit, kappa_org ~ 4e-3 < 1e-2) with bounded
energy drift (max |dE/E| ~ 1e-3, one form/break pair per inner orbit).

## Tidal gate and unified root rule on the state function (2026-12-17; boundary and scope simplified 2026-12-21; unified 2026-12-23)

Mechanism of the group-membership criterion of the standalone Hermite driver
(BTLogH gate scope: `--g-func 1`; not wired into PeTar). Unified 2026-12-23: the
criterion is always on, the `--group-switch` mode option and the slowdown
(kappa) ratio are retired — the legacy distance + slowdown rule of the sections
above is reproduced from the git history (e.g. commit 4371574, build with the
flags of the binary-scenario-map; the bench tool takes it as `--legacy-binary`).
The parameters live in `HermiteManager` (`group_switch_tide_sb`,
`group_switch_tide_bb`, `group_switch_tide_slope`): they appear in the startup
summary and in no binary dump or output column. The measured behavior and
the retained limitations are in the
[h4-group-switch criterion notes](h4-group-switch-criterion_notes.md) (the
campaign plan is retired; its history is in git).

Within its scope the gate is the condition for candidates with a bound
component, evaluated inside `groupedCriterion`
(an inline gate block inside it) on both sides, so form/break remain exact
inverses of one state function (the two rules divide the jurisdiction instead
of stacking, 2026-12-21):

1. **Candidate classification.** The two sides of the candidate root orbit are
   described by their own (root) orbit, read directly from the binary-tree
   nodes (a single star has none; a group contributes its outermost internal
   orbit — a plain binary group the binary itself, a deeper subtree its root
   orbit; the deeper levels are not parsed: the break side judges the root
   pair only since 2026-12-24). The gate is
   evaluated when at least one
   side is bound and the outer orbit is bound (`a > 0`) with a positive
   pericenter — hierarchical or penetrating (orbit-crossing) candidates
   alike: a penetrating configuration has a large tidal strength by
   construction, so it merges and BTLogH integrates it (its step adapts
   through the tree; the e-auto-adjusted step covers deep pericenters), and
   only a light perturber (R below the boundary) stays split. Any other
   candidate (two singles, unbound or degenerate outer orbit) follows the
   root rule (below) — the gate only vetoes merges. (The `K_enc`
   hierarchical precondition of the first version, `r_peri,o > K_enc
   r_apo,out,max` with `--group-switch-kenc`, was removed on 2026-12-21.)
   Within this scope the gate alone decides the candidate; no other rule is
   consulted.
2. **Tidal strength against the boundary.** On the own (root) orbit of each
   bound side k, `R_k = (M_other/M_k) (r_apo,own,k / r_peri,o)^3` (BTLogH
   paper Eq. 37), `R_min = min_k R_k`. Types: single–binary (the bound side is
   a plain binary, the other a star), binary–binary (two plain binaries),
   higher-order otherwise. `N_s = 32/ds_scale`. The boundary is the base
   value per type at `N_s` = 32 (S–B: the paper's; B–B: the production scan
   2026-12-22) times one step-scale factor,
   `boundary = boundary(32) (N_s/32)^(-group_switch_tide_slope)`
   (`HermiteManager::groupSwitchTide`; slope 4 reproduces the paper's
   binary–binary crossing 1.6e-3 → 5e-6 from `N_s` = 32 to 128, since the H4
   error does not depend on the substep number while the BTLogH error does;
   the default slope is 0 — the measured production-regime gain is
   1.3–4x, not 16x — so the boundary is the base value at any
   `ds_scale`): `--group-switch-tide-sb` 3e-7, `--group-switch-tide-bb` 1e-6
   (binary–binary and higher-order boundary; before the 2026-12-25 rename
   the names were `--group-switch-rc-sb/bb`, which read like the cluster
   core radius, which Rc also means in the literature; the production-regime
   scan of 2026-12-22 -- see
   `docs/h4-group-switch-criterion_notes.md` §3 -- moved the default from
   the paper's 1.6e-3, which over-splits under the production stepper:
   with the block step size the paper's re-start noise is absent and the
   merged representation wins down to a much lower tide; the
   conditional-resolve calibration of 2026-12-26 then set 1e-6, confirmed
   at t = 0.5 on 2026-12-30). Merging is the preferred
   side near and below the boundary: a merged group that turns out
   under-resolved is corrected by the AR energy threshold (the step
   controller shrinks ds, which lowers `R_c` through the scale factor only
   at a positive slope), while the split side cannot improve with any
   step size. Merged iff `R_min > R_c`. History — the tables of the first
   version (three entries per type plus eccentricity factors, replaced
   2026-12-21; lessons-learned 2026-12-21): single–binary
   (`--group-switch-rc-sb32/64/128`):
   3e-7 / 1.6e-6 / 1.6e-6, measured in the Hermite driver (merged BTLogH
   triple against split representation: they exchange their advantage at
   (2.7e-7, 9e-7) for `N_s` = 32 — the paper's value — and at (9e-7, 2.7e-6)
   for `N_s` = 64 and 128). Binary–binary (`--group-switch-rc-bb32/64/128`):
   1.6e-3 / 4.9e-5 / 5e-6 — the paper's values at 32 and 128 (crossings
   (9e-4, 2.7e-3) and (2.7e-6, 9e-6) reproduced), one cell above the paper's
   at 64 (replicate grid: (2.7e-5, 9e-5)); higher-order candidates use the
   binary–binary entries until scanned. Each type had an eccentricity factor
   (`groupSwitchEoFactor`): 1 up to a start eccentricity, rising linearly over
   0.1 in `e_o` to the tabulated multiplier, constant beyond. Single–binary
   (`--group-switch-eo-g32/64/128` = 50 / 3 / 3, rising from `e_o` = 0.1 to
   0.2): with an eccentric outer orbit the merged triple carries an error
   floor from the pericenter passage and the crossing moves to (9e-6, 2.7e-5)
   at `N_s` = 32 and to (2.7e-6, 9e-6) at 64 and 128 (flat in `e_o` from
   0.2 to 0.9). Binary–binary (`--group-switch-eo-g-bb32/64/128` = 10 / 10 /
   3.1, rising from `e_o` = 0.2 to 0.3): unchanged at `e_o` = 0.2; crossing
   (9e-3, 2.7e-2) from 0.3 on at `N_s` = 32, (2.7e-4, 2.7e-3) at 64 and
   (9e-6, 2.7e-5) at 128 (`e_o` = 0.5). Merged iff `R_min > R_c`. Not
   measured: `e_o` below the start of each rise beyond the grid points
   named, the factor for higher-order candidates, slowdown on (SD6 and SD4
   leave the circular crossings unchanged).
   **Retained limitation (2026-12-18)**: every entry of those tables was
   measured in the Hermite driver with the cap `dt_max` = P_min/3 (a merged group lands every
   third inner orbit), `-e 1e-4` and ten outer orbits — the AR integrator is
   re-started 10²–10⁴ times more often per outer orbit than in a cluster run
   or PeTar, where `dt_max` spans several outer orbits. In that regime the
   comparison reversed: an N = 500 cluster test with those tables made the
   gate's split decisions 5× costlier than the distance rule (the split
   centres of mass resolve the outer orbit with Hermite steps and restart
   their AR integration at every landing) and 20–1700× less accurate in the
   total energy error at equal times; isolated long blocks (`dt_max` = 8
   P_out) give merged 1e-6 … 6e-6 at the default `-e` 1e-10 against split
   4e-5 … 7e-3 for `e_in` = 0.9 (3.3e-7 for `e_in` = 0). The entries are
   therefore valid only for the paper-cap regime; the recalibration of the
   boundary in the production regime is recorded in
   `docs/h4-group-switch-criterion_notes.md` §3 (with the
   paper boundary the same N = 500 window gives max |dE/E0| 1.0e-6 … 1.9e-5
   in 6 of 7 seeds).
3. **Consequences of the criterion.** (i) A candidate below the gate
   boundary is not formed, and an existing group whose root orbit is below
   the boundary is dissolved at the next adjust: outside the gate's scope
   the break side applies the strength test at the group's root pair only
   (the per-node walk of 2026-12-22, checked recursively below the root,
   was removed 2026-12-24: the binding-sorted tree migrates weakening
   members outward to the root, and the walk's footprint on the validation
   population was nil, bitwise); a failing root breaks the group one tree
   level per adjust (the surviving branch stays a group).
   (ii) A formation candidate is evaluated on one-time states
   (predicted state of a partner that stepped in the block, selected inline
   in `groupSwitchFormCriterion`) instead of the stored states.
   (iii) No diagnostic or test options: the decision trace (`GS:` lines),
   the transition audit (`GSA:` lines) and the force merge/split override
   (`--group-switch-r2`) of the first version were removed on 2026-12-21 —
   `HermiteIntegrator` carries no diagnostic state. The matched controls of
   the tests are the boundary options themselves: `--group-switch-tide-sb 1e30
   --group-switch-tide-bb 1e30` keeps every gated candidate apart and the
   boundary `1e-30` merges every gated candidate (the controls force the
   gate branch only since the 2026-12-23 unification: the root rule compares
   in the opposite direction and shares the boundary).
4. **The root rule (out of the gate's scope; unified 2026-12-23).** The
   candidate pair is tested against the environment, not against a
   hierarchy: `R_env = pert_out d^3/(m1+m2)`, with `pert_out` the tide
   density of the group-c.m. external field
   (`COMM::Binary::calcPertFromForcePot` on the specific acc/pot) and d
   the current separation; merged iff `R_env < R_c(S-B, N_s)` (the
   single-binary boundary and the same N_s scale factor as the gate). One
   rule for bound and unbound (penetrating) pairs alike: R_env is the
   tide/binding ratio of the relative orbit, which the pair's total mass
   sets — no own orbit is needed (the retired slowdown ratio
   `kappa_org >= 1e-2` was the mass-scale-dependent equivalent,
   `R_env <= 1e-4 m1 m2/(m1+m2)`: 1e-7 at N = 500 equal masses, 5e-5 at
   unit masses). Tight pairs (apo <= r_crit; hyperbolic: apo = infinity)
   are the distance rule's; an empty environment (`pot_cm` = 0, or
   `acc_cm` = 0 for an isolated pair) merges. Formation and break use the
   same predicate (exact inverses); the break-side strength test is
   skipped at the first adjust after a transition (the start flag).
   Retained limitation: the decision is discontinuous at e = 1 for a
   penetrating candidate with a bound side — bound crossing orbit: the
   gate decides (a light perturber stays split); hyperbolic pair orbit:
   the gate is out of scope and the root rule merges the encounter (empty
   environment); pinned in the unit tests.

