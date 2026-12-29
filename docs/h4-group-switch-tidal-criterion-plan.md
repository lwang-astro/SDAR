# Tidal-strength switching between BTLogH groups and the Hermite domain — plan

Status: plan (open items only) — proposed 2026-12-17. The criterion, its
design decisions and measured behavior are implemented and recorded in
`docs/h4-group-switch-criterion_notes.md` (distilled 2026-12-29); the
full campaign history is this file's git history through 499e (its §1–§8
design and test records and the §10 item histories — section references
from other documents resolve there); run data under `/tmp/gs_*` and
`~/localdata/SDAR_BLogH/trisb_scan/`.
Target code: `src/Hermite/hermite_integrator.h`, `sample/Hermite/`,
`sample/test/`. Related notes: `legacy_group_criteria_notes.md`,
`ecc-auto-step_notes.md`, `ar-controller-roundoff-floor_notes.md`.
Lessons: 2026-09-29 … 2026-12-29 (palindrome attribution … attribution
domain).

## Open items

1. **Recalibration in the production regime** — the boundary values
   (sb/bb) against the production error budget. The channel to budget
   against is the eta-independent bounded cluster wander (the same
   class in the standalone driver and PeTar; note §3), so the
   standalone cluster numbers can be used directly. Includes the
   higher-order (type-2) boundary (item 3) and the ds-scale
   cross-validation of the slope (the boundary = value · ds-scale^slope
   is exact in code; the power law is calibrated only at ds-scale = 1).
2. **AR controller residuals**: the κ_root / ds-estimator mismatch of
   the paper-cap regime (κ_root ~ 1e4 … 1e13, not re-measured).
3. **Higher-order systems**: the higher-order type uses the B–B
   boundary until dedicated mini-grids (re-measured in the regime of
   item 1).
4. **ecc-auto-step defaults** (n_sub, e_thr, ΔE; on or off by default):
   the options are exposed in both drivers (petar keys
   `--btlogh-ecc-auto-step*`, default off, af47eab); the default-on
   question and the values remain open — after TS4 (f, i) (the test
   design is in the git history, §6.4 through 499e).
5. **Time-symmetry tiers T2/T3** (check cadence of merged groups; span
   rule with trial-and-rollback for distance-driven transitions) — the
   design sketches are in the git history (§4 through 499e); decide
   after palindrome measurements on the chatter systems (§6.6 there).
6. **PeTar phase go/no-go** — see the deferred-phase section below.
7. **AR controller's asymptotic step vs landing cadence**
   (3.0e-10 at 0.7 P_in landings against 2.6e-9 at 1.8 P_in, same
   entry step) — attribute before touching.

## PeTar migration (deferred phase)

The options are migrated (tide + ecc-auto-step in petar's hard-layer
CLI, 4823e37/af47eab) and a functional smoke plus a same-cluster
comparison passed (2026-12-29: bounded wander, eta-flat, no jumps —
/tmp/gs_item1/petar_cluster and /tmp/gs_item1/item1b). Remaining before
the sync is signed off:

- the monopole changeover risk (review S5): PeTar's changeover-weighted
  c.m. kernels (`src/hermite_interaction.hpp` ~L308: `kp` uses the
  c.m.'s changeover while `k`/`kdot` use the single's — a pot-only
  asymmetry against the mirror kernel; `src/ar_interaction.hpp` ~L473
  has a dangling commented-out flag check) — an A/B with the momentum
  monitor and energy (softening on and off) must pass;
- T3 and the cluster comparison in PeTar;
- the c.m.-step cost mechanism applies to PeTar's hard layer unchanged
  (resolved on the SDAR side by the monopole change — verify the cost
  transfers);
- BSE interrupts with longer-lived merged groups; validation by
  extending T3 and the functional smoke.

## References

- Paper: `~/write/Astrophysics/BTLogH/r1/paper.tex` §4.4 (`sec:boundary`,
  Eq. `eq:tide`), §4.2.1 (`sec:bb_coupled`), §3.6 (`sec:ds_ecc`), §4.2.3
  (`sec:peri_guard`); `REVISION_NOTES.md` §10.27–10.28, §18.1–18.9, §19.
- Data: `~/localdata/SDAR_BLogH/trisb_scan/` (stems `tide.*`, `tri.v2.*`,
  `bbt.*`; `quadgc.*`), `/tmp/gs_*` (this plan's campaigns).
- Code: `src/Hermite/hermite_integrator.h` (`groupedCriterion`,
  `checkNewGroup`, `checkBreak`, `groupSwitchTide`,
  `calcFarPertTideRatio`, `checkGroupResolve`),
  `src/Hermite/neighbor.h`, `src/Hermite/ar_information.h`,
  `src/AR/symplectic_integrator.h` (ecc-auto-step),
  `sample/Hermite/hermite.cxx` (options), `sample/Hermite/ar_interaction.h`,
  `sample/test/group_switch_test.cxx`,
  `sample/test/group_switch_bench.py`; PeTar `src/hard.hpp`,
  `src/hermite_interaction.hpp`, `src/ar_interaction.hpp`.
- Notes: `docs/h4-group-switch-criterion_notes.md` (the implemented
  criterion — the owning note for this plan's completed items),
  `docs/legacy_group_criteria_notes.md`, `docs/ecc-auto-step_notes.md`,
  `docs/ar-controller-roundoff-floor_notes.md`; lessons-learned
  2026-09-29 … 2026-12-29.
