# SDAR Project Guidelines

SDAR (Symplectic, Drift, Acceleration, Regularization) is a C++11 header-only library for solving gravitational few-body problems. It is the close-encounter and multiple-system integrator inside PeTar.
[Full documentation](https://lwang-astro.github.io/SDAR/docs/html/index.html) (CI-built from `master`; local: `cd docs && doxygen doxygen_config`)

## Build and Test

`src/` contains only headers; executables are built from `sample/` subdirectories:

```bash
make -C sample/Kepler    # keplerorbit, keplertree
make -C sample/AR        # AR integrators (default flags build the .sd.cm variants)
make -C sample/Hermite   # hermite plus its variants
make -C sample/test      # unit tests
make -C tools            # installs the Python tools to ~/include/sdar/
```

**Compile flags**: `-std=c++11 -I../../src -I./ -O2 -Wall`. Add `-g -O0` for debug builds.
Feature selection is compile-time (`-D`), so each flag set produces a different binary — variant names, build targets, and per-variant prerequisites are in the [skill's binary-scenario-map](.github/skills/sdar-fewbody-integration/assets/binary-scenario-map.md).

### Feature flags

- `AR_TTL` — Time-Transformed Leapfrog (vs LogH default)
- `AR_SLOWDOWN_TREE` — hierarchical slowdown for binaries
- `AR_KDK_PERT` — KDK perturbation scheme
- `USE_MPFRC` — arbitrary precision via MPFR (requires `-lmpfr -lgmp`)
- `AR_G_FUNC_BLOGH` / `AR_G_FUNC_BTLOGH` — g-function method; exactly one per build (mutual exclusion enforced in `src/AR/g_func.h`). See `docs/hierarchical_blogh_impl_notes.md`; the last version implementing the removed variants is at git tag `gfunc-archive`.

## Architecture

Three namespaced components in `src/`, all header-only:

| Namespace | Directory | Purpose |
|-----------|-----------|---------|
| `COMM::` | `src/Common/` | Float type, List container, ParticleGroup, BinaryTree (Kepler conversion), Vector3/Matrix3, KDTree, I/O |
| `AR::` | `src/AR/` | Time-transformed symplectic integrator (LogH/TTL) with slowdown method |
| `H4::` | `src/Hermite/` | Hybrid 4th-order Hermite + AR integrator for global few-body systems |

`H4::HermiteIntegrator` wraps multiple `AR::TimeTransformedSymplecticIntegrator` instances — one per close subsystem detected by group analysis.

Both integrators are heavily templated: users provide particle, interaction, perturber, and information types.
See `sample/AR/` and `sample/Hermite/` for concrete instantiation patterns.

## Key Conventions

- **`COMM::List<T>` not `std::vector`**: Three modes — `copy` (own + track origin), `local` (own only), `link` (external data). Used throughout for particle management.
- **Compile-time feature selection**: Features are `#define`-gated, not runtime. Each `-D` flag produces a different binary.
- **Binary + ASCII I/O**: All data classes implement both `writeBinary`/`readBinary` and column-formatted ASCII output.
- **`Float` type**: Aliased in `src/Common/Float.h` — defaults to `double`, optionally `mpfr::mpreal`.
- **Python tools**: Post-processing package in `tools/`. Install with `make -C tools`, then `import sdar`. See `sample/data_analysis.ipynb` for usage patterns.
- **Match the surrounding code**: before adding or changing a definition, read the definitions next to it and copy their form — alignment, naming, capitalization, comment voice. Import no style from elsewhere and reformat no untouched lines.
- **IOParams help text — format** (`src/Common/io.h`): `description` is cut at every `;`; each segment is one `-h` line, and the value-echo line (`print()`) shows the first segment only. So the first segment is a short stand-alone name, every segment stays under 60 characters, `;` is used only as that line break (never as sentence punctuation), and listed choices get one segment each (`; 0: off; 1: on`). Check: `<binary> -h | awk 'length > 100 && (/^ *--?[a-zA-Z]/ || /^ {30}/)'`.
- **IOParams help text — content**: it guides users. Plain, concise, and stable — what the option does and how to choose it; no dates, version or commit references, or change narrative (why a default moved, what a test found). Those belong in the commit message or a reference note.

## Running Integrations

The [sdar-fewbody-integration skill](.github/skills/sdar-fewbody-integration/SKILL.md) is the authority for standalone runs: input format, AR/Hermite variant selection, build and rebuild rules, run-safety gating, and Python post-processing. It is self-sufficient — no other file needs to be read to complete an integration.

## Lessons-Learned Capture

This process is canonical here and shared with the PeTar workspace (PeTar's `AGENTS.md` defers to it).

After each non-trivial task (integrator change, bug fix, simulation debugging, workflow change):

1. **Reflect**: did anything go wrong? A mistake, a misleading assumption, a silent failure, a confusing error message?
2. **If yes**: append the finding directly to [.github/skills/sdar-fewbody-integration/assets/lessons-learned.md](.github/skills/sdar-fewbody-integration/assets/lessons-learned.md) under the appropriate category, with **Mistake** / **Root cause** / **Prevention rule**, matching the entry style already present. Before appending, grep the index (`grep -n '^### ' <lessons file>`) for a similar existing entry — extend/update that entry instead of appending a near-duplicate; place new entries chronologically inside the correct category and keep the file's Categories list in sync (it is the retrieval path once the file grows). **Title each entry `### <date>: <one-line rule>`** so that `grep -n '^### ' lessons-learned.md` is a complete index — do not split the file into per-lesson files (split trigger is in the maintenance doc below). Do not delegate this.
3. **If no**: no action needed.
4. **Periodically**: review entries and promote well-validated patterns into `SKILL.md` as hard rules. **Promote at once** when a prevention rule must steer routine writing (code style, comments, help text) — a rule left only in this file is not read at edit time and did not stop a repeat within four days (2026-12-21 → 2026-12-25).

Lessons rooted in SDAR code (`src/`, `sample/AR`, `sample/Hermite`, `tools/`) belong here — even when discovered inside a PeTar session.

**Before changing any customization file** (`AGENTS.md`, agent definitions, `SKILL.md`, assets) — in either repository — read [PeTar `.github/skills/README.md`](../PeTar/.github/skills/README.md): it owns the design goals, layering rules, update rules, and health-check procedure for the whole workspace.

## Repository Rules

- Never commit or push autonomously: every commit needs explicit user confirmation for that specific change first — reporting finished work is not authorization.
- Bump `VERSION` in every commit: run `bash get_version.sh` from the repo root (no
  executable bit; it writes commit-count+1 and preserves the `e` experiment
  suffix automatically) and stage `VERSION`.
- Prefer repository-relative tracked files as inputs; never rely on untracked local files for test logic.

## Documentation

Doc taxonomy (mirror of PeTar `AGENTS.md` → "Doc & Plan Organization"): every md in `docs/` is a **plan** (`plan` in the name, open items only; executed sections get an executed-marker and are distilled to lessons/reference notes; closed-item records never live in the plan — no "Closed items" section, at most a one-line pointer per closed item), a **registered reference note** (listed below, with a one-line status header stating its nature — implementation notes, theory reference, or legacy-behavior record), or **temporary** (distill to lessons then delete). Unclassified notes are a defect.

Routing (same rule as PeTar): **lessons-learned is the default** — anything with the Mistake / Root cause / Prevention shape ("what went wrong, why, how to avoid"). Reference notes take only mechanism/design documentation of implemented or removed code ("how/why does the code behave this way"). Boundary unclear → lessons.

- [Doxygen docs](https://lwang-astro.github.io/SDAR/docs/html/index.html) (CI-built from `master`; local: `cd docs && doxygen doxygen_config`)
- [Local docs](docs/html/index.html)
- `docs/step_size_effect_logh_notes.md` — theory + implementation reference: LogH/TSI hyperbolic step-size S-criterion (Wang & Nitadori 2020; S<1 or phase transition: pseudo-branch T−U=H, H=NaN, dt<0), the LogH sum-gauge hyperbolic branch's violation S=π/(32(e−1)) with merger-case numerical closure, the fix design basis, its 2026-10-23 implementation (S-cap) with deterministic + production validation, and the residual LogH-path recovery-injection limit-cycle mechanism
- `docs/etot_sd_ref_corruption_fix_notes.md` — investigation record + implemented-fix mechanism: sd-energy gauge (`etot_sd_ref_`) corruption (root-caused 2026-10-21: `later`-frozen ds one-step injection + full-weight SD work credit; grant-layer fix, κ-weighted credit, `control_error_abs` criterion, gated floor repair, NaN-block removal), N=1000 production validation; 2026-11-03 extension: SD-gauge weighting of impulsive natal-kick energy at change-branch interrupts (root-CM transient credit vs measured drop, `sd_kick_credit_pending` fix, H4 path only)
- `docs/hierarchical_blogh_impl_notes.md` — implementation reference: current-code BLogH/g-func mechanism, Scheme G, retained limitations
- `docs/hierarchical_blogh_theory_notes.md` — theory reference + development history (§5.7 executed 2026-09-12, commit `9b40e8e`)
- `docs/legacy_group_criteria_notes.md` — group-criteria reference: legacy group form/break criteria (scheme removed 2026-10-01; kept for comparing old runs) and the unified tidal-strength group-membership criterion of the Hermite driver (unified 2026-12-23, no mode option)
- `docs/ecc-auto-step_notes.md` — implementation reference: ecc-auto-step (the “e-auto-adjusted step”), BTLogH-only pericenter step subdivision of the AR integrator (runtime options, default off; mechanism, design decisions, measured behavior, retained limitations)
- `docs/ar-controller-roundoff-floor_notes.md` — implementation reference: round-off floor of the AR step controller's per-step energy monitor (2026-12-18) — group-frame coordinate rounding eps|x|/r at deep pericenters, the `adaptive ds below time resolution` abort it caused, the floor formula and when it changes behaviour, validation, retained limitations and the other members of that abort family
- `docs/h4-group-switch-criterion_notes.md` — implementation reference: the tidal-strength group-membership criterion (unified root rule + gate, boundary family, monopole c.m. force, conditional resolve), the measured error budget (eta-independent bounded cluster channel, both drivers; isolated-cell eta^4 truncation), and retained limitations; the owning note of the retired plan `docs/h4-group-switch-tidal-criterion-plan.md` (closed 2026-12-30, history in git; the environment-gated BSE-interrupt check is a stated limitation of the note)
