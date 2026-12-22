# Output-meta sidecar for SDAR readers and sample tools — plan

Status: plan (open items only) — proposed 2026-10-31, extending the
PeTar-side mechanism (`PeTar/doc/output-schema-tagging-plan.md`, executed
2026-10-30) into SDAR. The generic layout-detection engine already lives in
`DictNpArrayMix` (sdar `tools/base.py`: `LAYOUT_PARAMS` / `layoutCandidates`
/ `layoutTier` / `_layoutMatches` / `detectLayoutKwargs`). This plan adds the
generic sidecar + concise-constructor layers on top of it and wires SDAR's
own sample tools (AR, Hermite) as producers.

Executed 2026-10-31: S1 (generic `output-meta/1` sidecar read/write,
`readAutoFile`, `resolvePathInput`, `enablePathInit` in sdar `tools/base.py`;
PeTar switched to the same format id, dual-accepting the pre-release id while
old fixtures exist; full PeTar functional smoke green after the switch), S2
(`sample/AR/ar.cxx` and `sample/Hermite/hermite.cxx` write `<input>.meta`),
S3 (`LAYOUT_PARAMS` + `@enablePathInit` on `SDARData`/`HermiteData`; AR
`.last` auto-read validated bit-equal against explicit kwargs; the sample
`hermite.mpfrc` variant fails to build from a pre-existing mpfr
`sqrt(Float)` issue, unrelated).

## Problem (SDAR-side)

- `sdar.SDARData` / `sdar.HermiteData` layouts depend on constructor kwargs
  (`slowdown`, `g_func`, `include_H_approx`, `time_measure`, `float_type`,
  plus the per-run `N_particle`/`N_sd` member counts). Readers must be told
  them; the skill currently instructs manual column-count probing.
- Sample producers (`sample/AR/ar.cxx`, `sample/Hermite/hermite.cxx`) write a
  par file but no machine-readable output-schema tag.

## Design

Layered, solver-neutral in SDAR; PeTar keeps its file-format semantics.

1. **Generic sidecar in `tools/base.py`** (one format shared with PeTar):
   - Physical format unchanged (`key = value` ASCII lines); format id
     `output-meta/1` (PeTar's not-yet-released `petar-meta/1` switches to the
     same id; its extra keys are producer-specific and ignored by the generic
     parser).
   - `DictNpArrayMix.writeLayoutMeta(fname, producer, version=None, **extra)`:
     writes `format/producer/version` plus one `layout.<param> = <value>` line
     per declared `LAYOUT_PARAMS` entry resolved on the instance (Python
     producers), plus caller-supplied extra keys (e.g. `layout.N_particle`).
   - `DictNpArrayMix.readLayoutMeta(fname)` (classmethod): parses the sidecar
     against the class `LAYOUT_PARAMS` (token → bool/int/float/float64/float128
     canonicalization), returning layout kwargs; non-declared keys are ignored
     (forward compatible); unknown/corrupt format raises ValueError.
2. **Concise constructor sunk into base** (generic core of PeTar's
   `enablePathInit`): `DictNpArrayMix.readAutoFile(path)` default dispatch =
     `.npy` → `load()`; ASCII → skip a leading non-numeric title line if
     present (SDAR ASCII outputs carry `printColumnTitleAscii` headers) else
     no skip; binary → `fromfile()` (offset 0). The class decorator
     `enablePathInit` moves to base; PeTar overrides `readAutoFile` with its
     snapshot-header offset/skip logic (petar stays in `petar.schema`).
3. **Producers — sample tools**: `sample/AR/ar.cxx` and
   `sample/Hermite/hermite.cxx` write `<par file prefix>.meta` next to the
   par file at startup: `producer = sdar-ar|sdar-hermite`, SDAR version,
   compile-time flags (AR_TTL, AR_SLOWDOWN_TREE, AR_G_FUNC_*, USE_MPFRC)
   expressed as the reader kwargs they imply, and the runtime layout options
   (`slowdown`, `time_measure`, `g_func`, `include_H_approx`,
   `layout.N_particle` / `layout.N_sd`).
4. **Reader declarations**: `tools/ar.py::SDARData` and
   `tools/hermite.py::HermiteData` declare `LAYOUT_PARAMS` (enumerable build
   params only; `N_particle`/`N_sd` are per-run counts — sidecar-only, not
   enumerated) and get `@enablePathInit` (from base), giving
   `SDARData('data')` / `HermiteData('data')` with sidecar-first kwargs.
   Petar's `petar.SDARData` / `petar.HermiteData` (already decorated) inherit
   the declarations and start resolving their layouts too.

## Open items

- **O1** `N_particle`/`N_sd` are sidecar/explicit-only (unbounded) - as
  designed; `layout.N_sd` describes the FINAL `.last` dump (written after the
  final writeBinary; a later key line overrides the startup one in the parser).
- **O4** Hermite full auto-read: the sample's `.last` is the inner-AR dump
  (read via `SDARData`) and the stdout ASCII stream carries per-record varying
  group counts - `HermiteData` concise reads stay kwargs-explicit for now; a
  hermite-side AR-style sidecar or a dedicated dump would close it.
- **O5** closed 2026-12-17: `hermite.mpfrc` builds again (the failing calls were
  qualified `std::sqrt`/`std::abs` on `Float` in `src/Hermite/`; now unqualified,
  guarded by `sample/test`'s `group_switch_test.mpfrc`).
