# lean — the rigor harness

Retrospective formalization of the project's load-bearing math claims:
work backward from implemented engineering to the implicit mathematical
contracts it rests on, then verify them in Lean 4 + mathlib. Theory-level
unit tests, sibling of `tests/`.

## Taxonomy

Four active stages, promotion-driven, plus a curated archive:

| Stage | Where | Contract |
| --- | --- | --- |
| **protolemmata** | `Protolemmata/**/*.md` | Informal briefs, conjectures, design arguments, and candidate statements. Expected to change; not compiled. |
| **enthymemata** | `Enthymemata/**/*.lean` | Statements are real and **compile**; proofs may still apologize (`sorry`). An enthymema suppresses a premise — these suppress proof steps. |
| **lemmas** | `Lemmas/**/*.lean` | Verified, reusable results with no apologies and no dependency on `Enthymemata`. |
| **theorems** | `Theorems/**/*.lean` | Verified results whose consequence and stability merit treatment as named project deliverables. The distinction from lemmas is curatorial, not a Lean keyword distinction. |
| **archeion** | `Archeion/` | Superseded or retired material preserved with provenance. A side exit from the active path, not a maturity stage; not compiled. |

An enthymema becomes **eligible for promotion** when it stops apologizing.
After its statement and dependencies pass semantic review, move the file (or
the finished declarations) to `Lemmas/`. Declaration names and namespaces
never change on promotion — stage is location, not identity. Promotion from
`Lemmas/` to `Theorems/` is optional and deliberate: most verified results
remain lemmas. Material may instead leave any active stage for `Archeion/`
when it is superseded or retired.

## meta-CI

`scripts/meta-ci.ps1` enforces the taxonomy:

The script prefers the portable Lake executable under
`$env:PORTABLE_ROOT\elan\bin`, then falls back to `lake` on `PATH`. When it
uses the portable executable, it supplies a process-local `ELAN_HOME` if the
calling process inherited a stale environment snapshot.

1. `lake build` green — all active formal stages must compile (enthymemata owe
   proofs, never statements).
2. Each active aggregate (`Lemmas.lean`, `Theorems.lean`, and
   `Enthymemata.lean`) reaches every `.lean` file in its stage through its
   recursive import closure, so hierarchical module barrels are supported and
   a draft cannot silently evade the build.
3. Active Lean source uses scoped Mathlib modules; the `import Mathlib`
   umbrella is forbidden.
4. The verified stages never apologize: no `sorry` token in their Lean source
   (including comments), no `axiom` declaration, and no `import Enthymemata.*`
   — an import could launder a sorried dependency into a verified result
   without the token appearing. An axiom is the apology the `sorry` grep
   misses: it compiles, and only `#print axioms` shows it. `Lemmas` also
   cannot depend upward on `Theorems`.
5. Enthymema ledger: each file is `unstated` (no declarations yet),
   `apologizing(...)` (sorries and axioms outstanding: `apologizing(2)`,
   `apologizing(axioms: 3)`, `apologizing(1, axioms: 3)`), or `PROOF-CLOSED`
   (declarations, no sorry and no axiom — a candidate for semantic review and
   promotion, not an automatic endorsement). Import-only hierarchical barrels
   are omitted from the ledger.

Flags: `-Validate` makes ledger notices fail (strict mode); `-NoBuild` skips
the compile gate (CI runs it after lean-action has already built);
`-AuditAxioms` queries the Lean kernel's exported axiom table across every
compiled declaration in `Lemmas`, `Theorems`, and `Enthymemata` and fails if
any verified or `PROOF-CLOSED` module depends (directly or transitively) on
any axiom outside `{propext, Classical.choice, Quot.sound}`.

## Import discipline

Lean modules import the narrowest stable public Mathlib modules that own the
declarations, notation, and tactics they actually use. Active source must not
use the `Mathlib` umbrella; `scripts/meta-ci.ps1` enforces that boundary.

- Add a scoped import when a new dependency first arises rather than loading
  likely future dependencies in advance. Import tactics explicitly, such as
  `Mathlib.Tactic.NormNum`.
- Prefer a declaration's owning public module (or a coherent public feature
  module) over an unrelated transitive import. The goal is an intentional,
  stable dependency boundary, not the smallest accidental import closure.
- Compile the affected module directly after changing its imports. When code
  stops using a feature, remove the corresponding import and compile again.
- Apply the same discipline to Lean examples in `Protolemmata/`, so
  promotion into an active stage does not reintroduce the umbrella.
- Mathlib's prebuilt files are unpacked for the whole library in the shared
  packages folder (see Build notes), so a new scoped import needs no fetch.
  If `lake build` starts compiling `Mathlib.*` modules, stop it and restore
  the files as described there.

## Build notes

- Toolchain: Lean 4.32.2 + mathlib v4.32.2.
- Packages: the repository keeps Lake's defaults and names no machine path.
  `lake-manifest.json` pins every package's revision; the checkouts and their
  build files live once per machine in a shared store,
  `$PORTABLE_ROOT\lean\packages\<mathlib version>\<package>`, shared with
  `prime-lm/lean`. `scripts/use-shared-packages.ps1` points Lake there by
  writing the git-ignored `.lake/package-overrides.json`, after checking that
  each store checkout sits on the pinned revision (Lake does not check that
  for a package given by a folder). `scripts/meta-ci.ps1` runs it before any
  lake call. After deleting `.lake`, run it before a bare `lake build`, which
  would otherwise clone Mathlib into `.lake/packages`. Without
  `PORTABLE_ROOT` the project builds as a stock Lake project.
- Restoring build files: Mathlib's packed cache is the folder named by
  `MATHLIB_CACHE_DIR`, shared by every Lean project on the machine.
  `lake exe cache unpack` restores every module it holds without the network;
  `lake exe cache get` downloads what is missing. Do not run
  `lake exe cache clean` while another project uses another Mathlib version:
  it deletes every packed file the current version does not use.
  `LAKE_NO_CACHE=1` stops `lake build` downloading a Reservoir archive for a
  dependency whose build folder is missing. Before a first build, run
  `lake build --no-build <imported Mathlib modules>`: it builds nothing and
  names any module that is not up to date.
- Upgrading Mathlib: `scripts/upgrade-mathlib.ps1` (its help has the
  details). This project upgrades first: `-Version v4.36.0` prepares offline
  (a new, empty version folder in the store; `lean-toolchain`, `rev`, and a
  temporary `packagesDir` naming that folder in both `lakefile.toml` and
  `lake-manifest.json`, since `lake update` ignores the overrides file and,
  with only the lakefile changed, would rename the old folder away from every
  project still on it). Adding `-Update` runs `lake update`, which downloads:
  Lake clones the packages and Mathlib's post-update hook runs
  `lake exe cache get`. The script then restores Lake's defaults, cuts
  Mathlib's git history to the pinned commit and rewires. `prime-lm/lean`
  follows when ready, offline and without `lake update`:
  `upgrade-mathlib.ps1 -ProjectDir <prime-lm>/lean -From <ThermoMapper>/lean`.
  Delete a version folder once no manifest pins it.
- The `Mathlib` umbrella was measured at 5–12 min to elaborate cold and about
  a minute warm in this harness; scoped imports also make dependency changes
  reviewable.
- `SimpleGraph.symm` and `SimpleGraph.loopless` are `Std.Symm` and
  `Std.Irrefl` structures; tactic proofs need `constructor` before `intro`.
- The mathlib standard linter set is on; the copyright-header linter is off
  (`lakefile.toml`).
- The `.github/workflows/` here are inert while `lean/` lives inside the
  monorepo — GitHub only honors workflows at a repo root. They activate if
  this directory is ever split into its own repository; until then,
  `scripts/meta-ci.ps1` is the gate.
