# CP-UMAT improvement plan

Living document. Several people and LLM sessions work from it. Update the status
tables and the log (section 11) whenever something is verified, implemented or
validated. Line numbers refer to `master` at `0d730dd` and will drift; search by
routine name when a line no longer matches.

Last updated: 2026-12-18 (initial version, nothing implemented yet).

## 1. How to use this document (read first, every session)

1. Read sections 1-4 and the item you are about to work on. Do not start an item
   whose dependencies (section 6) are not `Done`.
2. One item = one branch = one pull request. Branch names are given per item.
   Never push to `master`; open a pull request and wait for the `unit-tests`
   check.
3. Test first (section 5). Write the failing test, see it fail for the stated
   reason, then fix.
4. Treat claims marked **unverified** as hypotheses. Verify before building on them.
5. Do not commit or push unless the user asks. Report what you changed.
6. When you finish or stop: update the item status, add a log entry (section 11),
   and record anything unexpected under "Open questions" (section 10).

Status values: `Todo`, `In progress`, `Blocked`, `Done` (merged), `Dropped`.

## 2. Environment and tooling

| Topic | Fact |
| --- | --- |
| Upstream | `github.com/ICAMS/Crystal_Plasticity_UMAT`, branch `master`. Maintainer: A. Hartmaier. Write access granted; contributions go through pull requests. |
| Old repo | GitLab `hartmajg/cp-work` is inactive. Its `materials/` YAML pipeline is not on GitHub; materials now come from `ICAMS/mat-data` via `mat-data-handler`. |
| Source | `src/` (current UMAT), `src-legacy/` (reference copies, not built by tests). `umat.f` pulls in the other `.f` files by include. |
| CI | `.github/workflows/unit-tests.yml`: Ubuntu 24.04, `gfortran`, `python -m unittest discover -s tests/unit -p 'test_*.py'`. Job name `unit-tests`. Branch protection on `master` has been requested from the maintainer; status: pending. |
| Unit tests | `tests/unit/` (unittest, standard library only). Currently 11 tests, 3 `expectedFailure` (polar decomposition). Needs `gfortran` with OpenMP. |
| Fake Abaqus driver | `tests/unit/umat_fake_driver.f90`, wrapper `scripts/run_fake_umat.py`. Calls `UMAT` directly for a material point. Standard materials only (ids 1-4: aluminum, copper, ferrite, austenite). |
| Abaqus | Student version on a separate Windows laptop. Used for integration benchmarks and validation. Not available in CI or on the Linux machine. Model-size limits of the student licence are **unverified** against the benchmark meshes (item T5). |
| Compilers | Development and CI use `gfortran` 13. Abaqus uses Intel Fortran (`-qopenmp` in `src/abaqus_v6.env`). Passing under `gfortran` does not prove the Intel build behaves the same. |
| Integration tests | `tests/integration/test_{bkfa,bkow,bkchab,int_sup}/` each with `RunBenchmarkModels.py`, `GenBenchmarks.py`, `*_Ref.csv`. Run by hand with `abaqus cae noGUI=RunBenchmarkModels.py` (see `tests/README.txt`). The `source-ref` folders mentioned in that README are not in the repo; the reference CSVs are the only stored reference, and **how they were generated (code version, flags) is unknown**. |

Driver quick reference (arguments: steps points material load strain dtime temp orientations order):

    python3 scripts/run_fake_umat.py --steps 5 --points 16 --threads 4 --material copper --load shearxy --strain 1e-2
    python3 scripts/run_fake_umat.py --points 24 --threads 4 --orientations mixed --order shuffled --history /tmp/h.csv

`scripts/run_fake_umat.py` builds without an optimisation flag (`-O0`); do not use it for timing.
Load cases: `ux uy uz shearxy shearxz shearyz`. The `ux` case is uniaxial strain (no lateral contraction) and requests cutbacks at moderate strain; use shear for long histories.

Strict build, which finds problems the normal build hides:

    gfortran -fopenmp -frecursive -ffixed-line-length-132 -O0 -g -fcheck=all \
        -ffpe-trap=invalid,zero,overflow -J <builddir> src/umat.f tests/unit/umat_fake_driver.f90 -o <builddir>/drv

## 3. Verified facts about the code (used by the plan)

- State layout (`umat.f` header): SDV41-149 `IVB0, IVB_bk`; SDV162-166 temperature-dependent C11, C12, C44, tau0, Adir; SDV167 equivalent plastic strain; **SDV168-176 spare**; SDV177+ backstress history (Chaboche stores 3 terms per slip system). `nstatv` is 240 in the driver.
- Backstress update: `umat_solve_phase` (`umat.f` ~240-275) first solves the stress with the backstress `IVB_bk` from the start of the increment, then calls `sub_bk_evolution` (`mod_material.f` ~1340-1390), which updates it with **forward Euler**: `chi = chi + dchi*dtime`. The coupling in the solve is therefore explicit (staggered).
- The backstress enters the flow rule as `tau - IVB_bk` in `sub_flow_harden_std` (`mod_material.f` ~1087) and `sub_flow_harden` (~1193, ~1251).
- Jacobian sign mismatch: the flow rule uses `dsign(1, tau - IVB_bk)` but the hardening Jacobian terms use `dsign(1, tau(js))` at `mod_material.f` 1103, 1105 (std path) and 1209, 1211, 1299, 1301, 1319, 1321 (general path). They differ when `|IVB_bk| > |tau|` with opposite sign, e.g. at load reversal. The variant near line 1280 has no backstress in the flow rule at all; whether backstress combined with that superalloy path is meant to be supported is **unverified**.
- Backstress is only active when `Iwkcoup_bk /= 0` (1 Frederick-Armstrong, 2 Chaboche, 3 Ohno-Wang). TRIP (`Iwkcoup_trip`), gradient (`_grad`), internal stress (`_int`) and superalloy (`_sup`) act through `wkcoup_effect` (`IVB_gnd`, `IVB_trp`, `IVB_cl/m/kw`), never through `sub_bk_evolution`. They interact with the backstress only via the shared flow rule.
- `-fcheck=all` aborts in `cal_nrmatrix_ctx`: `gp%eqM6nGv1 = matmul(gp%dGv1_dIVB(:,1:N_slip), ...)` at `mod_stress.f` 1399 assigns a 12-column result into a 60-column array ("array bound mismatch for dimension 2 (60/12)"). The non-ctx version has the same pattern at `mod_stress.f` 885. Whether the unwritten columns are ever read is **unverified**.
- `ie` and `ig` are module-level globals (`mod_gaussp.f` ~85, marked "should not be global"), set at `umat.f` 201-202 (`ie = noel`, `ig = npt`). The driver passes `NPT = 1` for every point, so a race on `ig` cannot show up in the driver.
- The driver's "shuffled" order uses `1 + mod(37*p+11, p)`, which equals `1 + mod(11, p)`. For 24 points only the first 11 positions are permuted. Other driver defects: `getoutdir` returns the macOS path `/private/tmp`; the history array is always allocated; strided slices create array temporaries.
- Temperature: `umat.f` 203 uses `temp_cur = max(temp, temp_min)`, i.e. the temperature at the **start** of the increment; `dtemp` is only passed through. Temperature-dependent parameters exist (slopes in `mapping.csv`, SDV162-166) but nothing rescales state when they change.
- `polar_decomp` (`other_code.f` 417, called at line 21) is verified only for identity, rigid rotation, dilation and uniaxial stretch. Three cases are `expectedFailure`: three distinct stretches, rotated nonuniform stretch, simple shear (negative cubic discriminant clamped to zero; single-precision constants). Whether production paths hit these cases is **unverified**.
- A numerical check: copper, `ux`, strain 1e-6 gives s11 = 0.247, s22 = 0.147 MPa, equal to C11 and C12 times strain for the driver's constants.
- Performance claims in `docs/performance.md` (133 us per call, gprof shares) are the author's measurements and are **unverified**. The code-level claims in it (forward Euler backstress, sign mismatch, unused `STFtk_66_ctx` at `mod_stress.f` 1441 and 1615) were checked and hold.

Known issues referenced by id (from `CHANGELOG.md` and the 2026-04-18 notes of the former GitLab tracker; the GitLab issue texts could not be read, so the notes are the source):

| Id | Issue | State |
| --- | --- | --- |
| K1 | Chaboche: reference parameters give unstable Newton-Raphson; FA/OW values used as workaround | Open |
| K2 | Temperature-dependent parameters not fully implemented; `TMF-A3` test missing | Open |
| K3 | Superalloy: problems in the generated `.inc` file | Open |
| K4 | Gradient plasticity errors in all tested Abaqus versions | Open |
| K5 | TRIP untested | Open |
| K6 | Austenite `Qact` entered by hand | Unverified |
| K7 | Global `fem_` fields in `wk_coup_bk` should move to the SDV stack | Probably fixed (`mod_wkcoup.f` no longer uses `fem_*`; unverified) |
| K8 | Global `ie`/`ig` in `mod_gaussp` | Open (item C4) |
| K9 | Parameter mapping from an old version, problems for some parameters | Partly addressed |
| K10 | Standard-material tests pass; small numerical errors with Abaqus v6.14 | Unverified (T5) |

## 4. Principles

- **Test driven.** Every change starts with a test that fails for the right reason (section 5).
- **Small, reviewable changes.** One concern per pull request. Refactors and physics changes never share a branch.
- **Results must not move silently.** Pure refactors and performance changes must reproduce the baseline to round-off. Physics changes must state which results are expected to change, and by how much, before the change.
- **Verification vs validation.** The driver and CI verify that code does what was intended. Abaqus validates against the benchmarks and against the real global solve (section 7).
- **Do not break combinations without tests.** Models are combinable through flags. A change to shared code (flow rule, Jacobian) must state which flag combinations it affects and test the ones the driver supports.

## 5. Test strategy

| Tier | What | Where | Runs in CI |
| --- | --- | --- | --- |
| 1 | Pure routines in isolation (for example a backstress update, an inverse, a scalar solve) | `tests/unit/` | yes |
| 2 | Single-point driver tests: analytic elastic response, symmetries, load reversal, thread equivalence | `tests/unit/` | yes |
| 3 | Baseline regression: candidate vs baseline output of the driver (history files) within round-off | `tests/unit/` or `tests/regression/` | yes (design in T1) |
| 4 | Strict build: `-fcheck=all -ffpe-trap` run of tiers 2-3 | CI job (T2) | yes |
| 5 | Abaqus benchmarks against `*_Ref.csv`, plus convergence of the global solve | laptop | no, manual |

Conventions:

- Python `unittest`, standard library only (keeps CI free of dependencies). Fortran helpers are compiled by the test itself into a temporary directory, as the existing tests do.
- Known defects are committed as `expectedFailure` tests that name the item id. The fix removes the marker (an unexpected success fails the suite, which prompts the removal). This keeps CI green on the red-test commit. Precedent: `tests/unit/test_polar_decomp.py`.
- Tolerance for comparisons: `max(1e-10, 1e-10 * max(|ref|, |actual|))` unless an item states otherwise. Looser tolerances need a written reason.
- A test that cannot fail is not a test. For each new test, record in the pull request how it was seen to fail.
- Compiler errors are failures, never skips. Set `FC` to select the compiler.

Regression baseline (item T1): generate driver history files from the unmodified
`master` for a fixed matrix of cases (material x load x orientation mode x
threads) **before** the first source change, and keep a way to regenerate them
from a given git ref.

**Decision (T0): commit golden files; add base-ref comparison later.** The golden
files in `tests/regression/baseline/` record what `master` at `0d730dd` computes.
They do not claim the numbers are correct: they detect unintended change, so a
refactor or speed-up can show that results did not move. A fix that is meant to
change results regenerates the affected files in the same pull request, after the
fix is shown correct by an independent source (hand calculation, a unit test for
the defect, Abaqus). Base-ref comparison in CI (build the base, run, compare) can
be added by T1 for physics-neutral pull requests only; it cannot serve a pull
request that changes results on purpose.

Compare with `python3 scripts/check_baseline.py` (working tree against the committed
files; exit status 1 on any difference, with the first differing point, step and
column named). `check_baseline.py --ref <ref>` builds a git ref and compares against it
instead: use it for physics-neutral pull requests; it is not run in CI. The unit test
`tests/unit/test_regression_harness.py` runs the committed-baseline comparison in CI.

Regenerate with `python3 scripts/capture_baseline.py --ref <git ref>`. The matrix
is `CASES` in that script: 4 materials x 3 loads (`shearxy`, `uz`, `shearyz`) x
2 orientation modes (`same`, `mixed`), 8 points, plus one elastic `ux` case and one
deliberate cutback case (ferrite, `shearxy`, 2e-2). Every case is run with 1 and 4
threads and capture fails unless the outputs are byte-identical; the 1-thread
file is stored. `shuffled` order is excluded because it is broken (T3). Austenite
uses 40 steps because it cuts back at 10. The tests are `tests/unit/test_baseline_capture.py`.
Files are tied to `gfortran` 13 at `-O0`; `manifest.json` records the compiler, and a
compiler change needs a deliberate regeneration.

## 6. Work items

Dependencies use item ids. "Abaqus" says whether the laptop is needed to accept the item.

### 6.1 Test infrastructure (T)

| Id | Item | Branch | Depends | Abaqus | Status |
| --- | --- | --- | --- | --- | --- |
| T0 | Capture baseline driver output from unmodified `master` (history files, fixed case matrix) | `test/baseline-capture` | - | no | In progress (implemented, uncommitted; awaiting review) |
| T1 | Regression harness comparing candidate vs baseline (design choice in section 5) | `test/regression-harness` | T0 | no | In progress (implemented, uncommitted; branched off `test/baseline-capture`) |
| T2 | CI job with strict build (`-fcheck=all -ffpe-trap`). Starts as `expectedFailure` for the known shape mismatch (C1), becomes a hard check after C1 | `test/strict-build` | - | no | Todo |
| T3 | Fix driver defects: real permutation for shuffled order, vary `NPT` per point, portable output dir, allocate history only when requested, avoid array temporaries | `test/driver-fixes` | T0 | no | In progress (implemented, uncommitted; branched off `test/baseline-capture` because T0 is not merged yet) |
| T4 | Extend driver: cyclic loading with load reversal, optional temperature ramp (`dtemp`), analytic elastic checks (C11/C12/C44, symmetry of tangent in the elastic range) | `test/driver-cyclic-elastic` | T3 | no | In progress (implemented, uncommitted; branched off `test/driver-fixes`) |
| T4b | Extend driver beyond standard materials (superalloy, gradient, TRIP) if feasible without Abaqus | `test/driver-coupled-models` | T4 | no | Todo, may be infeasible |
| T5 | Abaqus baseline: run the four benchmarks on current `master`, record pass/fail and max errors, confirm meshes fit the student licence | (no code; results go in section 9) | - | **yes** | Todo |
| T6 | New Abaqus benchmark cases for untested features: gradient plasticity, TRIP, temperature-dependent (`TMF-A3`), cyclic Chaboche | `test/abaqus-new-benchmarks` | T5 | **yes** | Todo |

T0 must precede every source change, otherwise the baseline is lost.

### 6.2 Correctness (C)

#### C1 - Array shape mismatch in `cal_NRmatrix_ctx` (and legacy twin)
- Problem: `mod_stress.f` 1399 (`ctx`) and 885 (legacy) assign `matmul` results with `N_slip` columns to arrays sized `Nslp_mx = 60`. Non-standard; only the first `N_slip` columns are written. Intel Fortran may behave differently from `gfortran`.
- Fix: assign to the matching section `(:,1:N_slip)`, or confirm the remaining columns are never read and document it. Scan for the same pattern elsewhere with the strict build.
- Tests: T2 strict build covers it (red first via `expectedFailure`). Tier 3 regression: results unchanged to round-off for `N_slip = 12`.
- Affects: all models that use the Newton block system. No change in results expected.
- Branch: `fix/mod-stress-shape-mismatch`. Depends: T0, T2. Abaqus: smoke run only. Status: Todo.

#### C2 - Hardening Jacobian uses `sign(tau)` instead of `sign(tau - chi)`
- Problem: see section 3. Wrong Jacobian exactly where `chi` is non-zero. Likely contributor to the known Chaboche instability (known issue K1).
- Fix: use the same quantity in the flow rule and the Jacobian (compute the sign of `tau - IVB_bk` once per slip system and reuse). Audit all four locations listed in section 3 and decide per path whether the backstress should appear.
- Tests (red first):
  1. Finite-difference check of the Jacobian. Extract or expose the residual and Jacobian for one slip system and compare analytic vs central-difference derivative at a state with `|chi| > |tau|`. Fails today.
  2. With `Iwkcoup_bk = 0`, results are bit-identical to baseline (`chi = 0` so `sign(tau - 0) = sign(tau)`). This proves TRIP, superalloy and gradient runs without backstress are untouched.
  3. Driver cyclic test (T4): reference Chaboche parameters, load reversal; assert convergence without cutback and bounded Newton iterations.
- Affects: any run with `Iwkcoup_bk /= 0`. No effect when it is 0.
- Branch: `fix/chaboche-jacobian-sign`. Depends: T0, T1, T4. Abaqus: **yes**, benchmarks `test_bkfa`, `test_bkow`, `test_bkchab`. Status: Todo.

#### C3 - Backstress update scheme (decision gate)
- Problem: two separate weaknesses (see section 3). (a) The update formula is forward Euler: `chi_{n+1} = chi_n + (A*dgamma - B*chi_n*|dgamma|)`, amplification factor `1 - B|dgamma|`, which oscillates for `B|dgamma| > 1` and diverges for `> 2`. (b) The coupling is explicit: the flow rule in the solve sees `chi_n`, not `chi_{n+1}`.
- Options:
  - A. Keep the staggered structure, replace the update by the closed-form backward Euler `chi_{n+1} = (chi_n + A*dgamma) / (1 + B*|dgamma|)` (per Chaboche term; Ohno-Wang needs a scalar implicit solve, see `a + c*a^m = a_n`). Small, local to `sub_bk_evolution`. Fixes (a) only.
  - B. Fully implicit: eliminate `chi` analytically inside the residual, `chi_s(dgamma_s)`, so the flow rule and the Jacobian use `chi_{n+1}`, with the chain-rule term `d chi / d dgamma` in the Jacobian. Fixes (a) and (b). Invasive: touches the flow-rule routines and the Newton system used by superalloy and TRIP paths when `Iwkcoup_bk /= 0`.
  - C. Do A, measure, and do B only if A is not enough.
- Recommendation: C, after C2 (the sign fix may already resolve much of the instability, so measure first).
- Tests (red first): Tier 1 test of the update as a pure routine: stability for `B|dgamma|` in `{0.5, 1.5, 3, 10}`; forward Euler fails the bounded-and-monotone expectations for the large values. Tier 2 driver test: cyclic loading with reference Chaboche parameters converges. Reference: the Marc Voce-Chaboche routine in `docs/reference/marc_voce_chaboche_umaterial.f` (the owner's own J2 implementation, for Marc, stored verbatim; it does not compile here because it needs Marc modules) uses the closed form `alpha_k = alpha_k,n/(1 + D_k dp) + C_k dp/(1 + D_k dp) n`. Also useful there: `voce_recover` (monotone Newton for `a + c a^m = a_n`, relevant to Ohno-Wang), the log-Newton and bracketing for the power-law flow, and the up-front parameter validation.
- Effects on other models: none when `Iwkcoup_bk = 0`. With a backstress active, results change for every combination with TRIP, gradient, internal stress or superalloy, because the stored `chi` differs; none of those combinations has a test today. List and test the combinations the driver supports; the rest are validated in Abaqus.
- Consequence for references: the Frederick-Armstrong, Chaboche and Ohno-Wang `*_Ref.csv` were presumably generated with forward Euler (**unverified**, see T5). Changing the scheme moves those results, so references must be regenerated and reviewed. Decision needed from the maintainer: add a selector so the old scheme stays available (costs a new PROPS entry, `mapping.csv` and the `mat-data` schema in the other repo), or switch unconditionally and regenerate. Recorded in section 10.
- Branches: `feat/backstress-implicit-update` (A), `feat/backstress-implicit-coupling` (B). Depends: C2, T4, T5. Abaqus: **yes**. Status: Todo.

#### C4 - Global `ie` / `ig`
- Problem: module-level element and Gauss-point indices (`mod_gaussp.f` ~85, set at `umat.f` 201-202). Not thread-safe by design, and the existing thread tests cannot see it because the driver uses `NPT = 1`.
- Fix: pass them in or keep them in the per-point context; remove the globals.
- Tests (red first): after T3 varies `NPT` and element ids, a test that interleaves two points with different `(noel, npt)` and checks results are independent of call order and thread count. Then tier 3: unchanged results.
- Affects: all models (shared setup). No physics change expected.
- Branch: `fix/global-ie-ig`. Depends: T0, T3. Abaqus: smoke run. Status: Todo.

#### C5 - Temperature-dependent parameters (known issue K2)
- Problem: parameters depend on temperature but state is not rescaled when they change, and the temperature used is the start-of-increment value (`umat.f` 203). Test case `TMF-A3` does not exist.
- Proposed fix (modelled on the Marc routine, `docs/reference/marc_voce_chaboche_umaterial.f`, sections 1-2 and the thermal rescaling): keep the previous temperature in a spare SDV (168-176 are free), use `temp + dtemp` as end-of-increment temperature, rescale backstresses by `A(new)/A(old)` and stress by new/old moduli so the elastic strain is preserved. Use the mechanical strain increment if thermal expansion is present.
- Tests (red first): T4 driver with a temperature ramp: elastic stress under constant elastic strain changes consistently with the moduli; round trip hot-cold-hot returns to the start state within tolerance; backstress scaling check. Abaqus `TMF-A3` benchmark (T6).
- Open: confirm which parameters are meant to be temperature-dependent (`Iwkcoup_temp` says austenite only).
- Branch: `feat/temperature-state-rescaling`. Depends: C3, T4, T6. Abaqus: **yes**. Status: Todo.

#### C6 - Austenite `Qact` entered by hand (known issue K6)
- Status of the problem is **unverified**: `Qact` is a regular field in `mod_material.f` and austenite parameters were added to the database in September 2026. Check whether the austenite parameter set sets it.
- Action: verify against the `mat-data` austenite entry; if unset, add a test that loads austenite props and checks `Qact`. Branch: `fix/austenite-qact`. Depends: -. Status: Todo.

#### C7 - Parameter mapping (known issue K9)
- Problem: mapping was inherited from an older version, with problems for some parameters. Partly addressed (April 2026 mapping updates, legacy fallback in September 2026).
- Action: a test that builds `PROPS` from `mapping.csv` order and checks every mapped variable lands in the right field of `mp` (`extract_material_params`). Find unmapped or mismatched parameters.
- Branch: `test/material-mapping`. Depends: -. Status: Todo.

#### C8 - Superalloy `.inc` generation (known issue K3)
- Likely lives in the materials tooling of `ICAMS/mat-data`, not in this repo. Action: reproduce with the current `.inc` in a superalloy benchmark (`test_int_sup`); if the fault is in the generator, report it upstream. Depends: T5. Abaqus: **yes**. Status: Todo.

#### C9 - Gradient plasticity error in all tested Abaqus versions (known issue K4)
- Not reproducible without Abaqus. Action: reproduce on the laptop with a minimal model, capture the error message, then write the failing test or benchmark (T6) before fixing. Depends: T5, T6. Abaqus: **yes**. Status: Todo.

#### C10 - TRIP untested (known issue K5)
- Action: create a benchmark (T6) and, if possible, a driver case (T4b). Depends: T5, T6. Abaqus: **yes**. Status: Todo.

#### C11 - `polar_decomp` fails for general stretches
- Problem: three documented `expectedFailure` cases (section 3). Production relevance **unverified**: find every caller and the deformation states it can receive (`other_code.f` line 21 and its callers). The driver's shear cases give plausible results, so the main path may avoid the weak cases.
- Action: first establish relevance. If general `F` reaches it, replace with a robust algorithm (for example eigendecomposition of `F^T F` with a closed-form symmetric 3x3 solver, double precision) and flip the three `expectedFailure` tests. Existing tests are the red tests.
- Branch: `fix/polar-decomposition`. Depends: T0. Abaqus: yes if results move. Status: Todo.

### 6.3 Performance (P)

Source of ideas: `docs/performance.md` (untracked in the working tree; the figures in it are unverified). Every P item must reproduce baseline results to round-off (tier 3) and needs no Abaqus unless results move.
Before the first P item, measure and record a timing baseline on the driver with `-O2`, one thread, shear load (command in `docs/performance.md`). Use that number, not the document's, for claims.

| Id | Item | Branch | Depends | Status |
| --- | --- | --- | --- | --- |
| P1 | Delete the unused `STFtk_66_ctx` push-forward block (`mod_stress.f` 1441, 1588-1618). Confirm it is never read first | `perf/remove-unused-pushforward` | T1 | Todo |
| P2 | Closed-form (adjugate) inverses for the three 3x3 `gaussj` calls (`mod_stress.f` ~1176, 1296, 1311) | `perf/closed-form-3x3-inverse` | T1 | Todo |
| P3 | Four successive single-index contractions for the tangent push-forward (`mod_stress.f` ~1558-1580) | `perf/tangent-contractions` | T1, P1 | Todo |
| P4 | Size per-point arrays by `N_slip`, drop default initialisation from `gp_context`, avoid copying the cached `mat_param_set` | `perf/context-size` | T1, C4 | Todo |
| P5 | Solve the Newton block system with a Schur complement and LU instead of explicit inverses | `perf/schur-newton-solve` | T1, C2, C3 | Todo, high risk |
| P6 | Woodbury structure of the hardening matrix for large slip-system counts | `perf/woodbury-hardening` | P5 | Todo, optional |

Order: P1, P2, P3 are small and safe; P4 touches allocation and initialisation of every point (thread-safety tests must stay green); P5 and P6 change the core solver and need Abaqus validation.

### 6.4 Documentation and process (D)

| Id | Item | Branch | Status |
| --- | --- | --- | --- |
| D1 | `CHANGELOG.md`: known issues no longer "tracked in GitLab"; add the issues found here (C1, C4, shuffle, mapping) and link GitHub issues | `docs/changelog-known-issues` | Todo |
| D2 | `CONTRIBUTING.md`: how to run unit tests and the strict build, the TDD convention (section 5), branch and PR rules | `docs/contributing-tests` | Todo |
| D3 | Split `tests/README.txt` into unit-test and Abaqus-integration sections; correct the missing `source-ref` instructions | `docs/tests-readme` | Todo |
| D4 | `.gitignore` for Abaqus output (`.odb`, `.sim`, `.dat`, `.msg`, `.sta`, `.lck`); `.gitattributes` for line endings (Windows laptop and Linux share the repo) | `chore/gitignore-gitattributes` | Todo |
| D5 | Ask maintainer to protect `master` (PR plus required check `unit-tests`) | (message) | Pending reply |
| D6 | Open GitHub issues for the items above so progress is visible to the maintainer | (GitHub) | Todo |

## 7. Abaqus validation protocol

Abaqus is needed for what the driver cannot show: physics changes against the
benchmarks, convergence of the global equation solve (unstable Newton iterations
are the user-visible Chaboche symptom), features the driver does not model
(gradient, TRIP, superalloy, thermal), Intel-compiler behaviour, and output.

Gates:

| Gate | When | What to run | Pass criterion |
| --- | --- | --- | --- |
| G0 | Before any source change (T5) | All four benchmarks on `master` | Results recorded in section 9. A failing baseline is a finding, not a blocker for unrelated items. |
| G1 | After C1 and C4 | Same benchmarks | Identical to G0 within tolerance |
| G2 | After C2 and after each C3 step | Benchmarks with backstress (`bkfa`, `bkow`, `bkchab`) plus a new cyclic Chaboche model | Documented differences only; global iterations converge; no cutback storms |
| G3 | After any P item that is not provably bit-identical (P4-P6) | Benchmarks and one larger model | Identical within round-off; wall time recorded |
| G4 | C5, C9, C10 | New benchmarks from T6 | New references reviewed and committed |

How to run (from `tests/README.txt`): copy the fixtures into the case folder, put the code under test in a `source` folder, set the flags for the case, run `abaqus cae noGUI=RunBenchmarkModels.py`, then check `Message_file.txt` for the maximum errors and the case CSVs for all errors. Record in section 9: git commit, Abaqus version, Fortran compiler version, case, max error, convergence notes.

Practical points: commit reference CSVs and scripts, never Abaqus output files; keep one repo clone per machine and move code only through git (push from one, pull on the other); do not edit the same branch on both machines.

## 8. Phases and order

| Phase | Items | Exit criterion |
| --- | --- | --- |
| 0. Foundation | T0, T3, T1, T2 (expected-fail), T5 in parallel on the laptop | Baseline captured; harness green on `master`; Abaqus baseline recorded (G0) |
| 1. Safe fixes | C1, C4, C7, C6, D2, D3, D4 | G1 passed; strict-build check enforced |
| 2. Chaboche | T4, C2 (G2), then C3 option A, then decide on B | Reference Chaboche parameters converge in the driver and in Abaqus; references regenerated if the scheme changed and the maintainer agrees |
| 3. Performance | P1, P2, P3, P4; P5/P6 only if the measured gain justifies the risk | Baseline reproduced; speed-up measured and recorded |
| 4. Features | T6, C5, C9, C10, C8, C11 as relevance is established | New benchmarks and references committed |
| 5. Wrap-up | D1, D6, update this plan | Known-issue list in `CHANGELOG.md` is accurate |

Phases 1 and 3 items that do not depend on each other may be worked in parallel on separate branches; keep each pull request independent so a failure in one does not block the others. Merge order inside a phase follows the dependency column.

## 9. Validation results log (fill in as runs happen)

| Date | Gate | Commit | Abaqus / compiler | Case | Result | Notes |
| --- | --- | --- | --- | --- | --- | --- |
| | | | | | | |

## 10. Open questions and assumptions

1. Are the `*_Ref.csv` references still valid for current `master`? (T5 answers it.)
2. Which scheme change policy does the maintainer prefer for C3: selectable (new PROPS entry plus `mat-data` schema change) or unconditional (regenerate references)?
3. Does any production path give `polar_decomp` a general deformation (C11)?
4. Is the 60 vs 12 column mismatch (C1) ever read downstream?
5. Is `chi` meant to be combined with the superalloy flow-rule variant near `mod_material.f` 1280, which omits it?
6. Student-licence model-size limit versus the benchmark meshes (T5).
7. Which parameters are meant to be temperature-dependent besides austenite (C5)?
8. Is `docs/performance.md` to be committed (author unknown to this plan; figures unverified)?
9. May `docs/reference/marc_voce_chaboche_umaterial.f` be committed to the public repository? It is the owner's own code and currently untracked. Until decided, do not commit or push it.
10. Austenite (driver material 4) cuts back at modest increments (10 steps to 6e-3 shear, 36 of 80 records) while the other three materials do not; it needs 40 steps. Whether this is real behaviour of the material or a symptom of K1/K6 is unknown.

## 11. Session log

Newest first. One line per session: date, who or what, items touched, result, next step.

- 2026-12-18: T4 implemented on `test/driver-cyclic-elastic` (off `test/driver-fixes`; nothing committed). Driver: triangular load cycles (`--cycles`, 0 -> +A -> -A -> 0), linear temperature ramp (`--temp-end`; the UMAT gets the start-of-increment temperature and the difference as `dtemp`), load case `dilation`, and a synthetic thermal austenite (material 5, `austenite_thermal`). `tests/unit/test_driver_elastic_cyclic.py` (14 tests): stress and tangent equal C11/C12/C44 for the four standard materials, tangent symmetric, bulk response and tangent block sum independent of orientation, elastic cycle follows an independent schedule and returns to zero, plastic reversal without cutback and with non-decreasing PEEQ, ramp changes nothing for a temperature-independent material, tangent follows the start-of-increment temperature. Finding (pinned as `expectedFailure` for C5/K2): with temperature-dependent moduli the tangent follows the temperature but the stress does not (sigma33 = 256500.38 x eps at 600 K, expected 250500 x eps). Mutations of the temperature convention and of the wave were caught. The T0 baseline regenerates byte-identical. Next: review and commit on request.

- 2026-12-18: T3 implemented on `test/driver-fixes` (off `test/baseline-capture`; nothing committed). Driver: real Fisher-Yates shuffle and NOEL/NPT spread (new `tests/unit/driver_layout.f90`), `getoutdir` uses `TMPDIR` or `/tmp`, history allocated only when requested, point-last state arrays so no array temporaries. Tests in `tests/unit/test_driver_fixes.py` were seen failing on the old driver (allocation of 2.26 GB under a 1 GiB limit, array temporaries for `stress` and `statev`, `/private/tmp`). The T0 baseline regenerates byte-identical with the new driver. A first version shared the history index between threads; the T0 thread-equality check caught it. `scripts/run_fake_umat.py` now also compiles `driver_layout.f90`. Next: review and commit on request; `shuffled` order can now join the baseline matrix (T1).

- 2026-12-18: T1 implemented on `test/regression-harness` (off `test/baseline-capture`; nothing committed). `scripts/check_baseline.py` compares driver output with the committed baseline (tolerance rule of section 5, 1 and 4 threads, hash check of the baseline files, compiler note) and has a `--ref` mode. `tests/unit/test_regression_harness.py` has 13 tests; seen failing before the script existed, with a perturbed baseline value, a truncated baseline file, and a source edit in a scratch copy (Newton tolerance 1e-10 to 1e-6 moved 1361 values). `capture_baseline.capture` gained an optional case list. Next: review and commit on request. `shuffled` order joins the matrix once T3 is merged.

- 2026-12-18: T0 implemented on `test/baseline-capture` (nothing committed). Added `scripts/capture_baseline.py`, `tests/unit/test_baseline_capture.py`, 26 golden files (2.6 MB) generated from `master` `0d730dd` with gfortran 13.3. Tests were seen failing before the files existed, with a swapped golden file, and with a plasticity check that exposed austenite being elastic at 3e-3. Regeneration reproduces identical bytes. Next: review and commit on request, then T3.

- 2026-12-18: plan created from a review of the repo, the fake driver (strict build and elastic checks), `docs/performance.md`, and the maintainer's unit-test notes. No source changes. Next: T0 (baseline capture) then T3.
