# Changes

## 1.3 (v01-03), 29 Nov 2026

Check 2 only. No function of the toolbox changed (in `BrouwerLyddane/` only this file, the version line of
`Contents.m` and the version line of `README.md`), so every number the package computes is the same as in 1.2.

- **Check 2 v01-06: the canonicity item P3.1 now covers near-circular and near-equatorial orbits.** Up to v01-05,
  P3.1 took the Jacobian of the mean → osculating map in Delaunay variables by second-order central differences
  (step 1e-5). Two weaknesses were found on 29 Nov 2026 while writing the paper on the package: the second-order
  formula adds an error (h²/6)·(third derivatives) that is of first order in the field scale s, so even an exactly
  canonical map shows a first-order part proportional to h²; and in Delaunay variables those derivatives grow like
  e⁻⁵. With e lowered on its LEOe state, v01-05 would have failed the clean package at e = 0.02 (0.99 against the
  tolerance 0.05). Its five states all had e ≥ 0.05, so its released results were right, but canonicity was not
  tested on near-circular or near-equatorial orbits. v01-06 takes the Jacobian in Poincaré variables, which are
  canonical and regular at e = 0 and i = 0, with fourth-order central differences, and adds LEO and SSO
  (e = 0.001), GNSS (e = 0.01), EQe (i = 0.01°) and EQ (e = 1e-5, i = 0.01°). The clean package gives at most
  1.6e-4 on the ten states; P3.1 catches M1–M3 as before; the verdicts of check 2 (10 of 10) and of the mutation
  test (every mutant fails) are unchanged. Details: `check2/SUCCESS_CONDITIONS.md`, "The variables of P3.1" and
  "Changes", 6.
- Version 1.3 in `README.md`, `CITATION.cff`, `.zenodo.json` and `Contents.m`. The Zenodo DOI of 1.3 is added
  when its archive exists.

## 1.2 (v01-02), first public release, 29 Nov 2026

The release is release candidate 11 below, which the author checked on 29 Nov 2026 (every code and data file
byte-identical to the validated rc10 except `tests/run_tests.m`; `run_tests` in MATLAB prints the shipped expected
output byte for byte). The release changes text only: the "release candidate" labels are removed from the titles
of the documents; the front-page `README.md` gets a "Getting started" section (download, path, a complete example
from r, v to one day of propagation, run verbatim in GNU Octave 8.4 with the printed result, where to read next);
and `CITATION.cff` (how to cite), `.zenodo.json` (the metadata of the Zenodo archive; Zenodo could not read the
first `CITATION.cff`, which listed two licences, and the publication of 29 Nov 05:42 UTC failed) and `.gitattributes` (no line-ending conversion by git, so that a
clone has the same bytes as the release; the exact-reproduction checks of `sympy/run_all.py` compare bytes) are
added.

## v01-02 (release candidate 11, 29 Nov 2026)

The author revalidated rc10 on Windows on 29 Nov 2026 (Intel i9-10885H laptop; MATLAB R2026b Update 1, Maple
2026.2, Python 3.15.2), following `VALIDATION.md` from a fresh copy of the release: **all nine steps passed**
(run_all 0 FAIL, 34 SAME and 7 NEAR against the shipped outputs, the largest NEAR 8.7e-15; controls 23 of 23; sy_0
7 PASS; run_tests ALL PASSED with both function sets; check 1B 62 of 62 with both sets; check 2 10 of 10 with both
sets; all nine mutants caught by check 2; every Maple worksheet 0 FAIL, including the seven new checks of BL_4 on
their first run; `ver` lists the toolbox as Version 1.2; the long-window test T1–T3 PASS). rc11 makes those runs
the shipped expected outputs and fixes the three small points they showed. No coefficient function, no function
of the toolbox and no number of the theory changes: of the `.m` files only `tests/run_tests.m` changes, by three
lines.

1. **T10.1 printed an expected warning.** The case with a mean perigee of 6300 km raised the documented perigee
   warning in the middle of the MATLAB test output (the result was right). `run_tests.m` now switches off
   `BrouwerLyddane:perigee` for that one call and restores it. GNU Octave skips T10.1 (MATLAB strings), so its
   output is unchanged.
2. **GNU Octave is supported** (tested with 8.4 on Linux): the toolbox functions run unchanged, and the tests and
   checks run with the two shims of `tests/octave/`. Limits stated in the README and `VALIDATION.md`: no MATLAB
   string inputs, and slower (the functions 20 to 60 times, check 1B about 70 times, check 2 about 550 times, 2.3
   hours). The README's earlier "about 50 times slower" was wrong for check 2 and is replaced by these measured
   ratios.
3. **The Octave shim folder must be added with its full path** (`addpath(fullfile(pwd, 'octave'))` from `tests/`).
   A relative `addpath octave` is lost when test T8 changes folder, and Octave then warns `load_path: octave: No such
   file or directory`. The documentation said `addpath octave`.
4. **Expected outputs from the author's Windows runs of rc10**, with absolute paths replaced by `<folder>`:
   `tests/expected_output_matlab_{sympy,maple}.txt` (the T10.1 warning block removed, which is exactly what item 1
   changes), `check1b/expected_output_matlab_{sympy,maple}.txt` (the sympy log from a fresh copy without the Maple
   functions), `check2/expected_output_matlab_{sympy,maple}.txt`, `check2/mutation/run_mutants_output_matlab.txt`
   (new; the summary only, since the nine full logs print the user's temporary folder),
   `sympy/expected_output_run_all_windows.txt`, `maple/expected_output_maple_windows.txt` (the v01-05 worksheets;
   timings and the residuals at round-off level, about 1e-52, are those of this run) and
   `check1b/gen/long_window_windows.out` (new; T1–T3 as on Linux, five table entries differ in their last digit).
   `sympy/expected_output_sy_0.txt` and `expected_output_controls_compare.txt` stay as they were: the Windows runs
   printed the same lines.
5. **Measured run times** in `VALIDATION.md` and the READMEs (run_all 28 minutes, check 2 15 s, run_mutants about
   2.5 minutes, the Maple worksheets about 10 s, the long-window test 9.4 minutes with 3 processes) and the timing
   range of item C12 (10 to 17 µs per state for `bl_mean2osc`, 114 to 271 µs for `bl_osc2mean`).
6. **The status split of `bl_osc2mean` depends on the platform.** Status 1 means that the iteration stopped at the
   round-off level, which counts as converged; status 2 (not converged) did not occur anywhere. The 0/1 split moves
   by a few rows with the platform and the function set: T10.6 32/4 in MATLAB and 33/3 in Octave; check 1B C14, grid
   G2, 1531/65 (MATLAB, sympy), 1534/62 (MATLAB, Maple) and 1544/52 (Octave). The conditions do not use the split;
   the documentation now says so where the split is printed.
7. **check 1B and check 2 documents** (scripts unchanged, v01-08 and v01-05): the author's MATLAB values on rc10,
   item by item, against the Octave runs, and the MATLAB values of all nine mutants, which agree with the earlier
   Octave runs and the Python design study of P2.6 to the digits shown (the weakest catch is M7, 0.79 against the
   tolerance 0.05).

## v01-02 (release candidate 10, 26 Nov 2026)

Three cold reviews of rc9 (independent AI-assisted reviews in three roles, a physicist, an applied mathematician and
an aerospace engineer, each started without any knowledge of the package) found no error in the theory, in the generated functions or in the accuracy tables, and
reproduced `run_all.py` (41 SAME) on Linux. They found real defects in the code around the theory, blind spots in
check 2, and statements in the documentation that were false or not backed by a shipped script. Every finding was
verified (rerun or code reading) before it was acted on, and the response to each, with how it was verified, is kept
with the review reports. rc10 fixes all of them except two requests that are left for the paper (below). No coefficient function and no number of the theory changes:
the 19 generated files `private/sy_*.m` are byte-identical to rc9's.

Defects of the code (each now covered by a test):
- **MATLAB strings were rejected as options** (`bl_options("critical", "phipps")` raised an error). Names and text
  values may now be char or string, also in a structure edited after `bl_options` (T10.1, MATLAB only; check 1B C6.4).
- **osc2mean stopped converging iterations.** The rc9 stagnation rule (no new best residual for 5 iterations and a
  best residual below 1e-7) returned status 1 for iterations that were still converging: at e = 0.997, i = 80°,
  perigee 8000 km the round trip was off by 12 m. The new rule stops only at the round-off level of the map,
  1000·eps·κ with κ = 1/(1 − e) (times 1/(1 + cos i) on the classical branch above 90°), and only when the best
  residual has not improved by a factor 4 in 5 iterations; `maxit` is 200 (was 100), since e ≥ 0.99 near perigee
  can need about 150 iterations. T10.6 (36 states, e 0.99–0.997, round trip at the round-off level) and check 1B
  C14 (3516 hard states, every one solved with `'phipps'`/`'mirror'`).
- **The critical band was checked at every iterate of osc2mean**, so an iteration that passed through the band
  failed although the solution was outside it. The band is now checked on the converged mean inclination; an
  iteration that fails after entering the band says so and recommends `'phipps'`.
- **Warnings once per row, not once per call** (the perigee warning of `bl_mean2osc`). Every warning is now issued
  once per call with the number of rows concerned and the first of them (`private/bl_warn_rows.m`; T10.4, C13.2).
- **`onfail = 'flag'` could hide an installation error** (a missing Maple set was flagged row by row). Only errors
  about a row (identifiers `BrouwerLyddane:*`) are flagged now; an error of the options or of the installation
  stops the call (T10.5).
- **Input checks**: complex, text, 3-D and integer input, NaN times, degenerate r and v, non-finite or complex
  Kepler input, a misspelt option field, `tol` above 1e-6 and option names that are not text were accepted or
  failed with an unrelated message. Each now stops with a documented identifier (README, "Errors and warnings";
  T10.2, 22 cases; check 1B C6.1, 29 new cases); integer and single input is converted to double (T10.3).
- **The classical branch near 180°.** It keeps the factor 1/(1 + cos i): rc9 accepted it up to 180° with a warning
  above 175°. It now stops with `BrouwerLyddane:retrograde` above 179° (the mirror covers that range); the test
  vectors of the classical options stop at 179° accordingly, and the tolerances of T2, T3 and T6 are tightened from
  1e-10 and 1e-8 to 1e-12 and 1e-11.
- A diverged iterate of osc2mean was reported as an error of the user's input ("Mean semi-major axis must be
  positive"); the message now says that the iteration diverged, at which iteration, and with which iterate.

Gaps of the verification:
- **Check 2 could not see two kinds of wrong long-period terms.** A wrong sign of J3 in the Phipps forms only
  (mutant M5) passed all ten items, and a wrong sign of J5 (M6) was caught only weakly, because the J5 long-period
  factor 1 − 14cos²i + 21cos⁴i vanishes at 40.09°, the inclination of the only P2.6 orbit. Check 2 v01-05 runs
  P2.6 on three orbits (40° and 55° with `'brouwer'`, 58° with `'phipps'`, where the Phipps forms are used with T2 =
  1/x to 1e-7), and `check2/run_mutants.m` runs nine mutants M1–M9 (J3, J4, J5 and J2² parts of the long-period
  terms, the Phipps forms alone, short-period terms); each must fail check 2.
- **Check 2 skipped a failed orbit silently**: `max` ignores NaN, so in an item over several orbits one orbit whose
  value was NaN would have passed. Found while preparing rc10 (not by the reviews); every multi-orbit item now
  fails on a NaN or Inf (`worst`). The truth of P2.6 no longer stops the check when osc2mean fails at one epoch.
- **The comparison of `run_all.py` saw only regenerated files**: a shipped file that was not regenerated, an extra
  file, Inf or a negative a in a vector, and e ≥ 1 (which crashed the comparison) went unseen. The comparison now
  checks the set of files in both directions and every value; `sympy/controls_compare.py` runs 23 controls of it
  (a null control, the 12 controls of rc8, and 10 for these holes) with its expected output.
- **The Phipps forms were tested where the package never uses them.** T8.5 evaluated `sy_lpp_*` at 40°, 63.4°, 90°
  and 120°; the package uses them only for 55.4°–73.8° and 106.2°–124.6°. The grid is now 56°–73° and 110°–124°
  (108 points; `ref30_fun_lpp.csv` is the only reference file that changes), and sy_4 and BL_4 check the Phipps
  forms also for independent Tc and Tcp (the checks of rc9 set Tc = 1/x, where the Phipps content is invisible).
- T8.3 scaled the errors of dω/dt and dΩ/dt by n0, at least 300 times their size; they now have their own scale.
- New long-window test of the long-period terms and of the second-order rates (`check1b/gen/long_window.py`):
  windows in which the perigee turns by 156° to 364° (55° on the orbit at 58° with `'phipps'`), J2 halved, six
  orbits, five field models (J2–J5 only on the Phipps orbit). Its conditions were fixed before its first run, and
  all three pass: spread ratios of mean e and i 3.945–4.259 (condition 3.5–4.6), first-order part of the e spread
  at most 4.3e-3 of the long-period swing (condition 1e-2), s-independent part of the node and perigee rate errors
  at most 1.1e-3 of the second-order part of the rate (condition 1e-2).

Statements of the documentation that were wrong or unsupported:
- **`'phipps'` is not Orekit's Phipps option.** The package puts T2 into the generating function, Orekit into the
  printed correction formulas: two different maps in 55.4°–73.8°, which differ at equal mean elements by up to
  3.4 km, 35 km and 331 km at 63.43° for the three test orbits. Measured and documented
  (`check1b/gen/phipps_option.py`); mean elements made with `'phipps'` there cannot be exchanged with Orekit's.
- "1.25 % at 66.7°" had no source; replaced by the measured quantities (T2 0.87 %, dT2/dc 9.2 %, 0.6 to 7.6 % of
  the total correction in position).
- The near-critical and mirror-versus-classical tables of rc9 came from one or two angle sets. With eight (near
  critical) and 200 (mirror) angle sets several values change: for example Molniya with Brouwer's divisor at 63.0°
  is 62.1 km, not 3.6 km, and Phipps' option is the better one at every inclination of the table (rc9 said it was
  worse just below the band).
- The tide effect "0.2 m in GNSS and GEO" is 0.05 m and 0.17 m. The rationale of each default (classical theory,
  tide-free file value) is stated in the README and in `bl_options`.
- "Every 1/e and 1/sin i is removed": true except 1/sin i in `sy_lpp_dI` and `sy_lpp_dz`, used only where
  sin i ≥ 0.82. "Identity by rational arithmetic" is a randomized exact-arithmetic identity test (Schwartz–Zippel).
- T7 is a first-order order test plus a regression value, not "the test of the physics"; the Kepler starter error
  is 3.6e-3 rad at most (rc9: "about 1e-3"); the "31°–149°" range of the Phipps forms (where exp(−100x²) underflows,
  which decides nothing) is 55.4°–124.6°; the C-library sentence of run_all; references to an unpublished note.
- Evidence that was quoted but not shipped (two Maple sessions, the osc2mean stress test, the tide effect, the
  Windows line-end simulation) is now in `evidence/` at the top of the release.

Other changes: the release has a root `README.md`, `VALIDATION.md` (every step to verify the release, with what it
needs, how long it takes and its success condition; it replaces `HOW_TO_CHECK.md`) and the licence at the root
(`LICENSE`). The README is rewritten as a user manual (install, quick start, the operational path from r and v,
options and why the defaults are classical, errors and warnings, accuracy over 1 to 5 days with the
radial/along-track/cross-track split, what the tests show); new `examples/example_operational.m`; `Contents.m`
version line; `tests/octave/` (two shims for GNU Octave 8.4, tests only); the transcription of Orekit used by
check 1B (`check1b/gen/bl_numpy.py`) carries the Apache-2.0 licence text and a modified-work notice. `bl_mean2osc`
is split into the per-call part and one row (`private/bl_m2o_row.m`, shared with the iterates of osc2mean); the
arithmetic of a row is unchanged (T8.6 prints the same values as in rc9).

Left open, on purpose: (1) an independent numerical check of each claimed erratum of Brouwer (1959) and of each
correction to Orekit's coefficients (requested by the physicist reviewer). It belongs to the accompanying paper;
check 1B now lists the five terms of its reference code that were aligned with the package, for which C1 is not
independent evidence. (2) A form `bl_options(opt, name, value)` to modify an existing structure: an assignment
`opt.name = value` does the same and is validated at every call.

## v01-02 (release candidate 9, 26 Nov 2026)

Documentation and expected outputs only. The author's complete validation of rc8 on a Windows computer (26 Nov 2026:
MATLAB R2026b Update 1, Maple 2026.2, Python 3.15.2 with sympy 1.14.0, mpmath 1.3.0 and numpy 2.5.4, PowerShell
7.6) passed every step of its HOW_TO_CHECK:

1. `run_all.py` from scratch, 1611 s: every script 0 FAIL with the expected counts, the 34 exact products SAME, the
   seven double-precision vectors NEAR (at most 2.3e-13, mean2osc with the classical option near i = 180°;
   osc2mean 8.7e-15; rates 3.6e-15, relative), "every shipped file reproduced". The DIFF of the rc7 run is gone.
2. `run_tests` with the sympy set: `ALL TESTS PASSED`, every value as with rc6 and rc7.
3. Maple `BL_run_all.mpl` (worksheets v01-04): every worksheet 0 FAIL with the expected counts, all 19 files
   written, BL_6 with its four ERROR lines (errors of Brouwer's printed paper).
4. `run_tests` with the Maple set: `ALL TESTS PASSED`; T6 2.616e-15, 2.467e-15, 1.024e-14, as with rc6.
5. Check 1B v01-06: 54 of 54 with both sets; the C3 table identical to the rc6 and Octave runs.
6. Check 2 v01-03: 10 of 10 with both sets, 17 s each; the ten item values identical to rc6.
7. `sy_0_canonical.py`: 7 PASS, 0 FAIL.

- **The Maple-generated files are reproducible in their mathematics, not byte for byte (new finding).** The
  worksheets of rc6 and rc8 are byte-identical, yet 12 of the 19 `private/mp_*.m` written by two Maple
  sessions differ (7 are identical). The differences are the order of factors and summands and the numbering of
  the temporaries (for example `t2 = c .* sI;` against `t2 = sI .* c;`): Maple's internal order of the operands of
  a sum or product depends on the session, and CodeGeneration prints them in that order (our explanation of the
  cause: the order follows internal memory addresses; not checked beyond these two sessions). Evaluated in
  60-digit arithmetic at 200 random points, each pair agrees to the working precision (worst 1.4e-60 relative to
  the largest value): the mathematics is the same. In double precision a pair differs by rounding only (20000
  random points: at most 1.3e-14 relative to the largest value, mp_lp_dz; the other functions at most 3.3e-15).
  Visible effects, all far inside the tolerances: in run_tests, T8.5 mp_sp 10.24 → 8.53 eps S and mp_lp
  2.21 → 2.36, T8.7 (Maple) 1.03 → 1.09 and 2.58 → 2.67; in check 1B, C3.1 3.906e-10 → 3.025e-10 km and C11
  8.0e-16 → 7.6e-16, 5.1e-15 → 5.2e-15. T6 printed the same values after both sessions. The sympy files remain
  byte-reproducible across sessions, Linux and Windows, Python 3.13 and 3.15. This weakens one word of the
  provenance: "identically from scratch" holds byte for byte for everything sympy writes and for every exact
  check of the worksheets, and for the Maple-generated code up to the order of operations. Now stated in
  PROVENANCE, `maple/README_maple.md`, `tests/README_tests.md` and the README.
- **Expected outputs** (complete, unedited records of the runs above, to compare a new run with):
  `tests/expected_output_matlab_sympy.txt` and `tests/expected_output_matlab_maple.txt` (MATLAB diaries of
  steps 2 and 4; the Maple-set lines belong to that Maple session), `sympy/expected_output_run_all_windows.txt`
  (step 1, as written by PowerShell's Tee-Object, Windows line endings), `sympy/expected_output_run_all_linux.txt`
  (the Linux run of rc8, Python 3.13), `sympy/expected_output_sy_0.txt` (step 7),
  `maple/expected_output_maple_windows.txt` (step 3, pasted from the worksheet); in the release folder,
  `check1b/expected_output_matlab_{maple,sympy}.txt` and `check2/expected_output_matlab_{maple,sympy}.txt`.
- Docs: `tests/README_tests.md` (the MATLAB column covers rc6 to rc8; the Maple-set values of both sessions),
  PROVENANCE (the mp row, the expected outputs, run times), `maple/README_maple.md`, `sympy/README_sympy.md`, the
  README; check 1B v01-07 and check 2 v01-04 (texts and expected outputs only; their scripts and vectors are
  unchanged); HOW_TO_CHECK for rc9; titles.
- Unchanged from rc8: every MATLAB function (only the version line of `Contents.m`), `tests/run_tests.m`, every
  Maple worksheet, every Python script, the data folder, every generated file and vector, and the scripts and
  vectors of check 1B and check 2. `DIFF_rc8_to_rc9.txt`, next to the zip, lists every changed and added file.

## v01-02 (release candidate 8, 26 Nov 2026)

From the author's run of rc7 on Windows (26 Nov 2026): MATLAB `run_tests` `ALL TESTS PASSED`, every value as with rc6;
Python `run_all.py` (Python 3.15.2, sympy 1.14.0, mpmath 1.3.0, numpy 2.5.4, PowerShell 7.6), from scratch in
1567 s: every script 0 FAIL with the expected counts, the 34 exact products SAME (byte-identical: the line-ending
fix of rc7 works, and the derivation does not depend on the platform or on the Python version 3.13 / 3.15), six of
the seven double-precision vectors NEAR, and one DIFF. No number of the package changes, and no MATLAB function,
Maple worksheet, generated file or vector changes.

- **run_all's numerical comparison was wrong for undefined angles (our error).** The DIFF was
  `tests/vectors/osc2mean_phipps_mirror.csv`, max |new − old|/max(1, |old|) = 6.3. 59 of its 120 rows differed,
  all of them degenerate states that the file contains on purpose: mean e = 0 (30 rows), i = 0 (14), i = π (15).
  There only ω + M, or Ω ± ω, is defined, and a last-bit difference of the Windows math library split them
  differently (for example, at e = 0: ω 4.03808 and M −0.70816 on Windows, 2.07095 and 1.25897 on Linux; ω + M
  3.32992 on both). The Cartesian states of all 59 rows agree to 5.4e-15, and the iteration counts are identical.
  The MATLAB tests T2 and T3 already compared through the Cartesian state for this reason; run_all compared
  column by column. On Linux the file was byte-identical, so the flaw could not show there.
- **New `sympy/compare_vectors.py`**, used by run_all and runnable on its own (`python compare_vectors.py NEWDIR`):
  element columns through the Cartesian state (the statediff of run_tests), rates relative, Kepler's E in rad,
  each ≤ 1e-12; inputs and valid flags identical; osc2mean iteration counts within 1; NaN pattern identical. On
  Windows vectors of that run: all seven pass, at most 8.7e-15 (osc2mean), 3.6e-15 (rates), 2.3e-13 (mean2osc,
  classical option near i = 180°, margin 4). Twelve controls (in `sympy/README_sympy.md`) give DIFF or NEAR as
  intended. Limit: it cannot see a multiple of 2π in an angle (check 1B C5.5 tests the revolution count).
- Docs: `sympy/README_sympy.md`, the docstring of `run_all.py`, PROVENANCE, HOW_TO_CHECK, titles.
- Unchanged from rc7: every MATLAB function (only the version line of `Contents.m`), the tests, the Maple
  worksheets, the data folder, every generated file and vector, check 1B v01-06 and check 2 v01-03 (their texts
  say rc7; nothing they use changed).

## v01-02 (release candidate 7, 26 Nov 2026)

From the author's run of rc6 on Windows (MATLAB R2026b Update 1 and Maple 2026.2 on Windows; Python 3.15.2 with
sympy 1.14.0, mpmath 1.3.0, numpy 2.5.4), 26 Nov 2026. Steps 2 to 6 of HOW_TO_CHECK all passed: run_tests
`ALL TESTS PASSED` without and with the Maple set (T6 2.6e-15, 2.5e-15, 1.0e-14); the Maple worksheets v01-04 all
0 FAIL with the expected counts; check 1B 54 of 54 with both sets, its C3 table identical to the Octave run to every
printed digit; check 2 10 of 10 with both sets, 16 s per run (Octave: 105 min). sy_0: 7 PASS, every line as on
Linux. No number of the package changes, and no MATLAB function, Maple worksheet, generated file or vector changes.

- **Python wrote Windows line endings on Windows.** `sy_5_codegen.py`, `sy_6_refvals.py`, `sy_7_assembly.py` and
  `pymirror/make_vectors.py` (and check 1B's `gen/make_vectors_1b.py`) opened their output files with Python's
  default, which on Windows turns every line end into CR LF. The shipped files have LF, so `run_all.py` would have
  reported the 34 byte-compared files as DIFF on Windows although their content was identical (the seven
  double-precision vectors would have shown NEAR, through the numerical comparison). Found by reading the code
  before step 7 was run; not yet seen on Windows. Every one of these files is now opened with `newline='\n'`.
  Test, on Linux, with a `sitecustomize.py` that makes every text-mode write without `newline` use CR LF, as
  Python does on Windows: rc6's run_all reports the 34 files DIFF and the 7 vectors NEAR; rc7's reports every file
  SAME; check 1B's vectors likewise (8 DIFF with v01-05, 8 SAME with v01-06). A normal Linux run of rc7 reproduces
  every shipped file byte for byte, as before. The simulation is evidence, not a Windows run: step 7 on the author's
  computer is the real test.
- **Docs with the MATLAB results of that run:** `tests/README_tests.md` (a column for the rc6 run, in the T1–T9 table and
  the T8 table; it said that no candidate since rc3 had run in MATLAB), check 1B v01-06 and check 2 v01-03
  (MATLAB values and run time; check 2's README guessed "a few minutes"), the accuracy paragraph of the README,
  HOW_TO_CHECK. `sympy/README_sympy.md` and the docstring of `run_all.py` say that every file is written with LF.
- Unchanged from rc6: every MATLAB function (only the version line of `Contents.m`), `bl_options`, the tests, the
  Maple worksheets, the data folder, every generated file and vector; check 1B's script and vectors, check 2's
  script.

## v01-02 (release candidate 6, 26 Nov 2026)

From step 1 of HOW_TO_CHECK: the author compared the EGM2008 coefficients with ICGEM's copy of the coefficient file,
`EGM2008.gfc` (26 Nov 2026; the NGA site did not open). No default number changes.

- **The tide system of the constants was mislabelled.** C̄20…C̄50, μ and Re agree digit for digit with the file,
  whose header says `tide_system tide_free`. rc4 and rc5 called C̄20 zero-tide: in the help of `bl_options`, this
  CHANGELOG, PROVENANCE, step 1 of HOW_TO_CHECK (which named the NGA zero-tide file), the comments of `blpy.py`
  and of check 1B's `truth.py`, and check 2's success conditions. It is the tide-free value: the zero-tide C̄20 of
  EGM2008 is 4.1736e-9 more negative (IERS Conventions 2010, Sec. 6.2.2). Corrected everywhere.
- **New option `bl_options('tide', 'free' | 'zero')`.** `'free'`, the default, uses C̄20 as printed in the file and
  gives exactly the structure of rc5 (checked with `isequal` against rc5's `bl_options`, with and without other
  options). `'zero'` uses C̄20 − 4.1736e-9 = −0.484169317390815e-3, which includes the permanent tidal deformation
  of the Earth, the consistent choice for a propagator without a tide model. It changes J2 only, by 8.6e-6
  relative; after one day at the same mean elements the positions differ by 4 m (LEO), 7 m (SSO), 6 m (LEO,
  e = 0.05), 3 m (GTO), 0.2 m (GNSS, GEO). `tide` is applied by `bl_options` and is not a field; giving `tide` and
  `J2` together stops with `bl_options:tide`.
- **New folder `data/`:** the first 60 lines of ICGEM's `EGM2008.gfc` as the author downloaded them (header and the
  coefficients to degree 8), with `README_data.md`, which says what the package takes from each line and cites the
  sources (Pavlis et al. 2012 for EGM2008, Ince et al. 2019 for ICGEM, the IERS Conventions 2010 for the zero-tide
  difference). The README's references cite them too.
- **Tests:** new T9 in `run_tests`: T9.0 reads the file in `data/` and checks J2…J5 (to the last bit), mu, re and
  the tide system of the defaults against it, so step 1 of HOW_TO_CHECK is now also made by a program; T9.1–T9.5
  check the tide option (the default is unchanged, `'zero'` changes J2 only and by the IERS amount, the
  four misuses stop with `bl_options:tide`, the LEO one-day difference equals the README value). T1 to T8 print
  exactly the same lines as with rc5.
- check 1B v01-05 and check 2 v01-02: text only (the tide-free label). Check 1B rerun on rc6 in Octave: 54 of 54,
  same values as on rc5. Check 2 was not rerun: it uses the default options, which are identical, and its script
  is unchanged.
- Unchanged: the Maple worksheets, the sympy derivation and everything it generates, every vector and reference
  file.

## v01-02 (release candidate 5, 25 Nov 2026)

From the author's first Maple run of the worksheets v01-03 (rc4), and the removal of the known limitation of rc4. The
mathematical functions are unchanged. What changes: the generated forms of the three dz functions, three Maple
worksheets, two test vectors and three reference files (at the level of rounding), and check 1B's vectors.

- **Maple worksheets v01-04.** The first Maple run (Maple 2026.2) gave BL_1 6 PASS, BL_2 18, BL_3 7, BL_5 34 (all 19
  files written), BL_6 8 with its four ERROR lines, all as expected. It found three errors, all in our worksheets;
  the formulas and the Maple-generated functions were right (`maple/README_maple.md`):
  - BL_4, `BL_keta`, 6 FAIL: the check expected the powers of η of the rc4 sympy forms of the dz functions (η⁵,
    η⁷, η⁷), but the Maple forms were already complete (η⁴, η⁶, η⁶, the pole orders). The expected values are now
    the pole orders, a property of the functions and not of a form.
  - BL_7, Part 4, 1 FAIL: `series(dT2/dx, x = 0, 6)` returned only up to O(x⁴), because dT2/dx divides by x².
    The Taylor check now asks for 12 terms and checks the truncation order.
  - BL_7, Part 6, stopped with "non-real argument to max/min": Maple's `arctan(0., 0.)` is `Float(undefined)`
    (node of the state e = 0, i = 0), where MATLAB, mpmath and the package give 0. BL_7 now uses atan2(0, 0) = 0
    like the package, and a result that is not a list of real numbers is a FAIL of its file, never a stop.
  The Python dry run of BL_7 could not see the last two: a dry run in another language tests the logic, not the
  semantics of the target language. The author's run of v01-04 in Maple 2026.2 (on the rc5 preview, byte-identical in
  every worksheet, generated file and vector): BL_1 6 PASS, BL_2 18, BL_3 7, BL_4 119, BL_5 34 (all 19 files),
  BL_6 8 with its four ERROR lines, BL_7 77; every summary 0 FAIL.
- **The three dz functions are now fully conditioned** (the known limitation of rc4 is removed). `cancel_eta`
  (sy_lib) has a fourth step: when the coefficient of η^−K at e = 1 vanishes, the powers of β = 1/(1 + η) are
  brought to a common power, β^j = β^b (1 + η)^(b−j) (exact, since β(1 + η) = 1), and the groups are cancelled
  again. sy_4: sp_dz η⁵ → η⁴, lp_dz η⁷ → η⁶, lpp_dz η⁷ → η⁶, coefficient of η^−K at e = 1 nonzero, measured pole
  orders 4.0000, 6.0000, 6.0000; all 19 functions are now complete, in both systems. Exact identity of the new forms
  with Brouwer's forms: rational arithmetic at six random rational points, and 50 digits at 20 points (sy_4, 77
  PASS). Rounding (Python mirror, double precision against 50 digits at the same double inputs, 200 random angles,
  median in eps): lp_dz 1.2, 1.7, 1.4, 1.4 at e = 0.5, 0.9, 0.99, 0.999 (rc4: 1.7, 2.2, 5.8, 17); sp_dz 1.8, 2.7,
  1.6, 2.7 (rc4: 3.0, 4.3, 12, 42); the other functions unchanged to every digit. In the state nothing changes
  (T8.6 and T8.7 print the same values as rc4).
  Regenerated with them: `private/sy_sp_dz.m`, `sy_lp_dz.m`, `sy_lpp_dz.m`, `sympy/pymirror/bl_gen_sympy.py`;
  `tests/vectors/ref30_fun_sp.csv`, `ref30_fun_lp.csv`, `ref30_fun_lpp.csv` (the rounding scale S of the dz
  columns, which is smaller now: lp_dz at e = 0.99, 34 → 3.1; and, at the ten points where lp_dz is zero to 50
  digits, the 30-digit value, which is the 50-digit noise of the form, below 1e-50 S); `tests/vectors/mean2osc_brouwer_classical.csv`
  and `mean2osc_phipps_classical.csv` (at most 7.6e-15 relative). `run_tests` T8.5: sy_sp 8.19, sy_lp 2.52 (rc4
  8.07, 2.38); every other line identical to rc4.
- **New: `maple/BL_0_canonical.mpl`** (5 checks, run separately in a new worksheet): with V. Martinusi's Poisson
  brackets on the polar-nodal seed, the Delaunay variables are canonical, and the five chain-rule operators of
  BL_lib, which every worksheet uses to differentiate, are the Poisson brackets with the Delaunay variables
  (symbolically and at 40 digits; negative control). The author's run: 5 PASS, 0 FAIL. `maple/make_mw.py` writes it as a
  table-format worksheet (`BL_0_canonical.mw`), checked to load and run in Maple 2026.2. Its mirror
  `sympy/sy_0_canonical.py` makes the same checks on the operators of sy_lib: exactly (each residual's numerator,
  reduced modulo the two square-root relations of the seed, is the zero polynomial) and at 40 digits with sympy's
  own atan2; 7 PASS, 0 FAIL (the five checks and two identities for the eccentric anomaly).
- `sympy/run_all.py --install` also installs the double-precision vectors that differ only numerically (NEAR), so
  that the shipped set is exactly the regenerated one.
- check 1B v01-04: its vectors are regenerated with the rc5 Python mirror (c3_traj.csv at most 1.1e-14 relative,
  the two c4 files 4.4e-16; the other five files identical); items and tolerances unchanged.
- check 2 v01-01 is now shipped in the same zip as the package, with its measured results. Octave pre-run on
  rc5: `CHECK 2 PASSED` (10 of 10), the same numbers as on rc4 to every digit shown; the four mutants fail as on
  rc4. Corrected in its documentation: the prediction that mutant M4 passes every short-window item was wrong
  (it fails P2.2 and P2.5 weakly on the two orbits with e = 0.001).

## v01-02 (release candidate 4, 25 Nov 2026)

From the rebuild that roots every part of the package in the two symbolic derivations and makes it reproducible
from scratch. The mathematical functions are unchanged; their generated forms, three constants, one threshold and
the tests change. Every item below is backed by a symbolic computation and a numerical measurement (listed).

- **Conditioning of the generated functions** (the main change). After η² → 1 − e², the numerators kept the factors
  (1 − e²)^j expanded in powers of e, uncancelled against the η^K of the denominator (lp_edl: a polynomial of
  degree 16 in e over η³(1 − e²)⁶; after cancellation, degree 4 over η³). Exact in exact arithmetic, but in double
  precision such a polynomial loses up to ((1 + e²)/(1 − e²))^j in relative accuracy: 7e7 at e = 0.9 and 2e10 at
  e = 0.95 for lp_edl. The forms are now cancelled group by group (`cancel_eta` in sympy, `CancelEtaG` in Maple):
  in Q[e, η]/(η² + e² − 1), η divides P + ηQ exactly when 1 − e² divides P, so each group keeps the smallest power
  of η it can. The secular rates (denominator (1 − e²)³ expanded in rc3) get the same treatment.
  Because the groups are not independent (β = 1/(1 + η), cos² + sin² = 1), whether each function as a whole needs
  the power of η that remains is checked separately, in both systems (sy_4, sy_5; `BL_keta` in BL_4, BL_5, not yet
  run in Maple): the coefficient of η^−K at e = 1 must not vanish, and the order of the pole at e → 1 is measured
  numerically (η = 1e-6 and 1e-8, 80 digits). The cancellation is complete for 16 of the 19 functions. **Known
  limitation:** the three dz functions (sp_dz, lp_dz, lpp_dz) keep one power of η more than they need (forms η⁵,
  η⁷, η⁷; poles of order 4, 6, 6), because their cancellation runs across groups through β. Cost: a relative
  rounding error in dz growing like 1/η near e = 1 (median 5.8 eps at e = 0.99 and 17 eps at e = 0.999 for lp_dz,
  against 1 to 2 eps for the other lp functions); invisible in the state (T8.6: at most 0.2 µm). Not removed in
  rc4. (A first version of this check, "no factor 1 − e² left in any group", was true by construction and could not
  have failed; it was replaced by the two checks above, which found the dz case.)
  Every conditioned form is checked to equal the form it comes from exactly, besides the 50-digit comparisons: by
  rational arithmetic, with no rounding, at six random rational points of the rational parametrization of the
  problem (sy_4; `BL_exact` in BL_4 and BL_5), and for the rates also by symbolic reduction (sy_5).
  Size of the rc3 defect in the state (T8.6 on the rc3 functions): 5.6 µm at e = 0.9 (a = 70 000 km), 2.6 mm at
  e = 0.95 (a = 140 000 km), 251 m at e = 0.99 (a = 700 000 km, outside the domain where the zonal theory is
  meaningful); rc4: at most 0.2 µm on the same states. Far below the theory's own O(J2²) error in every
  physically meaningful case, but it was a defect of the code, not of the theory.
- **EGM2008 constants**: `bl_options` computes J_n = −√(2n+1) C̄n0 from the fully normalized C̄20…C̄50
  (as printed in the official coefficient file; tide-free system, which rc4 and rc5 called zero-tide by mistake,
  corrected in rc6), so that every digit can be traced. rc3 had J2…J5 typed with 14,
  11, 11 and 8 significant digits: relative errors −2.1e-14, 1.3e-11, −1.1e-11 and −3.2e-9 (J5). Visible at about
  1e-13 in the state. The C̄n0 values must be checked by hand against the official EGM2008 file (HOW_TO_CHECK).
- **Phipps T2** (`private/bl_t2.m`): the series for dT2/dx is used for |x| < 1e-6 instead of 1e-4 (truncation
  8.3e-13 → 8.3e-21 relative; the closed form loses only a factor of about 3 to cancellation down to 1e-6).
- **New test T8** in `run_tests`: floating-point accuracy against 30-digit references of the derivation
  (constants, Kepler, coe2rv, rates, T2, the 19 coefficient functions on a grid, mean2osc and osc2mean in 4 option
  sets), with tolerances that are small multiples of eps times a computable condition number
  (`tests/README_tests.md`). rc4 passes every line in Octave; the rc3 functions fail T8.3, T8.5 and T8.6 by up to
  12 orders of magnitude.
- **New Maple worksheet BL_7** (77 checks): the hand-written parts of the package derived or verified
  symbolically, and an independent recomputation of every 30-digit reference at 50 digits. Maple worksheets are
  now v01-03 (`maple/README_maple.md`).
- **The sympy derivation is shipped in the package** (`sympy/`): sy_1 … sy_7, the Python mirror, and `run_all.py`,
  which regenerates every generated file and reference of the package from scratch and compares it with the
  shipped one (`sympy/README_sympy.md`).
- The generated files name their generator (`sympy/sy_5_codegen.py`) in their header.
- `private/bl_true_anomaly.m`: its help text said "same revolution as M", which is wrong (M = 7 gives f = −5.42;
  the result lies in (−2π, 2π]). Only the comment changes: the callers use f modulo 2π, and the short-period
  functions are now checked to be 2π-periodic in f at fixed φ (sy_7, BL_7).
- Test vectors of T1–T4 regenerated with the new functions and constants (same seed).

## v01-02 (release candidate 3, 25 Nov 2026)

From the author's MATLAB run of rc2 after the Maple worksheets passed (all 0 FAIL, 19 files): run_tests failed one line,
the new T6 for brouwer/classical, 2.1e-10 against the tolerance 1e-10. Only the test changes.

- The difference comes from states above 179.3 deg with retrograde = 'classical' (worst 1.5e-10 in position at
  179.991 deg, e = 0.004; then 2.9e-11 at 179.80 deg, e = 0.80; everything below 179.3 deg is under 3e-13). There
  the classical forms contain 1/(1 + cos i) (8.5e7 at 179.991 deg), so two forms that are identical in exact
  arithmetic (the Maple worksheets verify the identity to 1e-52) differ by round-off. 1.5e-10 is 2.6 mm on that
  orbit (a = 17 131 km); the package warns above 175 deg with 'classical' and recommends 'mirror'. Which of the
  two forms is closer to the exact value there was not determined.
- run_tests T6 for brouwer/classical is split: 1e-10 outside the package's warning zones, 1e-8 inside them (near
  63.4 deg with 'brouwer', above 175 deg with 'classical'). 1e-8 is about eps/(1 + cos i) = 9.4e-9 at the most
  extreme state of the vector, the round-off amplification that the factor 1/(1 + cos i) allows. The phipps/mirror comparison keeps 1e-10 everywhere
  (3.9e-15 in the run).
- check1b keeps its items (v01-02): its C11.2 states (those of C1) contain no inclination above 170 deg. Only the
  example folder paths in its README and help text were made generic (BL_rcN).


From the first Maple run of the worksheets (check 1C on rc1, the author's machine). The sympy-generated functions, which
the package uses by default, are not changed; only the Maple route and the way the package picks a set.

- **Bug in the Maple average** (`BL_lib.mpl`, `AvgL`): the average over the mean anomaly returned polynomials in
  cos(g) and sin(g) without applying cos(g)^2 + sin(g)^2 = 1. V2bar came out as
  -J2 (3c^2 (cos^2 g + sin^2 g) - 3 (cos^2 g + sin^2 g) + 2)/(4 L^6 eta^3) instead of -J2 (3c^2 - 1)/(4 L^6 eta^3).
  Every numerical check passed (the two forms are equal), but:
  (1) g stayed in the secular rates, so BL_5 refused to write mp_sec_dsl, mp_sec_dsg, mp_sec_dsh;
  (2) the critical divisor 1 - 5c^2 stayed hidden inside that factor, so the T-form and the Phipps form were not
      applied: the 10 long-period files that were written (mp_lp_*, mp_lpp_*) do not use T, and mp_lpp_* are
      singular at the critical inclination (inferred from the printed ng = 3 J2 (5c^2 (cos^2 g + sin^2 g) - 3 (...) + 2)
      / (4 eta^4 L^7); the written files themselves were not inspected). Those files must not be used.
  Fix: AvgL reduces sin(g)^2 -> 1 - cos(g)^2 (a canonical form), so the identity is applied exactly.
- **Structural checks in the worksheets**, because a numerical identity test cannot see a dependence that is
  identically constant: BL_1 and BL_2 check the symbols of V2bar, H2sec, the three rates and ng (no g); BL_4 checks
  that every regular form has a denominator that does not vanish at e = 0 and i = 0, that the T-forms have no
  critical divisor left outside T, and that the Phipps forms are finite at the critical inclination (26 checks).
- **BL_4 Regularize**: the coefficients of e^0 .. e^(m-1) that are tested to be zero are now removed before the
  division by e^m. Before, a coefficient that is zero only through a trigonometric identity could leave a 1/e term
  with a zero coefficient in the generated code (0/0 at e = 0).
- **BL_5 all or nothing**: the 19 functions are generated first and written only if all 19 succeed; otherwise no
  file is written and old mp_*.m files are removed. Each function prints PASS or FAIL, and BL_5 now prints a
  summary like the other worksheets (in rc1 it had none, so its three errors were easy to miss). The 16 warnings
  "procedure/module options ignored" are gone (the procedures are built without the options of unapply).
- **Package**: `source = 'auto'` uses the Maple set only if all 19 mp_*.m files are present, otherwise the sympy
  set (with the warning BrouwerLyddane:incompleteMaple if some, but not all, are present). In rc1, a partial set
  made 'auto' pick Maple and then stop with bl_functions:missing.
- **run_tests T6**: an incomplete Maple set is a FAIL (not a crash); T6 now compares both critical options
  (phipps/mirror and brouwer/classical).
- **check1b v01-02**: 54 items (C11.2 added: Maple vs sympy with the default options, 1470 states);
  `bl_check1b('maple')` stops at once with a clear message if the Maple set is not complete.
- HOW_TO_CHECK.md: the folder paths were wrong (one level missing) and are corrected; the expected PASS counts
  of every worksheet are listed.

## v01-02 (release candidate 1, 25 Nov 2026)

From check 1A (run_tests in MATLAB R2026b: all PASS) and check 1B (53 items, all PASS in MATLAB R2026b on
v01-01; Octave pre-run). No change to any formula or generated coefficient function: the numbers of v01-01 are
reproduced to the last digit.

- **Options are validated before use** (new `private/bl_check_options.m`, called by `bl_options`,
  `bl_mean2osc`, `bl_osc2mean`, `bl_secular_rates`; error identifier `bl_options:value`). v01-01 returned NaN
  without an error for J2 = 0 (the long-period terms contain J3/J2, J4/J2, J5/J2), and accepted non-positive mu
  or re, a non-integer maxit and a structure with missing fields.
- **bl_osc2mean** saves and restores the state of each warning identifier it switches off. v01-01 restored the
  whole warning state, which in GNU Octave left a warning off if the user had switched it off and on before
  (MATLAB was not affected: check 1B item C13 passed there).
- **run_tests** no longer prints about 230 warnings: T2 switches the expected near-critical and near-180°
  warnings off (each identifier's own state is restored after T2) and says so in one line.
- **README**:
  - T2 tolerance stated as 1e-10 (the code's value; v01-01 said 1e-12).
  - The sentence "mirror agrees with classical to 1 m below 170°" was wrong. The two branches differ at O(J2²):
    about 1 m for a near-circular LEO, 25 m at 150° and 0.7 km at 170° for e = 0.7, at equal mean elements.
    Replaced by measured numbers, including the one-day accuracy from an osculating start, which is the same for
    both branches up to 175°.
  - "The theory is already off by about 90 km at 63.3°" replaced by a measured table near the critical
    inclination (three orbits, both options, one day from an osculating start, against the J2–J5 truth).
  - The accuracy table is now for the package's own model and defaults (J2–J5, EGM2008), with the J2-only and
    J2/2 columns and the ratio; it equals item C3 of check 1B.
  - Option validation, the comprehensive check (`check1b`) and the measured speed are described.
- **Maple** `BL_lib.mpl`: `BL_check` forms the difference with the 30-digit reference at Digits = 40. In v01-01
  it was formed at the session's Digits (10 by default). That is harmless if Maple rounds only the result, but
  the same pattern failed in the author's first Maple run of another set of worksheets, so it is removed here before the BL
  worksheets are run.
- Comment in `bl_mean2osc`: T2 = 1/x exactly in double precision for |x| > 0.612 (was 0.61).

## v01-01 (24 Nov 2026)

First complete version: classical Brouwer–Lyddane with switchable options (critical = phipps, retrograde =
mirror), sympy-generated coefficient functions, Maple worksheets that regenerate them, run_tests T1–T7.
