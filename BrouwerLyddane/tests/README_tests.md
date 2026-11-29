# Tests of the BrouwerLyddane package (version 1.2, v01-02)

Run in MATLAB (R2019a or later, no toolbox; tested in R2026b) or in GNU Octave (tested with 8.4):

    cd tests
    run_tests

In GNU Octave, first put the two shims of `tests/octave` on the path with its full name,
`addpath(fullfile(pwd, 'octave'))` (a relative `addpath octave` is lost when T8 changes folder): Octave 8.4 has no
`readmatrix` and no `ode113`. The shims are a CSV reader and a call of Octave's `ode45` with the same tolerances;
never put them on the MATLAB path (`tests/octave/README.md`). Because T7 then integrates with `ode45`, its Octave
values differ slightly from MATLAB's.

**Success condition:** every line ends in PASS and the last line is `ALL TESTS PASSED`. A single FAIL is a failure
of the package. T6 runs only when the 19 Maple-generated files `private/mp_*.m` exist (Maple worksheet BL_5);
otherwise it prints "T6 skipped" and T8 checks the sympy-generated functions only. T10.1 runs only in MATLAB (Octave
has no string class) and prints "T10.1 skipped" in Octave.

The complete outputs are shipped: `expected_output_octave.txt` (rc10, GNU Octave 8.4, Linux, sympy set) and
`expected_output_matlab_sympy.txt`, `expected_output_matlab_maple.txt` (rc10, MATLAB R2026b Update 1, Windows,
29 Nov 2026, without and with the Maple set). In that run T10.1 printed the perigee warning of its own test state
(mean perigee 6300 km) twice; rc11 switches that expected warning off inside T10.1, which is the only change of
run_tests from rc10 to rc11, so the two warning blocks are removed from these records. A run prints the same lines;
the numbers may
differ in their last digits from one platform to another (math library), always far inside the tolerances.

## What each test compares, and with what

| Test | Compared with | Tolerance | Measured, rc10, Octave 8.4 (Linux) | Measured, rc10, MATLAB R2026b (Windows) |
|---|---|---|---|---|
| T1 Kepler | Python mirror, same algorithm (vectors/kepler.csv) | 4 eps relative; residual 8 eps | 0; 1.8e-16 | 0; 1.8e-16 |
| T2 mean2osc | Python mirror (vectors/mean2osc_*.csv), up to 300 states, 4 option sets | 1e-12, relative state | 1.9e-15 | 4.6e-15 to 5.0e-15 (rc8: 2.3e-13 classical, with tolerance 1e-10 and states up to 179.991°) |
| T3 osc2mean | Python mirror (vectors/osc2mean_phipps_mirror.csv), 120 states; round trip | 1e-12 | 7.3e-15; 2.0e-14 | 1.2e-14; 8.8e-15 |
| T4 secular rates | Python mirror (vectors/rates_phipps_mirror.csv) | 1e-12 relative | 0 | 6.9e-16 |
| T5 regularity | e = 0 and i = 0 exactly; mirror = classical at i = 90° ± 1e-9 rad | finite; 1e-6 km | finite; 1.8e-12 km | finite; 1.8e-12 km |
| T6 Maple vs sympy | the two independently generated sets of coefficient functions | 1e-12 outside the warning zones, 1e-11 inside | skipped (no Maple here) | 2.6e-15, 2.5e-15, 6.1e-16 (rc8, with tolerances 1e-10 and 1e-8: 2.6e-15, 2.5e-15, 1.0e-14) |
| T7 order test and regression | numerical integration (ode113, RelTol 1e-13), 1 day: J2-halving ratio of a J2-only field; GNSS error with J2–J4 against the Python mirror's own value | ratio 4 ± 0.2; 14.37 ± 0.5 m | 7.3e-3; 3.0e-3 m | 7.3e-3; 3.0e-3 m |
| T8 accuracy | 30-digit references of the symbolic derivation | small multiples of eps, below | all pass, below | all pass, below |
| T9 constants and tide option | T9.0: J2…J5, mu, re and the tide system against `data/EGM2008_ICGEM_head.gfc`; T9.1: `bl_options('tide', 'free')` is the default; T9.2–T9.3: `'zero'` changes J2 only, by √5 · 4.1736e-9; T9.4: misuse stops with `bl_options:tide`; T9.5: LEO one-day difference = README value 3.964 m | 0 (last bit), eps, 0; identical; 1e-9; 4 eps; 0 misses; 0.01 m | 0, 0, 0; identical; 1.1e-11; 0; 0 misses; 4.7e-4 m | 0, 0, 0; identical; 1.1e-11; 0; 0 misses; 4.7e-4 m |
| T10 interface and robustness (new in rc10) | T10.1 MATLAB strings as options; T10.2 the 22 documented input errors; T10.3 int32 input; T10.4 each warning once per call, with the row count; T10.5 `onfail = 'flag'` never hides an error of the options or of the installation; T10.6 osc2mean at e = 0.99–0.997 at perigee (36 states); T10.7 independence from the split of an undefined angle (12 splits) | identical; 0 misses; 0; 0 misses; identifier; round trip 1e3 a eps/(1 − e); 1e-13 | skipped (Octave); 0; 0; 0; yes, yes; 9.0 (33 status 0, 3 status 1, at most 61 iterations); 1.6e-15 | 0, 0; 0; 0; 0; yes, yes (the second case is skipped when the Maple set is present); 8.8 (32 status 0, 4 status 1, at most 56 iterations); 1.6e-15. The status split differs by one row between the platforms; both pass |

Whole run: about 30 s in Octave, a few seconds in MATLAB.

**What T1 to T7 test, and what they do not.** T1 to T5 compare the package with the Python mirror
(`sympy/pymirror/blpy.py`), a second implementation of the same formulas in double precision: they find
transcription errors in the hand-written MATLAB code, not errors in the theory. T6 compares the two derivations
(Maple and sympy) through their generated code. T7 is an order test, not an accuracy test: with a J2-only field it
halves J2 and expects the one-day error to drop by 4. Over one day this sees the short-period terms and the
first-order rates, but not the long-period terms or the second-order rates, whose effect over a fixed window also
scales like J2² (a long-period error changes by eps·J2·f′(g)·ġ·T with ġ itself O(J2)). The second line of T7 is a
regression value (the package against the Python mirror's own one-day error, 14.37 m), not a comparison with an
independent truth. The physics of the long-period terms and of the second-order rates is tested by the long-window
test `check1b/gen/long_window.py` and by check 2 (P1.3, P2.6), over windows in which the perigee turns by a large
angle; over one day (T7, check 1B C3) an error in those terms scales like J2², as the truncation error does, and
cannot be told apart from it. T8 is the only test of the floating-point accuracy against exact values.

**Why the tolerances of T2, T3 and T6 are tighter in rc10.** In rc9 and earlier, T2 and T6 included classical states
up to 179.991°, where the classical forms carry 1/(1 + cos i) up to 8.5e7; the tolerances 1e-10 and 1e-8 had to
allow for it. From rc10 on the classical branch stops above 179° (error `BrouwerLyddane:retrograde`; the mirror
covers 179°–180°), so the classical rows of the vectors stop at 179° (1/(1 + cos i) ≤ 6.6e3), and the tolerances
are 1e-12 (1e-11 inside the warning zones of T6), 50 to 500 times the largest measured values. The vectors
`mean2osc_brouwer_classical.csv` and `mean2osc_phipps_classical.csv` changed for that reason (their validity
column); every other double-precision vector is byte-identical to rc9's.

## T8: floating-point accuracy against 30-digit references

The references `vectors/ref30_*.csv` are written by `sympy/sy_7_assembly.py` at 50 digits (printed with 30) and
recomputed independently by the Maple worksheet `maple/BL_7_assembly.mpl` from the Maple derivation (agreement
1e-25 required there). Every input of a reference is an exact double, written as its exact decimal expansion, and
the constants are the doubles of `bl_options.m` (`ref30_constants.csv`), so a reference is the exact value of the
package's function at the package's own inputs. A difference is therefore the package's own rounding error and
nothing else. Each tolerance is a small multiple of eps (2.2e-16) times a condition number or scale that can be
computed from the inputs:

| Item | Quantity | Scale | Tolerance | Measured, rc10, Octave | Measured, rc10, MATLAB R2026b |
|---|---|---|---|---|---|
| T8.0 | mu, re, J2..J5 of bl_options | – | exactly equal | 0 | 0 |
| T8.1 | Kepler, 84 pairs (M up to 1000, e up to 1 − 2^-20) | condition of Kepler's equation: \|ΔE\|(1 − e cos E) ≤ eps (1 + \|M\|) | 4 | 0.99 | 0.99 |
| T8.2 | coe2rv, 18 states | κ = 2 + \|Ω\| + \|ω\| + (2 + \|M\|)/(1 − e cos E) | 4 eps κ | 0.49 | 0.32 |
| T8.3 | secular rates, 16 states: dM/dt | n0 | 4 eps n0 | 0.98 | 0.98 |
| T8.3 | secular rates: dω/dt and dΩ/dt | Sg = 3 n0 \|J2\| (re/p)², the size of the first-order rates | 8 eps Sg | 2.14 | 2.14 |
| T8.4 | Phipps T2 and dT2/dc, 58 values of c (\|x\| from 0 to 4) | relative | 4 eps, 8 eps | 0.63, 1.7 | 0.63, 1.7 |
| T8.5 | sp: 6 functions × 108 points | S = Σ\|terms\| | 64 eps S | 8.19 | 8.2 (sympy); Maple 7.0 (rc10 session; 10.2 and 8.5 in the rc6 and rc8 sessions) |
| T8.5 | lp: 5 functions × 108 points | S | 64 eps S | 2.52 | 2.5; Maple 2.2 |
| T8.5 | lpp: 5 functions × 108 points (new grid in rc10, below) | S | 64 eps S | 3.80 | 3.80; Maple 11.4 |
| T8.5 | sec: 3 functions × 54 points | S | 64 eps S | 2.10 | 2.1; Maple 1.6 |
| T8.6 | mean2osc, 15 to 18 states, 4 option sets | κ of the osculating elements | 8 eps κ | 0.96 | 0.86 (both sets) |
| T8.7 | osc2mean of the reference osculating elements | κ of the mean elements | 8 eps κ | 1.17, 3.45 | sympy 1.43, 2.80; Maple 1.00, 2.86 (rc10 session) |

The grid of T8.5: e ∈ {0, 1e-3, 0.1, 0.5, 0.9, 0.99}; two (g, f) pairs (one for sec); for sp, lp and sec
i ∈ {0, 1, 30, 40, 63.4, 90, 120, 150, 179}°; for lpp i ∈ {56, 60, 63.4, 66.7, 70, 73, 110, 116.6, 124}°, the
only inclinations where the package uses the lpp forms (55.4°–73.8° and 106.2°–124.6° with `critical = 'phipps'`,
where T2 differs from 1/x in double precision). rc9 and earlier tested lpp at 40, 63.4, 90 and 120°, two of which the
package never uses (finding of the rc9 review); `ref30_fun_lpp.csv` is the only reference file that changed in rc10.
The states of T8.6 include e = 0.9, 0.95 and 0.99 (perigee 7000 km), M = 25 and M = −2.5, i = 0, 179.5° and 180°
(mirror), and the critical inclination (Phipps).

The lines of T8.5 and T8.7 that evaluate the Maple set (mp_*) belong to one Maple session: the Maple-generated files
differ in their last bits from one Maple session to the next (same mathematics, Maple's order of terms;
`../maple/README_maple.md`), so these lines may change in their last digits after a new Maple run. The table gives
the values of two sessions (rc6 and rc8).

**Where the scales come from, and what they are not.**
- κ (T8.2, T8.6, T8.7) is the first-order condition number of the Cartesian state with respect to a relative
  rounding of each element: a and i contribute 1, Ω and ω their size (an angle is rounded relative to its value),
  e and M through Kepler's equation, dE = (dM + sin E de)/(1 − e cos E). The package cannot do better than eps κ
  even with exact arithmetic inside, because its inputs are already rounded.
- Sg (T8.3) is used for dω/dt and dΩ/dt because these rates vanish at 63.4° and 90° while their terms do not: a
  relative error is meaningless there, and n0 (used up to rc9) is at least 300 times larger than the rates
  (Sg/n0 = 3 |J2| (re/p)² ≤ 3.3e-3), so it hid errors of the rates.
- S (T8.5) is the sum of the absolute values of the terms of the function written as a sum of monomials, at the
  exact point. For that expanded form, the rounding error of the evaluation is at most a small multiple of eps S
  (Higham, *Accuracy and Stability of Numerical Algorithms*, 2002, ch. 3 and 5), and S/|f| is its condition number.
  The generated code does not evaluate the expanded form: it uses common subexpressions and a different order.
  S is then a scale, not a proven bound; the tolerance 64 is an empirical margin of 8 over the largest measured
  value (8.2, sp group). The error also contains the rounding of the derived inputs (η, sin i, β, φ, T, Tc, Tcp),
  which the test passes as doubles, as the package does.
- How the tolerances were set (honestly): a first version of T8 used plain multiples of eps and failed on states
  with large angles (M = 25) and high eccentricity, where the inputs themselves are ill-conditioned; κ was then
  introduced for T8.2, T8.6 and T8.7. The multipliers 4, 8 and 64 are margins of 2 to 8 over the largest values
  measured with rc4. They are loose enough not to be fitted to rc4 and tight enough to matter: the forms of rc3,
  which carried uncancelled factors (1 − e²)^j, failed them by up to 12 orders of magnitude (T8.5: 3.7e8, 8.8e12,
  2.2e12 and 4.3e5 for sp, lp, lpp and sec; T8.6: 6e8; T8.3: 374), measured by running T8 on the rc3 files
  `private/sy_*.m`, which are not shipped.

**What T8 does not test.** It does not test the theory (T7, check 1B and check 2 do). T8.0 only checks that the
package and the references use the same doubles; T9.0 checks those doubles against the EGM2008 excerpt shipped in
`data/` (its origin: `data/README_data.md`). Whether that excerpt is the official file can only be checked against
the ICGEM download itself, by comparing the first 60 lines. The references of T8 come from the same derivation as
the code; their independence comes from the Maple recomputation (BL_7) and from the fact that they are values of
the functions, not of a particular form: Brouwer's unregularized forms reproduce them to 3e-30 wherever they are
defined (`sympy/check_bl7_logic.py`).

## T10: interface and robustness (new in rc10)

T10 tests what a user meets before any number is computed, after the rc9 review found that string options and some
input checks did not behave as documented:
- T10.1 (MATLAB only): options given as MATLAB strings (`"phipps"`) and an options structure edited with string
  fields give results identical to the char options.
- T10.2: each of 22 wrong inputs (complex, char, 3-D arrays, i above 179° with the classical branch, an osculating result
  that is not an ellipse, e ≥ 1, a < 0, i outside [0, π], too few columns, NaN times, degenerate r and v, column
  vectors, e ≥ 1 in coe2rv, non-finite or complex Kepler input, a misspelt option field, an out-of-range tolerance,
  options without names) stops with the identifier listed in README.md, "Errors and warnings".
- T10.3: int32 input gives exactly the double result (integer arithmetic would round).
- T10.4: each of the five row warnings (perigee in mean2osc, osc2mean and propagate; near-critical; near-180°) is
  issued once per call of 50 rows, and its message gives the count "50 of 50 rows".
- T10.5: with `onfail = 'flag'`, an invalid option (mu = −1) still stops with `bl_options:value`, and a missing
  Maple set still stops with `bl_functions:missing`; only rows that cannot be solved are flagged.
- T10.6: osc2mean at e = 0.99, 0.995 and 0.997 with perigee radius 8000 km, at perigee and just after it, at six
  inclinations from 0 to 180°: every row ends with status 0 or 1, and the round trip osc → mean → osc agrees to
  1e3 · a eps/(1 − e), the round-off level of the position near perigee.
- T10.7: at e = 0 the result depends only on ω + M, at i = 0 only on Ω + ω, at i = 180° with the mirror only on
  Ω − ω; 12 different splits of each undefined angle give the same Cartesian state to 1e-13.

## The reference files and where they come from

| File | Written by | Recomputed by |
|---|---|---|
| vectors/kepler.csv, mean2osc_*.csv, osc2mean_phipps_mirror.csv, rates_phipps_mirror.csv | sympy/pymirror/make_vectors.py (double precision, numpy; seed 20261124) | – |
| vectors/ref30_*.csv (13 files) | sympy/sy_7_assembly.py (mpmath, 50 digits) | maple/BL_7_assembly.mpl (Maple, 50 digits) |

`sympy/run_all.py` regenerates all of them from scratch and compares them with the shipped files (byte for byte
for ref30_*.csv; numerically, to 1e-12, for the double-precision vectors, whose last bits may depend on the
platform's libm: element columns through the Cartesian state, rates relative, `sympy/compare_vectors.py`).
