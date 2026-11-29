# sympy derivation: Brouwer–Lyddane from scratch, second system (package version 1.2, v01-02)

An independent derivation of the same theory as the Maple worksheets (`../maple/`), written in Python/sympy
script by script as their mirror. It produces the coefficient functions the package uses by default
(`bl_options('source', 'sympy')`), the Python mirror of the package used for the test vectors, and every
reference value of the tests. Maple and sympy share no code: they agree because they derive the same functions
(BL_1 to BL_5 compare with the 30-digit values of sy_6; BL_7 recomputes all references of sy_7; the MATLAB test T6
compares the two generated sets).

| Script | Derives / writes | Mirror of | Checks |
|---|---|---|---|
| sy_lib.py | Delaunay derivatives, zonal potential (Rodrigues), average over l, antiderivative in f, zero tests, `cancel_eta` (conditioning; since rc5 with step 4, `common_beta`), `pole_order`, `exact_equal` (randomized exact-arithmetic identity test: exact rational values at six random rational points; Schwartz–Zippel bound below 1e-36, which assumes points chosen independently of the forms) | BL_lib.mpl | – |
| sy_0_canonical.py | the Delaunay variables built from the polar-nodal seed are canonical, and the chain-rule operators of sy_lib are the Poisson brackets with the Delaunay variables: exactly (reduction modulo the two square roots of the seed) and at 40 digits (sympy's own atan2); negative control. Run on its own (`python sy_0_canonical.py`, a few seconds); not part of run_all, since it writes no file | BL_0 | 7 |
| sy_1_shortperiod.py | V2bar, W1 (homological equation); comparison with Brouwer eq. (15) | BL_1 | 7 |
| sy_2_secondorder.py | H2* (J2², J3, J4, J5), secular rates, long-period generator S* | BL_2 | 12 |
| sy_3_lhd.py | Lie–Hori–Deprit second order, K2 = H2* | BL_3 | 4 |
| sy_4_lyddane.py | Lyddane quantities, removal of 1/e and 1/sinI (1/sinI kept in the Phipps forms lpp_dI and lpp_dz, used only for 55.4°–124.6°, sin i ≥ 0.82), T-form, Phipps forms, conditioning and its completeness (coefficient at e = 1, pole order), identity with Brouwer's forms (`exact_equal`); since rc10 also the Phipps forms against Q + R·Tc for independent rational Tc and Tcp (the Phipps content, invisible at Tc = 1/x), with two negative controls | BL_4 | 84 |
| sy_5_codegen.py | conditioned secular rates (completeness, exact identity with sy_2); `../private/sy_*.m` (19 functions) and `pymirror/bl_gen_sympy.py` | BL_5 | 29 |
| sy_6_refvals.py | `../maple/BL_reference_values.mpl` (30 digits at one test point, read by the worksheets) | – | – |
| sy_7_assembly.py | hand-written parts of the package (anomalies, Lyddane's recombination, mirror branch, Phipps T2, EGM2008 constants) and the 30-digit references `../tests/vectors/ref30_*.csv` of the MATLAB test T8 | BL_7 | 69 |
| check_bl7_logic.py | dry run of BL_7, Part 6, with the sympy forms and with Brouwer's unregularized forms | BL_7 Part 6 | 22 |
| pymirror/blpy.py | the package in Python (double precision), with the generated functions | the MATLAB package | – |
| compare_vectors.py | the numerical comparison of the seven double-precision vectors, used by run_all.py; also on its own: `python compare_vectors.py NEWDIR` | – | – |
| controls_compare.py | 23 controls of the comparison step of run_all.py: each changes one shipped product on purpose and checks that the comparison says DIFF (or NEAR where the change is allowed); `python controls_compare.py`, a few seconds; output `expected_output_controls_compare.txt` | – | 23 |
| pymirror/make_vectors.py | `../tests/vectors/{kepler, mean2osc_*, osc2mean_phipps_mirror, rates_phipps_mirror}.csv` (tests T1 to T4) | – | – |

## Reproduce everything from scratch

Requirements: Python 3.10 or later with sympy 1.14.0, mpmath 1.3.0 and numpy (tested: Python 3.13 with numpy 2.5
on Linux, Python 3.15.2 with numpy 2.5.4 on Windows).
The sympy version matters for the byte comparison: another version may print the same expressions in another
order (the functions would still be identical).

    cd BrouwerLyddane\sympy
    python run_all.py

It empties and uses `sympy/work/` (or a folder given as the first argument), runs sy_1 to sy_7, the Python
mirror and check_bl7_logic.py, and compares every product with the file shipped in the package. Running time
about 25 minutes on a 4-core Linux machine (rc10: 1541 s, of which sy_3 1091 s and sy_2 369 s, with other jobs
running; 1462 s in an earlier run), 28 minutes on the
author's Windows laptop (rc10: 1690 s, of which sy_3 1220 s and sy_2 386 s; rc8: 1611 s). Complete outputs:
`expected_output_run_all_linux.txt` (rc10, Linux: 41 SAME) and `expected_output_run_all_windows.txt` (rc10, Windows:
34 SAME, 7 NEAR, with the values quoted below). sy_0 on Windows: `expected_output_sy_0.txt` (captured from
PowerShell, so it has a leading empty line and trailing blanks that a fresh run does not print; the content is the
same).

**Success condition:** every script ends with `0 FAIL`; every comparison line reads SAME (or NEAR for the seven
double-precision vectors, see below); the last line reads
`run_all: every step passed, every shipped file reproduced`. Then `python controls_compare.py` ends with
`controls_compare: 23 of 23 controls give the expected verdict`.

Expected counts (sy_0, run separately: 7 PASS): sy_1 7 PASS, sy_2 12, sy_3 4, sy_4 84, sy_5 29, sy_6 0 (it only
writes), sy_7 69, check_bl7_logic 22; then 34 SAME lines (19 `private/sy_*.m`, `bl_gen_sympy.py`,
`BL_reference_values.mpl`, 13 `ref30_*.csv`) and 7 lines for the vectors.

What "identical" means here:
- byte for byte for the 34 symbolic and mpmath products. Their values come from sympy and mpmath, not from the
  platform's math library, with one exception that cannot change them: sy_7 calls `math.cos` and `math.expm1` to
  make the package's direct/T-form decision of the Phipps option for the states of `ref30_mean2osc_*.csv` in
  double, as `bl_m2o_row.m` does, and checks that no state lies where that decision could depend on the last bit
  (0.598 < |x| < 0.612; none does). The cosines of sy_7's grid are taken from mpmath and rounded, rather than from
  `math.cos`, for the same reason. Every subprocess runs with `PYTHONHASHSEED=0`. Every file is written with Unix
  line endings (`newline='\n'`) on every platform. Up to rc6 the scripts used Python's default, which writes
  Windows line endings on Windows, so there the comparison would have reported the 34 files as DIFF although their
  content was identical; found before the first Windows run, fixed in rc7, and tested on Linux by a run that makes
  Python write Windows line endings (rc6: 34 DIFF, rc7: 34 SAME). The Windows runs of rc7, rc8 and rc10 (Python
  3.15.2) then gave the 34 files SAME.
- numerically for the seven double-precision vectors of the Python mirror (numpy's sin, cos and exp may differ in
  the last bit between platforms), by `compare_vectors.py`: the six-element columns through the Cartesian state,
  |[r1 − r2, (v1 − v2)|r2|/|v2|]|/|r2| ≤ 1e-12 per row (as the MATLAB tests T2 and T3), the secular rates relative
  ≤ 1e-12, Kepler's E ≤ 1e-12 (absolute for |E| ≤ 1 rad, relative above), the generator's inputs and the valid
  flags identical, the osc2mean iteration counts within 1, the same NaN pattern; every value is printed. On the
  author's Linux machine the files are byte-identical. Up to rc7 run_all compared these files column by column,
  |new − old|/max(1, |old|) ≤ 1e-12. That is meaningless for undefined angles: at e = 0, i = 0 or i = π only ω + M,
  or Ω ± ω, is defined, and on the first Windows run (rc7, Python 3.15.2, 26 Nov 2026) a last-bit difference split
  them differently in 59 of the 120 rows of `osc2mean_phipps_mirror.csv` (all with mean e = 0, i = 0 or π;
  Cartesian states equal to 5.4e-15), so run_all reported one DIFF although the orbits were the same. On the rc8
  files the new comparison gave at most 8.7e-15 (osc2mean), 3.6e-15 (rates, relative; the old measure was absolute
  for numbers below 1) and 2.3e-13 (mean2osc, classical option near i = 180°, where the classical form amplifies
  round-off by 1/(1 + cos i); the margin to 1e-12 is 4 there; from rc10 on the classical rows stop at 179°). The
  Windows run of rc10 (29 Nov 2026) gave at most 8.7e-15 (osc2mean), 3.6e-15 (rates), 6.1e-15 (mean2osc) and
  2.6e-26 (Kepler).
- the comparison itself is tested by `controls_compare.py`: 23 controls, each of which copies the shipped products
  into a temporary folder, changes one thing and runs the comparison. It must say DIFF for a 1e-10 relative change
  of a, a 1e-9 rad change of M, ω + 1 and M − 1 at e = 0.62, a 1e-10 relative change of a rate, an input moved by
  one ulp, a flipped flag, a row made NaN, E + 1e-11, two extra iterations, a shipped file that is not regenerated
  (three kinds), an extra file, a negative or infinite a, an infinite e, e = 1.5 (which crashed the comparison of
  rc9), and in osc2mean a negative a and an infinite Ω; and NEAR for one extra iteration, for Ω + 2π and for a
  different split of an undefined angle. Controls 14 to 23 are new in rc10: the reviewers of rc9 found these holes.
  Limit: the Cartesian comparison cannot see a multiple of 2π in an angle; keeping the revolution count is tested
  by check 1B, item C5.5.

`python run_all.py --install` copies the regenerated files over the shipped ones (use it only after a deliberate
change of the derivation; then rerun the MATLAB tests and the Maple worksheets).

## Conventions

As in the Maple worksheets: mu = Re = 1 (lengths in Earth radii), Delaunay variables l, g, h, L, G, H with
L = sqrt(a), G = L η, H = G cos i; Hamiltonian H = −1/(2L²) + V with the zonal potential
V = Σ Jn/r^(n+1) Pn(sin φ). Unlike the Maple worksheets, which keep η and sin i as symbols from the start and
differentiate by the chain rule, sympy works with the expressions η = sqrt(1 − e²) and sin i = sqrt(1 − c²) and
differentiates them directly; the symbols `eta`, `sI` and `beta` = 1/(1 + η) are substituted for them only in sy_4,
for the regularization, and stay in the generated code. The two routes share no step. Nothing is taken from a paper
except the definition of the problem; Brouwer's printed formulas appear only as comparisons, after our own result.
