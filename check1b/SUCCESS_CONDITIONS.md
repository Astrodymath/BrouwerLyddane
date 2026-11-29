# Check 1B of the BrouwerLyddane MATLAB package: success conditions

Check version v01-08 (26 Nov 2026; text updated on 29 Nov 2026 with the author's MATLAB results, the script is unchanged), for package version 1.2 (v01-02). Script: `bl_check1b.m` v01-08; the items of v01-07 keep their IDs, tolerances and values.

v01-00 of this check ran on package v01-01 in MATLAB R2026b on 25 Nov 2026: **53 of 53 PASS**, 3 s, C3 table
identical to the one below. v01-01 of the check adds eight C6 cases for the option validation of package v01-02
(they run only when `private/bl_check_options.m` exists) and restores warnings per identifier. v01-02 adds C11.2
(Maple against sympy with the default options as well, after the first Maple run showed that a defective Maple set
can be written) and stops `bl_check1b('maple')` at once if the Maple set is not complete (19 files). v01-03 takes the
Python mirror and its generated functions from package rc4 (conditioned forms, EGM2008 constants), uses the same
constants in the numerical truth (`gen/truth.py`: J_n = −√(2n+1) C̄n0), regenerates every vector, and names the
log and results files after the source. Items and tolerances are unchanged. Against the vectors of v01-02 (rc3)
the new ones differ by at most: c1 1.8e-9 rad (osculating ω; 9.5e-9 relative in e), c2 4e-11 relative, c3_traj
5.2e-8 km, c3_truth 3.3e-5 m in the error columns (1.5e-6 relative), c4 1.3e-9 rad (mean ω) and two iteration
counts (one fewer each, 7 → 6 and 5 → 4), c7 8.7e-12 relative, c9 identical. These come from the corrected constants (J5 by 3.2e-9,
J3 and J4 by about 1e-11, relative; J5/J2 and J3/J2 enter through terms that grow like 1/e at small e) and, in
the mirror-based vectors, from the conditioned forms. The NaN patterns are identical. `gen/near_singular.py`
(the near-critical and near-180° tables of the package README), rerun with rc4, prints the same values to every
digit as with rc3. v01-04 takes the Python mirror from package rc5 (the three dz functions with complete
conditioning) and regenerates every vector; items, tolerances and the script are unchanged. Against the vectors of
v01-03: c1, c2, c3_truth, c7, c9 identical byte for byte; c3_traj at most 1.1e-14 relative, the two c4 files
4.4e-16 and 3.1e-16; the NaN patterns are identical. `gen/near_singular.py`, rerun with rc5, prints the same
values to every digit as with rc4. v01-05 changes only the comments of `gen/truth.py` and `gen/blpy.py` (the
EGM2008 constants are tide-free; rc4 and rc5 called them zero-tide). v01-05 on rc6 in MATLAB R2026b (the author, 26 Nov
2026, Windows): **54 of 54 PASS** with the Maple set (3 s) and with the sympy set (2 s); the C3 table identical to
the Octave run to every printed digit; every item value the same in the two runs except C3.2 (2.922e-7 and
2.925e-7 m, tolerance 1e-3); C11 Maple vs sympy 8.0e-16 and 5.1e-15; C12 10.4 to 10.7 us per state (mean2osc),
208 to 232 us (osc2mean). v01-06 changes one line of `gen/make_vectors_1b.py` (Unix line endings on every
platform); simulated on Linux with Windows line endings, the regenerated vectors are byte-identical to the shipped
ones, and they were not before. v01-06 on rc8 in MATLAB R2026b (the author, 26 Nov 2026, Windows): **54 of 54 PASS** with
both sets (3 s each); the C3 table identical again; the sympy run gave every item value as on rc6; the Maple run
gave C3.1 3.025e-10 km (rc6: 3.906e-10), C3.2 2.922e-7 m (rc6: 2.922e-7), C11 7.572e-16 and 5.199e-15 (rc6:
8.032e-16 and 5.130e-15), every other value as on rc6. The Maple run's values move because the Maple-generated
functions differ in their last bits from one Maple session to the next (package CHANGELOG rc9; same mathematics).
v01-07 changes text only and ships both logs as `expected_output_matlab_maple.txt` and
`expected_output_matlab_sympy.txt`. v01-08 (rc10, after the reviews of rc9) adds C6.4, C13.2, C14.1–C14.3 and
C15.1–C15.3 and 29 cases of C6.1, for the behaviour that rc10 adds or fixes; corrects the "why" of C3.3 and the
range in C11.2; names the five aligned terms of bl_numpy; and adds the scripts behind the README tables to `gen/`.
Its Octave run on rc10 (`expected_output_octave.txt`, no Maple functions): **61 of 61 PASS** in 361 s (C6.4 needs
MATLAB strings), every item of v01-07 with exactly the value of the v01-05 Octave run on rc6, apart from the C6.1
case count and the C12 timing. v01-08 on rc10 in MATLAB R2026b (the author, 29 Nov 2026, Windows; the logs
`expected_output_matlab_sympy.txt` and `expected_output_matlab_maple.txt`): **62 of 62 PASS** with the sympy set in
a fresh copy without the Maple functions (5 s) and with the Maple set after the Maple worksheets ran (4 s); the C3
table identical to the Octave run to every printed digit; every item of v01-07 with the value of the v01-06 MATLAB
run on rc8 (sympy set: the rc6 values; Maple set: C3.1 3.025e-10 km, C3.2 2.922e-7 m, C11.2 5.199e-15), except
C11.1 of the Maple set, 1.305e-15 against 7.572e-16 on rc8 (the Maple functions came from a new Maple session,
package CHANGELOG rc9; tolerance 1e-10); the new items C6.1 0 of 63 cases (fresh copy) and 0 of 62 (Maple copy), C6.4 0 (MATLAB strings),
C13.2 0 of 6, C14.1 0 rows not solved, C14.2 24.7 (sympy) and 21.6 (Maple) against 1e3, C14.3 0, C15.1 1.0e-19,
C15.3 4.4e-3. The osculating-to-mean status split of grid G2 depends on the platform and the function set: status
0/1/2 = 1531/65/0 (MATLAB, sympy), 1534/62/0 (MATLAB, Maple), 1544/52/0 (Octave, sympy). Status 1 means the
iteration stopped at round-off level (converged as far as double precision allows); no row has status 2. C12
16.8 and 14.8 us per state (mean2osc), 117 and 114 us (osc2mean).

## Overall success condition

**Check 1B passes if and only if all items print PASS** (62 in MATLAB, 61 in GNU Octave, which skips C6.4) and the
run ends with `CHECK 1B PASSED`.
C12 (timing) prints information only and has no condition. A single FAIL means that check 1B failed. The item
then has to be explained before anything else is done, and the explanation is written down. Loosening a tolerance
until the item passes is not an explanation.

The tolerances below were fixed from error estimates **before** the first run. They are not tuned to the results.
Seven items were badly designed in the first Octave pre-run; they were redesigned and are listed openly at the end
(section "Changes made during the pre-run"), together with the package findings that the pre-run produced.

## What the references are

- **bl_numpy.py**: an independent Brouwer–Lyddane code, transcribed from Orekit's BLModel (a different code
  lineage, other variables and other formulas). It shares no code with the package, but **five of its
  coefficients were changed to agree with the package's derivation**, so for these five terms C1 and C7 are not
  independent evidence: the short-period δ2e terms 3(1 − θ²)(w20 + e)cos(2g + 2f) and
  −η²(1 − θ²)(3cos(2g + f) + cos(2g + 3f)), the short-period e δ2l term 2(3θ² − 1)(w22 + 1) sin f, and the
  long-period inclination terms vli1 = −e² cos I q1 / sin I (J2², J4) and vli3 = +3e² cos I p4 (J5). The first three
  agree with Brouwer (1959) and with Orekit up to 12.1; the last two follow from the conservation of H = G cos I
  under the h-free long-period transformation. Every other term is Orekit's (`gen/bl_numpy.py`, header).
- **blpy.py**: the line-by-line Python mirror of the package. It uses the same sympy-generated functions, so it
  checks the MATLAB transcription and the MATLAB arithmetic, not the theory.
- **truth.py**: numerical integration of the J2–J5 zonal problem in Cartesian coordinates (scipy DOP853,
  rtol 1e-13, atol 1e-12 km), with the package's EGM2008 constants. C3.4 re-integrates the same problem in MATLAB
  with ode113 as a second, independent truth.

All vectors are made by `gen/make_vectors_1b.py` (fixed random seeds; about 2 minutes) and are in `vectors/`.

## Measures used

- **rel. state**: the largest over all rows of |x1 − x2| / |x2|, with x = [r, v·|r|/|v|] (Cartesian, so e = 0 and
  i = 0 or 180 deg give no undefined angles).
- **difference quotient**: |r(x0 + h) − r(x0)| / (a·h) at h = 1e-9 and h = 1e-11. This is a slope, of order 1. A
  jump J in the function would give J/(a·h), so 100 times more at the smaller step.

## Items

| ID | What is checked | Reference or method | Success condition | Why this tolerance |
|---|---|---|---|---|
| C1.1 | bl_mean2osc, Brouwer divisor, classical branch, 1470 random mean states (a 6700–50 000 km, e 0–0.9 incl. 20 with e = 0 and 30 % below 0.01, i 0–170 deg incl. 20 with i = 0; outside the band \|1−5cos²i\| < 0.05; perigee > 6500 km) | bl_numpy (independent) | rel. state ≤ 1e-12 | Same theory, different formulas: rounding (1e-16) amplified by 1/(1−5cos²i)² ≤ 400 and the Lyddane assembly gives at most about 1e-13 |
| C1.2 | the same, position only | bl_numpy | ≤ 1e-8 km | 1e-13 relative of \|r\| up to 95 000 km |
| C2.1 | bl_mean2osc, Phipps T2 + mirror, 0.05 deg steps over 55–75 and 105–125 deg, for (8000 km, 0.1) and (26 600 km, 0.74) | blpy | rel. state ≤ 1e-12 | as C1.1 |
| C2.2 | the same: no NaN or Inf anywhere, including exactly through 63.43 and 116.57 deg | — | 0 non-finite rows | Phipps T2 is regular at the critical inclination |
| C2.3 | no jump along the four sweeps | local jump detector: \|2nd difference of r\| at a point over the median of its neighbours (k−6..k+6 without k−1..k+1) | ≤ 1.5 | Smooth function: 1.07–1.17. Injected jumps of 1e-5 \|r\| give 2–7, 1e-4 \|r\| give 14–73 |
| C3.1 | the full chain bl_rv2coe → bl_osc2mean → bl_propagate, 10 orbits (LEO, SSO, LEOe, EQ, GNSS, GEO, GTO, MOL, TUN, HEO), 3 field models (J2–J5, J2 only, J2/2 only), 400 epochs over 1 day | blpy positions | ≤ 1e-6 km | Mean elements agree to 1e-13; the along-track drift over 1 day multiplies this by about 100 |
| C3.2 | maximum position error against the truth, MATLAB value minus the Python value | truth.py | ≤ 1e-3 m | follows from C3.1 |
| C3.3 | order test: error(J2) / error(J2/2) for each of the 10 orbits (J2-only field) | truth.py | max \|ratio − 4\| ≤ 0.1 | A missing or wrong short-period term or first-order rate leaves an error proportional to J2 and gives a ratio near 2. Over one day it cannot see the long-period terms or the second-order rates: their errors also scale like J2² over a fixed window (ġ is itself O(J2)). Those are tested by check 2 (P1.3, P2.6) and by `gen/long_window.py` |
| C3.4 | the truth itself: MATLAB ode113 (RelTol 1e-13, AbsTol 1e-12) against Python DOP853, 30 runs | two integrators | ≤ 1e-5 km | Far below the smallest BL error used (GEO, J2/2: 0.17 m). Pre-run with Octave's ode45: 5e-7 km |
| C4.1, C4.5 | bl_osc2mean, 463 random osculating states (Phipps + mirror, i 0–180 deg incl. 10 at 0 and 10 at 180 deg) and 397 states (Brouwer + classical, outside \|1−5cos²i\| < 0.25 and below 170 deg) | blpy | rel. state ≤ 1e-11 | The iteration stops at a residual of 1e-13; different rounding can stop it one iteration apart |
| C4.2, C4.6 | round trip osc → mean → osc | — | rel. state ≤ 1e-12 | residual 1e-13 times the conditioning of the map (≤ 10) |
| C4.3, C4.7 | number of iterations | — | max ≤ 15 | contraction factor O(J2): about 3 digits per iteration from 1e-3 to 1e-13, so 4–6, more at high e |
| C4.4, C4.8 | rows not solved (status 2) | — | 0 | every state is a valid elliptic orbit outside the forbidden band |
| C5.1 | continuity at e = 0 exactly (3 orbits) | difference quotient | ≤ 5 | slope of order 1; a jump would show as 100 times more at h = 1e-11 |
| C5.2 | continuity at i = 0 exactly | difference quotient | ≤ 5 | as C5.1 |
| C5.3 | continuity at e = i = 0 together | difference quotient | ≤ 5 | as C5.1 |
| C5.4 | M → M + 2πk, k = −5, −1, 1, 5: same position | — | ≤ 1e-8 km | rounding of M + 2πk (≤ 1e-14 rad) times \|r\| |
| C5.5 | the output M keeps the revolution count of the input | — | \|ΔM − 2πk\| ≤ 1e-12 rad | rounding |
| C5.6 | raan → raan + d equals a rotation by d about z (zonal field) | — | ≤ 1e-8 km | rounding |
| C5.7 | mirror and classical branches agree through first order, 48 states, i = 95–170 deg | ratio of their difference with J2 and with J2/2 (J3 = J4 = J5 = 0) | \|ratio − 4\| ≤ 0.05 | The zonal problem is symmetric, Lyddane's assembly is not, so the two branches may differ only at O(J2²). Python: 3.998–4.001 |
| C5.8 | i = 180 deg exactly with mirror: finite | — | 0 non-finite | the mirror branch is regular at 180 deg |
| C5.9 | continuity at i = 180 deg (mirror) | difference quotient (downwards) | ≤ 5 | as C5.1 |
| C5.10 | Phipps: continuity at the exact critical inclinations 63.4349 and 116.5651 deg, both sides | difference quotient | ≤ 5 | as C5.1 |
| C5.11 | Phipps identical to Brouwer where T2 = 1/x in double precision (i = 0, 10, 30, 50, 55, 75, 90, 105, 125, 150, 170 deg) | — | max \|Δ element\| = 0 | the package switches to the Brouwer functions there, by design |
| C5.12 | weak field, J3 = J4 = J5 = 0, J2 = 1e-8 and 2e-8: osc − mean is linear in J2 | ratio of the two differences | \|ratio − 2\| ≤ 1e-4 | first-order theory; second order and rounding give about 1e-6 |
| C6.1 | invalid inputs raise the documented error identifier: 25 cases (size, NaN/Inf, a ≤ 0, e outside [0,1), i outside [0,π], inside the band, not elliptic, no convergence, hyperbolic state, every bl_options error, bl_kepler errors), plus 8 for package v01-02 (J2 = 0, re = NaN, crit_tol = 1.5 in bl_options; J2 = 0, mu = −1, maxit = 2.5 and a missing field in an edited structure, through bl_mean2osc, bl_osc2mean and bl_secular_rates), plus 29 for rc10 (complex, text, cell and 3-D input; i = 179.5° and π with the classical branch in mean2osc and osc2mean; an osculating result that is not an ellipse; the critical band at osc2mean's converged mean; bl_secular_rates e, a, i, size; propagate t = NaN and complex; degenerate r and v; rv2coe column vectors and NaN; coe2rv e ≥ 1; mu ≤ 0 twice; Kepler NaN and complex; a misspelt field; tol = 1e-3; option names that are not text; tide 'mean'; tide with J2), plus 1 when the Maple set is missing (bl_functions:missing): 62 or 63 cases | — | 0 mismatches | exact |
| C6.4 | MATLAB strings as option names, values and fields of an edited structure: the same structure and the same results as char (MATLAB only; skipped in GNU Octave) | — | identical | exact |
| C6.2 | onfail = 'flag': the bad row is NaN, status 2, with a message | — | yes | exact |
| C6.3 | onfail = 'flag': the other rows are identical to a call without the bad row | — | identical | exact |
| C7.1 | bl_secular_rates, 400 random states incl. e = 0 and i = 0 | bl_numpy (independent) | max \|Δrate\| / n0 ≤ 1e-14 | rounding of n0(1 + dsl) is about 2e-16 n0 |
| C7.2 | dω/dt and dΩ/dt, relative to the larger of the two in each row | bl_numpy | ≤ 1e-12 | both rates are pure J2/J4 terms; rounding near ω-rate = 0 (critical) or Ω-rate = 0 (90 deg) |
| C7.3 | rates, mirror against classical for i > 90 deg | — | ≤ 1e-15 n0 | exact symmetry, rounding only |
| C7.4 | N-by-6 input gives the same rates as N-by-3 | — | identical | exact |
| C8.1 | bl_kepler on 56 154 pairs: e = 0, 1e-12, 1e-6 … 0.999999; M on 4001 points in [−π, π] plus ±1e-300, ±1e-10, ±2π, ±1e3, ±1e6 | residual | \|E − e sin E − M\| / max(1, \|M\|) ≤ 8 eps | the stopping test is 4 eps (1 + \|M_r\|) |
| C8.2 | E(0) = 0 exactly for every e | — | 0 | the starter is written without cancellation |
| C8.3 | E(−M) = −E(M) for \|M\| < π | — | ≤ 4 eps | the algorithm is odd in M |
| C8.4 | E increasing in M on [−π, π] for every e | — | 0 violations | Kepler's equation is monotone |
| C8.5 | E(M + 14π) − E(M) = 14π | — | ≤ 64 eps | rounding of numbers of size 45 |
| C9.1, C9.2 | batch calls give the same as row-by-row calls (mean2osc 200 rows, osc2mean 50 rows) | — | identical | exact |
| C9.3 | bl_coe2rv, 300 states, e 0–0.99, i 0–π (incl. exactly 0 and π), \|M\| < 20 | blpy.coe2rv | rel. state ≤ 1e-13 | rounding, Kepler conditioning at e = 0.99 |
| C9.4 | bl_rv2coe then bl_coe2rv returns the state (non-degenerate rows) | — | rel. state ≤ 1e-12 | conditioning at small e and i |
| C9.5 | the same for e = 0 or i = 0, π (angles undefined; the state must still come back) | — | rel. state ≤ 1e-12 | as C9.4 |
| C9.6 | bl_propagate sizes (11×6, 11×3, 11×3) for t as a row and as a column, same values | — | yes | exact |
| C10.1 | bl_propagate at t = 0 equals bl_mean2osc(mean0) | — | identical | exact |
| C10.2 | bl_propagate equals bl_mean2osc(mean0 + rates·t), 101 epochs over 10 days | — | identical | exact |
| C10.3 | r, v from bl_propagate equal bl_coe2rv(osc) | — | identical | exact |
| C10.4 | bl_propagate after 1000 days: finite | — | yes | — |
| C11.1 | source switch, phipps/mirror. Without Maple functions: 'auto' identical to 'sympy'. With all 19 (after check 1C): Maple against sympy, 1604 states of the inclination sweep through the critical band (this is where a Maple set without the Phipps form would fail). With a partial set: FAIL | — | identical / rel. state ≤ 1e-10 | two generators give different but equivalent forms of the same closed forms; expanded forms can lose 3–4 digits to cancellation (same tolerance as run_tests T6) |
| C11.2 | source switch, brouwer/classical (default options). Without Maple functions: 'auto' identical to 'sympy'. With all 19: Maple against sympy, the 1470 states of C1. With a partial set: 'auto' falls back to sympy | — | identical / rel. state ≤ 1e-10 | as C11.1; covers the T-form long-period functions, which 'brouwer' uses at every inclination, also inside 55.4°–124.6° where 'phipps' switches to the direct forms |
| C12 | timing per state of bl_mean2osc and bl_osc2mean | — | information only | — |
| C13.1 | each warning fires when it must and only then: 13 cases for nearCritical, nearRetrograde, perigee, rowsFailed, through bl_mean2osc, bl_osc2mean and bl_propagate | lastwarn, warning text captured | 0 mismatches | exact |
| C13.2 | each warning is issued once per call, not once per row, and its text gives the count: 6 calls of 50 rows (perigee through mean2osc, osc2mean and propagate; nearCritical; nearRetrograde; rowsFailed) | warning count and text | 0 mismatches ("50 of 50 rows") | exact |
| C14.1 | bl_osc2mean with `'phipps'`/`'mirror'` on two hard grids. G1: perigee 6678 km, e = 0 … 0.999 (15 values), i = 0 … 180° (16 values, through the critical band and to 180°), 8 angle sets: 1920 states. G2: e = 0.95 … 0.997 (7 values), perigee 6700, 7000 and 8000 km, M = 0, 1e-3, −1e-2, 0.05 (at and near perigee), i = 0 … 180° in 10° steps: 1596 states | — | rows not solved (status 2) = 0 | every state is a valid elliptic orbit and the option set is the robust one; rc9 stopped converging iterations here (12 m round trip) |
| C14.2 | the same: round trip osc → mean → osc | — | max \|Δr\| / (a eps/(1 − e)) ≤ 1e3 | a eps/(1 − e) is the round-off scale of the position near perigee; status 1 rows must also be at this level |
| C14.3 | G1 with the default options (`'brouwer'`, `'classical'`, onfail flag) | — | rows not solved outside the documented region (osculating i above 175°) = 0 | the classical branch is documented to fail near 180°; nowhere else may it fail (G1 does not enter the critical band) |
| C15.1 | `bl_options('tide', 'zero')`: J2 changes by exactly √5 · 4.1736e-9 (IERS Conventions 2010, Sec. 6.2.2) | — | ≤ 1e-18 | rounding of J2 (1e-3 × eps = 2e-19) |
| C15.2 | every other field identical to the default | — | identical | exact |
| C15.3 | the one-day position difference zero-tide minus tide-free at equal mean elements, 6 orbits, against the values in the README and bl_options (LEO 3.964, SSO 6.878, LEOe 6.012, GNSS 0.051, GTO 2.979, GEO 0.171 m) | — | max relative deviation ≤ 0.01 | the documented values have three decimals: 0.0005 m is 1 % of the GNSS value |

## Expected values

MATLAB R2026b (package v01-01, check v01-00): 53 of 53 PASS. The Octave 8.4 pre-run of v01-03 on package rc4 gave
54 of 54; the Octave 8.4 run of this version (v01-04) on package rc5 (`expected_output_octave.txt`, no Maple
functions present) gives 54 of 54 with every printed value identical to the rc4 run (only the C12 timing line
differs). The run of v01-05 on rc6 printed the same values again. The MATLAB logs of v01-08 on rc10 are
`expected_output_matlab_{maple,sympy}.txt` (values in the version history at the top of this file). The Octave run of v01-08 on rc10
(`expected_output_octave.txt`, 61 of 61) prints every value of v01-07 unchanged, and for the new items: C6.1 0
mismatches of 63 cases; C13.2 0 of 6; C14: G1 status 0/1/2 = 1920/0/0 (at most 12 iterations), G2 1544/52/0 (at
most 140 iterations), round trip at most 31.5 (tolerance 1e3), and with the default options 138 rows of G1 not
solved, all with osculating i above 175°; C15.1 1.0e-19, C15.3 4.4e-3 (the GNSS value, 0.051 m, is documented with
three decimals). The C3 table is the one below, identical to every printed digit with the rc3 run in MATLAB. The numbers agree with MATLAB's to a few units in the
last digits shown. The C3 table must match to the millimetre:

| orbit | option | J2–J5 [m] | J2 [m] | J2/2 [m] | ratio |
|---|---|---:|---:|---:|---:|
| LEO | brouwer | 1598.676 | 921.423 | 229.994 | 4.006 |
| SSO | brouwer | 3240.383 | 3551.125 | 890.215 | 3.989 |
| LEOe | brouwer | 1866.936 | 407.578 | 101.708 | 4.007 |
| EQ | brouwer | 1883.190 | 1834.864 | 457.269 | 4.013 |
| GNSS | brouwer | 14.741 | 2.987 | 0.747 | 4.000 |
| GEO | brouwer | 1.210 | 0.666 | 0.167 | 4.000 |
| GTO | brouwer | 19412.454 | 16632.940 | 4181.377 | 3.978 |
| MOL | phipps | 15890.655 | 29011.292 | 7355.242 | 3.944 |
| TUN | phipps | 8.475 | 4.643 | 1.161 | 4.000 |
| HEO | brouwer | 167.073 | 1197.427 | 299.354 | 4.000 |

These are the accuracy of first-order Brouwer–Lyddane theory over one day from an osculating start. They are not
small at low altitude and high eccentricity (1.6–3.2 km in LEO, 16–19 km for GTO and Molniya). That is the theory,
not the code: the missing second-order terms give an O(J2²) error in the mean semi-major axis, hence an
along-track drift.

## What check 1B does not cover

- The Maple-generated functions (check 1C, then `bl_check1b('maple')`).
- Accuracy beyond one day (shown, not tested, by `gen/accuracy_longer.py`; the long-period terms and second-order
  rates over long windows by `gen/long_window.py`, whose conditions T1–T3 are checked when it is run), other forces
  than zonal J2–J5, and accuracy inside the Brouwer band, where the theory itself fails.
- Speed (C12 is information only). GNU Octave is supported but slower: check 1B takes about six minutes there, against a few seconds in MATLAB.

## Changes made during the pre-run

These are honest corrections of the check, made before anyone outside saw it.

**Badly designed items (the package was right):**

1. C1.2: a 1e-9 km bound is 1e-14 relative for \|r\| up to 95 000 km, stricter than C1.1. Now 1e-8 km.
2. C2.3: "max/median of the 2nd difference ≤ 10" flagged the smooth but steep change of Phipps' T2 near the
   critical inclination (78.9). Replaced by the local jump detector, validated by injected jumps.
3. C5.1–C5.3, C5.9, C5.10: absolute bounds on \|Δr\| forgot that moving i by h moves r by about a·h (4e-5 km at
   GEO for h = 1e-9). Replaced by difference quotients at two step sizes.
4. C5.7: "mirror = classical to 1 m" was wrong. The two branches differ at O(J2²), up to 0.68 km at i = 170 deg
   for e = 0.7 with J2–J5. Replaced by the first-order agreement test (ratio 4).
5. C5.12: "J2 = J3 = J4 = J5 = 0 gives osculating = mean" is outside the theory (the long-period terms contain
   J3/J2, J4/J2, J5/J2), and the package returned NaN (finding F1). Replaced by the weak-field linearity test.
6. C6.2: the test orbit had i = 1.1 rad = 63.03 deg, inside the forbidden band. Now 1.2 rad.
7. C7.2: dM/dt carries a rounding of eps·n0, which was divided by the much smaller perturbation rates. Now dω/dt
   and dΩ/dt only (dM/dt is covered by C7.1).

**Package findings, and what package v01-02 does about them:**

- **F1.** J2 = 0 returned NaN silently (0/0 in the J3/J2 … terms). Fixed: J2 = 0, non-finite J2–J5,
  non-positive mu, re and other bad numeric options are rejected with `bl_options:value` (C6.1).
- **F2.** run_tests printed about 230 warnings (T2 calls bl_mean2osc row by row on near-critical and near-180 deg
  states). Fixed: the expected warnings are switched off inside T2.
- **F3.** The README gave the T2 tolerance as 1e-12; the code uses 1e-10. Fixed.
- **F4.** bl_osc2mean saved the whole warning state and restored it at the end. In GNU Octave, a warning that the
  user had switched off and on again was then left off. MATLAB was not affected (C13.1 passed in R2026b). Fixed:
  each identifier's own state is saved and restored. Octave now passes C13.1 too.
- **F5.** v01-00 of this document said that 'mirror' was 4.6 times more accurate than 'classical' at 170 deg
  (139 m against 642 m). That came from **one angle set** and was misleading. Over the worst of two angle sets (rc9)
  and of eight (rc10), the one-day accuracy from an osculating start is the same for both branches up to 175 deg
  (a = 26 600 km, e = 0.7, eight sets: 10.65 km for both at 170 deg, 10.78 against 10.77 km at 175 deg); above 175 deg
  the classical branch degrades (33.4 against 10.8 km at 178 deg), and from rc10 it stops with an error above 179 deg
  mean inclination. The package warns above 175 deg. Decision: keep 'classical' as the default (the published
  theory, comparable with other codes), and say so; the README gives these numbers (`gen/near_singular.py`).
- **N1 (comment).** "Tc == T0 exactly for \|x\| > 0.61" now reads 0.612.
- **Information.** In C4 one row (e = 0.85, i = 156.6 deg, classical) stopped at the round-off level (status 1,
  residual 1.07e-13 against the tolerance 1e-13) after 11 iterations in Octave, where Python reached 1e-13 at 7
  and MATLAB at 7 or 8. The mean states agree to 7e-14. Whether a row ends with status 0 or 1 at the tolerance
  floor depends on the last-bit rounding of the platform, as documented in bl_osc2mean.
