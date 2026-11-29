# check1b: comprehensive check of the BrouwerLyddane MATLAB package

Version v01-08 (26 Nov 2026; text updated on 29 Nov 2026 with the author's MATLAB results, the script is unchanged), for package version 1.2 (v01-02). The package is not modified.

v01-08 (after the reviews of rc9) adds eight items and 29 cases of C6.1, all for behaviour that rc10 adds or fixes:
C6.1 now also covers every new input check (complex, text and 3-D input, i above 179° with the classical branch, an
osculating result that is not an ellipse, the band at osc2mean's converged mean, bl_secular_rates, propagate times,
degenerate r and v, mu, Kepler input, a misspelt field, tol, option names, the tide option); C6.4 MATLAB strings as
options (MATLAB only); C13.2 each warning once per call with the row count; C14 bl_osc2mean on 3516 hard states (e
up to 0.999, and up to 0.997 at perigee, i from 0 to 180°); C15 the tide option. It also corrects the "why" of C3.3
(the halving ratio cannot see long-period or second-order-rate errors) and of C11.2, names the five terms of the
reference code bl_numpy that were aligned with the package, and adds the scripts behind the README tables to
`gen/`. Every item of v01-07 is unchanged and gives the same value in the Octave run (`SUCCESS_CONDITIONS.md`).

## Run it

1. This folder must sit next to the package folder `BrouwerLyddane` (same parent folder, as in the release).
2. In MATLAB, from this folder:
   ```
   bl_check1b('sympy')
   bl_check1b('maple')     % only after the Maple worksheets wrote all 19 private/mp_*.m
   ```
   `bl_check1b('maple')` stops at once if the Maple set is not complete.
3. It takes a few seconds in MATLAB (5 s on the author's laptop for v01-08 on rc10) and about six minutes in GNU
   Octave. It prints one line per item and ends with
   `CHECK 1B PASSED` or `CHECK 1B FAILED: <items>` (62 items in MATLAB; Octave skips C6.4 and runs 61). No
   warnings should appear: the package's expected warnings are switched off while the check runs and restored at
   the end.
4. The check writes two files into this folder: `check1b_log_<source>_<date>.txt` (everything printed) and
   `check1b_results_<source>_<date>.csv` (one row per item), `<source>` = sympy or maple.

In a folder without the Maple-generated functions, C6.1 has one case more (63 instead of 62: the error for a
missing Maple set) and C11.1, C11.2 read "no Maple functions present: source auto identical to sympy" instead of
comparing the two sets.

## Files

| File | What it is |
|---|---|
| `bl_check1b.m` | the check (MATLAB R2019a or later, no toolbox) |
| `SUCCESS_CONDITIONS.md` | every item: what is checked, against what, the success condition and why. Also the expected numbers, what the check does not cover, and the changes and findings of the pre-runs |
| `expected_output_octave.txt` | the full output of v01-08 in GNU Octave 8.4 on rc10, no Maple functions present (61 of 61) |
| `expected_output_matlab_sympy.txt`, `expected_output_matlab_maple.txt` | the MATLAB R2026b logs of v01-08 on rc10 (Windows, the author, 29 Nov 2026; 62 of 62 each). The sympy log is from a fresh copy without the Maple functions (C6.1 63 cases, C11 "no Maple functions present"); the Maple log is from the copy after the Maple worksheets ran. The Maple run's values of C3.1, C3.2, C11 and C14.2 depend on the Maple session that wrote `mp_*.m` (package CHANGELOG rc9) |
| `vectors/*.csv` | reference values (CSV, one header line), made by `gen/make_vectors_1b.py` |
| `gen/make_vectors_1b.py` (+ `.out`) | makes the vectors (`python make_vectors_1b.py`, about 10 s; numpy and scipy) |
| `gen/blpy.py`, `gen/bl_gen_sympy.py` | the Python mirror of the package and its generated functions (copies from the package's `sympy/pymirror`) |
| `gen/bl_numpy.py` | the independent Brouwer–Lyddane code, a transcription of Orekit's BLModel (Apache-2.0: `gen/LICENSE-APACHE-2.0.txt`, `gen/NOTICE_bl_numpy.md`) |
| `gen/truth.py` | the numerical truth: J2–J5 in Cartesian coordinates, DOP853, J_n = −√(2n+1) C̄n0 as in the package |
| `gen/near_singular.py` (+ `.out`) | one-day accuracy near the critical inclination and near 180°, both options, 8 angle sets (README tables) |
| `gen/phipps_option.py` (+ `.out`) | the Phipps option against Brouwer's divisor and against Orekit's Phipps variant (README) |
| `gen/mirror_vs_classical.py` (+ `.out`) | the two retrograde branches at equal mean elements, 200 angle sets, and the halving ratio of their difference (README) |
| `gen/accuracy_longer.py` (+ `.out`) | accuracy over 1, 2, 3 and 5 days with radial / along-track / cross-track components (README) |
| `gen/kepler_starter.py` (+ `.out`) | the error of the Kepler starter and the number of Halley steps (bl_kepler help, README) |
| `gen/long_window.py` (+ `.out`, `_raw.json`) | the long-window test of the long-period terms and the second-order rates, with its conditions T1–T3 (rc10 run: all three PASS, 17 minutes with 3 processes on Linux, Python 3.13.18, numpy 2.5.3, scipy 1.18.1) |
| `gen/long_window_windows.out` | the same test run by the author on Windows (rc10, 29 Nov 2026, 9.4 minutes with 3 processes, Python 3.15.2, numpy 2.5.4, scipy 1.18.1): T1 3.945 to 4.259, T2 4.31e-3, T3 1.10e-3, all PASS, the same as on Linux; five numbers in the table differ from the Linux run in their last digit |
