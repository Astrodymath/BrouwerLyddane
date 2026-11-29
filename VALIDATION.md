# How to verify this release yourself

Every step below can be run on your own computer. Each one states what it needs, how long it takes, and its
**success condition**; a step whose condition is not met has failed, and the reason must be found before the
release is trusted. Expected outputs of the author's runs are shipped next to each script, so a run can be compared
line by line (dates, paths and timing lines differ; numbers may differ in their last digits between platforms).

Paths below are relative to the folder that holds `BrouwerLyddane/`, `check1b/` and `check2/`. Start from a freshly
unzipped copy: Maple, Python and the checks write files into the folders.

| Step | What it verifies | Needs | Time in the author's run |
|---|---|---|---|
| 1 | the MATLAB code against the Python mirror, 30-digit references and a numerical truth (T1–T10) | MATLAB | under a minute |
| 2 | check 1B: an independent Brouwer–Lyddane code, a numerical truth, invariances, errors and warnings | MATLAB | 5 s |
| 3 | check 2: the defining properties of the theory, without reference code | MATLAB | 15 s |
| 4 | check 2 fails on nine broken copies of the package (mutation test) | MATLAB | about 2.5 minutes |
| 5 | the sympy derivation regenerates every generated file byte for byte; controls of that comparison | Python | about 28 minutes |
| 6 | the Maple derivation: the same functions, independently, and every 30-digit reference recomputed | Maple | about 10 s |
| 7 | steps 1–3 again with the Maple-generated functions | MATLAB, after step 6 | under a minute |
| 8 | optional physics and design scripts behind the README tables | Python | 10 s to 30 minutes each |

The times are those of the author's validation of rc10 on a Windows 11 laptop (Intel i9-10885H; MATLAB R2026b,
Maple 2026.2, Python 3.15.2). Tested with MATLAB R2026b (Windows), Maple 2026.2 (Windows), Python 3.13 (Linux) and
3.15 (Windows) with sympy 1.14.0, mpmath 1.3.0, numpy 2.5 and, for check 1B's scripts, scipy, and with GNU Octave
8.4 (Linux), which is supported: it runs steps 1–4 with the shims of `BrouwerLyddane/tests/octave/` (put that folder
on the path with its full name first, `addpath('/path/to/BrouwerLyddane/tests/octave')`), 20 to 70 times slower
than MATLAB for the tests and check 1B, and about 550 times for check 2 (2.3 hours against 15 s).

## Step 1. MATLAB tests

    cd BrouwerLyddane/tests
    run_tests

**Success:** every line ends in PASS, the last line is `ALL TESTS PASSED`. Without the Maple-generated functions
(a fresh folder), T6 prints "T6 skipped" and T8 tests the sympy set only. The line under T10.6 counts the rows that
converged (status 0) and those that stopped at the round-off level (status 1); that split may differ by a row or two
between platforms (32/4 in MATLAB on Windows, 33/3 in Octave on Linux), and the item below it decides. Details:
`tests/README_tests.md`; expected output: `tests/expected_output_matlab_sympy.txt` (and `expected_output_octave.txt`).

## Step 2. Check 1B

    cd check1b
    bl_check1b('sympy')

**Success:** every item prints PASS and the run ends with `CHECK 1B PASSED` (62 items in MATLAB; GNU Octave skips
C6.4, which needs MATLAB strings, and runs 61). In a folder without the Maple-generated functions, C6.1 counts one
case more (the "Maple set missing" error) and C11.1, C11.2 print "no Maple functions present" instead of a
Maple-versus-sympy difference. As in step 1, the status split printed above C14.1 may differ by a few rows between
platforms and coefficient sets. Details and the reason for every tolerance: `check1b/SUCCESS_CONDITIONS.md`.

## Step 3. Check 2

    cd check2
    bl_check2('sympy')

**Success:** 10 of 10 items PASS and `CHECK 2 PASSED`. Details: `check2/SUCCESS_CONDITIONS.md`.

## Step 4. Mutation test of check 2

    cd check2
    run_mutants

It copies the package nine times into a temporary folder, puts one deliberate first-order defect into each copy
(M1–M9: short-period terms, and the J3, J4, J5 and J2² parts of the long-period terms, among them the Phipps forms
alone), and runs check 2 on each copy. The package itself is never modified.
**Success:** every mutant line reads `FAILED (expected)` and the summary says `every mutant FAILED check 2, as
expected`; `ans = 1`. The items that are expected to catch each mutant are in `check2/SUCCESS_CONDITIONS.md`,
"Mutation tests"; the summary of the author's run is `check2/mutation/run_mutants_output_matlab.txt`.

## Step 5. The sympy derivation from scratch

    cd BrouwerLyddane/sympy
    python run_all.py
    python controls_compare.py
    python sy_0_canonical.py

**Success:** run_all ends with `run_all: every step passed, every shipped file reproduced` (every script `0 FAIL`,
34 SAME lines for the symbolic products and 7 SAME or NEAR lines for the double-precision vectors);
controls_compare ends with `23 of 23 controls give the expected verdict`; sy_0 ends with `sy_0: 7 PASS, 0 FAIL`.
Details: `BrouwerLyddane/sympy/README_sympy.md`.

## Step 6. The Maple derivation

In a new Maple worksheet:

    currentdir("C:/path/to/BrouwerLyddane/maple");
    read "BL_run_all.mpl";

and, in another new worksheet, `restart; currentdir("..."); read "BL_0_canonical.mpl";`.
**Success:** every summary ends with `0 FAIL`, with the counts of `BrouwerLyddane/maple/README_maple.md`
(BL_1 6, BL_2 18, BL_3 7, BL_4 126, BL_5 34 with "all 19 files written", BL_6 8 with its four ERROR lines, which
are errors of Brouwer's printed paper, BL_7 77; BL_0 5). The generated `private/mp_*.m` equal those of any other
Maple session in their mathematics, not necessarily byte for byte (README_maple).

## Step 7. MATLAB again, with the Maple-generated functions

    cd BrouwerLyddane/tests,  run_tests            (now T6 runs: Maple against sympy)
    cd check1b,               bl_check1b('maple')
    cd check2,                bl_check2('maple')

**Success:** as in steps 1–3. The lines that evaluate the Maple set may differ from the shipped Maple logs in their
last digits, because the Maple files differ in their last bits from session to session.

## Step 8. Scripts behind the README tables (optional)

In `check1b/gen/` (each prints its table; compare with the `.out` file of the same name):

| Script | Table | Time |
|---|---|---|
| `make_vectors_1b.py` | regenerates check 1B's vectors; they must be byte-identical to `check1b/vectors/` | about 10 s |
| `near_singular.py` | one-day accuracy near the critical inclination and near 180°, both options | about 10 minutes |
| `phipps_option.py` | the Phipps option against Brouwer's divisor and against Orekit's Phipps variant | about 6 minutes |
| `mirror_vs_classical.py` | the two retrograde branches, 200 angle sets | about 2 minutes |
| `accuracy_longer.py` | accuracy over 1 to 5 days, radial / along-track / cross-track | about 2 minutes |
| `kepler_starter.py` | the error of the Kepler starter and the number of Halley steps | about 30 s |
| `long_window.py` | long-period terms and second-order rates over windows in which the perigee turns by a large angle; conditions T1–T3 in its header must print PASS; outputs `long_window.out` (Linux) and `long_window_windows.out` (the author's Windows run) | about 10 minutes with 3 processes (20 on a slower machine) |

`check2/gen/p26_design.py` is the design study of check 2's item P2.6 (which orbits see which mutant):
`python p26_design.py LEOe40 LEOe55h PH58h` in `check2/gen/` prints the lines of `p26_design.out` for the three
orbits that check 2 uses.

## What is checked by hand

That `BrouwerLyddane/data/EGM2008_ICGEM_head.gfc` is the start of ICGEM's `EGM2008.gfc` (compare the first 60
lines with your own download). Test T9.0 then checks every constant of the package against it to the last bit.
