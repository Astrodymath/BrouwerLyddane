# check2: the BrouwerLyddane package checked by its own defining properties

Version v01-06 (29 Nov 2026), for package version 1.3 (v01-03). The package is not modified.

Check 1 (run_tests, check 1B and the Maple regeneration) compares the package with other codes and with a
numerical truth. Check 2 is a different method. It uses no reference code and no reference numbers, only
properties that Brouwer–Lyddane has by construction when its first-order terms are right:

- conserved energy and polar angular momentum along its trajectories;
- constant mean elements along the exact motion;
- a canonical mean → osculating map.

Each property is tested with an order test: the field is scaled by s = 1, 1/2, 1/4, and the error must have no
first-order part. The mutation test (`run_mutants.m`) runs the check on nine deliberately broken copies of the
package, each with one first-order defect; each must fail. This shows what the check can see; it does not prove
that it sees every possible defect. Details, the success condition of every item, the expected values and the
limits are in `SUCCESS_CONDITIONS.md`.

What changed in v01-06: item P3.1 (canonicity of the mean → osculating map) takes the Jacobian in Poincaré
variables, which are regular at e = 0 and i = 0, by fourth-order central differences, and runs on ten states
instead of five, five of them near-circular or near-equatorial (LEO, SSO, GNSS, EQe, EQ). The old item used
Delaunay variables and second-order differences; its finite-difference error grows like e⁻⁵, so it could not be
used below e ≈ 0.03, and all its states had e ≥ 0.05. Its released results were right, but canonicity was not
tested where Brouwer–Lyddane is used most. Details: `SUCCESS_CONDITIONS.md`, "The variables of P3.1" and
"Changes", 6. No other item changed.

What changed in v01-05 (after the reviews of rc9): item P2.6 runs on three orbits instead of one (the old orbit, at
40°, is nearly blind to the J5 long-period terms, and no item used the Phipps forms where the order test applies);
five new mutants M5–M9 and the script `run_mutants.m`, which builds and runs all nine; every item over several
orbits now fails if any orbit gives NaN (v01-04 claimed this, but `max` skipped NaN); the truth of P2 no longer
stops the check when `bl_osc2mean` fails at one epoch (the item fails instead); the force model of the truth is
written without function handles (identical numbers, 2.4 times faster in Octave). Items and tolerances are
otherwise those of v01-00.

## Run it

1. The folder `check2` must sit next to the package folder `BrouwerLyddane` (as in the release).
2. In MATLAB, from this folder:
   ```
   bl_check2('sympy')
   bl_check2('maple')      % only after the Maple worksheets wrote private/mp_*.m
   run_mutants             % the mutation test (nine copies in tempdir; the package is not touched)
   ```
3. Each run of `bl_check2` prints five tables (P1, P1.3, P2, P2.6, P3) and one line per item (10 items). It ends
   with `CHECK 2 PASSED` or `CHECK 2 FAILED: <items>`, and writes `check2_log_<source>_<date>.txt` into this
   folder. No warnings should appear.
4. `run_mutants` prints one line per mutant, `FAILED (expected)` for each, and the summary
   `every mutant FAILED check 2, as expected`; it returns 1. Logs: `mutation/runs_<date>/`.

Run time: in MATLAB R2026b (Windows, the author's laptop) one run of `bl_check2` v01-05 took 15 s ('sympy') and
14 s ('maple'), and `run_mutants` took about 2.5 minutes (15–16 s per mutant). GNU Octave 8.4 with the shim
`../BrouwerLyddane/tests/octave/ode113.m` is a few hundred times slower: v01-05 took 8283 s there.

## Files

| File | What it is |
|---|---|
| `bl_check2.m` | the check (MATLAB R2019a or later, no toolbox) |
| `run_mutants.m` | the mutation test: nine broken copies M1–M9, check 2 on each, logs and summary in `mutation/runs_<date>/` |
| `SUCCESS_CONDITIONS.md` | the order test, every item with its condition, the rows shown for information, expected values, the mutation test, what the check does not cover, and the record of changes |
| `expected_output_octave.txt` | the full output of v01-05 in GNU Octave 8.4 on rc10 (sympy functions) |
| `expected_output_matlab_maple.txt`, `expected_output_matlab_sympy.txt` | the MATLAB R2026b logs of v01-05 on rc10 (Windows, the author, 29 Nov 2026; 10 of 10 each) |
| `mutation/` | the patches and Octave outputs of M1–M4 (v01-01) and M5 (v01-05), the summary of the author's MATLAB run of `run_mutants` on rc10 (`run_mutants_output_matlab.txt`); `mutation/README.md` |
| `gen/p26_design.py`, `gen/p26_design.out` | the design study of P2.6 in Python: which orbits see which mutant, with the clean values, and its output |
