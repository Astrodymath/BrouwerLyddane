# Mutation tests of check 2

Since v01-05 the mutation test is run by `../run_mutants.m`, which builds all nine mutants M1–M9 in a temporary
folder, runs check 2 on each and writes the logs and a summary into `runs_<date>/` here:

    cd check2
    run_mutants                  % all nine
    run_mutants({'M5', 'M9'})    % only these

The defects, the success condition (every mutant must end with `CHECK 2 FAILED`) and the values each mutant gives
are in `../SUCCESS_CONDITIONS.md`, section "Mutation tests". The package itself is never modified; never put a
mutant copy on the MATLAB path.

The files kept here are the records of the hand-made mutants of v01-01 (rc4 and rc5, GNU Octave 8.4, sympy
functions), of the Octave run of v01-05 on rc10, and the summary of the author's MATLAB run of `run_mutants` on rc10
(`run_mutants_output_matlab.txt`, MATLAB R2026b, Windows, 29 Nov 2026: all nine mutants failed, as expected):

| Mutant | Patch | Defect | Output |
|---|---|---|---|
| M1 | `M1.diff` | short-period δa 1 % too large (`y = 1.01*y;` at the end of `private/sy_sp_da.m`) | `M1_output_octave.txt` (v01-01) |
| M2 | `M2.diff` | the J3 part of the long-period δe with the wrong sign (`J3 = -J3;` at the top of `private/sy_lp_de.m`) | `M2_output_octave.txt` (v01-01) |
| M3 | `M3.diff` | short-period δz (z = l + g + h in Lyddane's variables) 1 % too large (`y = 1.01*y;` at the end of `private/sy_sp_dz.m`) | `M3_output_octave.txt` (v01-01) |
| M4 | `M4.diff` | the J3 part of all long-period terms with the wrong sign (`J3 = -J3;` at the top of the 10 files `private/sy_lp_*.m` and `private/sy_lpp_*.m`) | `M4_output_octave.txt` (v01-01) |
| M5 | made by `run_mutants.m` | as M4, in the 5 files `private/sy_lpp_*.m` only | `M5_output_octave.txt` (v01-05) |

`run_mutants.m` makes M1–M4 with exactly these one-line changes (the `.diff` files show them as patches; the context
lines of M3 and M4 are those of the rc5 forms, which rc6 to rc10 keep). M6–M8 add one line after the header
(`J5 = -J5;`, `J5 = 1.5*J5;`, `J4 = -J4;`); M9 replaces each long-period function y by y(J) − 2·y(J3 = J4 = J5 = 0)
through one recursive call.

The outputs of M1–M4 were made with v01-01 of check 2, whose P2.6 had one orbit; the other nine items are the same
in v01-05. The MATLAB run of `run_mutants` on rc10 gives the same values for these items, and the values of all
nine mutants with three P2.6 orbits (table in `../SUCCESS_CONDITIONS.md`). Its nine full logs are not shipped: they
print the path of the user's temporary folder; the summary has every failing item.
