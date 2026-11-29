# Simulated Windows text mode for run_all (rc6 vs rc7), 26 Nov 2026

`sitecustomize.py`, put on PYTHONPATH, makes every text-mode `open` for writing without a `newline` argument use
CR LF, as CPython does on Windows. run_all passes the environment to its subprocesses, so every script of the
derivation runs with it. Linux, Python 3.13.18, sympy 1.14.0, mpmath 1.3.0, numpy 2.5.3; the three runs in parallel
on 4 cores, about 23 min each.

| Run | Result |
|---|---|
| `run_all_rc6_winsim.txt` (rc6 scripts, simulated) | every script 0 FAIL; 34 DIFF (19 sy_*.m, bl_gen_sympy.py, BL_reference_values.mpl, 13 ref30_*.csv), 7 NEAR (0.0e+00); `run_all: 34 file(s) differ`. With CR removed, all 34 equal the shipped files byte for byte. |
| `run_all_rc7_winsim.txt` (rc7 scripts, simulated) | every script 0 FAIL; 41 SAME; `run_all: every step passed, every shipped file reproduced` |
| `run_all_rc7_linux.txt` (rc7 scripts, normal) | the same: 41 SAME |

Check 1B's `gen/make_vectors_1b.py` under the same simulation: v01-05 (rc6) 8 of 8 vectors DIFF from the shipped
ones, v01-06 (rc7) 8 of 8 byte-identical; its printed output identical to the shipped `make_vectors_1b.out`.

Limit: a simulation of one Windows behaviour (line endings) on Linux, not a Windows run.
