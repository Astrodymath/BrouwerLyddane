# Shims for GNU Octave (tests only)

GNU Octave is supported (tested with 8.4): the package functions run there unchanged and need no shim. Octave 8.4
lacks two MATLAB functions that the tests and checks use:

| File | Replaces | How |
|---|---|---|
| `readmatrix.m` | MATLAB's `readmatrix` (used by `run_tests` to read the CSV vectors) | `dlmread`, skipping a header line if there is one |
| `ode113.m` | MATLAB's `ode113` (used by T7, check 1B C3.4 and check 2) | calls Octave's `ode45` (Dormand–Prince) with the same tolerances |

To use them, add this folder to the Octave path before running the tests or checks:

    addpath('/path/to/BrouwerLyddane/tests/octave')

Never add it to the MATLAB path: there it would hide MATLAB's own `readmatrix` and `ode113`. Because the Octave runs
integrate with `ode45` instead of `ode113`, the numbers of T7, C3.4 and check 2 (P2) differ slightly from the
MATLAB ones; the shipped expected outputs say which interpreter made them.
