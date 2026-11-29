# BrouwerLyddane: Brouwer–Lyddane mean ↔ osculating elements for MATLAB, generated from scratch

Brouwer's (1959) artificial-satellite theory with Lyddane's (1963) non-singular assembly, for the zonal problem
J2…J5, as a MATLAB toolbox (no other toolbox needed). Every coefficient function is generated symbolically from
scratch, twice, by two independent derivations (sympy and Maple) that share no code; nothing is transcribed from a
paper. The release ships the derivations, the generated code, the tests, and two separate checks with their
success conditions, so that every statement of the documentation can be reproduced.

Version 1.2 (v01-02), 29 Nov 2026.

## What is in this release

| Folder or file | What it is |
|---|---|
| `BrouwerLyddane/` | **the toolbox** (put this folder on the MATLAB path). Its `README.md` is the user manual: functions, options and why the defaults are classical, errors and warnings, accuracy. It also holds the two derivations (`maple/`, `sympy/`), the tests (`tests/`), examples, the EGM2008 excerpt (`data/`), `PROVENANCE.md` (where every file comes from and what verifies it) and `CHANGELOG.md` |
| `check1b/` | check 1B: the package against an independent Brouwer–Lyddane code, a line-by-line Python mirror, a numerical truth and its own invariances, error identifiers and warnings |
| `check2/` | check 2: the package against the defining properties of the theory only (integrals of motion, constant mean elements along the exact motion, a canonical map), with no reference code, and a mutation test showing that it fails on broken copies |
| `evidence/` | records of runs that support statements of the documentation but belong to no test (Maple session dependence, the osc2mean stress test, the tide effect, a line-ending simulation) |
| `VALIDATION.md` | how to verify the release yourself: every step, what it needs, how long it takes, and its success condition |
| `LICENSE` | BSD 3-Clause (the toolbox, the derivations, the tests and the checks). One file is an exception: `check1b/gen/bl_numpy.py`, a transcription of Orekit's Brouwer–Lyddane model, is under the Apache License 2.0 (`check1b/gen/LICENSE-APACHE-2.0.txt`, `check1b/gen/NOTICE_bl_numpy.md`) |
| `CITATION.cff` | how to cite this release |

## Quick start

    addpath('C:\path\to\BrouwerLyddane')                       % the folder itself, not genpath
    opt = bl_options();                                         % classical theory, EGM2008 J2..J5
    [mean0, info] = bl_osc2mean(bl_rv2coe(r0, v0, opt.mu), opt);  % r0 [km], v0 [km/s]
    [osc, r, v] = bl_propagate(mean0, 0:60:86400, opt);         % one day, every minute

Brouwer–Lyddane mean elements are not the mean elements of a two-line element set (TLE); never mix the two.

## Scope and accuracy, in one paragraph

Zonal harmonics J2…J5 only, in a frame whose z axis is the pole of the field; no tesseral harmonics, Moon, Sun,
drag, radiation pressure, precession or nutation. Short-period terms of first order in J2. From an osculating
start the one-day position error against a numerical integration of the same zonal problem is 1.6–3.2 km in low
Earth orbit, about 15 m for GNSS, about 1 m for GEO, and 16–19 km for transfer and Molniya orbits: that is the
first-order theory, not the code (`BrouwerLyddane/README.md`, "Accuracy"). The package is meant for mean-element
work, as a reference implementation of the classical theory, and as a fast first guess; it does not replace a
numerical propagator with a full force model.

## How it was verified

`VALIDATION.md` lists the steps; in short: the sympy derivation regenerates every generated file byte for byte
(`run_all.py`); the Maple worksheets derive the same functions independently and recompute every 30-digit
reference; `run_tests` (T1–T10) checks the MATLAB code against the Python mirror, the references and a numerical
truth; check 1B (an independent code and a numerical truth) and check 2 (the properties of the theory, with nine
mutants that must fail it) are separate methods. Negative results and corrections are recorded in the CHANGELOG
and the success-condition files, not removed.

## Citation and licence

Author: Vladimir Martinusi. Licence: BSD 3-Clause (`LICENSE`), with the exception named above. A citable DOI will
be added at release.
