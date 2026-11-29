# BrouwerLyddane: Brouwer–Lyddane mean ↔ osculating elements for MATLAB, generated from scratch

Brouwer's (1959) artificial-satellite theory with Lyddane's (1963) non-singular assembly, for the zonal problem
J2…J5, as a MATLAB toolbox (no other toolbox needed). Every coefficient function is generated symbolically from
scratch, twice, by two independent derivations (sympy and Maple) that share no code; nothing is transcribed from a
paper. The release ships the derivations, the generated code, the tests, and two separate checks with their
success conditions, so that every statement of the documentation can be reproduced.

Version 1.3 (v01-03), 29 Nov 2026. Version 1.2: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24643604.svg)](https://doi.org/10.5281/zenodo.24643604)

## What is in this release

| Folder or file | What it is |
|---|---|
| `BrouwerLyddane/` | **the toolbox** (put this folder on the MATLAB path). Its `README.md` is the user manual: functions, options and why the defaults are classical, errors and warnings, accuracy. It also holds the two derivations (`maple/`, `sympy/`), the tests (`tests/`), examples, the EGM2008 excerpt (`data/`), `PROVENANCE.md` (where every file comes from and what verifies it) and `CHANGELOG.md` |
| `check1b/` | check 1B: the package against an independent Brouwer–Lyddane code, a line-by-line Python mirror, a numerical truth and its own invariances, error identifiers and warnings |
| `check2/` | check 2: the package against the defining properties of the theory only (integrals of motion, constant mean elements along the exact motion, a canonical map), with no reference code, and a mutation test showing that it fails on broken copies |
| `evidence/` | records of runs that support statements of the documentation but belong to no test (Maple session dependence, the osc2mean stress test, the tide effect, a line-ending simulation) |
| `VALIDATION.md` | how to verify the release yourself: every step, what it needs, how long it takes, and its success condition |
| `LICENSE` | BSD 3-Clause (the toolbox, the derivations, the tests and the checks). One file is an exception: `check1b/gen/bl_numpy.py`, a transcription of Orekit's Brouwer–Lyddane model, is under the Apache License 2.0 (`check1b/gen/LICENSE-APACHE-2.0.txt`, `check1b/gen/NOTICE_bl_numpy.md`) |
| `CITATION.cff`, `.zenodo.json` | how to cite this release; the metadata of its Zenodo archive |

## Getting started

1. **Download** the zip of the latest release from https://github.com/Astrodymath/BrouwerLyddane/releases (the
   same files are archived on Zenodo) and unzip it anywhere. MATLAB R2019a or later, or GNU Octave, is all the
   toolbox needs.
2. **Add the toolbox folder itself to the path** (the folder `BrouwerLyddane` inside the release; not `genpath`):

       addpath('C:\path\to\BrouwerLyddane')

3. **A complete example**, from a position and velocity to one day of propagation (copy and paste):

       opt = bl_options();                       % classical Brouwer–Lyddane, EGM2008 J2..J5; km, km/s, rad
       r0  = [6878.137 0 0];                     % position at the epoch [km], frame with z along the Earth's pole
       v0  = [0 4.7286 5.9660];                  % velocity [km/s]: near-circular low Earth orbit, i = 51.6 deg
       [mean0, info] = bl_osc2mean(bl_rv2coe(r0, v0, opt.mu), opt);   % mean elements [a e i raan argp M]
       t   = 0:60:86400;                         % one day, every minute [s from the epoch]
       [osc, r, v] = bl_propagate(mean0, t, opt);   % osculating elements (N-by-6), r [km] and v [km/s] (N-by-3)
       fprintf('mean a = %.3f km, e = %.6f, i = %.4f deg\n', mean0(1), mean0(2), rad2deg(mean0(3)))

   It prints `mean a = 6872.372 km, e = 0.001258, i = 51.5804 deg`; `info.status` is 0 (converged), and
   `r(end,:)` is the position one day later.
4. **Read next**: `BrouwerLyddane/README.md` is the user manual (every function, the options and why the defaults
   are classical, errors and warnings, accuracy); `BrouwerLyddane/examples/` has three scripts (basic use; critical
   inclination, near 180° and e = i = 0; an operational batch from r, v). `help BrouwerLyddane` lists the functions.
5. **To check the toolbox on your computer**: `cd BrouwerLyddane/tests`, then `run_tests` (about 30 s in MATLAB;
   the last line is `ALL TESTS PASSED`). The complete validation, step by step, is in `VALIDATION.md`.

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

Author: Vladimir Martinusi (ORCID 0000-0001-9689-7657). Licence: BSD 3-Clause (`LICENSE`), with the exception
named above. How to cite: `CITATION.cff` (GitHub shows it as "Cite this repository"); version 1.2 is archived on
Zenodo with the DOI [10.5281/zenodo.24643604](https://doi.org/10.5281/zenodo.24643604); later releases get their own DOI
(version 1.3: added when its archive exists).
