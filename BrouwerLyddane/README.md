# BrouwerLyddane: Brouwer–Lyddane mean ↔ osculating elements for MATLAB

Version 1.2. Brouwer's (1959) artificial-satellite theory with Lyddane's (1963) non-singular assembly, for the
zonal problem J2…J5. Every coefficient function is **generated symbolically from scratch**; nothing is transcribed
from a paper. Two independent generators produce them: a sympy derivation (`sympy/`, files `private/sy_*.m`,
shipped and used by default) and Maple worksheets (`maple/`, files `private/mp_*.m`, written when you run them).

> **Not TLE elements.** Brouwer–Lyddane mean elements are *not* the mean elements of a two-line element set.
> SGP4/SDP4 use Kozai-type mean motion, other constants and drag terms. Never feed TLE elements to this package,
> or its output to SGP4.

**Model.** Zonal harmonics J2…J5 only, in an inertial frame whose z axis is the pole of the field. The package
does not model tesseral harmonics, the Moon, the Sun, drag, solar radiation pressure, or the precession and
nutation of the pole. Short-period terms are of first order in J2, secular rates of second order (J2², J4), and
the long-period terms come from J2², J3, J4 and J5 (first order in Brouwer's ordering, where J3…J5 count as J2²).

## Install

Add the package folder itself to the MATLAB path, not its subfolders (`private/` must stay private, and
`tests/`, `examples/`, `maple/`, `sympy/` are not part of the toolbox):

    addpath('C:\path\to\BrouwerLyddane')      % not genpath

Supported: MATLAB R2019a or later (tested in R2026b, Windows) and GNU Octave (tested with 8.4, Linux). The functions
use nothing newer than R2017b and the tests need R2019a (`readmatrix`), but older MATLAB releases were not run. In
GNU Octave the functions run unchanged; the tests and checks need the two small shims in `tests/octave/`. Limits in
Octave: MATLAB string inputs (`"phipps"`) do not exist there (char inputs work the same), and everything is slower: the
functions 20 to 60 times (see Performance), check 1B about 70 times (6 minutes), check 2 about 550 times because of
its long integrations (2.3 hours in Octave, 15 s in MATLAB).

## Functions

| Function | Purpose |
|---|---|
| `bl_mean2osc(mean, opt)` | osculating Keplerian elements from mean elements (N-by-6, `[a e i raan argp M]`, km and rad) |
| `bl_osc2mean(osc, opt)` | the inverse, by fixed-point iteration on non-singular elements; returns `[mean, info]` |
| `bl_secular_rates(mean, opt)` | dM/dt, dargp/dt, draan/dt of the mean elements [rad/s] (J2, J2², J4); N-by-3 `[a e i]` or N-by-6 |
| `bl_propagate(mean0, t, opt)` | analytic propagation: secular drift of the mean elements, then `bl_mean2osc`; returns `[osc, r, v]` |
| `bl_kepler(M, e)` | Kepler's equation, elementwise: Mikkola (1987) starter, then Halley steps |
| `bl_coe2rv(k, mu)`, `bl_rv2coe(r, v, mu)` | Keplerian elements ↔ position and velocity (km, km/s; `mu` defaults to that of `bl_options`) |
| `bl_options(...)` | constants (EGM2008 zonals by default) and the switches below |

`help BrouwerLyddane` lists them; every function has a help text.

## Quick start

    opt = bl_options();                                         % classical theory, EGM2008 J2..J5
    osc = bl_mean2osc([6878.137 0.001 deg2rad(51.6) 0.3 1.1 0.4], opt);
    [mn, info] = bl_osc2mean(osc, opt);                         % back to mean elements

From a measured state (the usual operational entry point):

    [mean0, info] = bl_osc2mean(bl_rv2coe(r0, v0, opt.mu), opt);
    [osc, r, v] = bl_propagate(mean0, t, opt);                  % t in seconds from the epoch of (r0, v0)

`examples/example_basic.m` (mean → osculating → mean, one day of propagation), `examples/example_robust.m`
(critical inclination, near 180°, e = i = 0) and `examples/example_operational.m` (from r, v; a batch with
`onfail = 'flag'`; silencing one warning).

## Options (`bl_options('name', value, ...)`)

Names and text values may be char (`'phipps'`) or MATLAB strings (`"phipps"`). To change one field of an existing
structure, assign it (`opt.critical = 'phipps'`): every function validates the structure again before use, and an
unknown (for example misspelt) field is an error.

**Why the defaults are what they are.** The defaults (`critical = 'brouwer'`, `retrograde = 'classical'`,
`tide = 'free'`) give the published classical theory with the constants of the published coefficient file, so the
results can be compared with other implementations and with the literature. They are not the most robust
choice. For production use near the critical inclination use `'phipps'`, for any orbit above about 175° use
`'mirror'`, and consider `'zero'` (below).

| Option | Default | Values and meaning |
|---|---|---|
| `critical` | `'brouwer'` | `'brouwer'`: Brouwer's divisor 1/(1 − 5cos²i). Error inside the band \|1 − 5cos²i\| < `crit_tol` (62.7°–64.2° and 115.8°–117.3° with the default 0.05); warning for \|1 − 5cos²i\| < 0.2 (60.7°–66.4°, 113.6°–119.3°). `'phipps'`: the package's own canonical variant of Phipps' regularisation (below) |
| `crit_tol` | 0.05 | half-width of the forbidden band, 0 < `crit_tol` < 1 |
| `retrograde` | `'classical'` | `'classical'`: Lyddane's formulas as they are; singular at 180°: warning above 175°, error above 179° (mean inclination). `'mirror'`: for i > 90° the computation runs on the mirror orbit (π − i, −raan), which Lyddane (1963) recommends; continuous at 90°, regular at 180° |
| `tide` | `'free'` | tide system of the EGM2008 J2 (below); applied when `bl_options` builds the structure, not a field |
| `source` | `'auto'` | generated functions: `'maple'` (`mp_*`), `'sympy'` (`sy_*`), `'auto'` = Maple if all 19 are present, else sympy |
| `tol` | 1e-13 | `bl_osc2mean`: convergence when the update is at most `tol` (relative in a); 0 < `tol` ≤ 1e-6 |
| `maxit` | 200 | `bl_osc2mean`: maximum number of iterations |
| `onfail` | `'error'` | `bl_osc2mean`, a row that cannot be solved: `'error'` stops the call; `'flag'` returns NaN for that row with `info.status = 2` and the reason in `info.message`, and goes on. Only errors about a row are flagged; an error in the options or the installation always stops the call |
| `mu`, `re`, `J2`…`J5` | EGM2008 | GM 398600.4415 km³/s², Re 6378.1363 km, J_n = −√(2n+1) C̄n0 from the fully normalised C̄20…C̄50 as printed in ICGEM's EGM2008.gfc (`data/`, test T9.0). J2 must be nonzero: the long-period terms contain J3/J2, J4/J2, J5/J2 |

### The Phipps option

Near i = 63.43° (and 116.57°) the long-period terms of Brouwer's theory contain 1/(1 − 5cos²i). The problem there is
a resonance, and no smoothed divisor solves it; `'phipps'` gives bounded, usable results (table below), not exact
ones. The package puts Phipps' (1992) function T2 = (1 − exp(−100x²))/x, x = 1 − 5cos²i, into the resonant part of
the long-period **generating function**, S* = Q + R·T2(cos i), and derives every correction from that generator
exactly (with dT2/dc). The map therefore stays canonical.

- **Where it changes anything.** In double precision T2 = 1/x except for 55.4°–73.8° and 106.2°–124.6°; elsewhere
  `'phipps'` gives exactly the results of `'brouwer'`. Inside, the change grows towards the critical inclination
  (`check1b/gen/phipps_option.out`, table 1): at 66.7° T2 differs from 1/x by 0.87 % and dT2/dc from Brouwer's
  10c/x² by 9.2 %, which moves the osculating position by 0.6 % to 7.6 % of the total correction (three orbits,
  worst of 200 angle sets); at 60° by 0.07 % to 1.6 %; at 58° and 70° by less than 1e-6.
- **It is not Orekit's Phipps option.** Orekit (and other codes of that lineage) put T2 in place of 1/(1 − 5cos²i)
  in the printed correction formulas. The two are different maps inside 55.4°–73.8°. At equal mean elements they
  differ by up to 3.4 km (a = 7000 km, e = 0.01), 35 km (8000 km, 0.15) and 331 km (26 600 km, 0.74) at 63.43°,
  and by 10 m, 122 m and 1.2 km at 60° (worst of 200 angle sets; with Brouwer's divisor the two codes agree to
  1e-7 m; `check1b/gen/phipps_option.out`, tables 2 and 3). Their one-day accuracy from an osculating start is
  comparable (table 4 there). **Mean elements made with `'phipps'` between 55.4° and 73.8° cannot be exchanged with
  Orekit's.**
- Two of the generated functions used only by this option, `sy_lpp_dI` and `sy_lpp_dz`, keep a factor 1/sin i
  (sin i ≥ 0.82 wherever they are used); every other function is free of 1/e and 1/sin i (below).

**One-day accuracy near the critical inclination** (maximum position error over one day from an osculating
start, against a numerical integration of the J2–J5 problem, worst of eight angle sets; `brouwer` run with a tiny
`crit_tol` so that the band can be entered; `check1b/gen/near_singular.py`):

| orbit | option | 60.0° | 62.0° | 62.7° | 63.0° | 63.3° | 63.43° | 64.0° | 64.2° | 65.0° | 66.4° | 70.0° |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| a 7000 km, e 0.01 | brouwer [km] | 2.8 | 4.2 | 5.8 | 10.2 | 32.4 | – | 8.9 | 6.8 | 3.9 | 2.7 | 2.5 |
| | phipps [km] | 2.8 | 3.7 | 3.6 | 3.3 | 2.9 | 2.7 | 1.7 | 2.1 | 2.8 | 2.7 | 2.5 |
| a 8000 km, e 0.15 | brouwer [km] | 2.5 | 3.3 | 8.6 | 18.2 | fails | – | 19.5 | 11.2 | 4.8 | 3.5 | 3.4 |
| | phipps [km] | 2.5 | 2.3 | 3.4 | 3.7 | 3.6 | 3.5 | 2.4 | 2.4 | 3.5 | 3.4 | 3.4 |
| Molniya, a 26 600 km, e 0.74 | brouwer [km] | 18.6 | 22.7 | 38.0 | 62.1 | fails | – | fails | 46.1 | 33.0 | 30.0 | 33.1 |
| | phipps [km] | 18.6 | 16.5 | 13.2 | 13.3 | 15.1 | 16.2 | 21.2 | 23.0 | 27.9 | 29.8 | 33.1 |

"fails": the package stops with an error for at least one of the eight angle sets (no convergence). For
near-circular and moderately eccentric orbits, Phipps' option keeps the error at the level found away from the
band (2–4 km), where Brouwer's divisor gives up to 32 km (63.3°) and fails closer in. For Molniya-type orbits the
one-day error is 13–33 km on both sides of the band whatever the option; Phipps' option is the better of the two at
every inclination of the table (13 against 62 km at 63.0°). Neither option solves the resonance. The one-day
accuracy of Orekit's Phipps variant is comparable (`check1b/gen/phipps_option.out`, table 4).

### Retrograde orbits: classical or mirror

The zonal problem is symmetric under i → π − i, raan → −raan; Lyddane's assembly is not, so the two branches are
different maps. They agree through first order and differ at O(J2²): halving J2 (and J3…J5 by 4) divides their
difference by 4.00 up to 175°. At equal mean elements, worst over 200 angle sets (`check1b/gen/mirror_vs_classical.py`):

| orbit | 95° | 110° | 130° | 150° | 170° | 175° | 178° | 179° |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| a 7000 km, e 0.01 | 0.04 m | 0.7 m | 3.0 m | 8.2 m | 34 m | 77 m | 271 m | 858 m |
| a 8000 km, e 0.15 | 0.16 m | 4.6 m | 11 m | 30 m | 196 m | 835 m | 8.0 km | 71 km |
| a 26 600 km, e 0.74 | 1.2 m | 44 m | 87 m | 261 m | 2.9 km | 17 km | 249 km | 757 km |

Above 175° the classical branch's factors 1/(1 + cos i) take over (the halving ratio departs from 4 at 178°–179°
for eccentric orbits). What that means in use, one day from an osculating start (worst of eight angle sets):

| orbit | option | 150° | 160° | 170° | 175° | 178° | 179° | 179.9° | 179.99° |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| a 7000 km, e 0.01 | classical [km] | 2.32 | 2.20 | 2.09 | 2.06 | 2.06 | stops | stops | stops |
| | mirror [km] | 2.32 | 2.20 | 2.09 | 2.06 | 2.05 | 2.06 | 2.06 | 2.06 |
| a 26 600 km, e 0.7 | classical [km] | 9.55 | 10.20 | 10.65 | 10.78 | 33.4 | stops | stops | stops |
| | mirror [km] | 9.55 | 10.20 | 10.65 | 10.77 | 10.81 | 10.82 | 10.82 | 10.82 |

Up to 175° the two branches give the same accuracy. At 178° the classical branch degrades for eccentric orbits
(33 against 10.8 km); "stops": for at least one angle set the mean inclination is above 179° and the classical
branch raises its error (`check1b/gen/near_singular.py`). The mirror stays at the theory's level up to 180°.

Above 179° (mean inclination) the classical branch stops with an error (`BrouwerLyddane:retrograde`) and names
the mirror; between 175° and 179° it warns, and `bl_osc2mean` may stop with status 1 or fail to converge there
(below).

### Tide system of J2

`tide = 'free'` (default): C̄20 exactly as printed in the EGM2008 coefficient file, which is in the tide-free system
(checked digit for digit against ICGEM's EGM2008.gfc, header `tide_system tide_free`; test T9.0).
`tide = 'zero'`: C̄20 − 4.1736e-9, the EGM2008 difference given in the IERS Conventions 2010, Sec. 6.2.2. The
zero-tide value includes the permanent tidal deformation of the Earth, which the satellite feels, so a
propagator without a tide model should use it: **physically `'zero'` is the better value.** The default is
`'free'` so that the default constants are those a user reads in the published coefficient file. The difference is
small: J2 larger by 8.62e-6 relative; at equal mean elements the positions after one day differ by 4.0 m (LEO),
6.9 m (SSO), 6.0 m (LEO, e = 0.05), 3.0 m (GTO), 0.05 m (GNSS) and 0.17 m (GEO), about 0.2 % of the theory's own
one-day error in LEO (check 1B, C15). These are the differences at the end of the day; during the day they
oscillate, and their largest values are 4.0, 7.0, 6.0, 3.0, 0.15 and 0.17 m (`evidence/tide_effect/`). J3…J5 are the
same in both systems. `opt` does not record the tide system;
compare `opt.J2` with `bl_options('tide','zero').J2` to tell. Giving `tide` and `J2` together is an error.

## bl_osc2mean: convergence and status

The iteration q ← q + (q_osc − q(bl_mean2osc(mean(q)))) on the non-singular elements q = (a, e cos ϖ, e sin ϖ,
tan(i/2) cos Ω, tan(i/2) sin Ω, λ) contracts with a factor O(J2): usually 3 to 12 iterations. At e of 0.99 and above,
close to perigee, it contracts slowly and can need 30 to 150 (measured up to 140 at e = 0.997, perigee 6700 km).
`info.status(k)`:

- **0**: converged, residual ≤ `tol`.
- **1**: stopped at the round-off level. The residual stopped decreasing (no gain of a factor 4 in 5 iterations)
  while at most 1000·eps·κ, κ = 1/(1 − e), times 1/(1 + cos i) on the classical branch above 90°; the best iterate
  is returned and `info.residual` says how close it is. Seen at e of about 0.99 and above near perigee (round
  trip osc → mean → osc then within 2 mm, 3e-10 relative, on a grid of 1596 such states) and on the classical
  branch above 175° (up to 3 cm at 178°, e = 0.99).
- **2**: not solved, only with `onfail = 'flag'`: the row is NaN and `info.message{k}` says why.

A row that reaches `maxit` without status 0 or 1 is an error (`BrouwerLyddane:noconv`), or status 2. The critical
band (`'brouwer'`) is checked on the converged mean inclination, so an iterate may pass through it; if the iteration
fails after entering the band, the error is `BrouwerLyddane:critical` and recommends `'phipps'`. With
`critical = 'phipps'` and `retrograde = 'mirror'` every state of the hard grids of check 1B C14 (e up to 0.999,
i = 0…180°) is solved.

## Errors and warnings

Every error and warning has an identifier. Errors about one row give the row number in the message.

| Identifier | Raised by | When |
|---|---|---|
| `BrouwerLyddane:class` | all conversion functions | input is not a real numeric array (integer and single input is converted to double) |
| `BrouwerLyddane:size` | all | wrong shape (N-by-6; `bl_secular_rates` N-by-3 or N-by-6; `bl_propagate` one row) |
| `BrouwerLyddane:nonfinite` | all | NaN or Inf in a row |
| `BrouwerLyddane:a`, `:e`, `:i` | `bl_mean2osc`, `bl_secular_rates` (`:i` also `bl_osc2mean`) | a ≤ 0, e outside [0, 1), i outside [0, π] |
| `BrouwerLyddane:ellipse` | `bl_osc2mean`, `bl_coe2rv` | the orbit is not an ellipse (a ≤ 0, e outside [0, 1)) |
| `BrouwerLyddane:critical` | `bl_mean2osc`, `bl_osc2mean` | inside the critical band with `'brouwer'` |
| `BrouwerLyddane:retrograde` | `bl_mean2osc`, `bl_osc2mean` | mean inclination above 179° with `'classical'` |
| `BrouwerLyddane:output` | `bl_mean2osc` | the osculating result is not an ellipse (mean elements far outside the theory) |
| `BrouwerLyddane:noconv` | `bl_osc2mean` | no convergence in `maxit` iterations, or a diverged iterate |
| `BrouwerLyddane:t` | `bl_propagate` | t is not a real vector of finite times |
| `BrouwerLyddane:mu` | `bl_coe2rv`, `bl_rv2coe` | mu not a positive finite scalar |
| `BrouwerLyddane:degenerate`, `:hyperbolic` | `bl_rv2coe` | r = 0 or r × v = 0; energy ≥ 0 |
| `bl_kepler:class`, `:nonfinite`, `:e`, `:size`, `:noconv` | `bl_kepler` | input class, NaN/Inf, e outside [0, 1), sizes, no convergence |
| `bl_options:args`, `:unknown`, `:value`, `:tide`, `:critical`, `:retrograde`, `:onfail`, `:source` | `bl_options` and every function (validation) | bad name/value pairs, unknown or misspelt field, bad numeric field, bad text value, `tide` with `J2` |
| `bl_functions:missing` | all | a generated function file is missing (installation error) |

| Warning | When (issued once per call, with the number of rows and the first row) |
|---|---|
| `BrouwerLyddane:nearCritical` | \|1 − 5cos²i\| < 0.2 with `'brouwer'`: the long-period terms grow as 1/(1 − 5cos²i) |
| `BrouwerLyddane:nearRetrograde` | mean inclination above 175° with `'classical'` |
| `BrouwerLyddane:perigee` | mean perigee radius a(1 − e) at or below Re: outside the domain of a zonal theory |
| `BrouwerLyddane:rowsFailed` | `bl_osc2mean` with `onfail = 'flag'`: rows that were not solved |
| `BrouwerLyddane:incompleteMaple` | only part of the Maple set is present: the sympy set is used |

Silence one with `warning('off', 'BrouwerLyddane:nearCritical')` (see `examples/example_operational.m`).

## Accuracy (what to expect)

Maximum position error over one day (400 epochs) against a numerical integration of the J2–J5 problem (DOP853,
rtol 1e-13, the package's constants), from the same osculating start (Ω = 0.3, ω = 1.1, f = 0.4 rad), package
defaults (Phipps for Molniya and Tundra). These are the theory's own truncation errors, not the code's (check 1B,
item C3; the MATLAB run reproduces them to the millimetre).

| orbit | a [km] | e | i [deg] | J2–J5 [m] | J2 only [m] | J2/2 only [m] | ratio |
|---|---|---|---|---:|---:|---:|---:|
| LEO | 6878 | 0.001 | 51.6 | 1599 | 921 | 230 | 4.01 |
| SSO | 7078 | 0.001 | 98.2 | 3240 | 3551 | 890 | 3.99 |
| LEO, e = 0.05 | 7378 | 0.05 | 40 | 1867 | 408 | 102 | 4.01 |
| near-equatorial | 7000 | 1e-5 | 0.01 | 1883 | 1835 | 457 | 4.01 |
| GNSS | 26560 | 0.01 | 55 | 14.7 | 3.0 | 0.75 | 4.00 |
| GEO | 42164 | 2e-4 | 0.05 | 1.2 | 0.67 | 0.17 | 4.00 |
| GTO | 24396 | 0.728 | 7 | 19412 | 16633 | 4181 | 3.98 |
| Molniya (phipps) | 26600 | 0.74 | 63.4 | 15891 | 29011 | 7355 | 3.94 |
| Tundra (phipps) | 42164 | 0.27 | 63.4 | 8.5 | 4.6 | 1.2 | 4.00 |
| HEO | 70000 | 0.9 | 30 | 167 | 1197 | 299 | 4.00 |

Over longer spans, sampled every 30 s (`check1b/gen/accuracy_longer.py`, same starts):

| orbit | period [h] | 1 day | 2 days | 3 days | 5 days | 2 d / 1 d | radial, along-track, cross-track at the 1-day maximum |
|---|---:|---:|---:|---:|---:|---:|---|
| LEO | 1.6 | 1.60 km | 3.20 km | 4.82 km | 8.01 km | 2.00 | −16, +1599, −10 m |
| SSO | 1.6 | 3.24 km | 6.47 km | 9.72 km | 16.2 km | 2.00 | +22, −3240, +2 m |
| LEO, e = 0.05 | 1.7 | 1.87 km | 3.86 km | 5.86 km | 9.71 km | 2.06 | −114, +1863, +6 m |
| near-equatorial | 1.6 | 1.88 km | 3.70 km | 5.46 km | 9.08 km | 1.97 | +30, −1883, +10 m |
| GNSS | 12.0 | 14.7 m | 29.5 m | 44.2 m | 73.7 m | 2.00 | +0.1, +14.7, 0.0 m |
| GEO | 23.9 | 1.2 m | 1.5 m | 2.0 m | 3.0 m | 1.25 | +0.4, −0.4, +1.1 m |
| GTO | 10.5 | 19.5 km | 39.0 km | 58.5 km | 107 km | 2.00 | −335, −19462, +1 m |
| Molniya | 12.0 | 15.9 km | 28.7 km | 40.4 km | 72.9 km | 1.80 | +2440, −15702, −11 m |
| Tundra | 23.9 | 8.5 m | 16.9 m | 25.4 m | 42.4 m | 2.00 | +0.3, +8.5, 0.0 m |
| HEO | 51.2 | 0.17 km | 1.09 km | 3.63 km | 7.27 km | 6.52 | +128, −67, +84 m |

For LEO, SSO, the eccentric LEO, the near-equatorial orbit, GNSS, GTO and Tundra the error is along-track and grows
linearly with time: the O(J2²) uncertainty of the mean semi-major axis gives a drift of the mean anomaly. Not so
for GEO (the 1.2 m are mostly cross-track and grow slowly), Molniya (ratio 1.8), and HEO: its period is 51 h, so
one day covers less than half an orbit and no perigee passage, and the error grows quickly after it. The 1-day
maximum over 400 epochs (the first table) can be slightly below the maximum over a denser sampling (GTO: 19 412 m
against 19 465 m).

**What the ratio column shows, and what it does not.** Halving J2 in a J2-only field divides the error by 4: the
short-period terms and the first-order secular rates are right. It cannot see an error in the long-period terms or
in the second-order rates: such an error ε s f(g) changes over one day by about ε s f′(g) ġ T, and ġ is itself
proportional to J2, so it scales like J2², just like the truncation error. Those terms are tested over windows in
which the perigee turns by a large angle: check 2 (items P1.3, P2.6) and `check1b/gen/long_window.py`, where the
mean e and i taken from the exact motion stay constant to second order over 156°–364° of perigee motion (55° on
the orbit at 58° with `'phipps'`, where the perigee moves slowly) for J2, J2+J3, J2+J4, J2+J5 and J2–J5 (spread
ratios 3.95–4.26 when J2 is halved; first-order part at most 0.43 % of the long-period swing that the theory
removes), and the fitted node and perigee rates match the theory's rates to within 0.11 % of their second-order
part, once the third-order remainder is removed (`check1b/gen/long_window.out`; `VALIDATION.md` at the top of the
release).

**The J2² part of dM/dt** cannot be validated against a numerical truth with a first-order short-period theory:
the O(J2²) error of the mean semi-major axis gives an along-track drift of the same order. Its support is the
derivation (two independent generators) and its agreement with Brouwer's printed rates and with an independent
Brouwer–Lyddane code (check 1B, C7). It does not improve the accuracy from an osculating start.

## Kepler's equation

`bl_kepler` uses Mikkola's (1987) cubic starter (in s = sin(E/3), with his correction −0.078 s⁵/(1 + e)), written so
that E = 0 exactly at M = 0, then Halley steps. Measured on a dense grid up to e = 1 − 2⁻⁵² (`check1b/gen/kepler_starter.py`):
the starter error is at most 3.6e-3 rad and 1.5e-3 relative (Mikkola states 0.002), and at most three Halley steps
reach the stopping test |E − e sin E − M| ≤ 4 eps (1 + |M|). Near perigee at e → 1 Kepler's equation is
ill-conditioned (dE/dM = 1/(1 − e cos E)); the solution stays within the conditioning bound
eps (|E| + |M|)/(1 − e cos E) (at most 0.86 of it in the same script, against 50-digit references).

## Performance

The rows are processed one by one (the generated functions are elementwise, but the drivers loop over rows). In
MATLAB R2026b on a Windows laptop (check 1B, item C12, logs of the release-candidate runs rc6 to rc10): `bl_mean2osc`
10 to 17 µs per state and `bl_osc2mean` 114 to 271 µs per state, depending on the run and the load of the machine
(rc10: 17 µs and 117 µs with the sympy set, 15 µs and 114 µs with the Maple set). GNU Octave 8.4 is 20 to 60 times
slower (622 µs and 5748 µs). The generated function handles are cached; run `clear functions`
after regenerating the Maple set. For MATLAB Compiler the private functions are declared with `%#function` pragmas.

## How the functions are generated, and how to verify the package

- `sympy/`: the derivation from scratch (Poincaré–von Zeipel, and Lie–Hori–Deprit as a cross-check), the removal of
  the factors 1/e and 1/sin i, the code generation, and `run_all.py`, which regenerates every generated file and
  every test reference and compares them with the shipped ones (`sympy/README_sympy.md`).
- `maple/`: the same derivation in Maple, an independent generator (`maple/README_maple.md`). The Maple set is
  used only when all 19 functions are present. The sympy files are reproduced byte for byte on Linux and Windows;
  the Maple files are reproduced in their mathematics only, because Maple prints the terms in an order that
  changes from one Maple session to the next.
- **Removal of the singular factors.** Brouwer's corrections contain 1/e and 1/sin i. In Lyddane's quantities (δe,
  e δl, δI, sin i δh, δz) the derivation removes them by exact polynomial division (`sympy/sy_4_lyddane.py`,
  `maple/BL_4_Lyddane.mpl`): the numerator is written as P + ηQ with 1 − η = e²β, β = 1/(1 + η), and divided by the
  power of e; the part free of sin i is divided by 1 − cos²i, or by 1 − cos i, which leaves a factor 1/(1 + cos i),
  singular only at 180° (hence the mirror option). Every division is checked to leave no remainder, and every
  denominator is checked to contain no e, no sin i and no critical divisor. So e = 0 and i = 0 are regular in every
  function, except that the two Phipps forms named above keep 1/sin i.
- `tests/run_tests` (about 30 s): T1–T10, every tolerance explained in `tests/README_tests.md`.
- The verification of the release, with its success conditions, is described in `VALIDATION.md` at the top of the
  release: check 1B (independent code, numerical truth, invariances, every identifier), check 2 (the theory's own
  defining properties, with mutation tests), and the evidence scripts.

## Files

`Contents.m` (`help BrouwerLyddane`); `PROVENANCE.md` (where every file comes from and what verifies it);
`CHANGELOG.md`; `private/` (the generated functions `sy_*` and, after the Maple run, `mp_*`; `bl_t2` for Phipps' T2;
input and option checks); `tests/` (`run_tests`, the reference vectors, `octave/` shims); `examples/`; `maple/`;
`sympy/`; `data/` (the first 60 lines of ICGEM's EGM2008 coefficient file, read by test T9.0, with the sources
cited). The `expected_output_*` files in `tests/`, `sympy/` and `maple/` are complete outputs of runs to compare a
new run with; those of Windows runs were copied from the console, so blank lines and trailing blanks may differ.

## References

Brouwer, D. (1959) Solution of the problem of artificial satellite theory without drag. AJ 64, 378–396.
Lyddane, R. H. (1963) Small eccentricities or inclinations in the Brouwer theory of the artificial satellite. AJ 68,
555–558. Mikkola, S. (1987) A cubic approximation for Kepler's equation. CMDA 40, 329–334. Phipps, W. E., Jr. (1992)
Parallelization of the Navy Space Surveillance Center (NAVSPASUR) satellite model. M.S. thesis, Naval Postgraduate
School. Pavlis, N. K., Holmes, S. A., Kenyon, S. C., Factor, J. K. (2012) The development and evaluation of the Earth
Gravitational Model 2008 (EGM2008). JGR Solid Earth 117, B04406, doi:10.1029/2011JB008916. Ince, E. S., et al. (2019)
ICGEM – 15 years of successful collection and distribution of global gravitational models. ESSD 11, 647–674,
doi:10.5194/essd-11-647-2019. Petit, G., Luzum, B. (eds.) (2010) IERS Conventions (2010), IERS Technical Note 36,
Sec. 6.2.2.

License: BSD 3-Clause (`LICENSE`).
