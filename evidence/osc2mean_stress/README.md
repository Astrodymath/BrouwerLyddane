# Stress test of bl_osc2mean (rc10)

`stress.m` runs `bl_osc2mean` on four sets of osculating states and reports, for each option set, how many states
end with status 0 (converged: residual at most `tol`), 1 (stopped at the round-off level of the map, above `tol`:
no gain of a factor 4 in 5 iterations with the residual at most 1000·eps·κ; the best iterate is returned) and 2
(not solved: NaN and a message), the largest number of iterations, and the round-trip error osc → mean → osc in
position (relative, and in metres) of the worst state of each status. GNU Octave script; about 2 minutes in GNU Octave 8.4.

    addpath BrouwerLyddane; addpath BrouwerLyddane/tests/octave
    stress                                         % from the release folder; output: stress.out (rc10, sympy functions)

| Set | States | Option set | status 0 / 1 / 2 | worst round trip |
|---|---|---|---|---|
| (1) near-parabolic perigee grid (e 0.95–0.997, i 0–180°, perigee 6700–8000 km), the case of the applied-mathematics review of rc9 | 1596 | phipps, mirror | 1544 / 52 / 0 | status 1: 2.7e-10, 1.8 mm |
| | | brouwer, mirror, crit_tol 1e-6 | 1543 / 53 / 0 | the same |
| (2) grid of the engineering review of rc9 (perigee 300 km altitude, e 0–0.999, 16 inclinations 0–180°, 8 angle sets) | 1920 | default (brouwer, classical) | 1680 / 102 / 138 | status 1: 2.8e-11, 0.03 m; the 138 failures are all at i ≥ 178°, where the classical branch stops or is ill-conditioned |
| | | phipps, mirror | 1920 / 0 / 0 | 4.7e-14 |
| (3) 1500 random states (perigee 6578–36578 km, e < 0.97, isotropic i) | 1500 | default | 1459 / 8 / 33 | status 1: 5.6e-15; the 33 failures are in the critical band (osculating i 62.8–117.2°) |
| | | phipps, mirror | 1500 / 0 / 0 | 4.8e-14 |
| (4) classical branch near 180° (i 175–179.5°, five orbits, 8 angle sets) | 240 | default | 0 / 168 / 72 | status 1: 1.1e-12, 0.02 mm |
| | | mirror | 240 / 0 / 0 | 1.5e-14 |

What it shows: with the robust options (phipps, mirror) no state of any set fails; with the classical
default the failures are exactly where the documentation says the classical theory is singular (the critical
inclination and the last degrees before 180°), and each failure carries a message naming the option that avoids
it. Every status-1 result of these sets has a round-trip error of at most 2.7e-10 of the radius.

"Worst round trip" is the state with the largest error relative to its radius; the error of that state in metres
is shown with it (stress.out also gives its e, i and final residual). A state with a smaller relative error but a
larger radius can have a larger error in metres. Check 1B C14 repeats sets (1) and (2) with fixed conditions in every run.
