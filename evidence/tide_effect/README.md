# Effect of the tide system of J2 on one-day positions

`tide_effect.m` propagates six orbits for one day from the same mean elements (Ω = 0.3, ω = 1.1, M = 0.4 rad)
with the default tide-free J2 and with `bl_options('tide', 'zero')`, and prints the largest position difference
during the day and the difference at the end of the day.

    addpath BrouwerLyddane                 % and, in GNU Octave, BrouwerLyddane/tests/octave
    tide_effect                            % Octave script (printf); about 20 s

`tide_effect.out`: GNU Octave 8.4, rc10, sympy functions. The same script on rc5 (with J2 given directly as the
zero-tide value) printed the same six lines to every digit shown.

| Orbit | a [km], e, i [deg] | largest difference during the day [m] | difference after one day [m] |
|---|---|---|---|
| LEO | 6878.137, 0.001, 51.6 | 3.967 | 3.964 |
| SSO | 7078.137, 0.001, 98.2 | 6.995 | 6.878 |
| LEOe | 7378.137, 0.05, 40 | 6.012 | 6.012 |
| GNSS | 26560, 0.01, 55 | 0.152 | 0.051 |
| GTO | 24396, 0.7283, 7 | 2.979 | 2.979 |
| GEO | 42164, 0.0002, 0.05 | 0.171 | 0.171 |

The end-of-day values are those quoted in `BrouwerLyddane/README.md` and in the help of `bl_options`; check 1B
item C15.3 recomputes them in every run, and run_tests T9.5 the LEO value. The largest values during the day are
quoted in the README from this file only.
