% BrouwerLyddane  Brouwer-Lyddane mean <-> osculating elements, zonal J2..J5 (generated from scratch)
% Version 1.2 26-Nov-2026
%
% Conversions
%   bl_mean2osc       - Osculating elements from mean elements
%   bl_osc2mean       - Mean elements from osculating elements (fixed-point iteration; info.status)
%   bl_propagate      - Analytic propagation from mean elements at the epoch
%   bl_secular_rates  - Secular rates of M, argp and raan (second order)
%
% Options
%   bl_options        - Constants (EGM2008, tide-free or zero-tide) and switches: critical, retrograde, source,
%                       tol, maxit, onfail
%
% Utilities
%   bl_kepler         - Kepler's equation, Mikkola starter + Halley
%   bl_coe2rv         - Keplerian elements to position and velocity
%   bl_rv2coe         - Position and velocity to Keplerian elements
%
% Folders
%   private/          - Generated coefficient functions (sy_* from the sympy derivation, mp_* from the Maple
%                       worksheets), Phipps' T2, input and option checks
%   sympy/            - The sympy derivation, the Python mirror of the package, run_all.py
%   maple/            - The Maple worksheets (an independent generator; they write private/mp_*.m)
%   tests/run_tests   - Test suite T1..T10 (tests/README_tests.md)
%   examples/         - example_basic, example_robust, example_operational
%   data/             - Source of the EGM2008 constants (head of ICGEM's coefficient file)
