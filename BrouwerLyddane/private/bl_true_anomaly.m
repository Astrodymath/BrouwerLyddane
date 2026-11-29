function f = bl_true_anomaly(M, e)
%BL_TRUE_ANOMALY  True anomaly from the mean anomaly, correct modulo 2*pi (the result lies in (-2*pi, 2*pi]).
%   Callers use f only modulo 2*pi: bl_mean2osc passes phi = wrap(f - M) separately, and the short-period
%   functions are 2*pi-periodic in f at fixed phi (sympy/sy_7_assembly.py, Part 6, and maple/BL_7_assembly.mpl, Part 3).
%   (rc3 said "same revolution as M", which was wrong: M = 7 gives f = -5.42.)
E = bl_kepler(M, e);
f = 2*atan2(sqrt(1 + e).*sin(E/2), sqrt(1 - e).*cos(E/2));
end
