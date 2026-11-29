function rates = bl_secular_rates(mean, opt)
%BL_SECULAR_RATES  Secular rates [dM/dt, dargp/dt, draan/dt] (rad/s) of the Brouwer-Lyddane theory.
%   rates = bl_secular_rates(mean)
%   rates = bl_secular_rates(mean, opt)
%   mean = [a e i ...] (N-by-6 or N-by-3; km and rad), rates N-by-3.
%   Second order in J2, first order in J4 (J3 and J5 have no secular part), from the averaged Hamiltonian.
%   The J2^2 part of dM/dt agrees with Brouwer's (1959) printed rates and with an independent code, but it
%   cannot be validated physically with first-order short-period terms: the O(J2^2) uncertainty of the mean
%   semi-major axis gives an along-track drift of the same order, so this term does not improve the accuracy
%   from an osculating start (README, "Accuracy").
%   Errors as bl_mean2osc (BrouwerLyddane:size, class, nonfinite, a, e, i), with the row number.
if nargin < 2, opt = bl_options(); end
mean = bl_check_array(mean, [3 6], 'mean', '[a e i ...]');
opt = bl_check_options(opt);
F = bl_functions(opt);
rates = zeros(size(mean, 1), 3);
for k = 1:size(mean, 1)
    a = mean(k,1); e = mean(k,2); i = mean(k,3); s = 1;
    if ~all(isfinite(mean(k, 1:3))), error('BrouwerLyddane:nonfinite', 'Row %d: mean elements must be finite.', k); end
    if ~(a > 0), error('BrouwerLyddane:a', 'Row %d: mean semi-major axis must be positive (got %g km).', k, a); end
    if ~(e >= 0 && e < 1), error('BrouwerLyddane:e', 'Row %d: mean eccentricity must be in [0, 1) (got %g).', k, e); end
    if ~(i >= 0 && i <= pi), error('BrouwerLyddane:i', 'Row %d: mean inclination must be in [0, pi] rad (got %g; degrees?).', k, i); end
    if strcmp(opt.retrograde, 'mirror') && i > pi/2, i = pi - i; s = -1; end
    A = a/opt.re; c = cos(i); eta = sqrt((1 - e)*(1 + e)); n0 = sqrt(opt.mu/a^3);
    rates(k, :) = n0*[1 + F.sec_dsl(A, e, c, eta, opt.J2, opt.J4), F.sec_dsg(A, e, c, eta, opt.J2, opt.J4), ...
                      s*F.sec_dsh(A, e, c, eta, opt.J2, opt.J4)];
end
end
