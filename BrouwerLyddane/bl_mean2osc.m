function osc = bl_mean2osc(mean, opt)
%BL_MEAN2OSC  Osculating Keplerian elements from Brouwer-Lyddane mean elements.
%   osc = bl_mean2osc(mean)        default options (bl_options)
%   osc = bl_mean2osc(mean, opt)
%   mean, osc : N-by-6 arrays [a e i raan argp M], km and rad (one state per row). Integer or single input is
%   converted to double.
%
%   Theory: Brouwer (1959) with Lyddane's (1963) non-singular assembly, zonal J2..J5; short-period terms of
%   first order in J2, long-period terms J2^2/J2, J3/J2, J4/J2, J5/J2. All coefficient functions are generated
%   symbolically from scratch (Maple worksheets in ../maple, or the sympy derivation in ../sympy), never
%   transcribed from a paper. The factors 1/e and 1/sin(i) of Brouwer's formulas are removed symbolically, so
%   e = 0 and i = 0 are regular (the Phipps forms, used only for 55.4-73.8 and 106.2-124.6 deg, keep 1/sin(i));
%   i = 180 deg needs opt.retrograde = 'mirror'.
%
%   Errors (identifier BrouwerLyddane:*, with the row number): size, class, nonfinite, a, e, i (outside the
%   domain), critical (inside the critical band with critical = 'brouwer'), retrograde (above 179 deg with
%   retrograde = 'classical'), output (the osculating result is not an ellipse: mean elements far outside the
%   theory). Warnings, once per call with the number of rows: nearCritical, nearRetrograde, perigee.
%
%   See also BL_OPTIONS, BL_OSC2MEAN, BL_PROPAGATE.
if nargin < 2, opt = bl_options(); end
mean = bl_check_array(mean, 6, 'mean', '[a e i raan argp M]');
opt = bl_check_options(opt);
F = bl_functions(opt);
osc = zeros(size(mean));
for k = 1:size(mean, 1)
    osc(k, :) = bl_m2o_row(mean(k, :), opt, F, k, true);
end
bl_warn_rows(mean, opt);                 % once per call, with the number of rows and the first one
end
