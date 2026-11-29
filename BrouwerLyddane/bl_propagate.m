function [osc, r, v] = bl_propagate(mean0, t, opt)
%BL_PROPAGATE  Brouwer-Lyddane propagation from mean elements at the epoch.
%   [osc, r, v] = bl_propagate(mean0, t)
%   [osc, r, v] = bl_propagate(mean0, t, opt)
%   mean0 : 1-by-6 mean elements at t = 0 [a e i raan argp M] (km, rad); t : times [s] (vector, finite)
%   osc   : numel(t)-by-6 osculating elements; r, v : numel(t)-by-3 position [km] and velocity [km/s]
%   (velocity = two-body velocity of the osculating elements, exact for osculating elements).
%   From an osculating state: mean0 = bl_osc2mean(bl_rv2coe(r0, v0, opt.mu), opt).
%   The mean a, e, i are constant and M, argp, raan drift at the rates of bl_secular_rates.
if nargin < 3, opt = bl_options(); end
mean0 = bl_check_array(mean0, 6, 'mean0', '[a e i raan argp M]');
if size(mean0, 1) ~= 1, error('BrouwerLyddane:size', 'mean0 must be 1-by-6 [a e i raan argp M].'); end
if ~(isnumeric(t) && isreal(t) && all(isfinite(t(:))))
    error('BrouwerLyddane:t', 't must be a real numeric vector of finite times [s].');
end
opt = bl_check_options(opt);
rt = bl_secular_rates(mean0, opt);
t = double(t(:));
m = repmat(mean0, numel(t), 1);
m(:, 6) = m(:, 6) + rt(1)*t;
m(:, 5) = m(:, 5) + rt(2)*t;
m(:, 4) = m(:, 4) + rt(3)*t;
osc = bl_mean2osc(m, opt);
if nargout > 1
    [r, v] = bl_coe2rv(osc, opt.mu);
end
end
