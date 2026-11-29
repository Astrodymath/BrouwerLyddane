%EXAMPLE_OPERATIONAL  The operational path: a measured state (r, v) -> mean elements -> propagation; a batch with
%   rows that cannot be solved (onfail = 'flag'); and how to silence one warning.
addpath(fileparts(fileparts(mfilename('fullpath'))));
opt = bl_options();                                      % classical Brouwer-Lyddane, EGM2008 zonals

% 1) from position and velocity (km, km/s, in a frame whose z axis is the Earth's pole) to mean elements
r0 = [-2384.46, 5729.01, 3050.46];
v0 = [-7.36138, -2.98997, 1.64354];
osc0 = bl_rv2coe(r0, v0, opt.mu);                        % osculating [a e i raan argp M]
[mean0, info] = bl_osc2mean(osc0, opt);
fprintf('mean elements: %s\n(%d iterations, residual %.1e, status %d)\n', mat2str(mean0, 10), ...
        info.iterations, info.residual, info.status);
t = 0:60:86400;                                          % one day, every minute [s]
[~, r, v] = bl_propagate(mean0, t, opt);                 % osculating position and velocity at t
fprintf('position after one day: %s km\n', mat2str(r(end, :), 8));

% 2) a batch in which some rows cannot be solved: they come back as NaN with info.status = 2 and the reason,
%    the other rows are solved as usual (with onfail = 'error', the default, the first such row stops the call)
batch = [osc0;
         7000, 0.01, acos(1/sqrt(5)), 0.3, 1.1, 0.4;     % exactly at the critical inclination: no solution with 'brouwer'
         7000, 1.2, 1.0, 0.3, 1.1, 0.4];                 % not an ellipse
sw = warning('off', 'BrouwerLyddane:rowsFailed');        % the summary warning of the batch, silenced here
[m, info] = bl_osc2mean(batch, bl_options('onfail', 'flag'));
warning(sw);                                             % restore the previous state of that warning
for k = 1:size(batch, 1)
    if info.status(k) == 2
        fprintf('row %d not solved: %s\n', k, info.message{k});
    else
        fprintf('row %d solved, status %d\n', k, info.status(k));
    end
end

% 3) the warnings of the package have identifiers (README, "Errors and warnings"); switch one off and on like this
sw = warning('off', 'BrouwerLyddane:nearCritical');
osc = bl_mean2osc([7000, 0.01, deg2rad(61), 0.3, 1.1, 0.4], opt);   % inside the warning zone 60.7-66.4 deg
warning(sw);
