%EXAMPLE_BASIC  Mean -> osculating -> mean, and one day of propagation (LEO, J2..J5).
addpath(fileparts(fileparts(mfilename('fullpath'))));
opt  = bl_options();                                     % classical Brouwer-Lyddane, EGM2008 zonals
mn = [6878.137, 0.001, deg2rad(51.6), 0.3, 1.1, 0.4]; % a [km], e, i, raan, argp, M [rad]
osc  = bl_mean2osc(mn, opt);
[back, info] = bl_osc2mean(osc, opt);
fprintf('osc  = %s\n', mat2str(osc, 12));
fprintf('round trip: max |mean - back| = %.2e (%d iterations)\n', max(abs(back - mn)), info.iterations);
t = linspace(0, 86400, 1441);                            % one day, 1-minute steps
[~, r] = bl_propagate(mn, t, opt);
plot3(r(:,1), r(:,2), r(:,3)); axis equal; grid on; xlabel('x [km]'); ylabel('y [km]'); zlabel('z [km]');
title('Brouwer-Lyddane, 1 day (LEO 51.6 deg)');
