%EXAMPLE_ROBUST  The switchable options: critical inclination (Phipps), retrograde mirror, e = 0 and i = 0.
addpath(fileparts(fileparts(mfilename('fullpath'))));
% 1) Molniya at the critical inclination: classical Brouwer stops, Phipps' option works
mol = [26600, 0.74, acos(1/sqrt(5)), 0.3, -pi/2, 0.4];
try
    bl_mean2osc(mol, bl_options());
catch err
    fprintf('classical: %s\n', err.message);
end
o = bl_mean2osc(mol, bl_options('critical', 'phipps'));
fprintf('phipps   : osc = %s\n', mat2str(o, 10));
% 2) near-retrograde-equatorial orbit: use the mirror
o = bl_mean2osc([7000, 0.01, deg2rad(179.99), 0.3, 1.1, 0.4], bl_options('retrograde', 'mirror'));
fprintf('mirror   : osc = %s\n', mat2str(o, 10));
% 3) exactly circular and exactly equatorial: no 1/e, no 1/sin(i) in the generated functions
o = bl_mean2osc([7000, 0, 0, 0, 0, 0.4], bl_options());
fprintf('e = i = 0: osc = %s\n', mat2str(o, 10));
