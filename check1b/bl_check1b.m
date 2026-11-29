function ok = bl_check1b(source, do_ode)
%BL_CHECK1B  Check 1B (v01-08) of the BrouwerLyddane MATLAB package: a comprehensive check against independent
%   Python references, a numerical truth, and the package's own invariances, error IDs and warnings.
%
%   >> cd check1b                  % the folder check1b of the release
%   >> bl_check1b                 % all checks, sympy-generated coefficient functions
%   >> bl_check1b('maple')        % the same with the Maple-generated functions (after the Maple worksheets ran)
%
%   The folder check1b must sit next to the package folder BrouwerLyddane (same parent folder).
%   The package is not modified. Expected warnings are switched off while the check runs (and restored at the
%   end); C13 checks the warnings themselves, one by one, without printing them.
%   Output: one line per item (ID, what, value, tolerance, PASS/FAIL), a final verdict, and two files in this
%   folder: check1b_log_<source>_<date>.txt (everything printed) and check1b_results_<source>_<date>.csv (one row
%   per item), <source> = sympy or maple.
%
%   Items (success conditions in SUCCESS_CONDITIONS.md, same IDs):
%   C1  bl_mean2osc vs bl_numpy, an independent BL code (Orekit lineage), 1470 random states
%   C2  bl_mean2osc, Phipps T2 + mirror, inclination sweeps 55-75 and 105-125 deg, vs the Python mirror
%   C3  accuracy against a numerical truth, 10 orbits, 1 day: J2-J5, J2 only, J2/2 only (order of the theory)
%   C4  bl_osc2mean vs the Python mirror, two option sets, 860 random osculating states; round trip
%   C5  invariances and regularity: e = 0, i = 0, i = 180 deg, M + 2 pi k, rotation about z, mirror,
%       critical inclination (Phipps), Phipps = Brouwer away from the band, zero field
%   C6  input validation: every error identifier; onfail = 'flag'; MATLAB strings as options (MATLAB only)
%   C7  bl_secular_rates vs bl_numpy (independent); mirror symmetry of the rates
%   C8  bl_kepler on a dense grid up to e = 1 - 1e-6 and |M| = 1e6
%   C9  shapes and batches; bl_coe2rv vs Python; bl_rv2coe round trip
%   C10 bl_propagate consistency
%   C11 coefficient source switch (sympy / maple)
%   C12 timing (information only, no condition)
%   C13 warning identifiers: each warning fires when it must, and only then; once per call, with the row count
%   C14 bl_osc2mean on two hard grids: e up to 0.999, e up to 0.997 at perigee, i = 0..180 deg (v01-08)
%   C15 the tide option: zero-tide J2, nothing else changed, and the one-day effects given in bl_options (v01-08)
if nargin < 1 || isempty(source), source = 'sympy'; end
if nargin < 2, do_ode = true; end
here = fileparts(mfilename('fullpath'));
pkg = fullfile(fileparts(here), 'BrouwerLyddane');
if exist(fullfile(pkg, 'bl_mean2osc.m'), 'file') ~= 2
    error('bl_check1b:package', 'Package folder not found: %s (put check1b next to BrouwerLyddane).', pkg);
end
addpath(pkg);
nmp = numel(dir(fullfile(pkg, 'private', 'mp_*.m')));     % Maple-generated functions present (0 or 19)
if strcmp(source, 'maple') && nmp ~= 19
    error('bl_check1b:maple', '%d of the 19 Maple-generated functions mp_*.m found in %s: run the Maple worksheets first.', ...
          nmp, fullfile(pkg, 'private'));
end
V = fullfile(here, 'vectors');
c = fix(clock); stamp = sprintf('%04d-%02d-%02d_%02d%02d', c(1:5));
logf = fullfile(here, ['check1b_log_' source '_' stamp '.txt']);
if exist(logf, 'file'), delete(logf); end
diary(logf);
cleanDiary = onCleanup(@() diary('off'));
WID = {'BrouwerLyddane:nearCritical', 'BrouwerLyddane:nearRetrograde', 'BrouwerLyddane:perigee', ...
       'BrouwerLyddane:rowsFailed'};
ws0 = cell(size(WID));
for j = 1:numel(WID), ws0{j} = warning('off', WID{j}); end
cleanWarn = onCleanup(@() cellfun(@warning, ws0, 'UniformOutput', false));
rec('reset');
t_all = tic;

fprintf('BrouwerLyddane check 1B, %s\n', stamp);
fprintf('MATLAB/Octave version %s, %s\n', version, computer);
fprintf('package: %s\n', fileparts(which('bl_mean2osc')));
fprintf('coefficient functions: %s\n\n', source);
D = @(varargin) bl_options('source', source, varargin{:});
fprintf('%-6s %-92s %11s %11s  %s\n', 'ID', 'item', 'value', 'tolerance', 'result');

% ======================================================================== C1
X = rd(V, 'c1_independent.csv');
opt = D();
o = bl_mean2osc(X(:,1:6), opt);
chk('C1.1', sprintf('mean2osc vs bl_numpy (independent), brouwer/classical, %d states, rel. state', size(X,1)), ...
    statediff(o, X(:,7:12), opt.mu), 1e-12);
[r1, ~] = bl_coe2rv(o, opt.mu); [r2, ~] = bl_coe2rv(X(:,7:12), opt.mu);
chk('C1.2', 'same, max position difference [km] (|r| up to 95 000 km)', max(vecnorm(r1 - r2, 2, 2)), 1e-8);

% ======================================================================== C2
X = rd(V, 'c2_phipps_sweep.csv');
opt = D('critical', 'phipps', 'retrograde', 'mirror');
o = bl_mean2osc(X(:,1:6), opt);
chk('C2.1', sprintf('mean2osc phipps/mirror, i sweeps 55-75, 105-125 deg (%d states), rel. state', size(X,1)), ...
    statediff(o, X(:,7:12), opt.mu), 1e-12);
chk('C2.2', 'same, number of non-finite outputs', sum(~all(isfinite(o), 2)), 0);
% jump detector along each sweep (0.05 deg steps): |2nd difference of r| at a point over the median of its
% neighbours (k-6..k+6, without k-1..k+1). Smooth: about 1.1. A jump of 1e-5 |r| gives 2 to 7 here.
jmax = 0;
for blk = 0:3
    idx = blk*401 + (1:401);
    [r, ~] = bl_coe2rv(o(idx,:), opt.mu);
    jmax = max(jmax, roughness(r));
end
chk('C2.3', 'no jump along the sweeps (local 2nd-difference ratio; smooth = 1.1)', jmax, 1.5);

% ======================================================================== C3
T = rd(V, 'c3_truth.csv'); P = rd(V, 'c3_traj.csv');
names = {'LEO', 'SSO', 'LEOe', 'EQ', 'GNSS', 'GEO', 'GTO', 'MOL', 'TUN', 'HEO'};
d0 = bl_options();
sets = {[d0.J2 d0.J3 d0.J4 d0.J5], [d0.J2 0 0 0], [d0.J2/2 0 0 0]};
dpos = 0; derr = 0; dode = 0; ratio = zeros(10, 1); errM = zeros(10, 3);
fprintf('   C3 table: max position error over 1 day vs the numerical truth [m]\n');
fprintf('   %-5s %-8s %12s %12s %12s %8s\n', 'orbit', 'option', 'J2-J5', 'J2', 'J2/2', 'ratio');
for k = 1:10
    r0 = T(k, 6:8); v0 = T(k, 9:11);
    crit = 'brouwer'; if T(k, 5) == 1, crit = 'phipps'; end
    for s = 1:3
        J = sets{s};
        opt = D('J2', J(1), 'J3', J(2), 'J4', J(3), 'J5', J(4), 'critical', crit);
        rows = P(:,1) == k & P(:,2) == s;
        t = P(rows, 3); rt = P(rows, 4:6); rb = P(rows, 7:9);
        m0 = bl_osc2mean(bl_rv2coe(r0, v0, opt.mu), opt);
        [~, r] = bl_propagate(m0, t, opt);
        dpos = max(dpos, max(vecnorm(r - rb, 2, 2)));
        errM(k, s) = 1e3*max(vecnorm(r - rt, 2, 2));
        derr = max(derr, abs(errM(k, s) - T(k, 11 + s)));
        if do_ode
            ode = @(~, y) [y(4:6); accel(y(1:3), opt.mu, opt.re, J)];
            [~, Y] = ode113(ode, t, [r0 v0].', odeset('RelTol', 1e-13, 'AbsTol', 1e-12));
            dode = max(dode, max(vecnorm(Y(:,1:3) - rt, 2, 2)));
        end
    end
    ratio(k) = errM(k, 2)/errM(k, 3);
    fprintf('   %-5s %-8s %12.3f %12.3f %12.3f %8.3f\n', names{k}, crit, errM(k, :), ratio(k));
end
chk('C3.1', 'BL trajectories (osc2mean + propagate, 400 epochs, 30 runs) vs Python mirror [km]', dpos, 1e-6);
chk('C3.2', 'max position error vs truth, MATLAB minus Python value [m]', derr, 1e-3);
chk('C3.3', 'J2-halving ratio, max over the 10 orbits of |ratio - 4| (2nd-order truncation)', max(abs(ratio - 4)), 0.1);
if do_ode
    chk('C3.4', 'truth itself: MATLAB ode113 vs Python DOP853 (30 runs, 1 day) [km]', dode, 1e-5);
else
    fprintf('C3.4   skipped (ode113 integration switched off)\n');
end

% ======================================================================== C4
cases = {'phipps', 'mirror'; 'brouwer', 'classical'};
for q = 1:2
    X = rd(V, sprintf('c4_osc2mean_%s_%s.csv', cases{q, 1}, cases{q, 2}));
    opt = D('critical', cases{q, 1}, 'retrograde', cases{q, 2});
    [m, info] = bl_osc2mean(X(:,1:6), opt);
    tag = sprintf('%s/%s, %d states', cases{q, 1}, cases{q, 2}, size(X,1));
    chk(sprintf('C4.%d', 4*q-3), ['osc2mean vs Python mirror, ' tag ', rel. state'], statediff(m, X(:,7:12), opt.mu), 1e-11);
    chk(sprintf('C4.%d', 4*q-2), ['round trip osc -> mean -> osc, ' tag ', rel. state'], ...
        statediff(bl_mean2osc(m, opt), X(:,1:6), opt.mu), 1e-12);
    chk(sprintf('C4.%d', 4*q-1), ['iterations, maximum (' tag ')'], max(info.iterations), 15);
    chk(sprintf('C4.%d', 4*q), ['rows not converged to tol (status 2) (' tag ')'], sum(info.status == 2), 0);
    fprintf('       iterations mean %.2f, max %d; Python mirror max %d; |MATLAB - Python| max %d; status 1 rows: %d\n', ...
        mean(info.iterations), max(info.iterations), max(X(:,13)), max(abs(info.iterations - X(:,13))), sum(info.status == 1));
end

% ======================================================================== C5
opt = D(); optm = D('retrograde', 'mirror'); optp = D('critical', 'phipps');
base = [7000 0.02 0.9 0.3 1.1 0.4; 26600 0.7 1.2 2.0 4.0 3.0; 42164 0.001 0.1 5.0 0.2 1.0];
% C5.1-C5.3, C5.9, C5.10: continuity as a bounded difference quotient |r(x0 + h) - r(x0)| / (a h) at h = 1e-9
% and h = 1e-11 (the value is the slope, O(1)); a jump J would make it J/(a h), 100 times larger at the smaller h.
d = 0;
for k = 1:3
    m0 = base(k,:); m0(2) = 0; d = max(d, dquot(m0, 2, opt));
end
chk('C5.1', 'continuity at e = 0: max |dr|/(a de), de = 1e-9 and 1e-11', d, 5);
d = 0;
for k = 1:3
    m0 = base(k,:); m0(3) = 0; d = max(d, dquot(m0, 3, opt));
end
chk('C5.2', 'continuity at i = 0: max |dr|/(a di), di = 1e-9 and 1e-11', d, 5);
m0 = [7000 0 0 0.3 1.1 0.4];
chk('C5.3', 'continuity at e = i = 0 together: max |dr|/(a de), e and i moved together', dquot(m0, [2 3], opt), 5);
% C5.4 M + 2 pi k
d = 0; dM = 0;
for k = 1:3
    for nrev = [-5 -1 1 5]
        m1 = base(k,:); m1(6) = m1(6) + 2*pi*nrev;
        o0 = bl_mean2osc(base(k,:), opt); o1 = bl_mean2osc(m1, opt);
        d = max(d, posdiff(o0, o1, opt.mu)); dM = max(dM, abs(o1(6) - o0(6) - 2*pi*nrev));
    end
end
chk('C5.4', 'M -> M + 2 pi k (k = -5,-1,1,5): same position [km]', d, 1e-8);
chk('C5.5', 'M -> M + 2 pi k: output M shifted by exactly 2 pi k (revolution kept) [rad]', dM, 1e-12);
% C5.6 rotation about z (zonal field: raan shift = rotation of the osculating state)
d = 0;
for k = 1:3
    for dO = [0.7 -2.5 3.0]
        m1 = base(k,:); m1(4) = m1(4) + dO;
        [ra, va] = bl_coe2rv(bl_mean2osc(base(k,:), opt), opt.mu); [rb, vb] = bl_coe2rv(bl_mean2osc(m1, opt), opt.mu);
        Rz = [cos(dO) -sin(dO) 0; sin(dO) cos(dO) 0; 0 0 1];
        d = max(d, norm((Rz*ra.').' - rb));
    end
end
chk('C5.6', 'raan -> raan + d equals rotation by d about z [km]', d, 1e-8);
% C5.7 mirror vs classical for 95..170 deg: the zonal problem is symmetric, Lyddane's assembly is not, so the two
% branches must agree through first order and differ at O(J2^2): halving J2 (J3 = J4 = J5 = 0) divides the
% difference by 4. The size of the difference with J2-J5 is printed for information (largest near 180 deg).
d = 0; rng0 = 0; big = [0 0];
for ideg = 95:5:170
    for k = 1:3
        m1 = base(k,:); m1(3) = ideg*pi/180;
        if abs(1 - 5*cos(m1(3))^2) < 0.05, continue, end
        q = zeros(1, 2);
        for h = 1:2
            j2 = d0.J2/h;
            oc = D('J2', j2, 'J3', 0, 'J4', 0, 'J5', 0); om2 = D('J2', j2, 'J3', 0, 'J4', 0, 'J5', 0, 'retrograde', 'mirror');
            q(h) = posdiff(bl_mean2osc(m1, oc), bl_mean2osc(m1, om2), opt.mu);
        end
        d = max(d, abs(q(1)/q(2) - 4)); rng0 = rng0 + 1;
        dd = posdiff(bl_mean2osc(m1, opt), bl_mean2osc(m1, optm), opt.mu);
        if dd > big(1), big = [dd ideg]; end
    end
end
chk('C5.7', sprintf('mirror vs classical agree through 1st order (%d states, 95-170 deg): |ratio - 4|', rng0), d, 0.05);
fprintf('       (information) largest J2-J5 map difference mirror vs classical: %.3f km at i = %d deg\n', big);
% C5.8 i = 180 deg with mirror
d = 0; nf = 0;
for k = 1:3
    m0 = base(k,:); m0(3) = pi;
    o0 = bl_mean2osc(m0, optm); nf = nf + ~all(isfinite(o0));
    d = max(d, dquot(m0, -3, optm));
end
chk('C5.8', 'i = 180 deg exactly (mirror): non-finite outputs', nf, 0);
chk('C5.9', 'continuity at i = 180 deg (mirror): max |dr|/(a di), di = -1e-9 and -1e-11', d, 5);
% C5.10 critical inclinations with Phipps
ic = acos(1/sqrt(5)); d = 0; opc = D('critical', 'phipps', 'retrograde', 'mirror');
for icc = [ic, pi - ic]
    for k = 1:3
        m0 = base(k,:); m0(3) = icc;
        d = max([d, dquot(m0, 3, opc), dquot(m0, -3, opc)]);
    end
end
chk('C5.10', 'Phipps: continuity at the exact critical inclinations 63.43, 116.57 deg: max |dr|/(a di)', d, 5);
% C5.11 Phipps identical to Brouwer where T2 = 1/x in double precision (|1 - 5 cos^2 i| > 0.61)
d = 0;
for ideg = [0 10 30 50 55 75 90 105 125 150 170]
    for k = 1:3
        m1 = base(k,:); m1(3) = ideg*pi/180;
        d = max(d, max(abs(bl_mean2osc(m1, opt) - bl_mean2osc(m1, optp))));
    end
end
chk('C5.11', 'Phipps vs Brouwer away from the band (i < 55.4, 73.8-106.2, > 124.6 deg): max |d element|', d, 0);
% C5.12 weak-field limit, J3 = J4 = J5 = 0: osc - mean is linear in J2 (first-order theory); J2 = 1e-8 and 2e-8
q = zeros(3, 2);
for h = 1:2
    o = bl_mean2osc(base, D('J2', h*1e-8, 'J3', 0, 'J4', 0, 'J5', 0));
    [r1, ~] = bl_coe2rv(o, opt.mu); [r2, ~] = bl_coe2rv(base, opt.mu);
    q(:, h) = vecnorm(r1 - r2, 2, 2);
end
chk('C5.12', 'weak field (J2 = 1e-8, 2e-8, J3..J5 = 0): osc - mean linear in J2, |ratio - 2|', max(abs(q(:,2)./q(:,1) - 2)), 1e-4);

% ======================================================================== C6
ok6 = 0; n6 = 0;
E6 = {
 'BrouwerLyddane:size',      @() bl_mean2osc(ones(1,5));
 'BrouwerLyddane:nonfinite', @() bl_mean2osc([7000 NaN 1 0 0 0]);
 'BrouwerLyddane:a',         @() bl_mean2osc([-7000 0.01 1 0 0 0]);
 'BrouwerLyddane:e',         @() bl_mean2osc([7000 1 1 0 0 0]);
 'BrouwerLyddane:e',         @() bl_mean2osc([7000 -0.1 1 0 0 0]);
 'BrouwerLyddane:i',         @() bl_mean2osc([7000 0.01 4 0 0 0]);
 'BrouwerLyddane:i',         @() bl_mean2osc([7000 0.01 -0.1 0 0 0]);
 'BrouwerLyddane:critical',  @() bl_mean2osc([7000 0.01 acos(1/sqrt(5)) 0 0 0], D());
 'BrouwerLyddane:size',      @() bl_osc2mean(ones(1,7));
 'BrouwerLyddane:nonfinite', @() bl_osc2mean([7000 0.01 1 0 0 Inf]);
 'BrouwerLyddane:ellipse',   @() bl_osc2mean([7000 1.2 1 0 0 0]);
 'BrouwerLyddane:ellipse',   @() bl_osc2mean([-7000 0.1 1 0 0 0]);
 'BrouwerLyddane:i',         @() bl_osc2mean([7000 0.01 3.5 0 0 0]);
 'BrouwerLyddane:noconv',    @() bl_osc2mean([7000 0.01 1 0 0 0], D('maxit', 1));
 'BrouwerLyddane:size',      @() bl_propagate(ones(2,6), 0);
 'BrouwerLyddane:hyperbolic',@() bl_rv2coe([7000 0 0], [0 12 0], 398600.4415);
 'bl_options:unknown',       @() bl_options('foo', 1);
 'bl_options:args',          @() bl_options('critical');
 'bl_options:critical',      @() bl_options('critical', 'lyddane');
 'bl_options:retrograde',    @() bl_options('retrograde', 'flip');
 'bl_options:onfail',        @() bl_options('onfail', 'ignore');
 'bl_options:source',        @() bl_options('source', 'mathematica');
 'bl_kepler:e',              @() bl_kepler(1, 1);
 'bl_kepler:e',              @() bl_kepler(1, -0.1);
 'bl_kepler:size',           @() bl_kepler([1 2], [0.1 0.2 0.3])};
% options validated before use (package v01-02): J2 = 0 is outside the theory, constants must be positive and finite
if exist(fullfile(pkg, 'private', 'bl_check_options.m'), 'file') == 2
    oz = bl_options(); oz.J2 = 0; om = bl_options(); om.mu = -1; ot = bl_options(); ot.maxit = 2.5;
    E6 = [E6; {
     'bl_options:value',     @() bl_options('J2', 0);
     'bl_options:value',     @() bl_options('re', NaN);
     'bl_options:value',     @() bl_options('crit_tol', 1.5);
     'bl_options:value',     @() bl_mean2osc([7000 0.01 1 0 0 0], oz);
     'bl_options:value',     @() bl_osc2mean([7000 0.01 1 0 0 0], om);
     'bl_options:value',     @() bl_secular_rates([7000 0.01 1], oz);
     'bl_options:value',     @() bl_osc2mean([7000 0.01 1 0 0 0], ot);
     'bl_options:value',     @() bl_mean2osc([7000 0.01 1 0 0 0], rmfield(bl_options(), 'J5'))}];
end
% package v01-02 rc10: input class, retrograde above 179 deg (classical), output check, propagate times,
% degenerate states, mu, bl_kepler class/finite, misspelt field, tol, option names, tide
if exist(fullfile(pkg, 'private', 'bl_check_array.m'), 'file') == 2
    oc = bl_options(); oc.crit = 'phipps';                % misspelt field
    m0 = [6878.137 0.001 51.6*pi/180 0.3 1.1 0.4];
    E6 = [E6; {
     'BrouwerLyddane:class',      @() bl_mean2osc([7000 0.01 1 0 0 0] + 1i);
     'BrouwerLyddane:class',      @() bl_mean2osc('abcdef');
     'BrouwerLyddane:class',      @() bl_osc2mean({7000, 0.01, 1, 0, 0, 0});
     'BrouwerLyddane:size',       @() bl_mean2osc(ones(1, 6, 2));
     'BrouwerLyddane:retrograde', @() bl_mean2osc([7000 0.01 179.5*pi/180 0 0 0]);
     'BrouwerLyddane:retrograde', @() bl_mean2osc([7000 0.01 pi 0 0 0]);
     'BrouwerLyddane:retrograde', @() bl_osc2mean([7000 0.01 179.5*pi/180 0 0 0]);
     'BrouwerLyddane:output',     @() bl_mean2osc([1 0 0.9 0 0 0]);
     'BrouwerLyddane:critical',   @() bl_osc2mean([7000 0.01 acos(1/sqrt(5)) 0 0 0]);
     'BrouwerLyddane:e',          @() bl_secular_rates([7000 1.5 1]);
     'BrouwerLyddane:a',          @() bl_secular_rates([-7000 0.1 1]);
     'BrouwerLyddane:i',          @() bl_secular_rates([7000 0.1 98]);
     'BrouwerLyddane:size',       @() bl_secular_rates([7000 0.1]);
     'BrouwerLyddane:t',          @() bl_propagate(m0, NaN);
     'BrouwerLyddane:t',          @() bl_propagate(m0, [0 1i]);
     'BrouwerLyddane:degenerate', @() bl_rv2coe([0 0 0], [0 7 0]);
     'BrouwerLyddane:degenerate', @() bl_rv2coe([7000 0 0], [3 0 0]);
     'BrouwerLyddane:size',       @() bl_rv2coe([7000; 0; 0], [0; 7; 0]);
     'BrouwerLyddane:nonfinite',  @() bl_rv2coe([7000 NaN 0], [0 7 0]);
     'BrouwerLyddane:ellipse',    @() bl_coe2rv([7000 1.2 1 0 0 0]);
     'BrouwerLyddane:mu',         @() bl_coe2rv([7000 0.1 1 0 0 0], -1);
     'BrouwerLyddane:mu',         @() bl_rv2coe([7000 0 0], [0 7 0], 0);
     'bl_kepler:nonfinite',       @() bl_kepler(1, NaN);
     'bl_kepler:class',           @() bl_kepler(1 + 1i, 0.1);
     'bl_options:value',          @() bl_mean2osc(m0, oc);
     'bl_options:value',          @() bl_options('tol', 1e-3);
     'bl_options:args',           @() bl_options(1, 2);
     'bl_options:tide',           @() bl_options('tide', 'mean');
     'bl_options:tide',           @() bl_options('tide', 'zero', 'J2', 1e-3)}];
end
if nmp == 0
    E6(end+1, :) = {'bl_functions:missing', @() bl_mean2osc([7000 0.01 1 0 0 0], bl_options('source', 'maple'))};
end
for j = 1:size(E6, 1)
    n6 = n6 + 1; got = '';
    try
        E6{j, 2}();
    catch err
        got = err.identifier;
    end
    if strcmp(got, E6{j, 1}), ok6 = ok6 + 1;
    else, fprintf('       C6 mismatch: expected %s, got "%s" (case %d)\n', E6{j, 1}, got, j);
    end
end
chk('C6.1', sprintf('invalid inputs raise the documented error identifier (%d cases): mismatches', n6), n6 - ok6, 0);
% onfail = 'flag'
good = [7000 0.01 1 0.3 1.1 0.4; 26600 0.7 1.2 0.3 1.1 0.4];
bad = [good(1,:); 7000 1.5 1 0 0 0; good(2,:)];
[mg, ig] = bl_osc2mean(good, D());
[mb, ib] = bl_osc2mean(bad, D('onfail', 'flag'));
f1 = all(isnan(mb(2,:))) && ib.status(2) == 2 && ~isempty(ib.message{2});
f2 = isequal(mb([1 3],:), mg) && isequal(ib.iterations([1 3]), ig.iterations);
chk('C6.2', 'onfail = flag: bad row NaN, status 2, message set (1 = no)', double(~f1), 0);
chk('C6.3', 'onfail = flag: the other rows identical to a clean call (1 = no)', double(~f2), 0);
% MATLAB strings ("phipps") as option names and values, and as fields of an edited structure (MATLAB only)
if exist('string') == 0 %#ok<EXIST>
    fprintf('C6.4   skipped: this interpreter has no string class (GNU Octave)\n');
else
    s1 = bl_options(string('critical'), string('phipps'), string('retrograde'), string('mirror'), ...
                    string('tide'), string('zero'), 'source', string(source));
    c1 = bl_options('critical', 'phipps', 'retrograde', 'mirror', 'tide', 'zero', 'source', source);
    e1 = c1; e1.critical = string('phipps'); e1.retrograde = string('mirror'); e1.onfail = string('flag');
    x = [7000 0.1 1.1 0.3 1.1 0.4; 26600 0.7 2.0 0.3 1.1 0.4];
    f4 = isequal(s1, c1) && isequal(bl_mean2osc(x, e1), bl_mean2osc(x, c1)) && ...
         isequal(bl_osc2mean(x, e1), bl_osc2mean(x, c1));
    chk('C6.4', 'MATLAB strings as option names, values and edited fields: same results (1 = no)', double(~f4), 0);
end

% ======================================================================== C7
X = rd(V, 'c7_rates.csv');
opt = D();
R = bl_secular_rates(X(:,1:3), opt);
n0 = sqrt(opt.mu ./ X(:,1).^3);
chk('C7.1', sprintf('secular rates vs bl_numpy (independent), %d states: max |d rate| / n0', size(X,1)), ...
    max(max(abs(R - X(:,4:6)) ./ n0)), 1e-14);
chk('C7.2', 'dargp/dt, draan/dt relative to the larger of the two in each row (pure perturbation rates)', ...
    max(max(abs(R(:,2:3) - X(:,5:6)), [], 2) ./ max(abs(X(:,5:6)), [], 2)), 1e-12);
ret = X(:,3) > pi/2;
Rm = bl_secular_rates(X(ret,1:3), D('retrograde', 'mirror'));
chk('C7.3', 'rates, mirror vs classical for i > 90 deg: max |d rate| / n0', max(max(abs(Rm - R(ret,:)) ./ n0(ret))), 1e-15);
R6 = bl_secular_rates([X(:,1:3) zeros(size(X,1), 3)], opt);
chk('C7.4', 'rates from N-by-6 input identical to N-by-3 input', double(~isequal(R6, R)), 0);

% ======================================================================== C8
ee = [0 1e-12 1e-6 0.01 0.1 0.3 0.5 0.7 0.9 0.99 0.999 0.9999 0.99999 0.999999];
MM = [linspace(-pi, pi, 4001), -1e-300, 1e-300, -1e-10, 1e-10, 2*pi, -2*pi, 1e3, -1e3, 1e6, -1e6];
[Mg, eg] = ndgrid(MM, ee);
Eg = bl_kepler(Mg, eg);
res = abs(Eg - eg.*sin(Eg) - Mg) ./ max(1, abs(Mg));
chk('C8.1', sprintf('Kepler residual |E - e sin E - M|/max(1,|M|), %d (M,e) pairs', numel(Mg)), max(res(:)), 8*eps);
chk('C8.2', 'E(M = 0) = 0 exactly for every e', max(abs(bl_kepler(zeros(size(ee)), ee))), 0);
small = abs(Mg) < pi;
Eneg = bl_kepler(-Mg(small), eg(small));
chk('C8.3', 'odd symmetry E(-M) = -E(M), |M| < pi [rad]', max(abs(Eneg + Eg(small))), 4*eps);
dE = diff(Eg(1:4001, :), 1, 1);
chk('C8.4', 'E increasing in M on [-pi, pi] for every e: violations', sum(dE(:) <= 0), 0);
E1 = bl_kepler(MM(1:4001) + 2*pi*7, 0.5); E0 = bl_kepler(MM(1:4001), 0.5);
chk('C8.5', 'revolution count kept: E(M + 14 pi) - E(M) - 14 pi [rad]', max(abs(E1 - E0 - 14*pi)), 64*eps);

% ======================================================================== C9
opt = D('critical', 'phipps', 'retrograde', 'mirror');
X = rd(V, 'c1_independent.csv'); m = X(1:200, 1:6);
ob = bl_mean2osc(m, opt); orow = zeros(size(m));
for k = 1:size(m, 1), orow(k,:) = bl_mean2osc(m(k,:), opt); end
chk('C9.1', 'mean2osc: batch (200 rows) identical to row by row', double(~isequal(ob, orow)), 0);
mb = bl_osc2mean(ob(1:50,:), opt); mrow = zeros(50, 6);
for k = 1:50, mrow(k,:) = bl_osc2mean(ob(k,:), opt); end
chk('C9.2', 'osc2mean: batch (50 rows) identical to row by row', double(~isequal(mb, mrow)), 0);
X = rd(V, 'c9_coe2rv.csv');
[r, v] = bl_coe2rv(X(:,1:6), 398600.4415);
chk('C9.3', sprintf('bl_coe2rv vs Python (%d states, e = 0..0.99, i = 0..pi, |M| < 20): rel. state', size(X,1)), ...
    max(vecnorm([r - X(:,7:9), (v - X(:,10:12)).*vecnorm(X(:,7:9),2,2)./vecnorm(X(:,10:12),2,2)], 2, 2) ./ vecnorm(X(:,7:9),2,2)), 1e-13);
ok9 = X(:,2) > 0 & X(:,3) > 0 & X(:,3) < pi;
k2 = bl_rv2coe(r(ok9,:), v(ok9,:), 398600.4415);
[r2, v2] = bl_coe2rv(k2, 398600.4415);
chk('C9.4', 'bl_rv2coe then bl_coe2rv returns the state (non-degenerate rows): rel. state', ...
    max(vecnorm([r2 - r(ok9,:), (v2 - v(ok9,:)).*vecnorm(r(ok9,:),2,2)./vecnorm(v(ok9,:),2,2)], 2, 2) ./ vecnorm(r(ok9,:),2,2)), 1e-12);
k3 = bl_rv2coe(r(~ok9,:), v(~ok9,:), 398600.4415);
[r3, v3] = bl_coe2rv(k3, 398600.4415);
chk('C9.5', 'same for e = 0 or i = 0, pi rows (angles undefined, state must still return): rel. state', ...
    max(vecnorm([r3 - r(~ok9,:), (v3 - v(~ok9,:)).*vecnorm(r(~ok9,:),2,2)./vecnorm(v(~ok9,:),2,2)], 2, 2) ./ vecnorm(r(~ok9,:),2,2)), 1e-12);
[o1, r1, v1] = bl_propagate(m(1,:), (0:10)*600, opt);
[o2, r2, v2] = bl_propagate(m(1,:), ((0:10)*600).', opt);
chk('C9.6', 'bl_propagate: sizes 11x6, 11x3, 11x3 for row and column t, same values (1 = no)', ...
    double(~(isequal(size(o1), [11 6]) && isequal(size(r1), [11 3]) && isequal(size(v1), [11 3]) && ...
    isequal(o1, o2) && isequal(r1, r2) && isequal(v1, v2))), 0);

% ======================================================================== C10
opt = D('critical', 'phipps', 'retrograde', 'mirror');
m0 = [26600 0.74 63.4*pi/180 0.3 1.1 0.4]; t = linspace(0, 10*86400, 101).';
[o, r, v] = bl_propagate(m0, t, opt);
chk('C10.1', 'propagate at t = 0 identical to mean2osc(mean0)', double(~isequal(o(1,:), bl_mean2osc(m0, opt))), 0);
rt = bl_secular_rates(m0, opt);
mm = repmat(m0, numel(t), 1); mm(:,6) = mm(:,6) + rt(1)*t; mm(:,5) = mm(:,5) + rt(2)*t; mm(:,4) = mm(:,4) + rt(3)*t;
chk('C10.2', 'propagate identical to mean2osc(mean0 + rates*t), 101 epochs over 10 days', double(~isequal(o, bl_mean2osc(mm, opt))), 0);
[rr, vv] = bl_coe2rv(o, opt.mu);
chk('C10.3', 'r, v returned by propagate identical to bl_coe2rv(osc)', double(~(isequal(r, rr) && isequal(v, vv))), 0);
[o, r] = bl_propagate(m0, 1000*86400, opt);
chk('C10.4', 'propagate 1000 days: finite (1 = no)', double(~all(isfinite([o r]))), 0);

% ======================================================================== C11
X = rd(V, 'c2_phipps_sweep.csv');
os = bl_options('source', 'sympy', 'critical', 'phipps', 'retrograde', 'mirror');
a1 = bl_mean2osc(X(:,1:6), os);
Y = rd(V, 'c1_independent.csv');
b1 = bl_mean2osc(Y(:,1:6), bl_options('source', 'sympy'));
if nmp == 19
    a2 = bl_mean2osc(X(:,1:6), bl_options('source', 'maple', 'critical', 'phipps', 'retrograde', 'mirror'));
    chk('C11.1', 'Maple vs sympy functions, phipps/mirror, 1604 states through the critical band: rel. state', ...
        statediff(a2, a1, d0.mu), 1e-10);
    b2 = bl_mean2osc(Y(:,1:6), bl_options('source', 'maple'));
    chk('C11.2', sprintf('Maple vs sympy functions, brouwer/classical, %d states: rel. state', size(Y, 1)), ...
        statediff(b2, b1, d0.mu), 1e-10);
elseif nmp == 0
    a2 = bl_mean2osc(X(:,1:6), bl_options('source', 'auto', 'critical', 'phipps', 'retrograde', 'mirror'));
    chk('C11.1', 'no Maple functions present: source auto identical to sympy, phipps/mirror (1 = no)', double(~isequal(a1, a2)), 0);
    b2 = bl_mean2osc(Y(:,1:6), bl_options('source', 'auto'));
    chk('C11.2', 'no Maple functions present: source auto identical to sympy, brouwer/classical (1 = no)', double(~isequal(b1, b2)), 0);
else
    chk('C11.1', sprintf('Maple-generated set incomplete: %d of 19 mp_*.m files (1 = yes)', nmp), 1, 0);
    s0 = warning('off', 'BrouwerLyddane:incompleteMaple');
    b2 = bl_mean2osc(Y(:,1:6), bl_options('source', 'auto'));
    warning(s0);
    chk('C11.2', 'incomplete Maple set: source auto falls back to sympy (1 = no)', double(~isequal(b1, b2)), 0);
end

% ======================================================================== C12
opt = D(); X = rd(V, 'c1_independent.csv'); m = X(1:500, 1:6);
tic; bl_mean2osc(m, opt); t1 = toc/500;
tic; bl_osc2mean(bl_mean2osc(m(1:100,:), opt), opt); t2 = toc/100;
fprintf('C12    timing (information): mean2osc %.1f us per state, osc2mean %.1f us per state\n', 1e6*t1, 1e6*t2);

% ======================================================================== C13
W = {
 'BrouwerLyddane:nearCritical',   @() bl_mean2osc([7000 0.01 62*pi/180 0 0 0], D()),                         1;
 'BrouwerLyddane:nearCritical',   @() bl_mean2osc([7000 0.01 62*pi/180 0 0 0], D('critical', 'phipps')),     0;
 'BrouwerLyddane:nearCritical',   @() bl_mean2osc([7000 0.01 50*pi/180 0 0 0], D()),                         0;
 'BrouwerLyddane:nearCritical',   @() bl_mean2osc([7000 0.01 118*pi/180 0 0 0], D()),                        1;
 'BrouwerLyddane:nearRetrograde', @() bl_mean2osc([7000 0.01 176*pi/180 0 0 0], D()),                        1;
 'BrouwerLyddane:nearRetrograde', @() bl_mean2osc([7000 0.01 176*pi/180 0 0 0], D('retrograde', 'mirror')),  0;
 'BrouwerLyddane:nearRetrograde', @() bl_mean2osc([7000 0.01 174*pi/180 0 0 0], D()),                        0;
 'BrouwerLyddane:perigee',        @() bl_mean2osc([7000 0.1 1 0 0 0], D()),                                  1;
 'BrouwerLyddane:perigee',        @() bl_mean2osc([7000 0.05 1 0 0 0], D()),                                 0;
 'BrouwerLyddane:rowsFailed',     @() bl_osc2mean([7000 0.01 1 0 0 0; 7000 1.5 1 0 0 0], D('onfail', 'flag')), 1;
 'BrouwerLyddane:rowsFailed',     @() bl_osc2mean([7000 0.01 1 0 0 0; 7000 0.02 1 0 0 0], D('onfail', 'flag')), 0;
 'BrouwerLyddane:nearCritical',   @() bl_osc2mean([7000 0.01 62*pi/180 0 0 0], D()),                         1;
 'BrouwerLyddane:nearCritical',   @() bl_propagate([7000 0.01 62*pi/180 0 0 0], [0 60 120], D()),            1};
bad13 = 0;
for j = 1:size(W, 1)
    fired = fires(W{j, 1}, W{j, 2});
    if fired ~= W{j, 3}
        bad13 = bad13 + 1;
        fprintf('       C13 case %d: %s expected %d, fired %d\n', j, W{j, 1}, W{j, 3}, fired);
    end
end
chk('C13.1', sprintf('warnings fire when expected and only then (%d cases): mismatches', size(W, 1)), bad13, 0);
% each warning is issued once per call (not once per row), with the number of rows and the first row
low = repmat([6500 0.03 1 0.3 1.1 0.4], 50, 1);
sw = warning('off', 'BrouwerLyddane:perigee'); olow = bl_mean2osc(low, D()); warning(sw);
W2 = {'BrouwerLyddane:perigee',        'mean perigee at or below', @() bl_mean2osc(low, D());
      'BrouwerLyddane:perigee',        'mean perigee at or below', @() bl_osc2mean(olow, D());
      'BrouwerLyddane:perigee',        'mean perigee at or below', @() bl_propagate(low(1,:), linspace(0, 6000, 50), D());
      'BrouwerLyddane:nearCritical',   '< 0.2 (60.7',              @() bl_mean2osc(repmat([7000 0.01 62*pi/180 0 0 0], 50, 1), D());
      'BrouwerLyddane:nearRetrograde', 'above 175 deg',            @() bl_mean2osc(repmat([7000 0.01 176*pi/180 0 0 0], 50, 1), D());
      'BrouwerLyddane:rowsFailed',     '50 rows not solved',       @() bl_osc2mean(repmat([7000 1.5 1 0 0 0], 50, 1), D('onfail', 'flag'))};
bad13 = 0;
for j = 1:size(W2, 1)
    [n, msg] = nwarn(W2{j, 1}, W2{j, 2}, W2{j, 3});
    want = '50 of 50 rows'; if strcmp(W2{j, 1}, 'BrouwerLyddane:rowsFailed'), want = '50 of 50 rows not solved'; end
    if n ~= 1 || isempty(strfind(msg, want)) %#ok<STREMP>
        bad13 = bad13 + 1;
        fprintf('       C13.2 case %d: %s issued %d times, last message "%s"\n', j, W2{j, 1}, n, msg);
    end
end
chk('C13.2', sprintf('each warning once per call, with the row count (%d calls of 50 rows): mismatches', size(W2, 1)), bad13, 0);

% ======================================================================== C14
% bl_osc2mean on two hard grids (v01-08). G1: perigee 6678 km, e = 0..0.999 (15 values), i = 0..180 deg (16 values,
% through the critical band and up to 180), 8 angle sets: 1920 states. G2: e = 0.95..0.997 at perigee radii 6700,
% 7000, 8000 km and M near 0 (at or just past perigee), i = 0..180 deg in 10 deg steps: 1596 states.
% Round-trip measure: |r(mean2osc(osc2mean(osc))) - r(osc)| / (a eps/(1 - e)), the round-off scale of the map.
op = D('critical', 'phipps', 'retrograde', 'mirror', 'onfail', 'flag');
rp = 6678.137; G1 = [];
for e = [0 1e-4 0.01 0.1 0.3 0.5 0.7 0.8 0.9 0.95 0.97 0.98 0.99 0.995 0.999]
    for ideg = [0 10 28.5 51.6 60 62 65 70 90 98 110 120 150 170 178 180]
        for k = 1:8, G1(end+1, :) = [rp/(1 - e) e ideg*pi/180 0.3 2*pi*k/8 2*pi*(k-1)/8 + 0.1]; end %#ok<AGROW>
    end
end
G2 = [];
for e = [0.95 0.97 0.98 0.99 0.993 0.995 0.997]
    for ideg = 0:10:180
        for M = [0 1e-3 -1e-2 0.05]
            for rq = [6700 7000 8000], G2(end+1, :) = [rq/(1 - e) e ideg*pi/180 0.3 1.1 M]; end %#ok<AGROW>
        end
    end
end
[m1, i1] = bl_osc2mean(G1, op); [m2, i2] = bl_osc2mean(G2, op);
q1 = roundtrip(G1, m1, op); q2 = roundtrip(G2, m2, op);
fprintf('       G1: status 0/1/2 %d/%d/%d, iterations max %d; G2: status 0/1/2 %d/%d/%d, iterations max %d\n', ...
    sum(i1.status == 0), sum(i1.status == 1), sum(i1.status == 2), max(i1.iterations), ...
    sum(i2.status == 0), sum(i2.status == 1), sum(i2.status == 2), max(i2.iterations));
chk('C14.1', 'osc2mean phipps/mirror, grids G1 (1920) and G2 (1596 states, e to 0.997 at perigee): rows not solved', ...
    sum(i1.status == 2) + sum(i2.status == 2), 0);
chk('C14.2', 'same, round trip |dr| / (a eps/(1 - e)), max over both grids', max([q1; q2]), 1e3);
% default options (brouwer, classical): rows may fail only where the documentation says: near 180 deg on the
% classical branch (osculating i above 175 deg) or inside the critical band (none of the G1 inclinations is)
[~, i3] = bl_osc2mean(G1, D('onfail', 'flag'));
bad = i3.status == 2 & ~(G1(:, 3) > 175*pi/180);
fprintf('       G1 with the default options: %d rows not solved, all with osculating i above 175 deg: %d\n', ...
    sum(i3.status == 2), sum(i3.status == 2 & G1(:, 3) > 175*pi/180));
chk('C14.3', 'osc2mean default options, G1: rows not solved outside the documented region (i > 175 deg)', sum(bad), 0);

% ======================================================================== C15
% tide = 'zero': J2 from Cbar_20 + dC20 (IERS Conventions 2010, 6.2.2: dC20 = -4.1736e-9 for EGM2008), nothing else
% changed; and the one-day effects quoted in bl_options (same mean elements, both J2 values)
of = D(); oz = D('tide', 'zero');
chk('C15.1', 'tide zero: J2(zero) - J2(free) - sqrt(5)*4.1736e-9 (IERS 2010 difference) [-]', ...
    abs((oz.J2 - of.J2) - sqrt(5)*4.1736e-9), 1e-18);
oz2 = oz; oz2.J2 = of.J2;
chk('C15.2', 'tide zero: every other field identical to the default (1 = no)', double(~isequal(oz2, of)), 0);
orb = {'LEO', [6878.137 0.001 51.6], 3.964; 'SSO', [7078.137 0.001 98.2], 6.878; 'LEOe', [7378.137 0.05 40], 6.012;
       'GNSS', [26560 0.01 55], 0.051; 'GTO', [24396 0.7283 7], 2.979; 'GEO', [42164 0.0002 0.05], 0.171};
t = linspace(0, 86400, 1441).'; dev = 0;
fprintf('   C15 table: |r(free) - r(zero)| after 1 day at equal mean elements [m] (bl_options: 4-7 m LEO, 0.05 GNSS, 0.17 GEO)\n');
for k = 1:size(orb, 1)
    m0 = [orb{k, 2}(1:2) orb{k, 2}(3)*pi/180 0.3 1.1 0.4];
    [~, r1] = bl_propagate(m0, t, of); [~, r2] = bl_propagate(m0, t, oz);
    d = 1e3*norm(r1(end, :) - r2(end, :));
    dev = max(dev, abs(d/orb{k, 3} - 1));
    fprintf('   %-5s %8.3f   (documented %6.3f)\n', orb{k, 1}, d, orb{k, 3});
end
chk('C15.3', 'tide zero: one-day effects equal the documented values (6 orbits): max relative deviation', dev, 0.01);

% ======================================================================== verdict
R = rec('get');
np = sum([R.pass]); nt = numel(R);
fprintf('\n%d of %d items passed, %.0f s.  ', np, nt, toc(t_all));
ok = np == nt;
if ok, fprintf('CHECK 1B PASSED\n'); else, fprintf('CHECK 1B FAILED: %s\n', strjoin({R(~[R.pass]).id}, ', ')); end
csvf = fullfile(here, ['check1b_results_' source '_' stamp '.csv']);
fid = fopen(csvf, 'w');
fprintf(fid, 'id,item,value,tolerance,pass\n');
for j = 1:nt
    fprintf(fid, '%s,"%s",%.6e,%.1e,%d\n', R(j).id, strrep(R(j).name, '"', ''''), R(j).val, R(j).tol, R(j).pass);
end
fclose(fid);
fprintf('log: %s\nresults: %s\n', logf, csvf);
end

% ------------------------------------------------------------------------ helpers
function X = rd(V, name)
X = readmatrix(fullfile(V, name));
end

function chk(id, name, val, tol)
pass = isfinite(val) && val <= tol;
if pass, s = 'PASS'; else, s = 'FAIL'; end
fprintf('%-6s %-92s %11.3e %11.1e  %s\n', id, name, val, tol, s);
rec('add', struct('id', id, 'name', name, 'val', val, 'tol', tol, 'pass', pass));
end

function out = rec(cmd, item)
persistent L
switch cmd
    case 'reset', L = struct('id', {}, 'name', {}, 'val', {}, 'tol', {}, 'pass', {});
    case 'add', L(end+1) = item;
end
out = L;
end

function d = statediff(k1, k2, mu)
% max over rows of |x1 - x2|/|x2| with x = [r, v*|r|/|v|] (Cartesian: no undefined angles at e = 0, i = 0, 180 deg)
[r1, v1] = bl_coe2rv(k1, mu); [r2, v2] = bl_coe2rv(k2, mu);
s = vecnorm(r2, 2, 2)./vecnorm(v2, 2, 2);
d = max(vecnorm([r1 - r2, (v1 - v2).*s], 2, 2)./vecnorm(r2, 2, 2));
end

function d = posdiff(k1, k2, mu)
[r1, ~] = bl_coe2rv(k1, mu); [r2, ~] = bl_coe2rv(k2, mu);
d = max(vecnorm(r1 - r2, 2, 2));
end

function q = dquot(m0, comp, opt)
% max over h = 1e-9, 1e-11 of |r(m0 + h e_comp) - r(m0)| / (a h); comp < 0 steps downwards; several comps move together
sg = sign(comp(1)); comp = abs(comp); q = 0;
[r0, ~] = bl_coe2rv(bl_mean2osc(m0, opt), opt.mu);
for h = [1e-9 1e-11]
    m1 = m0; m1(comp) = m1(comp) + sg*h;
    [r1, ~] = bl_coe2rv(bl_mean2osc(m1, opt), opt.mu);
    q = max(q, norm(r1 - r0)/(m0(1)*h));
end
end

function rho = roughness(r)
% max over points of |2nd difference| / median of the neighbours' (k-6..k+6 without k-1..k+1)
d2 = vecnorm(r(1:end-2,:) - 2*r(2:end-1,:) + r(3:end,:), 2, 2);
n = numel(d2); rho = 0;
for k = 1:n
    nb = [d2(max(1, k-6):k-2); d2(k+2:min(n, k+6))];
    rho = max(rho, d2(k)/median(nb));
end
end

function q = roundtrip(X, m, opt)
% |r(mean2osc(m)) - r(X)| / (a eps/(1 - e)) per solved row (NaN rows give 0: they are counted elsewhere)
q = zeros(size(X, 1), 1); k = all(isfinite(m), 2);
[r1, ~] = bl_coe2rv(bl_mean2osc(m(k, :), opt), opt.mu); [r2, ~] = bl_coe2rv(X(k, :), opt.mu);
q(k) = vecnorm(r1 - r2, 2, 2)./(X(k, 1)*eps./(1 - X(k, 2)));
end

function [n, msg] = nwarn(id, key, fun)
% number of times the warning id is issued by fun() (its text is captured, not printed), and its last message
st = warning('query', id); warning('on', id); lastwarn('', '');
txt = evalc('fun();');
[msg, got] = lastwarn;
warning(st.state, id);
n = numel(strfind(txt, key)); %#ok<STREMP>
if ~strcmp(got, id), msg = ''; end
end

function f = fires(id, fun)
% 1 if fun() issues the warning id (the warning is enabled only here; its text is captured, not printed)
st = warning('query', id);
warning('on', id);
lastwarn('', '');
try
    evalc('fun();');
catch
end
[~, got] = lastwarn;
warning(st.state, id);
f = double(strcmp(got, id));
end

function acc = accel(x, mu, re, J)
% zonal J2..J5 acceleration (km/s^2); J = [J2 J3 J4 J5]; potential P = +(mu/r) sum Jn (Re/r)^n Pn(z/r)
r = norm(x); u = x(3)/r; acc = -mu*x/r^3;
P  = {@(u) 0.5*(3*u^2-1), @(u) 0.5*(5*u^3-3*u), @(u) (35*u^4-30*u^2+3)/8, @(u) (63*u^5-70*u^3+15*u)/8};
dP = {@(u) 3*u, @(u) 0.5*(15*u^2-3), @(u) (140*u^3-60*u)/8, @(u) (315*u^4-210*u^2+15)/8};
for n = 2:5
    Jn = J(n-1); if Jn == 0, continue, end
    k = mu*Jn*re^n/r^(n+1); dk = -(n+1)*k/r;
    gu = -(u/r)*x/r; gu(3) = gu(3) + 1/r;
    acc = acc - (P{n-1}(u)*dk*x/r + k*dP{n-1}(u)*gu);
end
end
