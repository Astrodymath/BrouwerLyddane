function ok = run_tests()
%RUN_TESTS  Tests of the BrouwerLyddane package (MATLAB, no toolbox; tested in R2026b, and in GNU Octave 8.4 with
%   the two shims of tests/octave). Run from this folder:
%   >> cd tests; run_tests
%   T1  bl_kepler against the reference vectors (Python mirror, same algorithm)
%   T2  bl_mean2osc against the reference vectors, 4 option sets (critical x retrograde), 300 states each
%   T3  bl_osc2mean against the reference vectors and the round trip mean -> osc -> mean
%   T4  bl_secular_rates against the reference vectors
%   T5  regularity: e = 0, i = 0 exactly; mirror continuity at i = 90 deg
%   T6  Maple-generated (mp_*) against sympy-generated (sy_*) coefficient functions, if mp_* exist
%   T7  order test and regression value against a numerical integration (ode113): the J2-halving ratio of a
%       J2-only field (it checks the short-period terms and the first-order rates, not the long-period terms or
%       the second-order rates) and the GNSS one-day error against the Python mirror's own value. The physics
%       tests of the long-period terms are check 1B (C3) and check 2 (P1.3, P2.6)
%   T8  floating-point accuracy against 30-digit references of the symbolic derivation (vectors/ref30_*.csv, written
%       by sympy/sy_7_assembly.py and recomputed independently by maple/BL_7_assembly.mpl): constants, Kepler,
%       coe2rv, secular rates, Phipps T2, the 19 generated coefficient functions (sy_* and, if present, mp_*),
%       mean2osc (4 option sets) and osc2mean. All reference inputs are exact doubles, so every difference is the
%       package's own rounding error; the tolerances are small multiples of eps (see tests/README_tests.md).
%   T9  constants against the EGM2008 file excerpt in ../data; the tide option of bl_options ('free' default,
%       'zero' changes J2 only, misuse is an error)
%   T10 interface and robustness: MATLAB strings as options (MATLAB only), every error identifier of the input
%       checks, integer input, warnings once per call, onfail = 'flag' never hides an installation error,
%       osc2mean at e up to 0.997 near perigee, and independence from the split of an undefined angle
here = fileparts(mfilename('fullpath')); addpath(fileparts(here));
V = fullfile(here, 'vectors'); ok = true;
say = @(varargin) fprintf([varargin{1} '\n'], varargin{2:end});

% ---------------------------------------------------------------- T1
K = readmatrix(fullfile(V, 'kepler.csv'));
E = bl_kepler(K(:,1), K(:,2));
d = max(abs(E - K(:,3)) ./ max(1, abs(K(:,3))));
ok = check(ok, 'T1 Kepler (Mikkola + Halley) vs reference', d, 4*eps);
r = abs(E - K(:,2).*sin(E) - K(:,1)) ./ max(1, abs(K(:,1)));
ok = check(ok, 'T1 Kepler residual |E - e sin E - M| / max(1,|M|)', max(r), 8*eps);

% ---------------------------------------------------------------- T2
% T2 deliberately includes states near the critical inclination and above 175 deg, where bl_mean2osc warns on every
% call. Those expected warnings are switched off here (each identifier's own state is restored after T2).
wid = {'BrouwerLyddane:nearCritical', 'BrouwerLyddane:nearRetrograde', 'BrouwerLyddane:perigee'};
ws = cell(size(wid));
for j = 1:numel(wid), ws{j} = warning('off', wid{j}); end
for crit = {'brouwer', 'phipps'}
    for retro = {'classical', 'mirror'}
        X = readmatrix(fullfile(V, sprintf('mean2osc_%s_%s.csv', crit{1}, retro{1})));
        opt = bl_options('critical', crit{1}, 'retrograde', retro{1}, 'source', 'sympy');
        valid = X(:,13) == 1; m = X(valid, 1:6); oref = X(valid, 7:12);
        o = zeros(size(m));
        for k = 1:size(m,1), o(k,:) = bl_mean2osc(m(k,:), opt); end
        d = statediff(o, oref, opt.mu);
        ok = check(ok, sprintf('T2 mean2osc %-7s %-9s (%d states), max rel. state diff', crit{1}, retro{1}, sum(valid)), ...
                   d, 1e-12);
    end
end
for j = 1:numel(ws), warning(ws{j}); end
say('   (T2: the expected near-critical and near-180 deg warnings were switched off during T2)');

% ---------------------------------------------------------------- T3
opt = bl_options('critical', 'phipps', 'retrograde', 'mirror', 'source', 'sympy');
X = readmatrix(fullfile(V, 'osc2mean_phipps_mirror.csv'));
[m, info] = bl_osc2mean(X(:,1:6), opt);
ok = check(ok, 'T3 osc2mean vs reference (120 states), max rel. state diff', statediff(m, X(:,7:12), opt.mu), 1e-12);
o2 = bl_mean2osc(m, opt);
ok = check(ok, 'T3 round trip osc -> mean -> osc, max rel. state diff', statediff(o2, X(:,1:6), opt.mu), 1e-12);
say('   iterations: max %d, mean %.1f', max(info.iterations), mean(info.iterations));

% ---------------------------------------------------------------- T4
X = readmatrix(fullfile(V, 'rates_phipps_mirror.csv'));
R = bl_secular_rates(X(:,1:6), opt);
ok = check(ok, 'T4 secular rates vs reference (relative)', max(max(abs(R - X(:,7:9))./max(abs(X(:,7:9)),1e-30))), 1e-12);

% ---------------------------------------------------------------- T5
o = bl_mean2osc([7000 0 0 0.3 1.1 0.4], bl_options('source','sympy'));
ok = check(ok, 'T5 e = 0 and i = 0 exactly: all outputs finite (1 = yes)', double(~all(isfinite(o))), 0);
o = bl_mean2osc([7000 0 1.2 0.3 1.1 0.4], bl_options('source','sympy'));
ok = check(ok, 'T5 e = 0 exactly, i = 1.2: finite (1 = yes)', double(~all(isfinite(o))), 0);
om = bl_options('retrograde', 'mirror', 'source', 'sympy'); oc = bl_options('source', 'sympy');
d = 0;
for x = [-1e-9 1e-9]
    m = [7500 0.01 pi/2 + x 0.3 1.1 0.4];
    [r1, ~] = bl_coe2rv(bl_mean2osc(m, om), om.mu); [r2, ~] = bl_coe2rv(bl_mean2osc(m, oc), oc.mu);
    d = max(d, norm(r1 - r2));
end
ok = check(ok, 'T5 mirror vs classical at i = 90 deg +- 1e-9 rad: |dr| [km]', d, 1e-6);

% ---------------------------------------------------------------- T6
pv = fullfile(fileparts(here), 'private');
nmp = numel(dir(fullfile(pv, 'mp_*.m')));
if nmp > 0 && nmp ~= 19
    ok = check(ok, sprintf('T6 Maple-generated set incomplete: %d of 19 mp_*.m files (run the Maple worksheets again)', nmp), 1, 0);
elseif nmp == 19
    om = bl_options('source', 'maple', 'retrograde', 'mirror', 'critical', 'phipps');
    os = bl_options('source', 'sympy', 'retrograde', 'mirror', 'critical', 'phipps');
    X = readmatrix(fullfile(V, 'mean2osc_phipps_mirror.csv'));
    a1 = bl_mean2osc(X(:,1:6), om); a2 = bl_mean2osc(X(:,1:6), os);
    ok = check(ok, 'T6 Maple vs sympy, phipps/mirror (300 states), max rel. state diff', statediff(a1, a2, os.mu), 1e-12);
    % the brouwer option uses the T-form long-period functions also inside 55.4-73.8 and 106.2-124.6 deg (warnings there)
    for j = 1:numel(wid), ws{j} = warning('off', wid{j}); end
    om = bl_options('source', 'maple', 'retrograde', 'classical', 'critical', 'brouwer');
    os = bl_options('source', 'sympy', 'retrograde', 'classical', 'critical', 'brouwer');
    X = readmatrix(fullfile(V, 'mean2osc_brouwer_classical.csv')); X = X(X(:,13) == 1, :);
    a1 = bl_mean2osc(X(:,1:6), om); a2 = bl_mean2osc(X(:,1:6), os);
    for j = 1:numel(wid), warning(ws{j}); end
    % Inside the package's warning zones (|1 - 5cos^2 i| < 0.2 with 'brouwer', 175-179 deg with 'classical') the
    % classical forms are ill-conditioned: near 180 deg they carry 1/(1 + cos i), up to 6.6e3 at 179 deg (the
    % classical branch stops above 179 deg), and 1/(1 - 5cos^2 i) <= 20 near the critical inclination. Two forms
    % that are identical in exact arithmetic then differ by up to about eps*6.6e3 = 1.5e-12 in double precision.
    % (rc9 and earlier went up to 179.991 deg, factor 8.5e7, and needed 1e-8 there.)
    z = abs(1 - 5*cos(X(:,3)).^2) < 0.2 | X(:,3) > 175*pi/180;
    ok = check(ok, sprintf('T6 Maple vs sympy, brouwer/classical, %d states outside the warning zones', sum(~z)), ...
               statediff(a1(~z,:), a2(~z,:), os.mu), 1e-12);
    ok = check(ok, sprintf('T6 same, %d states in the warning zones (ill-conditioned there)', sum(z)), ...
               statediff(a1(z,:), a2(z,:), os.mu), 1e-11);
else
    say('T6 skipped: no Maple-generated functions (run the Maple worksheets first)');
end

% ---------------------------------------------------------------- T7
% T7 deliberately uses the constants of the Python mirror's truth model (common/truth.py: EGM96 J2, J3, J4,
% rounded; mu = 398600.4418, Re = 6378.137), NOT the package defaults, so that its numbers match the mirror.
cst = struct('mu', 398600.4418, 're', 6378.137, 'J2', 1.08262668e-3, 'J3', -2.53265649e-6, 'J4', -1.61962159e-6);
e1 = truth_error(7378.137, 0.05, 40, cst, cst.J2, 0, 0);
e2 = truth_error(7378.137, 0.05, 40, cst, cst.J2/2, 0, 0);
say('   J2 only, 1 day: max position error %.3f m (J2), %.3f m (J2/2)', 1e3*e1, 1e3*e2);
ok = check(ok, 'T7 J2-halving ratio, J2-only field (first-order terms): |ratio - 4|', abs(e1/e2 - 4), 0.2);
e3 = truth_error(26560, 0.01, 55, cst, cst.J2, cst.J3, cst.J4);
say('   GNSS (26560 km, e 0.01, 55 deg), J2-J4, 1 day: max position error %.2f m (Python mirror: 14.37 m)', 1e3*e3);
ok = check(ok, 'T7 GNSS 1-day error vs Python mirror (regression value) [m]', abs(1e3*e3 - 14.37), 0.5);

% ---------------------------------------------------------------- T8
ok = t8(ok, V, wid, say);

% ---------------------------------------------------------------- T9
% T9 the tide option: 'free' (default) changes nothing; 'zero' changes only J2, by -sqrt(5) dC20 with
% dC20 = -4.1736e-9 (EGM2008, IERS Conventions 2010, Sec. 6.2.2); wrong uses stop with bl_options:tide
% T9.0 the default constants against the coefficient file shipped in ../data (first 60 lines of ICGEM's EGM2008.gfc)
G = fileread(fullfile(fileparts(here), 'data', 'EGM2008_ICGEM_head.gfc'));
hv = @(key) regexp(G, ['^' key '\s+(\S+)'], 'tokens', 'once', 'lineanchors');
cf = zeros(1, 4);
for n = 2:5
    t = regexp(G, sprintf('^gfc\\s+%d\\s+0\\s+(\\S+)', n), 'tokens', 'once', 'lineanchors');
    cf(n-1) = str2double(t{1});
end
of = bl_options(); oz = bl_options('tide', 'zero');
ok = check(ok, 'T9.0 J2..J5 vs -sqrt(2n+1) Cbar_n0 of data/EGM2008_ICGEM_head.gfc: max |diff|', ...
           max(abs([of.J2 of.J3 of.J4 of.J5] - (-sqrt([5 7 9 11]).*cf))), 0);
ok = check(ok, 'T9.0 mu, re vs the file header (GM/1e9, radius/1e3): max relative diff', ...
           max(abs([of.mu/(str2double(hv('earth_gravity_constant'))/1e9), of.re/(str2double(hv('radius'))/1e3)] - 1)), eps);
ok = check(ok, 'T9.0 the file says tide_system tide_free (0 = yes)', ~strcmp(char(hv('tide_system')), 'tide_free'), 0);
ok = check(ok, 'T9.1 bl_options(''tide'',''free'') is bl_options() (0 = identical)', ~isequal(bl_options('tide', 'free'), of), 0);
ok = check(ok, 'T9.2 tide zero: |J2 change/(sqrt(5)*4.1736e-9) - 1|', abs((oz.J2 - of.J2)/(sqrt(5)*4.1736e-9) - 1), 1e-9);
ok = check(ok, 'T9.2 tide zero: Cbar_20 = -J2/sqrt(5) vs -0.484169317390815e-3, relative', ...
           abs(-oz.J2/sqrt(5)/(-0.484169317390815e-3) - 1), 4*eps);
oz2 = oz; oz2.J2 = of.J2;
ok = check(ok, 'T9.3 tide zero: every other field unchanged (0 = identical)', ~isequal(oz2, of), 0);
bad = {{'tide', 'zero', 'J2', 1e-3}, {'J2', 1e-3, 'tide', 'free'}, {'tide', 'half'}, {'tide', 1}};
nbad = 0;
for k = 1:numel(bad)
    try
        bl_options(bad{k}{:}); nbad = nbad + 1;
    catch err
        nbad = nbad + ~strcmp(err.identifier, 'bl_options:tide');
    end
end
ok = check(ok, 'T9.4 tide with J2, or not free/zero: error bl_options:tide (misses of 4)', nbad, 0);
m0 = [6878.137 0.001 51.6*pi/180 0.3 1.1 0.4];
[~, r1] = bl_propagate(m0, 86400, bl_options('source', 'sympy'));
[~, r2] = bl_propagate(m0, 86400, bl_options('source', 'sympy', 'tide', 'zero'));
say('   LEO (6878 km, e 0.001, 51.6 deg), same mean elements, 1 day: zero-tide minus tide-free %.3f m', 1e3*norm(r2 - r1));
ok = check(ok, 'T9.5 that difference against the README value 3.964 m: |diff| [m]', abs(1e3*norm(r2 - r1) - 3.964), 0.01);
% ---------------------------------------------------------------- T10
ok = t10(ok, say);
if ok, say('ALL TESTS PASSED'); else, say('SOME TESTS FAILED'); end
end

function ok = t8(ok, V, wid, say)
% T8: floating-point accuracy against the 30-digit references (see the header of run_tests and README_tests.md)
pkg = fileparts(fileparts(mfilename('fullpath')));
o = bl_options('source', 'sympy');
% T8.0 constants: the doubles of bl_options equal those of the references (J_n = -sqrt(2n+1) Cbar_n0 of EGM2008)
C = readmatrix(fullfile(V, 'ref30_constants.csv'));
ok = check(ok, 'T8.0 bl_options mu, re, J2..J5 equal the reference doubles: max |diff|', ...
           max(abs([o.mu; o.re; o.J2; o.J3; o.J4; o.J5] - C(:,2))), 0);
% T8.1 Kepler: error in E scaled by the condition of Kepler's equation, dE = dM/(1 - e cos E)
K = readmatrix(fullfile(V, 'ref30_kepler.csv'));
E = bl_kepler(K(:,1), K(:,2));
d = max(abs(E - K(:,3)).*(1 - K(:,2).*cos(K(:,3)))./(eps*(1 + abs(K(:,1)))));
ok = check(ok, 'T8.1 bl_kepler, 84 pairs: max |E - Eref| (1 - e cos E)/(eps (1 + |M|))', d, 4);
% T8.2 coe2rv: error relative to the condition number kappa of the conversion (rounding of the inputs; see kappa)
X = readmatrix(fullfile(V, 'ref30_coe2rv.csv'));
[r, v] = bl_coe2rv(X(:,2:7), o.mu);
d = max([vecnorm(r - X(:,8:10), 2, 2), vecnorm(v - X(:,11:13), 2, 2).*vecnorm(X(:,8:10), 2, 2)./vecnorm(X(:,11:13), 2, 2)], [], 2) ...
    ./vecnorm(X(:,8:10), 2, 2);
ok = check(ok, sprintf('T8.2 bl_coe2rv, %d states: max relative error of r and v / (eps kappa)', size(X, 1)), ...
           max(d./kappa(X(:,2:7))/eps), 4);
% T8.3 secular rates, each relative to its own scale: n0 for dM/dt, the size of the first-order J2 rates,
% Sg = 3 n0 |J2| (re/p)^2 (p = a (1 - e^2)), for dargp/dt and draan/dt (they vanish at 63.4 and 90 deg)
X = readmatrix(fullfile(V, 'ref30_rates.csv'));
Rt = bl_secular_rates([X(:,2:4) zeros(size(X, 1), 3)], o);
n0 = sqrt(o.mu./X(:,2).^3); Sg = 3*n0*abs(o.J2).*(o.re./(X(:,2).*(1 - X(:,3).^2))).^2;
ok = check(ok, sprintf('T8.3 bl_secular_rates, %d states: max |dM/dt - ref|/(n0 eps)', size(X, 1)), ...
           max(abs(Rt(:,1) - X(:,5))./n0)/eps, 4);
ok = check(ok, sprintf('T8.3 bl_secular_rates, %d states: max |dargp/dt, draan/dt - ref|/(Sg eps)', size(X, 1)), ...
           max(max(abs(Rt(:,2:3) - X(:,6:7))./Sg))/eps, 8);
% T8.4 and T8.5 call private functions: run them from the private folder (restored on exit or error)
here0 = pwd; back = onCleanup(@() cd(here0));
cd(fullfile(pkg, 'private'));
X = readmatrix(fullfile(V, 'ref30_t2.csv'));
T = zeros(size(X, 1), 1); Tp = T;
for k = 1:size(X, 1), [T(k), Tp(k)] = bl_t2(X(k,1)); end
dT = relerr(T, X(:,3)); dTp = relerr(Tp, X(:,4));
ok = check(ok, sprintf('T8.4 bl_t2, %d values of c (|x| from 0 to 4): max relative error of T2 / eps', size(X, 1)), dT/eps, 4);
ok = check(ok, 'T8.4 bl_t2: max relative error of dT2/dc / eps', dTp/eps, 8);
srcs = {'sy'};
if numel(dir('mp_*.m')) == 19, srcs{end + 1} = 'mp'; end
for grp = {'sp', 'lp', 'lpp', 'sec'}
    f = fullfile(V, sprintf('ref30_fun_%s.csv', grp{1}));
    fid = fopen(f); hdr = strsplit(fgetl(fid), ','); fclose(fid);
    X = readmatrix(f);
    na = find(strncmp(hdr, 'sy_', 3), 1) - 2;               % number of arguments
    args = num2cell(X(:, 2:na + 1), 1);
    names = hdr(na + 2:2:end);
    for s = srcs
        w = 0;
        for j = 1:numel(names)
            y = feval([s{1} names{j}(3:end)], args{:});
            ref = X(:, na + 2*j); S = X(:, na + 2*j + 1);
            q = abs(y - ref)./(eps*S); q(S == 0 & y == ref) = 0;
            w = max(w, max(q));
        end
        ok = check(ok, sprintf('T8.5 %s_%-3s %d functions x %3d points: max |f - fref|/(eps S)', s{1}, grp{1}, ...
                   numel(names), size(X, 1)), w, 64);
    end
end
cd(here0);
say('   (T8.5: S = sum of |terms| of the function written as a sum of monomials: rounding error bound ~ n eps S)');
% T8.6 mean2osc and T8.7 osc2mean, 4 option sets, error of the Cartesian state relative to |r| (velocity scaled by
% |r|/|v|, as statediff), in units of eps
ws = cell(size(wid));
for j = 1:numel(wid), ws{j} = warning('off', wid{j}); end
for s = srcs
    src = ternary(strcmp(s{1}, 'sy'), 'sympy', 'maple');
    for crit = {'brouwer', 'phipps'}
        for retro = {'classical', 'mirror'}
            X = readmatrix(fullfile(V, sprintf('ref30_mean2osc_%s_%s.csv', crit{1}, retro{1})));
            op = bl_options('critical', crit{1}, 'retrograde', retro{1}, 'source', src);
            m = X(:,2:7); oe = bl_mean2osc(m, op);
            [r, v] = bl_coe2rv(oe, op.mu);
            d = cartdiff(r, v, X(:,14:16), X(:,17:19))./kappa(X(:,8:13));
            ok = check(ok, sprintf('T8.6 mean2osc %s %-7s %-9s %2d states: max state error / (eps kappa)', src, ...
                       crit{1}, retro{1}, size(X, 1)), max(d)/eps, 8);
            mm = bl_osc2mean(X(:,8:13), op);
            [r1, v1] = bl_coe2rv(mm, op.mu); [r2, v2] = bl_coe2rv(m, op.mu);
            d = cartdiff(r1, v1, r2, v2)./kappa(m);
            ok = check(ok, sprintf('T8.7 osc2mean %s %-7s %-9s %2d states: max state error / (eps kappa)', src, ...
                       crit{1}, retro{1}, size(X, 1)), max(d)/eps, 8);
        end
    end
end
for j = 1:numel(ws), warning(ws{j}); end
end

function ok = t10(ok, say)
% T10: interface and robustness (README_tests.md)
o = bl_options('source', 'sympy');
m0 = [6878.137 0.001 51.6*pi/180 0.3 1.1 0.4];
% T10.1 MATLAB strings ("phipps") as option names and values, and in an edited structure
if exist('string') == 0                                   % GNU Octave has no string class
    say('T10.1 skipped: this interpreter has no string class (GNU Octave)');
else
    s1 = bl_options(string('critical'), string('phipps'), string('retrograde'), string('mirror'), ...
                    string('tide'), string('zero'), 'source', string('sympy'));
    c1 = bl_options('critical', 'phipps', 'retrograde', 'mirror', 'tide', 'zero', 'source', 'sympy');
    ok = check(ok, 'T10.1 options given as MATLAB strings equal the char options (0 = yes)', double(~isequal(s1, c1)), 0);
    e1 = c1; e1.critical = string('phipps'); e1.retrograde = string('mirror'); e1.onfail = string('flag');
    x = [7000 0.1 1.1 0.3 1.1 0.4];                       % mean perigee 6300 km: the perigee warning is expected
    owp = warning('off', 'BrouwerLyddane:perigee');
    ok = check(ok, 'T10.1 edited structure with string fields: same result, max |diff|', ...
               max(abs(bl_mean2osc(x, e1) - bl_mean2osc(x, c1))), 0);
    warning(owp);
end
% T10.2 the input checks: each case must raise its documented identifier
oc = o; oc.crit = 'phipps';                               % misspelt field
ow = warning('off', 'BrouwerLyddane:perigee');
E = {
 'BrouwerLyddane:class',      @() bl_mean2osc([7000 0.01 1 0 0 0] + 1i, o);
 'BrouwerLyddane:class',      @() bl_mean2osc('abcdef', o);
 'BrouwerLyddane:size',       @() bl_mean2osc(ones(1, 6, 2), o);
 'BrouwerLyddane:retrograde', @() bl_mean2osc([7000 0.01 179.5*pi/180 0 0 0], o);
 'BrouwerLyddane:retrograde', @() bl_mean2osc([7000 0.01 pi 0 0 0], o);
 'BrouwerLyddane:output',     @() bl_mean2osc([1 0 0.9 0 0 0], o);
 'BrouwerLyddane:retrograde', @() bl_osc2mean([7000 0.01 179.5*pi/180 0 0 0], o);
 'BrouwerLyddane:class',      @() bl_osc2mean([7000 0.01 1 0 0 0] + 1i, o);
 'BrouwerLyddane:e',          @() bl_secular_rates([7000 1.5 1], o);
 'BrouwerLyddane:a',          @() bl_secular_rates([-7000 0.1 1], o);
 'BrouwerLyddane:i',          @() bl_secular_rates([7000 0.1 98], o);
 'BrouwerLyddane:size',       @() bl_secular_rates([7000 0.1], o);
 'BrouwerLyddane:t',          @() bl_propagate(m0, NaN, o);
 'BrouwerLyddane:degenerate', @() bl_rv2coe([0 0 0], [0 7 0]);
 'BrouwerLyddane:degenerate', @() bl_rv2coe([7000 0 0], [3 0 0]);
 'BrouwerLyddane:size',       @() bl_rv2coe([7000; 0; 0], [0; 7; 0]);
 'BrouwerLyddane:ellipse',    @() bl_coe2rv([7000 1.2 1 0 0 0]);
 'bl_kepler:nonfinite',       @() bl_kepler(1, NaN);
 'bl_kepler:class',           @() bl_kepler(1 + 1i, 0.1);
 'bl_options:value',          @() bl_mean2osc(m0, oc);
 'bl_options:value',          @() bl_options('tol', 1);
 'bl_options:args',           @() bl_options(1, 2)};
nbad = 0;
for j = 1:size(E, 1)
    got = '';
    try
        E{j, 2}();
    catch err
        got = err.identifier;
    end
    if ~strcmp(got, E{j, 1})
        nbad = nbad + 1; say('       T10.2 case %d: expected %s, got "%s"', j, E{j, 1}, got);
    end
end
warning(ow);
ok = check(ok, sprintf('T10.2 input checks raise the documented identifier (%d cases): misses', size(E, 1)), nbad, 0);
% T10.3 integer input is converted to double (integer arithmetic would round)
ok = check(ok, 'T10.3 int32 input gives the double result: max |diff|', ...
           max(abs(bl_mean2osc(int32([7000 0 1 0 0 0]), o) - bl_mean2osc([7000 0 1 0 0 0], o))), 0);
% T10.4 each warning is issued once per call (not once per row) and gives the number of rows
low = repmat([6500 0.03 1 0.3 1.1 0.4], 50, 1);
ow = warning('off', 'BrouwerLyddane:perigee'); olow = bl_mean2osc(low, o); warning(ow);
W = {'BrouwerLyddane:perigee',        'mean perigee at or below', @() bl_mean2osc(low, o);
     'BrouwerLyddane:perigee',        'mean perigee at or below', @() bl_osc2mean(olow, o);
     'BrouwerLyddane:perigee',        'mean perigee at or below', @() bl_propagate(low(1,:), linspace(0, 6000, 50), o);
     'BrouwerLyddane:nearCritical',   '< 0.2 (60.7',              @() bl_mean2osc(repmat([7000 0.01 62*pi/180 0 0 0], 50, 1), o);
     'BrouwerLyddane:nearRetrograde', 'above 175 deg',            @() bl_mean2osc(repmat([7000 0.01 176*pi/180 0 0 0], 50, 1), o)};
nbad = 0;
for j = 1:size(W, 1)
    [n, msg] = nwarn(W{j, 1}, W{j, 2}, W{j, 3});
    if n ~= 1 || isempty(strfind(msg, '50 of 50 rows'))
        nbad = nbad + 1; say('       T10.4 case %d: %s issued %d times, last message "%s"', j, W{j, 1}, n, msg);
    end
end
ok = check(ok, sprintf('T10.4 warnings once per call with the row count (%d calls of 50 rows): misses', size(W, 1)), nbad, 0);
% T10.5 onfail = 'flag' flags rows, but an error in the options or the installation stops the call
got = ''; ob = bl_options('onfail', 'flag'); ob.mu = -1;
try, bl_osc2mean(m0, ob); catch err, got = err.identifier; end
ok = check(ok, 'T10.5 onfail = flag, invalid options: error bl_options:value (0 = yes)', double(~strcmp(got, 'bl_options:value')), 0);
pv = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'private');
if isempty(dir(fullfile(pv, 'mp_*.m')))
    got = '';
    try, bl_osc2mean(m0, bl_options('source', 'maple', 'onfail', 'flag')); catch err, got = err.identifier; end
    ok = check(ok, 'T10.5 onfail = flag, Maple set missing: error bl_functions:missing (0 = yes)', ...
               double(~strcmp(got, 'bl_functions:missing')), 0);
else
    say('T10.5 second case skipped: the Maple set is present (the case needs a missing set)');
end
% T10.6 osc2mean at very high e near perigee (perigee 8000 km): every row converges (status 0) or stops at the
% round-off level (status 1); the round trip osc -> mean -> osc is then at the round-off level of the state
op = bl_options('critical', 'phipps', 'retrograde', 'mirror', 'source', 'sympy');
X = [];
for e = [0.99 0.995 0.997]
    for ideg = [0 40 80 90 130 180]
        for M = [0 1e-3]
            X(end + 1, :) = [8000/(1 - e) e ideg*pi/180 0.3 1.1 M]; %#ok<AGROW>
        end
    end
end
[m, info] = bl_osc2mean(X, op);
[r1, ~] = bl_coe2rv(bl_mean2osc(m, op), op.mu); [r2, ~] = bl_coe2rv(X, op.mu);
q = vecnorm(r1 - r2, 2, 2)./(X(:,1)*eps./(1 - X(:,2)));
say('   T10.6: %d states, status 0/1: %d/%d, iterations max %d', size(X, 1), sum(info.status == 0), sum(info.status == 1), ...
    max(info.iterations));
ok = check(ok, 'T10.6 osc2mean e 0.99-0.997 at perigee: round trip |dr| / (a eps/(1 - e)), max', max(q), 1e3);
% T10.7 the result does not depend on how an undefined angle is split: e = 0 (argp + M fixed), i = 0
% (raan + argp fixed), i = 180 deg with the mirror (raan - argp fixed); relative Cartesian state difference
om = bl_options('source', 'sympy', 'retrograde', 'mirror');
d = 0;
for w = [0.7 2 5]
    d = max(d, statediff(bl_mean2osc([7000 0 1.2 0.3 w 1.5 - w], o), bl_mean2osc([7000 0 1.2 0.3 0 1.5], o), o.mu));
    d = max(d, statediff(bl_mean2osc([7000 0.05 0 w 1.4 - w 0.4], o), bl_mean2osc([7000 0.05 0 0 1.4 0.4], o), o.mu));
    d = max(d, statediff(bl_mean2osc([7000 0 0 w 0.3 2 - w], o), bl_mean2osc([7000 0 0 0 0.3 2], o), o.mu));
    d = max(d, statediff(bl_mean2osc([7000 0.05 pi w w - 0.9 0.4], om), bl_mean2osc([7000 0.05 pi 0 -0.9 0.4], om), om.mu));
end
ok = check(ok, 'T10.7 independence from the split of an undefined angle (12 splits): max rel. state diff', d, 1e-13);
end

function [n, msg] = nwarn(id, key, fun)
% number of times the warning id is issued by fun() (its text is captured, not printed), and its last message
st = warning('query', id); warning('on', id); lastwarn('', '');
txt = evalc('fun();');
[msg, got] = lastwarn;
warning(st.state, id);
n = numel(strfind(txt, key));
if ~strcmp(got, id), msg = ''; end
end

function d = relerr(y, ref)
q = abs(y - ref)./abs(ref); q(ref == 0 & y == 0) = 0; q(ref == 0 & y ~= 0) = Inf;
d = max(q);
end
function d = cartdiff(r1, v1, r2, v2)
% per row: |[r1 - r2, (v1 - v2) |r2|/|v2|]| / |r2|
s = vecnorm(r2, 2, 2)./vecnorm(v2, 2, 2);
d = vecnorm([r1 - r2, (v1 - v2).*s], 2, 2)./vecnorm(r2, 2, 2);
end
function k = kappa(el)
% Condition number of the Cartesian state with respect to relative rounding (eps) of the elements (a, e, i, raan,
% argp, M), to first order: a and i contribute 1 each, raan and argp their size (an angle is rounded relative to its
% value), e and M through Kepler's equation, dE = (dM + sin E de)/(1 - e cos E), with |M| + 1 for M and 1 for e.
E = bl_kepler(el(:,6), el(:,2));
k = 2 + abs(el(:,4)) + abs(el(:,5)) + (2 + abs(el(:,6)))./(1 - el(:,2).*cos(E));
end

function ok = check(ok, name, val, tol)
pass = val <= tol;
fprintf('%-75s %10.3e  (tol %.0e)  %s\n', name, val, tol, ternary(pass, 'PASS', 'FAIL'));
ok = ok && pass;
end
function s = ternary(c, a, b), if c, s = a; else, s = b; end, end
function y = wrap(x), y = mod(x + pi, 2*pi) - pi; end
function d = statediff(k1, k2, mu)
% max over rows of |x1 - x2|/|x2| with x = [r, v*|r|/|v|] (Cartesian: no undefined angles at e = 0 or i = 0, 180 deg)
[r1, v1] = bl_coe2rv(k1, mu); [r2, v2] = bl_coe2rv(k2, mu);
s = vecnorm(r2, 2, 2)./vecnorm(v2, 2, 2);
d = max(vecnorm([r1 - r2, (v1 - v2).*s], 2, 2)./vecnorm(r2, 2, 2));
end

function err = truth_error(a, e, i_deg, cst, J2, J3, J4)
% Numerical truth (ode113, RelTol 1e-13) for the J2-J4 problem, against bl_propagate, over one day.
opt = bl_options('mu', cst.mu, 're', cst.re, 'J2', J2, 'J3', J3, 'J4', J4, 'J5', 0, 'source', 'sympy');
k0 = [a e i_deg*pi/180 0.3 1.1 0]; 
f0 = 0.4; E0 = 2*atan(sqrt((1-e)/(1+e))*tan(f0/2)); k0(6) = E0 - e*sin(E0);   % osculating, true anomaly 0.4
[r0, v0] = bl_coe2rv(k0, cst.mu);
t = linspace(0, 86400, 400).';
ode = @(~, y) [y(4:6); accel(y(1:3), cst.mu, cst.re, J2, J3, J4)];
[~, Y] = ode113(ode, t, [r0 v0].', odeset('RelTol', 1e-13, 'AbsTol', 1e-12));
m0 = bl_osc2mean(bl_rv2coe(r0, v0, cst.mu), opt);
[~, r] = bl_propagate(m0, t, opt);
err = max(vecnorm(r - Y(:,1:3), 2, 2));
end

function acc = accel(x, mu, re, J2, J3, J4)
r = norm(x); u = x(3)/r; acc = -mu*x/r^3;
Js = [J2 J3 J4];
P  = {@(u) 0.5*(3*u^2-1), @(u) 0.5*(5*u^3-3*u), @(u) (35*u^4-30*u^2+3)/8};
dP = {@(u) 3*u, @(u) 0.5*(15*u^2-3), @(u) (140*u^3-60*u)/8};
for n = 2:4
    Jn = Js(n-1); if Jn == 0, continue, end
    k = mu*Jn*re^n/r^(n+1); dk = -(n+1)*k/r;
    gu = -(u/r)*x/r; gu(3) = gu(3) + 1/r;
    acc = acc - (P{n-1}(u)*dk*x/r + k*dP{n-1}(u)*gu);
end
end
