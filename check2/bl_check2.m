function ok = bl_check2(source)
%BL_CHECK2  Check 2 of the BrouwerLyddane MATLAB package: the theory checked by its own defining properties,
%   with no reference code at all (check 1 compared the package with independent codes; this check does not).
%
%   >> cd check2                  % the folder check2 of the release
%   >> bl_check2                  % sympy-generated functions;  bl_check2('maple') for the Maple-generated ones
%
%   The folder check2 must sit next to the package folder BrouwerLyddane. Success conditions: SUCCESS_CONDITIONS.md.
%
%   The principle. Brouwer-Lyddane is complete through first order: short-period terms O(J2), long-period terms
%   O(J2) (J3, J4, J5 counted as J2^2), secular rates through O(J2^2). Every property below must therefore hold up
%   to an error of order J2^2 or higher. The field is scaled, J2 -> s J2 and J3, J4, J5 -> s^2 J3, s^2 J4, s^2 J5
%   (the ordering is kept), at s = 1, 1/2, 1/4 (P1: also 1/8), and the measured error E(s) is fitted exactly by
%   E(s) = c1 s + c2 s^2 + c3 s^3 (P1: + c4 s^4). A missing, wrong or wrongly signed first-order term gives
%   c1 ~ E(1); a correct theory gives c1 = 0. The test is |c1| <= 0.05 E(1): the first-order part is at most 5 % of
%   the error. The ratios E(1)/E(1/2) and E(1/2)/E(1/4) are printed for information (4 for a pure J2^2 error, up
%   to 8 when J2^3 terms, such as a secular drift J2^3 t, are mixed in, 16 for J2^4).
%
%   P1  conserved quantities of the zonal problem along BL trajectories (no integration): the energy with the full
%       J2-J5 potential and the polar component of the angular momentum, 9 orbits, 10 days (P1.1, P1.2); and H_z
%       over a window of 30/s days, i.e. a fixed swing of the perigee, which exposes errors in the long-period
%       terms (they vary with the perigee, so a short window hardly sees them), 5 orbits (P1.3)
%   P2  mean elements along the numerical truth (ode113, J2-J5, 3 days, 600 epochs): bl_osc2mean of the true
%       osculating state must give constant a, e, i and angles that advance at bl_secular_rates, 5 orbits
%       (P2.1-P2.5); and constant e, i over 15/s days, i.e. a fixed swing of the perigee, 3 orbits: LEOe at 40 deg,
%       the same orbit at 55 deg (where the J5 long-period terms are large) and 58 deg with the Phipps option (P2.6)
%   P3  canonicity: the mean -> osculating map is a canonical transformation through first order, so its Jacobian
%       D in canonical variables satisfies D' Omega D = Omega + O(J2^2), 10 states (one with the Phipps option,
%       which derives its long-period terms from a modified generating function and so stays canonical; five
%       near-circular or near-equatorial). D is taken in Poincare variables, which are regular at e = 0 and i = 0,
%       by fourth-order central differences (v01-06; SUCCESS_CONDITIONS.md says why not Delaunay variables)
%   Rows marked (info) are printed but not tested; SUCCESS_CONDITIONS.md says why.
%   A NaN in any orbit or state (failed integration, unsolved bl_osc2mean row, NaN state) makes its item fail.
%   Check 2 version v01-06 (P3.1 in Poincare variables, fourth-order differences, 10 states; P1, P2 as v01-05).
if nargin < 1 || isempty(source), source = 'sympy'; end
here = fileparts(mfilename('fullpath'));
pkg = fullfile(fileparts(here), 'BrouwerLyddane');
if exist(fullfile(pkg, 'bl_mean2osc.m'), 'file') ~= 2
    error('bl_check2:package', 'Package folder not found: %s (put check2 next to BrouwerLyddane).', pkg);
end
addpath(pkg);
c = fix(clock); stamp = sprintf('%04d-%02d-%02d_%02d%02d', c(1:5));
logf = fullfile(here, ['check2_log_' source '_' stamp '.txt']);
if exist(logf, 'file'), delete(logf); end
diary(logf); cleanDiary = onCleanup(@() diary('off'));
WID = {'BrouwerLyddane:nearCritical', 'BrouwerLyddane:nearRetrograde', 'BrouwerLyddane:perigee'};
ws0 = cell(size(WID));
for j = 1:numel(WID), ws0{j} = warning('off', WID{j}); end
cleanWarn = onCleanup(@() cellfun(@warning, ws0, 'UniformOutput', false));
rec('reset'); t_all = tic;
fprintf('BrouwerLyddane check 2 (version v01-06), %s\n', stamp);
fprintf('MATLAB/Octave version %s, %s\n', version, computer);
fprintf('package: %s\ncoefficient functions: %s\n\n', fileparts(which('bl_mean2osc')), source);
d0 = bl_options();
opt_s = @(s, varargin) bl_options('source', source, 'J2', s*d0.J2, 'J3', s^2*d0.J3, 'J4', s^2*d0.J4, ...
                                  'J5', s^2*d0.J5, varargin{:});
fprintf('%-6s %-92s %11s %11s  %s\n', 'ID', 'item', 'value', 'tolerance', 'result');

S = [1 1/2 1/4];
% ======================================================================== P1
O1 = {'LEO', [6878.137 0.001 51.6], 'brouwer', 1; 'SSO', [7078.137 0.001 98.2], 'brouwer', 1;
      'LEOe', [7378.137 0.05 40], 'brouwer', 1; 'EQe', [7000 0.05 0.01], 'brouwer', 1;
      'GNSS', [26560 0.01 55], 'brouwer', 1; 'GTO', [24396 0.7283 7], 'brouwer', 1;
      'MOL', [26600 0.74 63.4], 'phipps', 1; 'HEO', [70000 0.9 30], 'brouwer', 1;
      'EQ', [7000 1e-5 0.01], 'brouwer', 1};
S1 = [1 1/2 1/4 1/8];        % four levels in P1 (cheap: no integration); EQ needs the s^4 term, see SUCCESS_CONDITIONS
t = linspace(0, 10*86400, 2001).';
fprintf('   P1 table: relative variation over 10 days along bl_propagate at full J2; ratios E(1)/E(1/2), E(1/2)/E(1/4);\n');
fprintf('   first-order part |c1|/E(1) from the 4-level fit\n');
fprintf('   %-5s %10s %7s %7s %8s   %10s %7s %7s %8s\n', 'orbit', 'energy', 'ratio', 'ratio', '|c1|/E', 'H_z', 'ratio', 'ratio', '|c1|/E');
qE = []; qH = [];
for k = 1:size(O1, 1)
    el = O1{k, 2}; m0 = [el(1) el(2) el(3)*pi/180 0.3 1.1 0.4];
    v = zeros(4, 2);
    for h = 1:4
        s = S1(h); opt = opt_s(s, 'critical', O1{k, 3}, 'retrograde', 'mirror');
        [~, r, w] = bl_propagate(m0, t, opt);
        J = s*[d0.J2, s*d0.J3, s*d0.J4, s*d0.J5];
        E = 0.5*sum(w.^2, 2) - opt.mu./vecnorm(r, 2, 2) + potential(r, opt.mu, opt.re, J);
        Hz = r(:,1).*w(:,2) - r(:,2).*w(:,1);
        v(h, :) = [(max(E) - min(E))/abs(mean(E)), (max(Hz) - min(Hz))/sqrt(opt.mu*el(1))];
        if any(~isfinite([E; Hz])), v(h, :) = NaN; end          % a NaN anywhere makes the item fail
    end
    [fE, rE] = order_fit(v(:,1), S1); [fH, rH] = order_fit(v(:,2), S1);
    if O1{k, 4}, qE(end+1) = fE; qH(end+1) = fH; tag = ''; else, tag = '  (info)'; end %#ok<AGROW>
    fprintf('   %-5s %10.3e %7.3f %7.3f %8.4f   %10.3e %7.3f %7.3f %8.4f%s\n', O1{k, 1}, v(1,1), rE, fE, v(1,2), rH, fH, tag);
end
chk('P1.1', 'energy (J2-J5 potential) conserved along BL trajectories to O(J2^2): max |c1|/E, 9 orbits', worst(qE), 0.05);
chk('P1.2', 'polar angular momentum H_z conserved to O(J2^2): max |c1|/E, 9 orbits', worst(qH), 0.05);

% P1.3: H_z over a fixed swing of the perigee (window 30/s days), so that the long-period terms show in full
O13 = O1([1 2 3 4 6], :);       % LEO, SSO, LEOe, EQe, GTO: the orbits whose perigee moves by tens of degrees in 30 days
fprintf('   P1.3 table: H_z variation over 30/s days (8001 epochs); argp swing in the window; ratios; |c1|/E (4-level fit)\n');
q13 = zeros(size(O13, 1), 1);
for k = 1:size(O13, 1)
    el = O13{k, 2}; m0 = [el(1) el(2) el(3)*pi/180 0.3 1.1 0.4]; v = zeros(4, 1);
    for h = 1:4
        s = S1(h); opt = opt_s(s, 'critical', O13{k, 3}, 'retrograde', 'mirror');
        t = linspace(0, 30*86400/s, 8001).';
        [~, r, w] = bl_propagate(m0, t, opt);
        Hz = r(:,1).*w(:,2) - r(:,2).*w(:,1);
        v(h) = (max(Hz) - min(Hz))/sqrt(opt.mu*el(1));
        if any(~isfinite(Hz)), v(h) = NaN; end
    end
    rt = bl_secular_rates(m0, opt_s(1));
    [q13(k), rr] = order_fit(v, S1);
    fprintf('   %-5s %10.3e   argp swing %5.0f deg   ratios %6.3f %6.3f   |c1|/E %7.4f\n', O13{k, 1}, v(1), ...
            rt(2)*30*86400*180/pi, rr, q13(k));
end
chk('P1.3', 'H_z over a fixed swing of the perigee (long-period terms): max |c1|/E, 5 orbits', worst(q13), 0.05);

% ======================================================================== P2
O2 = {'LEO', [6878.137 0.001 51.6], 'brouwer', 1; 'SSO', [7078.137 0.001 98.2], 'brouwer', 1;
      'LEOe', [7378.137 0.05 40], 'brouwer', 1; 'GNSS', [26560 0.01 55], 'brouwer', 1;
      'GTO', [24396 0.7283 7], 'brouwer', 1; 'MOL', [26600 0.74 63.4], 'phipps', 0};
t = linspace(0, 3*86400, 600).';
names = {'a spread/a', 'e spread', 'i spread', 'lambda drift', 'raan drift'};
fprintf('   P2 table: mean elements from the true osculating state over 3 days, at full J2; ratios; |c1|/E\n');
q2 = [];
for k = 1:size(O2, 1)
    el = O2{k, 2}; v = zeros(3, 5);
    for h = 1:3
        s = S(h); opt = opt_s(s, 'critical', O2{k, 3}, 'retrograde', 'mirror');
        M = truth_mean(el, s, t, opt, d0, 1e-13);
        if isempty(M), v(h, :) = NaN; continue, end           % failed integration or unsolved rows: the item fails
        rt = bl_secular_rates(M(1,:), opt);
        lam = unwrap(M(:,4) + M(:,5) + M(:,6)); om = unwrap(M(:,4));
        v(h, :) = [(max(M(:,1)) - min(M(:,1)))/el(1), max(M(:,2)) - min(M(:,2)), max(M(:,3)) - min(M(:,3)), ...
                   max(abs(lam - lam(1) - sum(rt)*t)), max(abs(om - om(1) - rt(3)*t))];
    end
    if O2{k, 4}, tag = ''; else, tag = '  (info: inside the critical band, Phipps option)'; end
    fprintf('   %s%s\n', O2{k, 1}, tag);
    qk = zeros(1, 5);
    for j = 1:5
        [qk(j), rr] = order_fit(v(:, j), S);
        fprintf('      %-13s %10.3e   ratios %6.3f %6.3f   |c1|/E %7.4f\n', names{j}, v(1, j), rr, qk(j));
    end
    if O2{k, 4}, q2(end+1, :) = qk; end %#ok<AGROW>
end
chk('P2.1', 'mean a from the truth constant to O(J2^2): max |c1|/E, 5 orbits', worst(q2(:,1)), 0.05);
chk('P2.2', 'mean e from the truth constant to O(J2^2): max |c1|/E', worst(q2(:,2)), 0.05);
chk('P2.3', 'mean i from the truth constant to O(J2^2): max |c1|/E', worst(q2(:,3)), 0.05);
chk('P2.4', 'mean longitude advances at bl_secular_rates to O(J2^2): max |c1|/E', worst(q2(:,4)), 0.05);
chk('P2.5', 'mean raan advances at bl_secular_rates to O(J2^2): max |c1|/E', worst(q2(:,5)), 0.05);

% P2.6: mean e and i from the truth over a fixed swing of the perigee (window 15/s days). A wrong long-period
% term eps*s*f(g) changes by eps*s*f'(g)*gdot*T over a window T, and gdot = O(s): over a fixed window (P2.1-P2.5)
% it scales like s^2 and passes the order test; over T = T1/s it scales like s and is caught. This item is also
% the only one that sees a wrong but canonical long-period map that keeps H_z (e.g. the J3 part with the wrong
% sign everywhere, mutant M4 in SUCCESS_CONDITIONS.md): energy, H_z and canonicity are blind to it.
% Three orbits. LEOe (40 deg) alone is nearly blind to the J5 terms: the J5 long-period terms carry the factor
% 1 - 14 cos^2 i + 21 cos^4 i, which vanishes at 40.09 deg (and 73.43 deg). LEOe55 (55 deg) sees J2^2, J3, J4 and
% J5 terms in full. PH58 (58 deg, Phipps option) runs through the Phipps forms sy_lpp_* (used for 55.4-73.8, 106.2-124.6 deg),
% where T2 = 1/x to 1e-7, so the order test applies (closer to 63.4 deg Phipps departs from the theory on purpose).
O26 = {'LEOe', [7378.137 0.05 40], 'brouwer'; 'LEOe55', [7378.137 0.05 55], 'brouwer'; 'PH58', [8000 0.1 58], 'phipps'};
fprintf('   P2.6 table: mean elements from the truth over 15/s days (2000 epochs, RelTol 1e-12); argp swing; ratios; |c1|/E\n');
q26 = zeros(size(O26, 1), 2); nm26 = {'e spread', 'i spread'};
for k = 1:size(O26, 1)
    el = O26{k, 2}; v = zeros(3, 3);
    for h = 1:3
        s = S(h); opt = opt_s(s, 'critical', O26{k, 3}, 'retrograde', 'mirror');
        t = linspace(0, 15*86400/s, 2000).';
        M = truth_mean(el, s, t, opt, d0, 1e-12);
        if isempty(M), v(h, :) = NaN; continue, end
        rt = bl_secular_rates(M(1,:), opt);
        v(h, :) = [max(M(:,2)) - min(M(:,2)), max(M(:,3)) - min(M(:,3)), rt(2)*t(end)*180/pi];
    end
    fprintf('   %-6s argp swing %5.0f deg\n', O26{k, 1}, v(1, 3));
    for j = 1:2
        [q26(k, j), rr] = order_fit(v(:, j), S);
        fprintf('      %-13s %10.3e   ratios %6.3f %6.3f   |c1|/E %7.4f\n', nm26{j}, v(1, j), rr, q26(k, j));
    end
end
chk('P2.6', 'mean e and i from the truth constant over a fixed swing of the perigee: max |c1|/E, 3 orbits', worst(q26), 0.05);

% ======================================================================== P3
S3 = {'LEOe', [7378.137 0.05 40 0.3 1.1 0.4], 'brouwer'; 'E30', [12000 0.3 50 2.0 4.0 3.0], 'brouwer';
      'GTO', [24396 0.7283 20 0.3 1.1 0.4], 'brouwer'; 'RET', [8000 0.1 130 1.0 2.0 1.5], 'brouwer';
      'MOL', [26600 0.74 63.4 0.3 4.7 0.4], 'phipps';
      'LEO', [6878.137 0.001 51.6 0.3 1.1 0.4], 'brouwer'; 'SSO', [7078.137 0.001 98.2 0.3 1.1 0.4], 'brouwer';
      'GNSS', [26560 0.01 55 0.3 1.1 0.4], 'brouwer'; 'EQe', [7000 0.05 0.01 0.3 1.1 0.4], 'brouwer';
      'EQ', [7000 1e-5 0.01 0.3 1.1 0.4], 'brouwer'};
Om = [zeros(3) eye(3); -eye(3) zeros(3)];
fprintf('   P3 table: max |D''Omega D - Omega| in Poincare variables (scaled by L) at full J2; ratios; |c1|/E\n');
fprintf('   (D by fourth-order central differences, step 1e-5 in lambda, Lambda/L and x/sqrt(L), y/sqrt(L))\n');
q3 = zeros(size(S3, 1), 1);
for k = 1:size(S3, 1)
    el = S3{k, 2}; m0 = [el(1:2) el(3)*pi/180 el(4:6)]; v = zeros(3, 1);
    for h = 1:3
        opt = opt_s(S(h), 'critical', S3{k, 3}, 'retrograde', 'mirror');
        y0 = kep2poi(m0, opt.mu); L0 = y0(4); r0 = sqrt(L0);
        sc = [1 r0 r0 L0 r0 r0]; D = zeros(6);
        for j = 1:6                              % fourth-order central differences (truncation error h^4)
            ej = zeros(1, 6); ej(j) = 1e-5*sc(j);
            D(:, j) = (8*(osc_poi(y0 + ej, opt) - osc_poi(y0 - ej, opt)) ...
                       - (osc_poi(y0 + 2*ej, opt) - osc_poi(y0 - 2*ej, opt)))/(12*ej(j));
        end
        Dy = diag(1./sc)*D*diag(sc);             % Jacobian in the scaled variables: the form is L0 Omega, Omega again
        v(h) = max(max(abs(Dy.'*Om*Dy - Om)));
        if any(~isfinite(Dy(:))), v(h) = NaN; end
    end
    [q3(k), rr] = order_fit(v, S);
    fprintf('   %-5s %10.3e   ratios %6.3f %6.3f   |c1|/E %7.4f\n', S3{k, 1}, v(1), rr, q3(k));
end
chk('P3.1', 'mean -> osculating map canonical through first order: max |c1|/E, 10 states', worst(q3), 0.05);

% ======================================================================== verdict
R = rec('get'); np = sum([R.pass]); nt = numel(R);
fprintf('\n%d of %d items passed, %.0f s.  ', np, nt, toc(t_all));
ok = np == nt;
if ok, fprintf('CHECK 2 PASSED\n'); else, fprintf('CHECK 2 FAILED: %s\n', strjoin({R(~[R.pass]).id}, ', ')); end
fprintf('log: %s\n', logf);
end

% ------------------------------------------------------------------------ helpers
function [q, r] = order_fit(E, s)
% exact fit E(s) = c1 s + ... + cn s^n through the n levels s; q = |c1|/|E(1)| (first-order part), r = two ratios
s = s(:); n = numel(s);
A = s.^(1:n);                % A(i, k) = s_i^k
c = A \ E(:);
q = abs(c(1))/abs(E(1));
r = [E(1)/E(2), E(2)/E(3)];
end

function m = worst(q)
% largest value over all orbits or states, NaN if any value is NaN or Inf (max alone skips NaN)
q = q(:);
if any(~isfinite(q)), m = NaN; else, m = max(q); end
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

function M = truth_mean(el, s, t, opt, d0, rtol)
% mean elements (bl_osc2mean) of the numerically integrated J2-J5 motion; start: [a e i] = el, raan 0.3, argp 1.1,
% true anomaly 0.4 rad (osculating). Returns [] if the integration stops early or a row is not solved.
J = s*[d0.J2, s*d0.J3, s*d0.J4, s*d0.J5];
k0 = [el(1) el(2) el(3)*pi/180 0.3 1.1 0];
f0 = 0.4; E0 = 2*atan(sqrt((1 - el(2))/(1 + el(2)))*tan(f0/2)); k0(6) = E0 - el(2)*sin(E0);
[r0, w0] = bl_coe2rv(k0, opt.mu);
ode = @(~, y) [y(4:6); accel(y(1:3), opt.mu, opt.re, J)];
[~, Y] = ode113(ode, t, [r0 w0].', odeset('RelTol', rtol, 'AbsTol', 10*rtol));
M = [];
if size(Y, 1) ~= numel(t), return, end
opt.onfail = 'flag';                         % an unsolved row gives NaN (and a warning), not an error
M = bl_osc2mean(bl_rv2coe(Y(:,1:3), Y(:,4:6), opt.mu), opt);
if any(~isfinite(M(:))), M = []; end        % max and min would skip NaN rows silently
end

function y = kep2poi(k, mu)
% Poincare canonical variables y = (lambda, y1, y2, Lambda, x1, x2) from [a e i raan argp M], v01-06:
% lambda = M + argp + raan, Lambda = L, x1 + i y1 = sqrt(2 (L - G)) exp(-i (argp + raan)),
% x2 + i y2 = sqrt(2 (G - H)) exp(-i raan). The symplectic form dLambda^dlambda + dx1^dy1 + dx2^dy2 equals
% dL^dl + dG^dg + dH^dh, so (lambda, y1, y2; Lambda, x1, x2) are canonical, and regular at e = 0 and i = 0.
% L - G = L e^2/(1 + eta) and G - H = 2 G sin^2(i/2) are computed without cancellation.
L = sqrt(mu*k(1)); eta = sqrt(1 - k(2)^2); G = L*eta;
r1 = sqrt(2*L*k(2)^2/(1 + eta)); r2 = sqrt(4*G)*abs(sin(k(3)/2));
f1 = -(k(5) + k(4)); f2 = -k(4);
y = [k(6) + k(5) + k(4), r1*sin(f1), r2*sin(f2), L, r1*cos(f1), r2*cos(f2)];
end

function k = poi2kep(y, mu)
% [a e i raan argp M] from Poincare variables (inverse of kep2poi; 1 - (G/L)^2 = P1 (2L - P1)/L^2)
L = y(4); P1 = (y(5)^2 + y(2)^2)/2; P2 = (y(6)^2 + y(3)^2)/2;
f1 = atan2(y(2), y(5)); f2 = atan2(y(3), y(6)); G = L - P1;
k = [L^2/mu, sqrt(P1*(2*L - P1))/L, 2*asin(min(1, sqrt(P2/(2*G)))), -f2, f2 - f1, y(1) + f1];
end

function y = osc_poi(yin, opt)
% osculating Poincare variables from mean Poincare variables (lambda kept on the branch of the input)
y = kep2poi(bl_mean2osc(poi2kep(yin, opt.mu), opt), opt.mu);
y(1) = yin(1) + mod(y(1) - yin(1) + pi, 2*pi) - pi;
end

function U = potential(x, mu, re, J)
% zonal potential energy P = +(mu/r) sum Jn (Re/r)^n Pn(z/r), n = 2..5 (so that E = v^2/2 - mu/r + P)
r = vecnorm(x, 2, 2); u = x(:,3)./r;
P = {0.5*(3*u.^2 - 1), 0.5*(5*u.^3 - 3*u), (35*u.^4 - 30*u.^2 + 3)/8, (63*u.^5 - 70*u.^3 + 15*u)/8};
U = zeros(size(r));
for n = 2:5, U = U + mu./r.*J(n-1).*(re./r).^n.*P{n-1}; end
end

function acc = accel(x, mu, re, J)
% zonal J2..J5 acceleration (km/s^2), J = [J2 J3 J4 J5]; minus the gradient of the potential above
% (v01-05: the same expressions as in v01-04, evaluated without function handles; bit-identical, faster)
r = norm(x); u = x(3)/r; acc = -mu*x/r^3;
P  = [0.5*(3*u^2-1), 0.5*(5*u^3-3*u), (35*u^4-30*u^2+3)/8, (63*u^5-70*u^3+15*u)/8];
dP = [3*u, 0.5*(15*u^2-3), (140*u^3-60*u)/8, (315*u^4-210*u^2+15)/8];
gu = -(u/r)*x/r; gu(3) = gu(3) + 1/r;
for n = 2:5
    Jn = J(n-1); if Jn == 0, continue, end
    k = mu*Jn*re^n/r^(n+1); dk = -(n+1)*k/r;
    acc = acc - (P(n-1)*dk*x/r + k*dP(n-1)*gu);
end
end
