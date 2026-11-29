function [mean, info] = bl_osc2mean(osc, opt)
%BL_OSC2MEAN  Brouwer-Lyddane mean elements from osculating Keplerian elements.
%   [mean, info] = bl_osc2mean(osc)
%   [mean, info] = bl_osc2mean(osc, opt)
%   osc, mean : N-by-6 [a e i raan argp M] (km, rad). For a state given as position and velocity, use
%   bl_osc2mean(bl_rv2coe(r, v, mu), opt).
%   info.iterations(k), info.residual(k) (final residual, relative in a, absolute in the other elements),
%   info.status(k):
%     0  converged: residual <= opt.tol;
%     1  stopped at the round-off level: the residual stopped decreasing (no gain of a factor 4 in 5
%        iterations) while at most 1000*eps*kappa, kappa = 1/(1 - e) (times 1/(1 + cos i) on the classical
%        branch above 90 deg), but above opt.tol; the best iterate is returned. Seen at very high e
%        (about 0.99 and above, near perigee) and near 180 deg on the classical branch;
%     2  row not solved, only with opt.onfail = 'flag': the row is NaN and info.message{k} says why.
%   A row that reaches opt.maxit iterations without status 0 or 1 is an error (BrouwerLyddane:noconv), or
%   status 2 with onfail = 'flag'.
%
%   Method: fixed-point iteration on the non-singular elements
%   q = (a, e cos(argp+raan), e sin(argp+raan), tan(i/2) cos(raan), tan(i/2) sin(raan), raan+argp+M):
%   q_mean <- q_mean + (q_osc - q(bl_mean2osc(mean))), started from q_mean = q_osc. The map mean -> osc
%   is the identity plus O(J2), so the iteration usually contracts with a factor O(J2): 3 to 12 iterations
%   (measured on 1500 random states with e up to 0.998, away from perigee). At e of 0.99 and above, close to
%   perigee, it contracts slowly and can need 30 to 150 iterations (default opt.maxit = 200).
%   With opt.retrograde = 'mirror', orbits with i > 90 deg are solved on their mirror orbit, where tan(i/2) is
%   bounded. The critical band (critical = 'brouwer') is checked on the converged mean inclination only, so an
%   iterate may pass through it.
%
%   The warnings of bl_mean2osc are issued once per call, for the converged mean elements.
%
%   See also BL_MEAN2OSC, BL_OPTIONS, BL_RV2COE.
if nargin < 2, opt = bl_options(); end
osc = bl_check_array(osc, 6, 'osc', '[a e i raan argp M]');
opt = bl_check_options(opt);
F = bl_functions(opt);                   % an installation error (e.g. a missing Maple set) stops the call, also with onfail = 'flag'
mean = zeros(size(osc));
N = size(osc, 1);
info = struct('iterations', zeros(N,1), 'residual', zeros(N,1), 'status', zeros(N,1), 'message', {repmat({''}, N, 1)});
sub = opt; sub.retrograde = 'classical';  % the mirror is applied here, around the iteration
for k = 1:N
  try
    o = osc(k, :);
    if ~all(isfinite(o)), error('BrouwerLyddane:nonfinite', 'Row %d: osculating elements must be finite.', k); end
    if ~(o(1) > 0 && o(2) >= 0 && o(2) < 1), error('BrouwerLyddane:ellipse', ...
            'Row %d: osculating orbit must be elliptic (a > 0, 0 <= e < 1).', k); end
    if ~(o(3) >= 0 && o(3) <= pi), error('BrouwerLyddane:i', 'Row %d: inclination must be in [0, pi] rad.', k); end
    mirror = strcmp(opt.retrograde, 'mirror') && o(3) > pi/2;
    if mirror, o(3) = pi - o(3); o(4) = -o(4); end
    o(4:5) = mod(o(4:5), 2*pi); o(6) = mod(o(6) + pi, 2*pi) - pi;      % angles reduced (revolutions restored below)
    % round-off level of the residual: the map loses accuracy as 1/(1 - e cos E) <= 1/(1 - e) near perigee, and
    % on the classical branch above 90 deg as 1/(1 + cos i)
    kap = 1/(1 - o(2));
    if o(3) > pi/2, kap = kap/(1 + cos(o(3))); end
    flo = 1e3*eps*kap;
    qo = kep2equ(o); qm = qo; status = -1; bres = inf; bq = qm; best = inf(1, opt.maxit);
    inband = false;                      % an iterate inside the critical band (critical = 'brouwer')
    try
        for it = 1:opt.maxit
            km = equ2kep(qm);
            inband = inband || (strcmp(opt.critical, 'brouwer') && abs(1 - 5*cos(km(3))^2) < opt.crit_tol);
            if ~(km(2) < 1)
                error('BrouwerLyddane:noconv', ['Row %d: the iteration diverged at iteration %d (mean-element iterate ' ...
                      'e = %g >= 1; osculating e = %g).'], k, it, km(2), o(2));
            end
            try
                om = bl_m2o_row(km, sub, F, k, false);   % no band or output check at an iterate (see bl_m2o_row)
            catch ierr
                iterate_error(ierr, k, it, km, mirror);
            end
            r = qo - kep2equ(om);
            r(6) = mod(r(6) + pi, 2*pi) - pi;
            res = max([abs(r(1))/qo(1), abs(r(2:6))]);
            if res < bres, bres = res; bq = qm; end
            best(it) = bres;
            if res <= opt.tol, qm = qm + r; status = 0; break; end
            qm = qm + r;
            % round-off level reached: best residual below the floor and no gain of a factor 4 over 5 iterations
            if it > 5 && bres <= flo && best(it) > best(it - 5)/4, status = 1; break; end
        end
        if status < 0 && bres <= flo, status = 1; end
        if status < 0
            error('BrouwerLyddane:noconv', 'Row %d: no convergence in %d iterations (best residual %.3e, round-off level %.1e).', ...
                  k, opt.maxit, bres, flo);
        end
    catch ierr
        % a failed iteration that passed through the critical band, or near 180 deg on the classical branch: say so
        if strcmp(ierr.identifier, 'BrouwerLyddane:noconv') && inband
            error('BrouwerLyddane:critical', ['%s The iteration entered the critical band |1-5cos^2 i| < %g ' ...
                  '(osculating i = %.4f deg) and found no solution outside it; use bl_options(''critical'',''phipps'').'], ...
                  ierr.message, opt.crit_tol, osc(k, 3)*180/pi);
        elseif strcmp(ierr.identifier, 'BrouwerLyddane:noconv') && ~mirror && o(3) > 175*pi/180
            error('BrouwerLyddane:noconv', ['%s Near 180 deg the classical branch is ill-conditioned; use ' ...
                  'bl_options(''retrograde'',''mirror'').'], ierr.message);
        end
        rethrow(ierr);
    end
    if status == 1, qm = bq; res = bres; end
    m = equ2kep(qm);
    if mirror, m(3) = pi - m(3); m(4) = -m(4); end
    if strcmp(opt.critical, 'brouwer') && abs(1 - 5*cos(m(3))^2) < opt.crit_tol
        error('BrouwerLyddane:critical', ['Row %d: the mean inclination %.6f deg is inside the critical band ' ...
              '|1-5cos^2 i| < %g; use bl_options(''critical'',''phipps'').'], k, m(3)*180/pi, opt.crit_tol);
    end
    if strcmp(opt.retrograde, 'classical') && m(3) > 179*pi/180
        error('BrouwerLyddane:retrograde', ['Row %d: the mean inclination %.4f deg is above 179 deg with retrograde = ' ...
              '''classical''; use bl_options(''retrograde'',''mirror'').'], k, m(3)*180/pi);
    end
    m(4) = mod(m(4), 2*pi); m(5) = mod(m(5), 2*pi);
    m(6) = osc(k, 6) + mod(m(6) - osc(k, 6) + pi, 2*pi) - pi;
    mean(k, :) = m;
    info.iterations(k) = it; info.residual(k) = res; info.status(k) = status;
  catch err
    % only errors about this row are flagged; anything else (options, installation, MATLAB itself) stops the call
    if strcmp(opt.onfail, 'error') || ~strncmp(err.identifier, 'BrouwerLyddane:', 15), rethrow(err); end
    mean(k, :) = NaN; info.status(k) = 2; info.message{k} = err.message; info.residual(k) = NaN;
  end
end
okrows = info.status < 2;
if any(~okrows)
    warning('BrouwerLyddane:rowsFailed', '%d of %d rows not solved (NaN, info.status = 2; first: row %d: %s).', ...
            sum(~okrows), N, find(~okrows, 1), info.message{find(~okrows, 1)});
end
bl_warn_rows(mean(okrows, :), opt, find(okrows));   % near-critical / near-180 deg / perigee warnings, once
end

function iterate_error(ierr, k, it, km, mirror)
% An error of bl_mean2osc at an iterate: the input row was valid, so it says something about the iteration.
if ~strncmp(ierr.identifier, 'BrouwerLyddane:', 15), rethrow(ierr); end
msg = regexprep(ierr.message, '^Row \d+: ', '');
if strcmp(ierr.identifier, 'BrouwerLyddane:retrograde') && ~mirror
    error('BrouwerLyddane:retrograde', 'Row %d, iteration %d: the mean-element iterate: %s', k, it, msg);
end
error('BrouwerLyddane:noconv', 'Row %d: the iteration diverged at iteration %d (iterate a = %g km, e = %g: %s)', ...
      k, it, km(1), km(2), msg);
end

function q = kep2equ(k)
t = tan(k(3)/2);
q = [k(1), k(2)*cos(k(5) + k(4)), k(2)*sin(k(5) + k(4)), t*cos(k(4)), t*sin(k(4)), k(4) + k(5) + k(6)];
end

function k = equ2kep(q)
e = hypot(q(2), q(3)); i = 2*atan(hypot(q(4), q(5)));
O = atan2(q(5), q(4)); pa = atan2(q(3), q(2));
k = [q(1), e, i, O, pa - O, q(6) - pa];
end
