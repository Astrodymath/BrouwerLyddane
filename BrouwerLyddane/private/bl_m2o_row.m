function o = bl_m2o_row(m, opt, F, k, strict)
%BL_M2O_ROW  One row of bl_mean2osc (mean -> osculating), row number k for the messages.
%   strict = true (bl_mean2osc): the critical band (critical = 'brouwer') and the osculating result are checked.
%   strict = false (the iterates of bl_osc2mean): neither is checked, because an iterate may pass through the
%   band or map to a transiently non-elliptic osculating set on its way to the solution; bl_osc2mean checks the
%   band on the converged mean. The domain of the mean elements is always checked.
a = m(1); e = m(2); i = m(3); raan = m(4); argp = m(5); M = m(6);
if ~all(isfinite(m)), error('BrouwerLyddane:nonfinite', 'Row %d: mean elements must be finite (%s).', k, mat2str(m)); end
if ~(a > 0), error('BrouwerLyddane:a', 'Row %d: mean semi-major axis must be positive (got %g km).', k, a); end
if ~(e >= 0 && e < 1), error('BrouwerLyddane:e', 'Row %d: mean eccentricity must be in [0, 1) (got %g).', k, e); end
if ~(i >= 0 && i <= pi), error('BrouwerLyddane:i', 'Row %d: mean inclination must be in [0, pi] rad (got %g; degrees?).', k, i); end
if i > 179*pi/180 && strcmp(opt.retrograde, 'classical')
    % Lyddane's classical formulas carry 1/(1 + cos i) (and omega is undefined at exactly 180 deg): measured, the
    % classical branch loses accuracy from 175 deg and osc -> mean fails from about 178-179 deg (README)
    error('BrouwerLyddane:retrograde', ['Row %d: mean inclination %.4f deg is above 179 deg with retrograde = ' ...
          '''classical'': Lyddane''s classical formulas are singular at 180 deg; use bl_options(''retrograde'',''mirror'').'], ...
          k, i*180/pi);
end
i_in = i;
mirror = strcmp(opt.retrograde, 'mirror') && i > pi/2;
if mirror
    i = pi - i; raan = -raan;            % mirror orbit (reflection y -> -y): Lyddane (1963), Sec. 3(b)
end
A = a/opt.re;                            % the generated functions use mu = Re = 1
J2 = opt.J2; J3 = opt.J3; J4 = opt.J4; J5 = opt.J5;
c = cos(i); sI = sin(i);
eta = sqrt((1 - e)*(1 + e)); beta = 1/(1 + eta);
x = 1 - 5*c*c;
if strict && strcmp(opt.critical, 'brouwer') && abs(x) < opt.crit_tol
    error('BrouwerLyddane:critical', ['Row %d: mean inclination %.6f deg is inside the critical band ' ...
          '|1-5cos^2 i| < %g; use bl_options(''critical'',''phipps'').'], k, i_in*180/pi, opt.crit_tol);
end
T0 = 1/x;
direct = false;
if strcmp(opt.critical, 'phipps')
    [Tc, Tcp] = bl_t2(c);
    direct = (Tc - T0) ~= 0;             % Tc == T0 exactly in double precision for |x| > 0.6118 (i < 55.4, 73.8-106.2, > 124.6 deg)
end
f = bl_true_anomaly(M, e);
phi = wrapToPiLocal(f - M);              % equation of the centre, wrapped to [-pi, pi)
g = argp;
% short-period terms (first order in J2)
da  = F.sp_da(A, e, c, eta, sI, beta, f, g, phi, J2);
de  = F.sp_de(A, e, c, eta, sI, beta, f, g, phi, J2);
edl = F.sp_edl(A, e, c, eta, sI, beta, f, g, phi, J2);
dI  = F.sp_dI(A, e, c, eta, sI, beta, f, g, phi, J2);
sdh = F.sp_sdh(A, e, c, eta, sI, beta, f, g, phi, J2);
dz  = F.sp_dz(A, e, c, eta, sI, beta, f, g, phi, J2);
% long-period terms
if direct
    de  = de  + F.lpp_de(A, e, c, eta, sI, beta, Tc, Tcp, g, J2, J3, J4, J5);
    edl = edl + F.lpp_edl(A, e, c, eta, sI, beta, Tc, Tcp, g, J2, J3, J4, J5);
    dI  = dI  + F.lpp_dI(A, e, c, eta, sI, beta, Tc, Tcp, g, J2, J3, J4, J5);
    sdh = sdh + F.lpp_sdh(A, e, c, eta, sI, beta, Tc, Tcp, g, J2, J3, J4, J5);
    dz  = dz  + F.lpp_dz(A, e, c, eta, sI, beta, Tc, Tcp, g, J2, J3, J4, J5);
else
    de  = de  + F.lp_de(A, e, c, eta, sI, beta, T0, g, J2, J3, J4, J5);
    edl = edl + F.lp_edl(A, e, c, eta, sI, beta, T0, g, J2, J3, J4, J5);
    dI  = dI  + F.lp_dI(A, e, c, eta, sI, beta, T0, g, J2, J3, J4, J5);
    sdh = sdh + F.lp_sdh(A, e, c, eta, sI, beta, T0, g, J2, J3, J4, J5);
    dz  = dz  + F.lp_dz(A, e, c, eta, sI, beta, T0, g, J2, J3, J4, J5);
end
% Lyddane's recombination (Lyddane 1963, eq. 8)
ep = e + de;
ao = a + opt.re*da;
eo = hypot(ep, edl);
Mo = atan2(ep*sin(M) + edl*cos(M), ep*cos(M) - edl*sin(M));
p = sin(i/2) + cos(i/2)*dI/2;
q = sdh/(2*cos(i/2));
io = 2*asin(min(hypot(p, q), 1));
raano = atan2(p*sin(raan) + q*cos(raan), p*cos(raan) - q*sin(raan));
z = M + argp + raan + dz;
argpo = z - Mo - raano;
if mirror
    io = pi - io; raano = -raano;
end
Mo = M + wrapToPiLocal(Mo - M);          % keep the revolution count of the input
o = [ao, eo, io, mod(raano, 2*pi), mod(wrapToPiLocal(argpo), 2*pi), Mo];
if strict && ~(all(isfinite(o)) && ao > 0 && eo < 1)
    error('BrouwerLyddane:output', ['Row %d: the osculating result is not an ellipse (a = %g km, e = %g): the mean ' ...
          'elements are far outside the domain of the theory.'], k, ao, eo);
end
end

function y = wrapToPiLocal(x)
y = mod(x + pi, 2*pi) - pi;
end
