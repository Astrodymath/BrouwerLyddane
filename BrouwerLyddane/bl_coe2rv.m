function [r, v] = bl_coe2rv(k, mu)
%BL_COE2RV  Cartesian position and velocity from Keplerian elements (two-body).
%   [r, v] = bl_coe2rv(k)        mu of bl_options() (EGM2008, km^3/s^2)
%   [r, v] = bl_coe2rv(k, mu)
%   k : N-by-6 [a e i raan argp M] (km, rad), elliptic (a > 0, 0 <= e < 1); r [km], v [km/s] : N-by-3.
if nargin < 2, o = bl_options(); mu = o.mu; end
k = bl_check_array(k, 6, 'k', '[a e i raan argp M]');
if ~(isnumeric(mu) && isscalar(mu) && isreal(mu) && isfinite(mu) && mu > 0)
    error('BrouwerLyddane:mu', 'mu must be a positive finite scalar [km^3/s^2].');
end
r = zeros(size(k,1), 3); v = r;
for j = 1:size(k, 1)
    a = k(j,1); e = k(j,2); i = k(j,3); O = k(j,4); w = k(j,5);
    if ~all(isfinite(k(j,:))), error('BrouwerLyddane:nonfinite', 'Row %d: elements must be finite.', j); end
    if ~(a > 0 && e >= 0 && e < 1)
        error('BrouwerLyddane:ellipse', 'Row %d: the orbit must be elliptic (a > 0, 0 <= e < 1).', j);
    end
    E = bl_kepler(k(j,6), e); cE = cos(E); sE = sin(E);
    eta = sqrt((1 - e)*(1 + e)); n = sqrt(mu/a^3);
    xp = a*(cE - e); yp = a*eta*sE; den = 1 - e*cE;
    vx = -a*n*sE/den; vy = a*n*eta*cE/den;
    cO = cos(O); sO = sin(O); ci = cos(i); si = sin(i); cw = cos(w); sw = sin(w);
    Pv = [cO*cw - sO*sw*ci, sO*cw + cO*sw*ci, sw*si];
    Qv = [-cO*sw - sO*cw*ci, -sO*sw + cO*cw*ci, cw*si];
    r(j,:) = xp*Pv + yp*Qv; v(j,:) = vx*Pv + vy*Qv;
end
end
