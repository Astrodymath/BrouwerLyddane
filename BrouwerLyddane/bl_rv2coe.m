function k = bl_rv2coe(r, v, mu)
%BL_RV2COE  Keplerian elements from Cartesian position and velocity (two-body), elliptic orbits.
%   k = bl_rv2coe(r, v)          mu of bl_options() (EGM2008, km^3/s^2)
%   k = bl_rv2coe(r, v, mu)
%   r [km], v [km/s] : N-by-3 (one state per row); k : N-by-6 [a e i raan argp M] (km, rad).
%   Equatorial orbits: raan = atan2(h_x, -h_y) is then undefined in principle; the angles are returned
%   consistently (argp + raan and M stay correct). Errors: BrouwerLyddane:size, class, nonfinite, mu,
%   degenerate (r = 0 or a rectilinear state, h = 0), hyperbolic (energy >= 0).
if nargin < 3, o = bl_options(); mu = o.mu; end
r = bl_check_array(r, 3, 'r', '[x y z]'); v = bl_check_array(v, 3, 'v', '[vx vy vz]');
if size(r, 1) ~= size(v, 1), error('BrouwerLyddane:size', 'r and v must have the same number of rows.'); end
if ~(isnumeric(mu) && isscalar(mu) && isreal(mu) && isfinite(mu) && mu > 0)
    error('BrouwerLyddane:mu', 'mu must be a positive finite scalar [km^3/s^2].');
end
k = zeros(size(r,1), 6);
for j = 1:size(r, 1)
    x = r(j,:); X = v(j,:);
    if ~all(isfinite([x X])), error('BrouwerLyddane:nonfinite', 'Row %d: r and v must be finite.', j); end
    rn = norm(x); h = cross(x, X); hn = norm(h);
    if ~(rn > 0), error('BrouwerLyddane:degenerate', 'Row %d: r = 0.', j); end
    if ~(hn > 0), error('BrouwerLyddane:degenerate', 'Row %d: rectilinear state (r x v = 0): no orbital plane.', j); end
    en = dot(X, X)/2 - mu/rn;
    if ~(en < 0), error('BrouwerLyddane:hyperbolic', 'Row %d: the state is not elliptic (energy >= 0).', j); end
    a = 1/(2/rn - dot(X, X)/mu); ev = cross(X, h)/mu - x/rn; e = norm(ev);
    i = atan2(hypot(h(1), h(2)), h(3)); O = atan2(h(1), -h(2));
    Pv = [cos(O), sin(O), 0]; Qv = cross(h/hn, Pv);
    u = atan2(dot(x, Qv), dot(x, Pv)); w = atan2(dot(ev, Qv), dot(ev, Pv));
    f = u - w;
    E = 2*atan2(sqrt(1 - e)*sin(f/2), sqrt(1 + e)*cos(f/2));
    k(j,:) = [a, e, i, mod(O, 2*pi), mod(w, 2*pi), mod(E - e*sin(E), 2*pi)];
end
end
