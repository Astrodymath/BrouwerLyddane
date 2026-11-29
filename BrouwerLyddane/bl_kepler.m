function E = bl_kepler(M, e)
%BL_KEPLER  Eccentric anomaly E from the mean anomaly M (elliptic, 0 <= e < 1), elementwise.
%   E = bl_kepler(M, e) solves E - e sin E = M.
%   Method: Mikkola's cubic starter (S. Mikkola, Celest. Mech. 40, 329-334, 1987), written without the
%   cancellation of s = z - alpha/z (so that E = 0 exactly at M = 0), followed by Halley steps.
%   The starter error is at most about 3.6e-3 rad and 1.5e-3 relative (measured on a dense grid of (M, e) up to
%   e = 1 - 2^-52, check1b/gen/kepler_starter.py); Halley's method converges cubically, so at most three steps
%   reach the rounding level, including e -> 1 near M = 0, where Newton's method from
%   E0 = M or E0 = pi needs many steps or fails. The loop stops when |E - e sin E - M_r| <= 4 eps (1 + |M_r|);
%   the Halley step computed from that last residual is still applied.
%   M is reduced to [-pi, pi) first; the result keeps the revolution count of M.
if ~(isnumeric(M) && isreal(M) && isnumeric(e) && isreal(e))
    error('bl_kepler:class', 'M and e must be real numeric arrays.');
end
M = double(M); e = double(e);
if ~all(isfinite(M(:))) || ~all(isfinite(e(:)))
    error('bl_kepler:nonfinite', 'M and e must be finite.');
end
if any(e(:) < 0 | e(:) >= 1)
    error('bl_kepler:e', 'bl_kepler needs 0 <= e < 1.');
end
if isscalar(e), e = e*ones(size(M)); end
if isscalar(M), M = M*ones(size(e)); end
if ~isequal(size(M), size(e))
    error('bl_kepler:size', 'M and e must have the same size, or one of them must be scalar.');
end
E = zeros(size(M));
for j = 1:numel(M)
    E(j) = kepler1(M(j), e(j));
end
end

function E = kepler1(M, e)
k = floor((M + pi)/(2*pi))*2*pi;
Mr = M - k;
alpha = (1 - e)/(4*e + 0.5);
beta = 0.5*Mr/(4*e + 0.5);
if beta < 0 || (beta == 0 && 1/beta < 0)
    sgn = -1;
else
    sgn = 1;
end
z = nthroot(beta + sgn*sqrt(beta*beta + alpha^3), 3);
z2 = z*z;
s = 2*beta/(z2 + alpha + alpha*alpha/z2);
s = s - 0.078*s^5/(1 + e);
E = Mr + e*(3*s - 4*s^3);
tol = 4*eps*(1 + abs(Mr));
for it = 0:10
    se = sin(E); ce = cos(E);
    F = E - e*se - Mr;
    Fp = 1 - e*ce;
    E = E - F/(Fp - 0.5*F*e*se/Fp);
    if abs(F) <= tol
        E = E + k;
        return
    end
end
error('bl_kepler:noconv', 'bl_kepler did not converge (M = %g, e = %g).', M, e);
end
