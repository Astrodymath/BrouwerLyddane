function [T, Tp] = bl_t2(c)
%BL_T2  Phipps' smooth divisor T2 = (1 - exp(-100 x^2))/x, x = 1 - 5 c^2, and dT2/dc (exact derivative).
%   Phipps (1992), NPS thesis. The package puts T2 into the long-period generating function (S* = Q + R T2), which
%   is not the same map as Orekit's Phipps option (README, "The Phipps option"). T2 = 1/x in double precision
%   outside 55.4-73.8 and 106.2-124.6 deg.
x = 1 - 5*c*c;
if x == 0
    T = 0;
else
    T = -expm1(-100*x*x)/x;
end
if abs(x) < 1e-6
    dTdx = 100 - 15000*x*x;              % series: T2 = 100 x - 5000 x^3 + O(x^5); truncation 8.3e-21 relative at 1e-6
    % (the closed form below loses only a factor of about 3 to cancellation for small x; the series is needed
    %  only because the closed form is 0/0 at x = 0; rc3 switched at 1e-4: truncation 8.3e-13)
else
    dTdx = (200*x*x*exp(-100*x*x) + expm1(-100*x*x))/(x*x);
end
Tp = dTdx*(-10*c);
end
