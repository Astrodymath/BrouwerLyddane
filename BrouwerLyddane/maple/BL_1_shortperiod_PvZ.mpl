# BL_1_shortperiod_PvZ.mpl  --  first order: averaged J2 potential and the short-period generator W1
#
# Von Zeipel (Brouwer 1959, Sec. 3): mixed-variable generator S = L'l + G'g + H'h + W1 + ...; at first order
#     n * dW1/dl = V2bar - V2,      V2bar = <V2>_l     (homological equation, H = -1/(2L^2) + V).
# The same equation (with the opposite sign of the generator) is the first order of Lie-Hori-Deprit, see BL_3.
# Output: BL_1.m (V2bar, W1).
read "BL_lib.mpl":
read "BL_reference_values.mpl":
printf("\n==== BL_1: first order (V2bar, W1) ====\n");

V2 := V(2, J2):
V2bar := AvgL(V2):
print(V2bar);
BL_assert("V2bar = -J2 (3c^2-1)/(4 a^3 eta^3)", V2bar - (-J2*(3*c^2 - 1)/(4*L^6*eta^3)));
BL_only("V2bar: symbols L, e, c, eta, J2 only (no g)", V2bar, {L, e, c, eta, J2});

# Int V2 dl = Int V2 eta^3/rho^2 df = c0*f + P
res := IntF(V2*eta^3/rho^2):
BL_assert("secular coefficient c0 = V2bar", res[1] - V2bar);
W1 := (V2bar*(l - f) - res[2])/nmo:
print(W1);
BL_assert("homological equation n W1_l = V2bar - V2", nmo*Dl(W1) - (V2bar - V2));
BL_check("W1", W1, REF_W1);

# Only now, for comparison: Brouwer's printed eq. (15) (sign F = -H, mu = 1, k2 = J2/2)
S1B := J2/2/(L*eta)^3*((-1/2 + 3/2*c^2)*(f - l + e*sin(f))
        + (3/2 - 3/2*c^2)*(sin(2*g + 2*f)/2 + e/2*sin(2*g + f) + e/6*sin(2*g + 3*f))):
BL_assert("W1 = Brouwer (1959) eq. (15)", W1 - S1B);
# The integration constant: any g-dependent, f-free term C(L,G,H,g) may be added to W1. Brouwer's convention
# (no f-free term) is the one used here; BL_2 shows that the long-period generator absorbs any other choice.

save V2bar, W1, "BL_1.m":
BL_summary("BL_1");
