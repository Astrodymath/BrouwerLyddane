# BL_3_LieHoriDeprit.mpl  --  the same problem by Lie-Hori-Deprit, generated independently
#
# Deprit's triangle with H = H0 + H1 + H2, H1 = V2 (order J2), H2 = V3 + V4 + V5 (+ nothing else at order J2^2):
#     K1 = H1 + {H0, W1}                               ->  n dW/dl = V2 - K1,  K1 = <V2>_l
#     K2 = H2 + {H1, W1} + 1/2 {{H0, W1}, W1} + {H0, W2}
#        = H2 + 1/2 {H1 + K1, W1} + {H0, W2}          ->  K2 = < H2 + 1/2 {V2 + K1, W1} >_l
# with {F, G} = F_q G_p - F_p G_q.  The generator is a function of the NEW variables only (no mixing of old and
# new), and it contains the equation of the centre phi = f - l, which is NOT periodic in f alone:
#     W = A*phi + B(f, g),   A = K1/n.
# Averages of phi * (periodic) are taken by parts in l (phi is l-periodic):
#     <phi V2_l> = -<V2 phi_l>,    V2_g = n d/dl(B_g)  =>  <phi V2_g> = -n <B_g phi_l>.
# A direct numerical quadrature (phi from Kepler's equation) checks this independently at the end.
# Output: BL_3.m (W_Lie, K2).
read "BL_lib.mpl":
read "BL_reference_values.mpl":
read "BL_1.m":
read "BL_2.m":      # only for the comparison with von Zeipel
printf("\n==== BL_3: Lie-Hori-Deprit ====\n");

V2 := V(2, J2):
res := IntF(V2*eta^3/rho^2):       # Int V2 dl = c0 f + P
K1 := res[1]:
BL_assert("K1 = <V2>_l", K1 - AvgL(V2));
A := K1/nmo:
B := res[2]/nmo:
WL := A*(f - l) + B:
BL_assert("Lie homological equation n W_l = V2 - K1", nmo*Dl(WL) - (V2 - K1));
BL_assert("W_Lie = -W1 (von Zeipel)", WL + W1);
BL_assert("V2_g = n d/dl (B_g)  (used in the by-parts step)", Dg(V2) - nmo*Dl(Dg(B)));

phiE := f - l:                      # not 'phi': that name is an argument of the generated code (BL_5)
t1 := time():
# {K1, W}: K1 depends on momenta only, and W_l, W_g contain no explicit phi
T_bar := AvgL(PB(K1, WL)):
# {V2, A phi} = A {V2, phi} + phi {V2, A};   {V2, A} = V2_l A_L + V2_g A_G
T_A   := A*AvgL(PB(V2, phiE)):
T_phi := -DL(A)*AvgL(V2*Dl(phiE)) - DG(A)*nmo*AvgL(Dg(B)*Dl(phiE)):
T_B   := AvgL(PB(V2, B)):
printf("brackets done (%.1f s)\n", time() - t1);
K2 := Red((T_bar + T_A + T_phi + T_B)/2):
BL_check("K2 (J2^2 part), Lie-Hori-Deprit", K2, REF_K2_LHD);
BL_assert("K2 (LHD) = H2* (von Zeipel), identically", K2 - F2);

# independent check of the by-parts averaging: direct quadrature over f, with l(f) from Kepler's equation
Kint := (PB(V2, WL) + PB(K1, WL))/2:
# l(f) = E - e sin E with E = f - 2 arctan(bt sin f/(1 + bt cos f)), bt = e/(1 + eta): smooth for all f
lofF := f - 2*arctan(e/(1 + eta)*sin(f)/(1 + e/(1 + eta)*cos(f))) - e*eta*sin(f)/(1 + e*cos(f)):
q := eval(BL_subs(Kint*eta^3/rho^2, [a = 2, e = 3/10, c = 1/3, g = 11/10, op(BL_Jv)]), l = eval(lofF, [eta = sqrt(1 - e^2), e = 3/10])):
q := eval(q, e = 3/10):
# periodic trapezoidal rule: the integrand is analytic and 2Pi-periodic, nearest singularity at |Im f| = arccosh(1/e)
# = 1.87, so 96 nodes give an error ~ exp(-1.87*96) ~ 1e-78; no symbolic preprocessing (R2, finding 3)
qN := unapply(q, f):
Kq := evalf[40](add(qN(-Pi + 2*Pi*(j + 1/2)/96), j = 0 .. 95)/96):
if not type(Kq, numeric) then error "BL_3: quadrature did not return a number" end if:
Kr := evalf[30](BL_subs(K2, [a = 2, e = 3/10, c = 1/3, g = 11/10, op(BL_Jv)])):
printf("direct quadrature <1/2{V2+K1,W}> = %.20e, by parts = %.20e, rel. diff %.1e\n", Kq, Kr, abs(Kq - Kr)/abs(Kr));
if abs(Kq - Kr)/abs(Kr) < 1e-18 then BL_npass := BL_npass + 1; printf("PASS  by-parts averaging confirmed by quadrature\n")
else BL_nfail := BL_nfail + 1; printf("FAIL  by-parts averaging vs quadrature\n") end if;

# Consequence: the long-period part of K2 equals H2lp, so the Lie long-period generator is W2lp = -S* (BL_2),
# and at the order of Brouwer-Lyddane the two routes give the same transformation.
save WL, K1, K2, "BL_3.m":
unassign('A', 'B', 'phiE', 'q', 'qN', 'res'):
BL_summary("BL_3");
