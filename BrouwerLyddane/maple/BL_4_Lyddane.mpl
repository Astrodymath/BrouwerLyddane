# BL_4_Lyddane.mpl  --  Lyddane's non-singular quantities, symbolic regularization, T-form, Phipps option
#
# Old (osculating) = new (mean) + delta, from the von Zeipel generators (BL_1: W1, BL_2: S*):
#   short period:  dL = W1_l, dG = W1_g, dl = -W1_L, dg = -W1_G, dh = -W1_H
#   long period:   dG = S*_g,            dl = -S*_L, dg = -S*_G, dh = -S*_H
# Lyddane (1963) needs  da, de, e*dl, dI, sinI*dh, dz = dl + dg + dh.  Brouwer's forms carry 1/e and 1/sinI;
# here they are removed SYMBOLICALLY:
#   * e:   numerator N = P + eta Q (after eta^2 -> 1 - e^2);  1 - eta = e^2 beta, beta = 1/(1 + eta), so
#          N/e^m = (P + Q)/e^m - e^(2-m) beta Q, and P + Q must be divisible by e^m (it is; checked).
#   * sI:  N = P2 + sI Q2,  P2/sI = sI P2/(1 - c^2): P2 must be divisible by 1 - c^2 (or by 1 - c, leaving
#          1/(1 + c): singular only at I = 180 deg -> mirror option).
# Conditioning (rc4): every factor eta^2 = 1 - e^2 hidden in the numerator is cancelled against the denominator,
#          group by group (CancelEtaG in BL_lib.mpl), after the T-form. Without it, lp_edl was a degree-16
#          polynomial in e over eta^3 (1 - e^2)^6, which loses up to ((1 + e^2)/(1 - e^2))^6 in relative precision
#          in floating point (2e10 at e = 0.95).
# T-form: powers of 1/(5c^2 - 1) are written as powers of T = 1/(1 - 5c^2) with the numerator expanded in
#          base (1 - 5c^2) (fewer cancellations in floating point).
# Phipps option: S* = Q + R T exactly (polynomial division in c), then T -> Tc = T2(c) (Phipps' function),
#          T' -> Tcp, so that the resonant terms stay finite at the critical inclination.
# Output: BL_4.m (tables SPr, LPt, LPP of final expressions).
read "BL_lib.mpl":
read "BL_reference_values.mpl":
read "BL_1.m":
read "BL_2.m":
printf("\n==== BL_4: Lyddane quantities, regularization, T-form, Phipps ====\n");

qn := ["da", "de", "edl", "dI", "sdh", "dz"]:
SPq := table(): LPq := table():
W1l := Dl(W1): W1g := Dg(W1):
SPq["da"]  := 2*L*W1l:
SPq["de"]  := eta^2/(e*L)*W1l - eta/(e*L)*W1g:
SPq["edl"] := -e*DL(W1):
SPq["dI"]  := c*W1g/(L*eta*sI):
SPq["sdh"] := -sI*DH(W1):
SPq["dz"]  := -(DL(W1) + DG(W1) + DH(W1)):
Sg := Dg(Sst):
LPq["de"]  := -eta/(e*L)*Sg:
LPq["edl"] := -e*DL(Sst):
LPq["dI"]  := c*Sg/(L*eta*sI):
LPq["sdh"] := -sI*DH(Sst):
LPq["dz"]  := -(DL(Sst) + DG(Sst) + DH(Sst)):
for k in qn do BL_check(cat("SP_", k, " (Brouwer form)"), SPq[k], eval(cat(`REF_SP_`, k))) end do:
for k in qn[2..6] do BL_check(cat("LP_", k, " (Brouwer form)"), LPq[k], eval(cat(`REF_LP_`, k))) end do:

# zero test: syntactic first, then a canonical trigonometric form, then numerically at 3 points (R2, finding 6)
zt := X -> evalb(frontend(expand, [X]) = 0 or frontend(expand, [combine(X, trig)]) = 0 or BL_iszero_quiet(X)):
Regularize := proc(X, nm::string, doSI::boolean := true)
  local Y, N, Dn, m, k, P, Q, PQ, j, P2, Q2, qq;
  Y := normal(X);
  N := numer(Y); Dn := denom(Y);
  m := ldegree(expand(Dn), e);  Dn := normal(Dn/e^m);
  k := ldegree(expand(Dn), sI); Dn := normal(Dn/sI^k);
  N := RedPow(RedPow(N, eta, 1 - e^2), sI, 1 - c^2);
  P := coeff(N, eta, 0); Q := coeff(N, eta, 1);
  if m > 0 then
    if m > 2 then error "%1: 1/e^%2", nm, m end if;
    PQ := frontend(expand, [P + Q]);
    for j from 0 to m - 1 do
      if not zt(coeff(PQ, e, j)) then error "%1: P + Q not divisible by e^%2", nm, m end if;
    end do;
    # the coefficients of e^0 .. e^(m-1) are zero (just tested), possibly only through a trigonometric identity:
    # drop them, so that no 1/e term with a zero coefficient can reach the generated code (0/0 at e = 0)
    PQ := frontend(expand, [PQ - add(coeff(PQ, e, j)*e^j, j = 0 .. m - 1)]);
    N := frontend(expand, [frontend(expand, [PQ/e^m]) - e^(2 - m)*beta*Q]);
  end if;
  P2 := coeff(N, sI, 0); Q2 := coeff(N, sI, 1);
  if k > 0 and not doSI then
    Dn := Dn*sI^k;
  elif k > 0 then
    if k > 1 then error "%1: 1/sI^%2", nm, k end if;
    if zt(frontend(rem, [P2, 1 - c^2, c])) then
      qq := frontend(quo, [P2, 1 - c^2, c]);
      N := frontend(expand, [sI*qq + Q2]);
    elif zt(frontend(rem, [P2, 1 - c, c])) then
      qq := frontend(quo, [P2, 1 - c, c]);
      N := frontend(expand, [sI*qq + (1 + c)*Q2]); Dn := Dn*(1 + c);
      printf("      %s: factor 1/(1 + cos I) remains (singular only at I = 180 deg)\n", nm);
    else error "%1: not divisible by 1 - c", nm end if;
  end if;
  printf("      %-10s 1/e^%d and 1/sinI^%d removed%s\n", nm, m, `if`(doSI, k, 0), `if`(k > 0 and not doSI, " (1/sinI kept)", ""));
  [N, Dn];                                        # numerator and denominator (CancelEtaG is applied by the caller)
end proc:

Tform := proc(N0, D0) local N, Dn, k, P, out, j, rm;    # takes and returns [numerator, denominator] (rc4)
  N := N0; Dn := D0; k := 0;
  while frontend(rem, [Dn, 5*c^2 - 1, c]) = 0 do Dn := frontend(quo, [Dn, 5*c^2 - 1, c]); k := k + 1 end do;
  if k = 0 then return [N, Dn] end if;
  P := frontend(expand, [N]); out := 0; j := 0;
  while P <> 0 do
    rm := frontend(rem, [P, 1 - 5*c^2, c]); P := frontend(quo, [P, 1 - 5*c^2, c]);
    out := out + rm*`if`(j <= k, T^(k - j), (1 - 5*c^2)^(j - k)); j := j + 1;
  end do;
  [(-1)^k*out, Dn];    # N/(5c^2 - 1)^k = (-1)^k N T^k
end proc:

printf("regularizing:\n");
SPr := table(): LPt := table():
for k in qn do
  SPr[k] := CancelEtaG(op(Regularize(SPq[k], cat("SP_", k))), cat("SP_", k));
  BL_check(cat("SP_", k, " (regular form)"), SPr[k], eval(cat(`REF_SP_`, k)));
  BL_assert(cat("SP_", k, " regular = Brouwer form"), SPr[k] - SPq[k]);
  BL_exact(cat("SP_", k, " regular = Brouwer form, exact"), SPr[k] - SPq[k]);
  BL_regular(cat("SP_", k, " regular at e = 0 and i = 0"), SPr[k], [e = 0, c = 1]);
  BL_keta(cat("SP_", k));
end do:
for k in qn[2..6] do
  LPt[k] := CancelEtaG(op(Tform(op(Regularize(LPq[k], cat("LP_", k))))), cat("LP_", k));
  BL_check(cat("LP_", k, " (regular T-form)"), LPt[k], eval(cat(`REF_LP_`, k)));
  BL_assert(cat("LP_", k, " regular T-form = Brouwer form"), LPt[k] - LPq[k]);
  BL_exact(cat("LP_", k, " regular T-form = Brouwer form, exact"), LPt[k] - LPq[k]);
  BL_regular(cat("LP_", k, " regular at e = 0 and i = 0"), LPt[k], [e = 0, c = 1]);
  BL_regular(cat("LP_", k, " critical divisor only in T"), LPt[k], [c = 1/sqrt(5)]);
  BL_keta(cat("LP_", k));
end do:

# ---- Phipps option ----
Sh := normal(Sst*(1 - 5*c^2)):
Nh := numer(Sh): Dh := denom(Sh):
if frontend(rem, [Dh, 5*c^2 - 1, c]) = 0 then error "S*(1 - 5c^2) still has the divisor" end if:
Qp := frontend(quo, [Nh, 1 - 5*c^2, c])/Dh:
Rp := frontend(rem, [Nh, 1 - 5*c^2, c])/Dh:
SP_ := Qp + Rp*Tc:                       # Tc = T2(c); Pc() carries dTc/dc = Tcp
BL_assert("S* = Q + R T exactly", eval(SP_, Tc = 1/(1 - 5*c^2)) - Sst);
Sgp := Dg(SP_):
LPP := table():
LPP["de"]  := -eta/(e*L)*Sgp:
LPP["edl"] := -e*DL(SP_):
LPP["dI"]  := c*Sgp/(L*eta*sI):
LPP["sdh"] := -sI*DH(SP_):
LPP["dz"]  := -(DL(SP_) + DG(SP_) + DH(SP_)):
printf("Phipps direct forms (e-regularized; used only for 55.4 < i < 124.6 deg):\n");
LPPraw := table():
for k in qn[2..6] do
  LPPraw[k] := LPP[k]:
  LPP[k] := CancelEtaG(op(Regularize(LPP[k], cat("LPP_", k), false)), cat("LPP_", k));
  BL_check(cat("LPP_", k, " with T2 -> T"), LPP[k], eval(cat(`REF_LP_`, k)));
  BL_assert(cat("LPP_", k, " with T2 -> T = Brouwer form"), LPP[k] - LPq[k]);
  BL_exact(cat("LPP_", k, " with T2 -> T = Brouwer form, exact"), LPP[k] - LPq[k]);
  BL_regular(cat("LPP_", k, " regular at e = 0"), LPP[k], [e = 0]);
  BL_regular(cat("LPP_", k, " finite at the critical inclination"), LPP[k], [c = 1/sqrt(5)]);
  BL_keta(cat("LPP_", k));
end do:

BL_true("negative control: the exact test sees J3 -> -J3 in LP_dz", not BL_xzero(eval(LPt["dz"], J3 = -J3) - LPq["dz"]));

# The checks above set Tc = 1/x and Tcp = 10c/x^2, Brouwer's slice, where the Phipps-specific content is invisible
# (referee R2 of rc9; mirror of sympy/sy_4_lyddane.py). Here Tc and Tcp are independent random rationals: the
# regularized and conditioned direct forms must equal the forms derived from S* = Q + R Tc before regularization
# (LPPraw), for any Tc and Tcp. This shows that the code matches its design; it says nothing about the design itself.
randomize(20261126):
rrg := rand(1 .. 2^40 - 1):
BL_gpts := [seq([map(q -> `if`(lhs(q) = Tc, Tc = 100*rrg()/2^40 - 50,
                          `if`(lhs(q) = Tcp, Tcp = 1000*rrg()/2^40 - 500, q)), p[1]), p[2]], p in BL_xpts)]:
BL_gzero := proc(X) local p; for p in BL_gpts do if BL_xval(X, p) <> 0 then return false end if end do; true end proc:
for k in qn[2..6] do
  BL_true(cat("LPP_", k, " = derivatives of Q + R Tc for independent Tc, Tcp, exact"), BL_gzero(LPP[k] - LPPraw[k]));
end do:
BL_true("negative control: the generic test sees Tc -> Tc (1 + 1e-4) in LPP_de",
        not BL_gzero(eval(LPP["de"], Tc = Tc*(1 + 1/10^4)) - LPPraw["de"]));
BL_true("negative control: the generic test sees Tcp -> Tcp (1 + 1e-4) in LPP_dz",
        not BL_gzero(eval(LPP["dz"], Tcp = Tcp*(1 + 1/10^4)) - LPPraw["dz"]));

save SPq, LPq, SPr, LPt, LPP, "BL_4.m":
BL_summary("BL_4");
