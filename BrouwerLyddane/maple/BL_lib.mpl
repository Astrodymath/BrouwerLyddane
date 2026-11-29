# BL_lib.mpl  --  common definitions for the Brouwer-Lyddane worksheets (read at the top of each worksheet)
#
# Conventions (all worksheets):
#   mu = Re = 1 (lengths in Earth radii). Delaunay variables l, g, h, L, G, H with L = sqrt(a), G = L*eta, H = G*c.
#   Hamiltonian  H = -1/(2 L^2) + V,   V = sum_n Jn / r^(n+1) * P_n(sin(latitude)),  sin(latitude) = sI*sin(f+g).
#   (Brouwer 1959 uses F = -H, k2 = J2/2, k4 = -3/8 J4, A30 = -J3, A50 = -J5; we never use his formulas as input.)
#   Independent symbols: L, e, c, eta, sI, f, g, l.  eta = sqrt(1-e^2) and sI = sqrt(1-c^2) are kept as SYMBOLS and
#   differentiated by the chain rule (Pe, Pc below): every expression stays rational in L, e, c, eta, sI and
#   polynomial in the trigonometric functions, so zero tests and divisions are exact polynomial arithmetic.
#   f = true anomaly, a function of (l, e): df/dl = rho^2/eta^3, df/de|_l = sin f (2 + e cos f)/eta^2 (Brouwer eq. 5).
#   Tc, Tcp: the Phipps critical-inclination function T2(c) and its derivative dT2/dc (used only in BL_4).
#
# Nothing here comes from a paper except the definitions of the problem itself.

interface(warnlevel = 0):
# Worksheets are read one after another in ONE session (BL_run_all.mpl; restart cannot be used inside a read file).
# Make sure that the symbols of the problem are free names (R2 review, finding 1).
unassign('phi', 'phiE', 'T', 'Tc', 'Tcp', 'beta', 'a', 'l', 'f', 'g', 'L', 'e', 'c', 'eta', 'sI',
         'A', 'B', 'q', 'res', 'k', 'C', 'S', 'R'):
BL_t0 := time():

rho := 1 + e*cos(f):                 # a/r * eta^2
r   := L^2*eta^2/rho:                # radius
nmo := 1/L^3:                        # Keplerian mean motion n = dH0/dL, H0 = -1/(2 L^2)

# ---- partial derivatives at fixed f, then the Delaunay derivatives (l, g, L, G, H) ----
Pe := X -> diff(X, e) - e/eta*diff(X, eta):
Pc := X -> diff(X, c) - c/sI*diff(X, sI) + Tcp*diff(X, Tc):
fl := rho^2/eta^3:
fe := sin(f)*(2 + e*cos(f))/eta^2:
Dl := X -> diff(X, l) + fl*diff(X, f):              # d/dl  at fixed L, G, H, g
De := X -> Pe(X) + fe*diff(X, f):                   # d/de  at fixed l (and c)
DL := X -> diff(X, L) + eta^2/(e*L)*De(X):          # d/dL  at fixed G, H, l, g   (e changes, a = L^2)
DG := X -> -eta/(e*L)*De(X) - c/(L*eta)*Pc(X):      # d/dG  at fixed L, H, l, g   (e and c change)
DH := X -> Pc(X)/(L*eta):                           # d/dH  at fixed L, G, l, g   (c changes)
Dg := X -> diff(X, g):
PB := (F, Gf) -> Dl(F)*DL(Gf) + Dg(F)*DG(Gf) - DL(F)*Dl(Gf) - DG(F)*Dg(Gf):   # {F, G} (h-free functions)

# ---- zonal potential, Legendre polynomials from Rodrigues' formula ----
PLeg := proc(k::posint, x) local t; eval(expand(diff((t^2 - 1)^k, t $ k)/(2^k*k!)), t = x) end proc:
V := (k, Jk) -> Jk/r^(k + 1)*PLeg(k, sI*sin(f + g)):

# ---- reduction modulo eta^2 = 1 - e^2 and sI^2 = 1 - c^2 (trigonometric functions frozen) ----
RedPow := proc(P, x, x2) local Q, k;
  Q := frontend(expand, [P]);
  if Q = 0 then return 0 end if;
  if ldegree(Q, x) < 0 then error "RedPow: negative power of %1", x end if;
  frontend(expand, [add(coeff(Q, x, k)*x2^iquo(k, 2)*x^irem(k, 2), k = 0 .. degree(Q, x))]);
end proc:
Red := proc(X) local Y; Y := normal(X);
  normal(RedPow(RedPow(numer(Y), eta, 1 - e^2), sI, 1 - c^2)/denom(Y));
end proc:

# ---- average over the mean anomaly:  <X>_l = (1/2Pi) Int X dl,  dl = eta^3/rho^2 df ----
# X: polynomial in cos, sin of (f, g, multiples), times powers of rho (the r^-k of the potential), free of l.
# Method: cos f -> C, sin f -> S; odd powers of S average to 0; S^2 -> 1 - C^2; then C = (R - 1)/e, R = rho,
# and (1/2Pi) Int rho^p df = sum_m binom(p,2m) binom(2m,m) (e/2)^(2m) (p >= 0), 1/eta (p = -1), 1/eta^3 (p = -2).
AvgL := proc(X) local Y, num, den, tot, k, q, qn, qd, dg, cst, qr, out, j, p, m, co, C, S, R, CG, SG;
  if X = 0 then return 0 end if;
  if has(X, l) then error "AvgL: the argument depends explicitly on l" end if;
  Y := expand(X*eta^3/rho^2);
  Y := subs({cos(f) = C, sin(f) = S}, Y);
  if has(Y, f) then error "AvgL: f left after the trigonometric expansion" end if;
  Y := normal(Y);
  num := expand(numer(Y)); den := denom(Y);
  tot := add(coeff(num, S, 2*k)*(1 - C^2)^k, k = 0 .. iquo(degree(num, S), 2));
  q := normal(tot/den);
  qn := expand(numer(q)); qd := denom(q);
  dg := degree(expand(qd), C);
  cst := normal(qd/(1 + e*C)^dg);
  if has(cst, C) then error "AvgL: denominator is not a power of rho: %1", qd end if;
  qr := expand(subs(C = (R - 1)/e, qn));
  out := 0;
  for j from ldegree(qr, R) to degree(qr, R) do
    co := coeff(qr, R, j); p := j - dg;
    if p >= 0 then out := out + co*add(binomial(p, 2*m)*binomial(2*m, m)*(e/2)^(2*m), m = 0 .. iquo(p, 2));
    elif p = -1 then out := out + co/eta;
    elif p = -2 then out := out + co/eta^3;
    else error "AvgL: rho^(%1) is not tabulated", p end if;
  end do;
  # Canonical form in g (found in the first Maple run, 2026-11-25): the result is a polynomial in cos(g), sin(g);
  # reduce sin(g)^2 -> 1 - cos(g)^2 so that cos(g)^2 + sin(g)^2 = 1 is applied. Without this, V2bar kept
  # 3c^2 (cos(g)^2 + sin(g)^2) - 3 (cos(g)^2 + sin(g)^2) + 2 instead of 3c^2 - 1: numerically equal, but g stayed in
  # the secular rates and the critical divisor 1 - 5c^2 stayed hidden (T-form and Phipps form not applied).
  out := normal(subs({cos(g) = CG, sin(g) = SG}, Red(out/cst)));
  if has(out, g) then error "AvgL: g left outside cos(g), sin(g)" end if;
  if has(denom(out), {CG, SG}) then error "AvgL: cos(g) or sin(g) in a denominator" end if;
  Red(subs({CG = cos(g), SG = sin(g)}, RedPow(numer(out), SG, 1 - CG^2)/denom(out)));
end proc:

# ---- antiderivative in f of a trigonometric polynomial (linear Fourier form, no integration constant) ----
# returns [c0, P] with  Int Y df = c0*f + P,  P a sum of sin/cos(k f + m g)/k, k <> 0 (Brouwer's convention:
# no f-free term in the periodic part).
IntF := proc(Y) local Z, c0, P;
  # distribute after combine (trig functions frozen), so that the f-free terms are separate summands (R2, finding 5)
  Z := frontend(expand, [combine(expand(normal(Y)), trig)]);
  if type(Z, `+`) then c0 := select(t -> not has(t, f), Z) elif has(Z, f) then c0 := 0 else c0 := Z end if;
  P := int(Z - c0, f);
  if type(P, `+`) and select(t -> not has(t, f), P) <> 0 then error "IntF: f-free term in the antiderivative" end if;
  [c0, P];
end proc:

# ---- numerical tools for the self-checks ----
BL_npass := 0: BL_nfail := 0: BL_nerr := 0:   # BL_nerr: errors found in the PRINTED literature (BL_6)
BL_subs := proc(X, pt) eval(eval(X, [eta = sqrt(1 - e^2), sI = sqrt(1 - c^2), beta = 1/(1 + sqrt(1 - e^2)),
                     T = 1/(1 - 5*c^2), Tc = 1/(1 - 5*c^2), Tcp = 10*c/(1 - 5*c^2)^2, L = sqrt(a)]), pt) end proc:
BL_pts := [[a = 13/7, e = 2/7, c = 3/11, f = 5/9, g = 7/5, l = 1/3],
           [a = 3, e = 3/5, c = -5/8, f = -2, g = 1/4, l = 2],
           [a = 21/10, e = 1/20, c = 9/10, f = 3, g = -1, l = -1/2]]:
BL_Jv := [J2 = 1/1000, J3 = -2/10^6, J4 = -3/(2*10^6), J5 = -2/10^7]:
# exact identity test: |X| < 1e-35 at three rational points with 50 digits (all terms are O(1e-3) or smaller)
BL_assert := proc(label::string, X) global BL_npass, BL_nfail; local p, v, w;
  w := 0;
  for p in BL_pts do v := abs(evalf[50](BL_subs(X, [op(p), op(BL_Jv)]))); w := max(w, v) end do;
  if w < 1e-35 then BL_npass := BL_npass + 1; printf("PASS  %-46s max |residual| %.1e\n", label, w);
  else BL_nfail := BL_nfail + 1; printf("FAIL  %-46s max |residual| %.3e\n", label, w) end if;
end proc:
BL_iszero_quiet := proc(X) local p, w; w := 0;
  for p in BL_pts do w := max(w, abs(evalf[50](BL_subs(X, [op(p), op(BL_Jv)])))) end do; evalb(w < 1e-35) end proc:
# exact identity test by rational arithmetic (mirror of exact_equal in sympy/sy_lib.py): no rounding, no symbolic
# reduction. X is evaluated exactly at 6 random rational points of the rational parametrization
#   e = 2t/(1 + t^2), eta = (1 - t^2)/(1 + t^2), beta = 1/(1 + eta)    (0 < t < 1, so eta = +sqrt(1 - e^2)),
#   c = (1 - u^2)/(1 + u^2), sI = 2u/(1 + u^2)                         (0 < u < 1, so sI = +sqrt(1 - c^2)),
#   T = Tc = 1/(1 - 5c^2), Tcp = dTc/dc, L = s, a = s^2 (1 < s < 4), cos f, sin f and cos g, sin g from the same
#   parametrization of the circle, J2 > 0, J3, J4, J5 of random sign; each coordinate is one of 2^40 rationals;
# and independent random rationals for f and l where they appear outside a sine or cosine (a function polynomial in
# f is identically zero exactly when it is zero with that f replaced by an independent variable: f is
# transcendental over the functions of cos f and sin f). cos(p f + q g) and sin(p f + q g) are the real and
# imaginary parts of (cos f + I sin f)^p (cos g + I sin g)^q. After clearing denominators X is a polynomial of some
# degree d in the parameters; if it were not zero, the chance that it vanishes at all six points is at most
# (d/2^40)^6, below 1e-36 for any d below 10^6 (Schwartz-Zippel).
BL_mkxpts := proc() local rr, sg, k, t, u, wf, wg, s, et, cv, F, Lr, pts;
  randomize(20261125);
  rr := rand(1 .. 2^40 - 1); sg := rand(0 .. 1);
  pts := [];
  for k to 6 do
    t := rr()/2^40; u := rr()/2^40; wf := rr()/2^40; wg := rr()/2^40; s := 1 + 3*rr()/2^40;
    F := 6*rr()/2^40 - 3; Lr := 6*rr()/2^40 - 3;
    et := (1 - t^2)/(1 + t^2); cv := (1 - u^2)/(1 + u^2);
    pts := [op(pts), [[a = s^2, L = s, e = 2*t/(1 + t^2), eta = et, beta = 1/(1 + et), c = cv, sI = 2*u/(1 + u^2),
                       T = 1/(1 - 5*cv^2), Tc = 1/(1 - 5*cv^2), Tcp = 10*cv/(1 - 5*cv^2)^2, f = F, l = Lr,
                       J2 = rr()/2^40, J3 = (2*sg() - 1)*rr()/2^40, J4 = (2*sg() - 1)*rr()/2^40,
                       J5 = (2*sg() - 1)*rr()/2^40],
                      [(1 - wf^2)/(1 + wf^2), 2*wf/(1 + wf^2), (1 - wg^2)/(1 + wg^2), 2*wg/(1 + wg^2)]]];
  end do;
  pts;
end proc:
BL_xpts := BL_mkxpts():
BL_xval := proc(X, pt) local trs, tv, at, A, pf, qg, z, Y;
  trs := [op(indets(X, specfunc(anything, {cos, sin})))];
  tv := [];
  for at in trs do
    A := expand(op(1, at)); pf := coeff(A, f); qg := coeff(A, g);
    if not (type(pf, integer) and type(qg, integer)) or expand(A - pf*f - qg*g) <> 0 then
      error "BL_xval: the angle of %1 is not p f + q g", at;
    end if;
    z := expand((pt[2][1] + I*pt[2][2])^pf*(pt[2][3] + I*pt[2][4])^qg);
    tv := [op(tv), at = `if`(op(0, at) = cos, Re(z), Im(z))];
  end do;
  Y := `if`(tv = [], X, subs(tv, X));          # the rates have no trigonometric functions
  Y := eval(Y, pt[1]);
  if not type(Y, rational) then error "BL_xval: not an exact rational number: %1", Y end if;
  Y;
end proc:
BL_xzero := proc(X) local p; for p in BL_xpts do if BL_xval(X, p) <> 0 then return false end if end do; true end proc:
BL_exact := proc(label::string, X) global BL_npass, BL_nfail;
  if BL_xzero(X) then BL_npass := BL_npass + 1; printf("PASS  %-46s (rational arithmetic, 6 points)\n", label);
  else BL_nfail := BL_nfail + 1; printf("FAIL  %-46s not zero in exact arithmetic\n", label) end if;
end proc:
# a boolean check
BL_true := proc(label::string, ok::boolean) global BL_npass, BL_nfail;
  if ok then BL_npass := BL_npass + 1; printf("PASS  %s\n", label);
  else BL_nfail := BL_nfail + 1; printf("FAIL  %s\n", label) end if;
end proc:
# comparison with the 30-digit reference value (sympy mirror) at the test point TP of BL_reference_values.mpl
BL_check := proc(label::string, X, ref) global BL_npass, BL_nfail; local v, rel;
  Digits := 40;   # the difference v - ref is formed at 40 digits (Digits is restored when the procedure returns)
  v := evalf(BL_subs(X, TP)); rel := abs(v - ref)/abs(ref);
  if rel < 1e-24 then BL_npass := BL_npass + 1; printf("PASS  %-46s %+.20e (rel. diff %.1e)\n", label, v, rel);
  else BL_nfail := BL_nfail + 1; printf("FAIL  %-46s %+.20e  reference %+.20e\n", label, v, ref) end if;
end proc:
# Structural checks (added after the first Maple run): a numerical identity test cannot see a dependence that is
# identically constant (such as cos(g)^2 + sin(g)^2), so the symbols and the denominators are checked as well.
# BL_only: X contains no symbol outside the set 'allowed'.
BL_only := proc(label::string, X, allowed::set) global BL_npass, BL_nfail; local ex;
  ex := indets(X, name) minus allowed minus {Pi};
  if ex = {} then BL_npass := BL_npass + 1; printf("PASS  %-46s no other symbol\n", label);
  else BL_nfail := BL_nfail + 1; printf("FAIL  %-46s also contains %a\n", label, ex) end if;
end proc:
# BL_regular: the denominator of X does not vanish at the three test points with some coordinates replaced by
# the values in mods (e.g. [e = 0, c = 1]: regular at e = 0 and i = 0; [c = 1/sqrt(5)]: no critical divisor left).
BL_regular := proc(label::string, X, mods::list) global BL_npass, BL_nfail; local Dn, p, q, w, nm;
  Dn := denom(normal(X)); w := infinity; nm := map(lhs, mods);
  for p in BL_pts do
    q := [op(remove(t -> member(lhs(t), nm), p)), op(mods)];
    w := min(w, abs(evalf[50](BL_subs(Dn, [op(q), op(BL_Jv)]))));
  end do;
  if w > 1e-30 then BL_npass := BL_npass + 1; printf("PASS  %-46s min |denominator| %.1e\n", label, w);
  else BL_nfail := BL_nfail + 1; printf("FAIL  %-46s denominator vanishes at %a\n", label, mods) end if;
end proc:
BL_summary := proc(ws::string) global BL_npass, BL_nfail, BL_nerr;
  printf("\n%s: %d PASS, %d FAIL  (%.1f s)\n", ws, BL_npass, BL_nfail, time() - BL_t0);
  if BL_nerr > 0 then printf("%s: %d ERROR line(s) = errors in the printed source, not in this derivation\n", ws, BL_nerr) end if;
  printf("\n");
  if BL_nfail > 0 then printf("*** %s HAS FAILURES: do not use its output ***\n", ws) end if;
end proc:

# ---- conditioning (rc4): cancel the factors eta^2 = 1 - e^2 hidden in a numerator, group by group ----
# The mirror of cancel_eta in sympy/sy_lib.py. The numerator N must be reduced in eta (RedPow), so that every
# coefficient is P + eta Q with P, Q polynomials in e. A factor eta^2 then appears only as (1 - e^2)^j expanded in
# powers of e; such a polynomial loses up to ((1 + e^2)/(1 - e^2))^j in relative precision in floating point
# (2e10 for lp_edl at e = 0.95 in rc3), although the function itself is harmless; an expanded (1 - e^2)^j in the
# denominator does the same (the secular rates of rc3).
#  1. every factor 1 - e^2 of the denominator Dn is written as eta^2, so that Dn = D0 eta^K;
#  2. N is split into groups N = sum_m mono_m (P_m + eta Q_m), mono_m a monomial in all names and functions other
#     than e and eta (J's, c, sI, beta, T, Tc, Tcp, L, a, cos and sin of the angles);
#  3. in each group, while K_m > 0 and 1 - e^2 divides P_m: (P_m, Q_m) -> (Q_m, P_m/(1 - e^2)), K_m -> K_m - 1
#     (K_m starts at K). In Q[e, eta]/(eta^2 + e^2 - 1), eta divides P + eta Q exactly when 1 - e^2 divides P.
# Result: sum_m mono_m (P_m + eta Q_m)/eta^K_m / D0, Kmax = max_m K_m.
# Each K_m is minimal by construction (the loop stops only when 1 - e^2 no longer divides P_m), but that alone does
# not make Kmax a property of the function: the groups are not algebraically independent (beta = 1/(1 + eta),
# cos^2 + sin^2 = 1, sI^2 = 1 - c^2). The real test is the coefficient of eta^-Kmax at e = 1,
#   lead = sum over the groups with K_m = Kmax of mono_m P_m(e = 1), with beta = 1,
# stored as its largest absolute value at the three points BL_pts: KETA[nm] = [Kmax, max |lead|]. If lead does not
# vanish, eta^Kmax f has a nonzero limit as e -> 1 and no form of f with a lower power of eta exists: the
# cancellation is complete. BL_keta checks this, and measures the order of the pole numerically (BL_poleorder),
# independently of the form. KETA_expected holds the pole orders (properties of the functions, not of a form).
# First Maple run (2026-11-25): the Maple forms are complete for all 19 functions. The rc4 sympy forms of the three
# dz functions keep one power of eta more than the pole order (eta^5, eta^7, eta^7 for poles 4, 6, 6: there the
# cancellation runs across groups, through beta = 1/(1 + eta)); the rc4 version of this check expected the sympy
# powers and reported 6 FAIL, an error of the check, not of the forms.
KETA := table():
KETA_expected := table(["SP_da" = 6, "SP_de" = 4, "SP_edl" = 3, "SP_dI" = 4, "SP_sdh" = 4, "SP_dz" = 4,
                        "LP_de" = 4, "LP_edl" = 3, "LP_dI" = 6, "LP_sdh" = 6, "LP_dz" = 6,
                        "LPP_de" = 4, "LPP_edl" = 3, "LPP_dI" = 6, "LPP_sdh" = 6, "LPP_dz" = 6,
                        "SEC_dsl" = 7, "SEC_dsg" = 8, "SEC_dsh" = 8]):   # pole orders at e -> 1
KETA_form := table():                              # the conditioned forms, for BL_poleorder
CancelEtaG := proc(N0, D0, nm::string)
  local Dn, j, K, Dr, Nf, frl, nml, Nz, vars, cl, mons, k, cf, P, Q, kk, out, Ks, fin, Km, lead, w, p;
  global KETA, KETA_form;
  Dn := D0; j := 0;
  while frontend(rem, [Dn, 1 - e^2, e]) = 0 do Dn := frontend(quo, [Dn, 1 - e^2, e]); j := j + 1 end do;
  Dn := Dn*eta^(2*j);
  K := degree(Dn, eta);
  Dr := normal(Dn/eta^K);
  Nf := frontend(expand, [N0]);
  if has(Dr, eta) or degree(Nf, eta) > 1 then      # not of the expected shape: left unchanged, BL_keta reports FAIL
    printf("      %-10s NOT of the form (P + eta Q)/(D0 eta^K): left unchanged\n", nm);
    KETA[nm] := [-1, 0.]; KETA_form[nm] := N0/D0;
    return N0/D0;
  end if;
  # the functions (cos(g), sin(2*g), cos(f), ...) are replaced by names for coeffs, and put back afterwards
  frl := [op(indets(Nf, function))];
  nml := [seq(cat(`BLfz_`, k), k = 1 .. nops(frl))];
  Nz := subs(zip(`=`, frl, nml), Nf);
  vars := indets(Nz, name) minus {e, eta};
  cl := [coeffs(Nz, vars, 'mons')]; mons := [mons];
  out := 0; Ks := []; fin := [];
  for k to nops(cl) do
    cf := expand(cl[k]);
    P := coeff(cf, eta, 0); Q := coeff(cf, eta, 1);
    if expand(cf - P - eta*Q) <> 0 then error "%1: a group is not reduced in eta", nm end if;
    kk := K;
    while kk > 0 and rem(P, 1 - e^2, e) = 0 do
      P, Q := Q, expand(quo(P, 1 - e^2, e)); kk := kk - 1;
    end do;
    Ks := [op(Ks), kk];
    fin := [op(fin), [kk, subs(zip(`=`, nml, frl), mons[k]), P]];
    out := out + subs(zip(`=`, nml, frl), mons[k])*expand(P + eta*Q)/eta^kk;
  end do;
  Km := max(op(Ks));
  # the coefficient of eta^-Km at e = 1 (beta = 1 there); its largest absolute value at the points BL_pts
  lead := eval(add(`if`(fin[k][1] = Km, fin[k][2]*eval(fin[k][3], e = 1), 0), k = 1 .. nops(fin)), beta = 1);
  if has(lead, {e, eta, beta}) then error "%1: the coefficient at e = 1 still depends on e, eta or beta", nm end if;
  w := 0;
  for p in BL_pts do w := max(w, abs(evalf[50](BL_subs(lead, [op(p), op(BL_Jv)])))) end do;
  KETA[nm] := [Km, evalf(w)];
  KETA_form[nm] := out/Dr;
  printf("      %-10s %d factor(s) 1 - e^2 written as eta^2; eta^%d -> eta^%d (%d groups, eta^%d .. eta^%d)\n",
         nm, j, K, Km, nops(Ks), min(op(Ks)), Km);
  out/Dr;
end proc:
# order of the pole of X at e -> 1, measured numerically: X eta^q tends to a nonzero limit for q = the order.
# X is evaluated on the curve e = sqrt(1 - eta^2), beta = 1/(1 + eta), at eta = 1e-6 and 1e-8 (80 digits), at the
# first point of BL_pts (without its e); the order is the slope of log10|X| against -log10(eta). It does not depend
# on the form of X (mirror of pole_order in sympy/sy_lib.py).
BL_poleorder := proc(X) local p, q, Y, v, lg;
  Digits := 80;   # restored when the procedure returns
  p := remove(t -> evalb(lhs(t) = e), BL_pts[1]);
  Y := eval(X, [e = sqrt(1 - eta^2), beta = 1/(1 + eta), sI = sqrt(1 - c^2), T = 1/(1 - 5*c^2),
                Tc = 1/(1 - 5*c^2), Tcp = 10*c/(1 - 5*c^2)^2, L = sqrt(a)]);
  Y := eval(Y, [op(p), op(BL_Jv)]);
  lg := [];
  for q in [6, 8] do
    v := evalf(eval(Y, eta = 10^(-q)));
    if not type(v, numeric) then error "BL_poleorder: the value is not a number: %1", v end if;
    lg := [op(lg), evalf(log10(abs(v)))];
  end do;
  evalf[10]((lg[2] - lg[1])/2);
end proc:
# two checks per function: (1) Kmax as sympy and the coefficient of eta^-Kmax at e = 1 nonzero (zero for dz);
# (2) the order of the pole at e -> 1, measured numerically, = Kmax (Kmax - 1 for dz)
BL_keta := proc(nm::string) global BL_npass, BL_nfail, KETA, KETA_expected, KETA_form;
  local K, w, ok, q;
  K := KETA[nm][1]; w := KETA[nm][2];
  # complete: the form keeps eta^K with K = the pole order, and its coefficient of eta^-K at e = 1 does not vanish
  ok := evalb(K = KETA_expected[nm]) and evalb(w > 1e-30);
  if ok then BL_npass := BL_npass + 1; printf("PASS  ") else BL_nfail := BL_nfail + 1; printf("FAIL  ") end if;
  printf("%-10s eta^%d left (pole order %d); coefficient of eta^-%d at e = 1 nonzero: max |.| %.1e\n",
         nm, K, KETA_expected[nm], K, w);
  q := BL_poleorder(KETA_form[nm]);
  if abs(q - K) < 0.01 then BL_npass := BL_npass + 1; printf("PASS  ") else BL_nfail := BL_nfail + 1; printf("FAIL  ") end if;
  printf("%-10s pole order at e -> 1 measured numerically = %d (%.4f)\n", nm, K, q);
end proc:
