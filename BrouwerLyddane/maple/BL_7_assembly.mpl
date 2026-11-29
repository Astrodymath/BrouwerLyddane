# BL_7_assembly.mpl  --  the hand-written parts of the MATLAB package, derived or verified symbolically, and an
# independent recomputation of every 30-digit reference value used by the MATLAB test T8 (../tests/vectors/ref30_*.csv,
# written by the sympy mirror sympy/sy_7_assembly.py). The mirror of sy_7_assembly.py.
#
# Part 1  anomalies: cos f, sin f, df/dl = rho^2/eta^3, df/de = sin f (2 + e cos f)/eta^2 (used in BL_lib) derived
#         from Kepler's equation; the half-angle forms of bl_true_anomaly.m and bl_rv2coe.m.
# Part 2  Lyddane's recombination (bl_mean2osc.m) equals Brouwer's first-order osculating elements, and its rotation
#         form is exact.
# Part 3  the mirror branch: the reflection y -> -y maps (i, raan, argp, M) to (pi - i, -raan, argp, M) (bl_coe2rv.m
#         formulas from rotation matrices), the zonal potential is invariant, W1 and S* are even in c = cos i, and the
#         corrections and rates have the parity that makes the mirror branch the same theory. The short-period
#         corrections are 2 Pi-periodic in f at fixed f - l (bl_true_anomaly.m returns f modulo 2 Pi).
# Part 4  Phipps' T2 (bl_t2.m): series, exact derivative, chain rule, the double-precision threshold.
# Part 5  EGM2008 constants of bl_options.m: J_n = -sqrt(2n+1) Cbar_n0; the doubles of ref30_constants.csv.
# Part 6  every reference value of ref30_*.csv recomputed here at 50 digits from the Maple derivation (BL_2.m, BL_4.m)
#         and Maple's own implementation of Kepler, coe2rv, T2 and the recombination; agreement to 1e-25 relative.
#         The references are values of the mathematical functions at exact inputs, not of a particular form of the
#         expressions, so the Maple forms (which differ from the sympy forms) must reproduce them.
# Reads BL_1.m, BL_2.m, BL_4.m (run BL_1, BL_2, BL_4 first: BL_run_all.mpl does).
read "BL_lib.mpl":
read "BL_reference_values.mpl":
read "BL_1.m":
read "BL_2.m":
read "BL_4.m":
printf("\n==== BL_7: hand-written parts, independent recomputation of the 30-digit references ====\n");
vdir := "../tests/vectors/":
if not FileTools:-Exists(cat(vdir, "ref30_constants.csv")) then
  error "reference files missing in %1: run BL_run_all.mpl from BrouwerLyddane/maple/", vdir end if:

# a numerical comparison (PASS/FAIL lines like the other worksheets; BL_true is in BL_lib.mpl)
BL_cmp := proc(label::string, w, tol) global BL_npass, BL_nfail;
  if evalf(w) <= tol then BL_npass := BL_npass + 1; printf("PASS  %-58s %.2e (tol %.0e)\n", label, evalf(w), tol);
  else BL_nfail := BL_nfail + 1; printf("FAIL  %-58s %.3e (tol %.0e)\n", label, evalf(w), tol) end if;
end proc:

# ---------------------------------------------------------------- Part 1: anomalies from Kepler's equation
printf("Part 1: anomalies\n");
# u = tan(E/2), Et = sqrt(1 - e^2) kept as a name; zero test: numerator reduced modulo Et^2 = 1 - e^2
zr := X -> evalb(RedPow(numer(normal(X)), Et, 1 - e^2) = 0):
cE := (1 - u^2)/(1 + u^2):  sE := 2*u/(1 + u^2):
tt := (1 + e)/Et*u:                                   # tan(f/2) = sqrt((1+e)/(1-e)) tan(E/2) = (1+e)/Et tan(E/2)
cf := (1 - tt^2)/(1 + tt^2):  sf := 2*tt/(1 + tt^2):
BL_true("cos f = (cos E - e)/(1 - e cos E)", zr(cf - (cE - e)/(1 - e*cE)));
BL_true("sin f = eta sin E/(1 - e cos E)", zr(sf - Et*sE/(1 - e*cE)));
dfdE := (1 + e)/Et*(1 + u^2)/(1 + tt^2):              # d(2 arctan tt)/du * du/dE, du/dE = (1 + u^2)/2
BL_true("df/dE = eta/(1 - e cos E)", zr(dfdE - Et/(1 - e*cE)));
dMdE := 1 - e*cE:                                     # Kepler: M = E - e sin E
BL_true("df/dl = rho^2/eta^3 (BL_lib fl, Brouwer eq. 5)", zr(dfdE/dMdE - (1 + e*cf)^2/Et^3));
dEde := sE/(1 - e*cE):                                # from E - e sin E = M at fixed M
dtde := u*(1 + e)/Et^3:                               # d/de [(1 + e)/sqrt(1 - e^2)] u (next check)
BL_true("df/de at fixed l = sin f (2 + e cos f)/eta^2 (BL_lib fe)", zr(2/(1 + tt^2)*dtde + dfdE*dEde - sf*(2 + e*cf)/Et^2));
g1 := (1 + e)/Et:                                     # total derivative in e, with d eta/de = -e/eta
BL_true("d/de [(1+e)/sqrt(1-e^2)] = (1+e)/(1-e^2)^(3/2)", zr(diff(g1, e) + diff(g1, Et)*(-e/Et) - (1 + e)/Et^3));
BL_true("inverse (bl_rv2coe): tan(E/2) = sqrt((1-e)/(1+e)) tan(f/2)", zr(Et/(1 + e)*tt - u));

# ---------------------------------------------------------------- Part 2: Lyddane's recombination
printf("Part 2: Lyddane recombination\n");
# eps = order of the corrections; e0 > 0, sh = sin(i/2) > 0, ch = cos(i/2) > 0
dE_ := ep_*De_: dL_ := e0*ep_*Dl_: dI_ := ep_*DI_: sdh_ := 2*sh*ch*ep_*Dh_: dz_ := ep_*(Dl_ + Dg_ + Dh_):
epv := e0 + dE_:
eo := sqrt(epv^2 + dL_^2):
dMo := arctan(dL_/epv):                               # Mo - M = atan2(edl, e + de) (rotation form below)
pp := sh + ch*dI_/2:  qq := sdh_/(2*ch):
ww := sqrt(pp^2 + qq^2):                              # sin(io/2)
dOm := arctan(qq/pp):                                 # raano - raan = atan2(q, p)
dwo := dz_ - dMo - dOm:                               # argpo - argp = dz - (Mo - M) - (raano - raan)
d1 := proc(X) simplify(eval(diff(X, ep_), ep_ = 0)) assuming e0 > 0, sh > 0, ch > 0 end proc:   # first order
d0 := proc(X) simplify(eval(X, ep_ = 0)) assuming e0 > 0, sh > 0, ch > 0 end proc:              # zeroth order
z0 := X -> evalb(simplify(X) = 0):
BL_true("eo = e + de + O(eps^2)", z0(d0(eo) - e0) and z0(d1(eo) - De_));
BL_true("Mo = M + dl + O(eps^2)", z0(d1(dMo) - Dl_));
BL_true("io = i + dI + O(eps^2)  (d io = 2 d sin(io/2)/cos(i/2))", z0(d0(ww) - sh) and z0(2*d1(ww)/ch - DI_));
BL_true("raano = raan + dh + O(eps^2)", z0(d1(dOm) - Dh_));
BL_true("argpo = argp + dg + O(eps^2)", z0(d1(dwo) - Dg_));
rr_ := sqrt(xx^2 + yy^2):
BL_true("rotation form exact: r cos(M + atan2(y, x)) = x cos M - y sin M",
        z0(subs({cos(th) = xx/rr_, sin(th) = yy/rr_}, expand(cos(M0 + th)))*rr_ - (xx*cos(M0) - yy*sin(M0))));
BL_true("rotation form exact: r sin(M + atan2(y, x)) = x sin M + y cos M",
        z0(subs({cos(th) = xx/rr_, sin(th) = yy/rr_}, expand(sin(M0 + th)))*rr_ - (xx*sin(M0) + yy*cos(M0))));

# ---------------------------------------------------------------- Part 3: mirror branch
printf("Part 3: mirror branch\n");
Rz := x -> Matrix([[cos(x), -sin(x), 0], [sin(x), cos(x), 0], [0, 0, 1]]):
Rx := x -> Matrix([[1, 0, 0], [0, cos(x), -sin(x)], [0, sin(x), cos(x)]]):
Rm := Rz(OS) . Rx(iS) . Rz(wS):                        # perifocal -> inertial
Pv := Rm . Vector([1, 0, 0]):  Qv := Rm . Vector([0, 1, 0]):  Wv := Rm . Vector([0, 0, 1]):
vz := X -> evalb(map(simplify, convert(X, list)) = [0, 0, 0]):
Pm := Vector([cos(OS)*cos(wS) - sin(OS)*sin(wS)*cos(iS), sin(OS)*cos(wS) + cos(OS)*sin(wS)*cos(iS), sin(wS)*sin(iS)]):
Qm := Vector([-cos(OS)*sin(wS) - sin(OS)*cos(wS)*cos(iS), -sin(OS)*sin(wS) + cos(OS)*cos(wS)*cos(iS), cos(wS)*sin(iS)]):
BL_true("bl_coe2rv P vector = Rz(raan) Rx(i) Rz(argp) e_x", vz(Pv - Pm));
BL_true("bl_coe2rv Q vector = Rz(raan) Rx(i) Rz(argp) e_y", vz(Qv - Qm));
BL_true("orbit normal = (sin raan sin i, -cos raan sin i, cos i) (bl_rv2coe)",
        vz(Wv - Vector([sin(OS)*sin(iS), -cos(OS)*sin(iS), cos(iS)])));
Dm := Matrix([[1, 0, 0], [0, -1, 0], [0, 0, 1]]):
mir := [iS = Pi - iS, OS = -OS]:
BL_true("reflection: P(pi - i, -raan, argp) = diag(1,-1,1) P(i, raan, argp)", vz(map(eval, Pv, mir) - Dm . Pv));
BL_true("reflection: Q(pi - i, -raan, argp) = diag(1,-1,1) Q(i, raan, argp)", vz(map(eval, Qv, mir) - Dm . Qv));
Rr := sqrt(XX^2 + YY^2 + ZZ^2):
Ucart := add(cat(J, k)/Rr^(k + 1)*PLeg(k, ZZ/Rr), k = 2 .. 5):
BL_true("zonal potential invariant under y -> -y", evalb(simplify(eval(Ucart, YY = -YY) - Ucart) = 0));
BL_assert("W1 even in c", eval(W1, c = -c) - W1);
BL_assert("S* even in c", eval(Sst, c = -c) - Sst);
for k in ["da", "de", "edl"] do
  BL_assert(cat("SP_", k, " even in c"), eval(SPq[k], c = -c) - SPq[k]);
end do:
for k in ["de", "edl"] do
  BL_assert(cat("LP_", k, " even in c"), eval(LPq[k], c = -c) - LPq[k]);
end do:
for k in ["dI", "sdh"] do
  BL_assert(cat("SP_", k, " odd in c"), eval(SPq[k], c = -c) + SPq[k]);
  BL_assert(cat("LP_", k, " odd in c"), eval(LPq[k], c = -c) + LPq[k]);
end do:
# dz = dl + dg + dh with dl, dg even and dh = sdh/sinI odd:  dz(-c) = dz(c) - 2 sdh(c)/sinI
BL_assert("SP_dz(-c) = dz(c) - 2 sdh(c)/sinI", eval(SPq["dz"], c = -c) - SPq["dz"] + 2*SPq["sdh"]/sI);
BL_assert("LP_dz(-c) = dz(c) - 2 sdh(c)/sinI", eval(LPq["dz"], c = -c) - LPq["dz"] + 2*LPq["sdh"]/sI);
BL_assert("rate dsl even in c", eval(dsl, c = -c) - dsl);
BL_assert("rate dsg even in c", eval(dsg, c = -c) - dsg);
BL_assert("rate dsh odd in c", eval(dsh, c = -c) + dsh);
# bl_true_anomaly.m returns f only modulo 2 Pi, and bl_mean2osc.m passes phi = f - l = wrap(f - M) separately: the
# short-period corrections must be 2 Pi-periodic in f at fixed f - l (W1 contains f - l linearly, BL_1)
for k in ["da", "de", "edl", "dI", "sdh", "dz"] do
  BL_assert(cat("SP_", k, " 2 Pi-periodic in f at fixed f - l"), eval(SPr[k], [f = f + 2*Pi, l = l + 2*Pi]) - SPr[k]);
end do:

# ---------------------------------------------------------------- Part 4: Phipps T2
printf("Part 4: Phipps T2\n");
T2x := (1 - exp(-100*xT^2))/xT:
# Taylor polynomial of degree n - 1 of X at x = 0, and a check that it is complete: series() may return fewer terms
# than asked when X divides by a power of x (the rc4 version asked series(dT2/dx, x = 0, 6) and lost the x^4 term,
# because dT2/dx divides by x^2); here 12 terms are asked and order(s) >= n is checked
Tpoly := proc(X, n) local s, k; s := series(X, xT = 0, 12);
  if order(s) < n then error "series of %1 returned only to order %2", X, order(s) end if;
  add(coeff(convert(s, polynom), xT, k)*xT^k, k = 0 .. n - 1) end proc:
BL_true("T2 = 100 x - 5000 x^3 + (500000/3) x^5 + O(x^7)",
        evalb(expand(Tpoly(T2x, 7) - (100*xT - 5000*xT^3 + 500000/3*xT^5)) = 0));
dT2x := diff(T2x, xT):
BL_true("dT2/dx = (200 x^2 exp(-100 x^2) + expm1(-100 x^2))/x^2 (bl_t2.m)",
        evalb(simplify(dT2x - (200*xT^2*exp(-100*xT^2) + (exp(-100*xT^2) - 1))/xT^2) = 0));
BL_true("dT2/dx = 100 - 15000 x^2 + (2500000/3) x^4 + O(x^6) (series branch of bl_t2.m)",
        evalb(expand(Tpoly(dT2x, 6) - (100 - 15000*xT^2 + 2500000/3*xT^4)) = 0));
BL_true("dT2/dc = dT2/dx * (-10 c), x = 1 - 5 c^2",
        evalb(simplify(diff(eval(T2x, xT = 1 - 5*cS^2), cS) - eval(dT2x, xT = 1 - 5*cS^2)*(-10*cS)) = 0));
xs := evalf(sqrt(54*ln(2)/100)):
printf("      T2 == 1/x in double precision when exp(-100 x^2) < 2^-54, i.e. |x| > %.6f\n", xs);
BL_true("threshold of the comment in bl_mean2osc.m (|x| > 0.612)", evalb(abs(xs - 0.612) < 5e-4));
# Below the threshold, 1 - exp(-100 x^2) rounds to 1 - k 2^-53 (k >= 1); T2 and 1/x then differ in double for sure
# only when k >= 3, i.e. exp(-100 x^2) > 2.5 2^-53. In between, the rule of bl_mean2osc.m (direct forms where
# T2 differs from 1/x in double) depends on the rounding: no test state may lie in that band (Part 6).
xs3 := evalf(sqrt(ln(2^53/(5/2))/100)):
printf("      the double rule 'T2 differs from 1/x' is certain for |x| < %.6f and for |x| > %.6f\n", xs3, xs);
for xsw in [1/10^4, 1/10^6] do
  printf("      series branch at |x| < %a: truncation error of dT2/dx, relative, %.3e\n", xsw, evalf(2500000/3*xsw^4/100));
end do:

# ---------------------------------------------------------------- Part 5: EGM2008 constants
printf("Part 5: EGM2008 constants\n");
Digits := 50:
# read a CSV file written by sy_7: header (list of strings) and rows (lists of exact rational numbers)
ReadCSV := proc(fn::string) local fd, line, hdr, rows;
  fd := fopen(fn, READ, TEXT);
  hdr := StringTools:-Split(StringTools:-Trim(readline(fd)), ",");
  rows := [];
  line := readline(fd);
  while line <> 0 do
    line := StringTools:-Trim(line);
    if length(line) > 0 then
      rows := [op(rows), map(s -> convert(parse(s), rational, exact), StringTools:-Split(line, ","))];
    end if;
    line := readline(fd);
  end do;
  fclose(fd);
  [hdr, rows];
end proc:
Cbar := [-484165143790815/10^18, 957161207093473/10^21, 539965866638991/10^21, 686702913736681/10^22]:  # n = 2..5
Jex := [seq(-sqrt(2*jn + 3)*Cbar[jn], jn = 1 .. 4)]:     # J_n = -sqrt(2n+1) Cbar_n0 (n = 2..5), exact
cst := ReadCSV(cat(vdir, "ref30_constants.csv"))[2]:
BL_true("ref30_constants.csv: mu double within 2^-53 relative of 398600.4415",
        evalb(abs(evalf(cst[1][2]/(3986004415/10^4) - 1)) < 2.0^(-53)));
BL_true("ref30_constants.csv: re double within 2^-53 relative of 6378.1363",
        evalb(abs(evalf(cst[2][2]/(63781363/10^4) - 1)) < 2.0^(-53)));
for jn to 4 do
  printf("      J%d = -sqrt(%d) Cbar_%d0 = %.25e\n", jn + 1, 2*jn + 3, jn + 1, evalf(Jex[jn]));
  BL_true(sprintf("ref30_constants.csv: J%d double within 2^-52 relative of -sqrt(%d) Cbar_%d0", jn + 1, 2*jn + 3, jn + 1),
          evalb(abs(evalf(cst[jn + 2][2]/Jex[jn] - 1)) < 2.0^(-52)));
  BL_true(sprintf("ref30_constants.csv: J%d source value = -sqrt(%d) Cbar_%d0 to 29 digits", jn + 1, 2*jn + 3, jn + 1),
          evalb(abs(evalf(cst[jn + 2][3]/Jex[jn] - 1)) < 1e-29));
end do:

# ---------------------------------------------------------------- Part 6: the 30-digit references, recomputed
printf("Part 6: the 30-digit references, recomputed at 50 digits\n");
MU := cst[1][2]:  RE := cst[2][2]:  JV := [cst[3][2], cst[4][2], cst[5][2], cst[6][2]]:   # exact doubles
wrapP := x -> x - 2*Pi*floor(evalf((x + Pi)/(2*Pi))):
# a list of real numbers (numeric excludes complex values; Float(undefined) and Float(infinity) are excluded explicitly)
BLreal := L_ -> andmap(v -> type(v, numeric) and not type(v, {undefined, infinity}), L_):
# atan2 with the convention of MATLAB, mpmath and the package (bl_mean2osc.m): atan2(0, 0) = 0. Maple's arctan(0., 0.)
# is Float(undefined) (found in the first Maple run, 2026-11-25: the node of the state e = 0, i = 0 of the mean2osc
# files, where p = q = 0). The test is an inequality, so that 0., -0. and the integer 0 all count as zero. Arguments
# that are not real numbers give Float(undefined) (never an error), which BLreal then reports as a FAIL.
at2 := proc(y, x) local yv, xv; yv := evalf(y); xv := evalf(x);
  if not BLreal([yv, xv]) then Float(undefined) elif abs(yv) + abs(xv) <= 0 then 0 else arctan(yv, xv) end if
end proc:
# Kepler's equation E - e sin E = M: bisection on [Mr - e, Mr + e] (F changes sign there), then Newton
BLkep := proc(M, ec) local k, Mr, lo, hi, mid, E, j;
  if ec = 0 then return evalf(M) end if;
  k := 2*Pi*floor(evalf((M + Pi)/(2*Pi)));
  Mr := evalf(M - k); lo := Mr - ec; hi := Mr + ec;
  for j to 175 do
    mid := (lo + hi)/2;
    if evalf(mid - ec*sin(mid) - Mr) > 0 then hi := mid else lo := mid end if;
  end do;
  E := evalf((lo + hi)/2);
  for j to 4 do E := evalf(E - (E - ec*sin(E) - Mr)/(1 - ec*cos(E))) end do;
  evalf(E + k);
end proc:
BLtrue := proc(M, ec) local E; E := BLkep(M, ec);
  evalf(2*arctan(sqrt(1 + ec)*sin(E/2), sqrt(1 - ec)*cos(E/2))) end proc:
# Phipps T2 and dT2/dc at x (Digits 100 inside: 1 - exp(-100 x^2) cancels for small x)
BLt2 := proc(cv, xv) local T, dTdx;
  Digits := 100;
  if xv = 0 then return [0, evalf(100*(-10*cv))] end if;
  T := evalf(-(exp(-100*xv^2) - 1)/xv);
  dTdx := evalf((200*xv^2*exp(-100*xv^2) + (exp(-100*xv^2) - 1))/xv^2);
  [T, evalf(dTdx*(-10*cv))];
end proc:
BLcoe2rv := proc(k) local a_, e_, i_, O_, w_, M_, E, et, n_, xp, yp, den, vx, vy, R_, j;
  a_, e_, i_, O_, w_, M_ := op(k);
  E := BLkep(M_, e_); et := sqrt((1 - e_)*(1 + e_)); n_ := sqrt(MU/a_^3);
  xp := a_*(cos(E) - e_); yp := a_*et*sin(E);
  den := 1 - e_*cos(E); vx := -a_*n_*sin(E)/den; vy := a_*n_*et*cos(E)/den;
  R_ := Rz(O_) . Rx(i_) . Rz(w_);
  evalf([seq(R_[j, 1]*xp + R_[j, 2]*yp, j = 1 .. 3), seq(R_[j, 1]*vx + R_[j, 2]*vy, j = 1 .. 3)]);
end proc:
reldiff := proc(v, ref) local x, j; evalf(sqrt(add((v[j] - ref[j])^2, j = 1 .. nops(ref)))/sqrt(add(x^2, x in ref))) end proc:
# substitution list with every value evaluated to Digits digits first (much faster than exact radicals); a symbol
# left over after the substitution is an error, never a silent non-number
BLevs := L_ -> map(q -> lhs(q) = evalf(rhs(q)), L_):
BLnum := proc(X, sb, nm) local v; v := evalf(eval(X, sb));
  if not type(v, numeric) then error "%1: symbols %2 left after the substitution", nm, indets(v, name) end if; v end proc:

# Kepler
kp := ReadCSV(cat(vdir, "ref30_kepler.csv"))[2]:
w := max(seq(abs(BLkep(rw[1], rw[2]) - rw[3])/(1 + abs(rw[1])), rw in kp)):
BL_cmp(sprintf("ref30_kepler.csv (%d pairs): max |E - Eref|/(1 + |M|)", nops(kp)), w, 1e-27);
# coe2rv
cr := ReadCSV(cat(vdir, "ref30_coe2rv.csv"))[2]:
w := max(seq(max(reldiff(BLcoe2rv(rw[2 .. 7])[1 .. 3], rw[8 .. 10]), reldiff(BLcoe2rv(rw[2 .. 7])[4 .. 6], rw[11 .. 13])), rw in cr)):
BL_cmp(sprintf("ref30_coe2rv.csv (%d states): max relative error of r and v", nops(cr)), w, 1e-25);
# secular rates (BL_2 forms: symbols L, e, c, eta, J2, J4)
rt := ReadCSV(cat(vdir, "ref30_rates.csv"))[2]:
w := 0:
for rw in rt do
  cv := cos(rw[4]); ev := rw[3]; n0 := sqrt(MU/rw[2]^3);
  sb := BLevs([L = sqrt(rw[2]/RE), e = ev, c = cv, eta = sqrt((1 - ev)*(1 + ev)), J2 = JV[1], J4 = JV[3]]);
  vv := [n0*(1 + BLnum(dsl, sb, "dsl")), n0*BLnum(dsg, sb, "dsg"), n0*BLnum(dsh, sb, "dsh")];
  w := max(w, seq(abs(evalf(vv[j] - rw[4 + j]))/evalf(n0), j = 1 .. 3));
end do:
BL_cmp(sprintf("ref30_rates.csv (%d states): max |rate - ref|/n0", nops(rt)), w, 1e-25);
# T2
t2r := ReadCSV(cat(vdir, "ref30_t2.csv"))[2]:
w := 0:
for rw in t2r do
  vv := BLt2(rw[1], rw[2]);
  w := max(w, abs(vv[1] - rw[3])/max(abs(rw[3]), 1e-300), abs(vv[2] - rw[4])/max(abs(rw[4]), 1e-300));
end do:
BL_cmp(sprintf("ref30_t2.csv (%d values of c): max relative error of T2 and dT2/dc", nops(t2r)), w, 1e-25);

# the coefficient functions: primary inputs a, e, c, f, g, J2..J5 from the file, the others derived exactly
fexpr := proc(nm::string) local q;
  if nm[1 .. 6] = "sy_sp_" then q := nm[7 .. -1]; return SPr[q]
  elif nm[1 .. 7] = "sy_lpp_" then q := nm[8 .. -1]; return LPP[q]
  elif nm[1 .. 6] = "sy_lp_" then q := nm[7 .. -1]; return LPt[q]
  elif nm = "sy_sec_dsl" then return dsl elif nm = "sy_sec_dsg" then return dsg elif nm = "sy_sec_dsh" then return dsh
  else error "unknown function %1", nm end if;
end proc:
for grp in ["sp", "lp", "lpp", "sec"] do
  dat := ReadCSV(cat(vdir, "ref30_fun_", grp, ".csv")):
  hdr := dat[1]: rows := dat[2]:
  na := 0: for j from 2 to nops(hdr) do if length(hdr[j]) > 3 and hdr[j][1 .. 3] = "sy_" then break end if; na := na + 1 end do:
  argn := hdr[2 .. na + 1]:
  fnm := [seq(hdr[na + 2*j], j = 1 .. iquo(nops(hdr) - 1 - na, 2))]:   # columns: value, S, value, S, ...
  fx := map(fexpr, fnm):
  w := 0:
  for rw in rows do
    pv := table([seq(argn[j] = rw[j + 1], j = 1 .. na)]);
    ev := pv["e"]; cv := pv["c"];
    etv := sqrt((1 - ev)*(1 + ev));
    xv := 1 - 5*cv^2;
    sb := [e = ev, c = cv, eta = etv, sI = sqrt((1 - cv)*(1 + cv)), beta = 1/(1 + etv), L = sqrt(pv["a"]), g = pv["g"],
           J2 = pv["J2"]];
    if member("J3", argn) then sb := [op(sb), J3 = pv["J3"], J4 = pv["J4"], J5 = pv["J5"]] end if;
    if member("J4", argn) and not member("J3", argn) then sb := [op(sb), J4 = pv["J4"]] end if;
    if member("T", argn) then sb := [op(sb), T = 1/xv] end if;
    if member("Tc", argn) then vv := BLt2(cv, xv); sb := [op(sb), Tc = vv[1], Tcp = vv[2]] end if;
    if member("f", argn) then
      Ef := 2*arctan(sqrt((1 - ev)/(1 + ev))*tan(pv["f"]/2));
      sb := [op(sb), f = pv["f"], l = Ef - ev*sin(Ef)];            # l = M(f, e) = f - phi
    end if;
    sb := BLevs(sb);
    # S = 0 only where every term vanishes (then the reference is 0); the floor 1e-20 only absorbs the 50-digit noise
    for j to nops(fnm) do
      vv := BLnum(fx[j], sb, fnm[j]);
      w := max(w, abs(vv - rw[na + 2*j])/(rw[na + 2*j + 1] + 1e-20));
    end do;
  end do:
  BL_cmp(sprintf("ref30_fun_%s.csv (%d functions x %d points): max |Maple - ref|/S", grp, nops(fnm), nops(rows)), w, 1e-25);
end do:

# mean2osc (Lyddane recombination, the mirror of bl_mean2osc.m) and the Cartesian state of the result
BLm2o := proc(m, crit::string, retro::string)
  local a_, e_, i_, O_, w_, M_, mirror, A, cv, sv, et, bt, xv, fv, sb, q, k, direct, tt2, epv, ao, eo, Mo, p_, q_, io,
        Oo, z, wo;
  a_, e_, i_, O_, w_, M_ := op(m);
  mirror := evalb(retro = "mirror" and evalf(i_ - Pi/2) > 0);
  if mirror then i_ := Pi - i_; O_ := -O_ end if;
  A := a_/RE; cv := cos(i_); sv := sin(i_); et := sqrt((1 - e_)*(1 + e_)); bt := 1/(1 + et); xv := 1 - 5*cv^2;
  fv := BLtrue(M_, e_);
  # phi = f - l enters W1 linearly (BL_1): l is chosen so that f - l = wrap(f - M) (bl_mean2osc.m, phi), l = M mod 2 Pi
  sb := [L = sqrt(A), e = e_, c = cv, eta = et, sI = sv, beta = bt, f = fv, g = w_, l = fv - wrapP(fv - M_),
         J2 = JV[1], J3 = JV[2], J4 = JV[3], J5 = JV[4], T = 1/xv];
  # Phipps option: the direct forms where T2 differs from 1/x in double precision (|x| < 0.6118, Part 4)
  direct := evalb(crit = "phipps" and abs(evalf(xv)) < 0.6118);
  if direct then tt2 := BLt2(cv, xv); sb := [op(sb), Tc = tt2[1], Tcp = tt2[2]] end if;
  sb := BLevs(sb);
  q := table();
  for k in ["da", "de", "edl", "dI", "sdh", "dz"] do q[k] := BLnum(SPr[k], sb, cat("SP_", k)) end do;
  for k in ["de", "edl", "dI", "sdh", "dz"] do
    q[k] := q[k] + BLnum(`if`(direct, LPP[k], LPt[k]), sb, cat("LP_", k));
  end do;
  epv := e_ + q["de"]; ao := a_ + RE*q["da"];
  eo := sqrt(epv^2 + q["edl"]^2);
  Mo := at2(epv*sin(M_) + q["edl"]*cos(M_), epv*cos(M_) - q["edl"]*sin(M_));
  p_ := sin(i_/2) + cos(i_/2)*q["dI"]/2;  q_ := q["sdh"]/(2*cos(i_/2));
  io := 2*arcsin(sqrt(p_^2 + q_^2));
  Oo := at2(p_*sin(O_) + q_*cos(O_), p_*cos(O_) - q_*sin(O_));
  z := M_ + w_ + O_ + q["dz"];
  wo := z - Mo - Oo;
  if mirror then io := Pi - io; Oo := -Oo end if;
  evalf([ao, eo, io, Oo, wo, M_ + wrapP(Mo - M_)]);
end proc:
for crit in ["brouwer", "phipps"] do
  for retro in ["classical", "mirror"] do
    rows := ReadCSV(cat(vdir, "ref30_mean2osc_", crit, "_", retro, ".csv"))[2]:
    w := 0: wel := 0: amb := 0:
    for rw in rows do
      ii := `if`(retro = "mirror" and evalf(rw[4] - Pi/2) > 0, Pi - rw[4], rw[4]);
      ax := abs(evalf(1 - 5*cos(ii)^2));
      if ax > 0.598 and ax < 0.612 then amb := amb + 1 end if;
      oe := BLm2o(rw[2 .. 7], crit, retro);
      st := BLcoe2rv(oe);
      if not (BLreal(oe) and BLreal(st)) then   # reported as a FAIL of this file, never a stop of the worksheet
        printf("      state %a: the result is not a list of real numbers: %a\n", rw[1], oe);
        w := max(w, 1); wel := max(wel, 1); next;
      end if;
      w := max(w, reldiff(st[1 .. 3], rw[14 .. 16]), reldiff(st[4 .. 6], rw[17 .. 19]));
      wel := max(wel, abs(oe[1] - rw[8])/rw[8], abs(oe[2] - rw[9]), abs(oe[3] - rw[10]));
    end do:
    BL_cmp(sprintf("ref30_mean2osc_%s_%s.csv (%d states): max relative error of r and v", crit, retro, nops(rows)), w, 1e-25);
    BL_cmp(sprintf("ref30_mean2osc_%s_%s.csv: max error of a (relative), e, i", crit, retro), wel, 1e-25);
    BL_true(sprintf("ref30_mean2osc_%s_%s.csv: no state with 0.598 < |x| < 0.612 (Part 4: direct/T-form choice certain)",
                    crit, retro), evalb(amb = 0));
  end do:
end do:
Digits := 10:
BL_summary("BL_7");
