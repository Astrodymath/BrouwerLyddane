# BL_0_canonical.mpl  --  the canonical tools and the Delaunay seed, in the polar-nodal variables (Whittaker)
#
# Built on the architecture of V. Martinusi's "Poisson Brackets Processor for Astrodynamics Computations" (Technion,
# Maple 2026.2): the same tools (PB, JAC, PM, JS), the same seed (the polar-nodal variables r, theta, nu, R, Theta,
# N) and the same construction of the classical elements and of the Delaunay variables from it.
# Checks:
#   1. the Delaunay variables built from the polar-nodal ones are canonical: {DEL, DEL} = JS;
#   2. the chain-rule operators of BL_lib.mpl (Dl, Dg, DL, DG, DH), which every other worksheet uses to
#      differentiate, are the Poisson brackets with the Delaunay variables:
#        Dl F = {F, L},  Dg F = {F, G},  DL F = {l, F},  DG F = {g, F},  DH F = {h, F},
#      on the eight independent symbols L, e, c, eta, sI, f, g, l of BL_lib (enough: the operators are derivations,
#      so they agree on every expression in these symbols once they agree on the symbols themselves);
#      symbolically, and again at a point with 40 digits (independent of the simplifier);
#   3. a negative control: the same test sees a wrong df/de.
# The operators are copied verbatim from BL_lib.mpl; make_mw.py checks, line by line, that they still are.
#
# Run in a NEW worksheet (this file is not part of BL_run_all.mpl, because its assumptions on r, R, theta, nu, N,
# Theta, mu would stay in the session):
#     restart; currentdir("<folder of this file>"); read "BL_0_canonical.mpl";
# Expected: BL_0: 5 PASS, 0 FAIL.
# The table-format worksheet BL_0_canonical.mw is generated from this file by make_mw.py: every #@ TABLE line opens
# a table (title | colour), every #@ ROW line a row (its label), and #@ SPLIT starts a new cell in the same row.

printf("\n==== BL_0: canonical tools and the Delaunay seed (polar-nodal) ====\n");
#@ TABLE Preamble | white
#@ ROW Hide assumptions and warnings
interface(showassumed = 0): interface(warnlevel = 0):
#@ TABLE Assumptions | white
#@ ROW Radial distance positive (true)
assume(0 < r):
#@ ROW Gravitational parameter positive (true)
assume(0 < mu):
#@ ROW Radial velocity positive (false; required for simplification purposes)
assume(0 < R):
#@ ROW Projection of the angular momentum (true for 0 < i < 90 deg)
assume(0 < N, N < Theta):
#@ ROW Argument of latitude (false; required for simplification purposes)
assume(0 < theta, theta < Pi/2):
#@ ROW Right ascension of the ascending node (false; required for simplification purposes)
assume(0 < nu, nu < Pi/2):
#@ ROW Comment
# Simplification aids. The assumptions on R, theta and nu are not physical restrictions: every identity checked
# below is between analytic functions, so it holds on the whole connected domain once it holds on this open set.
#@ TABLE Maple Functions Shortcuts (My Aliases) | white
#@ ROW Matrix Norm
alias(MN = simplify@LinearAlgebra:-MatrixNorm):
#@ ROW Identity Matrix
alias(Id = simplify@LinearAlgebra:-IdentityMatrix):
#@ ROW Kronecker Product
alias(KP = simplify@LinearAlgebra:-KroneckerProduct):
#@ ROW Simplify
alias(sw = simplify):
#@ TABLE Own Defined Functions | white
#@ ROW Size of a Vector
size := a -> numelems(convert(a, list)):
#@ ROW Verdict of a check: a PASS or FAIL line, counted
npass := 0: nfail := 0:
CHK := proc(label::string, ok::boolean) global npass, nfail;
  if ok then npass := npass + 1; printf("PASS  %s\n", label) else nfail := nfail + 1; printf("FAIL  %s\n", label) end if;
end proc:
#@ TABLE Define The Stage (Reference Canonical Variables: Polar-nodal) | yellow
#@ ROW The Polar-Nodal Variables:
Xi := [r, theta, nu, R, Theta, N]:
#@ ROW Compute dimension of configuration space
nd := floor(0.5*size(Xi)):
#@ TABLE Define the manipulation tools: Poisson Brackets | yellow
#@ ROW The Poisson brackets:
PB := (a, b) -> add(diff(a, Xi[i])*diff(b, Xi[nd + i]) - diff(a, Xi[nd + i])*diff(b, Xi[i]), i = 1 .. nd):
#@ ROW The Jacobian Matrix:
JAC := (a, b) -> Matrix(size(a), size(b), (i, j) -> diff(a[i], b[j])):
#@ ROW The Poisson Matrix:
PM := (a, b) -> Matrix(size(a), size(b), (i, j) -> PB(a[i], b[j])):
#@ ROW The standard symplectic matrix:
JS := KP(Matrix([[0, 1], [-1, 0]]), Id(nd)):
#@ TABLE Construct: Classical Orbital Elements | orange
#@ ROW The parameter (semilatus rectum):
p := Theta^2/mu:
#@ ROW The cosine and sine of the inclination:
c := N/Theta:
#@ SPLIT
s := sqrt(1 - c^2):
#@ ROW Eccentricity and related functions:
kappa := Theta^2/(mu*r) - 1:
#@ SPLIT
sigma := Theta*R/mu:
#@ SPLIT
e := sqrt(kappa^2 + sigma^2):
#@ SPLIT
eta := sqrt(1 - e^2):
#@ ROW The semimajor axis (elliptic case):
a := p/(1 - e^2):
#@ ROW True and eccentric anomalies:
f := arctan(sigma, kappa):
#@ SPLIT
E := arctan(eta*sigma, e^2 + kappa):
#@ ROW The argument of perigee:
g := theta - f:
#@ ROW The mean anomaly:
M := E - e*sin(E):
#@ TABLE Construct: Delaunay Variables | orange
#@ ROW Mean anomaly
l := M:
#@ ROW 1st Momentum (from the energy: a = 1/(2/r - v^2/mu))
L := mu/sqrt(2*mu/r - R^2 - Theta^2/r^2):
#@ ROW Argument of perigee
g := theta - f:
#@ ROW 2nd Momentum
G := Theta:
#@ ROW RAAN
h := nu:
#@ ROW 3rd Momentum
H := N:
#@ ROW The Delaunay vector
DEL := Vector([l, g, h, L, G, H]):
#@ TABLE Validate: Canonicity of the Delaunay Variables | green
#@ ROW The Poisson matrix {DEL, DEL} minus the symplectic matrix
CAN := MN(sw(PM(DEL, DEL) - JS));
#@ ROW Verdict (symbolic)
CHK("{DEL, DEL} = JS (symbolic)", evalb(CAN = 0)):
#@ ROW A point of the domain (e = 0.228, i = 72.4 deg), mu = 1
PT := [r = 7/5, theta = 3/7, nu = 2/9, R = 1/6, Theta = 11/10, N = 1/3, mu = 1]:
#@ ROW Verdict (40 digits at the point, independent of the simplifier)
CHK("{DEL, DEL} = JS (40 digits at the point)",
    evalb(LinearAlgebra:-MatrixNorm(map(t -> evalf[40](eval(t, PT)), PM(DEL, DEL) - JS)) < 1e-30)):
#@ TABLE Prepare: the BL_lib symbols as functions of the polar-nodal variables | orange
#@ ROW The eight independent symbols of BL_lib, in polar-nodal variables
toPN := ['L' = L, 'e' = e, 'c' = c, 'eta' = eta, 'sI' = s, 'f' = f, 'g' = g, 'l' = l]:
#@ ROW The Delaunay variables kept for the brackets
lPN := l: gPN := g: hPN := h: LPN := L: GPN := G:
#@ ROW Free the BL_lib symbols (BL_lib differentiates with respect to them)
unassign('L', 'e', 'c', 'eta', 'f', 'g', 'l'):
#@ TABLE The chain-rule operators of BL_lib.mpl (verbatim) | yellow
#@ ROW a/r times eta^2
rho := 1 + e*cos(f):
#@ ROW Partial derivatives at fixed f (eta = sqrt(1 - e^2), sI = sqrt(1 - c^2) kept as symbols)
Pe := X -> diff(X, e) - e/eta*diff(X, eta):
#@ SPLIT
Pc := X -> diff(X, c) - c/sI*diff(X, sI) + Tcp*diff(X, Tc):
#@ ROW df/dl and df/de at fixed l (Brouwer 1959, eq. 5)
fl := rho^2/eta^3:
#@ SPLIT
fe := sin(f)*(2 + e*cos(f))/eta^2:
#@ ROW d/dl at fixed L, G, H, g
Dl := X -> diff(X, l) + fl*diff(X, f):              # d/dl  at fixed L, G, H, g
#@ ROW d/de at fixed l (and c)
De := X -> Pe(X) + fe*diff(X, f):                   # d/de  at fixed l (and c)
#@ ROW d/dL at fixed G, H, l, g
DL := X -> diff(X, L) + eta^2/(e*L)*De(X):          # d/dL  at fixed G, H, l, g   (e changes, a = L^2)
#@ ROW d/dG at fixed L, H, l, g
DG := X -> -eta/(e*L)*De(X) - c/(L*eta)*Pc(X):      # d/dG  at fixed L, H, l, g   (e and c change)
#@ ROW d/dH at fixed L, G, l, g
DH := X -> Pc(X)/(L*eta):                           # d/dH  at fixed L, G, l, g   (c changes)
#@ ROW d/dg
Dg := X -> diff(X, g):
#@ TABLE Validate: the BL_lib operators are Poisson brackets with the Delaunay variables | green
#@ ROW The eight symbols and their polar-nodal values
BLs := [L, e, c, eta, sI, f, g, l]:
#@ SPLIT
BLv := eval(BLs, toPN):
#@ ROW Operators and the brackets they must equal
OPS := [Dl, Dg, DL, DG, DH]:
#@ SPLIT
BRK := [x -> PB(x, LPN), x -> PB(x, GPN), x -> PB(lPN, x), x -> PB(gPN, x), x -> PB(hPN, x)]:
#@ ROW Residuals: rows Dl, Dg, DL, DG, DH; columns L, e, c, eta, sI, f, g, l
RES := Matrix(5, 8, (i, j) -> eval(OPS[i](BLs[j]), toPN) - BRK[i](BLv[j])):
#@ ROW Simplified: the zero matrix
RESs := sw(RES);
#@ ROW Verdict (symbolic)
CHK("BL_lib operators = Poisson brackets with the Delaunay variables (symbolic)", evalb(MN(RESs) = 0)):
#@ ROW Verdict (40 digits at the point, independent of the simplifier)
CHK("BL_lib operators = Poisson brackets with the Delaunay variables (40 digits at the point)",
    evalb(LinearAlgebra:-MatrixNorm(map(t -> evalf[40](eval(t, PT)), RES)) < 1e-30)):
#@ ROW Negative control: df/de with the wrong sign of e cos f
feW := sin(f)*(2 - e*cos(f))/eta^2:
#@ SPLIT
DLW := X -> diff(X, L) + eta^2/(e*L)*(Pe(X) + feW*diff(X, f)):
#@ ROW Verdict (the wrong operator must be seen)
CHK("negative control: a wrong df/de is seen (40 digits at the point)",
    evalb(abs(evalf[40](eval(eval(DLW(f), toPN) - PB(lPN, eval(f, toPN)), PT))) > 1e-10)):
#@ TABLE Summary | white
#@ ROW Checks passed and failed (expected: 5 PASS, 0 FAIL)
printf("\nBL_0: %d PASS, %d FAIL\n", npass, nfail);
if nfail > 0 then printf("*** BL_0 HAS FAILURES ***\n") end if;
