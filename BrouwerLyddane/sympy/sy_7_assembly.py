"""sy_7_assembly.py -- the hand-written parts of the MATLAB package, derived or verified symbolically, and 30-digit
reference values of its public functions. The mirror of maple/BL_7_assembly.mpl.

Part 1  anomalies: cos f, sin f, df/dl = rho^2/eta^3 and df/de = sin f (2 + e cos f)/eta^2 (used in BL_lib and sy_lib)
        derived from Kepler's equation; the half-angle forms of bl_true_anomaly.m and bl_rv2coe.m.
Part 2  Lyddane's recombination (bl_mean2osc.m) equals Brouwer's first-order osculating elements, exactly through
        first order, and its rotation form is exact.
Part 3  the mirror branch: reflection y -> -y maps (i, raan, argp, M) to (pi - i, -raan, argp, M) (bl_coe2rv.m,
        bl_rv2coe.m formulas derived from rotation matrices), the zonal potential is invariant, the generators are
        even in c = cos i, and the corrections and rates have the parity that makes the mirror branch the same theory.
Part 4  Phipps' T2 (bl_t2.m): series, exact derivative, the double-precision threshold.
Part 5  EGM2008 constants of bl_options.m: J_n = -sqrt(2n+1) Cbar_n0.
Part 6  30-digit reference values (mpmath, 40 digits) of bl_kepler, bl_coe2rv, bl_mean2osc (4 option sets) and
        bl_secular_rates, written to OUTDIR/ref30_*.csv. The MATLAB test T8 compares the package with them, and the
        Maple worksheet BL_7 recomputes every value independently and compares at 1e-25.
Usage: python sy_7_assembly.py OUTDIR
"""
import math
import os
import pickle
import sys
from decimal import Decimal
import mpmath as mp
import sympy as sp
from sy_lib import check, summary, canonical_zero

outd = sys.argv[1] if len(sys.argv) > 1 else 'gen'
print('\n==== sy_7: hand-written parts, 30-digit references -> %s ====' % outd, flush=True)


def red(num, pairs):
    """reduce a polynomial numerator modulo x^2 = x2 for each (x, x2)"""
    num = sp.expand(num)
    for x, x2 in pairs:
        P = sp.Poly(num, x)
        num = sp.expand(sum(co*x2**(k//2)*x**(k % 2) for (k,), co in P.terms()))
    return num


def zero_rat(X, pairs):
    return red(sp.numer(sp.together(X)), pairs) == 0


# ---------------------------------------------------------------- Part 1: anomalies from Kepler's equation
print('Part 1: anomalies', flush=True)
u, e, Et = sp.symbols('u e Et', positive=True)          # u = tan(E/2), Et = sqrt(1 - e^2)
EP = [(Et, 1 - e**2)]
cE = (1 - u**2)/(1 + u**2)
sE = 2*u/(1 + u**2)
t = (1 + e)/Et*u                                      # tan(f/2) = sqrt((1+e)/(1-e)) tan(E/2)
cf = (1 - t**2)/(1 + t**2)
sf = 2*t/(1 + t**2)
# the half-angle form: x = a (cos E - e), y = a eta sin E, r = a (1 - e cos E) define f
check('cos f = (cos E - e)/(1 - e cos E)', zero_rat(cf - (cE - e)/(1 - e*cE), EP))
check('sin f = eta sin E/(1 - e cos E)', zero_rat(sf - Et*sE/(1 - e*cE), EP))
dfdE = (1 + e)/Et*(1 + u**2)/(1 + t**2)               # d(2 atan t)/du * du/dE, du/dE = (1 + u^2)/2
check('df/dE = eta/(1 - e cos E)', zero_rat(dfdE - Et/(1 - e*cE), EP))
dMdE = 1 - e*cE                                       # Kepler: M = E - e sin E
check('df/dl = rho^2/eta^3 (rho = 1 + e cos f; BL_lib fl, Brouwer eq. 5)',
      zero_rat(dfdE/dMdE - (1 + e*cf)**2/Et**3, EP))
dEde_M = sE/(1 - e*cE)                                # from E - e sin E = M at fixed M
dtde_E = u*(1 + e)/Et**3                              # d/de [(1+e)/sqrt(1-e^2)] u
dfde_E = 2/(1 + t**2)*dtde_E
check('df/de at fixed l = sin f (2 + e cos f)/eta^2 (BL_lib fe)',
      zero_rat(dfde_E + dfdE*dEde_M - sf*(2 + e*cf)/Et**2, EP))
check('d/de [(1+e)/sqrt(1-e^2)] = (1+e)/eta^3', sp.simplify(sp.diff((1 + e)/sp.sqrt(1 - e**2), e)
                                                           - (1 + e)/(1 - e**2)**sp.Rational(3, 2)) == 0)
check('inverse (bl_rv2coe): tan(E/2) = sqrt((1-e)/(1+e)) tan(f/2)', sp.simplify(Et/(1 + e)*t - u) == 0)

# ---------------------------------------------------------------- Part 2: Lyddane's recombination
print('Part 2: Lyddane recombination', flush=True)
eps = sp.Symbol('epsilon')
e0, sh, ch = sp.symbols('e0 sh ch', positive=True)    # e > 0; sh = sin(i/2) > 0, ch = cos(i/2) > 0 (0 < i < pi)
M0 = sp.Symbol('M0', real=True)
Da, De, Dl, DI, Dh, Dg = sp.symbols('Da De Dl DI Dh Dg', real=True)
de = eps*De
edl = e0*eps*Dl
dI = eps*DI
sdh = 2*sh*ch*eps*Dh                                  # sin(i) dh
dz = eps*(Dl + Dg + Dh)
ep = e0 + de
eo = sp.sqrt(ep**2 + edl**2)
dM = sp.atan(edl/ep)                                  # Mo - M0 = atan2(edl, ep) (exact, rotation form below)
p = sh + ch*dI/2
q = sdh/(2*ch)
w_ = sp.sqrt(p**2 + q**2)                             # sin(io/2)
dO = sp.atan(q/p)                                     # raano - raan = atan2(q, p)
dw = dz - dM - dO                                     # argpo - argp = dz - (Mo - M) - (raano - raan)


def d1(X):
    """first-order coefficient: dX/d(eps) at eps = 0"""
    return sp.simplify(sp.diff(X, eps).subs(eps, 0))


check('eo = e + de + O(eps^2)', sp.simplify(eo.subs(eps, 0) - e0) == 0 and sp.simplify(d1(eo) - De) == 0)
check('Mo = M + dl + O(eps^2)', sp.simplify(d1(dM) - Dl) == 0)
# io = 2 asin(w): d io/d eps = 2 w'/sqrt(1 - w^2), with w(0) = sh, sqrt(1 - sh^2) = ch
check('io = i + dI + O(eps^2)', sp.simplify(w_.subs(eps, 0) - sh) == 0 and sp.simplify(2*d1(w_)/ch - DI) == 0)
check('raano = raan + dh + O(eps^2)', sp.simplify(d1(dO) - Dh) == 0)
check('argpo = argp + dg + O(eps^2)', sp.simplify(d1(dw) - Dg) == 0)
# exact rotation form: (eo cos Mo, eo sin Mo) = R(M) (ep, edl); (sin(io/2) cos raano, ...) = R(raan) (p, q)
xx, yy, th = sp.symbols('xx yy th', real=True)
rr = sp.sqrt(xx**2 + yy**2)
rot = sp.expand_trig(sp.cos(M0 + th)).subs({sp.cos(th): xx/rr, sp.sin(th): yy/rr})*rr
rot2 = sp.expand_trig(sp.sin(M0 + th)).subs({sp.cos(th): xx/rr, sp.sin(th): yy/rr})*rr
check('rotation form exact: r cos(M + atan2(y, x)) = x cos M - y sin M', sp.simplify(rot - (xx*sp.cos(M0) - yy*sp.sin(M0))) == 0)
check('rotation form exact: r sin(M + atan2(y, x)) = x sin M + y cos M', sp.simplify(rot2 - (xx*sp.sin(M0) + yy*sp.cos(M0))) == 0)
print('      second order (Lyddane minus Brouwer additive form, information): d2(eo)/d eps^2 / 2 =',
      sp.simplify(sp.diff(eo, eps, 2).subs(eps, 0)/2), flush=True)

# ---------------------------------------------------------------- Part 3: mirror branch
print('Part 3: mirror branch', flush=True)
iS, OS, wS = sp.symbols('i Omega omega', real=True)


def Rz(x):
    return sp.Matrix([[sp.cos(x), -sp.sin(x), 0], [sp.sin(x), sp.cos(x), 0], [0, 0, 1]])


def Rx(x):
    return sp.Matrix([[1, 0, 0], [0, sp.cos(x), -sp.sin(x)], [0, sp.sin(x), sp.cos(x)]])


Rm = Rz(OS)*Rx(iS)*Rz(wS)                             # perifocal -> inertial
Pv = Rm*sp.Matrix([1, 0, 0])
Qv = Rm*sp.Matrix([0, 1, 0])
Wv = Rm*sp.Matrix([0, 0, 1])
cO, sO, ci, si, cw, sw = sp.cos(OS), sp.sin(OS), sp.cos(iS), sp.sin(iS), sp.cos(wS), sp.sin(wS)
P_m = sp.Matrix([cO*cw - sO*sw*ci, sO*cw + cO*sw*ci, sw*si])          # as written in bl_coe2rv.m
Q_m = sp.Matrix([-cO*sw - sO*cw*ci, -sO*sw + cO*cw*ci, cw*si])
check('bl_coe2rv P vector = Rz(raan) Rx(i) Rz(argp) e_x', sp.simplify(Pv - P_m) == sp.zeros(3, 1))
check('bl_coe2rv Q vector = Rz(raan) Rx(i) Rz(argp) e_y', sp.simplify(Qv - Q_m) == sp.zeros(3, 1))
check('orbit normal = (sin raan sin i, -cos raan sin i, cos i) (bl_rv2coe: i, raan)',
      sp.simplify(Wv - sp.Matrix([sO*si, -cO*si, ci])) == sp.zeros(3, 1))
D = sp.diag(1, -1, 1)
mir = {iS: sp.pi - iS, OS: -OS}
check('reflection: P(pi - i, -raan, argp) = diag(1,-1,1) P(i, raan, argp)', sp.simplify(Pv.subs(mir) - D*Pv) == sp.zeros(3, 1))
check('reflection: Q(pi - i, -raan, argp) = diag(1,-1,1) Q(i, raan, argp)', sp.simplify(Qv.subs(mir) - D*Qv) == sp.zeros(3, 1))
X, Y, Z = sp.symbols('X Y Z', real=True)
Rr = sp.sqrt(X**2 + Y**2 + Z**2)
Ucart = sum(sp.Symbol('J%d' % k)/Rr**(k + 1)*sp.legendre(k, Z/Rr) for k in range(2, 6))
check('zonal potential invariant under y -> -y', sp.simplify(Ucart.subs(Y, -Y) - Ucart) == 0)
# parity in c = cos i of the generators, corrections and rates (sympy pipeline results)
d1 = pickle.load(open('sy_1.pkl', 'rb'))
d2 = pickle.load(open('sy_2.pkl', 'rb'))
d4 = pickle.load(open('sy_4.pkl', 'rb'))
from sy_lib import c as cc, e as ee, s as sI_
mc = {cc: -cc}
check('W1 even in c', canonical_zero(d1['W1'].subs(mc, simultaneous=True) - d1['W1']), '(exact)')
check('S* even in c', canonical_zero(d2['Sst'].subs(mc, simultaneous=True) - d2['Sst']), '(exact)')
for grp in ('SP', 'LP'):
    dd = d4[grp]
    for k in [k for k in ('da', 'de', 'edl') if k in dd]:
        check('%s_%s even in c' % (grp, k), canonical_zero(dd[k].subs(mc, simultaneous=True) - dd[k]), '(exact)')
    for k in ('dI', 'sdh'):
        check('%s_%s odd in c' % (grp, k), canonical_zero(dd[k].subs(mc, simultaneous=True) + dd[k]), '(exact)')
    # dz = dl + dg + dh with dl, dg even and dh = sdh/sinI odd:  dz(-c) = dz(c) - 2 sdh(c)/sinI
    check('%s_dz(-c) = dz(c) - 2 sdh(c)/sinI (dl, dg even, dh odd)' % grp,
          canonical_zero(dd['dz'].subs(mc, simultaneous=True) - dd['dz'] + 2*dd['sdh']/sI_), '(exact)')
for k, v in d2['rates'].items():
    sgn = -1 if k == 'dsh' else 1
    check('rate %s %s in c' % (k, 'odd' if sgn < 0 else 'even'), sp.simplify(v.subs(mc, simultaneous=True) - sgn*v) == 0)

# ---------------------------------------------------------------- Part 4: Phipps T2
print('Part 4: Phipps T2', flush=True)
x = sp.Symbol('x', real=True)
T2 = (1 - sp.exp(-100*x**2))/x
ser = sp.series(T2, x, 0, 6).removeO()
check('T2 = 100 x - 5000 x^3 + (500000/3) x^5 + O(x^7)', sp.expand(ser - (100*x - 5000*x**3 + sp.Rational(500000, 3)*x**5)) == 0)
dT = sp.diff(T2, x)
check('dT2/dx = (200 x^2 exp(-100 x^2) + expm1(-100 x^2))/x^2 (bl_t2.m)',
      sp.simplify(dT - (200*x**2*sp.exp(-100*x**2) + (sp.exp(-100*x**2) - 1))/x**2) == 0)
sdT = sp.series(dT, x, 0, 5).removeO()
check('dT2/dx = 100 - 15000 x^2 + (2500000/3) x^4 + O(x^6) (series branch of bl_t2.m)',
      sp.expand(sdT - (100 - 15000*x**2 + sp.Rational(2500000, 3)*x**4)) == 0)
cS = sp.Symbol('c', real=True)
check('dT2/dc = dT2/dx * (-10 c), x = 1 - 5 c^2', sp.simplify(sp.diff(T2.subs(x, 1 - 5*cS**2), cS)
                                                            - dT.subs(x, 1 - 5*cS**2)*(-10*cS)) == 0)
xs = sp.sqrt(54*sp.log(2)/100)
print('      T2 == 1/x in double precision when exp(-100 x^2) < 2^-54, i.e. |x| > %s' % sp.N(xs, 6), flush=True)
check('threshold of the comment in bl_mean2osc.m (|x| > 0.612)', abs(float(xs) - 0.612) < 5e-4)
for xsw in (sp.Rational(1, 10**4), sp.Rational(1, 10**6)):
    trunc = sp.N(sp.Rational(2500000, 3)*xsw**4/100, 3)
    print('      series branch at |x| < %s: truncation error of dT2/dx, relative, %s' % (xsw, trunc), flush=True)

# ---------------------------------------------------------------- Part 5: EGM2008 constants
print('Part 5: EGM2008 constants', flush=True)
CBAR = {2: '-0.484165143790815e-3', 3: '0.957161207093473e-6', 4: '0.539965866638991e-6', 5: '0.686702913736681e-7'}
mp.mp.dps = 50
Jn = {n_: -mp.sqrt(2*n_ + 1)*mp.mpf(v) for n_, v in CBAR.items()}
# the doubles of bl_options.m: J = -sqrt([5 7 9 11]).*Cbar (IEEE sqrt and product, correctly rounded: identical here)
JD = {n_: -math.sqrt(2*n_ + 1)*float(v) for n_, v in CBAR.items()}
for n_ in CBAR:
    rel = abs((mp.mpf(JD[n_]) - Jn[n_])/Jn[n_])
    print('      J%d = -sqrt(%d) Cbar_%d0 = %s   double %.17g' % (n_, 2*n_ + 1, n_, mp.nstr(Jn[n_], 20), JD[n_]), flush=True)
    check('J%d in double within 2^-52 of the exact product' % n_, rel < mp.mpf(2)**-52, '(%.1e)' % float(rel))

# ---------------------------------------------------------------- Part 6: 30-digit references
print('Part 6: 30-digit references', flush=True)
# All inputs are exact doubles (written as their exact decimal expansions), including mu, Re and J2..J5 of
# bl_options.m, so that a reference is the exact value of the package's function at the package's own inputs and the
# difference measures only the package's floating-point evaluation. Working precision 50 digits, output 30 digits.
mp.mp.dps = 50
MU = mp.mpf(398600.4415)
RE = mp.mpf(6378.1363)
JV = [mp.mpf(JD[2]), mp.mpf(JD[3]), mp.mpf(JD[4]), mp.mpf(JD[5])]
funcs = pickle.load(open('sy_5.pkl', 'rb'))
argn = {}
F = {}
for name, (ex, ar) in funcs.items():
    F[name] = sp.lambdify(ar, ex, 'mpmath')
# bl_true_anomaly returns f only modulo 2 pi (in (-2 pi, 2 pi]) and bl_mean2osc passes phi = wrap(f - M) as a
# separate argument: the short-period functions must depend on f only 2 pi-periodically at fixed phi
for name in [k_ for k_ in funcs if k_.startswith('sy_sp_')]:
    ex, ar = funcs[name]
    fs = [s_ for s_ in ar if s_.name == 'f'][0]
    check('%s 2 pi-periodic in f at fixed phi (f used modulo 2 pi)' % name,
          sp.expand(ex.subs(fs, fs + 2*sp.pi) - ex) == 0, '(exact)')


def exact(xd):
    """exact value of a double, and its exact decimal expansion"""
    return mp.mpf(xd), format(Decimal(xd), 'f')


def wrap(xv):
    return xv - 2*mp.pi*mp.floor((xv + mp.pi)/(2*mp.pi))


def kepler(M, e_):
    """exact solution of E - e sin E = M: bisection on [Mr - e, Mr + e] (F changes sign there), then Newton"""
    if e_ == 0:
        return M
    k = 2*mp.pi*mp.floor((M + mp.pi)/(2*mp.pi))
    Mr = M - k
    lo, hi = Mr - e_, Mr + e_
    for _ in range(80):
        mid = (lo + hi)/2
        if mid - e_*mp.sin(mid) - Mr > 0:
            hi = mid
        else:
            lo = mid
    E = (lo + hi)/2
    for _ in range(20):
        dE = (E - e_*mp.sin(E) - Mr)/(1 - e_*mp.cos(E))
        E -= dE
        if abs(dE) < mp.mpf(10)**(-38):
            break
    return E + k


def true_anomaly(M, e_):
    E = kepler(M, e_)
    return 2*mp.atan2(mp.sqrt(1 + e_)*mp.sin(E/2), mp.sqrt(1 - e_)*mp.cos(E/2))


def t2(cv):
    xv = 1 - 5*cv*cv
    if xv == 0:                                   # never reached for a double c (c^2 = 1/5 has no rational root)
        return mp.mpf(0), 100*(-10*cv)            # dT2/dx = 100 at x = 0
    T = -mp.expm1(-100*xv*xv)/xv
    dTdx = (200*xv*xv*mp.exp(-100*xv*xv) + mp.expm1(-100*xv*xv))/(xv*xv)
    return T, dTdx*(-10*cv)


def mean2osc(m, crit, retro):
    a, e_, i, raan, argp, M = m
    mirror = retro == 'mirror' and i > mp.pi/2
    if mirror:
        i = mp.pi - i
        raan = -raan
    A = a/RE
    J2v, J3v, J4v, J5v = JV
    cv = mp.cos(i)
    sIv = mp.sin(i)
    eta = mp.sqrt((1 - e_)*(1 + e_))
    beta = 1/(1 + eta)
    xv = 1 - 5*cv*cv
    T0 = 1/xv
    f = true_anomaly(M, e_)
    phi = wrap(f - M)
    g = argp
    q = {}
    for k in ('da', 'de', 'edl', 'dI', 'sdh', 'dz'):
        q[k] = F['sy_sp_' + k](A, e_, cv, eta, sIv, beta, f, g, phi, J2v)
    # Phipps option: the direct forms (lpp, with 1/sinI kept) where T2 differs from 1/x in double precision, the
    # T-forms (lp) elsewhere, exactly as bl_m2o_row.m decides; at the switch T2 equals 1/x to rounding (dT2/dc
    # differs from 10c/x^2 by up to about 4e-15 relative there, 19 ulp: negligible).
    # The decision is made in double, as bl_mean2osc.m does (x = 1 - 5*c*c evaluated left to right); it depends on
    # the rounding only for 0.598 < |x| < 0.612 (BL_7, Part 4), and no test state lies there (checked below).
    direct = False
    if crit == 'phipps':
        cd = math.cos(float(i))
        xd = 1 - 5*cd*cd
        direct = True if xd == 0 else (-math.expm1(-100*xd*xd)/xd) - 1/xd != 0
    for k in ('de', 'edl', 'dI', 'sdh', 'dz'):
        if direct:
            Tc, Tcp = t2(cv)
            q[k] += F['sy_lpp_' + k](A, e_, cv, eta, sIv, beta, Tc, Tcp, g, J2v, J3v, J4v, J5v)
        else:
            q[k] += F['sy_lp_' + k](A, e_, cv, eta, sIv, beta, T0, g, J2v, J3v, J4v, J5v)
    epv = e_ + q['de']
    ao = a + RE*q['da']
    eo = mp.sqrt(epv**2 + q['edl']**2)
    Mo = mp.atan2(epv*mp.sin(M) + q['edl']*mp.cos(M), epv*mp.cos(M) - q['edl']*mp.sin(M))
    p_ = mp.sin(i/2) + mp.cos(i/2)*q['dI']/2
    q_ = q['sdh']/(2*mp.cos(i/2))
    io = 2*mp.asin(mp.sqrt(p_**2 + q_**2))
    raano = mp.atan2(p_*mp.sin(raan) + q_*mp.cos(raan), p_*mp.cos(raan) - q_*mp.sin(raan))
    z = M + argp + raan + q['dz']
    argpo = z - Mo - raano
    if mirror:
        io = mp.pi - io
        raano = -raano
    Mo = M + wrap(Mo - M)
    return [ao, eo, io, raano % (2*mp.pi), wrap(argpo) % (2*mp.pi), Mo]


def rates(m):
    a, e_, i = m[0], m[1], m[2]
    A = a/RE
    cv = mp.cos(i)
    eta = mp.sqrt((1 - e_)*(1 + e_))
    n0 = mp.sqrt(MU/a**3)
    return [n0*(1 + F['sy_sec_dsl'](A, e_, cv, eta, JV[0], JV[2])), n0*F['sy_sec_dsg'](A, e_, cv, eta, JV[0], JV[2]),
            n0*F['sy_sec_dsh'](A, e_, cv, eta, JV[0], JV[2])]


def coe2rv(k):
    a, e_, i, O, w, M = k
    E = kepler(M, e_)
    eta = mp.sqrt((1 - e_)*(1 + e_))
    n_ = mp.sqrt(MU/a**3)
    xp, yp = a*(mp.cos(E) - e_), a*eta*mp.sin(E)
    den = 1 - e_*mp.cos(E)
    vx, vy = -a*n_*mp.sin(E)/den, a*n_*eta*mp.cos(E)/den
    R_ = mp.matrix([[mp.cos(O), -mp.sin(O), 0], [mp.sin(O), mp.cos(O), 0], [0, 0, 1]]) * \
        mp.matrix([[1, 0, 0], [0, mp.cos(i), -mp.sin(i)], [0, mp.sin(i), mp.cos(i)]]) * \
        mp.matrix([[mp.cos(w), -mp.sin(w), 0], [mp.sin(w), mp.cos(w), 0], [0, 0, 1]])
    r = [R_[j, 0]*xp + R_[j, 1]*yp for j in range(3)]
    v = [R_[j, 0]*vx + R_[j, 1]*vy for j in range(3)]
    return r + v


deg = lambda dv: dv*3.141592653589793/180
STATES = [  # name, [a e i raan argp M] (doubles), allowed option sets
    ('LEO', [6878.137, 0.001, deg(51.6), 0.3, 1.1, 0.4], 'all'),
    ('SSO', [7078.137, 0.001, deg(98.2), 0.3, 1.1, 0.4], 'all'),
    ('LEOe', [7378.137, 0.05, deg(40.0), 0.3, 1.1, 0.4], 'all'),
    ('E0', [7000.0, 0.0, deg(30.0), 0.3, 1.1, 0.4], 'all'),
    ('I0', [7000.0, 0.05, 0.0, 0.3, 1.1, 0.4], 'all'),
    ('E0I0', [7000.0, 0.0, 0.0, 0.3, 1.1, 0.4], 'all'),
    ('GNSS', [26560.0, 0.01, deg(55.0), 2.0, 4.0, 3.0], 'all'),
    ('GTO', [24396.0, 0.7283, deg(7.0), 0.3, 1.1, 0.4], 'all'),
    ('HEO', [70000.0, 0.9, deg(30.0), 1.0, 2.0, 3.0], 'all'),
    ('HEO95', [140000.0, 0.95, deg(50.0), 1.0, 2.0, 3.0], 'all'),               # perigee 7000 km
    ('HEO99', [700000.0, 0.99, deg(30.0), 1.0, 2.0, 0.05], 'all'),              # perigee 7000 km, near perigee
    ('NC61', [9000.0, 0.1, deg(61.5), 0.3, 1.1, 0.4], 'all'),
    ('RET', [8000.0, 0.1, deg(130.0), 1.0, 2.0, 1.5], 'all'),
    ('REV', [7500.0, 0.2, deg(45.0), 5.0, 0.5, 25.0], 'all'),
    ('NEG', [7500.0, 0.2, deg(45.0), 0.5, 5.0, -2.5], 'all'),
    ('CRIT', [26600.0, 0.74, 1.1071487177940904, 0.3, 4.7, 0.4], 'phipps'),     # i = asin(2/sqrt(5)) in double
    ('R179', [7200.0, 0.02, deg(179.5), 0.3, 1.1, 0.4], 'mirror'),
    ('R180', [7200.0, 0.02, 3.141592653589793, 0.3, 1.1, 0.4], 'mirror'),
]
os.makedirs(outd, exist_ok=True)


def fmt(v):
    return mp.nstr(v, 30, min_fixed=-5, max_fixed=8, strip_zeros=False)


hdr_m = 'name_index,a,e,i,raan,argp,M,a_osc,e_osc,i_osc,raan_osc,argp_osc,M_osc,x_osc,y_osc,z_osc,vx_osc,vy_osc,vz_osc'
for crit in ('brouwer', 'phipps'):
    for retro in ('classical', 'mirror'):
        rows = [hdr_m]
        for k_, (nm, m, allow) in enumerate(STATES):
            if allow == 'phipps' and crit != 'phipps':
                continue
            if allow == 'mirror' and retro != 'mirror':
                continue
            ex = [exact(x_) for x_ in m]
            o = mean2osc([x_[0] for x_ in ex], crit, retro)
            rows.append(','.join([str(k_ + 1)] + [x_[1] for x_ in ex] + [fmt(v) for v in o] + [fmt(v) for v in coe2rv(o)]))
        open(os.path.join(outd, 'ref30_mean2osc_%s_%s.csv' % (crit, retro)), 'w', newline='\n').write('\n'.join(rows) + '\n')
        amb = [nm for nm, m, allow in STATES
               if 0.598 < abs(1 - 5*math.cos(m[2] if not (retro == 'mirror' and m[2] > math.pi/2) else math.pi - m[2])**2) < 0.612]
        check('ref30_mean2osc_%s_%s.csv: no state with 0.598 < |x| < 0.612 (direct/T-form choice independent of rounding)'
              % (crit, retro), not amb, str(amb) if amb else '')
        check('ref30_mean2osc_%s_%s.csv written' % (crit, retro), True, '(%d states)' % (len(rows) - 1))
rows = ['name_index,a,e,i,dM_dt,dargp_dt,draan_dt']
for k_, (nm, m, allow) in enumerate(STATES):
    if allow == 'mirror':
        continue                                   # rates are exactly equivariant; R179/R180 covered by T8 with mirror
    ex = [exact(x_) for x_ in m[:3]]
    rows.append(','.join([str(k_ + 1)] + [x_[1] for x_ in ex] + [fmt(v) for v in rates([x_[0] for x_ in ex])]))
open(os.path.join(outd, 'ref30_rates.csv'), 'w', newline='\n').write('\n'.join(rows) + '\n')
check('ref30_rates.csv written', True, '(%d states)' % (len(rows) - 1))
rows = ['name_index,a,e,i,raan,argp,M,x,y,z,vx,vy,vz']
for k_, (nm, m, allow) in enumerate(STATES):
    ex = [exact(x_) for x_ in m]
    rows.append(','.join([str(k_ + 1)] + [x_[1] for x_ in ex] + [fmt(v) for v in coe2rv([x_[0] for x_ in ex])]))
open(os.path.join(outd, 'ref30_coe2rv.csv'), 'w', newline='\n').write('\n'.join(rows) + '\n')
check('ref30_coe2rv.csv written', True, '(%d states)' % (len(rows) - 1))
rows = ['M,e,E']
for M_ in [0.0, 2.0**-40, -2.0**-40, 0.5, -0.5, 3.0, 3.140625, -3.140625, 3.1416015625, 10.0, -25.0, 1000.0]:
    for e_ in [0.0, 2.0**-30, 0.09375, 0.5, 0.875, 0.9921875, 1 - 2.0**-20]:
        Mx, Ms = exact(M_)
        ex_, es = exact(e_)
        rows.append(','.join([Ms, es, fmt(kepler(Mx, ex_))]))
open(os.path.join(outd, 'ref30_kepler.csv'), 'w', newline='\n').write('\n'.join(rows) + '\n')
check('ref30_kepler.csv written', True, '(%d pairs)' % (len(rows) - 1))
krows = rows
# constants used for every reference (exact decimals of the doubles of bl_options.m)
# rows: 1 mu [km^3/s^2], 2 re [km], 3..6 J2..J5; columns: the double of bl_options.m (exact decimal), the source value
rows = ['index,value_double_exact,value_source_30_digits']
rows.append('1,%s,398600.4415' % format(Decimal(398600.4415), 'f'))
rows.append('2,%s,6378.1363' % format(Decimal(6378.1363), 'f'))
for n_ in (2, 3, 4, 5):
    rows.append('%d,%s,%s' % (n_ + 1, format(Decimal(JD[n_]), 'f'), fmt(Jn[n_])))
open(os.path.join(outd, 'ref30_constants.csv'), 'w', newline='\n').write('\n'.join(rows) + '\n')
check('ref30_constants.csv written', True)

# Phipps T2 and dT2/dc at x = 1 - (5 c) c computed in double exactly as bl_t2.m does (x is the input there)
rows = ['c,x_double,T2,dT2dc']
for xt in [0.0, 1e-14, -1e-14, 1e-10, -1e-10, 9.9e-7, 1.01e-6, -9.9e-7, -1.01e-6, 9.9e-5, 1.01e-4, -9.9e-5, -1.01e-4,
           1e-3, -1e-3, 1e-2, -1e-2, 0.1, -0.1, 0.3, -0.3, 0.6, 0.62, -0.6, -0.62, 1.0, -4.0, 0.5, -2.0]:
    for sgn in (1, -1):
        cd = sgn*math.sqrt((1 - xt)/5)
        xd = 1 - 5*cd*cd
        xm, cm = mp.mpf(xd), mp.mpf(cd)
        if xd == 0:
            T, dTdx = mp.mpf(0), mp.mpf(100)
        else:
            T = -mp.expm1(-100*xm*xm)/xm
            dTdx = (200*xm*xm*mp.exp(-100*xm*xm) + mp.expm1(-100*xm*xm))/(xm*xm)
        rows.append(','.join([format(Decimal(cd), 'f'), format(Decimal(xd), 'f'), fmt(T), fmt(dTdx*(-10*cm))]))
open(os.path.join(outd, 'ref30_t2.csv'), 'w', newline='\n').write('\n'.join(rows) + '\n')
check('ref30_t2.csv written', True, '(%d values of c)' % (len(rows) - 1))

# The generated coefficient functions. Primary inputs (exact doubles): a, e, c, f, g, J2..J5. Derived inputs, exact:
# eta = sqrt(1 - e^2), sI = sqrt(1 - c^2), beta = 1/(1 + eta), phi = f - M(f, e), T = 1/x, Tc = T2(x),
# Tcp = dT2/dc (x = 1 - 5 c^2); the CSV gives them rounded to double (the arguments the MATLAB test passes) and the
# reference is the value at the exact point. So the reference does not depend on the form of the expression (the
# Maple forms reproduce it to 1e-25, BL_7), and the MATLAB error contains the rounding of the derived inputs as well.
# S = sum of |terms| of the function written as a sum of monomials, at the exact point: the rounding error of the
# evaluation (inputs included) is a small multiple of eps*S (Higham 2002, ch. 3-5); S/|f| is its condition number.
SCALE = {}
for name, (ex, ar) in funcs.items():
    SCALE[name] = sp.lambdify(ar, sp.Add(*[sp.Abs(t_) for t_ in sp.Add.make_args(sp.expand(ex))]), 'mpmath')
EG = [0.0, 1e-3, 0.1, 0.5, 0.9, 0.99]
IG = [0.0, 1.0, 30.0, 40.0, 63.4, 90.0, 120.0, 150.0, 179.0]
# the Phipps forms (lpp) are used only where T2 differs from 1/x in double precision, 55.4-73.8 and 106.2-124.6 deg
# (c < 0 there with retrograde = 'classical'); rc9 and earlier tested them at 40, 63.4, 90 and 120 deg, two of which
# the package never uses (referee R2 of rc9)
IGP = [56.0, 60.0, 63.4, 66.7, 70.0, 73.0, 110.0, 116.6, 124.0]
GF = [(0.7, 0.3), (2.2, 2.9)]                                    # (g, f) pairs
groups = {'sp': [k for k in funcs if k.startswith('sy_sp_')], 'lp': [k for k in funcs if k.startswith('sy_lp_')],
          'lpp': [k for k in funcs if k.startswith('sy_lpp_')], 'sec': [k for k in funcs if k.startswith('sy_sec_')]}
for grp, names in groups.items():
    ar = funcs[names[0]][1]
    assert all(funcs[k][1] == ar for k in names)
    rows = ['point,' + ','.join(str(x_) for x_ in ar) + ',' + ','.join('%s,S_%s' % (k, k) for k in names)]
    npt = 0
    for e_ in EG:
        for ideg in (IGP if grp == 'lpp' else IG):
            for g_, f_ in (GF if grp != 'sec' else GF[:1]):
                c_ = float(mp.cos(mp.mpf(deg(ideg))))            # correctly rounded (math.cos is platform libm)
                em, cm, fm_ = mp.mpf(e_), mp.mpf(c_), mp.mpf(f_)
                etam = mp.sqrt((1 - em)*(1 + em))
                Em = 2*mp.atan(mp.sqrt((1 - em)/(1 + em))*mp.tan(fm_/2))
                Mm = Em - em*mp.sin(Em)
                xm_ = 1 - 5*cm*cm
                T2m, Tpm = t2(cm)
                ex_val = dict(a=mp.mpf(2), e=em, c=cm, eta=etam, sI=mp.sqrt((1 - cm)*(1 + cm)), beta=1/(1 + etam),
                              f=fm_, g=mp.mpf(g_), phi=fm_ - Mm, T=1/xm_, Tc=T2m, Tcp=Tpm,
                              J2=JV[0], J3=JV[1], J4=JV[2], J5=JV[3])
                xm = [ex_val[str(x_)] for x_ in ar]
                xs = [float(v_) for v_ in xm]                     # rounded to double (exact for the primary inputs)
                cells = []
                for k in names:
                    cells += [fmt(F[k](*xm)), mp.nstr(SCALE[k](*xm), 6)]
                npt += 1
                rows.append(','.join([str(npt)] + [format(Decimal(x_), 'f') for x_ in xs] + cells))
    open(os.path.join(outd, 'ref30_fun_%s.csv' % grp), 'w', newline='\n').write('\n'.join(rows) + '\n')
    check('ref30_fun_%s.csv written' % grp, True, '(%d points x %d functions)' % (npt, len(names)))

# self-check of the references: Kepler residuals
worst = 0
for line in krows[1:]:
    Ms, es, Es = line.split(',')
    worst = max(worst, abs(mp.mpf(Es) - mp.mpf(es)*mp.sin(mp.mpf(Es)) - mp.mpf(Ms)))
check("Kepler references: residual |E - e sin E - M| < 1e-27 (1 + |M|)", worst < mp.mpf("1e-27")*(1 + 1000), '(max %s)' % mp.nstr(worst, 3))
summary('sy_7')
