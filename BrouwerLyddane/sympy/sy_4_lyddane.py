"""sy_4_lyddane.py -- Lyddane's non-singular quantities, symbolic regularization, T-form, Phipps option.
The mirror of maple/BL_4_Lyddane.mpl.

Old (osculating) = new (mean) + delta, from the von Zeipel generators (sy_1: W1, sy_2: S*):
  short period:  dL = W1_l, dG = W1_g, dl = -W1_L, dg = -W1_G, dh = -W1_H
  long period:   dG = S*_g,            dl = -S*_L, dg = -S*_G, dh = -S*_H
First order in the deltas: da = 2 L dL; de = eta^2/(e L) dL - eta/(e L) dG; dI = c dG/(G sinI) (dH = 0, zonal);
Lyddane's quantities e*dl, sinI*dh, dz = dl + dg + dh.
Regularization: every 1/e and 1/sinI is removed symbolically (numerator P + eta Q, 1 - eta = e^2 beta; division of the
sinI-free part by 1 - c^2, or by 1 - c leaving 1/(1 + c), singular only at 180 deg). Then every factor eta^2 = 1 - e^2
hidden in the numerator is cancelled against the denominator (cancel_eta: conditioning at high e). T-form: powers of the critical
divisor written as powers of T = 1/(1 - 5c^2). Phipps option: S* = Q + R T exactly, then T -> Tc = T2(c), T' -> Tcp.
Output: sy_4.pkl (regular, tform, phipps_direct).
"""
import pickle
import random
import time
import numpy as np
import mpmath as mp
import sympy as sp
from sy_lib import (a, e, c, f, g, J2, J3, J4, J5, lsym, eta, s, L, G, dl, dL, dG, dH, dg, check, summary,
                    cancel_eta, pole_order, exact_equal, exact_value, EXACT_NPTS, EXACT_PTS)

print('\n==== sy_4: Lyddane quantities, regularization, T-form, Phipps ====', flush=True)
W1 = pickle.load(open('sy_1.pkl', 'rb'))['W1']
Sst = pickle.load(open('sy_2.pkl', 'rb'))['Sst']

# ---- the deltas in Brouwer's form (with 1/e and 1/sinI) ----
DLv = sp.diff(W1, lsym) + dl(W1)
DGv = dg(W1)
SP = dict(da=2*L*DLv, de=eta**2/(e*L)*DLv - eta/(e*L)*DGv, edl=-e*dL(W1), dI=c*DGv/(G*s), sdh=-s*dH(W1),
          dz=-(dL(W1) + dG(W1) + dH(W1)))
DGl = dg(Sst)
LP = dict(de=-eta/(e*L)*DGl, edl=-e*dL(Sst), dI=c*DGl/(G*s), sdh=-s*dH(Sst), dz=-(dL(Sst) + dG(Sst) + dH(Sst)))

# ---- regularization ----
from sy_lib import ETA_S as E, SI_S as Sg, BETA_S as B   # eta = sqrt(1-e^2), sI = sqrt(1-c^2), beta = 1/(1+eta)


def regularize(X, name, do_sI=True):
    t0 = time.time()
    Y = X.subs({sp.sqrt(1 - e**2): E, sp.sqrt(1 - c**2): Sg})
    Y = sp.together(sp.expand(Y))
    N, D = sp.fraction(Y)
    m = 0
    k = 0
    while sp.rem(D, e) == 0:
        D = sp.quo(D, e)
        m += 1
    while sp.rem(D, Sg) == 0:
        D = sp.quo(D, Sg)
        k += 1
    N = sp.expand(N)
    N = sp.expand(sp.rem(sp.Poly(N, E), sp.Poly(E**2 - (1 - e**2), E)).as_expr())
    N = sp.expand(sp.rem(sp.Poly(N, Sg), sp.Poly(Sg**2 - (1 - c**2), Sg)).as_expr())
    P = N.coeff(E, 0)
    Q = N.coeff(E, 1)
    if m > 0:
        assert m <= 2, (name, m)
        PQ = sp.expand(P + Q)
        rr = sp.rem(sp.Poly(PQ, e), sp.Poly(e**m, e)).as_expr()
        assert sp.expand(rr) == 0, (name, 'P+Q not divisible by e^m', m)
        N = sp.expand(sp.quo(sp.Poly(PQ, e), sp.Poly(e**m, e)).as_expr() - e**(2 - m)*B*Q)
    P2 = N.coeff(Sg, 0)
    Q2 = N.coeff(Sg, 1)
    if k > 0 and not do_sI:
        D = D*Sg**k
    elif k > 0:
        assert k == 1, (name, k)
        rr = sp.rem(sp.Poly(P2, c), sp.Poly(1 - c**2, c)).as_expr()
        if sp.expand(rr) == 0:
            N = sp.expand(Sg*sp.quo(sp.Poly(P2, c), sp.Poly(1 - c**2, c)).as_expr() + Q2)
        else:
            rr = sp.rem(sp.Poly(P2, c), sp.Poly(1 - c, c)).as_expr()
            assert sp.expand(rr) == 0, (name, 'not divisible by 1-c')
            N = sp.expand(Sg*sp.quo(sp.Poly(P2, c), sp.Poly(1 - c, c)).as_expr() + (1 + c)*Q2)
            D = D*(1 + c)
            print('      %s: factor 1/(1 + cos I) remains (singular only at I = 180 deg)' % name)
    print('      %-8s 1/e^%d and 1/sinI^%d removed%s (%.0f s)' % (name, m, k if do_sI else 0,
          ' (1/sinI kept)' if (k > 0 and not do_sI) else '', time.time() - t0), flush=True)
    return N/D


regular = {}
for grp, dd in (('SP', SP), ('LP', LP)):
    for k, v in dd.items():
        regular[grp + '_' + k] = regularize(v, grp + '_' + k)

# ---- T-form ----
T = sp.Symbol('T')


def tform(X):
    N, D = sp.fraction(sp.together(X))
    k = 0
    while sp.rem(sp.Poly(D, c), sp.Poly(5*c**2 - 1, c)).is_zero:
        D = sp.quo(sp.Poly(D, c), sp.Poly(5*c**2 - 1, c)).as_expr()
        k += 1
    if k == 0:
        return sp.expand(N)/D, 0
    Pl = sp.Poly(sp.expand(N), c)
    base = sp.Poly(1 - 5*c**2, c)
    out = 0
    j = 0
    while not Pl.is_zero and j <= k + 8:
        q, rm = sp.div(Pl, base)
        out += rm.as_expr()*T**(k - j)
        Pl = q
        j += 1
    assert Pl.is_zero
    return sp.expand((-1)**k*out)/D, k          # N/(5c^2 - 1)^k = (-1)^k N T^k


tf = {}
for key, v in regular.items():
    tf[key] = tform(v)
    print('      %-8s T-degree %d' % (key, tf[key][1]), flush=True)

# ---- conditioning: cancel the hidden factors eta^2 = 1 - e^2, group by group (sy_lib.cancel_eta) ----
# For every function the coefficient of eta^-K at e = 1 must be nonzero: the function has a pole of order K at e -> 1
# and no form with a lower power of eta exists. Checked symbolically (the coefficient) and numerically (the order of
# the pole, measured on e = sqrt(1 - eta^2) at eta = 1e-6, 1e-8). In rc4 the three dz functions (= dl + dg + dh) kept
# one power of eta more than their pole order (the cancellation runs across groups, through beta = 1/(1 + eta)), at a
# cost in rounding of about 1/eta near e = 1; since rc5, cancel_eta writes such a numerator with one common power of
# beta and cancels again (step 4 in sy_lib.cancel_eta), and every function passes. The Maple forms (BL_4) are
# complete without that step.
KETA = {}                                              # power of eta of each function, coefficient at e = 1 nonzero


def keta_checks(key, out, K, lead_ok):
    KETA[key] = (K, lead_ok)
    check('%s: eta^%d left; coefficient of eta^-%d at e = 1 nonzero' % (key, K, K), lead_ok)
    q = pole_order(out)
    check('%s: pole order at e -> 1 measured numerically = %d' % (key, K), abs(q - K) < 0.01, '(%.4f)' % q)


for key, (v, k) in tf.items():
    N, D = sp.fraction(sp.together(v))
    out, K, lead_ok = cancel_eta(N, D, key)
    tf[key] = (out, k)
    keta_checks(key, out, K, lead_ok)

# ---- checks: regular forms and T-forms equal Brouwer's forms (50 digits at 20 random points; then exactly) ----
Jsym = (J2, J3, J4, J5)
mp.mp.dps = 50
rng = np.random.default_rng(1)
for key, (v, k) in tf.items():
    grp, q = key.split('_', 1)
    ref = SP[q] if grp == 'SP' else LP[q]
    fr = sp.lambdify((a, e, c, f, g, lsym, *Jsym, E, Sg, B, T), v, 'mpmath')
    fm = sp.lambdify((a, e, c, f, g, lsym, *Jsym), ref, 'mpmath')
    w = 0
    for _ in range(20):
        p = [mp.mpf(x) for x in rng.uniform([1.1, .02, -.95, -3, -3, -3], [4, .85, .95, 3, 3, 3])]
        Jv = [mp.mpf(1)/1000, mp.mpf(-2)/10**6, mp.mpf(-3)/(2*10**6), mp.mpf(-2)/10**7]
        et = mp.sqrt(1 - p[1]**2)
        ex = fm(*p, *Jv)
        w = max(w, abs((fr(*p, *Jv, et, mp.sqrt(1 - p[2]**2), 1/(1 + et), 1/(1 - 5*p[2]**2)) - ex)/ex))
    check('%s regular T-form = Brouwer form' % key, w < mp.mpf('1e-40'), '(50 digits, 20 points, max %.1e)' % float(w))
# the same identities exactly: rational arithmetic at random rational points (sy_lib.exact_equal)
for key, (v, k) in tf.items():
    grp, q = key.split('_', 1)
    ref = SP[q] if grp == 'SP' else LP[q]
    check('%s regular T-form = Brouwer form, exact' % key, exact_equal(v, ref), '(rational arithmetic, %d points)' % EXACT_NPTS)
check('negative control: the exact test sees J3 -> -J3 in LP_dz', not exact_equal(tf['LP_dz'][0].xreplace({J3: -J3}), LP['dz']))
for key, (v, k) in tf.items():
    num, den = sp.fraction(sp.together(v))
    check('%s: no 1/e, no 1/sinI, no critical divisor left' % key,
          sp.rem(sp.Poly(den, e), sp.Poly(e, e)).as_expr() != 0 and not den.has(Sg)
          and not sp.rem(sp.Poly(den, c), sp.Poly(5*c**2 - 1, c)).is_zero)

# ---- Phipps option: S* = Q + R T exactly, T -> Tc = T2(c), T' -> Tcp ----
SG = sp.Symbol('SG')
Shat = sp.expand(sp.simplify(Sst*(1 - 5*c**2))).subs(sp.sqrt(1 - c**2), SG)
N, D = sp.fraction(sp.together(Shat))
q, rm = sp.div(sp.Poly(sp.expand(N), c), sp.Poly(1 - 5*c**2, c))
Qp = (q.as_expr()/D).subs(SG, sp.sqrt(1 - c**2))
Rp = (rm.as_expr()/D).subs(SG, sp.sqrt(1 - c**2))
Tf = sp.Function('Tc')(c)
SPh = Qp + Rp*Tf
check('S* = Q + R T exactly', sp.simplify(SPh.subs(Tf, 1/(1 - 5*c**2)) - Sst) == 0)
Tc, Tcp = sp.symbols('Tc Tcp')


def fix(X):
    return X.subs(sp.Derivative(Tf, c), Tcp).subs(Tf, Tc)


DG_ = dg(SPh)
PH = dict(de=-eta/(e*L)*DG_, edl=-e*dL(SPh), dI=c*DG_/(G*s), sdh=-s*dH(SPh), dz=-(dL(SPh) + dG(SPh) + dH(SPh)))
PH = {k: fix(v) for k, v in PH.items()}
phipps_direct = {}
for k, v in PH.items():
    N, D = sp.fraction(sp.together(regularize(v, 'PH_' + k, do_sI=False)))
    phipps_direct[k], K, lead_ok = cancel_eta(N, D, 'PH_' + k)
    keta_checks('PH_' + k, phipps_direct[k], K, lead_ok)
for k, v in phipps_direct.items():
    back = v.subs({Tc: 1/(1 - 5*c**2), Tcp: 10*c/(1 - 5*c**2)**2})
    fr = sp.lambdify((a, e, c, g, *Jsym, E, Sg, B), back, 'mpmath')
    fm = sp.lambdify((a, e, c, g, *Jsym), LP[k], 'mpmath')
    w = 0
    for _ in range(20):
        p = [mp.mpf(x) for x in rng.uniform([1.1, .02, -.95, -3], [4, .85, .95, 3])]
        Jv = [mp.mpf(1)/1000, mp.mpf(-2)/10**6, mp.mpf(-3)/(2*10**6), mp.mpf(-2)/10**7]
        et = mp.sqrt(1 - p[1]**2)
        ex = fm(*p, *Jv)
        w = max(w, abs((fr(*p, *Jv, et, mp.sqrt(1 - p[2]**2), 1/(1 + et)) - ex)/ex))
    check('PH_%s with Tc -> T equals the Brouwer form' % k, w < mp.mpf('1e-40'), '(50 digits, 20 points, max %.1e)' % float(w))
    check('PH_%s with Tc -> T equals the Brouwer form, exact' % k, exact_equal(v, LP[k]),
          '(rational arithmetic, %d points)' % EXACT_NPTS)

# The checks above set Tc = 1/x and Tcp = 10c/x^2, Brouwer's slice, where the Phipps-specific content is invisible
# (referee R2 of rc9). Here Tc and Tcp are independent random rationals: the regularized and conditioned direct forms
# must equal the forms derived from S* = Q + R Tc before regularization (PH), for any Tc and Tcp. This shows that the
# code matches its design (T2 in the generator, exact derivatives); it says nothing about the design itself.
_grng = random.Random(20261126)
GEN_PTS = [(dict(val, Tc=sp.Rational(_grng.randrange(1, 2**40), 2**40)*100 - 50,
                 Tcp=sp.Rational(_grng.randrange(1, 2**40), 2**40)*1000 - 500), trig) for val, trig in EXACT_PTS]


def exact_equal_generic(X, Y):
    return all(exact_value(X, pt) == exact_value(Y, pt) for pt in GEN_PTS)


for k, v in phipps_direct.items():
    check('PH_%s = derivatives of Q + R Tc for independent Tc, Tcp, exact' % k, exact_equal_generic(v, PH[k]),
          '(rational arithmetic, %d points)' % len(GEN_PTS))
check('negative control: the generic test sees Tc -> Tc (1 + 1e-4) in PH_de',
      not exact_equal_generic(phipps_direct['de'].xreplace({Tc: Tc*(1 + sp.Rational(1, 10**4))}), PH['de']))
check('negative control: the generic test sees Tcp -> Tcp (1 + 1e-4) in PH_dz',
      not exact_equal_generic(phipps_direct['dz'].xreplace({Tcp: Tcp*(1 + sp.Rational(1, 10**4))}), PH['dz']))

pickle.dump(dict(SP=SP, LP=LP, regular=regular, tform=tf, phipps_direct=phipps_direct, KETA=KETA), open('sy_4.pkl', 'wb'))
summary('sy_4')
