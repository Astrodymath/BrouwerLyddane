"""check_bl7_logic.py -- dry run of the Maple worksheet maple/BL_7_assembly.mpl, Part 6, in Python.

BL_7 recomputes every 30-digit reference of the MATLAB test T8 (tests/vectors/ref30_*.csv) from the Maple
derivation. This script runs the same steps in the same order, with the sympy forms in place of the Maple forms:
the CSV files read as exact rationals, the derived inputs computed exactly, l chosen so that f - l = wrap(f - M),
the check that no state lies in the band where the double-precision Phipps decision depends on rounding, the floor
of S, and every column index. Two sets of forms are used:
  (1) the final forms (sy_5.pkl: the forms of the generated code),
  (2) Brouwer's unregularized forms (sy_4.pkl), wherever they are defined (e > 0, sin i > 0).
(2) shows that the references are values of the functions, not of one form of the expressions, which is what BL_7
relies on when it compares the (different) Maple forms with them. Tolerances as in BL_7: 1e-25 (Kepler 1e-27).

Usage: python check_bl7_logic.py VECTORDIR PKLDIR
  VECTORDIR holds ref30_*.csv; PKLDIR holds sy_4.pkl and sy_5.pkl (run_all.py calls it with its work folders).
Expected: 22 PASS, 0 FAIL; every comparison at about 3e-30 (the 30 printed digits).
"""
import os
import pickle
import sys
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 50
VDIR = sys.argv[1]
PDIR = sys.argv[2] if len(sys.argv) > 2 else '.'
RESULTS = {}


def readcsv(name):
    """header (list of names) and rows (lists of exact rationals) of a reference file"""
    lines = open(os.path.join(VDIR, name)).read().strip().split('\n')
    return lines[0].split(','), [[Fraction(x) for x in line.split(',')] for line in lines[1:]]


def mpf(q):
    """a rational as an mpf at the working precision"""
    return mp.mpf(q.numerator)/q.denominator


def report(label, w, tol):
    ok = w <= tol
    print('%s  %-72s %.2e (tol %.0e)' % ('PASS' if ok else 'FAIL', label, float(w), tol))
    RESULTS[label] = ok


def wrap(x):
    """x reduced to [-pi, pi)"""
    return x - 2*mp.pi*mp.floor((x + mp.pi)/(2*mp.pi))


def kepler(M, e):
    """E - e sin E = M: bisection on [Mr - e, Mr + e] (F changes sign there), then Newton (as BLkep in BL_7)"""
    if e == 0:
        return M
    k = 2*mp.pi*mp.floor((M + mp.pi)/(2*mp.pi))
    Mr = M - k
    lo, hi = Mr - e, Mr + e
    for _ in range(175):
        mid = (lo + hi)/2
        if mid - e*mp.sin(mid) - Mr > 0:
            hi = mid
        else:
            lo = mid
    E = (lo + hi)/2
    for _ in range(4):
        E = E - (E - e*mp.sin(E) - Mr)/(1 - e*mp.cos(E))
    return E + k


def true_anomaly(M, e):
    E = kepler(M, e)
    return 2*mp.atan2(mp.sqrt(1 + e)*mp.sin(E/2), mp.sqrt(1 - e)*mp.cos(E/2))


def t2(c, x):
    """Phipps T2 and dT2/dc at x = 1 - 5 c^2 (100 digits inside: 1 - exp(-100 x^2) cancels for small x)"""
    with mp.workdps(100):
        if x == 0:
            return mp.mpf(0), 100*(-10*c)
        T = -(mp.exp(-100*x**2) - 1)/x
        dTdx = (200*x**2*mp.exp(-100*x**2) + (mp.exp(-100*x**2) - 1))/x**2
        return +T, +(dTdx*(-10*c))


def Rz(x):
    return mp.matrix([[mp.cos(x), -mp.sin(x), 0], [mp.sin(x), mp.cos(x), 0], [0, 0, 1]])


def Rx(x):
    return mp.matrix([[1, 0, 0], [0, mp.cos(x), -mp.sin(x)], [0, mp.sin(x), mp.cos(x)]])


def coe2rv(el):
    a, e, i, O, w, M = el
    E = kepler(M, e)
    eta = mp.sqrt((1 - e)*(1 + e))
    n = mp.sqrt(MU/a**3)
    xp, yp = a*(mp.cos(E) - e), a*eta*mp.sin(E)
    den = 1 - e*mp.cos(E)
    vx, vy = -a*n*mp.sin(E)/den, a*n*eta*mp.cos(E)/den
    R = Rz(O)*Rx(i)*Rz(w)
    return [R[j, 0]*xp + R[j, 1]*yp for j in range(3)] + [R[j, 0]*vx + R[j, 1]*vy for j in range(3)]


def reldiff(v, ref):
    return mp.sqrt(sum((v[j] - ref[j])**2 for j in range(len(ref))))/mp.sqrt(sum(x**2 for x in ref))


def call(name, values):
    """generated function `name` at the values (a dict by argument name)"""
    return FUN[name](*[values[str(s_)] for s_ in FORMS[name][1]])


# ---------------------------------------------------------------- constants, Kepler, coe2rv, rates, T2
cst = readcsv('ref30_constants.csv')[1]
MU, RE = mpf(cst[0][1]), mpf(cst[1][1])
JV = [mpf(cst[k][1]) for k in range(2, 6)]                          # J2..J5, exact doubles
w = 0
for r in readcsv('ref30_kepler.csv')[1]:
    w = max(w, abs(kepler(mpf(r[0]), mpf(r[1])) - mpf(r[2]))/(1 + abs(mpf(r[0]))))
report('ref30_kepler.csv: max |E - Eref|/(1 + |M|)', w, 1e-27)
w = 0
for r in readcsv('ref30_coe2rv.csv')[1]:
    st, ref = coe2rv([mpf(x) for x in r[1:7]]), [mpf(x) for x in r[7:13]]
    w = max(w, reldiff(st[:3], ref[:3]), reldiff(st[3:], ref[3:]))
report('ref30_coe2rv.csv: max relative error of r and v', w, 1e-25)
FORMS = pickle.load(open(os.path.join(PDIR, 'sy_5.pkl'), 'rb'))
FUN = {k: sp.lambdify(ar, ex, 'mpmath') for k, (ex, ar) in FORMS.items()}
w = 0
for r in readcsv('ref30_rates.csv')[1]:
    a, e, i = mpf(r[1]), mpf(r[2]), mpf(r[3])
    n0 = mp.sqrt(MU/a**3)
    val = dict(a=a/RE, e=e, c=mp.cos(i), eta=mp.sqrt((1 - e)*(1 + e)), J2=JV[0], J4=JV[2])
    rates = [n0*(1 + call('sy_sec_dsl', val)), n0*call('sy_sec_dsg', val), n0*call('sy_sec_dsh', val)]
    w = max(w, max(abs(rates[j] - mpf(r[4 + j]))/n0 for j in range(3)))
report('ref30_rates.csv: max |rate - ref|/n0', w, 1e-25)
w = 0
tiny = mp.mpf('1e-300')
for r in readcsv('ref30_t2.csv')[1]:
    T, Tp = t2(mpf(r[0]), mpf(r[1]))
    w = max(w, abs(T - mpf(r[2]))/max(abs(mpf(r[2])), tiny), abs(Tp - mpf(r[3]))/max(abs(mpf(r[3])), tiny))
report('ref30_t2.csv: max relative error of T2 and dT2/dc', w, 1e-25)

# ---------------------------------------------------------------- the coefficient functions
# Brouwer's forms (sy_4: symbols a, e, c, f, g, l, J2..J5; eta and sin i explicit square roots)
d4 = pickle.load(open(os.path.join(PDIR, 'sy_4.pkl'), 'rb'))
BROUWER = {}
for grp, forms in (('sp', d4['SP']), ('lp', d4['LP'])):
    for k, v in forms.items():
        ar = sorted(v.free_symbols, key=lambda s_: s_.name)
        BROUWER['sy_%s_%s' % (grp, k)] = (sp.lambdify(ar, v, 'mpmath'), [s_.name for s_ in ar])
floor_S = mp.mpf('1e-20')        # S = 0 only where every term vanishes; the floor absorbs the 50-digit noise
for grp in ('sp', 'lp', 'lpp', 'sec'):
    hdr, rows = readcsv('ref30_fun_%s.csv' % grp)
    na = 0                                                          # number of argument columns
    for j in range(1, len(hdr)):
        if hdr[j].startswith('sy_'):
            break
        na += 1
    argn = hdr[1:na + 1]
    names = hdr[na + 1::2]                                          # columns: value, S, value, S, ...
    w = wb = 0
    nb = 0
    for r in rows:
        pv = {argn[j]: mpf(r[j + 1]) for j in range(na)}
        e, c = pv['e'], pv['c']
        eta = mp.sqrt((1 - e)*(1 + e))
        x = 1 - 5*c**2
        val = dict(a=pv['a'], e=e, c=c, eta=eta, sI=mp.sqrt((1 - c)*(1 + c)), beta=1/(1 + eta), J2=pv['J2'])
        for jn in ('J3', 'J4', 'J5', 'g'):
            if jn in argn:
                val[jn] = pv[jn]
        if 'T' in argn:
            val['T'] = 1/x
        if 'Tc' in argn:
            val['Tc'], val['Tcp'] = t2(c, x)
        if 'f' in argn:
            Ef = 2*mp.atan(mp.sqrt((1 - e)/(1 + e))*mp.tan(pv['f']/2))
            val['f'] = pv['f']
            val['l'] = Ef - e*mp.sin(Ef)                            # l = M(f, e)
            val['phi'] = val['f'] - val['l']
        for j, nm in enumerate(names):
            ref, S = mpf(r[na + 1 + 2*j]), mpf(r[na + 2 + 2*j])
            w = max(w, abs(call(nm, val) - ref)/(S + floor_S))
            if nm in BROUWER and e > 0 and val['sI'] > 0:
                fb, an = BROUWER[nm]
                wb = max(wb, abs(fb(*[val[s_] for s_ in an]) - ref)/(S + floor_S))
                nb += 1
    report('ref30_fun_%s.csv (%d functions x %d points), final forms: max |f - ref|/S' % (grp, len(names), len(rows)),
           w, 1e-25)
    if nb:
        report('ref30_fun_%s.csv, Brouwer forms (%d evaluations, e > 0, sin i > 0)' % (grp, nb), wb, 1e-25)


# ---------------------------------------------------------------- mean2osc (the mirror of bl_mean2osc.m)
def mean2osc(m, crit, retro):
    a, e, i, O, w, M = m
    mirror = retro == 'mirror' and i > mp.pi/2
    if mirror:
        i, O = mp.pi - i, -O
    c = mp.cos(i)
    eta = mp.sqrt((1 - e)*(1 + e))
    x = 1 - 5*c**2
    f = true_anomaly(M, e)
    l = f - wrap(f - M)                    # f - l = phi = wrap(f - M), as bl_mean2osc.m; l = M modulo 2 pi
    val = dict(a=a/RE, e=e, c=c, eta=eta, sI=mp.sin(i), beta=1/(1 + eta), f=f, g=w, l=l, phi=f - l,
               J2=JV[0], J3=JV[1], J4=JV[2], J5=JV[3], T=1/x)
    direct = crit == 'phipps' and abs(x) < 0.6118   # certain outside 0.598 < |x| < 0.612 (checked below)
    if direct:
        val['Tc'], val['Tcp'] = t2(c, x)
    q = {k: call('sy_sp_' + k, val) for k in ('da', 'de', 'edl', 'dI', 'sdh', 'dz')}
    for k in ('de', 'edl', 'dI', 'sdh', 'dz'):
        q[k] += call(('sy_lpp_' if direct else 'sy_lp_') + k, val)
    ep = e + q['de']
    ao = a + RE*q['da']
    eo = mp.sqrt(ep**2 + q['edl']**2)
    Mo = mp.atan2(ep*mp.sin(M) + q['edl']*mp.cos(M), ep*mp.cos(M) - q['edl']*mp.sin(M))
    p_ = mp.sin(i/2) + mp.cos(i/2)*q['dI']/2
    q_ = q['sdh']/(2*mp.cos(i/2))
    io = 2*mp.asin(mp.sqrt(p_**2 + q_**2))
    Oo = mp.atan2(p_*mp.sin(O) + q_*mp.cos(O), p_*mp.cos(O) - q_*mp.sin(O))
    wo = M + w + O + q['dz'] - Mo - Oo
    if mirror:
        io, Oo = mp.pi - io, -Oo
    return [ao, eo, io, Oo, wo, M + wrap(Mo - M)]


for crit in ('brouwer', 'phipps'):
    for retro in ('classical', 'mirror'):
        rows = readcsv('ref30_mean2osc_%s_%s.csv' % (crit, retro))[1]
        w = wel = 0
        nband = 0
        for r in rows:
            v = [mpf(x) for x in r]
            i = mp.pi - v[3] if (retro == 'mirror' and v[3] > mp.pi/2) else v[3]
            if 0.598 < abs(1 - 5*mp.cos(i)**2) < 0.612:
                nband += 1
            oe = mean2osc(v[1:7], crit, retro)
            st = coe2rv(oe)
            w = max(w, reldiff(st[:3], v[13:16]), reldiff(st[3:], v[16:19]))
            wel = max(wel, abs(oe[0] - v[7])/v[7], abs(oe[1] - v[8]), abs(oe[2] - v[9]))
        name = 'ref30_mean2osc_%s_%s.csv' % (crit, retro)
        report('%s (%d states): max relative error of r and v' % (name, len(rows)), w, 1e-25)
        report('%s: max error of a (relative), e, i' % name, wel, 1e-25)
        report('%s: states with 0.598 < |x| < 0.612 (must be none)' % name, nband, 0)
npass = sum(RESULTS.values())
print('check_bl7_logic: %d PASS, %d FAIL' % (npass, len(RESULTS) - npass))
sys.exit(0 if npass == len(RESULTS) else 1)
