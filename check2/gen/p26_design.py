"""p26_design.py -- design study for check 2 v01-05, item P2.6 (mean e and i along the numerical truth over a window
that grows like 1/s, i.e. a fixed swing of the perigee). Which orbits make P2.6 see a wrong long-period term?

Python mirror of the package (sympy/pymirror/blpy.py with the shipped sy_* functions, bl_gen_sympy.py) and the
truth model of check 1B (check1b/gen/truth.py: DOP853, J2-J5, the package's constants). Same procedure as
bl_check2.m: field J2 -> s J2, J3..J5 -> s^2 J3..J5, s = 1, 1/2, 1/4; start [a e i] with raan 0.3, argp 1.1, true
anomaly 0.4 (osculating); window T1/s days, 2000 epochs, rtol 1e-12; spread (max - min) of the mean e and i from
osc2mean of the true state; exact cubic fit E(s) = c1 s + c2 s^2 + c3 s^3; reported |c1|/E(1) (test: <= 0.05).
Mutants (applied to all ten long-period functions sy_lp_*, sy_lpp_*, as check 2's mutants M4..M9 are):
  M4 J3 sign (all), M5 J3 sign (Phipps forms sy_lpp_* only), M6 J5 sign, M7 J5 x 1.5, M8 J4 sign, M9 J2^2 part sign.
    python p26_design.py ORBIT [ORBIT ...]        (orbits: see ORBITS below; prints one line per mutant)
"""
import math
import os
import sys
import warnings

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, 'BrouwerLyddane', 'sympy', 'pymirror'))
sys.path.insert(0, os.path.join(ROOT, 'check1b', 'gen'))
import blpy as B        # noqa: E402
import truth as T       # noqa: E402
G = B.G
warnings.simplefilter('ignore')

ORBITS = {   # name: (a, e, i_deg, critical, T1 days)
    'LEOe40': (7378.137, 0.05, 40.0, 'brouwer', 15.0),
    'LEOe20': (7378.137, 0.05, 20.0, 'brouwer', 9.0),
    'LEOe55': (7378.137, 0.05, 55.0, 'brouwer', 30.0),
    'LEOe85': (7378.137, 0.05, 85.0, 'brouwer', 15.0),
    'PH58': (8000.0, 0.1, 58.0, 'phipps', 30.0),
    'PH70': (8000.0, 0.1, 70.0, 'phipps', 30.0),
    'LEOe55h': (7378.137, 0.05, 55.0, 'brouwer', 15.0),     # the same orbits over half the window
    'PH58h': (8000.0, 0.1, 58.0, 'phipps', 15.0),
}
ORIG = {n: getattr(G, n) for n in dir(G) if n.startswith('sy_')}


def set_mut(kind):
    for n, f in ORIG.items():
        setattr(G, n, f)
    for n, f in ORIG.items():
        lp, lpp = n.startswith('sy_lp_'), n.startswith('sy_lpp_')
        if not (lp or lpp):
            continue
        if kind == 'M4':
            setattr(G, n, (lambda f: lambda *a: f(*a[:-3], -a[-3], a[-2], a[-1]))(f))
        elif kind == 'M5' and lpp:
            setattr(G, n, (lambda f: lambda *a: f(*a[:-3], -a[-3], a[-2], a[-1]))(f))
        elif kind == 'M6':
            setattr(G, n, (lambda f: lambda *a: f(*a[:-1], -a[-1]))(f))
        elif kind == 'M7':
            setattr(G, n, (lambda f: lambda *a: f(*a[:-1], 1.5*a[-1]))(f))
        elif kind == 'M8':
            setattr(G, n, (lambda f: lambda *a: f(*a[:-2], -a[-2], a[-1]))(f))
        elif kind == 'M9':   # the J2^2 part (J3 = J4 = J5 = 0) with the wrong sign
            setattr(G, n, (lambda f: lambda *a: f(*a) - 2*f(*a[:-3], 0.0, 0.0, 0.0))(f))


def truth(name, s):
    a, e, ideg, crit, T1 = ORBITS[name]
    J = {n: (s if n == 2 else s*s)*T.JJ[n] for n in (2, 3, 4, 5)}
    ts = np.linspace(0, T1*86400/s, 2000)
    x0, X0 = T.orbit(a, e, math.radians(ideg), 0.3, 1.1, 0.4)
    x, X = T.integrate(x0, X0, ts, J, rtol=1e-12, atol=1e-11)
    return ts, x, X, J


def main(names):
    S = [1.0, 0.5, 0.25]
    A = np.array([[s**k for k in (1, 2, 3)] for s in S])
    for name in names:
        a, e, ideg, crit, T1 = ORBITS[name]
        TR = {s: truth(name, s) for s in S}
        for kind in ('none', 'M4', 'M5', 'M6', 'M7', 'M8', 'M9'):
            set_mut(kind)
            E = np.zeros((3, 2)); swing = 0.0
            for h, s in enumerate(S):
                ts, x, X, J = TR[s]
                o = B.default_options()
                o.update(J2=J[2], J3=J[3], J4=J[4], J5=J[5], critical=crit, retrograde='mirror')
                M = np.array([B.osc2mean(B.rv2coe(x[k], X[k], T.MU), o)[0] for k in range(len(ts))])
                E[h] = [np.ptp(M[:, 1]), np.ptp(M[:, 2])]
                if h == 0:
                    swing = math.degrees(B.secular_rates(M[0], o)[1]*ts[-1])
            q = [abs(np.linalg.solve(A, E[:, j])[0])/E[0, j] for j in range(2)]
            print('%-7s %-4s swing %5.0f deg  e spread %.3e ratios %6.3f %6.3f |c1|/E %7.4f   i spread %.3e ratios %6.3f %6.3f'
                  ' |c1|/E %7.4f   P2.6 %s' % (name, kind, swing, E[0, 0], E[0, 0]/E[1, 0], E[1, 0]/E[2, 0], q[0], E[0, 1],
                                             E[0, 1]/E[1, 1], E[1, 1]/E[2, 1], q[1], 'PASS' if max(q) <= 0.05 else 'FAIL'),
                  flush=True)
        set_mut('none')


if __name__ == '__main__':
    main(sys.argv[1:] or list(ORBITS))
