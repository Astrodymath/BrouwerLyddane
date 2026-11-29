"""kepler_starter.py -- error of the starter of bl_kepler.m (Mikkola's cubic starter, written as in bl_kepler.m),
measured on a dense grid of (M, e), with e up to 1 - 2^-52. Backs the sentence in the help of bl_kepler.m.

    python kepler_starter.py          (about 30 s; prints the worst absolute and relative starter error)

The reference E is the converged solution of the same function (blpy.kepler, the Python mirror of bl_kepler.m),
whose residual |E - e sin E - M| is at most 4 eps (1 + |M|); its error is checked here as well, against mpmath at
50 digits on a subsample: it stays below the conditioning bound of Kepler's equation, eps (|E| + |M|)/(1 - e cos E),
which near perigee at e -> 1 is far above eps (about 2e3 eps at e = 1 - 1e-15, M = 1e-11). The starter is the value of E before the first Halley step. Also prints the number of
Halley steps the loop needs (at most three) over the same grid.
"""
import math

import mpmath as mp
import numpy as np

import blpy as B

EPS = np.finfo(float).eps


def starter(M, e):
    """bl_kepler.m up to the first Halley step (M already in [-pi, pi))."""
    alpha = (1 - e)/(4*e + 0.5); beta = 0.5*M/(4*e + 0.5)
    sgn = -1.0 if np.signbit(beta) else 1.0
    z = np.cbrt(beta + sgn*np.sqrt(beta*beta + alpha**3)); z2 = z*z
    s = 2*beta/(z2 + alpha + alpha*alpha/z2)
    s = s - 0.078*s**5/(1 + e)
    return M + e*(3*s - 4*s**3)


def steps(M, e):
    """Number of Halley steps of bl_kepler.m (the loop of kepler1)."""
    E = starter(M, e); tol = 4*EPS*(1 + abs(M))
    for it in range(11):
        se, ce = math.sin(E), math.cos(E)
        F = E - e*se - M; Fp = 1 - e*ce
        E = E - F/(Fp - 0.5*F*e*se/Fp)
        if abs(F) <= tol:
            return it + 1
    return 99


def main():
    es = np.concatenate([np.linspace(0, 0.99, 100), 1 - np.logspace(-2, math.log10(2.0**-52), 200)])
    Ms = np.concatenate([np.linspace(-math.pi, math.pi, 2001), np.logspace(-12, 0, 200), -np.logspace(-12, 0, 200)])
    wa = wr = 0.0; wa_at = wr_at = None; nmax = 0
    for e in es:
        for M in Ms:
            M = float(B.wrap_pi(M)) if M < math.pi else -math.pi
            E = B.kepler(M, e); E0 = starter(M, e)
            da = abs(E0 - E); dr = da/abs(E) if E != 0 else 0.0
            if da > wa: wa, wa_at = da, (M, e)
            if dr > wr: wr, wr_at = dr, (M, e)
            nmax = max(nmax, steps(M, e))
    print('grid: %d e values in [0, 1 - 2^-52], %d M values in [-pi, pi) (dense near 0)' % (len(es), len(Ms)))
    print('worst starter error   |E0 - E|     = %.3e rad  at M = %.3e, e = 1 - %.3e' % (wa, wa_at[0], 1 - wa_at[1]))
    print('worst relative error  |E0 - E|/|E| = %.3e      at M = %.3e, e = 1 - %.3e' % (wr, wr_at[0], 1 - wr_at[1]))
    print('Halley steps needed: at most %d' % nmax)
    # the reference itself, against mpmath at 50 digits (subsample). Kepler's equation is ill-conditioned near
    # perigee as e -> 1: rounding of order eps (|E| + |M|) in the residual moves E by that amount over
    # 1 - e cos E. The error is reported in units of that bound (a value below 1 = the attainable accuracy).
    mp.mp.dps = 50; wref = wcond = 0.0
    for e in es[::5]:
        for M in Ms[::20]:
            M = float(B.wrap_pi(M)) if M < math.pi else -math.pi
            E = B.kepler(M, e)
            Ex = mp.findroot(lambda x: x - mp.mpf(e)*mp.sin(x) - mp.mpf(M), mp.mpf(E))
            err = float(abs(E - Ex))
            bound = EPS*(abs(E) + abs(M))/float(1 - mp.mpf(e)*mp.cos(Ex))
            wref = max(wref, err/max(1.0, abs(float(Ex))))
            if bound > 0: wcond = max(wcond, err/bound)
    print('reference E against mpmath (50 digits, %d points): max |E - E_exact|/max(1, |E|) = %.2e (%.0f eps, at '
          'e -> 1 near M = 0); in units of the conditioning bound eps (|E| + |M|)/(1 - e cos E): at most %.2f'
          % (len(es[::5])*len(Ms[::20]), wref, wref/EPS, wcond))

if __name__ == '__main__':
    main()
