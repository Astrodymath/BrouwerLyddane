"""sy_2_secondorder.py -- second order (von Zeipel): H2*, secular part and rates, long-period generator S*.
The mirror of maple/BL_2_secondorder_PvZ.mpl.

H2* = < 1/2 H0'' (W1_l)^2 + V2_L W1_l + V2_G W1_g >_l + <V3>_l + <V4>_l + <V5>_l,  H0'' = -3/L^4, with W1 from
sy_1 (W1_l = (V2bar - V2)/n by the homological equation). H2* = H2sec + H2lp(g); the long-period generator S* solves
ng dS*/dg = -H2lp, ng = dV2bar/dG. Secular rates in units of n0 = a^(-3/2): dl/dt = n0 (1 + dsl), dg/dt = n0 dsg,
dh/dt = n0 dsh, from the averaged Hamiltonian -1/(2a) + V2bar + H2sec. Output: sy_2.pkl.
"""
import pickle
import time
import sympy as sp
from sy_lib import (a, e, c, f, g, J2, J3, J4, J5, lsym, L, n, V, avg, dl, dL, dG, dH, dg, check, summary,
                    canonical_zero)

print('\n==== sy_2: second order, von Zeipel ====', flush=True)
d1 = pickle.load(open('sy_1.pkl', 'rb'))
V2bar, W1 = d1['V2bar'], d1['W1']
V2 = V(2, J2)
S1l = (V2bar - V2)/n                                   # dW1/dl (homological equation, proved in sy_1)
check('W1_l from the homological equation', canonical_zero(sp.diff(W1, lsym) + dl(W1) - S1l), '(exact)')
S1g = dg(W1)
H0pp = -3/L**4
t0 = time.time()
parts = {}
parts['A'] = avg(sp.Rational(1, 2)*H0pp*S1l**2)
parts['B'] = avg(dL(V2)*S1l)
parts['C'] = avg(dG(V2)*S1g)
for k, (nn, Jn) in {'V3': (3, J3), 'V4': (4, J4), 'V5': (5, J5)}.items():
    parts[k] = avg(V(nn, Jn))
print('      averages done (%.0f s)' % (time.time() - t0), flush=True)
H2s = sum(parts.values())
H2s = sp.expand(sp.expand_trig(H2s))
check('H2* free of l and f', not H2s.has(lsym) and not H2s.has(f))

H2sec = sp.integrate(H2s, (g, 0, 2*sp.pi))/(2*sp.pi)
H2sec = sp.simplify(H2sec)
H2lp = sp.simplify(H2s - H2sec)
check('H2lp has zero mean over g', sp.simplify(sp.integrate(H2lp, (g, 0, 2*sp.pi))) == 0)
check('H2sec: symbols a, e, c, J2, J4 only', H2sec.free_symbols <= {a, e, c, J2, J4})

Hss = -1/(2*a) + V2bar + H2sec
n0 = a**sp.Rational(-3, 2)
rates = dict(dsl=dL(Hss)/n0 - 1, dsg=dG(Hss)/n0, dsh=dH(Hss)/n0)
for k, v in rates.items():
    check('%s: symbols a, e, c, J2, J4 only' % k, v.free_symbols <= {a, e, c, J2, J4})

ng = dG(V2bar)
check('ng = dV2bar/dG: symbols a, e, c, J2 only', ng.free_symbols <= {a, e, c, J2})
Sg = -H2lp/ng                                         # dS*/dg
Sst = sp.integrate(sp.expand(Sg), g)
Sst = sp.simplify(Sst)
check('ng dS*/dg + H2lp = 0', sp.simplify(ng*dg(Sst) + H2lp) == 0)
check('S* is 2pi-periodic in g', sp.simplify(Sst.subs(g, g + 2*sp.pi) - Sst) == 0)
check('S* free of l, f and h (long-period generator)', not Sst.has(lsym) and not Sst.has(f))
check('S* linear in J3 and J5 (odd zonals enter only through J3/J2, J5/J2)',
      sp.diff(Sst, J3, 2) == 0 and sp.diff(Sst, J5, 2) == 0)
print('      ng =', sp.factor(sp.simplify(ng)), flush=True)

pickle.dump(dict(parts=parts, H2s=H2s, H2sec=H2sec, H2lp=H2lp, Sst=Sst, ng=ng, rates=rates), open('sy_2.pkl', 'wb'))
summary('sy_2')
