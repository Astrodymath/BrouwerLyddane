"""sy_3_lhd.py -- the second route: Lie-Hori-Deprit. K2 (J2^2 part) by Deprit's triangle, compared with the von
Zeipel H2* of sy_2. The mirror of maple/BL_3_LieHoriDeprit.mpl.

First-order Lie generator: W = -W1 (opposite sign to the von Zeipel generator), written W = A phi + B with
phi = f - l the equation of the centre; A = V2bar/n and B are free of l. K2 = 1/2 < {V2bar, W} + {V2, W} >_l, the
averages of the terms with phi done by parts in l (<phi X_l> = -<X phi_l>). Output: sy_3.pkl (K2_J2).
"""
import pickle
import time
import sympy as sp
from sy_lib import (a, e, c, f, g, J2, lsym, eta, n, G, f_l, f_e, V, avg, dl, dL, dG, dg, check, summary,
                    canonical_zero)

print('\n==== sy_3: Lie-Hori-Deprit, K2 = H2* ====', flush=True)
d1 = pickle.load(open('sy_1.pkl', 'rb'))
d2 = pickle.load(open('sy_2.pkl', 'rb'))
V2bar, W1 = d1['V2bar'], d1['W1']
V2 = V(2, J2)
A = V2bar/n
B0 = sp.expand(V2bar*(lsym - f)/n - W1)
check('B = -W1 - A phi is free of l (dB/dl = 0)', canonical_zero(sp.diff(B0, lsym)), '(exact)')
B = sp.expand(B0.subs(lsym, 0))                       # the l-terms cancel exactly (checked above); drop them
check('A = -J2 (3c^2-1)/(4 G^3) (minus Brouwer\'s coefficient)', sp.simplify(A + J2/(4*G**3)*(3*c**2 - 1)) == 0)
# homological equation of the Lie generator: n (A (f_l - 1) + B_l) = V2 - V2bar
check('Lie homological equation n W_l = V2 - V2bar', canonical_zero(n*(A*(f_l - 1) + dl(B)) - (V2 - V2bar)), '(exact)')


def PB(F_, Gf):
    """{F, G} for functions of (a, e, c, f, g), i.e. of (L, G, H, l, g); h-free."""
    return dl(F_)*dL(Gf) + dg(F_)*dG(Gf) - dL(F_)*dl(Gf) - dG(F_)*dg(Gf)


phi_l = f_l - 1
phi_L = f_e*eta**2/(e*sp.sqrt(a))
phi_G = f_e*(-eta/(e*sp.sqrt(a)))
PB_V2_phi = dl(V2)*phi_L + dg(V2)*phi_G - dL(V2)*phi_l      # {V2, phi}, phi_g = 0
t0 = time.time()
T_bar = avg(-(dL(V2bar)*(A*phi_l + dl(B)) + dG(V2bar)*dg(B)))
AL = dL(A)
AG = dG(A)
T_phi = -AL*avg(V2*phi_l) - AG*n*avg(dg(B)*phi_l)
T_A = A*avg(PB_V2_phi)
T_B = avg(PB(V2, B))
print('      brackets done (%.0f s)' % (time.time() - t0), flush=True)
K2_J2 = sp.Rational(1, 2)*(T_bar + T_phi + T_A + T_B)
vz_J2 = d2['parts']['A'] + d2['parts']['B'] + d2['parts']['C']
check('K2 (Lie-Hori-Deprit) = H2* (von Zeipel), J2^2 part', canonical_zero(K2_J2 - vz_J2), '(exact)')
pickle.dump(dict(K2_J2=K2_J2), open('sy_3.pkl', 'wb'))
summary('sy_3')
