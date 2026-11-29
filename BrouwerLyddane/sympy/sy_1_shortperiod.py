"""sy_1_shortperiod.py -- first order: averaged J2 potential V2bar and the short-period generator W1.
The mirror of maple/BL_1_shortperiod_PvZ.mpl.

Von Zeipel (Brouwer 1959, Sec. 3): n dW1/dl = V2bar - V2, V2bar = <V2>_l (homological equation).
W1 = (V2bar (l - f) - P)/n, where int V2 dl = int V2 eta^3/rho^2 df = c0 f + P, c0 = V2bar, P periodic in f with no
f-free term (Brouwer's convention for the integration constant). Output: sy_1.pkl (V2bar, W1).
"""
import pickle
import sympy as sp
from sympy.simplify.fu import TR8
from sy_lib import a, e, c, f, g, J2, lsym, eta, n, G, V, avg, dl, check, summary, is_zero_num, canonical_zero

print('\n==== sy_1: first order (V2bar, W1) ====', flush=True)
V2 = V(2, J2)
V2bar = avg(V2)
check('V2bar = -J2 (3c^2-1)/(4 a^3 eta^3)', sp.simplify(V2bar - (-J2*(3*c**2 - 1)/(4*a**3*eta**3))) == 0)
check('V2bar: symbols a, e, c, J2 only (no angle)', V2bar.free_symbols <= {a, e, c, J2})

# int V2 dl = int V2 eta^3/rho^2 df, product-to-sum (linear Fourier form), then split: c0 f + periodic part
integrand = sp.expand(sp.expand_trig(sp.simplify(V2*eta**3/(1 + e*sp.cos(f))**2)))
IV2 = sp.integrate(integrand, f)
X = sp.expand(sp.expand(TR8(sp.expand(sp.expand_trig(IV2)))))
terms = sp.Add.make_args(X)
dropped = sp.simplify(sum(t for t in terms if not t.has(f)))
IV2c = sum(t for t in terms if t.has(f))           # c0 f + P (the f-free integration constant is dropped)
lin = sum(t for t in sp.Add.make_args(IV2c) if not t.has(sp.sin) and not t.has(sp.cos))   # the c0 f term
check('the non-trigonometric part of the antiderivative is linear in f', sp.diff(lin, f, 2) == 0)
c0 = sp.simplify(lin/f)
check('secular coefficient c0 = V2bar', sp.simplify(c0 - V2bar) == 0)
print('      f-free part of the antiderivative, dropped (Brouwer convention):', dropped, flush=True)
W1 = (V2bar*lsym - IV2c)/n
# homological equation: n (dW1/dl at fixed f + dW1/df * df/dl) = V2bar - V2
res = n*(sp.diff(W1, lsym) + dl(W1)) - (V2bar - V2)
check('homological equation n W1_l = V2bar - V2', canonical_zero(res), '(exact)')
check('W1 2pi-periodic in f apart from the secular term', sp.simplify(
    (W1 - V2bar*(lsym - f)/n).subs(f, f + 2*sp.pi) - (W1 - V2bar*(lsym - f)/n).subs(f, f)) == 0)

# Only now, for comparison: Brouwer's printed eq. (15) (F = -H, mu = 1, k2 = J2/2)
R = sp.Rational
S1B = J2/2/G**3*((-R(1, 2) + R(3, 2)*c**2)*(f - lsym + e*sp.sin(f))
                 + (R(3, 2) - R(3, 2)*c**2)*(sp.sin(2*g + 2*f)/2 + e/2*sp.sin(2*g + f) + e/6*sp.sin(2*g + 3*f)))
check('W1 = Brouwer (1959) eq. (15) (comparison only)', canonical_zero(W1 - S1B), '(exact)')

pickle.dump(dict(V2bar=V2bar, W1=W1), open('sy_1.pkl', 'wb'))
summary('sy_1')
